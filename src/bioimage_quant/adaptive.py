"""Bounded, reproducible stained-object calibration. AI proposals are data, not code."""
import argparse,copy,csv,json,math,hashlib
from pathlib import Path
from statistics import mean
from dataclasses import asdict
import numpy as np
import tifffile
from .core import Parameters
from .cell_assays import stained
from .assay_runner import load_rgb_local,load_plane
from .error_analysis import diagnose
from .workspace import digest,write_json
from . import __version__

ALLOWED={"engine","threshold","min_area","watershed","seed_distance","local_window","local_offset","hue_low","hue_high","median_radius","opening_radius","closing_radius","hole_area"}
MAX_CANDIDATES=8
MAX_FIELDS=100
def parse_proposals(raw,base=None):
    if isinstance(raw,str):
        if len(raw)>24000:raise ValueError("Proposal too long")
        raw=json.loads(raw)
    if not isinstance(raw,dict) or set(raw)!={"candidates"} or not isinstance(raw["candidates"],list) or not 1<=len(raw["candidates"])<=MAX_CANDIDATES:raise ValueError("Expected candidates array, 1–8 recipes")
    p0=asdict(Parameters(**(base or {})));out=[];seen=set()
    for item in raw["candidates"]:
        if not isinstance(item,dict) or set(item)!={"parameters","reason"} or not isinstance(item["parameters"],dict) or not isinstance(item["reason"],str) or len(item["reason"])>600:raise ValueError("Invalid recipe structure")
        changes=item["parameters"]
        if not changes or set(changes)-ALLOWED:raise ValueError("Recipe may change only approved segmentation parameters")
        for k,v in changes.items():
            if k=="engine":
                if not isinstance(v,str):raise ValueError("Invalid engine")
            elif k=="watershed":
                if type(v) is not bool:raise ValueError("watershed must be boolean")
            elif k in ("threshold","local_offset"):
                if type(v) not in (float,int) or not math.isfinite(v):raise ValueError("Finite numeric value required")
            elif type(v) is not int:raise ValueError("Integer parameter required")
        p=Parameters(**{**p0,**changes})
        if p.min_area>100000:raise ValueError("min_area exceeds proposal budget")
        sig=json.dumps(asdict(p),sort_keys=True,allow_nan=False)
        if sig not in seen:out.append({"parameters":asdict(p),"reason":item["reason"]});seen.add(sig)
    return out

def default_proposals(base):
    p=Parameters(**base)
    return {"candidates":[{"parameters":{"engine":"purple","threshold":max(.025,p.threshold*.75)},"reason":"Lower chromatic floor; check missed weak objects."},{"parameters":{"engine":"purple","threshold":min(1.,p.threshold*1.25)},"reason":"Higher chromatic floor; check false positives."},{"parameters":{"engine":"otsu","threshold":max(.025,p.threshold*.65)},"reason":"Global adaptive purple threshold."},{"parameters":{"watershed":True,"seed_distance":max(1,p.seed_distance//2)},"reason":"Try splitting touching objects."},{"parameters":{"watershed":True,"seed_distance":min(512,p.seed_distance*2)},"reason":"Reduce excessive seed splitting."},{"parameters":{"median_radius":1,"opening_radius":1},"reason":"Suppress isolated noise and narrow artifacts."},{"parameters":{"closing_radius":1,"hole_area":16},"reason":"Test small internal gaps and holes; inspect false merges."}]}

def _key(c):return tuple(c[k] for k in ("group","replicate","field"))
def read_split(job,csv_path):
    from .source_nuclear import SOURCE_ASSAYS
    from .source_histology import HISTO_ASSAYS
    if job.get("schema")!=1 or job.get("assay") not in SOURCE_ASSAYS:raise ValueError("Unsupported calibration assay")
    if job["settings"].get("source_plugin") is not None:raise ValueError("Use baseline job for calibration, not registered custom source")
    cases=job["cases"]
    if not 2<=len(cases)<=MAX_FIELDS:raise ValueError("Require 2–100 fields")
    csv_path=Path(csv_path)
    with csv_path.open(encoding="utf-8-sig",newline="") as fp:rows=list(csv.DictReader(fp))
    index={};tissues={};somas={}
    for r in rows:
        k=_key(r)
        if k in index or r.get("partition") not in ("calibration","test") or not r.get("mask"):raise ValueError("Unique IDs, calibration/test partition and mask required")
        mask=Path(r["mask"])
        index[k]=(r["partition"],mask if mask.is_absolute() else csv_path.parent/mask)
        if job["assay"] in HISTO_ASSAYS:
            if not r.get("tissue_mask"):raise ValueError("Independent tissue_mask CSV column required for histology")
            t=Path(r["tissue_mask"]);tissues[k]=t if t.is_absolute() else csv_path.parent/t
        if job["assay"]=="microglia":
            if not r.get("soma_mask"):raise ValueError("Independent soma_mask CSV column required")
            s=Path(r["soma_mask"]);somas[k]=s if s.is_absolute() else csv_path.parent/s
    if len(index)!=len(cases) or len({_key(c) for c in cases})!=len(cases) or set(index)!={_key(c) for c in cases}:raise ValueError("Reference rows must exactly match all fields")
    units={};image_hashes={};mask_hashes={};out={"calibration":[],"test":[]}
    for c in cases:
        partition,mask=index[_key(c)];unit=c["replicate"]
        if unit in units and units[unit]!=(c["group"],partition):raise ValueError("Independent repeat crosses groups or partitions")
        units[unit]=(c["group"],partition)
        src=Path(c["image"]);ih=digest(src.read_bytes());mh=digest(mask.read_bytes())
        if ih in image_hashes:raise ValueError("Duplicate source image content")
        if mh in mask_hashes and mask_hashes[mh]!=partition:raise ValueError("Identical reference mask across partitions")
        image_hashes[ih]=partition;mask_hashes[mh]=partition
        exclude=c.get("exclude");eh=digest(Path(exclude).read_bytes()) if exclude else None
        entry={"case":copy.deepcopy(c),"mask":str(mask.resolve()),"image_sha256":ih,"mask_sha256":mh,"exclude_sha256":eh}
        if job["assay"] in HISTO_ASSAYS:
            t=tissues[_key(c)];entry.update(tissue_mask=str(t.resolve()),tissue_mask_sha256=digest(t.read_bytes()))
        if job["assay"]=="microglia":
            if c.get("soma"):raise ValueError("Source trial does not accept external soma seeds")
            s=somas[_key(c)];entry.update(soma_mask=str(s.resolve()),soma_mask_sha256=digest(s.read_bytes()))
        out[partition].append(entry)
    if not all(out.values()):raise ValueError("Both partitions required")
    return out

def evaluate_recipe(job,entries,parameters):
    settings=copy.deepcopy(job["settings"]);settings.pop("parameters",None)
    rows=[]
    for ent in entries:
        c=ent["case"]
        from .source_nuclear import PLANE_ASSAYS,native_plane,nuclear_baseline
        nuclear=job["assay"] in PLANE_ASSAYS
        mito=job["assay"] in ("mitochondria","neurite")
        puncta=job["assay"] in ("puncta","bodipy")
        micro=job["assay"]=="microglia"
        from .source_histology import HISTO_ASSAYS,histo_run,histo_filter,reference_tissue,histo_scores,histo_keys
        histo=job["assay"] in HISTO_ASSAYS
        a,ih=native_plane(c) if nuclear else load_rgb_local(c["image"])
        if ih!=ent["image_sha256"]:raise ValueError("Source changed")
        path=Path(ent["mask"]);raw=path.read_bytes()
        if digest(raw)!=ent["mask_sha256"]:raise ValueError("Reference changed")
        import io
        ref=tifffile.imread(io.BytesIO(raw))
        if ref.shape!=a.shape[:2]:raise ValueError("Reference shape mismatch")
        if c.get("exclude"):
            mask,eh=load_plane(c["exclude"],c.get("exclude_channel"))
            if eh!=ent["exclude_sha256"]:raise ValueError("Exclusion changed")
            exclude=mask>0
        else:exclude=None
        cfg={**settings,"exclude":exclude}
        if "roi" in c:cfg["roi"]=c["roi"]
        if nuclear:
            from .cell_assays import _region
            region,_=_region(a.shape,cfg.get("roi"),exclude)
            if mito:
                from .source_mito import mito_baseline,mito_labels,topology
                labels=mito_baseline(a,region,cfg);ref=mito_labels(ref)
            elif micro:
                from .source_microglia import micro_run,micro_reference,micro_scores
                ref_result=micro_reference(a,settings,cfg.get("roi"),exclude,ref,ent)
                res=micro_run(a,settings,cfg.get("roi"),exclude);ref,labels=ref_result.labels,res.labels
            elif puncta:
                from .source_neuro import puncta_baseline,puncta_scores
                from .source_studio import validate_labels
                ref=validate_labels(ref,region);labels=puncta_baseline(a,region,cfg)
            else:labels=nuclear_baseline(a,region,cfg)
        elif histo:
            res=histo_run(job["assay"],a,settings,cfg.get("roi"),exclude);region=res.extra["analysis_region"];labels=res.labels
            tissue_ref=reference_tissue(ent,ref,region);ref=histo_filter(job["assay"],ref,{"min_area":1})
        else:
            res=stained(a,Parameters(**parameters),assay=job["assay"],**cfg);region=res.extra["roi"];labels=res.labels
        if np.any((ref>0)&~region):raise ValueError("Reference foreground outside eligible ROI")
        m,_,_=diagnose(ref,labels)
        if mito:m.update(topology(ref,labels))
        if puncta:m.update(puncta_scores(a,ref,labels))
        if micro:m.update(micro_scores(ref_result,res))
        if histo:m.update(histo_scores(job["assay"],ref,labels,tissue_ref,res))
        rows.append({"group":c["group"],"replicate":c["replicate"],"field":c["field"],**m})
    # Equal biological-repeat weights; no expected group differences as optimization objective.
    units={}
    for r in rows:units.setdefault(r["replicate"],[]).append(r)
    keys=("object_f1","dice","absolute_count_error")
    if job["assay"] in ("mitochondria","neurite"):
        from .source_mito import TOPOLOGY_METRICS
        keys+=TOPOLOGY_METRICS
    if job["assay"] in ("puncta","bodipy"):
        from .source_neuro import PUNCTA_METRICS
        keys+=PUNCTA_METRICS
    if job["assay"] in HISTO_ASSAYS:keys+=histo_keys(job["assay"])
    if job["assay"]=="microglia":
        from .source_microglia import MICRO_METRICS
        keys+=MICRO_METRICS
    metrics={k:mean(mean(r[k] for r in rs) for rs in units.values()) for k in keys}
    return {"metrics":metrics,"fields":rows,"independent_repeats":len(units)}

def neighbor_proposals(base):
    """Deterministic bounded neighborhood around the calibration winner, no test feedback."""
    p=Parameters(**base)
    options=[
        ({"threshold":max(.005,p.threshold*.85)},"Reduce threshold locally."),
        ({"threshold":min(1.,p.threshold*1.15)},"Increase threshold locally."),
        ({"min_area":max(1,int(p.min_area*.75))},"Check weak/small objects."),
        ({"min_area":min(100000,max(1,int(p.min_area*1.25)))},"Filter small artifacts."),
        ({"watershed":not p.watershed},"Compare separation on/off."),
        ({"watershed":True,"seed_distance":max(1,p.seed_distance-2)},"Denser seeds."),
        ({"watershed":True,"seed_distance":min(512,p.seed_distance+2)},"Sparser seeds."),
        ({"median_radius":0 if p.median_radius else 1,"opening_radius":0 if p.opening_radius else 1},"Compare light noise cleanup.")
    ]
    return {"candidates":[{"parameters":x,"reason":r} for x,r in options]}

def calibrate_only(job,reference_csv,proposals,output,objective="object_f1",rounds=1):
    if job["assay"] not in ("transwell","colony"):raise ValueError("Parameter calibration supports stained assays only; use source studio for nuclei")
    if type(rounds) is not int or not 1<=rounds<=3:raise ValueError("Rounds must be 1–3")
    if objective not in ("object_f1","dice"):raise ValueError("Unknown calibration objective")
    base=asdict(Parameters(**job["settings"].get("parameters",{})))
    recipes=[{"parameters":base,"reason":"Unchanged baseline"}]+parse_proposals(proposals,base)
    split=read_split(job,reference_csv)
    output=Path(output);output.mkdir(parents=True,exist_ok=False)
    results=[];seen=set();history=[]
    for round_id in range(1,rounds+1):
        before=len(results)
        for recipe in recipes:
            sig=canonical(recipe["parameters"])
            if sig in seen:continue
            seen.add(sig);i=len(results)
            try:score=evaluate_recipe(job,split["calibration"],recipe["parameters"]);results.append({"id":i,"round":round_id,**recipe,**score})
            except Exception as ex:results.append({"id":i,"round":round_id,**recipe,"error":str(ex)})
        if "error" in results[0]:raise ValueError("Baseline calibration failed: "+results[0]["error"])
        valid=[r for r in results if "error" not in r]
        winner=max(valid,key=lambda r:(r["metrics"][objective],-r["id"]))
        history.append({"round":round_id,"new_candidates":len(results)-before,"selected_id":winner["id"],"selected_score":winner["metrics"][objective]})
        if len(results)==before or winner["metrics"][objective]>=1.:break
        if round_id<rounds:recipes=parse_proposals(neighbor_proposals(winner["parameters"]),winner["parameters"])
    locked=copy.deepcopy(job);locked["settings"]["parameters"]=winner["parameters"]
    baseline=copy.deepcopy(job);baseline["settings"]["parameters"]=base
    write_json(output/"baseline_job.json",baseline)
    write_json(output/"locked_job.json",locked)
    report={"objective":objective,"selected_id":winner["id"],"requested_rounds":rounds,"round_history":history,"candidates":results,"source_snapshot":split,"software_version":__version__,"code_fingerprint":fingerprint(),"status":"locked_not_tested"}
    write_json(output/"calibration.json",report)
    write_json(output/"lock.json",{"files":{n:digest((output/n).read_bytes()) for n in ("baseline_job.json","locked_job.json","calibration.json")}})
    return report

def fingerprint():
    root=Path(__file__).parent
    from importlib.metadata import version
    files={n:digest((root/n).read_bytes()) for n in ("adaptive.py","core.py","segmentation.py","cell_assays.py","error_analysis.py","quality.py","assay_runner.py","specimen_context.py","cell_marker_quant.py","label_reuse.py")}
    return {"source":files,"dependencies":{n:version(n) for n in ("numpy","scipy","scikit-image","opencv-python-headless","Pillow","tifffile")}}

def canonical(value):
    return json.dumps(value,sort_keys=True,ensure_ascii=False,allow_nan=False,separators=(",",":")).encode("utf-8")

def verify_lock(output):
    output=Path(output);lock=json.loads((output/"lock.json").read_text(encoding="utf-8"))
    names=("baseline_job.json","locked_job.json","calibration.json")
    if set(lock["files"])!=set(names):raise ValueError("Unexpected lock files")
    for name,h in lock["files"].items():
        if digest((output/name).read_bytes())!=h:raise ValueError("Locked calibration files changed: "+name)
    return [json.loads((output/n).read_text(encoding="utf-8")) for n in names]

def test_locked(output):
    output=Path(output);base,locked,cal=verify_lock(output)
    if cal["software_version"]!=__version__ or cal["code_fingerprint"]!=fingerprint():raise ValueError("Algorithm code/version changed; recalibration with fresh holdout required")
    write_json(output/"test_started.json",{"status":"holdout_attempted","lock_sha256":digest((output/"lock.json").read_bytes())})
    winner=next(r for r in cal["candidates"] if r["id"]==cal["selected_id"])
    test_baseline=evaluate_recipe(base,cal["source_snapshot"]["test"],base["settings"]["parameters"])
    test_candidate=test_baseline if winner["id"]==0 else evaluate_recipe(locked,cal["source_snapshot"]["test"],locked["settings"]["parameters"])
    report={"selected_id":winner["id"],"objective":cal["objective"],"calibration_baseline":cal["candidates"][0]["metrics"],"calibration_candidate":winner["metrics"],"test_baseline":test_baseline,"test_candidate":test_candidate,"status":"review_required","lock_sha256":digest((output/"lock.json").read_bytes()),"limitations":"Candidate chosen only on calibration. Test is descriptive. Marker prevents accidental reuse only in this folder. Use a new independent holdout for subsequent tuning. No automatic activation."}
    write_json(output/"evaluation.json",report)
    return report

def calibrate(job,reference_csv,proposals,output,objective="object_f1",rounds=1):
    calibrate_only(job,reference_csv,proposals,output,objective,rounds)
    return test_locked(output)

def main():
    p=argparse.ArgumentParser();p.add_argument("job");p.add_argument("reference_csv");p.add_argument("--proposals");p.add_argument("--output",required=True);p.add_argument("--objective",choices=("object_f1","dice"),default="object_f1");p.add_argument("--rounds",type=int,choices=(1,2,3),default=1);a=p.parse_args()
    job=json.loads(Path(a.job).read_text(encoding="utf-8"))
    raw=json.loads(Path(a.proposals).read_text(encoding="utf-8")) if a.proposals else default_proposals(job["settings"].get("parameters",{}))
    print(json.dumps(calibrate(job,a.reference_csv,raw,a.output,a.objective,a.rounds),ensure_ascii=False,indent=2))
if __name__=="__main__":main()
