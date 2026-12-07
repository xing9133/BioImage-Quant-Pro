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
    if job.get("schema")!=1 or job.get("assay") not in ("transwell","colony"):raise ValueError("Calibration v1 supports Transwell/colony")
    cases=job["cases"]
    if not 2<=len(cases)<=MAX_FIELDS:raise ValueError("Require 2–100 fields")
    csv_path=Path(csv_path)
    with csv_path.open(encoding="utf-8-sig",newline="") as fp:rows=list(csv.DictReader(fp))
    index={}
    for r in rows:
        k=_key(r)
        if k in index or r.get("partition") not in ("calibration","test") or not r.get("mask"):raise ValueError("Unique IDs, calibration/test partition and mask required")
        mask=Path(r["mask"])
        index[k]=(r["partition"],mask if mask.is_absolute() else csv_path.parent/mask)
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
        out[partition].append({"case":copy.deepcopy(c),"mask":str(mask.resolve()),"image_sha256":ih,"mask_sha256":mh,"exclude_sha256":eh})
    if not all(out.values()):raise ValueError("Both partitions required")
    return out

def evaluate_recipe(job,entries,parameters):
    settings=copy.deepcopy(job["settings"]);settings.pop("parameters",None)
    rows=[]
    for ent in entries:
        c=ent["case"];a,ih=load_rgb_local(c["image"])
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
        res=stained(a,Parameters(**parameters),assay=job["assay"],**cfg)
        if np.any((ref>0)&~res.extra["roi"]):raise ValueError("Reference foreground outside eligible ROI")
        m,_,_=diagnose(ref,res.labels)
        rows.append({"group":c["group"],"replicate":c["replicate"],"field":c["field"],**m})
    # Equal biological-repeat weights; no expected group differences as optimization objective.
    units={}
    for r in rows:units.setdefault(r["replicate"],[]).append(r)
    metrics={k:mean(mean(r[k] for r in rs) for rs in units.values()) for k in ("object_f1","dice","absolute_count_error")}
    return {"metrics":metrics,"fields":rows,"independent_repeats":len(units)}

def calibrate(job,reference_csv,proposals,output,objective="object_f1"):
    if objective not in ("object_f1","dice"):raise ValueError("Unknown calibration objective")
    base=asdict(Parameters(**job["settings"].get("parameters",{})))
    recipes=[{"parameters":base,"reason":"Unchanged baseline"}]+parse_proposals(proposals,base)
    split=read_split(job,reference_csv)
    output=Path(output);output.mkdir(parents=True,exist_ok=False)
    results=[]
    for i,recipe in enumerate(recipes):
        try:score=evaluate_recipe(job,split["calibration"],recipe["parameters"]);results.append({"id":i,**recipe,**score})
        except Exception as ex:results.append({"id":i,**recipe,"error":str(ex)})
    if "error" in results[0]:raise ValueError("Baseline calibration failed: "+results[0]["error"])
    valid=[r for r in results if "error" not in r]
    winner=max(valid,key=lambda r:(r["metrics"][objective],-r["id"]))
    locked=copy.deepcopy(job);locked["settings"]["parameters"]=winner["parameters"]
    # Lock candidate before looking at test metrics; evaluate baseline and winner only.
    write_json(output/"locked_job.json",locked)
    write_json(output/"calibration.json",{"objective":objective,"selected_id":winner["id"],"candidates":results,"source_snapshot":split,"software_version":__version__})
    test_baseline=evaluate_recipe(job,split["test"],base)
    test_candidate=test_baseline if winner["id"]==0 else evaluate_recipe(job,split["test"],winner["parameters"])
    report={"selected_id":winner["id"],"objective":objective,"calibration_baseline":results[0]["metrics"],"calibration_candidate":winner["metrics"],"test_baseline":test_baseline,"test_candidate":test_candidate,"status":"review_required","limitations":"Candidate chosen only on calibration. Test is descriptive and not a release gate. Never retune on this test set; use new independent holdout for subsequent tuning. Caller confirms independent annotations and sampling. No automatic activation."}
    write_json(output/"evaluation.json",report)
    return report

def main():
    p=argparse.ArgumentParser();p.add_argument("job");p.add_argument("reference_csv");p.add_argument("--proposals");p.add_argument("--output",required=True);p.add_argument("--objective",choices=("object_f1","dice"),default="object_f1");a=p.parse_args()
    job=json.loads(Path(a.job).read_text(encoding="utf-8"))
    raw=json.loads(Path(a.proposals).read_text(encoding="utf-8")) if a.proposals else default_proposals(job["settings"].get("parameters",{}))
    print(json.dumps(calibrate(job,a.reference_csv,raw,a.output,a.objective),ensure_ascii=False,indent=2))
if __name__=="__main__":main()
