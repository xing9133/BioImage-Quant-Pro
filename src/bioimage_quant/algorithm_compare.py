"""Matched-field algorithm comparisons, never automatic selection or promotion."""
import csv,json,math
from pathlib import Path
from statistics import mean
from copy import deepcopy
import numpy as np
import tifffile
from PIL import Image
from .assay_runner import run_job,load_plane,load_rgb_local,visualize,table_csv
from .assay_review import baseline as verify_bundle
from .workspace import digest,write_json
from .error_analysis import diagnose
from .sample_manager import columns

INSTANCE_ASSAYS={"transwell","colony","edu","if","if_multi","tunel","bodipy","puncta","microglia","abeta","nissl","tandem","puncta_pair"}
SUPPORTED=INSTANCE_ASSAYS|{"scratch","scratch_pair","masson","sirius_red","sa_beta_gal","ihc","oil_red_o","filipin","mitochondria","neurite","golgi","ttc"}
MAX_FIELDS=100
COLORS=np.array([[24,36,49],[78,190,126],[235,166,65],[225,79,94]],np.uint8)

def file_hash(path):
    import hashlib
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()

def lock_inputs(a,b):
    if a.get("schema")!=1 or b.get("schema")!=1 or a["assay"]!=b["assay"] or a["assay"] not in SUPPORTED:raise ValueError("Require matching supported segmentation assays")
    if a["cases"]!=b["cases"] or not 1<=len(a["cases"])<=MAX_FIELDS:raise ValueError("Require identical ordered sample metadata, channel assignments and 1–100 fields")
    for key in ("roi","pixel_size_um"):
        if a["settings"].get(key)!=b["settings"].get(key):raise ValueError("ROI or pixel calibration differs")
    if a["settings"].get("parameters",{}).get("pixel_size_um")!=b["settings"].get("parameters",{}).get("pixel_size_um"):raise ValueError("Pixel calibration differs")
    files={}
    for job in (a,b):
        req,opt=columns(job["assay"],job["settings"])
        for c in job["cases"]:
            for k in set(req+opt)|{"labels_a","labels_b","green_labels"}:
                if c.get(k):
                    p=str(Path(c[k]).resolve())
                    if p not in files:files[p]=file_hash(p)
    return files

def check_inputs(files):
    if any(file_hash(p)!=h for p,h in files.items()):raise ValueError("Input changed during comparison")

def masks(folder,other,name,instance):
    a=tifffile.imread(folder/(name+".tif"));b=tifffile.imread(other/(name+".tif"))
    if a.shape!=b.shape or a.ndim!=2:raise ValueError("Mask shapes differ")
    aa,bb=a>0,b>0
    both=int((aa&bb).sum());only_a=int((aa&~bb).sum());only_b=int((bb&~aa).sum())
    pixel=np.zeros(a.shape,np.uint8);pixel[aa&bb]=1;pixel[aa&~bb]=2;pixel[bb&~aa]=3
    m={"dice_agreement":2*both/(2*both+only_a+only_b) if both+only_a+only_b else 1.,
       "iou_agreement":both/(both+only_a+only_b) if both+only_a+only_b else 1.,
       "a_only_pixels":only_a,"b_only_pixels":only_b,"area_delta_px2":only_b-only_a}
    if instance:
        d,_,_=diagnose(a,b)
        m.update(object_f1_agreement=d["object_f1"],count_delta=d["count_error"],
                 a_without_substantial_overlap=d["reference_without_substantial_overlap"],
                 b_without_substantial_overlap=d["prediction_without_substantial_overlap"],
                 a_split_candidates=d["split_reference_candidates"],b_merge_candidates=d["merge_prediction_candidates"])
    return a,b,m,pixel

def reference_index(csv_path,cases):
    if csv_path is None:return {}
    p=Path(csv_path);rows={}
    with p.open(encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            key=tuple(r[k] for k in ("group","replicate","field"))
            if key in rows or r.get("partition")!="test" or not r.get("mask"):raise ValueError("Require unique test reference rows and mask path")
            path=(p.parent/Path(r["mask"])).resolve();rows[key]=(path,file_hash(path))
    if set(rows)!={tuple(c[k] for k in ("group","replicate","field")) for c in cases}:raise ValueError("References must exactly match fields")
    return rows

def compare_jobs(a,b,output,reference_csv=None,reference_confirmed=False,allow_custom_source=False,progress=None):
    a,b=deepcopy(a),deepcopy(b);locked=lock_inputs(a,b);assay=a["assay"]
    if reference_csv is not None and (reference_confirmed is not True or assay not in INSTANCE_ASSAYS):raise ValueError("Independent primary instance references require explicit confirmation and supported assay")
    refs=reference_index(reference_csv,a["cases"])
    if any(str(p) in locked or h in locked.values() for p,h in refs.values()):raise ValueError("Reference must not duplicate an input")
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    write_json(out/"comparison_started.json",{"inputs":locked,"references":[{"key":list(k),"path":str(p),"sha256":h} for k,(p,h) in refs.items()]})
    for name,job in (("a",a),("b",b)):
        run_job(job,out/name,lambda i,n:progress(name,i,n) if progress else None,allow_custom_source=allow_custom_source)
        check_inputs(locked)
    rows=[];failures=[]
    for i,c in enumerate(a["cases"],1):
        key=tuple(c[k] for k in ("group","replicate","field"))
        fa,fb=(out/m/f"case_{i:05d}" for m in ("a","b"))
        if not (fa/"manifest.json").is_file() or not (fb/"manifest.json").is_file():
            failures.append({"case":i,"key":list(key),"error":"One or both analyses failed; see batch logs"});continue
        ma,mb=verify_bundle(fa),verify_bundle(fb)
        if ma["sources"]!=mb["sources"] or any(s["sha256"]!=locked.get(s["path"]) for s in ma["sources"].values()):raise ValueError("Different source inputs or hashes")
        ra=tifffile.imread(fa/"roi.tif")>0;rb=tifffile.imread(fb/"roi.tif")>0
        if not np.array_equal(ra,rb):raise ValueError("Effective ROI differs")
        folder=out/f"case_{i:05d}";folder.mkdir()
        x,y,m,pixel=masks(fa,fb,"labels",assay in INSTANCE_ASSAYS)
        tifffile.imwrite(folder/"difference.tif",pixel)
        Image.fromarray(COLORS[pixel]).save(folder/"difference.png")
        src=ma["sources"]["image"]
        image,h=(load_rgb_local(src["path"]) if len(src["shape"])==3 else load_plane(src["path"],src.get("channel")))
        if h!=src["sha256"]:raise ValueError("Image changed")
        Image.fromarray(visualize(image,np.zeros_like(x))).save(folder/"original.png")
        layers={}
        for layer in ("green_labels","channel_b_labels","later_labels"):
            if (fa/(layer+".tif")).exists() and (fb/(layer+".tif")).exists():
                _,_,lm,lp=masks(fa,fb,layer,layer!="later_labels")
                layers[layer]=lm;Image.fromarray(COLORS[lp]).save(folder/(layer+"_difference.png"))
        values=[]
        for metric in sorted(set(ma["metrics"])|set(mb["metrics"])):
            u,v=ma["metrics"].get(metric),mb["metrics"].get(metric)
            if any(type(z) in (int,float) for z in (u,v)):
                values.append({"metric":metric,"a":u,"b":v,"delta":v-u if type(u) in (int,float) and type(v) in (int,float) else None})
        row={"case":i,"group":key[0],"replicate":key[1],"field":key[2],"agreement":m,"layers":layers,"metrics":values,
             "manifest_a_sha256":file_hash(fa/"manifest.json"),"manifest_b_sha256":file_hash(fb/"manifest.json")}
        if key in refs:
            p,h=refs[key];ref,actual=load_plane(p)
            if actual!=h or ref.shape!=x.shape or np.any((ref>0)&~ra):raise ValueError("Reference changed or outside ROI")
            row["reference"]={}
            for name,labels in (("a",x),("b",y)):
                d,pix,flags=diagnose(ref,labels)
                row["reference"][name]=d
                Image.fromarray(COLORS[pix]).save(folder/(name+"_reference_errors.png"))
                table_csv(folder/(name+"_object_flags.csv"),flags)
        write_json(folder/"comparison.json",row);rows.append(row)
    check_inputs(locked)
    if any(file_hash(p)!=h for p,h in refs.values()):raise ValueError("Reference changed during comparison")
    summary=[]
    for rep in sorted({c["replicate"] for c in a["cases"]}):
        subset=[r for r in rows if r["replicate"]==rep];expected=sum(c["replicate"]==rep for c in a["cases"])
        summary.append({"replicate":rep,"expected":expected,"matched":len(subset),"complete":len(subset)==expected,
                        "mean_dice_agreement":mean(r["agreement"]["dice_agreement"] for r in subset) if len(subset)==expected else None})
    table_csv(out/"field_metrics.csv",[{"case":r["case"],"group":r["group"],"replicate":r["replicate"],"field":r["field"],**m} for r in rows for m in r["metrics"]])
    table_csv(out/"replicate_agreement.csv",summary)
    report={"status":"review_required" if not failures else "incomplete","assay":assay,"rows":rows,"failures":failures,"replicates":summary,
            "legend":{"0":"background","1":"agreement","2":"A only","3":"B only"},
            "limitations":"A/B agreement is not accuracy. Reference errors apply to primary instance masks only; no proof of biological classification. Independent references require user attestation; no tuning or automatic promotion. Empty mask agreement is 1, inspect counts."}
    write_json(out/"comparison.json",report);return report
