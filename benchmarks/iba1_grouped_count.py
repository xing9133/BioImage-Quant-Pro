"""ACCT public grouped-field count benchmark, exploratory only.
No parameter search. 23 focal-plane PNGs, 10 manual ImageJ multipoint files.
MIP is an explicit derived 2D count input; not native intensity or 3D morphology.
Source: Kataras et al. Sci Rep 13, 8213 (2023), DOI 10.1038/s41598-023-34943-w.
"""
import io,json,hashlib,re
from pathlib import Path
from urllib.parse import quote
from statistics import mean,median
import numpy as np
from PIL import Image
from roifile import ImagejRoi,ROI_TYPE
from iba1_public_audit import get,API,REPO,CAP
from bioimage_quant.microglia import morphology

SETTINGS={"threshold":100,"min_area":20,"soma_radius":3,"seed_distance":12,"sholl_step_px":5,"sholl_max_px":50}
def group_key(path):
    m=re.search(r"^(.*-F\d+)[a-z]+_XY\d+_Z\d+_T\d+_C\d+",Path(path).name)
    if not m:raise ValueError("Unrecognized field identity: "+path)
    return m.group(1)

def verified_blob(item):
    raw=get("https://raw.githubusercontent.com/"+REPO+"/main/"+quote(item["path"],safe="/"),CAP)
    if hashlib.sha1(("blob "+str(len(raw))+"\0").encode()+raw).hexdigest()!=item["sha"]:raise ValueError("Blob changed")
    return raw

def main():
    report={"schema":1,"status":"exploratory_grouped_count_comparison","source":"https://github.com/"+REPO,"settings":SETTINGS,
            "projection":"explicit maximum intensity over supplied focal planes; no registration or intensity interpretation",
            "reference":"one ImageJ multipoint file per grouped field, not instance masks","rows":[],"failures":[]}
    try:
        tree=json.loads(get(API,4_000_000))
        if tree.get("truncated"):raise ValueError("Truncated tree")
        items=[x for x in tree["tree"] if x["type"]=="blob"]
        planes=[x for x in items if x["path"].startswith("Validation_data/") and x["path"].endswith(".png")]
        refs=[x for x in items if x["path"].startswith("Validation_Hand_Counts/") and x["path"].endswith(".roi")]
        groups={}
        for p in planes:groups.setdefault(group_key(p["path"]),[]).append(p)
        refgroups={}
        for p in refs:
            key=group_key(p["path"])
            if key in refgroups:raise ValueError("Duplicate reference group")
            refgroups[key]=p
        if len(planes)!=23 or len(groups)!=10 or set(groups)!=set(refgroups) or any(len(g) not in (2,3) for g in groups.values()):
            raise ValueError("Unexpected archive mapping: "+str({k:len(v) for k,v in groups.items()}))
        report["tree_sha"]=tree["sha"];report["matched_groups"]=len(groups);report["matched_planes"]=len(planes)
        for key,ps in sorted(groups.items()):
            try:
                arrays=[];sources=[]
                for p in sorted(ps,key=lambda x:x["path"]):
                    raw=verified_blob(p)
                    with Image.open(io.BytesIO(raw)) as im:
                        if im.mode!="L" or getattr(im,"n_frames",1)!=1:raise ValueError("Expected native 8-bit grayscale plane")
                        a=np.array(im)
                    arrays.append(a);sources.append({"path":p["path"],"sha256":hashlib.sha256(raw).hexdigest()})
                if any(a.shape!=arrays[0].shape for a in arrays):raise ValueError("Plane dimensions differ")
                ref=refgroups[key];raw=verified_blob(ref)
                roi=ImagejRoi.frombytes(raw)
                if roi.roitype!=ROI_TYPE.POINT:raise ValueError("Reference is not point ROI")
                coords=np.asarray(roi.coordinates())
                if coords.ndim!=2 or coords.shape[1]!=2 or not len(coords) or not np.isfinite(coords).all():raise ValueError("Invalid points")
                n=len(coords);h,w=arrays[0].shape
                if np.any(coords[:,0]<0) or np.any(coords[:,0]>=w) or np.any(coords[:,1]<0) or np.any(coords[:,1]>=h):raise ValueError("Reference point coordinates outside cropped field")
                if len(np.unique(coords,axis=0))!=n:raise ValueError("Duplicate reference points")
                projection=np.maximum.reduce(arrays)
                res=morphology(projection,**SETTINGS)
                count=res.metrics["candidate_cell_count"]
                report["rows"].append({"field":key,"planes":sources,"reference_path":ref["path"],"reference_sha256":hashlib.sha256(raw).hexdigest(),
                    "reference_point_count":n,"candidate_profiles":count,"complete_profiles":res.metrics["complete_cell_count"],
                    "signed_count_error":count-n,"absolute_count_error":abs(count-n),"absolute_relative_error_percent":100*abs(count-n)/n,
                    "projection_p01_p99":[float(v) for v in np.percentile(projection,[1,99])]})
            except Exception as exc:report["failures"].append({"field":key,"error":type(exc).__name__+": "+str(exc)})
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)
    rr=report["rows"]
    report["evaluated_fields"]=len(rr)
    report["mean_absolute_count_error"]=mean(r["absolute_count_error"] for r in rr) if rr else None
    report["median_absolute_relative_error_percent"]=median(r["absolute_relative_error_percent"] for r in rr) if rr else None
    report["limitations"]="Group key matched by published filenames. Physical registration not independently verified. Same public data examined previously; descriptive comparison only. Manual points are counts, not morphology masks. MIP not authors' exact classifier procedure. No independent animal-level accuracy or automatic acceptance."
    Path("iba1_grouped_report.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps({**report,"rows":[{k:v for k,v in row.items() if k!="planes"} for row in rr]},indent=2))
    if len(rr)!=10 or report.get("failures") or report.get("error"):raise SystemExit(2)
if __name__=="__main__":main()
