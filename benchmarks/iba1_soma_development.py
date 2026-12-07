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
from bioimage_quant.soma_point_validation import point_scores
MODES=("fixed","distance_peaks","adaptive_peaks")
TOLERANCE=8.0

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
    report={"schema":1,"status":"retrospective_soma_development_only","modes":MODES,"point_tolerance_px":TOLERANCE,"source":"https://github.com/"+REPO,"settings":SETTINGS,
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
                if len(np.unique(coords,axis=0))!=n:raise ValueError(f"Duplicate reference points: {n} entries, {len(np.unique(coords,axis=0))} distinct XY; no automatic deduplication")
                projection=np.maximum.reduce(arrays)
                row={"field":key,"planes":sources,"reference_path":ref["path"],"reference_sha256":hashlib.sha256(raw).hexdigest(),"reference_point_count":n,"results":{}}
                for mode in MODES:
                    try:
                        res=morphology(projection,**SETTINGS,soma_mode=mode)
                        count=res.metrics["candidate_cell_count"]
                        centers=[(r["soma_center_x_px"],r["soma_center_y_px"]) for r in res.objects if r["soma_center_x_px"] is not None]
                        score=point_scores(coords,centers,TOLERANCE)
                        row["results"][mode]={"candidate_profiles":count,"profiles_without_center":count-len(centers),"signed_count_error":count-n,
                            "absolute_count_error":abs(count-n),"absolute_relative_error_percent":100*abs(count-n)/n,
                            "point_diagnostics":score}
                    except Exception as exc:report["failures"].append({"field":key,"mode":mode,"error":type(exc).__name__+": "+str(exc)})
                report["rows"].append(row)
            except Exception as exc:report["failures"].append({"field":key,"error":type(exc).__name__+": "+str(exc)})
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)
    rr=report["rows"]
    report["evaluated_fields"]=len(rr)
    report["summary"]={}
    for mode in MODES:
        rows=[r["results"][mode] for r in rr if mode in r["results"]]
        report["summary"][mode]={"evaluated":len(rows),"median_absolute_relative_error_percent":median(r["absolute_relative_error_percent"] for r in rows) if rows else None,
             "mean_absolute_count_error":mean(r["absolute_count_error"] for r in rows) if rows else None,
             "mean_point_f1":mean(r["point_diagnostics"]["point_f1"] for r in rows) if rows else None}
    report["limitations"]="Group key matched by published filenames. Physical registration not independently verified. Same public data examined previously; descriptive comparison only. Manual points are counts, not morphology masks. MIP not authors' exact classifier procedure. No independent animal-level accuracy or automatic acceptance."
    Path("iba1_soma_development_report.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps({k:v for k,v in report.items() if k!="rows"},indent=2))
    if len(rr)!=8 or any(v["evaluated"]!=8 for v in report["summary"].values()) or report.get("error"):raise SystemExit(2)
    if len(report["failures"])!=2 or any("Duplicate reference points" not in f["error"] for f in report["failures"]):raise SystemExit(2)
if __name__=="__main__":main()
