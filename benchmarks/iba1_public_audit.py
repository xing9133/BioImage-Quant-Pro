"""Bounded public ACCT IBA1 source audit + native-plane smoke, NOT accuracy validation.
Kataras et al., Scientific Reports 13, 8213 (2023).
https://github.com/tkataras/ACCT-Data-Repository (repository GPL-3.0).
No raw image redistribution; manual counts refer to grouped focal planes.
"""
import json,io,hashlib,urllib.request
from pathlib import Path
from PIL import Image
import numpy as np
import tifffile
from bioimage_quant.microglia import morphology

REPO="tkataras/ACCT-Data-Repository"
API="https://api.github.com/repos/"+REPO+"/git/trees/main?recursive=1"
CAP=20_000_000
def get(url,limit):
    req=urllib.request.Request(url,headers={"User-Agent":"BioImage-Quant-Pro research benchmark"})
    with urllib.request.urlopen(req,timeout=45) as response:b=response.read(limit+1)
    if len(b)>limit:raise ValueError("Download exceeds budget")
    return b

def main():
    from urllib.parse import quote
    report={"source":"https://github.com/"+REPO,"status":"public_source_audit_only","reference_scope":"manual multipoint files correspond to grouped focal planes, not individual images","images":[]}
    try:
        tree=json.loads(get(API,4_000_000))
        if tree.get("truncated"):raise ValueError("Repository tree is truncated")
        files=[x for x in tree["tree"] if x["type"]=="blob"]
        images=[x for x in files if x["path"].startswith("Validation_data/") and Path(x["path"]).suffix.lower() in (".tif",".tiff",".png")]
        refs=[x for x in files if x["path"].startswith("Validation_Hand_Counts/")]
        report.update(tree_sha=tree["sha"],validation_image_paths=[x["path"] for x in images],manual_reference_paths=[x["path"] for x in refs])
        # Fixed, deterministic small sample; not selected on segmentation scores.
        for item in sorted(images,key=lambda x:x["path"])[:3]:
            row={"path":item["path"],"git_blob_sha":item["sha"]}
            try:
                if item.get("size",CAP+1)>CAP:raise ValueError("Image exceeds download cap")
                url="https://raw.githubusercontent.com/"+REPO+"/"+tree["sha"]+"/"+quote(item["path"],safe="/")
                # Tree SHA is not a commit; raw URLs use branch here, checked by git blob digest.
                url="https://raw.githubusercontent.com/"+REPO+"/main/"+quote(item["path"],safe="/")
                raw=get(url,CAP)
                if hashlib.sha1(("blob "+str(len(raw))+"\0").encode()+raw).hexdigest()!=item["sha"]:raise ValueError("Git blob changed since inventory")
                if Path(item["path"]).suffix.lower() in (".tif",".tiff"):
                    with tifffile.TiffFile(io.BytesIO(raw)) as t:
                        if len(t.series)!=1 or t.series[0].axes!="YX":raise ValueError("Not a native single YX plane")
                        a=t.series[0].asarray()
                else:
                    with Image.open(io.BytesIO(raw)) as im:
                        if im.mode!="L" or getattr(im,"n_frames",1)!=1:raise ValueError("Not a native grayscale plane")
                        a=np.array(im)
                result=morphology(a,threshold=100,min_area=20,soma_radius=3,seed_distance=12,sholl_step_px=5,sholl_max_px=50)
                row.update(status="computed_unreviewed",sha256=hashlib.sha256(raw).hexdigest(),shape=list(a.shape),dtype=str(a.dtype),
                           candidate_profiles=result.metrics["candidate_cell_count"],complete_profiles=result.metrics["complete_cell_count"])
            except Exception as exc:row.update(status="not_evaluated",error=type(exc).__name__+": "+str(exc))
            report["images"].append(row)
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)
    report["real_native_planes_computed"]=sum(r["status"]=="computed_unreviewed" for r in report["images"])
    report["independent_reference_fields_validated"]=0
    report["limitations"]="No image-specific manual reference mapping established; fixed raw threshold 100 for execution smoke only, no accuracy inference. No raw data bundled."
    Path("iba1_source_audit.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps(report,indent=2))
    if report.get("error") or not report["real_native_planes_computed"]:raise SystemExit(2)
if __name__=="__main__":main()
