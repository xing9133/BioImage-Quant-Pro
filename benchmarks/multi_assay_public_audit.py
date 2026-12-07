"""Bounded public-source execution and external-mask comparison, not scientific acceptance.
No downloads of user data, no raw image redistribution, no parameter search.
"""
import io,json,hashlib,zipfile,urllib.request
from pathlib import Path,PurePosixPath
from urllib.parse import quote,urlparse
import numpy as np
from PIL import Image
import tifffile
from bioimage_quant.lipid import lipid_fluorescence
from bioimage_quant.organelle import organelles
from bioimage_quant.cell_assays import stained
from bioimage_quant.core import Parameters
from skimage.morphology import skeletonize

MAX_FILE=40_000_000
MAX_ARCHIVE=180_000_000
EXT={".tif",".tiff",".png",".jpg",".jpeg",".bmp"}
def get(url,cap):
    req=urllib.request.Request(url,headers={"User-Agent":"BioImage-Quant-Pro research benchmark"})
    with urllib.request.urlopen(req,timeout=45) as response:b=response.read(cap+1)
    if len(b)>cap:raise ValueError("Download exceeds budget")
    return b
def meta(url):return json.loads(get(url,8_000_000))
def tree(repo):
    info=meta("https://api.github.com/repos/"+repo);branch=info["default_branch"]
    t=meta("https://api.github.com/repos/"+repo+"/git/trees/"+quote(branch,safe="")+"?recursive=1")
    if t.get("truncated"):raise ValueError("Truncated tree")
    return branch,t["sha"],[x for x in t["tree"] if x["type"]=="blob"]
def blob(repo,branch,item):
    if item.get("size",MAX_FILE+1)>MAX_FILE:raise ValueError("Blob exceeds budget")
    b=get("https://raw.githubusercontent.com/"+repo+"/"+quote(branch,safe="")+"/"+quote(item["path"],safe="/"),MAX_FILE)
    if hashlib.sha1(("blob "+str(len(b))+"\0").encode()+b).hexdigest()!=item["sha"]:raise ValueError("Git blob changed")
    return b
def plane(raw,path):
    if Path(path).suffix.lower() in (".tif",".tiff"):
        with tifffile.TiffFile(io.BytesIO(raw)) as t:
            if len(t.series)!=1 or t.series[0].axes!="YX":raise ValueError("Require single YX TIFF")
            if np.prod(t.series[0].shape)>16_000_000:raise ValueError("Pixel budget")
            a=t.series[0].asarray()
    else:
        with Image.open(io.BytesIO(raw)) as im:
            if im.mode!="L" or im.n_frames!=1:raise ValueError("Require native gray image")
            a=np.array(im)
    if a.dtype not in (np.uint8,np.uint16):raise ValueError("Require native uint8/16")
    return a
def rgb(raw):
    with Image.open(io.BytesIO(raw)) as im:
        if im.mode!="RGB" or im.n_frames!=1 or im.width*im.height>16_000_000:raise ValueError("Require single native RGB image <=16M")
        return np.array(im)
def row_base(path,raw,a):
    return {"path":path,"sha256":hashlib.sha256(raw).hexdigest(),"shape":list(a.shape),"dtype":str(a.dtype)}
def lipid(row):
    repo="maxBombrun/lipidDroplets";branch,sha,items=tree(repo);row["tree_sha"]=sha
    row["image_inventory"]=[{"path":x["path"],"size":x.get("size")} for x in items if Path(x["path"]).suffix.lower() in EXT][:150]
    # Published segmentation script identifies input plate directories and GFP* TIFFs as BODIPY.
    paths={x["path"]:x for x in items}
    items=[paths["Data/P01_F09_BODIPY.tif"]]
    row["eligible_paths"]=[x["path"] for x in items]
    for item in sorted(items,key=lambda x:x["path"])[:3]:
        try:
            raw=blob(repo,branch,item);a=plane(raw,item["path"]);r=row_base(item["path"],raw,a)
            ref_raw=blob(repo,branch,paths["Results/ProposedMethod_LDMask.tif"])
            external=plane(ref_raw,"Results/ProposedMethod_LDMask.tif")
            if a.shape!=external.shape or not set(np.unique(external)).issubset({0,1,255}):raise ValueError("External segmentation is not aligned binary mask")
            external=external>0;r["external_mask_sha256"]=hashlib.sha256(ref_raw).hexdigest();r["reference_kind"]="published algorithm output, not manual reference"
            r["native_percentiles"]={str(q):float(np.percentile(a,q)) for q in (0,1,50,95,99,100)}
            # Fixed native thresholds used only for execution smoke.
            r["modes"]={}
            for mode in ("fixed","local_contrast"):
                res=lipid_fluorescence(a,threshold=100,min_area=5,threshold_mode=mode)
                pred=res.labels>0;n=int(pred.sum());m=int(external.sum());i=int((pred&external).sum())
                r["modes"][mode]={"candidate_count":res.metrics["droplet_candidate_count"],"area_px2":n,"external_mask_area_px2":m,"dice_external_mask":2*i/(n+m) if n+m else None}
                del res,pred
            row["images"].append(r)
        except Exception as e:row["failures"].append({"path":item["path"],"error":str(e)})
def mito(row):
    repo="LMCF-IMG/Morphology_Yeast_Mitochondria";branch,sha,items=tree(repo);row["tree_sha"]=sha
    paths={x["path"]:x for x in items}
    p="alpha_WT_control_pro_02.tif";q="alpha_WT_control_SEG_02.tif"
    raw=blob(repo,branch,paths[p]);a=plane(raw,p);ref_raw=blob(repo,branch,paths[q]);ref=plane(ref_raw,q)
    if a.shape!=ref.shape or not set(np.unique(ref)).issubset({0,255,1}):raise ValueError("Reference must be aligned binary")
    r=row_base(p,raw,a);r["reference_sha256"]=hashlib.sha256(ref_raw).hexdigest()
    res=organelles(a,threshold=100,min_area=5);x=res.labels>0;y=ref>0
    n=int(x.sum());m=int(y.sum());i=int((x&y).sum())
    r.update(native_percentiles={str(q):float(np.percentile(a,q)) for q in (0,1,50,95,99,100)},predicted_area_px2=n,external_mask_area_px2=m,dice=2*i/(n+m) if n+m else 1.,iou=i/(n+m-i) if n+m-i else 1.,
             predicted_skeleton_pixels=int(skeletonize(x).sum()),external_mask_skeleton_pixels=int(skeletonize(y).sum()),
             reference_kind="external MitoSegNet output; not independent manual ground truth")
    from skimage.filters import threshold_otsu
    t=max(100.,float(threshold_otsu(a)))
    candidate=organelles(a,threshold=t,min_area=5);z=candidate.labels>0
    nn=int(z.sum());ii=int((z&y).sum())
    r["development_otsu"]={"threshold_raw":t,"area_px2":nn,"dice_external_mask":2*ii/(nn+m) if nn+m else None,"iou_external_mask":ii/(nn+m-ii) if nn+m-ii else None,"interpretation":"retrospective external algorithm comparison, not independent accuracy"}
    row["images"].append(r)
def colony(row):
    repo="Nima-Sarfaraz/SoftCount";branch,sha,items=tree(repo);row["tree_sha"]=sha
    items=[x for x in items if x["path"].startswith("examples/data/") and Path(x["path"]).suffix.lower() in EXT]
    row["eligible_paths"]=[x["path"] for x in items]
    for item in sorted(items,key=lambda x:x["path"])[:4]:
        try:
            raw=blob(repo,branch,item);a=rgb(raw);res=stained(a,Parameters(threshold=.15,min_area=100),assay="colony")
            row["images"].append({**row_base(item["path"],raw,a),"candidate_count":len(res.objects),"area_px2":int(np.count_nonzero(res.labels))})
        except Exception as e:row["failures"].append({"path":item["path"],"error":str(e)})
def transwell(row):
    m=meta("https://api.figshare.com/v2/articles/27244361")
    row["license"]=m.get("license");row["doi"]=m.get("doi");row["archive_inventory"]=[{k:f.get(k) for k in ("name","size","id")} for f in m["files"]]
    for f in m["files"]:
        if not f["name"].lower().endswith(".zip") or f["size"]>MAX_ARCHIVE:continue
        b=get("https://figshare.com/ndownloader/files/"+str(f["id"]),MAX_ARCHIVE);row["archive_sha256"]=hashlib.sha256(b).hexdigest()
        if f.get("computed_md5") and hashlib.md5(b).hexdigest()!=f["computed_md5"]:raise ValueError("Archive checksum mismatch")
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            # The published archive contains three inner ZIPs. Read in memory,
            # never extract arbitrary paths; bound member and total expansion.
            row["archive_members"]=[i.filename for i in z.infolist() if not i.is_dir()][:200]
            row["eligible_paths"]=[];budget=MAX_ARCHIVE;chosen_count={"migration":0,"invasion":0,"unclassified":0}
            for outer in sorted(z.infolist(),key=lambda i:i.filename):
                if outer.is_dir() or not outer.filename.lower().endswith(".zip"):continue
                if outer.file_size>budget:row["failures"].append({"path":outer.filename,"error":"Nested archive budget exceeded"});continue
                inner=z.read(outer);budget-=len(inner)
                with zipfile.ZipFile(io.BytesIO(inner)) as zz:
                    for item in sorted(zz.infolist(),key=lambda i:i.filename):
                        if item.is_dir() or Path(item.filename).suffix.lower() not in EXT or item.filename.startswith("__MACOSX/"):continue
                        name=outer.filename+"/"+item.filename;row["eligible_paths"].append(name)
                        keys=name.casefold()
                        kind="migration" if any(k in keys for k in ("migration","migrate","迁移")) else "invasion" if any(k in keys for k in ("invasion","invasive","侵袭")) else "unclassified"
                        if chosen_count[kind]>=3:continue
                        if item.file_size>MAX_FILE or item.file_size>budget:row["failures"].append({"path":name,"error":"Member budget exceeded"});continue
                        try:
                            raw=zz.read(item);budget-=len(raw);a=rgb(raw)
                            res=stained(a,Parameters(threshold=.15,min_area=20,watershed=True,seed_distance=8),assay="transwell")
                            row["images"].append({**row_base(name,raw,a),"assay_subtype":kind,"candidate_count":len(res.objects),"area_px2":int(np.count_nonzero(res.labels))})
                            chosen_count[kind]+=1
                        except Exception as e:row["failures"].append({"path":name,"error":str(e)})
        break
def main():
    rows=[]
    for id,source,kind,fn in [
        ("bodipy","https://github.com/maxBombrun/lipidDroplets","real_smoke",lipid),
        ("mitochondria","https://github.com/LMCF-IMG/Morphology_Yeast_Mitochondria","external_algorithm_comparison",mito),
        ("colony_soft_agar","https://github.com/Nima-Sarfaraz/SoftCount","real_smoke",colony),
        ("transwell","https://doi.org/10.1371/journal.pone.0311419.s004","real_smoke",transwell)]:
        row={"id":id,"source":source,"evidence_kind":kind,"images":[],"failures":[]}
        try:fn(row)
        except Exception as e:row["error"]=type(e).__name__+": "+str(e)
        row["computed"]=len(row["images"]);row["independent_reference_fields"]=0
        rows.append(row)
    report={"status":"source_audit_only","datasets":rows,"real_images_computed":sum(r["computed"] for r in rows),"independent_reference_fields":0,
            "limitations":"No threshold tuning. No raw data redistribution. Public examples are not blinded independent manual reference data. Soft agar is not adherent crystal-violet clonogenic validation; yeast mtGFP is not mammalian MitoTracker. No tissue or LC3 accuracy inferred."}
    Path("multi_assay_public_audit.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False),encoding="utf-8")
    print(json.dumps(report,indent=2,ensure_ascii=False))
    if not report["real_images_computed"]:raise SystemExit(2)
if __name__=="__main__":main()
