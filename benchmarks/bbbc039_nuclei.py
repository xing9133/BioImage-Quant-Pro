"""BBBC039v1 CC0: Caicedo et al. 2018, Broad Bioimage Benchmark Collection.
Official validation split selects parameters; official test split is evaluated once.
First-channel connected equal-valued component decoding follows dataset description.
This evaluates nuclear segmentation only, not fluorescence-positive classification.
"""
import io,json,zipfile,hashlib,urllib.request,re
from pathlib import PurePosixPath,Path
from statistics import mean,median
import numpy as np
from PIL import Image
import tifffile
from skimage.measure import label
from skimage.filters import threshold_otsu
from bioimage_quant.core import Parameters
from bioimage_quant.segmentation import separate
from bioimage_quant.quality import evaluate
BASE="https://data.broadinstitute.org/bbbc/BBBC039/"
def download(name):
    with urllib.request.urlopen(BASE+name+".zip",timeout=60) as r:raw=r.read(150000001)
    if len(raw)>150000000:raise ValueError("Download limit exceeded")
    return raw
def stem(name):return PurePosixPath(name).stem.lower()
def index(z,extensions):
    d={}
    for n in z.namelist():
        p=PurePosixPath(n)
        if "__MACOSX" in n or p.name.startswith(".") or p.suffix.lower() not in extensions:continue
        k=stem(n)
        if k in d:raise ValueError("Duplicate image stem "+k)
        d[k]=n
    return d
def split_names(z,keys):
    splits={}
    for n in z.namelist():
        p=PurePosixPath(n)
        if "__MACOSX" in n or p.name.startswith(".") or p.suffix.lower() not in (".txt",".csv",".lst"):continue
        name=p.stem.lower()
        role="validation" if "valid" in name or re.search(r"(^|[_-])val($|[_-])",name) else "test" if "test" in name else "train" if "train" in name else None
        if role is None:continue
        raw=z.read(n).decode("utf-8-sig")
        found=set()
        for token in re.split(r'[\s,;"\']+',raw):
            k=stem(token.strip())
            if k in keys:found.add(k)
        if found:
            if role in splits:raise ValueError("Ambiguous split file "+role)
            splits[role]=found
    print("Metadata members:",z.namelist())
    print("Split counts:",{k:len(v) for k,v in splits.items()})
    if set(splits)!={"train","validation","test"} or set.union(*splits.values())!=keys or sum(map(len,splits.values()))!=len(keys):raise ValueError("Official splits not fully resolved; no random fallback")
    return splits
def fixture(iz,mz,images,masks,k):
    a=tifffile.imread(io.BytesIO(iz.read(images[k])))
    if a.ndim!=2 or a.dtype!=np.uint16:raise ValueError("Expected 16-bit YX")
    with Image.open(io.BytesIO(mz.read(masks[k]))) as im:ref=np.asarray(im)
    if ref.ndim!=3:raise ValueError("Expected color-encoded reference")
    ref=label(ref[:,:,0],background=0,connectivity=2).astype(np.int32)
    if ref.shape!=a.shape:raise ValueError("Shape mismatch")
    return a,ref
def predict(a,factor,seed):
    t=float(threshold_otsu(a))*factor
    return separate(a>t,Parameters(min_area=20,watershed=True,seed_distance=seed)),t
def summary(rows):
    re=[r["relative_count_error_percent"] for r in rows if r["relative_count_error_percent"] is not None]
    return {"n":len(rows),"mean_dice":mean(r["dice"] for r in rows),"mean_object_f1":mean(r["object_f1"] for r in rows),"median_relative_count_error_percent":median(re) if re else None,"mean_absolute_count_error":mean(r["absolute_count_error"] for r in rows)}
def main():
    raw={k:download(k) for k in ("images","masks","metadata")}
    with zipfile.ZipFile(io.BytesIO(raw["images"])) as iz,zipfile.ZipFile(io.BytesIO(raw["masks"])) as mz,zipfile.ZipFile(io.BytesIO(raw["metadata"])) as dz:
        images=index(iz,{".tif",".tiff"});masks=index(mz,{".png"})
        print("Images:",len(images),"Masks:",len(masks))
        if len(images)!=200 or set(images)!=set(masks):raise ValueError("Image/mask pairing mismatch")
        split=split_names(dz,set(images))
        candidates=[(f,s) for f in (.8,1.,1.2) for s in (6,10,14)]
        scores=[[] for _ in candidates]
        for k in sorted(split["validation"]):
            a,ref=fixture(iz,mz,images,masks,k)
            for i,(factor,seed) in enumerate(candidates):scores[i].append(evaluate(ref,predict(a,factor,seed)[0]))
        summaries=[{"factor":f,"seed_distance":s,**summary(rows)} for (f,s),rows in zip(candidates,scores)]
        chosen=max(range(len(scores)),key=lambda i:summaries[i]["mean_object_f1"])
        factor,seed=candidates[chosen]
        rows=[]
        for k in sorted(split["test"]):
            a,ref=fixture(iz,mz,images,masks,k);pred,t=predict(a,factor,seed)
            rows.append({"image":images[k],"threshold_raw":t,**evaluate(ref,pred)})
        report={"source":"https://bbbc.broadinstitute.org/BBBC039","license":"CC0","archive_sha256":{k:hashlib.sha256(v).hexdigest() for k,v in raw.items()},"splits":{k:sorted(v) for k,v in split.items()},"validation_candidates":summaries,"locked":{"factor":factor,"seed_distance":seed,"min_area":20},"test_summary":summary(rows),"test_rows":rows}
        Path("bbbc039_report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
        print(json.dumps({"locked":report["locked"],"test_summary":report["test_summary"]},indent=2))
if __name__=="__main__":main()
