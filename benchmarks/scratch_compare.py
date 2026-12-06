"""TScratch calibration, SN15 cross-dataset evaluation. Previously seen baseline means
make this retrospective, not independent prospective validation. CC BY 3.0 BBBC019.
No parameter selection on SN15; compare published masks with identical polarity.
"""
import io,json,hashlib,urllib.request,zipfile
from pathlib import Path
from statistics import mean,median
import numpy as np
from PIL import Image
from bbbc019_scratch import URLS,pair_members,SETTINGS
from bioimage_quant.cell_assays import scratch
from bioimage_quant.scratch_adaptive import adaptive_gap

CANDIDATES=[{"mode":m,"window":w,"factor":f,"closing":7} for m in ("multiscale","gradient","entropy") for w in (15,31) for f in (.8,1.,1.2)]
def get(name):
    with urllib.request.urlopen(URLS[name],timeout=60) as r:raw=r.read(150000001)
    if len(raw)>150000000:raise ValueError("Download budget exceeded")
    return raw
def rows(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for src,mask in pair_members(z.namelist()):
            with Image.open(io.BytesIO(z.read(src))) as im:
                a=np.array(im.convert("L") if im.mode=="RGB" else im)
                if a.dtype.kind=="u" and a.dtype.itemsize==2:a=a.astype(np.uint16)
            with Image.open(io.BytesIO(z.read(mask))) as im:ref=np.asarray(im.convert("L"))==0
            if a.shape!=ref.shape:raise ValueError("Shape mismatch")
            methods={}
            for method in ("tscratch","multiCellSeg","topman"):
                name=src.split("/")[0]+"/"+method+"/"+Path(src).stem+"_"+method+".png"
                match=[n for n in z.namelist() if n.lower()==name.lower()]
                if len(match)==1:
                    with Image.open(io.BytesIO(z.read(match[0]))) as im:b=np.asarray(im.convert("L"))
                    if b.shape==ref.shape and set(np.unique(b)).issubset({0,1,255}):methods[method]=b==0
            yield src,a,ref,methods
def metric(ref,pred):
    a,b=int(ref.sum()),int(pred.sum());i=int((ref&pred).sum())
    return {"dice":2*i/(a+b) if a+b else 1.,"iou":i/(a+b-i) if a+b-i else 1.,"area_relative_error_percent":100*abs(a-b)/a if a else None,"reference_area":a,"predicted_area":b}
def summarize(rows):
    vals=[r["area_relative_error_percent"] for r in rows if r["area_relative_error_percent"] is not None]
    return {"n":len(rows),"mean_dice":mean(r["dice"] for r in rows),"median_dice":median(r["dice"] for r in rows),"mean_iou":mean(r["iou"] for r in rows),"median_area_error_percent":median(vals) if vals else None,"dice_ge_0.9":sum(r["dice"]>=.9 for r in rows),"dice_lt_0.5":sum(r["dice"]<.5 for r in rows)}
def main():
    cal=get("TScratch");scores=[[] for _ in CANDIDATES]
    for name,a,ref,_ in rows(cal):
        for j,p in enumerate(CANDIDATES):scores[j].append(metric(ref,adaptive_gap(a,**p)[0]))
    if any(len(r)!=24 for r in scores):raise ValueError("Incomplete calibration set")
    summaries=[{"params":p,**summarize(r)} for p,r in zip(CANDIDATES,scores)]
    best=max(range(len(scores)),key=lambda i:summaries[i]["mean_dice"]);chosen=CANDIDATES[best]
    # Lock before loading SN15.
    report={"source":"https://bbbc.broadinstitute.org/BBBC019","license":"CC BY 3.0","calibration":"TScratch 24","evaluation":"SN15 54 (retrospective; prior baseline exposed)","calibration_sha256":hashlib.sha256(cal).hexdigest(),"calibration_scores":summaries,"locked":chosen}
    del cal
    raw=get("SN15");report["evaluation_sha256"]=hashlib.sha256(raw).hexdigest()
    res={"fixed":[],"adaptive":[],"tscratch":[],"multiCellSeg":[],"topman":[]}
    for name,a,ref,methods in rows(raw):
        predictions={"fixed":scratch(a,**SETTINGS).labels>0,"adaptive":adaptive_gap(a,**chosen)[0],**methods}
        for k,b in predictions.items():res[k].append({"image":name,**metric(ref,b)})
    if len(res["fixed"])!=54 or len(res["adaptive"])!=54:raise ValueError("Incomplete evaluation set")
    report["summary"]={k:summarize(v) for k,v in res.items() if v};report["rows"]=res
    Path("scratch_compare.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({"locked":chosen,"summary":report["summary"]},indent=2))
if __name__=="__main__":main()
