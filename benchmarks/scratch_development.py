"""Retrospective development-set comparison. No independent test claim.
All modes use same decoded image and reference. No per-field parameter search.
"""
import json,io,hashlib,urllib.request,zipfile
from pathlib import Path
from statistics import mean,median
import numpy as np
from PIL import Image
from bioimage_quant.cell_assays import scratch
from bbbc019_scratch import URLS,EXPECTED,SETTINGS,pair_members

MODES=("fixed","multiscale","gradient","entropy","robust_texture")
DATASETS=("Melanoma","HEK293","MDCK")
def evaluate_archive(name,raw,modes=MODES):
    rows=[];failures=[]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        pairs=pair_members(z.namelist())
        for src,mask in pairs:
            try:
                with Image.open(io.BytesIO(z.read(src))) as im:
                    if im.mode=="RGB":a=np.array(im.convert("L"))
                    elif im.mode in ("L","I;16","I;16L","I;16B"):
                        a=np.array(im);a=a.astype(np.uint16) if a.dtype.itemsize==2 else a
                    else:raise ValueError("Unsupported image mode")
                with Image.open(io.BytesIO(z.read(mask))) as im:ref=np.array(im.convert("L"))
                if not set(np.unique(ref)).issubset({0,1,255}):raise ValueError("Reference must be binary")
                ref=ref==0
                if a.shape!=ref.shape:raise ValueError("Reference shape mismatch")
                row={"image":src,"reference":mask,"shape":list(a.shape),"reference_fraction":float(ref.mean()),"results":{}}
                for mode in modes:
                    try:
                        res=scratch(a,**SETTINGS,mode=mode)
                        pred=res.labels>0
                        aa,bb,ii=int(ref.sum()),int(pred.sum()),int((ref&pred).sum())
                        row["results"][mode]={"dice":2*ii/(aa+bb) if aa+bb else 1.,
                          "iou":ii/(aa+bb-ii) if aa+bb-ii else 1.,"area_error_pp":100*(bb-aa)/ref.size,
                          "predicted_fraction":float(pred.mean()),"false_negative_pixels":aa-ii,"false_positive_pixels":bb-ii,
                          "qc":res.extra.get("adaptive_info")}
                    except Exception as exc:failures.append({"image":src,"mode":mode,"error":str(exc)})
                rows.append(row)
            except Exception as exc:failures.append({"image":src,"error":str(exc)})
    summaries={}
    for mode in modes:
        rr=[r["results"][mode] for r in rows if mode in r["results"]]
        if rr:summaries[mode]={"evaluated":len(rr),"mean_dice":mean(x["dice"] for x in rr),"median_dice":median(x["dice"] for x in rr),
                              "mean_absolute_area_error_pp":mean(abs(x["area_error_pp"]) for x in rr),
                              "near_full_or_empty":sum(x["predicted_fraction"]>.95 or x["predicted_fraction"]<.005 for x in rr)}
        else:summaries[mode]={"evaluated":0}
    return {"dataset":name,"sha256":hashlib.sha256(raw).hexdigest(),"expected":EXPECTED[name],"paired":len(pairs),"summary":summaries,"rows":rows,"failures":failures}

def main():
    datasets=[]
    for name in DATASETS:
        try:
            req=urllib.request.Request(URLS[name],headers={"User-Agent":"BioImage-Quant-Pro research benchmark"})
            with urllib.request.urlopen(req,timeout=45) as response:raw=response.read(150000001)
            if len(raw)>150000000:raise ValueError("Archive exceeds download budget")
            datasets.append(evaluate_archive(name,raw))
        except Exception as exc:datasets.append({"dataset":name,"error":str(exc),"summary":{}})
    report={"status":"retrospective_development_only","source":"https://bbbc.broadinstitute.org/BBBC019",
            "license":"CC BY 3.0","settings":SETTINGS,"modes":MODES,"datasets":datasets,
            "limitations":"Previously viewed reference results; no holdout, promotion, per-image selection or prospective accuracy claim."}
    Path("scratch_development_report.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps([{k:v for k,v in d.items() if k not in ("rows","failures")} for d in datasets],indent=2))
    if any(d.get("failures") or any(d["summary"].get(m,{}).get("evaluated")!=EXPECTED[d["dataset"]] for m in MODES) for d in datasets):raise SystemExit(2)

if __name__=="__main__":main()
