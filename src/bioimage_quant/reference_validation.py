"""Local, independent reference validation. No group-wise tuning or data upload."""
import argparse,csv,json,math
from pathlib import Path
from statistics import mean,median
import numpy as np
import tifffile
from .quality import evaluate
from .error_analysis import save_diagnostics
from .workspace import digest,write_json
from .assay_runner import run_job
from . import __version__

def agreement(reference,prediction):
    a,b=np.asarray(reference,dtype=float),np.asarray(prediction,dtype=float)
    if a.ndim!=1 or a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError("Finite paired scalar observations required")
    n=len(a)
    if not n:return {"n":0,"mae":None,"bias":None,"mape_percent":None,"icc_a1":None,"loa_lower":None,"loa_upper":None}
    d=b-a;nonzero=a!=0
    icc=None;sd=float(d.std(ddof=1)) if n>1 else None
    if n>1:
        # Two-way random effects absolute agreement, single measurement ICC(A,1).
        x=np.column_stack((a,b));grand=x.mean();subjects=x.mean(axis=1);raters=x.mean(axis=0)
        msr=2*np.sum((subjects-grand)**2)/(n-1);msc=n*np.sum((raters-grand)**2)
        mse=np.sum((x-subjects[:,None]-raters[None,:]+grand)**2)/(n-1)
        denom=msr+mse+2*(msc-mse)/n
        if denom>0:icc=float((msr-mse)/denom)
    bias=float(d.mean())
    return {"n":n,"mae":float(np.abs(d).mean()),"bias":bias,"mape_percent":float(100*np.mean(np.abs(d[nonzero]/a[nonzero]))) if nonzero.any() else None,"mape_nonzero_n":int(nonzero.sum()),"icc_a1":icc,"loa_lower":bias-1.96*sd if sd is not None else None,"loa_upper":bias+1.96*sd if sd is not None else None}

def run(config,reference_csv,output,metric):
    """Reference CSV: group,replicate,field,value[,mask]. Match exact case IDs.
    Scalar agreement is computed at the independent-repeat level using equal
    field weights, not by treating images as independent observations.
    """
    output=Path(output);reference_csv=Path(reference_csv)
    with reference_csv.open(encoding="utf-8-sig",newline="") as f:refs=list(csv.DictReader(f))
    def key(c):return tuple(c[k] for k in ("group","replicate","field"))
    index={}
    for r in refs:
        k=key(r)
        if k in index:raise ValueError("Duplicate reference ID")
        v=float(r["value"])
        if not math.isfinite(v):raise ValueError("Nonfinite reference")
        index[k]=(v,r.get("mask",""))
    if len(config["cases"])!=len(index) or {key(c) for c in config["cases"]}!=set(index):raise ValueError("Reference IDs must exactly match all planned cases")
    output.mkdir(parents=True,exist_ok=False)
    records,failures=run_job(config,output/"analysis")
    results={key(r):r for r in records};fields=[];by={};masks=[]
    for i,c in enumerate(config["cases"],1):
        k=key(c);ref,mask=index[k];r=results.get(k)
        pred=r["metrics"].get(metric) if r else None
        if type(pred) not in (int,float) or not math.isfinite(pred):pred=None
        fields.append({"group":k[0],"replicate":k[1],"field":k[2],"reference":ref,"prediction":pred,"error":pred-ref if pred is not None else None})
        by.setdefault(k[:2],[]).append((ref,pred))
        if mask and r:
            path=Path(mask)
            if not path.is_absolute():path=reference_csv.parent/path
            try:
                a=tifffile.imread(path);b=tifffile.imread(output/"analysis"/f"case_{i:05d}"/"labels.tif")
                masks.append({"group":k[0],"replicate":k[1],"field":k[2],"reference_sha256":digest(path.read_bytes()),**save_diagnostics(output/f"diagnostics_{i:05d}",a,b)})
            except Exception as ex:masks.append({"group":k[0],"replicate":k[1],"field":k[2],"error":str(ex)})
    reps=[]
    for (g,r),pairs in sorted(by.items()):
        complete=all(p is not None for _,p in pairs)
        reps.append({"group":g,"replicate":r,"expected_fields":len(pairs),"complete":complete,"reference":mean(a for a,_ in pairs),"prediction":mean(p for _,p in pairs) if complete else None})
    valid=[r for r in reps if r["complete"]]
    valid_masks=[r for r in masks if "dice" in r]
    report={"software_version":__version__,"assay":config["assay"],"metric":metric,"reference_csv_sha256":digest(reference_csv.read_bytes()),"settings":config["settings"],"expected_fields":len(fields),"valid_fields":sum(r["prediction"] is not None for r in fields),"expected_replicates":len(reps),"replicate_agreement":agreement([r["reference"] for r in valid],[r["prediction"] for r in valid]),"mask_fields_expected":sum(bool(v[1]) for v in index.values()),"mask_fields_evaluated":len(valid_masks),"mean_mask_dice":mean(r["dice"] for r in valid_masks) if valid_masks else None,"mean_mask_object_f1":mean(r["object_f1"] for r in valid_masks) if valid_masks else None,"fields":fields,"replicates":reps,"masks":masks,"failures":failures,"limitations":"Caller must lock parameters and supply independently annotated data; descriptive agreement does not establish biological validity. ICC(A,1) and Bland–Altman limits are based on complete independent replicate means. No automatic acceptance or confidence intervals."}
    write_json(output/"validation.json",report)
    return report

def main():
    p=argparse.ArgumentParser();p.add_argument("job");p.add_argument("reference_csv");p.add_argument("--metric",required=True);p.add_argument("--output",required=True);a=p.parse_args()
    r=run(json.loads(Path(a.job).read_text(encoding="utf-8")),a.reference_csv,a.output,a.metric)
    print(json.dumps({k:v for k,v in r.items() if k not in ("fields","replicates","masks")},ensure_ascii=False,indent=2))
    if r["expected_fields"]!=r["valid_fields"] or r["mask_fields_expected"]!=r["mask_fields_evaluated"]:raise SystemExit(2)
if __name__=="__main__":main()
