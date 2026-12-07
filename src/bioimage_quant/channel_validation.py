"""Independent binary channel-mask agreement for existing dual/triple fluorescence assays.
No instance identity, internalization, or biological co-expression inference.
"""
import csv
from pathlib import Path
from statistics import mean
import numpy as np
import tifffile
from .assay_runner import run_job
from .workspace import digest,write_json
LAYERS={"coloc":{"mask_a":"channel_a_mask","mask_b":"channel_b_mask"},
        "amyloid_spatial":{"mask_a":"labels","mask_b":"iba1_mask","mask_c":"cd68_mask"}}
def binary_scores(a,b):
    if a.shape!=b.shape:raise ValueError("Mask shape mismatch")
    n,m,i=int(a.sum()),int(b.sum()),int((a&b).sum())
    return {"dice":2*i/(n+m) if n+m else None,"iou":i/(n+m-i) if n+m-i else None,
            "reference_pixels":n,"predicted_pixels":m,"false_positive_pixels":m-i,"false_negative_pixels":n-i,
            "absolute_area_error_px2":abs(m-n)}
def binary_reference(path,region):
    a=tifffile.imread(path)
    if a.shape!=region.shape or a.dtype.kind not in "biu" or not set(np.unique(a)).issubset({0,1,255}):
        raise ValueError("Reference must be aligned binary 0/1 or 0/255 mask")
    a=a>0
    if np.any(a&~region):raise ValueError("Reference foreground outside eligible ROI")
    return a
def run(job,reference_csv,output):
    assay=job["assay"]
    if assay not in LAYERS:raise ValueError("Require coloc or amyloid_spatial")
    if any(job["settings"].get(k) is not None for k in ("source_plugin","pair_sources")):raise ValueError("Built-in jobs only")
    layers=LAYERS[assay];p=Path(reference_csv)
    def key(c):return tuple(c[k] for k in ("group","replicate","field"))
    with p.open(encoding="utf-8-sig",newline="") as f:rows=list(csv.DictReader(f))
    index={key(r):r for r in rows}
    if not rows or len(index)!=len(rows) or set(index)!={key(c) for c in job["cases"]}:raise ValueError("Exact unique field IDs required")
    from .sample_manager import columns
    req,opt=columns(assay,job["settings"])
    input_hashes={digest(Path(c[k]).read_bytes()) for c in job["cases"] for k in req+opt if c.get(k)}
    refs={}
    for k,r in index.items():
        if r.get("partition")!="test" or not all(r.get(q) for q in layers):raise ValueError("Independent test reference mask for each channel required")
        refs[k]={q:(p.parent/Path(r[q])).resolve() for q in layers}
    hashes={str(path):digest(path.read_bytes()) for rr in refs.values() for path in rr.values()}
    if input_hashes.intersection(hashes.values()):raise ValueError("Reference duplicates input")
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    records,failures=run_job(job,out/"analysis");results={key(r):r for r in records};evaluated=[]
    for i,c in enumerate(job["cases"],1):
        k=key(c)
        if k not in results:continue
        try:
            folder=out/"analysis"/f"case_{i:05d}"
            region=tifffile.imread(folder/"roi.tif")>0
            a={};b={}
            for q,layer in layers.items():
                path=refs[k][q]
                if digest(path.read_bytes())!=hashes[str(path)]:raise ValueError("Reference changed")
                a[q]=binary_reference(path,region)
                b[q]=tifffile.imread(folder/(layer+".tif"))>0
                if b[q].shape!=region.shape or np.any(b[q]&~region):raise ValueError("Invalid prediction ROI")
            def overlap(d,keys):
                return np.logical_and.reduce([d[q] for q in keys])
            pairs=[("ab",("mask_a","mask_b"))]
            if assay=="amyloid_spatial":pairs.extend((("ac",("mask_a","mask_c")),("bc",("mask_b","mask_c")),("abc",tuple(layers))))
            metrics={q:binary_scores(a[q],b[q]) for q in layers}
            for name,qs in pairs:metrics[name+"_overlap"]=binary_scores(overlap(a,qs),overlap(b,qs))
            n=int(region.sum())
            for d in metrics.values():
                d["absolute_area_error_percentage_points"]=100*d["absolute_area_error_px2"]/n
            evaluated.append({"group":k[0],"replicate":k[1],"field":k[2],"metrics":metrics})
        except Exception as ex:failures.append({"group":k[0],"replicate":k[1],"field":k[2],"error":str(ex)})
    expected={}
    for c in job["cases"]:expected[c["replicate"]]=expected.get(c["replicate"],0)+1
    complete={r for r,n in expected.items() if sum(x["replicate"]==r for x in evaluated)==n}
    summary={}
    if evaluated:
        for layer in evaluated[0]["metrics"]:
            by={}
            for r in evaluated:
                v=r["metrics"][layer]["dice"]
                if v is not None and r["replicate"] in complete:by.setdefault(r["replicate"],[]).append(v)
            summary[layer]={"mean_replicate_dice":mean(mean(v) for v in by.values()) if by else None,"valid_replicates":len(by)}
    report={"status":"review_required" if len(evaluated)==len(job["cases"]) else "incomplete","assay":assay,
            "fields":evaluated,"aggregate":summary,"failures":failures,"reference_hashes":hashes,
            "limitations":"Binary reference channel/overlap agreement only. Empty/empty Dice undefined. Only complete replicates contribute to aggregate Dice; undefined empty/empty fields omitted; inspect coverage. No proof of intracellular localization or cell-instance accuracy; no auto acceptance."}
    write_json(out/"channel_evaluation.json",report);return report
