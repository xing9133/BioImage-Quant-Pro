"""Standalone advanced commands for local AI, evaluation and comparison."""
import argparse
from dataclasses import replace
import io
import json
import time
from pathlib import Path
from importlib.metadata import version
import numpy as np
import tifffile
from PIL import Image
from .core import Parameters,TranswellColor,measure_labels
from .segmentation import ENGINES,boundaries
from .workspace import load_rgb,digest,write_json
from .quality import evaluate
from . import __version__

def read_scalar(path):
    raw=Path(path).read_bytes()
    with tifffile.TiffFile(io.BytesIO(raw)) as tif:
        if len(tif.series)!=1 or tif.series[0].axes!="YX":raise ValueError("Require single YX TIFF series")
        a=tif.series[0].asarray()
    if a.ndim!=2 or a.dtype not in (np.uint8,np.uint16):raise ValueError("Require 8/16-bit grayscale")
    return a,digest(raw)

def read_labels(path):
    a=tifffile.imread(path)
    if a.ndim!=2 or a.dtype.kind not in "iu" or np.any(a<0):raise ValueError("Require nonnegative integer YX labels")
    return a

def export_ai(path,output,engine,model,device="cpu",min_area=15):
    from .ai import cellpose_segment,stardist_segment
    if engine=="cellpose":
        image,source_hash=load_rgb(path)
        labels,meta=cellpose_segment(image,model,device=device,min_area=min_area)
    elif engine=="stardist":
        if device!="cpu":raise ValueError("StarDist adapter is CPU-only")
        image,source_hash=read_scalar(path)
        labels,meta=stardist_segment(image,model,min_area=min_area)
    else:raise ValueError("Unknown AI engine")
    output=Path(output);output.mkdir(parents=True,exist_ok=False)
    objects,metrics=measure_labels(labels,Parameters())
    tifffile.imwrite(output/"labels.tif",labels)
    write_json(output/"objects.json",objects)
    record={"schema":1,"software_version":__version__,"source_sha256":source_hash,"source_name":Path(path).name,"shape":list(image.shape),"dtype":str(image.dtype),"algorithm":meta,"metrics":metrics,"reviewed":False,"warnings":["Experimental adapter; not validated cell counts.","Area units in pixels; no calibration assumed."],"outputs":{p.name:digest(p.read_bytes()) for p in output.iterdir()}}
    write_json(output/"manifest.json",record)
    return record

def compare(path,output,reference=None,threshold=.15,min_area=20,seed_distance=8,params=None):
    image,source_hash=load_rgb(path)
    ref=read_labels(reference) if reference else None
    if ref is not None and ref.shape!=image.shape[:2]:raise ValueError("Reference shape mismatch")
    output=Path(output);output.mkdir(parents=True,exist_ok=False)
    base=params if params is not None else Parameters(threshold,min_area,seed_distance=seed_distance)
    rows=[]
    for engine in ENGINES:
        for split in (False,True):
            p=replace(base,engine=engine,watershed=split)
            start=time.perf_counter()
            r=TranswellColor().analyze(image,p)
            elapsed=time.perf_counter()-start
            name=r.algorithm
            tifffile.imwrite(output/(name+".tif"),r.labels)
            overlay=image.copy();overlay[boundaries(r.labels)]=[0,255,0]
            Image.fromarray(overlay).save(output/(name+".png"))
            rows.append({"algorithm":name,"parameters":r.parameters,"effective_parameters":r.effective_parameters,"metrics":r.metrics,"elapsed_seconds":elapsed,"reference_metrics":evaluate(ref,r.labels) if ref is not None else None})
    write_json(output/"comparison.json",{"schema":1,"software_version":__version__,"source_sha256":source_hash,"reference_sha256":digest(Path(reference).read_bytes()) if reference else None,"dependencies":{p:version(p) for p in ("numpy","scipy","scikit-image","opencv-python-headless")},"results":rows,"warning":"No algorithm winner without a validated independent reference; do not optimize against group effects.","outputs":{p.name:digest(p.read_bytes()) for p in output.iterdir()}})
    return rows

def main():
    p=argparse.ArgumentParser(description="Advanced research image segmentation")
    sub=p.add_subparsers(dest="command",required=True)
    a=sub.add_parser("ai");a.add_argument("image");a.add_argument("--output",required=True);a.add_argument("--engine",choices=["cellpose","stardist"],required=True);a.add_argument("--model",required=True);a.add_argument("--device",choices=["cpu","cuda"],default="cpu");a.add_argument("--min-area",type=int,default=15)
    c=sub.add_parser("compare");c.add_argument("image");c.add_argument("--output",required=True);c.add_argument("--reference");c.add_argument("--threshold",type=float,default=.15);c.add_argument("--min-area",type=int,default=20);c.add_argument("--seed-distance",type=int,default=8)
    e=sub.add_parser("evaluate");e.add_argument("reference");e.add_argument("prediction")
    args=p.parse_args()
    if args.command=="ai":result=export_ai(args.image,args.output,args.engine,args.model,args.device,args.min_area)
    elif args.command=="compare":result=compare(args.image,args.output,args.reference,args.threshold,args.min_area,args.seed_distance)
    else:result=evaluate(read_labels(args.reference),read_labels(args.prediction))
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=="__main__":main()
