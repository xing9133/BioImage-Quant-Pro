"""Opt-in public-model runtime check, not redistribution or general biological validation."""
import io,json,zipfile,hashlib,sys,tempfile,urllib.request,time
from pathlib import Path
import numpy as np
from bbbc039_nuclei import download,index,split_names,fixture,summary
from bioimage_quant.ai import stardist_segment,cellpose_segment
from bioimage_quant.quality import evaluate

def get(url,path,limit):
    n=0
    with urllib.request.urlopen(url,timeout=90) as r,path.open("wb") as f:
        for block in iter(lambda:r.read(1024*1024),b""):
            n+=len(block)
            if n>limit:raise ValueError("Model download budget exceeded")
            f.write(block)
def main(engine):
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)
        if engine=="stardist":
            z=p/"model.zip";get("https://github.com/stardist/stardist-models/releases/download/v0.1/python_2D_versatile_fluo.zip",z,100_000_000)
            if hashlib.sha256(z.read_bytes()).hexdigest()!="4ad678d0758eed6e55625f1b5ae30771e59adb79f1239e09b9772eac8846c3dd":raise ValueError("Official model archive hash mismatch")
            model=p/"model";model.mkdir()
            with zipfile.ZipFile(z) as archive:
                for name in ("config.json","weights_best.h5","thresholds.json"):
                    matches=[n for n in archive.namelist() if Path(n).name==name]
                    if len(matches)!=1:raise ValueError("Unexpected archive layout")
                    (model/name).write_bytes(archive.read(matches[0]))
        elif engine=="cellpose":
            model=p/"cpsam";get("https://huggingface.co/mouseland/cellpose-sam/resolve/main/cpsam",model,1_500_000_000)
        else:raise ValueError("Unknown engine")
        raw={k:download(k) for k in ("images","masks","metadata")}
        rows=[]
        with zipfile.ZipFile(io.BytesIO(raw["images"])) as iz,zipfile.ZipFile(io.BytesIO(raw["masks"])) as mz,zipfile.ZipFile(io.BytesIO(raw["metadata"])) as dz:
            images=index(iz,{".tif",".tiff"});masks=index(mz,{".png"});splits=split_names(dz,set(images))
            # Predeclared first 5 test images for StarDist, first 1 for heavyweight Cellpose.
            # Smoke subset only; no extrapolation to full test set.
            for k in sorted(splits["test"])[:5 if engine=="stardist" else 1]:
                a,ref=fixture(iz,mz,images,masks,k);start=time.perf_counter()
                if engine=="stardist":labels,meta=stardist_segment(a,model,min_area=20)
                else:
                    lo,hi=np.percentile(a,(1,99.8))
                    if hi<=lo:raise ValueError("Constant image")
                    u=np.round(np.clip((a.astype(float)-lo)/(hi-lo),0,1)*255).astype(np.uint8)
                    rgb=np.repeat(u[...,None],3,axis=2)
                    labels,meta=cellpose_segment(rgb,model,device="cpu",min_area=20)
                rows.append({"image":k,"seconds_including_model_load":time.perf_counter()-start,"metadata":meta,**evaluate(ref,labels)})
        report={"engine":engine,"source":"BBBC039 predeclared smoke subset, not independent full benchmark; model training overlap unverified","summary":summary(rows),"rows":rows}
        Path(engine+"-cpu-report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
        print(json.dumps(report,indent=2))
if __name__=="__main__":main(sys.argv[1])
