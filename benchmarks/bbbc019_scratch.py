"""Exploratory BBBC019v2 real-image baseline, fixed settings, no tuning.
CC BY 3.0: Petros Komoutsakos, Isaac P. Witz, Ilan Tsarfay, Assaf Zaritsky.
Ljosa et al. Nature Methods 2012; Zaritsky et al. BMC Bioinformatics 2013.
https://bbbc.broadinstitute.org/BBBC019
Reference white=cell foreground, black=cell-free gap (predeclared).
"""
import argparse,hashlib,io,json,urllib.request,zipfile
from pathlib import Path
from statistics import mean,median
import numpy as np
from PIL import Image
from bioimage_quant.cell_assays import scratch

EXPECTED={"TScratch":24,"SN15":54,"Melanoma":20,"Init":28,"HEK293":12,"MDCK":14}
URLS={n:f"https://data.broadinstitute.org/bbbc/BBBC019/{n}.zip" for n in EXPECTED}
SETTINGS={"threshold":.03,"window":15,"closing":3,"orientation":"vertical"}
def pair_members(names):
    from pathlib import PurePosixPath
    files=[PurePosixPath(n) for n in names if not n.endswith("/") and "__MACOSX" not in n]
    originals=[n for n in files if n.parent.name=="images" and n.suffix.lower() in (".tif",".tiff",".jpg",".jpeg",".bmp",".png")]
    masks=[n for n in files if n.parent.name=="manual" and n.suffix.lower()==".png"]
    pairs=[]
    for src in originals:
        matches=[m for m in masks if m.parent.parent==src.parent.parent and m.stem.lower()==src.stem.lower()+"_manual"]
        if len(matches)!=1:raise ValueError(f"Missing or ambiguous manual reference: {src}")
        pairs.append((str(src),str(matches[0])))
    if len({m for _,m in pairs})!=len(pairs):raise ValueError("Duplicate reference")
    return pairs
def evaluate_zip(name,raw):
    rows=[];failures=[]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        members=z.namelist();pairs=pair_members(members)
        print(name, "paired manual references:",len(pairs))
        for src,mask in pairs:
            try:
                with Image.open(io.BytesIO(z.read(src))) as im:
                    if im.mode in ("L","I;16","I;16L","I;16B"):
                        image=np.array(im);conversion=im.mode
                        if image.dtype.kind=="u" and image.dtype.itemsize==2:image=image.astype(np.uint16)
                    elif im.mode=="RGB":image=np.array(im.convert("L"));conversion="RGB_to_PIL_luminance"
                    else:raise ValueError(f"Unsupported original mode {im.mode}")
                with Image.open(io.BytesIO(z.read(mask))) as im:
                    ref=np.asarray(im.convert("L"))
                if not set(np.unique(ref)).issubset({0,1,255}):raise ValueError("Nonbinary reference")
                ref=ref==0
                if image.shape!=ref.shape:raise ValueError("Shape mismatch")
                pred=scratch(image,**SETTINGS).labels>0
                a,b=int(ref.sum()),int(pred.sum());i=int((ref&pred).sum())
                rows.append({"image":src,"reference":mask,"shape":list(image.shape),"source_conversion":conversion,"reference_gap_px2":a,"predicted_gap_px2":b,"dice":2*i/(a+b) if a+b else 1.,"iou":i/(a+b-i) if a+b-i else 1.,"area_absolute_error_px2":abs(a-b),"area_relative_error_percent":100*abs(a-b)/a if a else None})
            except Exception as exc:failures.append({"image":src,"error":str(exc)})
    return {"dataset":name,"sha256":hashlib.sha256(raw).hexdigest(),"expected_pairs":EXPECTED[name],"paired":len(pairs),"evaluated":len(rows),"archive_members":[n for n in members if "__MACOSX" not in n],"failures":failures,"mean_dice":mean(r["dice"] for r in rows) if rows else None,"median_dice":median(r["dice"] for r in rows) if rows else None,"rows":rows}
def main():
    p=argparse.ArgumentParser();p.add_argument("--output",default="bbbc019_report.json");p.add_argument("--local-dir");p.add_argument("--datasets",nargs="+",choices=tuple(EXPECTED),default=["TScratch","SN15"]);a=p.parse_args()
    sets=[]
    for name in a.datasets:
        url=URLS[name]
        try:
            if a.local_dir:raw=(Path(a.local_dir)/(name+".zip")).read_bytes()
            else:
                req=urllib.request.Request(url,headers={"User-Agent":"BioImage-Quant-Pro research benchmark"})
                with urllib.request.urlopen(req,timeout=45) as response:raw=response.read(150_000_001)
                if len(raw)>150_000_000:raise ValueError("Archive exceeds download budget")
            sets.append(evaluate_zip(name,raw))
        except Exception as exc:sets.append({"dataset":name,"error":f"{type(exc).__name__}: {exc}","evaluated":0})
    report={"source":"https://bbbc.broadinstitute.org/BBBC019","license":"CC BY 3.0","settings":SETTINGS,"reference_polarity":"black=gap, white=cell foreground","status":"exploratory fixed-parameter baseline; not held-out validation or paired closure assessment","datasets":sets}
    Path(a.output).write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps([{k:v for k,v in s.items() if k not in ("rows","archive_members","failures")} for s in sets],indent=2))
    if any(s["evaluated"]!=s.get("expected_pairs") for s in sets):raise SystemExit(2)
if __name__=="__main__":main()
