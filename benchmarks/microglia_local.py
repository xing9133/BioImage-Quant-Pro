"""Local reference-label evaluation; no patient or unpublished data upload.
JSON: {"settings":{...},"cases":[{"image": "...", "reference":"...", "soma":"...optional"}]}.
Use independent instance-label TIFFs; lock settings before test evaluation.
"""
import argparse,json
from pathlib import Path
from statistics import mean,median
import tifffile
from bioimage_quant.assay_runner import load_plane
from bioimage_quant.microglia import morphology
from bioimage_quant.quality import evaluate
from bioimage_quant.workspace import digest,write_json
from bioimage_quant import __version__

def run(config,out):
    rows=[];fails=[]
    for c in config["cases"]:
        try:
            a,h=load_plane(c["image"],c.get("image_channel"))
            soma,sh=load_plane(c["soma"]) if c.get("soma") else (None,None)
            ref=tifffile.imread(c["reference"])
            pred=morphology(a,soma_labels=soma,**config["settings"])
            rows.append({"image":Path(c["image"]).name,"source_sha256":h,"reference_sha256":digest(Path(c["reference"]).read_bytes()),"soma_sha256":sh,**evaluate(ref,pred.labels)})
        except Exception as ex:fails.append({"image":Path(c["image"]).name,"error":str(ex)})
    errs=[r["relative_count_error_percent"] for r in rows if r["relative_count_error_percent"] is not None]
    report={"software_version":__version__,"settings":config["settings"],"expected":len(config["cases"]),"evaluated":len(rows),"failures":fails,"mean_dice":mean(r["dice"] for r in rows) if rows else None,"mean_object_f1":mean(r["object_f1"] for r in rows) if rows else None,"median_count_error_percent":median(errs) if errs else None,"rows":rows,"limitation":"Instance segmentation only; branch length/Sholl agreement requires independent morphology reference."}
    write_json(out,report)
    return report
def main():
    p=argparse.ArgumentParser();p.add_argument("job");p.add_argument("--output",required=True);a=p.parse_args()
    r=run(json.loads(Path(a.job).read_text(encoding="utf-8")),Path(a.output))
    print(json.dumps({k:v for k,v in r.items() if k!="rows"},indent=2))
    if r["evaluated"]!=r["expected"] or not r["expected"]:raise SystemExit(2)
if __name__=="__main__":main()
