"""Standalone Western blot and manual spine annotation jobs."""
import argparse,json
from pathlib import Path
from PIL import Image,ImageDraw
from openpyxl import Workbook
from .assay_runner import load_plane,table_csv,visualize
from .workspace import digest,write_json,now
from .reporting import _table
from .western import quantify_bands,normalize
from .golgi import spine_annotations
from . import __version__
import numpy as np

def run(config,output):
    if config.get("schema")!=1:raise ValueError("Unsupported schema")
    image,h=load_plane(config["image"],config.get("image_channel"))
    assay=config["assay"];tables={}
    display=Image.fromarray(visualize(image,np.zeros(image.shape,np.int32)))
    draw=ImageDraw.Draw(display)
    if assay=="western":
        rows=quantify_bands(image,config["bands"],config.get("polarity","dark"),config.get("saturation_limit",.01))
        ratios=normalize(rows,config.get("ratios",[]))
        tables={"Bands":rows,"Ratios":ratios}
        for b in rows:
            draw.rectangle(b["roi"],outline=(70,220,130),width=2);draw.rectangle(b["background_roi"],outline=(230,170,55),width=2)
            draw.text(tuple(b["roi"][:2]),b["band_id"],fill=(255,255,255))
    elif assay=="spines":
        rows,marks=spine_annotations(image.shape,config["traces"],config["pixel_size_um"])
        tables={"Segments":rows,"Spines":marks}
        for t in config["traces"]:draw.line([tuple(p) for p in t["polyline"]],fill=(70,220,130),width=2)
        for m in marks:
            x,y=m["x_px"],m["y_px"];draw.ellipse((x-2,y-2,x+2,y+2),outline=(255,170,30),width=1)
    else:raise ValueError("Unknown job")
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    write_json(out/"job.json",config);display.save(out/"annotation_overlay.png")
    wb=Workbook();wb.remove(wb.active)
    for name,rows in tables.items():
        ws=wb.create_sheet(name);headers=list(dict.fromkeys(k for r in rows for k in r))
        if headers:_table(ws,headers,[[json.dumps(r[k]) if isinstance(r.get(k),(list,dict)) else r.get(k) for k in headers] for r in rows])
        else:ws.append(["No rows"])
        table_csv(out/(name.lower()+".csv"),rows)
    _table(wb.create_sheet("Notes"),["item","value"],[["status","Manual ROI/trace measurements; not independently validated."],["western","Linear unsaturated source exposure required; ratios within same lane only; no automatic between-membrane normalization."],["spines","Manual spine classes; 2D density per traced length; no automatic classification."],["replicates","No automatic inference of biological independence."]])
    with (out/"results.xlsx").open("xb") as f:wb.save(f)
    write_json(out/"manifest.json",{"schema":1,"assay":assay,"software_version":__version__,"source_sha256":h,"source_path":str(Path(config["image"]).resolve()),"shape":list(image.shape),"dtype":str(image.dtype),"utc":now(),"outputs":{p.name:digest(p.read_bytes()) for p in out.iterdir()}})
    return tables

def main():
    p=argparse.ArgumentParser();p.add_argument("job");p.add_argument("--output",required=True);a=p.parse_args()
    run(json.loads(Path(a.job).read_text(encoding="utf-8")),a.output)
if __name__=="__main__":main()
