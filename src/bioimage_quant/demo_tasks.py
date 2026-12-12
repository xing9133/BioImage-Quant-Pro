"""Deterministic synthetic practice cases. Never research data."""
import json
from pathlib import Path
import numpy as np
from PIL import Image
import tifffile

def create_demo(folder,assay):
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=False)
    case={"group":"SYNTHETIC_DEMO","replicate":"DEMO_R1","field":"1"}
    y,x=np.ogrid[:256,:320]
    if assay=="transwell":
        a=np.full((256,320,3),235,np.uint8)
        for cy in (40,90,140,190):
            for cx in (40,90,140,190,240,290):a[(x-cx)**2+(y-cy)**2<=36]=[145,30,155]
        p=folder/"SYNTHETIC_transwell.png";Image.fromarray(a).save(p)
        settings={"count_method":"regions","parameters":{"threshold":.15,"min_area":20,"watershed":False}}
    elif assay=="edu":
        d=np.zeros((256,320),np.uint16);s=d.copy()
        for i,cx in enumerate((40,90,140,190,240,290)):
            mask=(x-cx)**2+(y-100)**2<=100;d[mask]=6000
            if i<3:s[mask]=4000
        p=folder/"SYNTHETIC_DAPI.tif";q=folder/"SYNTHETIC_EdU.tif";tifffile.imwrite(p,d);tifffile.imwrite(q,s)
        case["signal"]=str(q.resolve());settings={"nuclear_threshold":1000,"positive_threshold":1000,"min_area":20,"watershed":False}
    elif assay=="microglia":
        a=np.zeros((256,320),np.uint16);a[120:136,152:168]=6000;a[126:130,90:230]=6000;a[60:200,158:162]=6000
        p=folder/"SYNTHETIC_IBA1.tif";tifffile.imwrite(p,a)
        settings={"threshold":1000,"min_area":20,"soma_radius":4,"sholl_step_px":10,"sholl_max_px":60,"pixel_size_um":.5}
    else:raise ValueError("Unknown demo")
    case["image"]=str(p.resolve())
    job={"schema":1,"assay":assay,"settings":settings,"cases":[case]}
    (folder/"job.json").write_text(json.dumps(job,indent=2),encoding="utf-8")
    (folder/"READ_ME.txt").write_text("SYNTHETIC PRACTICE DATA ONLY. Not for publication or biological conclusions.\n",encoding="utf-8")
    return job
