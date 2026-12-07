"""Explicitly synthetic network with bright thick trunk and weak thin branches."""
import numpy as np
import tifffile

def make_mito_job(root):
    cases=[];lines=["group,replicate,field,partition,mask"]
    for i,part in enumerate(("calibration","test")):
        a=np.zeros((64,64),np.uint16);x=18+i*3
        a[26:35,10:48]=20000
        a[10:26,x]=11000
        a[35:51,36]=11000
        a[8:12,52:56]=18000
        ref=(a>=10000).astype(np.uint8)
        p=root/f"mito{i}.tif";m=root/f"ref{i}.tif"
        tifffile.imwrite(p,a);tifffile.imwrite(m,ref)
        cases.append({"group":"SYNTHETIC","replicate":f"r{i}","field":"1","image":str(p)})
        lines.append(f"SYNTHETIC,r{i},1,{m.name}".replace(f",1,{m.name}",f",1,{part},{m.name}"))
    csv=root/"split.csv";csv.write_text("\n".join(lines),encoding="utf-8")
    return {"schema":1,"assay":"mitochondria","settings":{"threshold":16000,"min_area":5,"pixel_size_um":.2},"cases":cases},csv

MITO_SOURCE="""import numpy as np
from scipy import ndimage as ndi

def segment(rgb, eligible):
    assert rgb.dtype == np.uint16 and rgb.ndim == 2
    return ndi.label((rgb >= 10000) & eligible, structure=np.ones((3,3),bool))[0]
"""
