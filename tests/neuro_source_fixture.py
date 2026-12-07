"""Synthetic native-plane fiber and touching puncta fixtures."""
import numpy as np
import tifffile
FIBER_SOURCE="""import numpy as np
from scipy import ndimage as ndi
def segment(rgb, eligible):
    assert rgb.dtype == np.uint16
    return ndi.label((rgb>=10000)&eligible,structure=np.ones((3,3),bool))[0]
"""
PUNCTA_SOURCE="""import numpy as np
from scipy import ndimage as ndi
def segment(rgb, eligible):
    assert rgb.dtype == np.uint16
    a=ndi.label((rgb==20000)&eligible,structure=np.ones((3,3),bool))[0]
    b=ndi.label((rgb==11000)&eligible,structure=np.ones((3,3),bool))[0]
    return np.where(a>0,a,np.where(b>0,b+a.max(),0))
"""
def make_neuro_job(root,assay):
    cases=[];lines=["group,replicate,field,partition,mask"]
    for i,part in enumerate(("calibration","test")):
        a=np.zeros((64,64),np.uint16);m=np.zeros_like(a)
        x=14+i*3
        if assay=="neurite":
            a[26:35,10:48]=20000;a[10:26,x]=11000;a[35:51,36]=11000
            m[a>0]=1
        else:
            # Touching spots with different native intensities; two instance IDs.
            a[10:14,x:x+4]=20000;a[10:14,x+4:x+8]=11000
            m[10:14,x:x+4]=1;m[10:14,x+4:x+8]=2
        p=root/f"image{i}.tif";q=root/f"mask{i}.tif"
        tifffile.imwrite(p,a);tifffile.imwrite(q,m)
        cases.append({"group":"SYNTHETIC","replicate":f"r{i}","field":"1","image":str(p)})
        lines.append(f"SYNTHETIC,r{i},1,{part},{q.name}")
    csv=root/"split.csv";csv.write_text("\n".join(lines),encoding="utf-8")
    return {"schema":1,"assay":assay,"settings":{"threshold":16000,"min_area":3,"pixel_size_um":.2},"cases":cases},csv
