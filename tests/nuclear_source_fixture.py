"""Synthetic native 16-bit nuclear input, independent repeat IDs."""
import numpy as np
import tifffile

def make_job(root,assay="if"):
    cases=[];lines=["group,replicate,field,partition,mask"]
    for i,part in enumerate(("calibration","test")):
        a=np.zeros((40,40),np.uint16);sig=a.copy();mask=np.zeros(a.shape,np.int32)
        x=3+i*3
        a[4:10,x:x+6]=12000;a[22:28,20:26]=18000
        sig[4:10,x:x+6]=42000;sig[22:28,20:26]=200
        mask[4:10,x:x+6]=1;mask[22:28,20:26]=2
        p=root/f"nucleus{i}.tif";s=root/f"signal{i}.tif";m=root/f"ref{i}.tif"
        for path,img in ((p,a),(s,sig),(m,mask)):tifffile.imwrite(path,img)
        c={"group":"SYNTHETIC","replicate":f"r{i}","field":"1","image":str(p)}
        c["marker_A" if assay=="if_multi" else "signal"]=str(s)
        cases.append(c);lines.append(f"SYNTHETIC,r{i},1,{part},{m.name}")
    csv=root/"split.csv";csv.write_text("\n".join(lines),encoding="utf-8")
    settings={"nuclear_threshold":30000,"min_area":5,"watershed":False}
    if assay=="if_multi":settings["marker_settings"]={"A":{"threshold":30000,"background":100,"positive_fraction":.5}}
    else:settings["positive_threshold"]=30000
    return {"schema":1,"assay":assay,"settings":settings,"cases":cases},csv

SOURCE="""import numpy as np
from scipy.ndimage import label

def segment(rgb, eligible):
    assert rgb.ndim == 2 and rgb.dtype == np.uint16
    assert rgb.max() == 18000
    return label((rgb >= 10000) & eligible)[0]
"""
