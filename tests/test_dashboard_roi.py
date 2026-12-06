import numpy as np
from PIL import Image
from bioimage_quant.roi_ui import rectangle
from bioimage_quant.assay_runner import run_job
from bioimage_quant.dashboard import read_results,group_values

def test_roi_and_independent_repeats(tmp_path):
    a=np.full((40,40,3),235,np.uint8);a[2:7,2:7]=[145,30,155];a[22:27,22:27]=[145,30,155]
    p=tmp_path/"a.png";Image.fromarray(a).save(p)
    assert rectangle((19,19),(0,0),(40,40))==[0,0,20,20]
    c={"group":"G","replicate":"R1","field":"1","image":str(p),"roi":[0,0,20,20]}
    cfg={"schema":1,"assay":"transwell","settings":{"parameters":{"min_area":5}},"cases":[c,{**c,"replicate":"R2","image":str(tmp_path/"missing.png")}]}
    out=tmp_path/"out";r,f=run_job(cfg,out)
    assert len(r)==1 and len(f)==1 and r[0]["metrics"]["object_count"]==1
    keys,rows=read_results(out/"results.xlsx")
    g=group_values(rows,"field_mean_object_count")
    assert g["G"]=={"values":[("R1",1.)],"missing":1}
