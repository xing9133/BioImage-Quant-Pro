import numpy as np
import tifffile
from bioimage_quant.fluorescence import multichannel_if
from bioimage_quant.assay_runner import run_job
from bioimage_quant.assay_review import save_correction
def test_multi_and_review(tmp_path):
    d=np.zeros((20,20),np.uint16);d[2:6,2:6]=5000;d[10:14,10:14]=5000
    a=d//10;b=np.zeros_like(a);b[2:6,2:6]=1000
    ms={"A":{"threshold":200},"B":{"threshold":200}}
    r=multichannel_if(d,{"A":a,"B":b},ms,1000,min_area=4,watershed=False)
    assert r.metrics["A_positive_nuclear_percent"]==100
    assert r.metrics["B_positive_nuclear_percent"]==50
    assert r.metrics["pair_1_A_B_double_positive_count"]==1
    assert r.objects[0]["B_intden_raw"]==16000
    p=tmp_path/"multi.ome.tif";tifffile.imwrite(p,np.stack([d,a,b]),metadata={"axes":"CYX"},ome=True,photometric="minisblack")
    c={"group":"g","replicate":"r","field":"1","image":str(p),"image_channel":0,"marker_A":str(p),"marker_A_channel":1,"marker_B":str(p),"marker_B_channel":2}
    config={"schema":1,"assay":"if_multi","settings":{"nuclear_threshold":1000,"marker_settings":ms,"min_area":4,"watershed":False},"cases":[c]}
    out=tmp_path/"auto";r,f=run_job(config,out);assert not f
    folder=out/"case_00001";labels=tifffile.imread(folder/"labels.tif");labels[labels==2]=0
    save_correction(folder,{"labels":labels},"reviewer")
    r,f=run_job(config,tmp_path/"reviewed",review_root=out)
    assert not f and r[0]["reviewed"] and r[0]["metrics"]["B_positive_nuclear_percent"]==100
