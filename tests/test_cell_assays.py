import numpy as np
import pytest
from PIL import Image
import tifffile
from openpyxl import load_workbook
from bioimage_quant.core import Parameters
from bioimage_quant.cell_assays import stained,scratch,closure,edu
from bioimage_quant.assay_runner import run_job

def test_stained_exclusion():
    a=np.full((40,40,3),235,np.uint8);a[2:7,2:7]=[145,30,155];a[15:25,15:25]=[145,30,155]
    excluded=np.zeros((40,40),bool);excluded[0:10,0:10]=True
    r=stained(a,Parameters(min_area=5),exclude=excluded)
    assert r.metrics["object_count"]==1 and r.metrics["roi_area_px2"]==1500
    assert r.metrics["positive_area_px2"]==100
    r=stained(a,Parameters(min_area=5),max_area=50)
    assert r.metrics["object_count"]==1 and r.metrics["rejected_object_count"]==1
    assert r.extra["rejected_mask"].sum()==100

def test_colony():
    a=np.full((40,40,3),235,np.uint8);a[2:12,2:12]=[145,30,155];a[20:30,20:30]=[145,30,155]
    r=stained(a,Parameters(min_area=50),assay="colony",plated_cells=10)
    assert r.metrics["plating_efficiency_percent"]==20
    assert r.metrics["mean_object_area_px2"]==100
    with pytest.raises(ValueError):stained(a,Parameters(),roi=(0,0,20,20),assay="colony",plated_cells=10)

def wound(width):
    y,x=np.indices((80,100));a=((x+y)%2*180+30).astype(np.uint8)
    a[:,50-width//2:50+width//2]=120
    return a

def test_scratch_pair():
    a=scratch(wound(40),.05,window=3,closing=0,pixel_size_um=.5)
    b=scratch(wound(20),.05,window=3,closing=0,pixel_size_um=.5)
    assert a.metrics["mean_width_px"]==38
    assert b.metrics["mean_width_px"]==18
    assert closure(a,b,24)["closure_percent"]==pytest.approx(100*20/38)
    assert closure(b,a,24)["closure_percent"]<0
    assert a.metrics["wound_area_um2"]==760
    with pytest.raises(ValueError):closure(a,scratch(wound(20),.06,window=3,closing=0,pixel_size_um=.5),24)

def test_edu_native():
    d=np.zeros((40,40),np.uint16);s=d.copy();d[2:8,2:8]=5000;d[20:26,20:26]=5000;s[2:8,2:8]=2000
    r=edu(d,s,1000,1500,watershed=False)
    assert r.metrics["nuclear_count"]==2 and r.metrics["edu_positive_count"]==1
    assert r.metrics["edu_positive_percent"]==50
    assert r.objects[0]["edu_mean_raw"]==2000
    assert edu(d*0,s,1000,1500).metrics["edu_positive_percent"] is None
    with pytest.raises(ValueError):edu(d,s[:20],1000,1500)

def test_job_excel(tmp_path):
    d=np.zeros((40,40),np.uint16);s=d.copy();d[2:8,2:8]=5000;s[2:8,2:8]=2000
    p=tmp_path/"d.tif";q=tmp_path/"s.tif";tifffile.imwrite(p,d);tifffile.imwrite(q,s)
    cfg={"schema":1,"assay":"edu","settings":{"nuclear_threshold":1000,"positive_threshold":1500,"watershed":False},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p),"signal":str(q)},{"group":"g","replicate":"r","field":"2","image":str(tmp_path/"missing.tif"),"signal":str(q)}]}
    records,failures=run_job(cfg,tmp_path/"out")
    assert len(records)==1 and len(failures)==1
    assert records[0]["metrics"]["edu_positive_percent"]==100
    assert (tmp_path/"out/case_00001/methods.txt").exists()
    w=load_workbook(tmp_path/"out/results.xlsx")
    assert list(w["Replicates"].values)[1][4] is False
    assert all(v is None for v in list(w["Replicates"].values)[1][5:])
