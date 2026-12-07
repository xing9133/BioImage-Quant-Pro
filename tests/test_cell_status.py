import numpy as np
import tifffile
from bioimage_quant.cell_status import live_dead
from bioimage_quant.tissue_extra import stain
from bioimage_quant.assay_runner import run_job

def test_live_dead_classes(tmp_path):
    a=np.zeros((20,20),np.uint16);b=a.copy();cells=np.zeros_like(a)
    for k,(y,x) in enumerate(((2,2),(2,12),(12,2),(12,12)),1):
        sl=(slice(y,y+4),slice(x,x+4));cells[sl]=k
        if k in (1,3):a[sl]=1000
        if k in (2,3):b[sl]=1000
    r=live_dead(a,b,cells,500,500)
    assert r.metrics["live_only_percent_all_cells"]==25
    assert r.metrics["live_percent_unambiguous"]==50
    assert r.metrics["double_positive_count"]==r.metrics["double_negative_count"]==1
    p=tmp_path/"a.tif";q=tmp_path/"b.tif";c=tmp_path/"cells.tif"
    for path,img in ((p,a),(q,b),(c,cells)):tifffile.imwrite(path,img)
    cfg={"schema":1,"assay":"live_dead","settings":{"live_threshold":500,"dead_threshold":500},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p),"signal":str(q),"cells":str(c)}]}
    rr,ff=run_job(cfg,tmp_path/"out");assert not ff and rr[0]["metrics"]["total_supplied_cells"]==4

def test_sa_beta_gal_cell_denominator():
    a=np.full((20,20,3),255,np.uint8);a[:5,:5]=[50,100,180];a[10:15,10:15]=[200,170,160]
    cells=np.zeros((20,20),np.uint8);cells[:5,:5]=1;cells[10:15,10:15]=2
    r=stain(a,"sa_beta_gal",80,135,min_area=1,cell_labels=cells)
    assert r.metrics["blue_positive_cell_percent"]==50
    assert r.metrics["supplied_cell_count"]==2

def test_tunel_job(tmp_path):
    a=np.zeros((20,20),np.uint16);a[2:7,2:7]=1000;a[10:15,10:15]=1000;b=a.copy();b[10:15,10:15]=0
    p=tmp_path/"a.tif";q=tmp_path/"b.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,b)
    cfg={"schema":1,"assay":"tunel","settings":{"nuclear_threshold":500,"positive_threshold":500,"min_area":5,"watershed":False},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p),"signal":str(q)}]}
    rr,ff=run_job(cfg,tmp_path/"out");assert not ff and rr[0]["metrics"]["positive_nuclear_percent"]==50
