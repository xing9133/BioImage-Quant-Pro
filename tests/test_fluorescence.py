import numpy as np
import pytest
import tifffile
from bioimage_quant.fluorescence import intensity,immunofluorescence,colocalization,nuclear_cytoplasmic
from bioimage_quant.assay_runner import run_job,load_plane

def test_if_native_intensity():
    d=np.zeros((20,20),np.uint16);d[2:6,2:6]=4000;d[10:14,10:14]=4000
    s=np.full_like(d,100);s[2:6,2:6]=500
    r=immunofluorescence(d,s,1000,200,background=100,min_area=4,watershed=False)
    assert r.metrics["positive_nuclear_percent"]==50
    assert r.objects[0]["ctcf"]==6400
    assert r.objects[0]["mfi_raw"]==500
    assert intensity(s,np.ones_like(s,bool),200)["ctcf"]<0

def test_coloc_known():
    a=np.array([[0,10],[20,0]],np.uint8);b=np.array([[0,10],[0,20]],np.uint8)
    r=colocalization(a,b,5,5)
    assert r.metrics["manders_tM1"]==pytest.approx(1/3)
    assert r.metrics["manders_tM2"]==pytest.approx(1/3)
    assert r.metrics["overlap_px2"]==1
    assert colocalization(a,a,5,5).metrics["pearson_r"]==pytest.approx(1)
    assert colocalization(a*0,b,5,5).metrics["pearson_r"] is None

def test_nc():
    cell=np.ones((4,4),np.uint16);n=np.zeros_like(cell);n[:2]=1
    s=np.full_like(cell,30);s[:2]=50
    r=nuclear_cytoplasmic(s,n,cell,background=10)
    assert r.metrics["mean_nc_ratio"]==2
    with pytest.raises(ValueError):nuclear_cytoplasmic(s,n*2,cell)
    assert nuclear_cytoplasmic(s,n,cell,background=30).metrics["mean_nc_ratio"] is None

def test_cyx_job(tmp_path):
    d=np.zeros((20,20),np.uint16);d[2:6,2:6]=5000;s=d//10
    p=tmp_path/"channels.ome.tif";tifffile.imwrite(p,np.stack([d,s]),metadata={"axes":"CYX"},ome=True,photometric="minisblack")
    with pytest.raises(ValueError):load_plane(p)
    assert np.array_equal(load_plane(p,1)[0],s)
    cfg={"schema":1,"assay":"if","settings":{"nuclear_threshold":1000,"positive_threshold":200,"min_area":4,"watershed":False},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p),"image_channel":0,"signal":str(p),"signal_channel":1}]}
    r,f=run_job(cfg,tmp_path/"out")
    assert not f and r[0]["metrics"]["positive_nuclear_percent"]==100 and r[0]["sources"]["signal"]["channel"]==1
