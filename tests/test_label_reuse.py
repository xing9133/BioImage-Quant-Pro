import copy
import numpy as np
import tifffile
import pytest
from bioimage_quant.assay_runner import run_job
from bioimage_quant.assay_review import save_correction
from bioimage_quant.label_reuse import attach

def test_reviewed_iba1_reuse_end_to_end(tmp_path):
    a=np.zeros((32,32),np.uint16);a[8:16,8:16]=500
    b=np.zeros_like(a);b[10:12,10:12]=300
    p=tmp_path/"iba1.tif";q=tmp_path/"bodipy.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,b)
    c={"group":"G","replicate":"M1","field":"F1","specimen_type":"tissue_section","anatomical_region":"CA1","section_id":"S1","image":str(p)}
    settings={"threshold":100,"min_area":3,"soma_radius":2,"pixel_size_um":.5}
    r,f=run_job({"schema":1,"assay":"microglia","settings":settings,"cases":[c]},tmp_path/"source");assert not f
    folder=tmp_path/"source"/"case_00001"
    labels=tifffile.imread(folder/"labels.tif")
    target={**c,"image":str(q)};params={"threshold":100,"min_area":3,"pixel_size_um":.5}
    with pytest.raises(ValueError):attach(target,"bodipy",params,folder,True)
    save_correction(folder,{"labels":labels},"reviewer")
    with pytest.raises(ValueError):attach(target,"bodipy",params,folder)
    with pytest.raises(ValueError):attach({**target,"section_id":"S2"},"bodipy",params,folder,True)
    with pytest.raises(ValueError):attach(target,"bodipy",{**params,"pixel_size_um":1},folder,True)
    with pytest.raises(ValueError):attach({**target,"roi":[0,0,20,20]},"bodipy",params,folder,True)
    linked=attach(target,"bodipy",params,folder,True)
    job={"schema":1,"assay":"bodipy","settings":params,"cases":[linked]}
    r,f=run_job(job,tmp_path/"dest");assert not f
    assert r[0]["metrics"]["complete_profile_mean_assigned_droplets"]==1
    assert r[0]["effective"]["cell_reuse"]==linked["cell_reuse"]
    b[1,1]=1000;tifffile.imwrite(q,b)
    r,f=run_job(job,tmp_path/"changed");assert not r and len(f)==1

def test_same_shape_different_iba1_not_accepted(tmp_path):
    a=np.zeros((32,32),np.uint16);a[8:16,8:16]=500
    p=tmp_path/"iba1.tif";tifffile.imwrite(p,a)
    c={"group":"G","replicate":"M1","field":"F1","specimen_type":"tissue_section","anatomical_region":"CA1","section_id":"S1","image":str(p)}
    s={"threshold":100,"min_area":3,"soma_radius":2}
    r,f=run_job({"schema":1,"assay":"microglia","settings":s,"cases":[c]},tmp_path/"source");assert not f
    folder=tmp_path/"source"/"case_00001";save_correction(folder,{"labels":tifffile.imread(folder/"labels.tif")},"reviewer")
    a[1,1]=500;q=tmp_path/"other.tif";tifffile.imwrite(q,a)
    target={**c,"image":str(q),"signal":str(p),"marker_a_name":"IBA1","marker_b_name":"CD68"}
    with pytest.raises(ValueError):attach(target,"coloc",{"threshold_a":100,"threshold_b":100},folder,True)
