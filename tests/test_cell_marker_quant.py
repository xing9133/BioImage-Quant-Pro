import numpy as np
import tifffile
import pytest
from bioimage_quant.assay_runner import run_job
from bioimage_quant.cell_marker_quant import validate_instances

def test_dual_marker_cell_profiles(tmp_path):
    a=np.zeros((20,20),np.uint16);b=a.copy();cells=np.zeros_like(a,dtype=np.int32)
    cells[3:7,3:7]=1;cells[0:4,12:16]=2
    a[cells>0]=500;b[3:5,3:7]=200;b[cells==2]=900
    paths={}
    for key,arr in (("image",a),("signal",b),("cells",cells)):
        p=tmp_path/(key+".tif");tifffile.imwrite(p,arr);paths[key]=str(p)
    c={"group":"G","replicate":"mouse1","field":"F1","specimen_type":"tissue_section","anatomical_region":"CA1","marker_a_name":"IBA1","marker_b_name":"CD68",**paths}
    job={"schema":1,"assay":"coloc","settings":{"threshold_a":100,"threshold_b":100,"background_b":10},"cases":[c]}
    r,f=run_job(job,tmp_path/"run");assert not f
    m=r[0]["metrics"]
    assert m["supplied_profile_count"]==2 and m["complete_profile_count"]==1
    assert m["complete_profile_mean_b_positive_area_percent_cell"]==50
    assert m["complete_profile_mean_b_mfi_raw"]==100
    assert m["complete_profile_mean_b_ctcf"]==1440
    folder=tmp_path/"run"/"case_00001"
    assert (folder/"per_cell.csv").is_file() and (folder/"cell_marker_overlay.png").is_file()
    assert "cells" in r[0]["sources"]

def test_tissue_lipid_complete_profile_summary(tmp_path):
    a=np.zeros((20,20),np.uint16);labels=np.zeros_like(a,dtype=np.int32)
    labels[4:10,4:10]=1;labels[0:4,14:18]=2;a[5:7,5:7]=500
    p=tmp_path/"lipid.tif";q=tmp_path/"cells.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,labels)
    job={"schema":1,"assay":"bodipy","settings":{"threshold":100,"min_area":3},"cases":[{"group":"G","replicate":"mouse1","field":"F1","image":str(p),"cells":str(q),"specimen_type":"tissue_section","anatomical_region":"CA1"}]}
    r,f=run_job(job,tmp_path/"run");assert not f
    m=r[0]["metrics"]
    assert m["droplet_positive_cell_percent"]==50
    assert m["complete_profile_droplet_positive_percent"]==100
    assert m["boundary_profile_count"]==1

def test_disconnected_labels_rejected():
    a=np.zeros((10,10),np.int32);a[1,1]=1;a[7,7]=1
    with pytest.raises(ValueError):validate_instances(a,np.ones_like(a,dtype=bool))
