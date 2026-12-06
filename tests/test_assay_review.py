import json
import numpy as np
import pytest
import tifffile
from PIL import Image
from openpyxl import load_workbook
from bioimage_quant.assay_runner import run_job
from bioimage_quant.assay_review import save_correction,load_correction

def test_edu_corrected_batch(tmp_path):
    a=np.zeros((40,40),np.uint16);b=a.copy()
    a[2:8,2:8]=5000;a[20:26,20:26]=5000;b[2:8,2:8]=2000
    p=tmp_path/"d.tif";q=tmp_path/"e.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,b)
    c={"group":"g","replicate":"r","field":"1","image":str(p),"signal":str(q)}
    settings={"nuclear_threshold":1000,"positive_threshold":1500,"watershed":False}
    config={"schema":1,"assay":"edu","settings":settings,"cases":[c]}
    out=tmp_path/"auto";r,f=run_job(config,out);assert not f and r[0]["metrics"]["edu_positive_percent"]==50
    folder=out/"case_00001";labels=tifffile.imread(folder/"labels.tif");labels[labels==2]=0
    save_correction(folder,{"labels":labels},"reviewer")
    r,f=run_job(config,tmp_path/"reviewed",review_root=out)
    assert not f and r[0]["reviewed"] and r[0]["metrics"]["edu_positive_percent"]==100
    assert (tmp_path/"reviewed/case_00001/labels_original.tif").exists()
    assert "Human-corrected" in " ".join(r[0]["warnings"])
    assert load_workbook(tmp_path/"reviewed/results.xlsx")["Fields"]["D2"].value is True
    (folder/"review/labels.tif").write_bytes(b"changed")
    with pytest.raises(ValueError):load_correction(folder,"edu",c,settings)

def test_stained_corrected(tmp_path):
    im=np.full((40,40,3),235,np.uint8);im[2:8,2:8]=[145,30,155];p=tmp_path/"a.png";Image.fromarray(im).save(p)
    c={"group":"g","replicate":"r","field":"1","image":str(p)}
    cfg={"schema":1,"assay":"colony","settings":{"parameters":{"min_area":20}},"cases":[c]}
    out=tmp_path/"auto";r,f=run_job(cfg,out);assert not f
    folder=out/"case_00001";a=tifffile.imread(folder/"labels.tif");a[20:25,20:25]=2
    save_correction(folder,{"labels":a},"r")
    r,f=run_job(cfg,tmp_path/"reviewed",review_root=out)
    assert not f and r[0]["metrics"]["colony_count_estimate"]==2 and r[0]["metrics"]["positive_area_px2"]==61

def test_missing_review_not_counted(tmp_path):
    im=np.full((20,20,3),235,np.uint8);p=tmp_path/"a.png";Image.fromarray(im).save(p)
    cfg={"schema":1,"assay":"transwell","settings":{},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p)}]}
    out=tmp_path/"auto";run_job(cfg,out)
    r,f=run_job(cfg,tmp_path/"reviewed",review_root=out)
    assert not r and len(f)==1
