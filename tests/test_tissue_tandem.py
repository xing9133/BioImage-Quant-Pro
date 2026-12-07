import numpy as np
import pytest
import tifffile
from PIL import Image
from openpyxl import load_workbook
from bioimage_quant.tissue_extra import stain,ttc,ttc_volume
from bioimage_quant.tandem import tandem
from bioimage_quant.assay_runner import run_job

def test_tissue_area():
    a=np.full((20,20,3),255,np.uint8);a[:10,:10]=[50,70,180];a[:10,10:]=[180,50,70]
    r=stain(a,"masson",90,135,min_area=1)
    assert r.metrics["tissue_area_px2"]==200
    assert r.metrics["stain_positive_area_percent_tissue"]==50
    q=stain(a,"sirius_red",165,12,min_area=1)
    assert q.metrics["positive_area_px2"]==100

def test_ttc_and_volume(tmp_path):
    h=np.zeros((20,30),np.uint8);h[:,0:12]=1;h[:,15:25]=2
    a=np.full((20,30,3),255,np.uint8);a[h>0]=[180,30,30];a[:5,:12]=[220,220,220]
    r=ttc(a,h,pixel_size_um=100,section_interval_mm=1)
    assert r.metrics["direct_infarct_area_px2"]==60
    assert r.metrics["indirect_infarct_area_px2"]==20
    p=tmp_path/"a.png";q=tmp_path/"hemispheres.tif";Image.fromarray(a).save(p);tifffile.imwrite(q,h)
    cfg={"schema":1,"assay":"ttc","settings":{"pixel_size_um":100,"section_interval_mm":1},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p),"hemispheres":str(q)}]}
    records,fail=run_job(cfg,tmp_path/"out");assert not fail
    w=load_workbook(tmp_path/"out/results.xlsx")
    assert list(w["TTC_Volumes"].values)[1][-2]==pytest.approx(10)
    assert ttc_volume(records,2,1)==[None]*6

def test_tandem_classes(tmp_path):
    a=np.zeros((30,30),np.uint16);b=a.copy()
    a[2:6,2:6]=1000;a[10:14,10:14]=1000;a[20:24,20:24]=1000
    b[10:14,10:14]=1000;b[20,20]=1000;b[2:5,20:23]=1000
    r=tandem(a,b,500,500,min_area=1)
    assert r.metrics["red_only_count"]==1 and r.metrics["double_positive_count"]==1 and r.metrics["ambiguous_count"]==1
    assert r.metrics["green_unmatched_count"]==1
    p=tmp_path/"r.tif";q=tmp_path/"g.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,b)
    cfg={"schema":1,"assay":"tandem","settings":{"red_threshold":500,"green_threshold":500,"min_area":1},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p),"signal":str(q)}]}
    rr,ff=run_job(cfg,tmp_path/"out");assert not ff
    assert (tmp_path/"out/case_00001/marker_merge_overlay.png").is_file()
