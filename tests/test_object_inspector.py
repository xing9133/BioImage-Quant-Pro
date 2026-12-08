import numpy as np
import tifffile
import pytest
from bioimage_quant.assay_runner import run_job
from bioimage_quant.object_inspector import load_index,query,image_point,display_bbox
from bioimage_quant.modern_ui import defaults

def test_preview_and_formal_object_identity(tmp_path):
    a=np.zeros((64,64),np.uint16);a[8:16,8:16]=900;a[30:40,40:50]=700
    p=tmp_path/"a.tif";tifffile.imwrite(p,a)
    d={"schema":1,"assay":"bodipy","settings":defaults("bodipy"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]}
    r,f=run_job(d,tmp_path/"preview",preview_only=True);assert not f
    r,f=run_job(d,tmp_path/"full");assert not f
    folder=tmp_path/"preview"/"case_00001";aidx=load_index(folder);bidx=load_index(tmp_path/"full"/"case_00001")
    x=query(aidx,10,10);y=query(bidx,10,10)
    assert x["id"]==y["id"] and x["bbox"]==y["bbox"]==(8,8,16,16)
    assert x["row"]["area_px2"]==int(y["row"]["area_px2"])==64
    assert x["row"]["mfi_raw"]==float(y["row"]["mfi_raw"])==900
    assert query(aidx,0,0) is None
    assert not (folder/"objects.csv").exists() and not (folder.parent/"results.xlsx").exists()
    (folder/"preview_objects.json").write_text("[]",encoding="utf-8")
    with pytest.raises(ValueError,match="hash"):load_index(folder)

def test_coloc_query_requires_independent_cells(tmp_path):
    a=np.zeros((32,32),np.uint16);b=a.copy();a[8:16,8:16]=900;b[8:12,8:16]=500
    p=tmp_path/"a.tif";q=tmp_path/"b.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,b)
    c={"group":"G","replicate":"R","field":"F","image":str(p),"signal":str(q)}
    d={"schema":1,"assay":"coloc","settings":defaults("coloc"),"cases":[c]}
    r,f=run_job(d,tmp_path/"no_cells",preview_only=True);assert not f
    with pytest.raises(ValueError):load_index(tmp_path/"no_cells"/"case_00001")
    cells=np.zeros_like(a,np.uint16);cells[8:16,8:16]=1;z=tmp_path/"cells.tif";tifffile.imwrite(z,cells);c["cells"]=str(z)
    r,f=run_job(d,tmp_path/"cells",preview_only=True);assert not f
    idx=load_index(tmp_path/"cells"/"case_00001")
    hit=query(idx,14,14)
    assert hit["row"]["cell_area_px2"]==64 and hit["row"]["b_positive_area_percent_cell"]==50

def test_coordinate_mapping_compare_right_only():
    assert image_point(10,10,(212,80),(160,200),True) is None
    assert image_point(105,10,(212,80),(160,200),True) is None
    assert image_point(122,10,(212,80),(160,200),True)==(20,20)
    assert display_bbox((20,20,40,40),(212,80),(160,200),True)==(122,10,132,20)
    assert image_point(10,10,(100,80),(160,200))==(20,20)
