import numpy as np
import tifffile
from openpyxl import load_workbook
from bioimage_quant.assay_runner import run_job
from bioimage_quant.microglia import sholl,graph_metrics

def test_sholl_vector_tangent_and_empty():
    a=np.zeros((11,11),bool);a[5,1:10]=1
    _,_,edges=graph_metrics(a)
    assert sholl(edges,(5,5),[2])[0]["intersections"]==2
    assert sholl(edges,(3,5),[2])[0]["intersections"]==1
    assert sholl(set(),(3,5),[2])[0]["intersections"]==0

def test_curve_sheets_missing_field(tmp_path):
    a=np.zeros((80,80),np.uint16);a[35:45,35:45]=1000;a[39:41,20:60]=1000
    p=tmp_path/"a.tif";tifffile.imwrite(p,a)
    c={"group":"g","replicate":"r","field":"1","image":str(p)}
    cfg={"schema":1,"assay":"microglia","settings":{"threshold":500,"min_area":5,"sholl_step_px":5,"sholl_max_px":20,"pixel_size_um":.5},"cases":[c,{**c,"field":"2","image":str(tmp_path/"missing.tif")}]}
    out=tmp_path/"auto";r,f=run_job(cfg,out)
    assert len(r)==1 and len(f)==1
    assert (out/"case_00001/soma_skeleton_overlay.png").exists()
    w=load_workbook(out/"results.xlsx")
    rows=list(w["Sholl_Replicates"].values)
    assert rows[1][3]==2.5 and rows[1][4]==2 and rows[1][-1] is None

def test_ring_sheets(tmp_path):
    a=np.zeros((50,50),np.uint16);a[23:27,23:27]=1000;i=np.full_like(a,1000);c=np.zeros_like(a)
    p=tmp_path/"a.tif";q=tmp_path/"i.tif";s=tmp_path/"c.tif"
    for path,img in ((p,a),(q,i),(s,c)):tifffile.imwrite(path,img)
    cfg={"schema":1,"assay":"amyloid_spatial","settings":{"abeta_threshold":500,"iba1_threshold":500,"cd68_threshold":500,"min_plaque_area":1,"ring_width_px":3,"ring_count":2},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p),"marker_IBA1":str(q),"marker_CD68":str(s)}]}
    out=tmp_path/"auto";r,f=run_job(cfg,out);assert not f
    w=load_workbook(out/"results.xlsx")
    assert list(w["Ring_Replicates"].values)[1][-2:]==(100,0)
    assert (out/"case_00001/marker_merge_overlay.png").exists()
