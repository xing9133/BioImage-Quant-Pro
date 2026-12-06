import numpy as np
import pytest
import tifffile
from bioimage_quant.neuro_spatial import plaques,spatial_amyloid
from bioimage_quant.assay_runner import run_job
from bioimage_quant.assay_review import save_correction

def test_plaques():
    a=np.zeros((30,30),np.uint16);a[5:10,5:10]=1000;a[15:20,15:20]=1000
    r=plaques(a,500,min_area=5,pixel_size_um=.5)
    assert r.metrics["plaque_candidate_count"]==2
    assert r.metrics["plaque_area_percent_roi"]==pytest.approx(100*50/900)
    assert r.metrics["plaque_candidate_density_per_mm2"]==pytest.approx(2e6/225)

def test_overlap_and_disjoint_shells():
    a=np.zeros((31,31),np.uint16);a[10:13,10:13]=1000;a[10:13,20:23]=1000
    i=a.copy();c=np.zeros_like(a);c[10,10]=1000
    cells=np.zeros_like(a);cells[8:15,8:15]=1
    r=spatial_amyloid(a,i,c,500,500,500,min_plaque_area=1,ring_width_px=3,ring_count=2,cell_labels=cells)
    assert r.metrics["triple_overlap_px2"]==1
    assert r.metrics["abeta_area_overlapping_iba1_percent"]==100
    assert r.metrics["iba1_area_overlapping_cd68_percent"]==pytest.approx(100/18)
    dist=r.extra["distance_to_plaque_px"]
    assert sum(x["ring_area_px2"] for x in r.extra["plaque_rings"])==np.count_nonzero((dist>0)&(dist<=6))
    assert len(r.extra["per_cell"])==1
    assert r.extra["per_cell"][0]["minimum_distance_to_plaque_px"]==0

def test_no_plaque_and_edge():
    a=np.zeros((20,20),np.uint8)
    r=spatial_amyloid(a,a,a,50,50,50)
    assert r.metrics["abeta_area_triple_overlap_percent"] is None
    assert r.extra["plaque_rings"]==[]
    a[:3,:3]=100
    r=spatial_amyloid(a,a,a,50,50,50,min_plaque_area=1)
    assert not r.objects[0]["ring_support_complete"]

def test_microglia_batch_review(tmp_path):
    a=np.zeros((50,50),np.uint16);a[20:30,20:30]=1000;a[24:26,10:40]=1000
    p=tmp_path/"iba1.tif";tifffile.imwrite(p,a)
    cfg={"schema":1,"assay":"microglia","settings":{"threshold":500,"min_area":5},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p)}]}
    out=tmp_path/"auto";r,f=run_job(cfg,out);assert not f
    folder=out/"case_00001"
    assert (folder/"sholl.csv").exists() and (folder/"branches.csv").exists()
    labels=tifffile.imread(folder/"labels.tif")
    save_correction(folder,{"labels":labels},"reviewer")
    r,f=run_job(cfg,tmp_path/"reviewed",review_root=out)
    assert not f and r[0]["reviewed"]

def test_spatial_batch_review(tmp_path):
    a=np.zeros((25,25),np.uint16);a[8:12,8:12]=1000
    p=tmp_path/"a.tif";tifffile.imwrite(p,a)
    case={"group":"g","replicate":"r","field":"1","image":str(p),"marker_IBA1":str(p),"marker_CD68":str(p)}
    cfg={"schema":1,"assay":"amyloid_spatial","settings":{"abeta_threshold":500,"iba1_threshold":500,"cd68_threshold":500,"min_plaque_area":1},"cases":[case]}
    out=tmp_path/"auto";r,f=run_job(cfg,out);assert not f and r[0]["metrics"]["triple_overlap_px2"]==16
    folder=out/"case_00001";lab=tifffile.imread(folder/"labels.tif");lab[:]=0
    save_correction(folder,{"labels":lab},"reviewer")
    r,f=run_job(cfg,tmp_path/"reviewed",review_root=out)
    assert not f and r[0]["metrics"]["triple_overlap_px2"]==0
