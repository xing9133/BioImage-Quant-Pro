import numpy as np
import pytest
import tifffile
from bioimage_quant.organelle import organelles,ratio_image
from bioimage_quant.assay_runner import run_job
from bioimage_quant.assay_review import save_correction

def test_network_geometry():
    a=np.zeros((40,40),np.uint16);a[10,5:16]=1000;a[5:16,10]=1000;a[25,5:16]=1000
    cells=np.zeros_like(a);cells[2:19,2:19]=1;cells[20:32,2:19]=2
    r=organelles(a,500,min_area=1,pixel_size_um=.5,cell_labels=cells)
    assert r.metrics["mitochondrial_footprint_px2"]==32
    assert r.metrics["total_skeleton_length_px"]==30
    assert r.metrics["branched_network_count"]==1 and r.metrics["unbranched_structure_count"]==1
    assert r.metrics["total_skeleton_length_um"]==15
    assert len(r.extra["per_cell"])==2
    assert r.metrics["unassigned_structure_count"]==0

def test_puncta_and_ratio():
    a=np.full((20,20),100,np.uint16);a[2:5,2:5]=400;a[10:13,10:13]=400
    r=organelles(a,200,min_area=1,assay="puncta")
    assert r.metrics["puncta_candidate_count"]==2
    b=np.full_like(a,200)
    q=ratio_image(a,b,100,100)
    assert q.metrics["corrected_signal_ratio"]==pytest.approx(18*300/(400*100))
    assert ratio_image(a,b,100,200).metrics["corrected_signal_ratio"] is None
    a[:,:]=65535
    assert ratio_image(a,b).metrics["corrected_signal_ratio"] is None

def test_batch_review(tmp_path):
    a=np.zeros((40,40),np.uint16);a[10,5:16]=1000;a[5:16,10]=1000
    p=tmp_path/"a.tif";tifffile.imwrite(p,a)
    c={"group":"g","replicate":"r","field":"1","image":str(p)}
    cfg={"schema":1,"assay":"mitochondria","settings":{"threshold":500,"min_area":1},"cases":[c]}
    out=tmp_path/"out";r,f=run_job(cfg,out);assert not f
    folder=out/"case_00001";assert (folder/"skeleton_overlay.png").exists()
    lab=tifffile.imread(folder/"labels.tif");lab[:]=0;save_correction(folder,{"labels":lab},"test")
    r,f=run_job(cfg,tmp_path/"review",review_root=out)
    assert not f and r[0]["metrics"]["mitochondrial_footprint_px2"]==0

def test_ratio_job(tmp_path):
    p=tmp_path/"a.tif";q=tmp_path/"b.tif";tifffile.imwrite(p,np.full((20,20),200,np.uint16));tifffile.imwrite(q,np.full((20,20),100,np.uint16))
    cfg={"schema":1,"assay":"ratio_image","settings":{},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p),"signal":str(q)}]}
    r,f=run_job(cfg,tmp_path/"out");assert not f and r[0]["metrics"]["corrected_signal_ratio"]==2
