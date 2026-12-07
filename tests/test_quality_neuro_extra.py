import numpy as np
import tifffile
from bioimage_quant.error_analysis import diagnose
from bioimage_quant.neuro_extra import puncta_pair,neurite
from bioimage_quant.assay_runner import run_job

def test_error_graph():
    a=np.zeros((20,30),np.int32);b=a.copy()
    a[2:8,2:10]=1;b[2:8,2:6]=1;b[2:8,6:10]=2
    a[12:16,2:6]=2;a[12:16,6:10]=3;b[12:16,2:10]=3
    a[2:5,20:23]=4;b[12:15,20:23]=4
    m,p,_=diagnose(a,b)
    assert m["split_reference_candidates"]==1 and m["merge_prediction_candidates"]==1
    assert m["pixel_false_negative"]==9 and m["pixel_false_positive"]==9
    assert m["reference_without_substantial_overlap"]==1 and m["prediction_without_substantial_overlap"]==1

def test_puncta_and_neurite(tmp_path):
    a=np.zeros((40,40),np.uint16);b=a.copy()
    a[5,5]=1000;a[5,9]=1000;b[5,6]=1000;b[5,12]=1000
    r=puncta_pair(a,b,500,500,max_distance_px=4,min_area=1)
    assert r.metrics["matched_pair_count"]==2 and r.metrics["mean_pair_distance_px"]==2
    a[:]=0;a[20,10:31]=1000
    r=neurite(a,500,min_area=1,pixel_size_um=.5)
    assert r.metrics["total_skeleton_length_um"]==10
    p=tmp_path/"a.tif";tifffile.imwrite(p,a)
    cfg={"schema":1,"assay":"neurite","settings":{"threshold":500,"min_area":1},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p)}]}
    rr,ff=run_job(cfg,tmp_path/"out");assert not ff
    assert (tmp_path/"out/case_00001/skeleton_overlay.png").is_file()

def test_puncta_job(tmp_path):
    a=np.zeros((20,20),np.uint16);a[5:8,5:8]=1000
    p=tmp_path/"a.tif";q=tmp_path/"b.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,a)
    cfg={"schema":1,"assay":"puncta_pair","settings":{"threshold_a":500,"threshold_b":500},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p),"signal":str(q)}]}
    rr,ff=run_job(cfg,tmp_path/"out");assert not ff and rr[0]["metrics"]["matched_pair_count"]==1
    assert (tmp_path/"out/case_00001/pairs.csv").is_file()
