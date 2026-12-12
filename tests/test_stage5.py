import numpy as np
import pytest
import tifffile
from PIL import Image
from bioimage_quant.histology import deconvolve,ihc,ihc_hscore,oil_red_o,DEFAULT_H,DEFAULT_DAB
from bioimage_quant.lipid import lipid_fluorescence
from bioimage_quant.fluorescence import whole_cell_candidates,nc_auto
from bioimage_quant.channel_display import composite
from bioimage_quant.assay_runner import run_job
from bioimage_quant.assay_review import save_correction

def stain_image():
    h=np.zeros((20,20));d=h.copy();h[2:10,2:10]=.7;d[10:18,10:18]=.8
    v=np.asarray([DEFAULT_H,DEFAULT_DAB]);v=v/np.linalg.norm(v,axis=1)[:,None]
    rgb=np.round(256*np.exp(-(h[...,None]*v[0]+d[...,None]*v[1]))-1).astype(np.uint8)
    return rgb

def test_ihc_deconvolution():
    rgb=stain_image();h,d,res,_=deconvolve(rgb)
    assert h[4,4]==pytest.approx(.7,abs=.01)
    assert d[14,14]==pytest.approx(.8,abs=.01)
    r=ihc(rgb,dab_threshold=.3)
    assert r.metrics["tissue_area_px2"]==128
    assert r.metrics["dab_positive_area_percent_tissue"]==50
    assert r.metrics["dab_aod_positive"]==pytest.approx(.8,abs=.01)
    cells=np.zeros((20,20),np.uint16);cells[2:10,2:10]=1;cells[10:18,10:18]=2
    assert ihc_hscore(rgb,cells,[.1,.3,.6]).metrics["h_score"]==150

def test_red():
    a=np.full((20,20,3),240,np.uint8);a[2:7,2:7]=[220,25,30];a[10:15,10:15]=[30,40,220]
    r=oil_red_o(a,min_area=5)
    assert r.metrics["positive_area_px2"]==25

def test_lipid_and_cells():
    s=np.full((20,20),100,np.uint16);s[2:5,2:5]=1000;s[10:13,10:13]=1000
    c=np.zeros_like(s);c[:8,:8]=1;c[8:,8:]=2
    r=lipid_fluorescence(s,500,background=100,cell_labels=c)
    assert r.metrics["droplet_candidate_count"]==2
    assert r.metrics["positive_ctcf"]==16200
    assert r.metrics["mean_assigned_droplet_count_per_cell"]==1
    assert len(r.extra["per_cell"])==2
    assert "droplet_candidate_count" not in lipid_fluorescence(s,500,assay="filipin").metrics

def test_cell_marker_and_display():
    d=np.zeros((20,20),np.uint16);d[3:6,3:6]=1000;d[13:16,13:16]=1000
    c=np.zeros_like(d);c[1:9,1:9]=500;c[11:19,11:19]=500
    n,cell,info=whole_cell_candidates(d,c,500,200,min_area=4,seed_distance=2,nuclear_smoothing_sigma=0,marker_smoothing_sigma=0,cytoplasm_inner_distance=0,cytoplasm_outer_distance=10,border_margin=0)
    assert n.max()==2 and cell.max()==2
    assert np.all(cell[n>0]==n[n>0])
    signal=np.full_like(d,20);signal[n>0]=40
    r=nc_auto(signal,d,c,500,200,min_area=4,seed_distance=2,nuclear_smoothing_sigma=0,marker_smoothing_sigma=0,cytoplasm_inner_distance=0,cytoplasm_outer_distance=10,border_margin=0,min_cytoplasmic_area=0)
    assert r.metrics["mean_nc_ratio"]==2
    rejected=nc_auto(signal,d,c,500,200,min_area=4,seed_distance=2,nuclear_smoothing_sigma=0,marker_smoothing_sigma=0,cytoplasm_inner_distance=0,cytoplasm_outer_distance=10,border_margin=0,min_cytoplasmic_area=100)
    assert rejected.metrics["candidate_nucleus_count"]==2
    assert rejected.metrics["valid_nc_ratio_count"]==0
    assert rejected.metrics["excluded_small_cytoplasm_count"]==2
    a=d.copy();assert composite([d,c]).shape==(20,20,3);assert np.array_equal(a,d)

def test_bodipy_review(tmp_path):
    s=np.zeros((20,20),np.uint16);s[2:5,2:5]=1000;s[10:13,10:13]=1000
    p=tmp_path/"b.tif";tifffile.imwrite(p,s)
    c={"group":"g","replicate":"r","field":"1","image":str(p)}
    config={"schema":1,"assay":"bodipy","settings":{"threshold":500},"cases":[c]}
    out=tmp_path/"auto";r,f=run_job(config,out);assert not f
    folder=out/"case_00001";a=tifffile.imread(folder/"labels.tif");a[a==2]=0
    save_correction(folder,{"labels":a},"reviewer")
    r,f=run_job(config,tmp_path/"reviewed",review_root=out)
    assert not f and r[0]["metrics"]["droplet_candidate_count"]==1
