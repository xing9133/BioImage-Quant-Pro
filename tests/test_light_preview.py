import copy,json
import numpy as np
import tifffile
import pytest
from bioimage_quant.assay_runner import run_job
from bioimage_quant.assay_review import baseline
from bioimage_quant.preview_histogram import histogram
from bioimage_quant.modern_ui import defaults

def test_lightweight_preview_matches_full_analysis(tmp_path):
    a=np.full((64,64),250,np.uint16);a[8:18,8:18]=800;a[30:40,30:40]=1200
    p=tmp_path/"native.tif";tifffile.imwrite(p,a)
    d={"schema":1,"assay":"bodipy","settings":{**defaults("bodipy"),"threshold":400},"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]}
    r,f=run_job(d,tmp_path/"full");assert not f
    q,g=run_job(d,tmp_path/"preview",preview_only=True);assert not g
    assert q[0]["metrics"]==r[0]["metrics"]
    assert q[0]["effective"]==r[0]["effective"]
    assert q[0]["preview_only"] is True
    full=tmp_path/"full"/"case_00001";preview=tmp_path/"preview"/"case_00001"
    assert np.array_equal(tifffile.imread(full/"labels.tif"),tifffile.imread(preview/"labels.tif"))
    assert np.array_equal(tifffile.imread(full/"roi.tif"),tifffile.imread(preview/"roi.tif"))
    assert not (tmp_path/"preview"/"results.xlsx").exists()
    assert not (preview/"objects.csv").exists()
    assert (tmp_path/"preview"/"preview_log.json").exists()
    with pytest.raises(ValueError,match="Temporary preview"):baseline(preview)
    small=copy.deepcopy(d);small["cases"][0]["roi"]=[0,0,24,24]
    rr,ff=run_job(small,tmp_path/"local",preview_only=True);assert not ff
    assert rr[0]["metrics"]["droplet_candidate_count"]==1
    assert "roi" not in d["cases"][0]

def test_histogram_native_and_exclusion(tmp_path):
    a=np.full((32,32),250,np.uint16);a[8:16,8:16]=4095;a[0,:]=65535
    p=tmp_path/"native.tif";tifffile.imwrite(p,a)
    e=np.zeros_like(a,np.uint8);e[0,:]=1;q=tmp_path/"exclude.tif";tifffile.imwrite(q,e)
    d={"schema":1,"assay":"bodipy","settings":defaults("bodipy"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p),"exclude":str(q)}]}
    r=histogram(d,("threshold",))
    assert r["pixels"]==992 and sum(r["counts"])==992
    assert r["minimum"]==250 and r["maximum"]==4095
    assert r["edges"][-1]==4095 and r["unit"]=="native_intensity"
    d["assay"]="nc_auto"
    with pytest.raises(ValueError):histogram(d,("nuclear_threshold",))

def test_histogram_fixed_purple_score(tmp_path):
    from PIL import Image
    a=np.full((20,20,3),220,np.uint8);a[5:10,5:10]=[130,40,180]
    p=tmp_path/"rgb.png";Image.fromarray(a).save(p)
    d={"schema":1,"assay":"transwell","settings":defaults("transwell"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]}
    r=histogram(d,("parameters","threshold"))
    assert r["pixels"]==400 and sum(r["counts"])==400
    assert r["maximum"]==pytest.approx(90/255)
    assert r["unit"]=="purple_score"
