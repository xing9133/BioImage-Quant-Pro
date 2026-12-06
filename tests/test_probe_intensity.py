import numpy as np
import pytest
import tifffile
from bioimage_quant.organelle import probe_intensity,ratio_image
from bioimage_quant.assay_runner import run_job

def test_mfi_independent_of_threshold():
    a=np.full((20,20),100,np.uint16);a[:10]=300
    r=probe_intensity(a,background=100,threshold=200,pixel_size_um=.5)
    assert r.metrics["mfi_raw"]==200
    assert r.metrics["ctcf"]==40000
    assert r.metrics["positive_area_percent"]==50
    assert r.metrics["positive_area_um2"]==50
    assert probe_intensity(a,background=100).metrics["mfi_raw"]==200

def test_probe_ratio_definition():
    a=np.full((20,20),300,np.uint16);b=np.full_like(a,100)
    r=ratio_image(a,b,probe="c11_bodipy")
    assert r.metrics["corrected_signal_ratio"]==3
    assert r.effective["channel_order"]=="green oxidized / red reduced"
    with pytest.raises(ValueError):ratio_image(a,b,probe="unknown")

def test_single_channel_job(tmp_path):
    p=tmp_path/"raw.tif";tifffile.imwrite(p,np.full((20,20),200,np.uint16))
    cfg={"schema":1,"assay":"probe_intensity","settings":{"background":100},"cases":[{"group":"G","replicate":"R","field":"1","image":str(p)}]}
    r,f=run_job(cfg,tmp_path/"out")
    assert not f and r[0]["metrics"]["mfi_background_corrected"]==100
