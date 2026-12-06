import numpy as np
import pytest
import tifffile
from bioimage_quant.golgi import golgi,spine_annotations
from bioimage_quant.western import quantify_bands,normalize
from bioimage_quant.western_runner import run
from bioimage_quant.assay_runner import run_job

def test_golgi_line():
    a=np.full((40,40),240,np.uint8);a[20,10:31]=10
    r=golgi(a,50,min_area=1,pixel_size_um=.5,soma_x=20,soma_y=20,sholl_step_px=5,sholl_max_px=15)
    assert r.metrics["total_skeleton_length_um"]==10
    assert [q["intersections"] for q in r.extra["sholl"]]==[2,2,0]

def test_manual_spines():
    traces=[{"segment_id":"s","polyline":[[1,1],[21,1]],"spines":[{"point":[4,2],"class":"thin"},{"point":[8,2]}]}]
    rows,marks=spine_annotations((40,40),traces,.5)
    assert rows[0]["spines_per_10um"]==2 and rows[0]["thin_count"]==1
    with pytest.raises(ValueError):spine_annotations((40,40),traces*2,.5)

def bands():
    return [{"band_id":"T","lane":"1","protein":"target","sample_id":"s","group":"g","roi":[2,2,7,7],"background_roi":[2,8,7,13]},
            {"band_id":"R","lane":"1","protein":"ref","sample_id":"s","group":"g","roi":[12,2,17,7],"background_roi":[12,8,17,13]}]

def test_wb_native():
    a=np.full((20,20),1000,np.uint16);a[2:7,2:7]=600;a[2:7,12:17]=800
    rows=quantify_bands(a,bands())
    assert rows[0]["corrected_integrated_signal"]==10000
    assert normalize(rows,[{"ratio_id":"x","numerator":"T","denominator":"R"}])[0]["ratio"]==2
    a[2:7,12:17]=0
    assert normalize(quantify_bands(a,bands()),[{"ratio_id":"x","numerator":"T","denominator":"R"}])[0]["ratio"] is None

def test_wb_export(tmp_path):
    a=np.full((20,20),1000,np.uint16);a[2:7,2:7]=600;a[2:7,12:17]=800
    p=tmp_path/"membrane.tif";tifffile.imwrite(p,a)
    out=tmp_path/"out";run({"schema":1,"assay":"western","image":str(p),"bands":bands(),"ratios":[{"ratio_id":"x","numerator":"T","denominator":"R"}]},out)
    assert (out/"results.xlsx").exists() and (out/"annotation_overlay.png").exists()

def test_golgi_job(tmp_path):
    a=np.full((40,40),240,np.uint8);a[20,10:31]=10;p=tmp_path/"g.tif";tifffile.imwrite(p,a)
    r,f=run_job({"schema":1,"assay":"golgi","settings":{"threshold":50,"min_area":1},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p)}]},tmp_path/"out")
    assert not f and r[0]["metrics"]["total_skeleton_length_px"]==20
