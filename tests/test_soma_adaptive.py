import numpy as np
import pytest
from bioimage_quant.microglia import morphology
from bioimage_quant.soma_point_validation import point_scores
from bioimage_quant.algorithm_versions import select_version
from bioimage_quant.algorithm_catalog import builtins

def test_soma_modes_preserve_roi_and_separate_thick_centers():
    y,x=np.indices((64,64));a=np.zeros((64,64),np.uint16)
    a[((x-16)**2+(y-32)**2<=49)|((x-46)**2+(y-32)**2<=49)]=500
    a[32,16:47]=500
    a[0:4,:]=5000
    exclude=np.zeros_like(a,dtype=bool);exclude[:4]=True
    for mode in ("distance_peaks","adaptive_peaks"):
        r=morphology(a,threshold=100,soma_radius=3,seed_distance=10,min_area=3,exclude=exclude,soma_mode=mode)
        assert r.metrics["candidate_cell_count"]==2
        assert not r.labels[exclude].any()
        assert r.effective["soma_detection"]["mode"]==mode
        assert r.effective["soma_detection"]["seed_count"]==2

def test_point_matching_cardinality_not_nearest_greedy():
    r=point_scores([(0,0),(2,0)],[(1,0),(-1,0)],1.1)
    assert r["matched"]==2 and r["point_f1"]==1
    r=point_scores([(0,0),(10,0)],[(0,0),(1,0),(30,0)],2)
    assert r["matched"]==1 and r["unmatched_reference"]==1 and r["unmatched_prediction"]==2
    assert point_scores([],[],2)["point_f1"] is None
    with pytest.raises(ValueError):point_scores([(0,0),(0,0)],[(0,0)],1)

def test_catalog_candidate_switch_preserves_settings():
    job={"schema":1,"assay":"microglia","settings":{"threshold":100,"pixel_size_um":.5},"cases":[]}
    row=next(r for r in builtins() if r["id"]=="builtin:microglia:distance_peaks")
    out=select_version(job,row)
    assert out["settings"]=={"threshold":100,"pixel_size_um":.5,"soma_mode":"distance_peaks"}
    assert "soma_mode" not in job["settings"]
