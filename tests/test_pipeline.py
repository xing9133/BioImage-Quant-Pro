import numpy as np
import pytest
from bioimage_quant.core import Parameters
from bioimage_quant.segmentation import clean_foreground,foreground
from bioimage_quant.cell_assays import stained
from bioimage_quant.adaptive import parse_proposals

def test_cleanup_and_default():
    a=np.zeros((30,30),bool);a[5:20,5:20]=True;a[11,11]=False;a[25,25]=True
    assert np.array_equal(clean_foreground(a,Parameters()),a)
    b=clean_foreground(a,Parameters(opening_radius=1,hole_area=5))
    assert b[11,11] and not b[25,25]
    roi=np.ones_like(a);roi[:,12]=False
    assert not clean_foreground(a,Parameters(closing_radius=2,hole_area=5),roi)[:,12].any()

def test_actual_assay_pipeline():
    a=np.full((40,40,3),235,np.uint8);a[10:25,10:25]=[150,30,160];a[17,17]=235
    raw=a.copy()
    r=stained(a,Parameters(min_area=1,hole_area=5))
    assert r.labels[17,17]>0 and np.array_equal(a,raw)
    assert r.effective["effective_threshold"]["mask_pipeline"]["hole_area"]==5

def test_bounded_ai_pipeline():
    for key,value in (("median_radius",4),("closing_radius",True),("hole_area",501)):
        with pytest.raises(ValueError):parse_proposals({"candidates":[{"parameters":{key:value},"reason":"test"}]})
