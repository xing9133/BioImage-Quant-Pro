import numpy as np
import pytest
from skimage.filters import threshold_otsu
from bioimage_quant.segmentation import nuclear_foreground,separate
from bioimage_quant.core import Parameters
from bioimage_quant.cell_assays import edu
from bioimage_quant.fluorescence import immunofluorescence,multichannel_if

def test_nuclear_benchmark_algorithm():
    a=np.zeros((50,50),np.uint16);a[4:16,4:16]=3000;a[25:37,25:37]=5000
    signal=a.copy()
    expected=separate(a>float(threshold_otsu(a))*.8,Parameters(min_area=20,seed_distance=14,watershed=True))
    settings=dict(nuclear_threshold=100,nuclear_mode="otsu",nuclear_otsu_factor=.8,seed_distance=14,min_area=20)
    for r in (edu(a,signal,positive_threshold=1000,**settings),immunofluorescence(a,signal,positive_threshold=1000,**settings),multichannel_if(a,{"A":signal},{"A":{"threshold":1000}},**settings)):
        assert np.array_equal(r.labels,expected)
        assert r.effective["nuclear_mode"]=="otsu"
        assert r.effective["nuclear_threshold_raw"]==float(threshold_otsu(a))*.8

def test_roi_otsu_and_constant():
    a=np.zeros((20,20),np.uint16);a[2:5,2:5]=100;a[:,10:]=50000
    region=np.zeros_like(a,bool);region[:,:10]=True
    mask,info=nuclear_foreground(a,region,100,"otsu",.8)
    assert not mask[:,10:].any()
    assert info["nuclear_threshold_raw"]==float(threshold_otsu(a[region]))*.8
    with pytest.raises(ValueError):nuclear_foreground(a,~region,100,"otsu",.8)
