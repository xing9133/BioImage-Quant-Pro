import numpy as np
from bioimage_quant.western import band_candidates
def test_lane_suggestions():
    a=np.full((40,20),200,np.uint8);a[8:11,5:15]=100;a[23:26,5:15]=50
    assert [r["y_px"] for r in band_candidates(a,[5,0,15,40],prominence=20)]==[9,24]
