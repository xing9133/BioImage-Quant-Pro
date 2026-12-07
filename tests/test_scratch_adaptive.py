import numpy as np
import pytest
from bioimage_quant.scratch_adaptive import adaptive_gap,MODES
from bioimage_quant.cell_assays import scratch,closure
@pytest.mark.parametrize("mode",MODES)
def test_offcenter_and_constant(mode):
    y,x=np.indices((80,100));a=((x+y)%2*180+30).astype(np.uint8)
    a[:,10:40]=120
    gap,info=adaptive_gap(a,mode,window=15,closing=2)
    assert gap[:,20:30].mean()>.8
    assert gap[:,60:].mean()<.1
    assert not adaptive_gap(np.zeros_like(a),mode)[0].any()
def test_adaptive_pair():
    y,x=np.indices((80,100));a=((x+y)%2*180+30).astype(np.uint8);b=a.copy()
    a[:,30:70]=120;b[:,40:60]=120
    p={"threshold":.03,"window":15,"closing":2,"mode":"multiscale"}
    r=scratch(a,**p);s=scratch(b,**p)
    assert closure(r,s,24)["closure_percent"]>0
    assert r.extra["adaptive_info"]["threshold"] is not None

def test_robust_texture_excluded_pixels_and_native_bit_depth():
    y,x=np.indices((90,120));a=((x+y)%2*180+30).astype(np.uint8)
    a[:,12:44]=110
    excluded=np.zeros_like(a,dtype=bool);excluded[15:30,50:70]=True
    b=a.copy();b[excluded]=255
    args=dict(mode="robust_texture",window=15,closing=2,exclude=excluded)
    aa,_=adaptive_gap(a,**args);bb,_=adaptive_gap(b,**args)
    cc,_=adaptive_gap(a.astype(np.uint16)*257,**args)
    assert np.array_equal(aa,bb)
    assert np.array_equal(aa,cc)
    assert not aa[excluded].any()
    assert aa[:,20:34].mean()>.8
