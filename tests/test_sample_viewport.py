import numpy as np
import pytest
from bioimage_quant.sample_manager import add_rows,validate
from bioimage_quant.viewport import viewport

def test_sample_assignment(tmp_path):
    p=tmp_path/"a.tif";p.touch();q=tmp_path/"signal.tif";q.touch()
    rows=add_rows([], [p],"G","R")
    with pytest.raises(ValueError):validate(rows,"edu",{})
    rows[0]["signal"]=str(q)
    assert validate(rows,"edu",{})==rows
    with pytest.raises(ValueError):add_rows(rows,[p],"G","R")
    with pytest.raises(ValueError):add_rows(rows,[q],"Other","R")

def test_view_native_coordinates():
    v=viewport(200,100,412,212,2,(15,-10))
    x=v.x+31.2*v.scale;y=v.y+20.5*v.scale
    assert v.point(x,y)==(31,20)
    assert v.point(v.x-1,y) is None
    l,t,r,b=v.crop(412,212)
    assert 0<=l<r<=200 and 0<=t<b<=100
