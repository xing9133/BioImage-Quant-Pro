import copy
import numpy as np
import tifffile
import pytest
from bioimage_quant.channel_preview import inspect,render
from bioimage_quant.modern_ui import defaults

def test_native_channels_and_display_isolation(tmp_path):
    a=np.full((64,64),250,np.uint16);a[8:16,8:16]=4095
    b=np.full_like(a,100);b[20:30,20:30]=900
    a[0,:]=65535
    p=tmp_path/"pair.tif";tifffile.imwrite(p,np.stack([a,b]),photometric="minisblack",metadata={"axes":"CYX"})
    e=np.zeros_like(a,np.uint8);e[0,:]=1;q=tmp_path/"exclude.tif";tifffile.imwrite(q,e)
    d={"schema":1,"assay":"tandem","settings":defaults("tandem"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p),"image_channel":0,"signal":str(p),"signal_channel":1,"exclude":str(q)}]}
    before=copy.deepcopy(d)
    out=inspect(d,max_side=64);x,y=out["channels"]
    assert x["name"]=="mCherry" and y["name"]=="GFP"
    assert x["threshold_path"]==("red_threshold",) and y["threshold_path"]==("green_threshold",)
    assert x["maximum"]==4095 and y["maximum"]==900
    assert sum(x["counts"])==sum(y["counts"])==4032
    assert x["sha256"]==y["sha256"] and x["channel"]!=y["channel"]
    orig=x["sample"].copy()
    cfg=[{"visible":True,"color":"red","lo":250,"hi":4095},{"visible":False,"color":"green","lo":100,"hi":900}]
    rgb=render(out["channels"],cfg)
    assert rgb[10,10].tolist()==[255,0,0] and rgb[...,1].max()==0
    cfg[0]["visible"]=False;cfg[1]["visible"]=True
    assert render(out["channels"],cfg)[25,25].tolist()==[0,255,0]
    assert np.array_equal(orig,x["sample"]) and d==before
    d["cases"][0]["green_labels"]="external-mask.tif"
    assert not any(c["editable"] for c in inspect(d)["channels"])

def test_triple_named_channels_and_mismatch(tmp_path):
    a=np.zeros((32,32),np.uint8);a[5:10,5:10]=180
    p=tmp_path/"a.tif";q=tmp_path/"b.tif";z=tmp_path/"c.tif"
    for path in (p,q,z):tifffile.imwrite(path,a)
    d={"schema":1,"assay":"amyloid_spatial","settings":defaults("amyloid_spatial"),"cases":[{"image":str(p),"marker_IBA1":str(q),"marker_CD68":str(z)}]}
    assert [c["threshold_path"] for c in inspect(d)["channels"]]==[("abeta_threshold",),("iba1_threshold",),("cd68_threshold",)]
    tifffile.imwrite(z,np.zeros((33,32),np.uint8))
    with pytest.raises(ValueError,match="Aligned"):inspect(d)

def test_no_edit_for_adaptive_nuclear_mode(tmp_path):
    p=tmp_path/"dapi.tif";q=tmp_path/"marker.tif";a=np.full((32,32),20,np.uint8)
    tifffile.imwrite(p,a);tifffile.imwrite(q,a)
    d={"schema":1,"assay":"if","settings":{**defaults("if"),"nuclear_mode":"otsu"},"cases":[{"image":str(p),"signal":str(q)}]}
    out=inspect(d)
    assert not out["channels"][0]["editable"] and out["channels"][1]["editable"]
