import copy
import numpy as np
import tifffile
import pytest
from PIL import Image
from bioimage_quant.parameter_suggest import recommend
from bioimage_quant.modern_ui import defaults

def job(tmp_path,assay,a,b=None):
    p=tmp_path/"image.tif";tifffile.imwrite(p,a)
    c={"group":"G","replicate":"R","field":"F","image":str(p)}
    if b is not None:
        q=tmp_path/"signal.tif";tifffile.imwrite(q,b);c["signal"]=str(q)
    return {"schema":1,"assay":assay,"settings":defaults(assay),"cases":[c]}

def test_uint16_threshold_exclusion_and_preserve_settings(tmp_path):
    a=np.full((32,32),250,np.uint16);a[8:16,8:16]=900;a[0,:]=65535
    d=job(tmp_path,"bodipy",a);exclude=np.zeros_like(a,np.uint8);exclude[0,:]=1
    p=tmp_path/"exclude.tif";tifffile.imwrite(p,exclude);d["cases"][0]["exclude"]=str(p)
    before=copy.deepcopy(d);r=recommend(d)
    assert d==before
    assert r["settings"]["threshold"]==251
    assert r["settings"]=={**d["settings"],"threshold":251}
    assert r["sources"]["image"]["dtype"]=="uint16"
    assert r["suggestions"][0]["roi_max"]==900

def test_nuclear_recommendation_preserves_biological_cutoff(tmp_path):
    a=np.full((32,32),30,np.uint8);a[8:16,8:16]=180
    d=job(tmp_path,"edu",a);d["settings"]["positive_threshold"]=137
    assert recommend(d)["settings"]=={**d["settings"],"nuclear_threshold":31}

def test_two_channels_native_units_and_unchanged_overlap(tmp_path):
    a=np.full((32,32),250,np.uint16);a[8:16,8:16]=900
    b=np.full((32,32),50,np.uint8);b[10:16,10:16]=190
    d=job(tmp_path,"tandem",a,b);r=recommend(d)
    assert r["settings"]=={**d["settings"],"red_threshold":251,"green_threshold":51}

def test_constant_and_custom_and_biological_rejected(tmp_path):
    d=job(tmp_path,"bodipy",np.full((32,32),250,np.uint16))
    with pytest.raises(ValueError):recommend(d)
    d["settings"]["source_plugin"]={"path":"unused"}
    with pytest.raises(ValueError,match="Registered"):recommend(d)
    d["assay"]="coloc"
    with pytest.raises(ValueError,match="positivity"):recommend(d)

def test_purple_recommendation_preserves_size_and_engine(tmp_path):
    a=np.full((32,32,3),220,np.uint8);a[8:16,8:16]=[130,40,180]
    p=tmp_path/"purple.png";Image.fromarray(a).save(p)
    d={"schema":1,"assay":"transwell","settings":defaults("transwell"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]}
    r=recommend(d);assert 0<r["settings"]["parameters"]["threshold"]<.35
    assert r["settings"]["parameters"]["min_area"]==d["settings"]["parameters"]["min_area"]
