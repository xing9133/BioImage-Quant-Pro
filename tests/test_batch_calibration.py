import copy,json
import numpy as np
import tifffile
import pytest
from bioimage_quant.batch_calibration import calibrate,confirm,preflight,preset,load_preset
from bioimage_quant.assay_runner import run_job
from bioimage_quant.modern_ui import defaults
from bioimage_quant.workspace import write_json

def job(tmp_path):
    cases=[]
    for i in range(3):
        a=np.zeros((32,32),np.uint16);a[5:12,5:12]=500+i*100
        p=tmp_path/f"{i}.tif";tifffile.imwrite(p,a)
        cases.append({"group":"G"+str(i%2),"replicate":"R"+str(i),"field":"F","image":str(p)})
    return {"schema":1,"assay":"bodipy","settings":defaults("bodipy"),"cases":cases}

def test_multi_field_calibration_lock_and_source_changes(tmp_path):
    d=job(tmp_path);report=calibrate(d,[0,2],tmp_path/"cal")
    assert report["complete"] and len(report["fields"])==2
    assert all(r["metrics"]["droplet_candidate_count"]==1 for r in report["fields"])
    locked={**d,"parameter_lock":confirm(d,report)}
    assert preflight(locked)=={"fields":3,"groups":2,"replicates":3,"locked":True}
    records,failures=run_job(locked,tmp_path/"formal");assert not failures and len(records)==3
    assert not (tmp_path/"cal"/"field_01"/"results.xlsx").exists()
    bad=copy.deepcopy(locked);bad["settings"]["threshold"]=200
    with pytest.raises(ValueError,match="锁定"):run_job(bad,tmp_path/"bad")
    bad=copy.deepcopy(locked);bad["cases"].pop()
    with pytest.raises(ValueError,match="锁定"):preflight(bad)
    p=d["cases"][0]["image"];a=tifffile.imread(p);a[0,0]=1;tifffile.imwrite(p,a)
    with pytest.raises(ValueError,match="变化"):preflight(locked)

def test_portable_preset_roundtrip_and_guard(tmp_path):
    s=defaults("bodipy");s["threshold"]=1392
    data=preset("bodipy",s,"BODIPY 20x v1");p=tmp_path/"preset.json";write_json(p,data)
    assert load_preset(p,"bodipy")==s and "cases" not in data
    with pytest.raises(ValueError):load_preset(p,"mitochondria")
    data["settings"]["threshold"]=500;p.write_text(json.dumps(data),encoding="utf-8")
    with pytest.raises(ValueError):load_preset(p,"bodipy")
    with pytest.raises(ValueError):preset("bodipy",{**s,"source_plugin":{"path":"private"}},"invalid")
    with pytest.raises(ValueError):preset("bodipy",{**s,"roi":[0,0,4,4]},"invalid")

def test_preflight_mismatched_channel_dimensions(tmp_path):
    a=np.zeros((32,32),np.uint16);b=np.zeros((31,32),np.uint16)
    p=tmp_path/"a.tif";q=tmp_path/"b.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,b)
    d={"schema":1,"assay":"coloc","settings":defaults("coloc"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p),"signal":str(q)}]}
    with pytest.raises(ValueError,match="dimensions"):preflight(d)

def test_preflight_accepts_explicit_yxs_rgb_tiff_components(tmp_path):
    paths=[]
    for index in (0,1,2):
        a=np.zeros((32,32,4),np.uint8);a[...,index]=80;a[...,3]=255
        p=tmp_path/f"component-{index}.tif";tifffile.imwrite(p,a,photometric="rgb");paths.append(p)
    case={"group":"G1","replicate":"R1","field":"1",
          "image":str(paths[0]),"image_channel":0,
          "nuclei":str(paths[2]),"nuclei_channel":2,
          "cell_marker":str(paths[1]),"cell_marker_channel":1}
    d={"schema":1,"assay":"nc_auto","settings":defaults("nc_auto"),"cases":[case]}
    assert preflight(d)=={"fields":1,"groups":1,"replicates":1,"locked":False}
