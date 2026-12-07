import json
import numpy as np
import pytest
from PIL import Image
import tifffile
from bioimage_quant.source_studio import EXAMPLE,test_source as holdout
from bioimage_quant.source_loop import run_loop,validate_feedback

def fixture(tmp_path):
    cases=[];rows=["group,replicate,field,partition,mask"]
    for i,(x,part) in enumerate(((3,"calibration"),(9,"test"))):
        a=np.full((40,40,3),235,np.uint8);a[5:10,x:x+5]=[130,80,135]
        m=np.zeros((40,40),np.uint16);m[5:10,x:x+5]=1
        p=tmp_path/f"private{i}.png";q=tmp_path/f"mask{i}.tif";Image.fromarray(a).save(p);tifffile.imwrite(q,m)
        cases.append({"group":"PRIVATE_GROUP","replicate":f"PRIVATE_R{i}","field":"1","image":str(p)})
        rows.append(f"PRIVATE_GROUP,PRIVATE_R{i},1,{part},{q.name}")
    csv=tmp_path/"split.csv";csv.write_text("\n".join(rows))
    return {"schema":1,"assay":"transwell","settings":{"parameters":{"threshold":.3,"min_area":5}},"cases":cases},csv

def predictor(source,rgb,eligible,image_id):
    from scipy.ndimage import label
    if ".15" not in source:return np.zeros(eligible.shape,np.int32)
    a=rgb.astype(float)/255
    return label((np.minimum(a[...,0],a[...,2])-a[...,1]>=.15)&eligible)[0]

def test_loop_and_holdout(tmp_path):
    job,csv=fixture(tmp_path);calls=[]
    def revision(s,feedback,timeout):
        validate_feedback(feedback);calls.append(feedback)
        assert "PRIVATE" not in json.dumps(feedback) and "private" not in json.dumps(feedback)
        assert feedback["best"]["error_totals"]["fn"]==1
        return {"source":EXAMPLE,"reason":"mock repair"}
    out=tmp_path/"loop";r=run_loop(job,csv,EXAMPLE.replace(".15",".8"),out,"sha256:"+"a"*64,consent=True,revise=revision,predict=predictor)
    assert len(calls)==1 and r["selected_round"]==2 and r["status"]=="locked_not_tested"
    assert not (out/"holdout_diagnostics").exists()
    assert holdout(out,predictor)["candidate"]["metrics"]["object_f1"]==1

def test_no_improvement_and_duplicate(tmp_path):
    job,csv=fixture(tmp_path);bad=EXAMPLE.replace(".15",".8")
    out=tmp_path/"loop";r=run_loop(job,csv,bad,out,"sha256:"+"a"*64,rounds=2,consent=True,revise=lambda *a:{"source":bad,"reason":"same"},predict=predictor)
    assert r["status"]=="baseline_retained" and r["history"][-1]["status"]=="duplicate_source"
    assert not (out/"source_lock.json").exists()
    with pytest.raises(ValueError):run_loop(job,csv,bad,tmp_path/"bad","sha256:"+"a"*64)
    with pytest.raises(ValueError):validate_feedback({"baseline":{},"best":None,"last_failure":None})


def test_user_budget(tmp_path):
    job,csv=fixture(tmp_path);bad=EXAMPLE.replace(".15",".8");calls=[]
    def revision(s,feedback,t):
        calls.append(t)
        return {"source":bad,"reason":"duplicate"}
    r=run_loop(job,csv,bad,tmp_path/"flex","sha256:"+"a"*64,rounds=7,budget_seconds=None,request_timeout=240,early_stop=False,consent=True,revise=revision,predict=predictor)
    assert r["remote_calls"]==6 and calls==[240]*6
    assert r["budget_seconds"] is None and r["early_stop"] is False


def test_visual_feedback_calibration_only(tmp_path):
    from pathlib import Path
    job,csv=fixture(tmp_path);calls=[]
    def visual_revision(s,feedback,t,images):
        assert len(images)==1
        path=Path(images[0]);assert "calibration" in path.name
        with Image.open(path) as im:assert im.size==(1536,550)
        calls.append(path)
        return {"source":EXAMPLE,"reason":"mock visual correction"}
    out=tmp_path/"visual"
    r=run_loop(job,csv,EXAMPLE.replace(".15",".8"),out,"sha256:"+"a"*64,rounds=2,consent=True,predict=predictor,visual_consent=True,revise_visual=visual_revision)
    assert len(calls)==1 and r["selected_round"]==2 and r["visual_feedback_enabled"]
    assert not (out/"holdout_diagnostics").exists()
    with pytest.raises(ValueError):run_loop(job,csv,EXAMPLE,tmp_path/"invalid","sha256:"+"a"*64,consent=True,visual_consent=True)
