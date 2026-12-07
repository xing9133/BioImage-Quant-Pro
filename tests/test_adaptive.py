import json
import numpy as np
import pytest
import tifffile
from PIL import Image
from bioimage_quant.adaptive import parse_proposals,calibrate,read_split
from bioimage_quant.ai_advisor import request_proposals

def proposal(t=.15):return {"candidates":[{"parameters":{"threshold":t},"reason":"test"}]}

def test_schema():
    assert parse_proposals(proposal())[0]["parameters"]["threshold"]==.15
    for bad in ({"exec":"print(1)"},{"candidates":[{"parameters":{"pixel_size_um":2},"reason":"bad"}]},proposal(float("nan")),{"candidates":[{"parameters":{"watershed":"true"},"reason":"bad"}]}):
        with pytest.raises(ValueError):parse_proposals(bad)
    with pytest.raises(ValueError):request_proposals("deepseek","deepseek-flash","key",{},"test")

def test_calibration_lock(tmp_path):
    cases=[];rows=["group,replicate,field,partition,mask"]
    for i,(x,partition) in enumerate(((3,"calibration"),(9,"test"))):
        a=np.full((40,40,3),235,np.uint8);a[5:10,x:x+5]=[130,80,135]
        m=np.zeros((40,40),np.uint16);m[5:10,x:x+5]=1
        p=tmp_path/f"a{i}.png";q=tmp_path/f"m{i}.tif";Image.fromarray(a).save(p);tifffile.imwrite(q,m)
        cases.append({"group":"g","replicate":f"r{i}","field":"1","image":str(p)})
        rows.append(f"g,r{i},1,{partition},{q.name}")
    job={"schema":1,"assay":"transwell","settings":{"parameters":{"threshold":.3,"min_area":5}},"cases":cases}
    ref=tmp_path/"reference.csv";ref.write_text("\n".join(rows))
    r=calibrate(job,ref,proposal(.15),tmp_path/"out")
    assert r["selected_id"]==1 and r["test_candidate"]["metrics"]["object_f1"]==1
    assert r["test_baseline"]["metrics"]["object_f1"]==0 and r["status"]=="review_required"
    assert json.loads((tmp_path/"out/locked_job.json").read_text())["settings"]["parameters"]["threshold"]==.15
    assert job["settings"]["parameters"]["threshold"]==.3
    ref.write_text("\n".join(rows).replace("g,r1,1,test","g,r0,1,test"))
    with pytest.raises(ValueError):read_split(job,ref)
