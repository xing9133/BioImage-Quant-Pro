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


def test_mock_api(monkeypatch):
    import io
    from bioimage_quant import ai_advisor
    captured={}
    class Opener:
        def open(self,req,timeout):
            captured.update(url=req.full_url,body=json.loads(req.data),timeout=timeout)
            return io.BytesIO(json.dumps({"choices":[{"message":{"content":json.dumps(proposal())}}]}).encode())
    monkeypatch.setattr(ai_advisor.urllib.request,"build_opener",lambda *args:Opener())
    r=request_proposals("deepseek","deepseek-flash","test-key",{},"weak stain",consent=True)
    assert r["candidates"][0]["parameters"]["threshold"]==.15
    assert captured["url"]=="https://api.deepseek.com/chat/completions"
    assert "test-key" not in json.dumps(captured["body"])

def test_mock_codex(monkeypatch):
    from types import SimpleNamespace
    from bioimage_quant import codex_bridge
    monkeypatch.setattr(codex_bridge,"executable",lambda:"official-codex")
    monkeypatch.setenv("OPENAI_API_KEY","not-forwarded")
    calls=[]
    def run(args,**kw):
        calls.append(args)
        assert "OPENAI_API_KEY" not in kw["env"]
        if args[1:]==["login","status"]:return SimpleNamespace(returncode=0,stdout="Logged in using ChatGPT",stderr="")
        from pathlib import Path
        assert args[args.index("--sandbox")+1]=="read-only"
        assert "--ignore-user-config" in args
        Path(args[args.index("--output-last-message")+1]).write_text(json.dumps(proposal()))
        return SimpleNamespace(returncode=0)
    monkeypatch.setattr(codex_bridge.subprocess,"run",run)
    assert codex_bridge.status()=="chatgpt"
    assert codex_bridge.advise({},"weak signal",consent=True)["candidates"][0]["parameters"]["threshold"]==.15
    assert len(calls)==3


def test_registry_and_lock(tmp_path):
    from bioimage_quant.adaptive import calibrate_only,test_locked as evaluate_locked
    from bioimage_quant.recipe_registry import save_version,export_job,load_version
    cases=[];lines=["group,replicate,field,partition,mask"]
    for i,(x,partition) in enumerate(((3,"calibration"),(9,"test"))):
        a=np.full((40,40,3),235,np.uint8);a[5:10,x:x+5]=[130,80,135]
        m=np.zeros((40,40),np.uint16);m[5:10,x:x+5]=1
        p=tmp_path/f"img{i}.png";q=tmp_path/f"ref{i}.tif";Image.fromarray(a).save(p);tifffile.imwrite(q,m)
        cases.append({"group":"g","replicate":f"r{i}","field":"1","image":str(p)})
        lines.append(f"g,r{i},1,{partition},{q.name}")
    job={"schema":1,"assay":"transwell","settings":{"parameters":{"threshold":.3,"min_area":5,"pixel_size_um":.7}},"cases":cases}
    csv=tmp_path/"split.csv";csv.write_text("\n".join(lines))
    trial=tmp_path/"trial";r=calibrate_only(job,csv,proposal(.15),trial)
    assert r["status"]=="locked_not_tested" and not (trial/"evaluation.json").exists()
    assert evaluate_locked(trial)["test_candidate"]["metrics"]["object_f1"]==1
    with pytest.raises(FileExistsError):evaluate_locked(trial)
    path=save_version(trial,tmp_path/"registry")
    assert "img0.png" not in path.read_text()
    job["settings"]["parameters"]["pixel_size_um"]=.9
    c=export_job(path,job,tmp_path/"candidate.json","candidate")
    b=export_job(path,job,tmp_path/"baseline.json","baseline")
    assert c["settings"]["parameters"]["threshold"]==.15 and b["settings"]["parameters"]["threshold"]==.3
    assert c["settings"]["parameters"]["pixel_size_um"]==.9
    with pytest.raises(FileExistsError):export_job(path,job,tmp_path/"baseline.json","baseline")
    path.write_text("{}")
    with pytest.raises(ValueError):load_version(path)
    trial2=tmp_path/"tampered";calibrate_only(job,csv,proposal(.15),trial2)
    (trial2/"locked_job.json").write_text("{}")
    with pytest.raises(ValueError):evaluate_locked(trial2)


def test_multiround_is_calibration_only(tmp_path,monkeypatch):
    from bioimage_quant import adaptive
    job={"schema":1,"assay":"transwell","settings":{"parameters":{"threshold":.5,"min_area":10}},"cases":[]}
    monkeypatch.setattr(adaptive,"read_split",lambda *_:{"calibration":["CAL"],"test":["HOLDOUT"]})
    calls=[]
    def evaluate(job,entries,parameters):
        assert entries==["CAL"]
        calls.append(parameters)
        score=1-abs(parameters["threshold"]-.2)
        return {"metrics":{"object_f1":score,"dice":score,"absolute_count_error":1},"fields":[],"independent_repeats":1}
    monkeypatch.setattr(adaptive,"evaluate_recipe",evaluate)
    r=adaptive.calibrate_only(job,"unused",proposal(.4),tmp_path/"trial",rounds=3)
    assert len(r["round_history"])==3
    assert 3<len(calls)<=25
    assert r["round_history"][-1]["selected_score"]>r["round_history"][0]["selected_score"]
    assert not (tmp_path/"trial/evaluation.json").exists()
    with pytest.raises(ValueError):adaptive.calibrate_only(job,"unused",proposal(.4),tmp_path/"bad",rounds=4)
