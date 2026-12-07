import pytest
from bioimage_quant.source_registry import register_source,export_source_job,load_source
from bioimage_quant.source_loop import run_loop
from bioimage_quant.source_studio import EXAMPLE,test_source as holdout
from bioimage_quant.assay_runner import run_job
from test_source_loop import fixture,predictor

def test_registry_batch_and_rollback(tmp_path,monkeypatch):
    job,csv=fixture(tmp_path);trial=tmp_path/"trial"
    run_loop(job,csv,EXAMPLE,trial,"sha256:"+"a"*64,rounds=1,consent=True,predict=predictor)
    with pytest.raises(FileNotFoundError):register_source(trial,tmp_path/"registry","test","reviewer",True)
    holdout(trial,predictor)
    with pytest.raises(ValueError):register_source(trial,tmp_path/"registry","test","reviewer")
    path=register_source(trial,tmp_path/"registry","test","reviewer",True)
    entry=load_source(path);assert "private0.png" not in path.read_text()
    new=export_source_job(path,job,tmp_path/"custom.json")
    with pytest.raises(ValueError):run_job(new,tmp_path/"not_allowed")
    from bioimage_quant import source_studio
    monkeypatch.setattr(source_studio,"docker_predict",predictor)
    rec,fail=run_job(new,tmp_path/"custom",allow_custom_source=True)
    assert not fail and len(rec)==2 and rec[0]["metrics"]["object_count"]==1
    assert rec[0]["effective"]["custom_source"]["source_sha256"]==entry["source_sha256"]
    assert (tmp_path/"custom/case_00001/custom_source_snapshot.json").is_file()
    base=export_source_job(path,job,tmp_path/"base.json","baseline")
    rec,fail=run_job(base,tmp_path/"base")
    assert not fail and rec[0]["metrics"]["object_count"]==0
    new["settings"]["parameters"]["min_area"]=6
    with pytest.raises(ValueError):run_job(new,tmp_path/"changed",allow_custom_source=True)
    path.write_text("{}")
    with pytest.raises(ValueError):load_source(path)
