import numpy as np
import pytest
from scipy.ndimage import label
from nuclear_source_fixture import make_job,SOURCE
from bioimage_quant.source_studio import create_workspace,calibrate_source,test_source as holdout
from bioimage_quant.source_registry import register_source,export_source_job
from bioimage_quant.assay_runner import run_job
from bioimage_quant import source_studio
from bioimage_quant.source_advisor import source_prompt

def predict(s,a,r,i):
    assert a.ndim==2 and a.dtype==np.uint16 and a.max()==18000
    return label((a>=10000)&r)[0]

@pytest.mark.parametrize("assay,metric",[("if","positive_nuclear_percent"),("tunel","positive_nuclear_percent"),("edu","edu_positive_percent"),("if_multi","A_positive_nuclear_percent")])
def test_nuclear_source_batch(tmp_path,monkeypatch,assay,metric):
    job,csv=make_job(tmp_path,assay)
    work=tmp_path/"candidate";create_workspace(work,SOURCE,assay=assay)
    assert "uint16" in (work/"CONTRACT.txt").read_text()
    trial=tmp_path/"trial"
    c=calibrate_source(job,csv,work,trial,"sha256:"+"b"*64,predict)
    assert c["baseline"]["metrics"]["object_f1"]==0 and c["candidate"]["metrics"]["object_f1"]==1
    assert holdout(trial,predict)["candidate"]["metrics"]["object_f1"]==1
    entry=register_source(trial,tmp_path/"registry","test","reviewer",True)
    custom=export_source_job(entry,job,tmp_path/"custom.json")
    monkeypatch.setattr(source_studio,"docker_predict",predict)
    rec,fail=run_job(custom,tmp_path/"out",allow_custom_source=True)
    assert not fail and len(rec)==2
    assert all(r["metrics"]["nuclear_count"]==2 and r["metrics"][metric]==50 for r in rec)
    assert rec[0]["effective"]["custom_source"]["scope"]=="nuclear_segmentation_only"
    if assay in ("if","tunel"):
        assert rec[0]["metrics"]["nuclear_mfi_raw"]==21100
    base=export_source_job(entry,job,tmp_path/"baseline.json","baseline")
    rec,fail=run_job(base,tmp_path/"baseline")
    assert not fail and rec[0]["metrics"]["nuclear_count"]==0
    custom["settings"]["min_area"]=6
    with pytest.raises(ValueError):run_job(custom,tmp_path/"wrong",allow_custom_source=True)
    assert "native 2D uint8 or uint16" in source_prompt("weak nuclei",assay)
