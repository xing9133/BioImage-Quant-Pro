import numpy as np
import pytest
from scipy import ndimage as ndi
from bioimage_quant.source_studio import create_workspace,calibrate_source,test_source as holdout
from bioimage_quant.source_registry import register_source,export_source_job
from bioimage_quant.source_loop import nondegrading,rank,summary,validate_feedback
from bioimage_quant.assay_runner import run_job
from bioimage_quant import source_studio
from bioimage_quant.adaptive import read_split
from histology_source_fixture import make_histology_job,candidate_source

@pytest.mark.parametrize("assay",["ihc","masson","sirius_red"])
def test_stain_source(tmp_path,monkeypatch,assay):
    job,csv=make_histology_job(tmp_path,assay)
    def predictor(source,rgb,eligible,image_id):
        a=rgb.astype(float)
        assert int(eligible.sum())==900
        raw=a[...,2]-a[...,0] if assay=="masson" else a[...,0]-a[...,2]
        return ndi.label((raw>50)&eligible)[0]
    work=tmp_path/"candidate";create_workspace(work,candidate_source(assay),assay=assay)
    trial=tmp_path/"trial";c=calibrate_source(job,csv,work,trial,"sha256:"+"b"*64,predictor)
    assert c["candidate"]["metrics"]["dice"]==1 and c["candidate"]["metrics"]["tissue_dice"]==1
    assert c["candidate"]["metrics"]["absolute_positive_fraction_error_pp"]==0
    assert nondegrading(c["candidate"],c["baseline"]) and rank(c["candidate"])>rank(c["baseline"])
    assert validate_feedback({"baseline":summary(c["baseline"]),"best":summary(c["candidate"]),"last_failure":None})
    assert (trial/"calibration_diagnostics/field_001/fixed_tissue.tif").is_file()
    ev=holdout(trial,predictor)
    path=register_source(trial,tmp_path/"registry","Stain","reviewer",True)
    custom=export_source_job(path,job,tmp_path/"custom.json")
    monkeypatch.setattr(source_studio,"docker_predict",predictor)
    records,fail=run_job(custom,tmp_path/"out",allow_custom_source=True)
    assert not fail and len(records)==2
    metric="dab_positive_area_percent_tissue" if assay=="ihc" else "stain_positive_area_percent_tissue"
    assert all(r["metrics"]["tissue_area_px2"]==900 and r["metrics"][metric]==pytest.approx(100/9) for r in records)
    base=export_source_job(path,job,tmp_path/"base.json","baseline");old,fail=run_job(base,tmp_path/"base")
    assert not fail and old[0]["metrics"]["tissue_area_px2"]==900 and old[0]["metrics"][metric]==0
    if assay=="ihc":
        assert records[0]["metrics"]["dab_mean_od_tissue"]==old[0]["metrics"]["dab_mean_od_tissue"]
        assert ev["candidate"]["metrics"]["absolute_dab_iod_error_od_px2"]==0
    with pytest.raises(ValueError):read_split(job,missing_tissue_csv(csv,tmp_path))

def missing_tissue_csv(csv,root):
    p=root/"missing.csv";p.write_text("\n".join(",".join(l.split(",")[:-1]) for l in csv.read_text().splitlines()))
    return p

def test_stain_gate_ignores_connected_region_count():
    m={"dice":.7,"object_f1":1.,"absolute_count_error":0.,"tissue_dice":.9,"absolute_tissue_area_error_px2":10.,"absolute_positive_area_error_px2":30.,"absolute_positive_fraction_error_pp":5.}
    a={"metrics":m};b={"metrics":{**m,"dice":.8,"object_f1":.4,"absolute_count_error":5.,"absolute_positive_area_error_px2":20.,"absolute_positive_fraction_error_pp":3.}}
    assert nondegrading(b,a) and rank(b)>rank(a)
    b["metrics"]["tissue_dice"]=1.
    assert not nondegrading(b,a)
