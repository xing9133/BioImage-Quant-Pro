import numpy as np
import pytest
from bioimage_quant.neuro_extra import puncta_pair
from bioimage_quant.pair_validation import relation_scores,validate_job
from bioimage_quant.assay_runner import run_job
from bioimage_quant.sample_manager import columns

def test_same_count_wrong_pair():
    a=np.zeros((40,40),np.uint16);b=a.copy();c=a.copy()
    a[5:9,5:9]=1;a[25:29,25:29]=2
    b[5:9,7:11]=1
    c[25:29,27:31]=1
    x=puncta_pair(a,b,1,1,labels_a=a,labels_b=b,min_area=1)
    y=puncta_pair(a,b,1,1,labels_a=a,labels_b=c,min_area=1)
    assert x.metrics["matched_pair_count"]==y.metrics["matched_pair_count"]==1
    s=relation_scores(x,y)
    assert s["pair_f1"]==0 and s["absolute_pair_count_error"]==0
    assert s["a_overlap_membership_f1"]==0

def test_pair_validation_files(tmp_path):
    import tifffile
    a=np.zeros((40,40),np.uint16);b=a.copy();la=a.copy();lb=b.copy()
    a[5:9,5:9]=1000;la[5:9,5:9]=1
    b[5:9,7:11]=300;lb[5:9,7:11]=1
    for name,img in (("a",a),("b",b),("la",la),("lb",lb),("pred_a",la),("pred_b",lb)):tifffile.imwrite(tmp_path/(name+".tif"),img)
    c={"group":"g","replicate":"r","field":"1","image":str(tmp_path/"a.tif"),"signal":str(tmp_path/"b.tif"),"labels_a":str(tmp_path/"pred_a.tif"),"labels_b":str(tmp_path/"pred_b.tif")}
    job={"schema":1,"assay":"puncta_pair","settings":{"threshold_a":500,"threshold_b":500},"cases":[c]}
    csv=tmp_path/"test.csv";csv.write_text("group,replicate,field,partition,mask_a,mask_b\ng,r,1,test,la.tif,lb.tif")
    r=validate_job(job,csv,tmp_path/"validation")
    assert r["aggregate"]["baseline"]["pair_f1"]["mean"]==0
    assert r["aggregate"]["candidate"]["pair_f1"]["mean"]==1
    assert r["aggregate"]["baseline"]["absolute_b_overlapping_percent_error_pp"]["valid_repeats"]==0
    rec,fail=run_job(job,tmp_path/"batch")
    assert not fail and rec[0]["metrics"]["matched_pair_count"]==1
    assert (tmp_path/"batch/case_00001/channel_b_objects.csv").exists()
    assert {"labels_a","labels_b"}<=set(columns("puncta_pair",{})[1])
    with pytest.raises(FileExistsError):validate_job(job,csv,tmp_path/"validation")


def test_registered_pair_sources(tmp_path,monkeypatch):
    from pair_source_fixture import make_pair_sources
    from bioimage_quant import pair_sources
    def predict(s,a,r,i):return np.where((a==20000)&r,1,np.where((a==11000)&r,2,0)).astype(np.int32)
    job,csv=make_pair_sources(tmp_path,"sha256:"+"b"*64,predict)
    monkeypatch.setattr(pair_sources,"docker_predict",predict)
    with pytest.raises(ValueError):run_job(job,tmp_path/"unauthorized")
    rec,fail=run_job(job,tmp_path/"batch",allow_custom_source=True)
    assert not fail and rec[0]["metrics"]["matched_pair_count"]==2
    assert rec[0]["metrics"]["a_overlapping_percent"]==50
    assert (tmp_path/"batch/case_00001/custom_source_snapshot.json").is_file()
    r=validate_job(job,csv,tmp_path/"test",True,predict)
    assert r["aggregate"]["candidate"]["pair_f1"]["mean"]==1
    assert r["aggregate"]["baseline"]["pair_f1"]["mean"]==pytest.approx(2/3)
    job["settings"]["min_area"]=4
    with pytest.raises(ValueError):run_job(job,tmp_path/"changed",allow_custom_source=True)
