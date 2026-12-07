import json
import numpy as np
import tifffile
import pytest
from bioimage_quant.validation_campaign import freeze_campaign,run_campaign
from bioimage_quant.channel_validation import binary_scores,binary_reference

def test_channel_campaign_independent_masks(tmp_path):
    a=np.zeros((20,20),np.uint16);b=a.copy();a[2:6,2:6]=500;b[4:8,4:8]=600
    refs=[a>0,b>0];refs[1][7,7]=False
    paths={}
    for key,arr in (("image",a),("signal",b),("mask_a",refs[0].astype(np.uint8)),("mask_b",refs[1].astype(np.uint8))):
        p=tmp_path/(key+".tif");tifffile.imwrite(p,arr);paths[key]=str(p)
    c={"group":"G","replicate":"M1","field":"F1","image":paths["image"],"signal":paths["signal"],"specimen_type":"tissue_section","anatomical_region":"CA1","marker_a_name":"IBA1","marker_b_name":"CD68"}
    job={"schema":1,"assay":"coloc","settings":{"threshold_a":100,"threshold_b":100},"cases":[c]}
    (tmp_path/"job.json").write_text(json.dumps(job),encoding="utf-8")
    ref=tmp_path/"ref.csv";ref.write_text("group,replicate,field,partition,mask_a,mask_b\nG,M1,F1,test,mask_a.tif,mask_b.tif\n",encoding="utf-8")
    plan={"schema":1,"datasets":[{"id":"synthetic","data_kind":"synthetic","origin":"unit test","license_or_permission":"generated","mode":"channel_masks","job":"job.json","reference_csv":"ref.csv"}]}
    p=tmp_path/"plan.json";p.write_text(json.dumps(plan),encoding="utf-8")
    lock=tmp_path/"locked.json";freeze_campaign(p,lock)
    report=run_campaign(lock,tmp_path/"run",True)
    assert report["status"]=="review_required" and report["synthetic_fields_evaluated"]==1 and report["real_fields_evaluated"]==0
    m=report["datasets"][0]["metrics"]
    assert m["mask_a"]["mean_replicate_dice"]==1
    assert m["mask_b"]["mean_replicate_dice"]==pytest.approx(30/31)
    assert m["ab_overlap"]["mean_replicate_dice"]==1
    tifffile.imwrite(tmp_path/"mask_b.tif",np.zeros_like(a,dtype=np.uint8))
    report=run_campaign(lock,tmp_path/"changed",True)
    assert report["status"]=="incomplete" and report["synthetic_fields_evaluated"]==0

def test_mask_reference_guards(tmp_path):
    a=np.zeros((4,4),bool);assert binary_scores(a,a)["dice"] is None
    b=a.copy();b[0,0]=True;assert binary_scores(a,b)["dice"]==0
    p=tmp_path/"invalid.tif";tifffile.imwrite(p,b.astype(np.uint8))
    with pytest.raises(ValueError):binary_reference(p,a)


def test_organelle_near_full_qc_is_advisory(tmp_path):
    from bioimage_quant.assay_runner import run_job
    a=np.full((32,32),250,np.uint16);p=tmp_path/"mito.tif";tifffile.imwrite(p,a)
    job={"schema":1,"assay":"mitochondria","settings":{"threshold":100,"min_area":5},"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]}
    records,failures=run_job(job,tmp_path/"mito");assert not failures
    r=records[0];assert r["effective"]["segmentation_qc"]["flag"]=="near_full"
    assert r["metrics"]["mitochondrial_footprint_px2"]==1024
    assert any("QC: near_full" in w for w in r["warnings"])
