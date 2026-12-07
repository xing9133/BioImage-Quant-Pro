import json
import numpy as np
import tifffile
import pytest
from bioimage_quant.validation_campaign import freeze_campaign,run_campaign

def test_frozen_campaign_separates_synthetic_and_checks_reference_changes(tmp_path):
    a=np.zeros((32,32),np.uint16);a[5:9,5:9]=1000
    image=tmp_path/"image.tif";tifffile.imwrite(image,a)
    mask=tmp_path/"mask.tif";tifffile.imwrite(mask,(a>0).astype(np.uint16))
    job={"schema":1,"assay":"bodipy","settings":{"threshold":500,"min_area":3},"cases":[{"group":"G","replicate":"R","field":"F","image":str(image)}]}
    (tmp_path/"job.json").write_text(json.dumps(job),encoding="utf-8")
    ref=tmp_path/"refs.csv";ref.write_text("group,replicate,field,partition,value,mask\nG,R,F,test,1,mask.tif\n",encoding="utf-8")
    plan={"schema":1,"datasets":[{"id":"synthetic-example","data_kind":"synthetic","origin":"synthetic unit test","license_or_permission":"test-generated","mode":"scalar","metric":"object_count","job":"job.json","reference_csv":"refs.csv"}]}
    p=tmp_path/"plan.json";p.write_text(json.dumps(plan),encoding="utf-8")
    lock=tmp_path/"locked.json";freeze_campaign(p,lock)
    with pytest.raises(ValueError):run_campaign(lock,tmp_path/"no")
    # Choose the actual native assay metric rather than guessing a field key.
    from bioimage_quant.lipid import lipid_fluorescence
    metrics=lipid_fluorescence(a,threshold=500,min_area=3).metrics
    key=next(k for k in ("droplet_count","object_count","component_count") if k in metrics)
    plan["datasets"][0]["metric"]=key;p.write_text(json.dumps(plan),encoding="utf-8")
    lock=tmp_path/"locked2.json";freeze_campaign(p,lock)
    r=run_campaign(lock,tmp_path/"run",True)
    assert r["status"]=="review_required" and r["real_fields_evaluated"]==0 and r["synthetic_fields_evaluated"]==1
    ref.write_text("changed",encoding="utf-8")
    r=run_campaign(lock,tmp_path/"changed",True)
    assert r["status"]=="incomplete" and r["synthetic_fields_evaluated"]==0
