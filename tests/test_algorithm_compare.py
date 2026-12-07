import copy
import numpy as np
import tifffile
import pytest
from bioimage_quant.algorithm_compare import compare_jobs,lock_inputs

def jobs(tmp_path):
    image=np.full((48,48),100,np.uint16)
    image[8:12,8:12]=700;image[24:28,24:28]=400
    p=tmp_path/"image.tif";tifffile.imwrite(p,image)
    a={"schema":1,"assay":"bodipy","settings":{"threshold":500,"min_area":3,"pixel_size_um":.2},"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]}
    b=copy.deepcopy(a);b["settings"]["threshold"]=300
    return a,b

def test_matched_comparison_with_independent_reference(tmp_path):
    a,b=jobs(tmp_path)
    original=copy.deepcopy(a)
    ref=np.zeros((48,48),np.uint16);ref[8:12,8:12]=1;ref[24:28,24:28]=2
    tifffile.imwrite(tmp_path/"ref.tif",ref)
    csv=tmp_path/"refs.csv";csv.write_text("group,replicate,field,partition,mask\nG,R,F,test,ref.tif\n",encoding="utf-8")
    out=tmp_path/"compare"
    report=compare_jobs(a,b,out,csv,True)
    assert a==original and report["status"]=="review_required"
    row=report["rows"][0]
    assert row["agreement"]["a_only_pixels"]==0 and row["agreement"]["b_only_pixels"]==16
    assert row["agreement"]["count_delta"]==1
    assert row["reference"]["a"]["fn"]==1 and row["reference"]["b"]["object_f1"]==1
    assert report["replicates"][0]["complete"]
    assert (out/"case_00001"/"difference.png").exists()
    assert (out/"a"/"results.xlsx").exists() and (out/"b"/"results.xlsx").exists()
    with pytest.raises(FileExistsError):compare_jobs(a,b,out)
    with pytest.raises(ValueError):compare_jobs(a,b,tmp_path/"denied",csv)

def test_comparison_rejects_changed_scale_or_samples(tmp_path):
    a,b=jobs(tmp_path)
    b["settings"]["pixel_size_um"]=.4
    with pytest.raises(ValueError):lock_inputs(a,b)
    b=copy.deepcopy(a);b["cases"][0]["roi"]=[0,0,10,10]
    with pytest.raises(ValueError):lock_inputs(a,b)

def test_agreement_without_reference_is_not_accuracy(tmp_path):
    a,b=jobs(tmp_path)
    report=compare_jobs(a,b,tmp_path/"comparison")
    assert "reference" not in report["rows"][0]
    assert "not accuracy" in report["limitations"]
