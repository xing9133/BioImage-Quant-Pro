import numpy as np
import tifffile
import pytest
from bioimage_quant import pair_sources
from bioimage_quant.assay_runner import run_job
from bioimage_quant.pair_validation import validate_job

def test_tandem_registered_sources_batch_and_independent_class_validation(tmp_path,monkeypatch):
    red=np.zeros((48,48),np.uint16);green=np.zeros_like(red)
    red[8:12,8:12]=1000;red[24:28,24:28]=1000
    green[8:12,8:12]=700
    rm=np.zeros_like(red);gm=np.zeros_like(green)
    rm[8:12,8:12]=1;rm[24:28,24:28]=2;gm[8:12,8:12]=1
    for name,a in (("red",red),("green",green),("rm",rm),("gm",gm)):
        tifffile.imwrite(tmp_path/(name+".tif"),a)
    settings={"red_threshold":500,"green_threshold":500,"min_area":3,"min_overlap_fraction":.3,
              "pair_sources":{"a":{"path":"r.json","id":"r"},"b":{"path":"g.json","id":"g"}}}
    def fake_entry(path,ident):
        return {"assay":"puncta","fixed_settings":{"threshold":500,"min_area":3},
                "source":ident,"source_sha256":ident,"image_id":"synthetic"}
    monkeypatch.setattr(pair_sources,"load_source",fake_entry)
    def predict(src,a,roi,imgid):
        assert np.array_equal(a,red if src=="r" else green)
        return (rm if src=="r" else gm).astype(np.int32)
    monkeypatch.setattr(pair_sources,"docker_predict",predict)
    case={"group":"G","replicate":"R","field":"F","image":str(tmp_path/"red.tif"),"signal":str(tmp_path/"green.tif")}
    job={"schema":1,"assay":"tandem","settings":settings,"cases":[case]}
    with pytest.raises(ValueError):run_job(job,tmp_path/"denied")
    records,failures=run_job(job,tmp_path/"batch",allow_custom_source=True)
    assert not failures
    assert records[0]["metrics"]["double_positive_count"]==1
    assert records[0]["metrics"]["red_only_count"]==1
    assert records[0]["effective"]["green_label_source"]=="registered channel source"
    assert records[0]["effective"]["custom_source"]["a"]["id"]=="r"
    csv=tmp_path/"reference.csv"
    csv.write_text("group,replicate,field,partition,mask_a,mask_b\nG,R,F,test,rm.tif,gm.tif\n",encoding="utf-8")
    report=validate_job(job,csv,tmp_path/"evaluation",allow_custom_source=True,predict=predict)
    assert report["assay"]=="tandem"
    assert report["joint_acceptance"]["status"]=="retain_baseline"
    assert report["aggregate"]["candidate"]["double_positive_class_f1"]["mean"]==1
    assert report["aggregate"]["candidate"]["red_only_class_f1"]["mean"]==1
    assert report["aggregate"]["candidate"]["ambiguous_class_f1"]["mean"] is None
    assert report["fields"][0]["confusion"]["candidate"]["red_only"]["red_only"]==1
    with pytest.raises(ValueError):pair_sources.resolve_sources({**settings,"green_mode":"local_contrast"},"tandem")
    with pytest.raises(ValueError):pair_sources.resolve_sources({**settings,"green_threshold":501},"tandem")

def test_joint_gate_rejects_class_degradation_and_missingness():
    from bioimage_quant.tandem_validation import joint_acceptance
    b={"red_only_class_f1":.8,"double_positive_class_f1":.7,"absolute_red_only_count_error":3}
    def check(c):return joint_acceptance([{"replicate":"r","field":"f","baseline":b,"candidate":c}])["status"]
    assert check({**b,"red_only_class_f1":.9})=="review_required_improvement"
    assert check({**b,"red_only_class_f1":.9,"double_positive_class_f1":.6})=="retain_baseline"
    assert check({**b,"red_only_class_f1":.9,"double_positive_class_f1":None})=="retain_baseline"
