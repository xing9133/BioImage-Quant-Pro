import numpy as np
import pytest
from bioimage_quant.source_studio import inspect_source,create_workspace,source_from,validate_labels,EXAMPLE

def test_workspace(tmp_path):
    p=tmp_path/"candidate";info=create_workspace(p)
    assert source_from(p)==EXAMPLE
    assert info["status"]=="syntax_checked_not_trusted"
    (p/"candidate.py").write_text(EXAMPLE+"\n# edit")
    with pytest.raises(ValueError):source_from(p)
    with pytest.raises(ValueError):inspect_source("print('not an algorithm')")

def test_labels():
    a=np.zeros((10,10),np.int32);roi=np.ones_like(a,bool);a[2:4,2:4]=7
    assert validate_labels(a,roi).max()==1
    a[8,8]=7
    with pytest.raises(ValueError):validate_labels(a,roi)
    a[8,8]=0;roi[2,2]=False
    with pytest.raises(ValueError):validate_labels(a,roi)

def test_source_trial(tmp_path):
    from PIL import Image
    import tifffile
    from bioimage_quant.source_studio import calibrate_source,test_source as holdout
    cases=[];rows=["group,replicate,field,partition,mask"]
    for i,(x,part) in enumerate(((3,"calibration"),(9,"test"))):
        a=np.full((40,40,3),235,np.uint8);a[5:10,x:x+5]=[130,80,135]
        m=np.zeros((40,40),np.uint16);m[5:10,x:x+5]=1
        p=tmp_path/f"a{i}.png";q=tmp_path/f"m{i}.tif";Image.fromarray(a).save(p);tifffile.imwrite(q,m)
        cases.append({"group":"g","replicate":f"r{i}","field":"1","image":str(p)})
        rows.append(f"g,r{i},1,{part},{q.name}")
    csv=tmp_path/"split.csv";csv.write_text("\n".join(rows))
    job={"schema":1,"assay":"transwell","settings":{"parameters":{"threshold":.3,"min_area":5}},"cases":cases}
    work=tmp_path/"candidate";create_workspace(work);out=tmp_path/"trial"
    calls=[]
    def prediction(source,rgb,eligible,image_id):
        calls.append(1)
        from scipy.ndimage import label
        a=rgb.astype(float)/255
        return label((np.minimum(a[...,0],a[...,2])-a[...,1]>=.15)&eligible)[0]
    r=calibrate_source(job,csv,work,out,"sha256:"+"a"*64,prediction)
    assert len(calls)==1 and r["candidate"]["metrics"]["object_f1"]==1
    assert not (out/"source_evaluation.json").exists()
    assert (out/"calibration_diagnostics/field_001/error_map.png").is_file()
    assert not (out/"holdout_diagnostics").exists()
    ev=holdout(out,prediction)
    assert len(calls)==2 and ev["candidate"]["metrics"]["object_f1"]==1
    assert (out/"holdout_diagnostics/field_001/candidate_labels.tif").is_file()
    with pytest.raises(FileExistsError):holdout(out,prediction)
