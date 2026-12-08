import numpy as np
import tifffile
import pytest
from bioimage_quant.instance_edit import edit_instance,split_instance,EditHistory
from bioimage_quant.assay_runner import run_job
from bioimage_quant.assay_review import save_correction
from bioimage_quant.modern_ui import defaults

def test_merge_only_touching_and_undo_redo():
    a=np.zeros((32,32),np.int32);a[4:12,4:8]=1;a[4:12,8:12]=2;a[20:24,20:24]=3
    region=np.ones_like(a,bool)
    b=edit_instance(a,region,"merge",(5,5),(9,5))
    assert np.array_equal(a>0,b>0) and set(np.unique(b))=={0,1,3}
    assert np.array_equal(b[a==3],a[a==3])
    with pytest.raises(ValueError,match="touching"):edit_instance(a,region,"merge",(5,5),(21,21))
    h=EditHistory();layers={"labels":b}
    h.record("labels",a);assert h.undo(layers)=="labels" and np.array_equal(layers["labels"],a)
    assert h.redo(layers)=="labels" and np.array_equal(layers["labels"],b)
    h.undo(layers);c=edit_instance(a,region,"delete",(21,21));h.record("labels",a);layers["labels"]=c
    assert h.redo(layers) is None and 3 not in np.unique(c)

def test_cut_split_and_other_objects_unchanged():
    a=np.zeros((32,32),np.int32);a[4:16,4:24]=1;a[20:24,12:16]=2
    region=np.ones_like(a,bool);region[:,0]=False
    b=split_instance(a,region,1,(13,2),(13,18),1)
    assert set(np.unique(b))=={0,1,2,3}
    assert np.all(b[a==2]==2) and np.all((b>0)<=(a>0))
    assert not b[:,0].any()
    with pytest.raises(ValueError,match="did not separate"):split_instance(a,region,1,(12,9),(14,9),1)

def test_split_review_recompute_from_original_signal(tmp_path):
    a=np.zeros((32,32),np.uint16);a[4:16,4:24]=900
    p=tmp_path/"a.tif";tifffile.imwrite(p,a)
    d={"schema":1,"assay":"bodipy","settings":defaults("bodipy"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]}
    r,f=run_job(d,tmp_path/"baseline");assert not f
    folder=tmp_path/"baseline"/"case_00001";labels=tifffile.imread(folder/"labels.tif");region=tifffile.imread(folder/"roi.tif")>0
    b=split_instance(labels,region,1,(13,2),(13,18),1)
    save_correction(folder,{"labels":b},"reviewer")
    r2,f2=run_job(d,tmp_path/"reviewed",review_root=tmp_path/"baseline");assert not f2
    assert r[0]["metrics"]["droplet_candidate_count"]==1
    assert r2[0]["reviewed"] and r2[0]["metrics"]["droplet_candidate_count"]==2
    assert np.array_equal(tifffile.imread(folder/"labels.tif"),labels)
    assert np.count_nonzero(b)==np.count_nonzero(tifffile.imread(tmp_path/"reviewed"/"case_00001"/"labels.tif"))
    assert np.array_equal(tifffile.imread(p),a)

def test_history_budget():
    a=np.zeros((16,16),np.int32);h=EditHistory(budget=a.nbytes,max_steps=10)
    h.record("x",a);h.record("x",a.copy());assert len(h.undo_stack)==1


def test_invalid_second_review_layer_does_not_leave_partial_confirmation(tmp_path):
    a=np.zeros((32,32),np.uint16);a[4:10,4:10]=900
    p=tmp_path/"red.tif";q=tmp_path/"green.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,a)
    d={"schema":1,"assay":"tandem","settings":defaults("tandem"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p),"signal":str(q)}]}
    r,f=run_job(d,tmp_path/"baseline");assert not f
    folder=tmp_path/"baseline"/"case_00001";red=tifffile.imread(folder/"labels.tif");green=tifffile.imread(folder/"green_labels.tif")
    with pytest.raises(ValueError):save_correction(folder,{"labels":red,"green_labels":green[:-1]},"reviewer")
    assert not (folder/"review").exists()
    save_correction(folder,{"labels":red,"green_labels":green},"reviewer")
    assert (folder/"review"/"confirmation.json").exists()
