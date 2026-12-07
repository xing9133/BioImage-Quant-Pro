import numpy as np
import tifffile
from bioimage_quant.assay_runner import run_job
from bioimage_quant.assay_review import save_correction
from bioimage_quant.source_nuclear import SOURCE_ASSAYS,source_contract
from bioimage_quant.source_neuro import puncta_baseline,puncta_scores
from bioimage_quant.modern_ui import defaults,ENUMS
from bioimage_quant.sample_manager import columns

def test_bodipy_adaptive_source_baseline_matches_assay():
    from bioimage_quant.lipid import lipid_fluorescence
    image=np.full((48,48),1000,np.uint16)
    image[10:14,10:14]=1500
    image[25:28,26:29]=1600
    cfg=defaults("bodipy")
    cfg.update(threshold=500,threshold_mode="local_contrast",contrast_floor=100.,background_window=15)
    assert "bodipy" in SOURCE_ASSAYS and "lipid droplet" in source_contract("bodipy")[0]
    region=np.ones(image.shape,bool)
    ref=lipid_fluorescence(image,**cfg).labels
    pred=puncta_baseline(image,region,cfg)
    assert np.array_equal(ref,pred) and ref.max()==2
    assert all(v==0 for v in puncta_scores(image,ref,pred).values())
    assert "local_contrast" in ENUMS["threshold_mode"]

def test_tandem_review_two_channels_and_recompute(tmp_path):
    red=np.zeros((40,40),np.uint16);green=red.copy()
    red[10:14,10:14]=1000;red[25:29,25:29]=1000
    green[10:14,10:14]=1000
    for name,a in (("red",red),("green",green)):
        tifffile.imwrite(tmp_path/(name+".tif"),a)
    job={"schema":1,"assay":"tandem","settings":defaults("tandem"),"cases":[{
        "group":"G1","replicate":"R1","field":"F1","image":str(tmp_path/"red.tif"),"signal":str(tmp_path/"green.tif")}]}
    auto=tmp_path/"auto"
    records,failures=run_job(job,auto)
    assert not failures and records[0]["metrics"]["double_positive_count"]==1
    folder=auto/"case_00001"
    labels=tifffile.imread(folder/"labels.tif")
    gl=tifffile.imread(folder/"green_labels.tif")
    gl[:]=0
    save_correction(folder,{"labels":labels,"green_labels":gl},"test")
    records,failures=run_job(job,tmp_path/"reviewed",review_root=auto)
    assert not failures and records[0]["reviewed"]
    assert records[0]["metrics"]["red_only_count"]==2
    assert records[0]["metrics"]["double_positive_count"]==0
    assert records[0]["metrics"]["red_only_to_double_positive_ratio"] is None
    assert records[0]["effective"]["green_label_source"]=="reviewed correction"
    assert "green_labels" in columns("tandem",job["settings"])[1]
