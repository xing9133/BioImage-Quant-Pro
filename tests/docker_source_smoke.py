"""Actual container execution: only synthetic data, no secrets."""
import sys,numpy as np
from bioimage_quant.source_studio import docker_predict,EXAMPLE
image=sys.argv[1]
rgb=np.full((40,40,3),235,np.uint8);rgb[5:10,8:13]=[130,80,135]
roi=np.ones((40,40),bool)
a=docker_predict(EXAMPLE,rgb,roi,image)
assert a.max()==1 and np.count_nonzero(a)==25
# Check network disabled, root filesystem read-only, non-root, no host data mount.
probe="""import os,socket,numpy as np
def segment(rgb, eligible):
    assert os.getuid()!=0
    assert not os.path.exists('/root/.ssh/id_rsa')
    try:
        open('/worker.py','w')
    except OSError:
        pass
    else:
        raise RuntimeError('writable root')
    s=socket.socket();s.settimeout(.5)
    try:
        s.connect(('1.1.1.1',443))
    except OSError:
        pass
    else:
        raise RuntimeError('network allowed')
    finally:
        s.close()
    return np.zeros(eligible.shape,np.int32)
"""
assert not docker_predict(probe,rgb,roi,image).any()
for source in ("def segment(rgb, eligible):\n    return rgb", "def segment(rgb, eligible):\n    while True: pass"):
    try:docker_predict(source,rgb,roi,image,timeout=5)
    except ValueError:pass
    else:raise AssertionError("Invalid/timeout candidate accepted")
print("DOCKER_SOURCE_SMOKE_PASS")


# Full real-container calibration and independent test on explicitly synthetic images.
from pathlib import Path
import tempfile,json
from PIL import Image
import tifffile
from bioimage_quant.source_studio import create_workspace,calibrate_source,test_source
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);cases=[];lines=["group,replicate,field,partition,mask"]
    for i,(x,part) in enumerate(((3,"calibration"),(9,"test"))):
        img=np.full((40,40,3),235,np.uint8);img[5:10,x:x+5]=[130,80,135]
        mask=np.zeros((40,40),np.uint16);mask[5:10,x:x+5]=1
        p=root/f"img{i}.png";q=root/f"mask{i}.tif";Image.fromarray(img).save(p);tifffile.imwrite(q,mask)
        cases.append({"group":"SYNTHETIC","replicate":f"r{i}","field":"1","image":str(p)})
        lines.append(f"SYNTHETIC,r{i},1,{part},{q.name}")
    csv=root/"split.csv";csv.write_text("\n".join(lines))
    job={"schema":1,"assay":"transwell","settings":{"parameters":{"threshold":.3,"min_area":5}},"cases":cases}
    candidate=root/"candidate";create_workspace(candidate)
    trial=root/"trial";c=calibrate_source(job,csv,candidate,trial,image)
    assert not (trial/"holdout_diagnostics").exists()
    ev=test_source(trial)
    assert c["baseline"]["metrics"]["object_f1"]==0 and ev["candidate"]["metrics"]["object_f1"]==1
    assert (trial/"calibration_diagnostics/field_001/error_map.png").is_file()
    assert (trial/"holdout_diagnostics/field_001/candidate_overlay.png").is_file()
    report={"data":"SYNTHETIC ONLY","container_image_id":image,"source_sha256":ev["source_sha256"],"calibration_baseline":c["baseline"]["metrics"],"calibration_candidate":c["candidate"]["metrics"],"holdout_baseline":ev["baseline"]["metrics"],"holdout_candidate":ev["candidate"]["metrics"],"status":"engineering_e2e_pass"}
    Path("source-synthetic-e2e.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report))


# Actual containers for both rounds, deterministic mocked Codex response.
from bioimage_quant.source_loop import run_loop
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);cases=[];lines=["group,replicate,field,partition,mask"]
    for i,(x,part) in enumerate(((3,"calibration"),(9,"test"))):
        img=np.full((40,40,3),235,np.uint8);img[5:10,x:x+5]=[130,80,135]
        mask=np.zeros((40,40),np.uint16);mask[5:10,x:x+5]=1
        p=root/f"img{i}.png";q=root/f"mask{i}.tif";Image.fromarray(img).save(p);tifffile.imwrite(q,mask)
        cases.append({"group":"SYNTHETIC","replicate":f"r{i}","field":"1","image":str(p)})
        lines.append(f"SYNTHETIC,r{i},1,{part},{q.name}")
    csv=root/"split.csv";csv.write_text("\n".join(lines))
    job={"schema":1,"assay":"transwell","settings":{"parameters":{"threshold":.3,"min_area":5}},"cases":cases}
    def revision(source,feedback,timeout):
        assert feedback["best"]["error_totals"]["fn"]==1
        return {"source":EXAMPLE,"reason":"MOCK response, not real Codex"}
    trial=root/"loop";r=run_loop(job,csv,EXAMPLE.replace(".15",".8"),trial,image,rounds=2,consent=True,revise=revision)
    assert r["status"]=="locked_not_tested" and r["selected_round"]==2 and r["remote_calls"]==1
    assert not (trial/"holdout_diagnostics").exists()
    ev=test_source(trial)
    assert ev["candidate"]["metrics"]["object_f1"]==1
    result={"data":"SYNTHETIC ONLY","advisor":"MOCK","containers":"REAL","history":r["history"],"holdout":ev["candidate"]["metrics"]}
    print("SOURCE_LOOP_E2E_PASS",json.dumps(result))


    # Register the independently tested candidate; actual Docker batch and rollback.
    from bioimage_quant.source_registry import register_source,export_source_job
    from bioimage_quant.assay_runner import run_job
    entry=register_source(trial,root/"registry","SYNTHETIC","CI",True)
    custom=export_source_job(entry,job,root/"custom.json")
    records,failures=run_job(custom,root/"custom",allow_custom_source=True)
    assert not failures and len(records)==2 and all(r["metrics"]["object_count"]==1 for r in records)
    assert (root/"custom/case_00001/custom_source_snapshot.json").is_file()
    baseline=export_source_job(entry,job,root/"baseline.json","baseline")
    records,failures=run_job(baseline,root/"baseline")
    assert not failures and all(r["metrics"]["object_count"]==0 for r in records)
    print("SOURCE_REGISTRY_BATCH_PASS SYNTHETIC REAL_DOCKER")


# Native 16-bit nuclear protocol and actual production marker quantification.
from nuclear_source_fixture import make_job,SOURCE
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);job,csv=make_job(root,"if")
    work=root/"candidate";create_workspace(work,SOURCE,assay="if")
    trial=root/"nuclear"
    c=calibrate_source(job,csv,work,trial,image)
    assert c["candidate"]["metrics"]["object_f1"]==1
    ev=test_source(trial)
    assert ev["candidate"]["metrics"]["object_f1"]==1
    entry=register_source(trial,root/"registry","Nuclear","CI",True)
    custom=export_source_job(entry,job,root/"custom.json")
    records,failures=run_job(custom,root/"output",allow_custom_source=True)
    assert not failures and len(records)==2
    assert all(r["metrics"]["nuclear_count"]==2 and r["metrics"]["positive_nuclear_percent"]==50 for r in records)
    assert records[0]["metrics"]["nuclear_mfi_raw"]==21100
    print("NUCLEAR_UINT16_SOURCE_PASS SYNTHETIC REAL_DOCKER")


# MitoTracker native network segmentation, real container / synthetic signal.
from mito_source_fixture import make_mito_job,MITO_SOURCE
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);job,csv=make_mito_job(root)
    work=root/"candidate";create_workspace(work,MITO_SOURCE,assay="mitochondria")
    trial=root/"mito";c=calibrate_source(job,csv,work,trial,image)
    ev=test_source(trial)
    assert ev["candidate"]["metrics"]["cldice"]==1
    entry=register_source(trial,root/"registry","Network","CI",True)
    custom=export_source_job(entry,job,root/"custom.json")
    rec,fail=run_job(custom,root/"output",allow_custom_source=True)
    assert not fail and len(rec)==2 and rec[0]["metrics"]["mitochondrial_footprint_px2"]==390
    base=export_source_job(entry,job,root/"base.json","baseline")
    old,fail=run_job(base,root/"base")
    assert not fail and old[0]["metrics"]["total_skeleton_length_px"]<rec[0]["metrics"]["total_skeleton_length_px"]
    assert old[0]["metrics"]["field_intden_raw"]==rec[0]["metrics"]["field_intden_raw"]
    print("MITO_NETWORK_SOURCE_PASS",json.dumps({"data":"SYNTHETIC","container":"REAL","baseline":ev["baseline"]["metrics"],"candidate":ev["candidate"]["metrics"],"baseline_length_px":old[0]["metrics"]["total_skeleton_length_px"],"candidate_length_px":rec[0]["metrics"]["total_skeleton_length_px"],"raw_integral":rec[0]["metrics"]["field_intden_raw"]}))


from histology_source_fixture import make_histology_job,candidate_source
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);job,csv=make_histology_job(root,"ihc")
    work=root/"candidate";create_workspace(work,candidate_source("ihc"),assay="ihc")
    trial=root/"ihc";c=calibrate_source(job,csv,work,trial,image)
    ev=test_source(trial);entry=register_source(trial,root/"registry","DAB","CI",True)
    custom=export_source_job(entry,job,root/"custom.json")
    rec,fail=run_job(custom,root/"output",allow_custom_source=True)
    assert not fail and len(rec)==2 and rec[0]["metrics"]["tissue_area_px2"]==900
    assert abs(rec[0]["metrics"]["dab_positive_area_percent_tissue"]-100/9)<1e-9
    base=export_source_job(entry,job,root/"base.json","baseline");old,fail=run_job(base,root/"base")
    assert not fail and old[0]["metrics"]["tissue_area_px2"]==900
    assert old[0]["metrics"]["dab_mean_od_tissue"]==rec[0]["metrics"]["dab_mean_od_tissue"]
    print("HISTOLOGY_SOURCE_PASS",json.dumps({"data":"SYNTHETIC","container":"REAL","baseline":ev["baseline"]["metrics"],"candidate":ev["candidate"]["metrics"],"tissue_area":rec[0]["metrics"]["tissue_area_px2"],"positive_fraction":rec[0]["metrics"]["dab_positive_area_percent_tissue"]}))


from microglia_source_fixture import make_microglia_job,SOURCE
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);job,csv=make_microglia_job(root)
    work=root/"candidate";create_workspace(work,SOURCE,assay="microglia")
    trial=root/"microglia";c=calibrate_source(job,csv,work,trial,image)
    ev=test_source(trial);entry=register_source(trial,root/"registry","IBA1","CI",True)
    custom=export_source_job(entry,job,root/"custom.json")
    rec,fail=run_job(custom,root/"output",allow_custom_source=True)
    assert not fail and len(rec)==2 and rec[0]["metrics"]["complete_cell_count"]==2
    base=export_source_job(entry,job,root/"base.json","baseline");old,fail=run_job(base,root/"base")
    assert not fail and old[0]["metrics"]["complete_cell_mean_skeleton_length_px"]<rec[0]["metrics"]["complete_cell_mean_skeleton_length_px"]
    assert ev["candidate"]["metrics"]["instance_cldice"]==1 and ev["candidate"]["metrics"]["instance_soma_dice"]==1
    print("MICROGLIA_SOURCE_PASS",json.dumps({"data":"SYNTHETIC","container":"REAL","baseline":ev["baseline"]["metrics"],"candidate":ev["candidate"]["metrics"],"baseline_mean_length_px":old[0]["metrics"]["complete_cell_mean_skeleton_length_px"],"candidate_mean_length_px":rec[0]["metrics"]["complete_cell_mean_skeleton_length_px"]}))


from neuro_source_fixture import make_neuro_job,FIBER_SOURCE,PUNCTA_SOURCE
for assay,source in (("neurite",FIBER_SOURCE),("puncta",PUNCTA_SOURCE)):
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp);job,csv=make_neuro_job(root,assay)
        work=root/"candidate";create_workspace(work,source,assay=assay)
        trial=root/"trial";c=calibrate_source(job,csv,work,trial,image)
        ev=test_source(trial);entry=register_source(trial,root/"registry",assay,"CI",True)
        custom=export_source_job(entry,job,root/"custom.json")
        rec,fail=run_job(custom,root/"out",allow_custom_source=True)
        assert not fail and len(rec)==2
        base=export_source_job(entry,job,root/"base.json","baseline");old,fail=run_job(base,root/"base")
        assert not fail
        if assay=="neurite":
            assert rec[0]["metrics"]["total_skeleton_length_px"]>old[0]["metrics"]["total_skeleton_length_px"]
        else:
            assert rec[0]["metrics"]["puncta_candidate_count"]==2
            assert rec[0]["metrics"]["field_intden_raw"]==old[0]["metrics"]["field_intden_raw"]==496000
        print("NEURO_SOURCE_PASS",json.dumps({"assay":assay,"data":"SYNTHETIC","container":"REAL","baseline":ev["baseline"]["metrics"],"candidate":ev["candidate"]["metrics"]}))


from pair_source_fixture import make_pair_sources
from bioimage_quant.pair_validation import validate_job as validate_pair_job
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);pair,csv=make_pair_sources(root,image)
    rec,fail=run_job(pair,root/"pair_batch",allow_custom_source=True)
    assert not fail and rec[0]["metrics"]["matched_pair_count"]==2
    assert rec[0]["metrics"]["a_overlapping_percent"]==50
    report=validate_pair_job(pair,csv,root/"pair_validation",True)
    assert report["aggregate"]["candidate"]["pair_f1"]["mean"]==1
    print("PAIR_SOURCE_PASS",json.dumps({"data":"SYNTHETIC","container":"REAL","baseline":report["aggregate"]["baseline"],"candidate":report["aggregate"]["candidate"]}))
