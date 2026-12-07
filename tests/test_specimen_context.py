import copy
import numpy as np
import tifffile
import pytest
from openpyxl import load_workbook
from bioimage_quant.assay_runner import run_job
from bioimage_quant.specimen_context import validate_contexts

def test_tissue_dual_marker_denominators_and_manifest(tmp_path):
    a=np.zeros((20,20),np.uint16);b=a.copy()
    a[3:7,3:7]=500;b[3:7,5:9]=600
    paths=[]
    for name,arr in (("iba1",a),("cd68",b)):
        p=tmp_path/(name+".tif");tifffile.imwrite(p,arr);paths.append(str(p))
    case={"group":"G","replicate":"mouse1","field":"F1","image":paths[0],"signal":paths[1],
          "specimen_type":"tissue_section","anatomical_region":"CA1","section_id":"S1",
          "marker_a_name":"IBA1","marker_b_name":"CD68","roi":[0,0,10,10]}
    job={"schema":1,"assay":"coloc","settings":{"threshold_a":100,"threshold_b":100,"pixel_size_um":.5},"cases":[case]}
    records,failures=run_job(job,tmp_path/"result")
    assert not failures
    r=records[0];m=r["metrics"]
    assert m["tissue_roi_area_px2"]==100 and m["tissue_roi_area_mm2"]==pytest.approx(.000025)
    assert m["channel_a_positive_area_percent_tissue_roi"]==16
    assert m["ab_overlap_area_percent_tissue_roi"]==8
    assert m["channel_a_area_overlapping_b_percent"]==50 and m["channel_b_area_overlapping_a_percent"]==50
    assert r["effective"]["specimen_context"]["section_id"]=="S1"
    assert (tmp_path/"result"/"case_00001"/"marker_merge_overlay.png").is_file()
    assert "Specimen_context" in load_workbook(tmp_path/"result"/"results.xlsx").sheetnames
    assert any("does not establish" in w for w in r["warnings"])

def test_tissue_droplets_not_inferred_cell_counts(tmp_path):
    a=np.zeros((20,20),np.uint16);a[3:6,3:6]=500;a[10:13,10:13]=500
    path=tmp_path/"lipid.tif";tifffile.imwrite(path,a)
    case={"group":"G","replicate":"mouse1","field":"F1","image":str(path),
          "specimen_type":"tissue_section","anatomical_region":"cortex"}
    job={"schema":1,"assay":"bodipy","settings":{"threshold":100,"min_area":3,"pixel_size_um":1.},"cases":[case]}
    records,failures=run_job(job,tmp_path/"tissue");assert not failures
    m=records[0]["metrics"]
    assert m["droplet_candidates_per_mm2_tissue_roi"]==5000
    assert m["lipid_positive_area_percent_tissue_roi"]==4.5
    assert "droplet_positive_cell_percent" not in m
    assert any("Full image" in w for w in records[0]["warnings"])
    original=copy.deepcopy(job);original["cases"][0].pop("specimen_type");original["cases"][0].pop("anatomical_region")
    records,failures=run_job(original,tmp_path/"legacy");assert not failures
    assert "tissue_roi_area_px2" not in records[0]["metrics"]

def test_context_prevents_mixing_regions_and_specimen_types():
    a={"specimen_type":"tissue_section","anatomical_region":"CA1"}
    with pytest.raises(ValueError):validate_contexts([a,{"specimen_type":"cultured_cells"}],"bodipy")
    with pytest.raises(ValueError):validate_contexts([a,{**a,"anatomical_region":"DG"}],"microglia")
    with pytest.raises(ValueError):validate_contexts([a],"coloc")
    assert len(validate_contexts([a,{**a,"section_id":"2"}],"microglia"))==2
