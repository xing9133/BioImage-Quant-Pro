import numpy as np
import pytest
from bioimage_quant.punctate_adaptive import punctate_foreground
from bioimage_quant.lipid import lipid_fluorescence
from bioimage_quant.tandem import tandem

def test_local_contrast_gradient_and_native_bodipy():
    yy,xx=np.indices((64,64))
    image=(1000+2*xx).astype(np.uint16)
    a=(yy-20)**2+(xx-20)**2<=9
    b=(yy-40)**2+(xx-44)**2<=9
    image[a|b]+=300
    original=image.copy()
    cells=np.zeros(image.shape,np.int32)
    cells[:32,:]=1
    cells[32:,:]=2
    out=lipid_fluorescence(image,threshold=900,min_area=3,threshold_mode="local_contrast",
                           background_window=15,contrast_floor=100,cell_labels=cells,pixel_size_um=.2)
    assert out.metrics["droplet_candidate_count"]==2
    assert out.metrics["droplet_total_area_px2"]==int((a|b).sum())
    assert out.metrics["droplet_positive_cell_percent"]==100
    assert out.metrics["positive_intden_raw"]==float(original[a|b].sum())
    assert out.metrics["droplet_total_area_um2"]==pytest.approx((a|b).sum()*.04)
    assert np.array_equal(image,original)
    assert out.effective["segmentation"]["effective_contrast_raw"]>=100

def test_excluded_bright_pixels_do_not_change_local_result_and_flat_is_empty():
    image=np.full((40,40),1000,np.uint16)
    region=np.ones(image.shape,bool)
    region[5:10,5:10]=False
    image[15:18,15:18]=1400
    mask,info=punctate_foreground(image,region,500,"local_contrast",15,100)
    image[~region]=65535
    changed,info2=punctate_foreground(image,region,500,"local_contrast",15,100)
    assert np.array_equal(mask,changed) and info==info2
    assert not changed[~region].any()
    flat=np.full_like(image,1000)
    assert not punctate_foreground(flat,region,500,"local_contrast",15,100)[0].any()
    with pytest.raises(ValueError):
        punctate_foreground(flat,region,500,"local_contrast",14,100)

def test_tandem_independent_adaptive_channels_and_green_correction():
    red=np.full((64,64),1000,np.uint16)
    green=np.full_like(red,800)
    red[10:14,10:14]=1800
    red[24:28,24:28]=1800
    red[40:44,40:44]=1800
    green[10:14,10:14]=1500
    green[24:25,24:28]=1500
    green[52:55,52:55]=1500
    cells=np.ones(red.shape,np.int32)
    out=tandem(red,green,500,500,min_area=1,min_overlap_fraction=.5,
               red_mode="local_contrast",green_mode="local_contrast",background_window=15,
               red_contrast_floor=100,green_contrast_floor=100,cell_labels=cells)
    assert out.metrics["double_positive_count"]==1
    assert out.metrics["red_only_count"]==1
    assert out.metrics["ambiguous_count"]==1
    assert out.metrics["green_unmatched_count"]==1
    assert out.metrics["red_only_fraction_classified"]==.5
    assert out.extra["per_cell"][0]["red_only_fraction_classified"]==.5
    assert out.objects[0]["red_intden_raw"]==16*1800
    corrected=tandem(red,green,1500,1200,min_area=1,corrected_green_labels=np.zeros_like(cells))
    assert corrected.metrics["red_only_count"]==3
    assert corrected.metrics["red_only_to_double_positive_ratio"] is None

def test_fixed_legacy_threshold_and_missing_cell_denominator():
    image=np.zeros((16,16),np.uint8)
    image[4:7,4:7]=50
    out=lipid_fluorescence(image,threshold=40,min_area=1)
    assert out.metrics["droplet_candidate_count"]==1
    assert out.metrics["droplet_total_area_px2"]==9
    assert "droplet_positive_cell_percent" not in out.metrics
    with pytest.raises(ValueError):
        lipid_fluorescence(image,threshold=40,assay="filipin",threshold_mode="local_contrast")
