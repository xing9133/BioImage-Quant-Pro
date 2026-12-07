import numpy as np
import pytest
from bioimage_quant.neuro_extra import puncta_pair

def test_overlap_distinct_from_proximity():
    a=np.zeros((32,32),np.uint16);b=a.copy()
    a[5:9,5:9]=1000;a[20:24,20:24]=1000
    b[5:9,7:11]=2000;b[20:24,24:28]=2000
    r=puncta_pair(a,b,500,500,max_distance_px=5,min_overlap_fraction=.5,pixel_size_um=.5)
    m=r.metrics
    assert m["matched_pair_count"]==2 and m["a_overlapping_count"]==m["b_overlapping_count"]==1
    assert m["a_overlapping_percent"]==50 and m["a_foreground_overlap_percent"]==25
    assert m["overlap_area_px2"]==8 and m["overlap_area_um2"]==2
    assert m["mean_a_to_b_nearest_distance_px"]==3 and m["mean_b_to_a_nearest_distance_um"]==1.5
    assert len(r.extra["channel_b_objects"])==2
    assert r.objects[0]["other_channel_overlap_fraction"]==.5

def test_supplied_labels_and_empty():
    a=np.zeros((20,20),np.uint16);la=np.zeros_like(a)
    la[4:7,4:7]=1;la[4:7,7:10]=2
    r=puncta_pair(a,a,500,500,labels_a=la)
    assert r.metrics["a_candidate_count"]==2 and r.metrics["b_candidate_count"]==0
    assert r.metrics["a_overlapping_percent"]==0 and r.metrics["b_overlapping_percent"] is None
    assert r.metrics["mean_a_to_b_nearest_distance_px"] is None
    with pytest.raises(ValueError):puncta_pair(a,a,500,500,min_overlap_fraction=0)
