import numpy as np
import pytest
from bioimage_quant.microglia import graph_metrics,sholl,morphology,box_metrics

def test_line_diagonal_and_cross():
    a=np.zeros((11,11),bool);a[5,2:9]=1
    m,b,e=graph_metrics(a)
    assert m["skeleton_length_px"]==6 and m["branch_count"]==1 and m["endpoint_count"]==2
    a=np.eye(7,dtype=bool);m,b,e=graph_metrics(a)
    assert m["skeleton_length_px"]==pytest.approx(6*np.sqrt(2))
    a=np.zeros((11,11),bool);a[5,1:10]=1;a[1:10,5]=1
    m,b,e=graph_metrics(a)
    assert m["branch_count"]==4 and m["endpoint_count"]==4 and m["junction_cluster_count"]==1
    assert m["skeleton_length_px"]==16
    assert sholl(e,(5,5),[1,2,3,4,5],4)==[{"radius_px":float(r),"intersections":4 if r<=4 else None,"valid":r<=4} for r in range(1,6)]

def test_cycle_and_corner():
    a=np.zeros((7,7),bool);a[1,1:6]=1;a[5,1:6]=1;a[1:6,1]=1;a[1:6,5]=1
    m,b,e=graph_metrics(a)
    assert m["endpoint_count"]==0 and m["junction_cluster_count"]==0 and m["branch_count"]==1
    assert b[0]["closed_loop"] and m["skeleton_length_px"]==16

def test_morphology_and_review():
    a=np.zeros((80,80),np.uint16);a[35:45,35:45]=1000
    a[39:41,20:60]=1000;a[20:60,39:41]=1000
    s=np.zeros_like(a);s[37:43,37:43]=1
    r=morphology(a,500,soma_labels=s,min_area=5,sholl_step_px=5,sholl_max_px=30,pixel_size_um=.5)
    assert r.metrics["candidate_cell_count"]==1
    assert r.objects[0]["soma_area_px2"]==36
    assert r.objects[0]["endpoint_count"]==4
    assert r.objects[0]["skeleton_length_um"]==pytest.approx(r.objects[0]["skeleton_length_px"]*.5)
    assert len(r.extra["sholl"])==6
    corrected=r.labels.copy();corrected[:,:30]=0
    q=morphology(a,500,soma_labels=s,corrected_labels=corrected,min_area=5)
    assert q.objects[0]["skeleton_length_px"]<r.objects[0]["skeleton_length_px"]

def test_truncated_cell_excluded():
    a=np.zeros((40,40),np.uint16);a[10:20,:20]=1000
    s=np.zeros_like(a);s[12:18,5:10]=1
    r=morphology(a,500,soma_labels=s,min_area=1)
    assert r.metrics["complete_cell_count"]==0
    assert r.objects[0]["touches_invalid_boundary"]
    assert r.metrics["complete_cell_mean_branch_count"] is None

def test_empty_and_box():
    r=morphology(np.zeros((40,40),np.uint16),500)
    assert r.metrics["candidate_cell_count"]==0
    d,lac,rows=box_metrics(np.ones((64,64),bool))
    assert d==pytest.approx(2) and lac==pytest.approx(1)
