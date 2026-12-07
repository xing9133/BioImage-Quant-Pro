"""2D puncta proximity matching and neurite candidate skeletons."""
import math
import numpy as np
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
from skimage.measure import regionprops
from skimage.morphology import skeletonize
from .cell_assays import _plane,_region,_metrics,checked_labels,AssayOutput
from .core import Parameters
from .segmentation import separate
from .fluorescence import _threshold
from .microglia import graph_metrics

def puncta_pair(a,b,threshold_a,threshold_b,max_distance_px=5.,min_area=3,pixel_size_um=None,roi=None,exclude=None):
    a,b=map(_plane,(a,b))
    if a.shape!=b.shape:raise ValueError("Aligned same-shape channels required")
    if not math.isfinite(max_distance_px) or max_distance_px<=0:raise ValueError("Positive distance required")
    ta,tb=_threshold(threshold_a,a),_threshold(threshold_b,b)
    region,roi=_region(a.shape,roi,exclude);p=Parameters(min_area=min_area,pixel_size_um=pixel_size_um)
    la,lb=separate((a>=ta)&region,p),separate((b>=tb)&region,p)
    pa,pb=regionprops(la),regionprops(lb);na,nb=len(pa),len(pb)
    if na*nb>4000000:raise ValueError("Puncta pair budget exceeded; use predeclared smaller ROIs")
    pairs=[]
    if na and nb:
        d=cdist([q.centroid for q in pa],[q.centroid for q in pb])
        ok=d<=max_distance_px
        # Maximize number of valid one-to-one pairs, then minimize their distances.
        cost=np.where(ok,d/max_distance_px,min(na,nb)+1.)
        ii,jj=linear_sum_assignment(cost)
        for i,j in zip(ii,jj):
            if not ok[i,j]:continue
            x=pa[i];y=pb[j];dist=float(d[i,j])
            row={"label_a":int(x.label),"label_b":int(y.label),"a_x":float(x.centroid[1]),"a_y":float(x.centroid[0]),"b_x":float(y.centroid[1]),"b_y":float(y.centroid[0]),"distance_px":dist}
            if pixel_size_um is not None:row["distance_um"]=dist*pixel_size_um
            pairs.append(row)
    n=len(pairs);rows,m=_metrics(la,region,p)
    paired=np.array([r["label_a"] for r in pairs],np.int32)
    m.update(a_candidate_count=na,b_candidate_count=nb,matched_pair_count=n,unmatched_a_count=na-n,unmatched_b_count=nb-n,paired_a_percent=100*n/na if na else None,paired_b_percent=100*n/nb if nb else None,mean_pair_distance_px=float(np.mean([r["distance_px"] for r in pairs])) if n else None)
    if pixel_size_um is not None:m["paired_density_per_um2"]=n/(region.sum()*pixel_size_um**2)
    return AssayOutput(la,rows,m,{"threshold_a_raw":ta,"threshold_b_raw":tb,"max_centroid_distance_px":max_distance_px,"parameters":p.__dict__,"roi":list(roi)},["2D centroid proximity with one-to-one matching, not proof of synaptic contacts, phagocytosis or molecular interaction. Validate spatial registration, resolution and distance cutoff on controls. Both channel labels require review via threshold/ROI changes or separate mask jobs."],{"roi":region,"channel_b_labels":lb,"positive_labels":np.where(np.isin(la,paired),la,0),"pairs":pairs})

def neurite(signal,threshold,min_area=5,pixel_size_um=None,roi=None,exclude=None,corrected_labels=None):
    signal=_plane(signal);t=_threshold(threshold,signal);region,roi=_region(signal.shape,roi,exclude)
    p=Parameters(min_area=min_area,pixel_size_um=pixel_size_um)
    labels=separate((signal>=t)&region,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    rows,m=_metrics(labels,region,p);skmap=np.zeros_like(labels);branches=[]
    for row,prop in zip(rows,regionprops(labels)):
        sl=prop.slice;sk=skeletonize(labels[sl]==prop.label);gm,br,_=graph_metrics(sk)
        row.update(gm);skmap[sl][sk]=prop.label
        for b in br:
            b.update(structure_label=int(prop.label),start_x=b["start_x"]+sl[1].start,end_x=b["end_x"]+sl[1].start,start_y=b["start_y"]+sl[0].start,end_y=b["end_y"]+sl[0].start)
            if pixel_size_um is not None:b["length_um"]=b["length_px"]*pixel_size_um
            branches.append(b)
        if pixel_size_um is not None:row["skeleton_length_um"]=gm["skeleton_length_px"]*pixel_size_um
    m.update(total_skeleton_length_px=sum(r["skeleton_length_px"] for r in rows),total_branch_count=sum(r["branch_count"] for r in rows),total_junction_clusters=sum(r["junction_cluster_count"] for r in rows))
    if pixel_size_um is not None:m.update(total_skeleton_length_um=m["total_skeleton_length_px"]*pixel_size_um,length_density_um_per_um2=m["total_skeleton_length_px"]/(region.sum()*pixel_size_um))
    return AssayOutput(labels,rows,m,{"threshold_raw":t,"parameters":p.__dict__,"roi":list(roi)},["2D skeleton of thresholded neurite or fiber signal. Cell bodies, crossing processes and other marker-positive structures may contribute; exclude soma using independently defined masks where appropriate. No axon/dendrite distinction, single-neuron tracing, or biological neurite count."],{"roi":region,"skeleton_labels":skmap,"branches":branches})
