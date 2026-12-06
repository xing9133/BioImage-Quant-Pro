"""2D Golgi candidate tracing and manually annotated dendritic spines."""
import math
import numpy as np
from skimage.morphology import skeletonize
from skimage.measure import regionprops
from .cell_assays import _plane,_region,_metrics,checked_labels,AssayOutput
from .core import Parameters
from .segmentation import separate
from .microglia import graph_metrics,sholl

def golgi(image,threshold,min_area=20,pixel_size_um=None,roi=None,exclude=None,corrected_labels=None,soma_x=None,soma_y=None,sholl_step_px=10,sholl_max_px=100):
    image=_plane(image)
    if not math.isfinite(threshold) or not 0<=threshold<np.iinfo(image.dtype).max:raise ValueError("Dark threshold must be in raw intensity units")
    if type(sholl_step_px) is not int or type(sholl_max_px) is not int or not 1<=sholl_step_px<=sholl_max_px<=500 or sholl_max_px//sholl_step_px>100:raise ValueError("Invalid Sholl radii")
    p=Parameters(min_area=min_area,pixel_size_um=pixel_size_um)
    region,roi=_region(image.shape,roi,exclude)
    labels=separate((image<=threshold)&region,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    rows,m=_metrics(labels,region,p)
    skmap=np.zeros_like(labels);branches=[];curve=[]
    from scipy import ndimage as ndi
    safe=ndi.distance_transform_edt(np.pad(region,1))[1:-1,1:-1]
    if (soma_x is None)!=(soma_y is None):raise ValueError("Supply both soma coordinates or neither")
    if soma_x is not None:
        if not all(type(v) is int for v in (soma_x,soma_y)) or not(0<=soma_x<image.shape[1] and 0<=soma_y<image.shape[0]) or labels[soma_y,soma_x]==0:raise ValueError("Soma coordinate must lie on a candidate")
    for row,prop in zip(rows,regionprops(labels)):
        sl=prop.slice;mask=labels[sl]==prop.label;sk=skeletonize(mask)
        gm,br,edges=graph_metrics(sk);row.update(gm)
        skmap[sl][sk]=prop.label
        row["touches_boundary"]=bool(np.any(mask&(safe[sl]<=1.42)))
        if pixel_size_um is not None:row["skeleton_length_um"]=gm["skeleton_length_px"]*pixel_size_um
        for b in br:
            b.update(object_label=int(prop.label),start_x=b["start_x"]+sl[1].start,end_x=b["end_x"]+sl[1].start,start_y=b["start_y"]+sl[0].start,end_y=b["end_y"]+sl[0].start)
            if pixel_size_um is not None:b["length_um"]=b["length_px"]*pixel_size_um
            branches.append(b)
        if soma_x is not None and labels[soma_y,soma_x]==prop.label:
            curve=sholl(edges,(soma_y-sl[0].start,soma_x-sl[1].start),range(sholl_step_px,sholl_max_px+1,sholl_step_px),max(0,float(safe[soma_y,soma_x])-1.5))
            for q in curve:
                q["object_label"]=int(prop.label)
                if pixel_size_um is not None:q["radius_um"]=q["radius_px"]*pixel_size_um
    m["candidate_object_count"]=len(rows)
    m["total_skeleton_length_px"]=sum(r["skeleton_length_px"] for r in rows)
    if pixel_size_um is not None:m["total_skeleton_length_um"]=m["total_skeleton_length_px"]*pixel_size_um
    return AssayOutput(labels,rows,m,{"threshold_raw":threshold,"parameters":p.__dict__,"roi":list(roi),"soma_x":soma_x,"soma_y":soma_y,"sholl_step_px":sholl_step_px,"sholl_max_px":sholl_max_px},["Dark connected structures are candidates, not verified individual neurons. 2D skeleton cannot distinguish axons from dendrites or reconstruct overlapping neurites. Sholl requires explicit soma coordinate. Use isolated neurons and review labels."],{"roi":region,"skeleton_labels":skmap,"branches":branches,"sholl":curve})

def spine_annotations(shape,traces,pixel_size_um):
    """Manual polylines and spine points in source pixel coordinates; no automatic class inference."""
    if not math.isfinite(pixel_size_um) or pixel_size_um<=0:raise ValueError("Positive pixel calibration required")
    h,w=shape
    def point(p):
        if len(p)!=2 or not all(math.isfinite(v) for v in p) or not (0<=p[0]<w and 0<=p[1]<h):raise ValueError("Point outside image")
        return tuple(map(float,p))
    seen=set();rows=[];marks=[];ids=set()
    for tr in traces:
        ident=tr["segment_id"]
        if not isinstance(ident,str) or not ident or ident in ids:raise ValueError("Unique segment ID required")
        ids.add(ident);pts=[point(p) for p in tr["polyline"]]
        if len(pts)<2:raise ValueError("Trace needs at least two points")
        length=sum(math.dist(a,b) for a,b in zip(pts,pts[1:]))*pixel_size_um
        if length<=0:raise ValueError("Zero trace length")
        counts={}
        for sp in tr["spines"]:
            q=point(sp["point"])
            if q in seen:raise ValueError("Duplicate spine annotation")
            seen.add(q);kind=sp.get("class","unclassified")
            if kind not in ("thin","stubby","mushroom","filopodia","unclassified"):raise ValueError("Unknown manually assigned class")
            counts[kind]=counts.get(kind,0)+1;marks.append({"segment_id":ident,"x_px":q[0],"y_px":q[1],"manual_class":kind})
        n=sum(counts.values());rows.append({"segment_id":ident,"length_um":length,"spine_count":n,"spines_per_10um":10*n/length,**{k+"_count":counts.get(k,0) for k in ("thin","stubby","mushroom","filopodia","unclassified")}})
    return rows,marks
