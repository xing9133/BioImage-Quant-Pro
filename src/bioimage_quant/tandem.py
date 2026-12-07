"""Red-anchored two-channel puncta classification, not dynamic flux inference."""
import numpy as np
from skimage.measure import regionprops
from .cell_assays import _plane,_region,_metrics,checked_labels,AssayOutput
from .core import Parameters
from .segmentation import separate
from .fluorescence import _threshold
from .organelle import _cells

def tandem(red,green,red_threshold,green_threshold,min_overlap_fraction=.3,min_area=3,pixel_size_um=None,roi=None,exclude=None,cell_labels=None,corrected_labels=None):
    red,green=map(_plane,(red,green))
    if red.shape!=green.shape:raise ValueError("Aligned channels required")
    if not 0<min_overlap_fraction<=1:raise ValueError("Overlap fraction must be in (0,1]")
    rt,gt=_threshold(red_threshold,red),_threshold(green_threshold,green)
    region,roi=_region(red.shape,roi,exclude);cells=_cells(cell_labels,region)
    p=Parameters(min_area=min_area,pixel_size_um=pixel_size_um)
    labels=separate((red>=rt)&region,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    greens=separate((green>=gt)&region,p)
    rows,m=_metrics(labels,region,p)
    classes={"red_only":0,"double_positive":0,"ambiguous":0};classmap=np.zeros_like(labels,dtype=np.uint8)
    touched=set();per={}
    for row,prop in zip(rows,regionprops(labels)):
        sl=prop.slice;mask=labels[sl]==prop.label;g=greens[sl][mask]
        overlap=float(np.mean(g>0));ids=np.unique(g[g>0]);touched.update(map(int,ids))
        kind="red_only" if overlap==0 else "double_positive" if overlap>=min_overlap_fraction else "ambiguous"
        classes[kind]+=1;row.update(green_overlap_fraction=overlap,classification=kind,overlapping_green_objects=len(ids))
        classmap[sl][mask]={"red_only":1,"double_positive":2,"ambiguous":3}[kind]
        if cells is not None:
            c=np.unique(cells[sl][mask]);ident=int(c[0]) if len(c)==1 and c[0]>0 else None
            row["assigned_cell_label"]=ident
            if ident is not None:
                d=per.setdefault(ident,dict.fromkeys(classes,0));d[kind]+=1
    m.update({k+"_count":v for k,v in classes.items()})
    m.update(red_candidate_count=len(rows),green_unmatched_count=int(greens.max())-len(touched),red_only_fraction_classified=classes["red_only"]/(classes["red_only"]+classes["double_positive"]) if classes["red_only"]+classes["double_positive"] else None)
    extra={"roi":region,"green_labels":greens,"class_mask":classmap}
    if cells is not None:
        extra["cell_labels"]=cells
        extra["per_cell"]=[{"cell_label":int(i),**{k+"_count":v for k,v in per.get(int(i),dict.fromkeys(classes,0)).items()}} for i in np.unique(cells) if i>0]
        m["supplied_cell_count"]=len(extra["per_cell"]);m["unassigned_red_candidates"]=sum(r["assigned_cell_label"] is None for r in rows)
        for k in classes:m["mean_"+k+"_count_per_cell"]=sum(r[k+"_count"] for r in extra["per_cell"])/len(extra["per_cell"]) if extra["per_cell"] else None
    return AssayOutput(labels,rows,m,{"red_threshold_raw":rt,"green_threshold_raw":gt,"min_overlap_fraction":min_overlap_fraction,"parameters":p.__dict__,"roi":list(roi)},["Red-anchored puncta; zero green overlap=red only, sufficient overlap=double positive, intermediate=ambiguous. Green-only candidates reported separately. No one-to-one matching claim. Reporter expression, pH, registration, resolution, bleed-through and lysosomal controls required; single snapshot does not establish autophagic or mitophagic flux."],extra)
