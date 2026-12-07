"""Marker quantification in explicitly supplied aligned 2D instance labels."""
import numpy as np
from scipy import ndimage as ndi
from skimage.measure import label,regionprops
from .fluorescence import intensity

def validate_instances(labels,region):
    a=np.asarray(labels)
    if a.shape!=region.shape or a.dtype.kind not in "iu" or np.any(a<0) or np.any(a>np.iinfo(np.int32).max) or np.any((a>0)&~region):
        raise ValueError("Require aligned nonnegative integer cell labels within eligible ROI")
    a=a.astype(np.int32)
    ids=np.unique(a[a>0])
    if len(ids)>50000 or (len(ids) and ids[-1]>max(100000,10*len(ids))):
        raise ValueError("Too many or excessively sparse instance IDs; relabel first")
    if int(label(a,background=0,connectivity=2).max())!=len(ids):
        raise ValueError("Each instance ID must be one connected object; do not use a binary mask as multiple cells")
    return a

def invalid_boundary(region):
    return region&~ndi.binary_erosion(region,structure=np.ones((3,3),bool),border_value=0)

def marker_rows(a,b,pa,pb,region,labels,background_a,background_b):
    cells=validate_instances(labels,region)
    edge=invalid_boundary(region)
    rows=[]
    for prop in regionprops(cells):
        sl=prop.slice;mask=cells[sl]==prop.label
        n=int(mask.sum());am=mask&pa[sl];bm=mask&pb[sl];over=am&bm
        row={"cell_label":int(prop.label),"cell_area_px2":n,
             "touches_invalid_boundary":bool(np.any(mask&edge[sl])),
             "a_positive_area_px2":int(am.sum()),"b_positive_area_px2":int(bm.sum()),
             "ab_overlap_px2":int(over.sum()),
             "a_positive_area_percent_cell":100*int(am.sum())/n,
             "b_positive_area_percent_cell":100*int(bm.sum())/n,
             "ab_overlap_percent_cell":100*int(over.sum())/n}
        row.update({"a_"+k:v for k,v in intensity(a[sl],mask,background_a).items()})
        row.update({"b_"+k:v for k,v in intensity(b[sl],mask,background_b).items()})
        row.update({"b_positive_"+k:v for k,v in intensity(b[sl],bm,background_b).items()})
        rows.append(row)
    eligible=[r for r in rows if not r["touches_invalid_boundary"]]
    m={"supplied_profile_count":len(rows),"complete_profile_count":len(eligible),
       "boundary_profile_count":len(rows)-len(eligible)}
    for k in ("b_positive_area_px2","b_positive_area_percent_cell","b_mfi_raw","b_mfi_background_corrected","b_ctcf","ab_overlap_percent_cell"):
        values=[r[k] for r in eligible if r[k] is not None]
        m["complete_profile_mean_"+k]=float(np.mean(values)) if values else None
    n=sum(r["cell_area_px2"] for r in eligible)
    m["complete_profile_pooled_b_positive_area_percent"]=100*sum(r["b_positive_area_px2"] for r in eligible)/n if n else None
    return cells,rows,m
