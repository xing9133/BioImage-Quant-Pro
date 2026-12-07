"""Reporter classification with independently supplied complete cell masks."""
import numpy as np
from skimage.measure import regionprops
from .cell_assays import _plane,_region,AssayOutput
from .fluorescence import _threshold
from .organelle import _cells

def live_dead(live,dead,cell_labels,live_threshold,dead_threshold,positive_fraction=.2,roi=None,exclude=None):
    live,dead=map(_plane,(live,dead))
    if live.shape!=dead.shape:raise ValueError("Aligned live/dead channels required")
    if not 0<positive_fraction<=1:raise ValueError("Positive fraction in (0,1]")
    lt,dt=_threshold(live_threshold,live),_threshold(dead_threshold,dead)
    region,roi=_region(live.shape,roi,exclude);cells=_cells(cell_labels,region)
    if cells is None:raise ValueError("Independent complete cell labels required")
    rows=[];counts=dict.fromkeys(("live_only","dead_only","double_positive","double_negative"),0);classes=np.zeros_like(cells,dtype=np.uint8)
    for prop in regionprops(cells):
        sl=prop.slice;mask=cells[sl]==prop.label
        lf=float(np.mean(live[sl][mask]>=lt));df=float(np.mean(dead[sl][mask]>=dt))
        lp,dp=lf>=positive_fraction,df>=positive_fraction
        kind="double_positive" if lp and dp else "live_only" if lp else "dead_only" if dp else "double_negative"
        counts[kind]+=1;classes[sl][mask]={"live_only":1,"dead_only":2,"double_positive":3,"double_negative":4}[kind]
        rows.append({"cell_label":int(prop.label),"live_positive_fraction":lf,"dead_positive_fraction":df,"classification":kind})
    n=len(rows);classified=counts["live_only"]+counts["dead_only"]
    m={"total_supplied_cells":n,**{k+"_count":v for k,v in counts.items()}}
    m.update({k+"_percent_all_cells":100*v/n if n else None for k,v in counts.items()})
    m["live_percent_unambiguous"]=100*counts["live_only"]/classified if classified else None
    m["dead_percent_unambiguous"]=100*counts["dead_only"]/classified if classified else None
    return AssayOutput(cells,rows,m,{"live_threshold_raw":lt,"dead_threshold_raw":dt,"positive_fraction":positive_fraction,"roi":list(roi)},["Reporter classifications only. Double-positive and double-negative retained. All-cell and unambiguous denominators both reported; complete independent cell masks required. Use stain-specific controls and check nuclear versus cytoplasmic signal."],{"roi":region,"class_mask":classes,"per_cell":rows})
