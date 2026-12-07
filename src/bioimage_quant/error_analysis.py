"""Reference-based, explicitly defined segmentation error diagnostics."""
import numpy as np
from scipy import sparse
from skimage.measure import label
from .quality import evaluate

def diagnose(reference,prediction,iou_threshold=.5,overlap_fraction=.1):
    if not 0<overlap_fraction<=1:raise ValueError("Overlap fraction in (0,1]")
    arrays=[]
    for x in (reference,prediction):
        a=np.asarray(x)
        if a.ndim!=2 or not a.size or a.size>16000000 or a.dtype.kind not in "iub" or np.any(a<0) or a.max()>2147483647:raise ValueError("Expected nonnegative integer 2D instance labels <=16M pixels")
        # Preserve distinct touching instance IDs; split disconnected IDs.
        arrays.append(label(a,background=0,connectivity=2).astype(np.int32))
    a,b=arrays
    if a.shape!=b.shape:raise ValueError("Reference and prediction shape mismatch")
    m=evaluate(a,b,iou_threshold)
    na,nb=int(a.max()),int(b.max())
    aa,bb=a>0,b>0;both=aa&bb
    pixel=np.zeros(a.shape,np.uint8);pixel[both]=1;pixel[aa&~bb]=2;pixel[bb&~aa]=3
    sa=np.bincount(a.ravel(),minlength=na+1);sb=np.bincount(b.ravel(),minlength=nb+1)
    graph=sparse.coo_matrix((np.ones(int(both.sum()),np.int64),(a[both]-1,b[both]-1)),shape=(na,nb)).tocsr().tocoo()
    keep=(graph.data/sa[graph.row+1]>=overlap_fraction)&(graph.data/sb[graph.col+1]>=overlap_fraction)
    rd=np.bincount(graph.row[keep],minlength=na);pd=np.bincount(graph.col[keep],minlength=nb)
    # Split/merge are overlap-graph indicators, not mutually exclusive causal diagnoses.
    m.update(pixel_false_negative=int((pixel==2).sum()),pixel_false_positive=int((pixel==3).sum()),
        reference_without_substantial_overlap=int((rd==0).sum()),prediction_without_substantial_overlap=int((pd==0).sum()),
        split_reference_candidates=int((rd>1).sum()),merge_prediction_candidates=int((pd>1).sum()),overlap_fraction=overlap_fraction)
    rows=[{"side":"reference","label":i+1,"substantial_overlaps":int(v),"flag":"split_candidate" if v>1 else "missed_or_weak_overlap" if v==0 else "one_overlap"} for i,v in enumerate(rd)]
    rows += [{"side":"prediction","label":i+1,"substantial_overlaps":int(v),"flag":"merge_candidate" if v>1 else "extra_or_weak_overlap" if v==0 else "one_overlap"} for i,v in enumerate(pd)]
    return m,pixel,rows

def save_diagnostics(folder,reference,prediction):
    from pathlib import Path
    from PIL import Image
    import tifffile
    from .workspace import write_json
    from .assay_runner import table_csv
    folder=Path(folder);folder.mkdir(exist_ok=False)
    m,pixel,rows=diagnose(reference,prediction)
    tifffile.imwrite(folder/"pixel_classes.tif",pixel)
    colors=np.array([[24,36,49],[78,190,126],[235,166,65],[225,79,94]],np.uint8)
    Image.fromarray(colors[pixel]).save(folder/"error_map.png")
    table_csv(folder/"object_flags.csv",rows)
    write_json(folder/"diagnostics.json",{"metrics":m,"legend":{"0":"background","1":"agreement","2":"missed foreground","3":"extra foreground"},"definition":"Substantial overlap requires intersection / each object area >= configured fraction. Graph split/merge flags are candidates, not proven causal errors. Reference annotations must be independent."})
    return m
