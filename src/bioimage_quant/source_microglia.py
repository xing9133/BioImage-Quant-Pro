"""Instance-aware 2D IBA1 validation; independent whole-cell and soma labels."""
import io
from pathlib import Path
import numpy as np
import tifffile
from scipy import sparse
from scipy.optimize import linear_sum_assignment
from .microglia import morphology
from .segmentation import compact
from .workspace import digest
from .cell_assays import _region

MICRO_CONTRACT="""Implement segment(rgb, eligible) on native 2D uint8/uint16 IBA1 signal, not RGB. Return complete connected integer cell instances, zero background, distinct IDs for touching cells. Preserve thin processes and correct assignment to each cell body. No reference, external soma seeds, files, network or host commands. Host applies minimum area, estimates soma using fixed settings, and computes instance matching, soma/centerline overlap, morphology and Sholl. No activation state inference. Do not merge adjacent cells merely to improve foreground overlap."""
MICRO_EXAMPLE="""import numpy as np
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu

def segment(rgb, eligible):
    v=rgb[eligible]
    if not v.size or v.min()==v.max():
        return np.zeros(rgb.shape,np.int32)
    # Illustrative disconnected cells only; touching cells need better separation.
    return ndi.label((rgb>threshold_otsu(v))&eligible,structure=np.ones((3,3),bool))[0]
"""
DESCRIPTORS=("soma_area_px2","process_area_px2","skeleton_length_px","outside_soma_skeleton_length_px","branch_count","endpoint_count","junction_cluster_count")
MICRO_METRICS=("instance_cldice","instance_soma_dice",*("absolute_instance_"+k+"_error" for k in DESCRIPTORS),"absolute_sholl_intersection_error","sholl_support_mismatch_count")

def micro_run(image,settings,roi=None,exclude=None,candidate=None,reference_soma=None,corrected=None):
    cfg={k:v for k,v in settings.items() if k not in ("roi","exclude","source_plugin")}
    if set(cfg)&{"candidate_labels","reference_soma","corrected_labels","soma_labels"}:raise ValueError("Internal microglia inputs forbidden in settings")
    return morphology(image,roi=roi,exclude=exclude,candidate_labels=candidate,reference_soma=reference_soma,corrected_labels=corrected,**cfg)

def read_reference_soma(ent,ref,region):
    from .source_studio import validate_labels
    raw=Path(ent["soma_mask"]).read_bytes()
    if digest(raw)!=ent["soma_mask_sha256"]:raise ValueError("Soma reference changed")
    soma=tifffile.imread(io.BytesIO(raw))
    # Require an independently annotated, connected soma for every annotated cell.
    if soma.shape!=ref.shape or soma.dtype.kind not in "iu" or np.any(soma<0) or np.any((soma>0)&(soma!=ref)):raise ValueError("Soma IDs must match whole-cell IDs")
    validate_labels(ref,region);validate_labels(soma,region)
    if not np.array_equal(np.unique(ref[ref>0]),np.unique(soma[soma>0])):raise ValueError("Each reference cell requires a soma")
    return soma>0

def matches(a,b):
    na,nb=int(a.max()),int(b.max())
    if not na or not nb:return []
    if na*nb>4000000:raise ValueError("Instance matching exceeds pair budget")
    both=(a>0)&(b>0)
    overlap=sparse.coo_matrix((np.ones(int(both.sum()),np.int64),(a[both]-1,b[both]-1)),shape=(na,nb)).toarray()
    sa=np.bincount(a.ravel(),minlength=na+1)[1:]
    sb=np.bincount(b.ravel(),minlength=nb+1)[1:]
    iou=overlap/(sa[:,None]+sb[None,:]-overlap)
    ok=iou>=.5
    rows,cols=linear_sum_assignment(-(ok.astype(float)*(min(na,nb)+1)+iou))
    return [(int(i+1),int(j+1)) for i,j in zip(rows,cols) if ok[i,j]]

def micro_scores(reference,prediction):
    a,b=reference.labels,prediction.labels
    pairs=matches(a,b);ra={r["label"]:r for r in reference.objects};rb={r["label"]:r for r in prediction.objects}
    pairs += [(i,None) for i in ra if i not in {x for x,y in pairs}]
    pairs += [(None,j) for j in rb if j not in {y for x,y in pairs}]
    sk_a,sk_b=reference.extra["skeleton_labels"],prediction.extra["skeleton_labels"]
    so_a,so_b=reference.extra["soma_labels"],prediction.extra["soma_labels"]
    # Relabel predicted instances to matched reference IDs; unmatched predictions get unique IDs.
    mapping=np.zeros(int(b.max())+1,np.int32)
    for i,j in pairs:
        if j is not None:mapping[j]=i if i is not None else int(a.max())+j
    b_m=mapping[b];sk_m=mapping[sk_b];so_m=mapping[so_b]
    def ratio(num,den):return num/den if den else 1.
    precision=ratio(int(((sk_m>0)&(sk_m==a)).sum()),int((sk_b>0).sum()))
    recall=ratio(int(((sk_a>0)&(sk_a==b_m)).sum()),int((sk_a>0).sum()))
    cl=2*precision*recall/(precision+recall) if precision+recall else 0.
    if not (sk_a>0).any() and (sk_b>0).any() or not (sk_b>0).any() and (sk_a>0).any():cl=0.
    out={"instance_cldice":cl,"instance_soma_dice":ratio(2*int(((so_a>0)&(so_a==so_m)).sum()),int((so_a>0).sum()+(so_b>0).sum()))}
    for k in DESCRIPTORS:out["absolute_instance_"+k+"_error"]=sum(abs((ra[i][k] if i is not None else 0)-(rb[j][k] if j is not None else 0)) for i,j in pairs)
    def curves(res):
        d={}
        for q in res.extra["sholl"]:
            if q["valid"]:d.setdefault(q["cell_label"],{})[q["radius_px"]]=q["intersections"]
        return d
    ca,cb=curves(reference),curves(prediction);err=0;support=0
    for i,j in pairs:
        x,y=ca.get(i,{}),cb.get(j,{})
        support+=len(set(x)^set(y))
        err+=sum(abs(x.get(r,0)-y.get(r,0)) for r in set(x)|set(y))
    out.update(absolute_sholl_intersection_error=err,sholl_support_mismatch_count=support)
    return out

def micro_reference(image,settings,roi,exclude,ref,ent):
    region,_=_region(image.shape,roi,exclude)
    soma=read_reference_soma(ent,ref,region)
    return micro_run(image,settings,roi,exclude,candidate=ref,reference_soma=soma)
