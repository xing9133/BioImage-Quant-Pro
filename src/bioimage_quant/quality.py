"""Reference-based evaluation; agreement alone does not establish accuracy."""
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy import sparse
from .segmentation import compact

def evaluate(reference,prediction,iou_threshold=.5,max_dense_pairs=4000000):
    if not 0<iou_threshold<=1:raise ValueError("IoU threshold must be in (0,1]")
    a,b=compact(reference),compact(prediction)
    if a.shape!=b.shape or not a.size:raise ValueError("Labels must share nonempty shape")
    na,nb=int(a.max()),int(b.max())
    aa,bb=a>0,b>0
    area_a,area_b=int(aa.sum()),int(bb.sum())
    intersection=int((aa&bb).sum())
    dice=2*intersection/(area_a+area_b) if area_a+area_b else 1.
    union=area_a+area_b-intersection
    tp=0
    if na and nb:
        if na*nb>max_dense_pairs:raise ValueError("Object matching exceeds dense pair budget; evaluate predeclared smaller ROIs")
        both=aa&bb
        overlap=sparse.coo_matrix((np.ones(int(both.sum()),np.int64),(a[both]-1,b[both]-1)),shape=(na,nb)).toarray()
        sa=np.bincount(a.ravel(),minlength=na+1)[1:]
        sb=np.bincount(b.ravel(),minlength=nb+1)[1:]
        iou=overlap/(sa[:,None]+sb[None,:]-overlap)
        # Prioritize number of valid matches, then IoU.
        valid=iou>=iou_threshold
        rows,cols=linear_sum_assignment(-(valid.astype(float)*(min(na,nb)+1)+iou))
        tp=int(valid[rows,cols].sum())
    return {"reference_count":na,"predicted_count":nb,"count_error":nb-na,
            "absolute_count_error":abs(nb-na),"relative_count_error_percent":100*abs(nb-na)/na if na else None,
            "reference_area_px2":area_a,"predicted_area_px2":area_b,"area_error_px2":area_b-area_a,
            "dice":dice,"iou":intersection/union if union else 1.,
            "object_iou_threshold":iou_threshold,"tp":tp,"fp":nb-tp,"fn":na-tp,
            "object_f1":2*tp/(na+nb) if na+nb else 1.}
