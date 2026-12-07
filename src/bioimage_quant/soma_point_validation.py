"""One-to-one point matching for soma count diagnostics, not mask accuracy."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

def point_scores(reference,predicted,max_distance_px):
    a=np.asarray(reference,dtype=float).reshape(-1,2);b=np.asarray(predicted,dtype=float).reshape(-1,2)
    if not np.isfinite(a).all() or not np.isfinite(b).all() or not np.isfinite(max_distance_px) or max_distance_px<=0:raise ValueError("Invalid point inputs")
    if len(np.unique(a,axis=0))!=len(a):raise ValueError("Duplicate reference XY points require review")
    if len(a)>50000 or len(b)>50000:raise ValueError("Point count exceeds diagnostic budget")
    edges=cKDTree(b).query_ball_point(a,max_distance_px) if len(a) and len(b) else [[] for _ in a]
    n=sum(map(len,edges))
    if n>2000000:raise ValueError("Point matching edge budget exceeded")
    rows=np.repeat(np.arange(len(a)),[len(e) for e in edges]);cols=np.array([j for e in edges for j in e],dtype=int)
    matrix=csr_matrix((np.ones(n,np.uint8),(rows,cols)),shape=(len(a),len(b)))
    matches=maximum_bipartite_matching(matrix,perm_type="column") if len(a) and len(b) else np.full(len(a),-1)
    pairs=[(i,int(j)) for i,j in enumerate(matches) if j>=0]
    tp=len(pairs);fn=len(a)-tp;fp=len(b)-tp
    return {"reference_points":len(a),"predicted_points":len(b),"matched":tp,"unmatched_reference":fn,"unmatched_prediction":fp,
            "precision":tp/len(b) if len(b) else None,"recall":tp/len(a) if len(a) else None,
            "point_f1":2*tp/(len(a)+len(b)) if len(a)+len(b) else None,"max_distance_px":float(max_distance_px),
            "pairs":[{"reference_index":i,"prediction_index":j,"distance_px":float(np.linalg.norm(a[i]-b[j]))} for i,j in pairs],
            "unmatched_reference_indices":[i for i,j in enumerate(matches) if j<0],
            "unmatched_prediction_indices":sorted(set(range(len(b)))-{j for i,j in pairs})}
