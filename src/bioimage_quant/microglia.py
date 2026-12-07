"""2D microglial morphology candidates from native IBA1 and optional explicit soma seeds.

Skeleton graph uses undirected pixel edges, suppressing diagonal shortcuts when
an orthogonal path exists. Junction pixel clusters are contracted conceptually
for branch tracing; their internal length is reported separately.
"""
import math
from collections import defaultdict
import numpy as np
from scipy import ndimage as ndi
from skimage.morphology import skeletonize
from skimage.segmentation import watershed
from skimage.measure import regionprops
from .cell_assays import _plane,_region,_metrics,checked_labels,AssayOutput
from .core import Parameters
from .segmentation import separate,compact
from .fluorescence import _threshold

def graph(skeleton):
    points={tuple(map(int,p)) for p in np.argwhere(skeleton)}
    adj={p:set() for p in points}
    for y,x in sorted(points):
        for dy,dx in ((0,1),(1,-1),(1,0),(1,1)):
            q=(y+dy,x+dx)
            if q not in points:continue
            if dy and dx and ((y+dy,x) in points or (y,x+dx) in points):continue
            adj[y,x].add(q);adj[q].add((y,x))
    return adj

def edge(a,b):return tuple(sorted((a,b)))
def length(a,b):return math.hypot(a[0]-b[0],a[1]-b[1])

def graph_metrics(skeleton):
    adj=graph(skeleton);edges={edge(a,b) for a,ns in adj.items() for b in ns}
    junction={p for p,ns in adj.items() if len(ns)>=3}
    # Clusters of directly adjacent branch pixels count once.
    clusters=[];remaining=set(junction)
    while remaining:
        seed=min(remaining);remaining.remove(seed);group={seed};queue=[seed]
        while queue:
            p=queue.pop()
            for q in sorted(adj[p]&remaining):
                remaining.remove(q);group.add(q);queue.append(q)
        clusters.append(group)
    cluster_id={p:i for i,g in enumerate(clusters) for p in g}
    internal={e for e in edges if e[0] in cluster_id and e[1] in cluster_id and cluster_id[e[0]]==cluster_id[e[1]]}
    visited=set(internal);branches=[]
    def walk(a,b):
        path=[a,b];visited.add(edge(a,b))
        while len(adj[b])==2:
            q=next(iter(adj[b]-{a}))
            if edge(b,q) in visited:break
            visited.add(edge(b,q));path.append(q);a,b=b,q
        return path
    for a in sorted(p for p in adj if len(adj[p])!=2):
        for b in sorted(adj[a]):
            if edge(a,b) not in visited:branches.append(walk(a,b))
    # Remaining degree-two cycles are separate branches, no invented endpoints.
    for a,b in sorted(edges):
        if edge(a,b) not in visited:branches.append(walk(a,b))
    rows=[{"branch_id":i,"length_px":sum(length(a,b) for a,b in zip(path,path[1:])),"start_y":path[0][0],"start_x":path[0][1],"end_y":path[-1][0],"end_x":path[-1][1],"closed_loop":path[0]==path[-1]} for i,path in enumerate(branches,1)]
    total=sum(length(a,b) for a,b in edges)
    core=sum(length(a,b) for a,b in internal)
    return {"skeleton_length_px":total,"branch_count":len(rows),"endpoint_count":sum(len(ns)==1 for ns in adj.values()),"junction_cluster_count":len(clusters),"isolated_skeleton_pixels":sum(not ns for ns in adj.values()),"junction_internal_length_px":core,"mean_branch_length_px":float(np.mean([r["length_px"] for r in rows])) if rows else None},rows,edges

def sholl(edges,center,radii,valid_radius=math.inf):
    """Distinct geometric segment-circle intersections; vectorized over edges."""
    out=[]
    if edges:
        pairs=np.asarray(sorted(edges),dtype=np.float64)
        p=pairs[:,0,:]-np.asarray(center)
        v=pairs[:,1,:]-pairs[:,0,:]
        aa=np.sum(v*v,axis=1);bb=2*np.sum(p*v,axis=1);base=np.sum(p*p,axis=1)
    for r in radii:
        r=float(r)
        if r>valid_radius:
            out.append({"radius_px":r,"intersections":None,"valid":False});continue
        if not edges:count=0
        else:
            disc=bb*bb-4*aa*(base-r*r)
            root=np.sqrt(np.maximum(disc,0));hits=[]
            for t in ((-bb-root)/(2*aa),(-bb+root)/(2*aa)):
                ok=(disc>=-1e-10)&(t>=-1e-9)&(t<=1+1e-9)
                if ok.any():hits.append(p[ok]+np.clip(t[ok],0,1)[:,None]*v[ok])
            count=len(np.unique(np.round(np.concatenate(hits,axis=0),7),axis=0)) if hits else 0
        out.append({"radius_px":r,"intersections":count,"valid":True})
    return out

def box_metrics(mask,scales=(2,4,8,16,32,64)):
    """Grid-aligned occupied-box slope and gliding-free box-mass lacunarity.
    These are explicit finite-scale descriptors, not FracLac-equivalent values.
    """
    a=np.asarray(mask,bool);rows=[]
    for k in scales:
        if k>min(a.shape)//2:continue
        h,w=a.shape
        # Use complete boxes only for lacunarity; include padded border for occupancy.
        padded=np.pad(a,((0,(-h)%k),(0,(-w)%k)))
        mass=padded.reshape(padded.shape[0]//k,k,padded.shape[1]//k,k).sum(axis=(1,3))
        full=mass[:h//k,:w//k].astype(float)
        mu=float(full.mean())
        rows.append({"box_size_px":k,"occupied_boxes":int((mass>0).sum()),"lacunarity":float((full**2).mean()/mu**2) if mu>0 else None})
    valid=[r for r in rows if r["occupied_boxes"]>0]
    slope=float(np.polyfit(np.log([1/r["box_size_px"] for r in valid]),np.log([r["occupied_boxes"] for r in valid]),1)[0]) if len(valid)>=3 else None
    lac=[r["lacunarity"] for r in rows if r["lacunarity"] is not None]
    return slope,float(np.mean(lac)) if lac else None,rows

def morphology(signal,threshold,soma_threshold=None,soma_radius=3,min_area=20,seed_distance=12,sholl_step_px=5,sholl_max_px=50,pixel_size_um=None,roi=None,exclude=None,soma_labels=None,corrected_labels=None,soma_mode="fixed",*,candidate_labels=None,reference_soma=None):
    signal=_plane(signal);t=_threshold(threshold,signal)
    p=Parameters(min_area=min_area,seed_distance=seed_distance,pixel_size_um=pixel_size_um)
    if type(soma_radius) is not int or not 1<=soma_radius<=100:raise ValueError("soma radius must be 1–100 px")
    if type(sholl_step_px) is not int or type(sholl_max_px) is not int or not 1<=sholl_step_px<=sholl_max_px<=500 or sholl_max_px//sholl_step_px>100:raise ValueError("Invalid Sholl radii")
    region,roi=_region(signal.shape,roi,exclude)
    fg=(signal>=t)&region
    from .soma_adaptive import MODES,soma_candidates
    if soma_mode not in MODES:raise ValueError("Invalid soma mode")
    seed_info={"mode":soma_mode,"effective_foreground_threshold_raw":t}
    if soma_labels is not None and soma_mode!="fixed":raise ValueError("External soma labels require fixed mode")
    if soma_labels is not None:
        seeds=checked_labels(soma_labels,region)
        if np.any((seeds>0)&~fg):raise ValueError("Soma seeds must be within IBA1 foreground")
        source="external soma labels"
    elif soma_mode!="fixed":
        st=_threshold(soma_threshold,signal) if soma_threshold is not None else None
        fg,seeds,seed_info=soma_candidates(signal,region,fg,t,soma_radius,seed_distance,soma_mode,st)
        source=soma_mode+" soma candidates"
    else:
        st=_threshold(soma_threshold if soma_threshold is not None else threshold,signal)
        dist=ndi.distance_transform_edt(np.pad(fg,1))[1:-1,1:-1]
        seeds=separate((dist>=soma_radius)&(signal>=st)&fg,Parameters(min_area=1,seed_distance=seed_distance,watershed=True))
        source="distance/intensity soma candidates"
    if seeds.max():
        dist=ndi.distance_transform_edt(np.pad(fg,1))[1:-1,1:-1]
        labels=watershed(-dist,seeds,mask=fg,connectivity=np.ones((3,3),bool)).astype(np.int32)
        labels=compact(labels,min_area)
    else:labels=np.zeros(signal.shape,np.int32)
    if candidate_labels is not None:
        if soma_labels is not None:raise ValueError("Source mode does not accept external soma seeds")
        labels=checked_labels(candidate_labels,region)
        if reference_soma is None:labels=compact(labels,min_area)
    if reference_soma is not None and (candidate_labels is None or reference_soma.shape!=labels.shape or np.any(reference_soma&(labels==0))):raise ValueError("Invalid reference soma")
    initial_labels=labels.copy()
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    objects,m=_metrics(labels,region,p)
    soma_map=np.zeros(labels.shape,np.int32);skel_map=np.zeros(labels.shape,np.int32)
    branches=[];sholl_rows=[];box_rows=[]
    # Distance to any invalid pixel, including outside the image.
    valid_dist=ndi.distance_transform_edt(np.pad(region,1))[1:-1,1:-1]
    for row,prop in zip(objects,regionprops(labels)):
        i=prop.label;sl=prop.slice;mask=labels[sl]==i
        # Soma candidate is the thick core of each final cell; prefer overlap with provided seeds.
        core=mask&(seeds[sl]>0) if reference_soma is None else mask&reference_soma[sl]
        if reference_soma is not None:
            if not core.any():raise ValueError("Missing independent reference soma")
        elif core.any():
            cc,n=ndi.label(core);counts=np.bincount(cc.ravel());counts[0]=0
            core=cc==np.argmax(counts)
        else:
            dist=ndi.distance_transform_edt(np.pad(mask,1))[1:-1,1:-1]
            core=mask&(dist>=soma_radius)
            cc,n=ndi.label(core)
            if n:
                counts=np.bincount(cc.ravel());counts[0]=0;core=cc==np.argmax(counts)
        # Full-cell skeleton includes soma; outside-soma length is separately measured.
        sk=skeletonize(mask);gm,br,edges=graph_metrics(sk)
        skel_map[sl][sk]=i;soma_map[sl][core]=i
        perimeter=float(prop.perimeter)
        row.update(gm)
        row.update({"soma_area_px2":int(core.sum()),"process_area_px2":int(mask.sum()-core.sum()),"perimeter_px":perimeter,"circularity":min(1.,4*math.pi*prop.area/perimeter**2) if perimeter>0 else None,"convex_area_px2":int(prop.area_convex),"solidity":float(prop.solidity),"eccentricity":float(prop.eccentricity)})
        _,_,process_edges=graph_metrics(sk&~core)
        row["outside_soma_skeleton_length_px"]=sum(length(a,b) for a,b in process_edges)
        row["touches_invalid_boundary"]=bool(np.any(mask&(valid_dist[sl]<=1.42)))
        fd,lac,bx=box_metrics(mask);row["box_count_dimension_estimate"]=fd;row["mean_box_lacunarity"]=lac
        for b in bx:box_rows.append({"cell_label":int(i),**b})
        for b in br:
            b.update({"cell_label":int(i),"start_y":b["start_y"]+sl[0].start,"end_y":b["end_y"]+sl[0].start,"start_x":b["start_x"]+sl[1].start,"end_x":b["end_x"]+sl[1].start})
            if pixel_size_um is not None:b["length_um"]=b["length_px"]*pixel_size_um
            branches.append(b)
        if core.any():
            cy,cx=np.argwhere(core).mean(axis=0)
            gy,gx=cy+sl[0].start,cx+sl[1].start
            row.update({"soma_center_y_px":float(gy),"soma_center_x_px":float(gx),"soma_source":"independent reference soma" if reference_soma is not None else source if np.any(core&(seeds[sl]>0)) else "thick core fallback"})
            # Conservative bound on circle support: distance at nearest pixel minus rounding margin.
            rad=max(0.,float(valid_dist[round(gy),round(gx)])-1.5)
            radii=list(range(sholl_step_px,sholl_max_px+1,sholl_step_px))
            sh=sholl(edges,(cy,cx),radii,rad)
            for q in sh:
                q["cell_label"]=int(i)
                if pixel_size_um is not None:q["radius_um"]=q["radius_px"]*pixel_size_um
            sholl_rows.extend(sh)
            counts=[q["intersections"] for q in sh if q["valid"]]
            row["sholl_peak_intersections"]=max(counts) if counts else None
            row["sholl_valid_radius_count"]=len(counts)
        else:
            row.update({"soma_center_y_px":None,"soma_center_x_px":None,"soma_source":"missing","sholl_peak_intersections":None,"sholl_valid_radius_count":0})
            for r in range(sholl_step_px,sholl_max_px+1,sholl_step_px):
                q={"cell_label":int(i),"radius_px":r,"valid":False,"intersections":None}
                if pixel_size_um is not None:q["radius_um"]=r*pixel_size_um
                sholl_rows.append(q)
        if pixel_size_um is not None:
            for k in ("skeleton_length","outside_soma_skeleton_length","perimeter","mean_branch_length"):
                val=row[k+"_px"];row[k+"_um"]=val*pixel_size_um if val is not None else None
            for k in ("soma_area","process_area","convex_area"):row[k+"_um2"]=row[k+"_px2"]*pixel_size_um**2
    # Truncated cells retained in detailed table, but excluded from complete-cell means.
    eligible=[r for r in objects if not r["touches_invalid_boundary"] and r["soma_area_px2"]>0]
    m.update({"candidate_cell_count":len(objects),"complete_cell_count":len(eligible),"unassigned_iba1_pixels":int((fg&(initial_labels==0)).sum()),"boundary_or_missing_soma_count":len(objects)-len(eligible)})
    for k in ("skeleton_length_px","outside_soma_skeleton_length_px","branch_count","endpoint_count","junction_cluster_count","soma_area_px2","process_area_px2","solidity","box_count_dimension_estimate","mean_box_lacunarity","sholl_peak_intersections"):
        vals=[r[k] for r in eligible if r.get(k) is not None]
        m["complete_cell_mean_"+k]=float(np.mean(vals)) if vals else None
    curve=[]
    ids={o["label"] for o in eligible}
    for r in range(sholl_step_px,sholl_max_px+1,sholl_step_px):
        vals=[q["intersections"] for q in sholl_rows if q["radius_px"]==r and q["cell_label"] in ids and q["valid"]]
        curve.append({"radius_px":r,"radius_um":r*pixel_size_um if pixel_size_um is not None else None,"valid_cells":len(vals),"mean_intersections":float(np.mean(vals)) if vals else None})
    return AssayOutput(labels,objects,m,{"threshold_raw":t,"soma_detection":seed_info,"soma_threshold_raw":soma_threshold if soma_labels is None else None,"soma_seed_source":source,"soma_radius_px":soma_radius,"min_area":min_area,"seed_distance":seed_distance,"sholl_step_px":sholl_step_px,"sholl_max_px":sholl_max_px,"pixel_size_um":pixel_size_um,"roi":list(roi),"graph_definition":"8-neighbor without orthogonal diagonal shortcuts; junction clusters; full-cell skeleton"},["2D morphology candidates, not a direct activation-state classification.","Soma seeds and touching cells require review; full-cell skeleton may include soma medial axes.","Sholl counts distinct geometric edge/circle crossings; valid radius excludes outside ROI. Box metrics are finite-scale grid estimates, not FracLac-equivalent."],{"roi":region,"soma_labels":soma_map,"skeleton_labels":skel_map,"branches":branches,"sholl":sholl_rows,"sholl_curve":curve,"box_metrics":box_rows})
