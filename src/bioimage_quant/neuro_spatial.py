"""2D plaque and marker spatial measurements; not evidence of intracellular uptake."""
import math
import numpy as np
from scipy import ndimage as ndi
from skimage.measure import regionprops
from .cell_assays import _plane,_region,_metrics,checked_labels,AssayOutput
from .core import Parameters
from .segmentation import separate
from .fluorescence import _threshold,intensity,_background

def plaques(signal,threshold,min_area=20,watershed=False,seed_distance=8,background=0.,pixel_size_um=None,roi=None,exclude=None,corrected_labels=None):
    signal=_plane(signal);t=_threshold(threshold,signal);bg=_background(background,signal)
    p=Parameters(min_area=min_area,watershed=watershed,seed_distance=seed_distance,pixel_size_um=pixel_size_um)
    region,roi=_region(signal.shape,roi,exclude)
    labels=separate((signal>=t)&region,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    rows,m=_metrics(labels,region,p)
    for row,prop in zip(rows,regionprops(labels)):
        sl=prop.slice
        row.update(intensity(signal[sl],labels[sl]==prop.label,bg))
        row["equivalent_diameter_px"]=float(prop.equivalent_diameter_area)
        row["centroid_y_px"],row["centroid_x_px"]=map(float,prop.centroid)
        if pixel_size_um is not None:row["equivalent_diameter_um"]=row["equivalent_diameter_px"]*pixel_size_um
    m.update({"plaque_candidate_count":len(rows),"plaque_area_percent_roi":m["positive_area_percent"],
              "mean_plaque_area_px2":float(np.mean([r["area_px2"] for r in rows])) if rows else None})
    m.update({"plaque_"+k:v for k,v in intensity(signal,labels>0,bg).items()})
    if pixel_size_um is not None:m["plaque_candidate_density_per_mm2"]=len(rows)*1e6/(region.sum()*pixel_size_um**2)
    return AssayOutput(labels,rows,m,{"threshold_raw":t,"background_raw":bg,"parameters":p.__dict__,"roi":list(roi)},["2D Aβ-positive plaque candidates, not biochemical Aβ burden. Diffuse staining, autofluorescence and touching plaques require review."],{"roi":region})

def spatial_amyloid(abeta,iba1,cd68,abeta_threshold,iba1_threshold,cd68_threshold,ring_width_px=10,ring_count=3,min_plaque_area=20,pixel_size_um=None,roi=None,exclude=None,cell_labels=None,corrected_labels=None):
    abeta,iba1,cd68=map(_plane,(abeta,iba1,cd68))
    if not abeta.shape==iba1.shape==cd68.shape:raise ValueError("Aligned YX channels required")
    if type(ring_width_px) is not int or not 1<=ring_width_px<=500 or type(ring_count) is not int or not 1<=ring_count<=20:raise ValueError("Invalid distance rings")
    ta,ti,tc=(_threshold(t,a) for t,a in ((abeta_threshold,abeta),(iba1_threshold,iba1),(cd68_threshold,cd68)))
    p=Parameters(min_area=min_plaque_area,pixel_size_um=pixel_size_um)
    region,roi=_region(abeta.shape,roi,exclude)
    labels=separate((abeta>=ta)&region,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    rows,m=_metrics(labels,region,p)
    a=labels>0;i=(iba1>=ti)&region;c=(cd68>=tc)&region
    ai=a&i;ic=i&c;ac=a&c;all3=a&i&c
    def pct(n,d):return 100*int(n)/int(d) if d else None
    m.update({"plaque_candidate_count":len(rows),"iba1_positive_area_px2":int(i.sum()),"cd68_positive_area_px2":int(c.sum()),"abeta_iba1_overlap_px2":int(ai.sum()),"iba1_cd68_overlap_px2":int(ic.sum()),"abeta_cd68_overlap_px2":int(ac.sum()),"triple_overlap_px2":int(all3.sum()),"abeta_area_overlapping_iba1_percent":pct(ai.sum(),a.sum()),"cd68_area_overlapping_iba1_percent":pct(ic.sum(),c.sum()),"iba1_area_overlapping_cd68_percent":pct(ic.sum(),i.sum()),"abeta_area_triple_overlap_percent":pct(all3.sum(),a.sum())})
    extra={"roi":region,"iba1_mask":i,"cd68_mask":c,"triple_overlap_mask":all3}
    rings=[]
    # Voronoi assignment from nearest plaque pixel: each non-plaque pixel belongs
    # to at most one plaque/ring. Ties follow scipy EDT index selection.
    if a.any():
        distance,indices=ndi.distance_transform_edt(~a,return_indices=True)
        nearest=labels[tuple(indices)]
        safe=ndi.distance_transform_edt(np.pad(region,1))[1:-1,1:-1]
        maxr=ring_width_px*ring_count
        for row,prop in zip(rows,regionprops(labels)):
            ident=prop.label;sl=prop.slice
            pm=labels[sl]==ident
            row.update({"iba1_overlap_px2":int((pm&i[sl]).sum()),"cd68_overlap_px2":int((pm&c[sl]).sum()),"triple_overlap_px2":int((pm&all3[sl]).sum()),"ring_support_complete":bool(np.min(safe[sl][pm])>maxr+1)})
            # Restrict to bounding rectangle expanded by maximum ring radius.
            sy=slice(max(0,sl[0].start-maxr),min(a.shape[0],sl[0].stop+maxr))
            sx=slice(max(0,sl[1].start-maxr),min(a.shape[1],sl[1].stop+maxr))
            crop=(sy,sx);near=nearest[crop]==ident;dist=distance[crop]
            for k in range(ring_count):
                lo,hi=k*ring_width_px,(k+1)*ring_width_px
                mask=near&(dist>lo)&(dist<=hi)&region[crop]&~a[crop]
                n=int(mask.sum());ip=int((mask&i[crop]).sum());cp=int((mask&c[crop]).sum())
                r={"plaque_label":int(ident),"inner_radius_px":lo,"outer_radius_px":hi,"ring_area_px2":n,"iba1_area_px2":ip,"cd68_area_px2":cp,"iba1_area_percent":pct(ip,n),"cd68_area_percent":pct(cp,n),"support_complete":row["ring_support_complete"]}
                if pixel_size_um is not None:r.update(inner_radius_um=lo*pixel_size_um,outer_radius_um=hi*pixel_size_um)
                rings.append(r)
        extra["nearest_plaque_labels"]=nearest.astype(np.int32)
        # Export distance only within valid ROI; outside is NaN (TIFF).
        extra["distance_to_plaque_px"]=np.where(region,distance,np.nan).astype(np.float32)
    if cell_labels is not None:
        cells=checked_labels(cell_labels,region)
        per=[]
        for prop in regionprops(cells):
            sl=prop.slice;mask=cells[sl]==prop.label;n=int(mask.sum())
            im=int((mask&i[sl]).sum());cm=int((mask&c[sl]).sum());am=int((mask&a[sl]).sum())
            entry={"cell_label":int(prop.label),"cell_area_px2":n,"iba1_positive_area_px2":im,"cd68_positive_area_px2":cm,"abeta_positive_area_px2":am,"abeta_overlap_percent_cell":pct(am,n),"cd68_overlap_percent_cell":pct(cm,n),"triple_overlap_px2":int((mask&all3[sl]).sum())}
            if a.any():
                entry["minimum_distance_to_plaque_px"]=float(distance[sl][mask].min())
                if pixel_size_um is not None:entry["minimum_distance_to_plaque_um"]=entry["minimum_distance_to_plaque_px"]*pixel_size_um
            else:entry["minimum_distance_to_plaque_px"]=None
            per.append(entry)
        extra["per_cell"]=per;extra["cell_labels"]=cells
        m["supplied_cell_count"]=len(per)
    extra["plaque_rings"]=rings
    return AssayOutput(labels,rows,m,{"abeta_threshold_raw":ta,"iba1_threshold_raw":ti,"cd68_threshold_raw":tc,"ring_width_px":ring_width_px,"ring_count":ring_count,"parameters":p.__dict__,"roi":list(roi),"ring_definition":"nearest plaque boundary, disjoint Voronoi shells"},["2D overlap, proximity and marker area only; not evidence of Aβ internalization or phagocytic activity.","Distance measured from positive plaque pixels; rings exclude plaques and use nearest-plaque assignment. Edge-truncated rings flagged; neighboring plaques can reduce shell area.","Thresholds require controls and aligned channels. Supply validated cell labels for per-cell results."],extra)
