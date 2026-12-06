"""2D organelle masks, network descriptors and explicit two-channel ratios."""
import math
import numpy as np
from skimage.measure import regionprops
from skimage.morphology import skeletonize
from .cell_assays import _plane,_region,_metrics,checked_labels,AssayOutput
from .core import Parameters
from .segmentation import separate
from .microglia import graph_metrics
from .fluorescence import intensity,_threshold,_background

def _cells(cell_labels,region):
    if cell_labels is None:return None
    a=np.asarray(cell_labels)
    if a.shape!=region.shape or a.dtype.kind not in "iu" or np.any(a<0) or np.any((a>0)&~region) or (a.size and a.max()>2147483647):raise ValueError("Supply aligned nonnegative cell labels within ROI")
    return a.astype(np.int32)

def _mean(rows,key):
    vals=[r[key] for r in rows if r.get(key) is not None]
    return float(np.mean(vals)) if vals else None

def organelles(signal,threshold,background=0.,min_area=5,seed_distance=4,watershed=False,pixel_size_um=None,roi=None,exclude=None,cell_labels=None,corrected_labels=None,assay="mitochondria"):
    signal=_plane(signal);t=_threshold(threshold,signal);bg=_background(background,signal)
    if assay not in ("mitochondria","puncta"):raise ValueError("Unknown organelle mode")
    if assay=="mitochondria" and watershed:raise ValueError("Network mode does not split connected mitochondria with watershed")
    region,roi=_region(signal.shape,roi,exclude);cells=_cells(cell_labels,region)
    p=Parameters(min_area=min_area,seed_distance=seed_distance,watershed=watershed,pixel_size_um=pixel_size_um)
    labels=separate((signal>=t)&region,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    rows,m=_metrics(labels,region,p);positive=labels>0
    m.update({"field_"+k:v for k,v in intensity(signal,region,bg).items()})
    m.update({"positive_"+k:v for k,v in intensity(signal,positive,bg).items()})
    m["candidate_structure_count"]=len(rows)
    m["mean_structure_area_px2"]=_mean(rows,"area_px2")
    if pixel_size_um is not None:m["mean_structure_area_um2"]=_mean(rows,"area_um2")
    extra={"roi":region};branches=[];skeleton=np.zeros_like(labels)
    for row,prop in zip(rows,regionprops(labels)):
        sl=prop.slice;mask=labels[sl]==prop.label
        row.update(intensity(signal[sl],mask,bg))
        perimeter=float(prop.perimeter);minor=float(prop.axis_minor_length)
        row.update({"equivalent_diameter_px":float(prop.equivalent_diameter_area),"aspect_ratio":float(prop.axis_major_length)/minor if minor>0 else None,"form_factor":perimeter**2/(4*math.pi*prop.area) if perimeter>0 else None,"circularity":min(1.,4*math.pi*prop.area/perimeter**2) if perimeter>0 else None})
        if pixel_size_um is not None:row["equivalent_diameter_um"]=row["equivalent_diameter_px"]*pixel_size_um
        if assay=="mitochondria":
            sk=skeletonize(mask);gm,br,_=graph_metrics(sk);skeleton[sl][sk]=prop.label
            row.update(gm);row["branched_network"]=gm["junction_cluster_count"]>0
            if pixel_size_um is not None:
                row["skeleton_length_um"]=gm["skeleton_length_px"]*pixel_size_um
                row["mean_branch_length_um"]=gm["mean_branch_length_px"]*pixel_size_um if gm["mean_branch_length_px"] is not None else None
            for b in br:
                b.update(structure_label=int(prop.label),start_x=b["start_x"]+sl[1].start,end_x=b["end_x"]+sl[1].start,start_y=b["start_y"]+sl[0].start,end_y=b["end_y"]+sl[0].start)
                if pixel_size_um is not None:b["length_um"]=b["length_px"]*pixel_size_um
                branches.append(b)
        if cells is not None:
            ids=np.unique(cells[sl][mask])
            row["assigned_cell_label"]=int(ids[0]) if len(ids)==1 and ids[0]>0 else None
    for k in ("aspect_ratio","form_factor","circularity"):m["mean_"+k]=_mean(rows,k)
    if assay=="mitochondria":
        networks=[r for r in rows if r["branched_network"]]
        m.update({"mitochondrial_footprint_px2":int(positive.sum()),"mitochondrial_footprint_percent_roi":100*int(positive.sum())/int(region.sum()),"branched_network_count":len(networks),"unbranched_structure_count":len(rows)-len(networks),"unbranched_structure_fraction":(len(rows)-len(networks))/len(rows) if rows else None,"mean_branches_per_branched_network":_mean(networks,"branch_count"),"total_skeleton_length_px":sum(r["skeleton_length_px"] for r in rows),"total_branch_count":sum(r["branch_count"] for r in rows),"total_junction_clusters":sum(r["junction_cluster_count"] for r in rows),"mean_branch_length_px":_mean(branches,"length_px")})
        if pixel_size_um is not None:m.update(mitochondrial_footprint_um2=int(positive.sum())*pixel_size_um**2,total_skeleton_length_um=m["total_skeleton_length_px"]*pixel_size_um,mean_branch_length_um=_mean(branches,"length_um"))
        extra.update(skeleton_labels=skeleton,branches=branches)
    else:m["puncta_candidate_count"]=len(rows)
    if cells is not None:
        by={}
        for row in rows:
            if row["assigned_cell_label"] is not None:by.setdefault(row["assigned_cell_label"],[]).append(row)
        per=[]
        for prop in regionprops(cells):
            sl=prop.slice;mask=cells[sl]==prop.label;selected=mask&positive[sl];owned=by.get(prop.label,[])
            entry={"cell_label":int(prop.label),**intensity(signal[sl],mask,bg),"positive_area_px2":int(selected.sum()),"positive_area_percent":100*int(selected.sum())/int(mask.sum()),"fully_assigned_structure_count":len(owned)}
            if assay=="mitochondria":entry.update(assigned_network_count=sum(r["branched_network"] for r in owned),assigned_skeleton_length_px=sum(r["skeleton_length_px"] for r in owned))
            per.append(entry)
        extra.update(cell_labels=cells,per_cell=per)
        m.update(supplied_cell_count=len(per),unassigned_structure_count=sum(r["assigned_cell_label"] is None for r in rows),mean_cell_positive_area_percent=_mean(per,"positive_area_percent"),mean_assigned_structures_per_cell=_mean(per,"fully_assigned_structure_count"))
    warnings=["Native 2D fluorescence; check exposure, background, registration, saturation and segmentation. Objects are signal structures, not organelle counts."]
    if assay=="mitochondria":warnings.append("MitoTracker Red CMXRos accumulation depends on membrane potential. Footprint/intensity is not mitochondrial mass or absolute membrane potential. Network definitions are independent 2D graph descriptors, not validated MiNA-equivalent measurements or evidence of dynamic fission/fusion.")
    else:warnings.append("Puncta candidates depend on resolution and marker. Puncta counts alone do not establish autophagic flux or organelle identity.")
    if cells is not None:warnings.append("Only entirely contained structures are assigned to cells; ambiguous structures retained unassigned. Cell area fractions include intersecting signal pixels.")
    return AssayOutput(labels,rows,m,{"assay":assay,"threshold_raw":t,"background_raw":bg,"parameters":p.__dict__,"roi":list(roi),"cell_assignment":"full containment" if cells is not None else None},warnings,extra)

def ratio_image(numerator,denominator,background_numerator=0.,background_denominator=0.,saturation_limit=.01,roi=None,exclude=None,cell_labels=None,probe="jc1"):
    meanings={"jc1":"red aggregate / green monomer","c11_bodipy":"green oxidized / red reduced","mitokeima":"acidic-excitation / neutral-excitation","custom":"explicit numerator / denominator"}
    if probe not in meanings:raise ValueError("Unknown probe ratio definition")
    a,b=map(_plane,(numerator,denominator))
    if a.shape!=b.shape:raise ValueError("Aligned same-shape channels required")
    ba,bb=_background(background_numerator,a),_background(background_denominator,b)
    if not math.isfinite(saturation_limit) or not 0<=saturation_limit<=1:raise ValueError("Invalid saturation limit")
    region,roi=_region(a.shape,roi,exclude);cells=_cells(cell_labels,region)
    def quantify(a,b,mask):
        x=intensity(a,mask,ba);y=intensity(b,mask,bb)
        valid=x["ctcf"]>=0 and y["ctcf"]>0 and x["saturated_fraction"]<=saturation_limit and y["saturated_fraction"]<=saturation_limit
        return {**{"numerator_"+k:v for k,v in x.items()},**{"denominator_"+k:v for k,v in y.items()},"corrected_signal_ratio":x["ctcf"]/y["ctcf"] if valid else None}
    m=quantify(a,b,region);rows=[];extra={"roi":region}
    labels=region.astype(np.int32)
    if cells is not None:
        labels=cells
        for prop in regionprops(cells):
            sl=prop.slice;rows.append({"cell_label":int(prop.label),**quantify(a[sl],b[sl],cells[sl]==prop.label)})
        extra["per_cell"]=rows;m["supplied_cell_count"]=len(rows);m["valid_cell_ratio_count"]=sum(r["corrected_signal_ratio"] is not None for r in rows);m["mean_cell_corrected_signal_ratio"]=_mean(rows,"corrected_signal_ratio")
    return AssayOutput(labels,rows,m,{"background_numerator_raw":ba,"background_denominator_raw":bb,"saturation_limit":saturation_limit,"roi":list(roi),"probe":probe,"channel_order":meanings[probe],"ratio_definition":"ratio of background-corrected sums over identical ROI/cell mask"},["Channel order: "+meanings[probe]+". User must explicitly pair channels. Relative intensity ratio only, not absolute membrane potential, oxidation fraction, pH, or mitophagic flux. Use matched acquisition, controls and background; saturation flag only detects detector rails. Invalid denominator or saturation returns missing."],extra)


def probe_intensity(signal,background=0.,threshold=None,roi=None,exclude=None,cell_labels=None,pixel_size_um=None):
    """Unbiased ROI/cell native intensities, no threshold needed for MFI."""
    signal=_plane(signal);bg=_background(background,signal)
    t=_threshold(threshold,signal) if threshold is not None else None
    region,roi=_region(signal.shape,roi,exclude);cells=_cells(cell_labels,region)
    p=Parameters(pixel_size_um=pixel_size_um)
    def quantify(a,mask):
        m=intensity(a,mask,bg)
        if t is not None:
            n=int((mask&(a>=t)).sum());m.update(positive_area_px2=n,positive_area_percent=100*n/int(mask.sum()))
            if p.pixel_size_um is not None:m["positive_area_um2"]=n*p.pixel_size_um**2
        if p.pixel_size_um is not None:m["area_um2"]=m["area_px2"]*p.pixel_size_um**2
        return m
    m=quantify(signal,region);rows=[];extra={"roi":region};labels=region.astype(np.int32)
    if cells is not None:
        labels=cells
        for prop in regionprops(cells):
            sl=prop.slice;rows.append({"cell_label":int(prop.label),**quantify(signal[sl],cells[sl]==prop.label)})
        extra["per_cell"]=rows
        m.update(supplied_cell_count=len(rows),mean_cell_mfi_raw=_mean(rows,"mfi_raw"),mean_cell_ctcf=_mean(rows,"ctcf"),mean_cell_mfi_background_corrected=_mean(rows,"mfi_background_corrected"))
    return AssayOutput(labels,rows,m,{"background_raw":bg,"threshold_raw":t,"roi":list(roi),"pixel_size_um":pixel_size_um},["Native signal from entire eligible ROI/cell, not threshold-selected MFI. Optional threshold controls only positive area. Fluorescent probes are assay-specific relative signals, not direct concentrations, ROS species, mitochondrial mass, lysosome pH or absolute membrane potential. Use acquisition controls, linear range and appropriate reference probe/normalization."],extra)
