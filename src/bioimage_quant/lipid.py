"""Native fluorescence lipid assays, optional explicit cell labels."""
import numpy as np
from skimage.measure import regionprops
from .cell_assays import _plane,_region,_metrics,checked_labels,AssayOutput
from .core import Parameters
from .fluorescence import intensity,_threshold,_background
from .segmentation import separate

def lipid_fluorescence(signal,threshold,background=0.,min_area=5,seed_distance=4,watershed=False,roi=None,exclude=None,pixel_size_um=None,cell_labels=None,corrected_labels=None,assay="bodipy"):
    signal=_plane(signal);t=_threshold(threshold,signal);bg=_background(background,signal)
    if assay not in ("bodipy","filipin"):raise ValueError("Unknown lipid assay")
    region,roi=_region(signal.shape,roi,exclude)
    p=Parameters(min_area=min_area,seed_distance=seed_distance,watershed=watershed,pixel_size_um=pixel_size_um)
    labels=separate((signal>=t)&region,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    objects,m=_metrics(labels,region,p)
    pos=labels>0
    m.update({"field_"+k:v for k,v in intensity(signal,region,bg).items()})
    m.update({"positive_"+k:v for k,v in intensity(signal,pos,bg).items()})
    for row,prop in zip(objects,regionprops(labels)):
        row["equivalent_diameter_px"]=float(prop.equivalent_diameter_area)
        if pixel_size_um is not None:row["equivalent_diameter_um"]=row["equivalent_diameter_px"]*pixel_size_um
        sl=prop.slice;row.update(intensity(signal[sl],labels[sl]==prop.label,bg))
    extra={"roi":region}
    if assay=="bodipy":
        m["droplet_candidate_count"]=len(objects)
        m["mean_droplet_area_px2"]=float(np.mean([r["area_px2"] for r in objects])) if objects else None
    if cell_labels is not None:
        cells=np.asarray(cell_labels)
        if cells.shape!=region.shape or cells.dtype.kind not in "iu" or np.any(cells<0) or np.any((cells>0)&~region):raise ValueError("Invalid aligned cell labels")
        rows=[];assignment={}
        # Assign only if strictly >50% of entire object belongs to one cell.
        for prop in regionprops(labels):
            sl=prop.slice;ids,cnt=np.unique(cells[sl][labels[sl]==prop.label],return_counts=True)
            valid=ids>0
            if valid.any():
                ids,cnt=ids[valid],cnt[valid];i=int(np.argmax(cnt))
                if cnt[i]>.5*prop.area:assignment[prop.label]=int(ids[i])
        for prop in regionprops(cells.astype(np.int64)):
            sl=prop.slice;mask=cells[sl]==prop.label
            entry={"cell_label":int(prop.label),**intensity(signal[sl],mask,bg)}
            entry["positive_area_px2"]=int((mask&pos[sl]).sum())
            entry["positive_area_percent"]=100*entry["positive_area_px2"]/entry["area_px2"]
            if assay=="bodipy":entry["assigned_droplet_count"]=sum(v==prop.label for v in assignment.values())
            rows.append(entry)
        for row in objects:row["assigned_cell_label"]=assignment.get(row["label"])
        extra["cell_labels"]=cells.astype(np.int32);extra["per_cell"]=rows
        m["cell_count"]=len(rows)
        if assay=="bodipy":
            m["unassigned_droplet_count"]=len(objects)-len(assignment)
            m["mean_assigned_droplet_count_per_cell"]=len(assignment)/len(rows) if rows else None
    warnings=["Raw 8/16-bit fluorescence; maintain identical acquisition and controls. Saturated pixels compromise intensity comparisons.","BODIPY positive objects are candidate droplets; Filipin signal is a relative proxy for accessible unesterified cholesterol, not absolute concentration."]
    if cell_labels is not None:warnings.append("Cell masks are supplied by user; droplet assignment requires >50% overlap with one cell. Unassigned droplets retained.")
    return AssayOutput(labels,objects,m,{"assay":assay,"threshold_raw":t,"background_raw":bg,"parameters":p.__dict__,"roi":list(roi),"dtype":str(signal.dtype),"cell_assignment":"strict majority overlap" if cell_labels is not None else None},warnings,extra)
