"""Opt-in specimen context for existing 2D fluorescence assays.
No implicit tissue identification, cell assignment, section thickness or 3D inference.
"""
import numpy as np

TISSUE_ASSAYS=frozenset(("microglia","abeta","amyloid_spatial","bodipy","filipin","coloc","puncta_pair","puncta","tandem","if","if_multi","edu","tunel","mitochondria","probe_intensity"))
SPECIMENS=("unspecified","tissue_section","cultured_cells")
KEYS=("specimen_type","anatomical_region","section_id","marker_a_name","marker_b_name")

def specimen_context(case,assay):
    kind=case.get("specimen_type") or "unspecified"
    if kind not in SPECIMENS:raise ValueError("Invalid specimen type")
    context={"specimen_type":kind}
    for k in KEYS[1:]:
        v=case.get(k,"")
        if not isinstance(v,str) or len(v)>120 or any(ord(x)<32 for x in v):raise ValueError("Invalid specimen metadata: "+k)
        if v.strip():context[k]=v.strip()
    if kind=="tissue_section":
        if assay not in TISSUE_ASSAYS:raise ValueError("Specimen context is not supported for this assay")
        if not context.get("anatomical_region"):raise ValueError("Tissue section requires a named anatomical region")
        if assay=="coloc" and not (context.get("marker_a_name") and context.get("marker_b_name")):raise ValueError("Name both markers for tissue colocalization")
    elif context.get("anatomical_region") or context.get("section_id"):raise ValueError("Region and section ID require tissue_section")
    return context

def validate_contexts(cases,assay):
    contexts=[specimen_context(c,assay) for c in cases]
    # One analysis batch, one specimen type and anatomical region. Keep separate
    # regions/marker pairs in separate jobs to avoid inappropriate field pooling.
    keys=("specimen_type","anatomical_region","marker_a_name","marker_b_name")
    if len({tuple(c.get(k) for k in keys) for c in contexts})>1:
        raise ValueError("Do not mix specimen types, anatomical regions or marker pairs in one analysis batch")
    return contexts

def add_context(result,case,assay,settings):
    context=specimen_context(case,assay)
    if context["specimen_type"]=="unspecified" and len(context)==1:return
    result.effective["specimen_context"]=context
    if context["specimen_type"]!="tissue_section":return
    region=np.asarray(result.extra["roi"],dtype=bool)
    n=int(region.sum())
    if not n:raise ValueError("Empty tissue analysis ROI")
    # This is user-defined eligible sampled section area, never inferred total tissue.
    p=settings.get("pixel_size_um",settings.get("parameters",{}).get("pixel_size_um"))
    if p is not None and (type(p) not in (int,float) or not np.isfinite(p) or p<=0):raise ValueError("Invalid pixel calibration")
    m=result.metrics;m["tissue_roi_area_px2"]=n
    if p is not None:m["tissue_roi_area_mm2"]=n*p*p/1e6
    def pct(a,b):return 100*int(a)/int(b) if b else None
    def area(name,count):
        m[name+"_area_percent_tissue_roi"]=pct(count,n)
        if p is not None:m[name+"_area_um2"]=int(count)*p*p
    def density(name,count):
        if p is not None:m[name+"_per_mm2_tissue_roi"]=float(count)/m["tissue_roi_area_mm2"]
    if assay=="microglia":
        area("iba1_segmented",np.count_nonzero(result.labels))
        density("iba1_candidate_profiles",m["candidate_cell_count"])
        density("iba1_complete_profiles",m["complete_cell_count"])
        m["iba1_complete_profile_fraction_percent"]=pct(m["complete_cell_count"],m["candidate_cell_count"])
    elif assay in ("abeta","amyloid_spatial"):
        area("abeta_plaque_candidate",np.count_nonzero(result.labels))
        density("abeta_plaque_candidates",m["plaque_candidate_count"])
        if assay=="amyloid_spatial":
            area("iba1_positive",m["iba1_positive_area_px2"])
            area("cd68_positive",m["cd68_positive_area_px2"])
            area("triple_overlap",m["triple_overlap_px2"])
            m["iba1_area_overlapping_abeta_percent"]=pct(m["abeta_iba1_overlap_px2"],m["iba1_positive_area_px2"])
    elif assay in ("bodipy","filipin"):
        area("lipid_positive",np.count_nonzero(result.labels))
        if assay=="bodipy":density("droplet_candidates",m["droplet_candidate_count"])
        if "cell_labels" in result.extra:
            from .cell_marker_quant import validate_instances,invalid_boundary
            cells=validate_instances(result.extra["cell_labels"],region)
            truncated=set(np.unique(cells[invalid_boundary(region)]));truncated.discard(0)
            rows=result.extra["per_cell"]
            for row in rows:row["touches_invalid_boundary"]=row["cell_label"] in truncated
            complete=[row for row in rows if not row["touches_invalid_boundary"]]
            m["complete_profile_count"]=len(complete);m["boundary_profile_count"]=len(rows)-len(complete)
            for k in ("positive_area_percent","mfi_raw","mfi_background_corrected","ctcf"):
                vals=[row[k] for row in complete if row.get(k) is not None]
                m["complete_profile_mean_"+k]=float(np.mean(vals)) if vals else None
            if assay=="bodipy":
                m["complete_profile_mean_assigned_droplets"]=float(np.mean([r["assigned_droplet_count"] for r in complete])) if complete else None
                m["complete_profile_droplet_positive_percent"]=pct(sum(r["droplet_positive"] for r in complete),len(complete))
            result.warnings.append("Tissue lipid per-profile metrics use supplied labels; complete-profile summaries exclude ROI/image boundary contacts. Label identity must be independently established.")
    elif assay=="coloc":
        a=m["channel_a_positive_px2"];b=m["channel_b_positive_px2"];over=m["overlap_px2"]
        area("channel_a_positive",a);area("channel_b_positive",b);area("ab_overlap",over)
        m["channel_a_area_overlapping_b_percent"]=pct(over,a)
        m["channel_b_area_overlapping_a_percent"]=pct(over,b)
    result.warnings.append("Tissue results use user-defined eligible section ROI, not automatically identified tissue or total anatomical region. Counts are 2D profiles, not stereological cell number or volume density. Aggregate independent animals/donors, not fields.")
    if "roi" not in case and settings.get("roi") is None and not case.get("exclude"):
        result.warnings.append("Full image used as tissue ROI; review background, tissue tears, ventricles and section boundaries.")
    if assay in ("microglia","amyloid_spatial") or any("iba1" in context.get(k,"").casefold() for k in ("marker_a_name","marker_b_name")):
        result.warnings.append("IBA1 staining alone does not establish resident microglial identity versus infiltrating myeloid cells. 2D overlap does not establish engulfment or lysosomal localization.")
