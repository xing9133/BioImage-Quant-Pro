"""Reuse reviewed IBA1 cell labels only with explicit field identity and alignment.
The source review is verified at attachment and again at analysis.
"""
from pathlib import Path
from copy import deepcopy
import json
import numpy as np
import tifffile
from .assay_review import baseline,load_correction
from .assay_runner import load_plane
from .workspace import digest
from .cell_assays import _region
from .cell_marker_quant import validate_instances

SUPPORTED=("coloc","bodipy","filipin","amyloid_spatial")
IDENTITY=("group","replicate","field","specimen_type","anatomical_region","section_id")

def _hash(p):return digest(Path(p).read_bytes())

def reviewed_source(folder):
    folder=Path(folder).resolve()
    m=baseline(folder)
    if m["assay"]!="microglia":raise ValueError("Require reviewed IBA1 morphology baseline")
    job=json.loads((folder.parent/"job.json").read_text(encoding="utf-8"))
    candidates=[c for c in job["cases"] if all(c[k]==m[k] for k in ("group","replicate","field"))]
    if len(candidates)!=1:raise ValueError("Ambiguous source field")
    c=candidates[0]
    if c.get("specimen_type")!="tissue_section" or not c.get("section_id"):raise ValueError("Source requires tissue and section ID")
    if not (folder/"review"/"confirmation.json").is_file():raise ValueError("Source IBA1 field has not been confirmed")
    review=load_correction(folder,"microglia",c,job["settings"])
    region=tifffile.imread(folder/"roi.tif")>0
    labels=validate_instances(review["labels"]["labels"],region)
    return folder,c,job,m,review,region,labels

def attach(case,assay,settings,folder,confirmed=False):
    if not confirmed:raise ValueError("Explicit same-field alignment confirmation required")
    folder,c,job,m,review,region,labels=reviewed_source(folder)
    if assay not in SUPPORTED:raise ValueError("Unsupported IBA1 reuse assay")
    if any(not case.get(k) or case[k]!=c.get(k) for k in IDENTITY):raise ValueError("Source and destination animal, section, region and field must match")
    # Verify all destination signals in original coordinates, never resample.
    keys=["image","signal"] if assay=="coloc" else ["image","marker_IBA1","marker_CD68"] if assay=="amyloid_spatial" else ["image"]
    if assay=="coloc" and case.get("marker_a_name","").casefold()!="iba1":raise ValueError("Coloc A must be IBA1")
    signals={}
    for key in keys:
        p=Path(case[key]).resolve();a,h=load_plane(p,case.get(key+"_channel"))
        if a.shape!=region.shape:raise ValueError("Destination dimensions do not match IBA1 labels")
        signals[key]={"path":str(p),"sha256":h,"channel":case.get(key+"_channel")}
    iba_key="image" if assay=="coloc" else "marker_IBA1" if assay=="amyloid_spatial" else None
    if iba_key:
        actual=signals[iba_key];expected=m["sources"]["image"]
        if actual["sha256"]!=expected["sha256"] or actual["channel"]!=expected.get("channel"):raise ValueError("IBA1 source signal mismatch")
    p0=job["settings"].get("pixel_size_um");p1=settings.get("pixel_size_um")
    if p0!=p1:raise ValueError("Pixel calibrations must match")
    exclude=load_plane(case["exclude"],case.get("exclude_channel"))[0]>0 if case.get("exclude") else None
    effective,_=_region(region.shape,case.get("roi",settings.get("roi")),exclude)
    if not np.array_equal(effective,region):raise ValueError("Eligible ROI differs; use the same crop and exclusion mask")
    path=folder/"review"/"labels.tif"
    out=deepcopy(case);out["cells"]=str(path);out.pop("cells_channel",None)
    out["cell_reuse"]={"schema":1,"source_folder":str(folder),"baseline_sha256":review["baseline_sha256"],"confirmation_sha256":_hash(folder/"review"/"confirmation.json"),"labels_sha256":_hash(path),"signals":signals,"alignment_confirmed":True}
    return out

def verify(case,assay,settings):
    if "cell_reuse" not in case:return None
    d=case["cell_reuse"]
    if d.get("schema")!=1 or d.get("alignment_confirmed") is not True:raise ValueError("Invalid IBA1 reuse record")
    expected=attach(case,assay,settings,d["source_folder"],confirmed=True)
    if expected["cell_reuse"]!=d or expected["cells"]!=case.get("cells") or case.get("cells_channel") is not None:raise ValueError("IBA1 reuse provenance changed")
    return deepcopy(d)
