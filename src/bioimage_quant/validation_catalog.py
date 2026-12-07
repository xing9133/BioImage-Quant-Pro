"""Read-only validation provenance: inspect reports, not certify their claims."""
import json
from pathlib import Path
from .workspace import digest

REPORTS={"source_evaluation.json":"source_holdout","evaluation.json":"recipe_holdout",
         "pair_evaluation.json":"paired_holdout","validation.json":"scalar_reference",
         "comparison.json":"comparison","iteration_report.json":"calibration",
         "bbbc019_report.json":"public_benchmark","campaign_report.json":"validation_campaign","channel_evaluation.json":"channel_reference","multi_assay_public_audit.json":"public_source_audit"}
def inspect_run(folder):
    folder=Path(folder)
    rows=[]
    for name,kind in REPORTS.items():
        p=folder/name
        if not p.is_file() or p.is_symlink():continue
        if p.stat().st_size>32*1024*1024:raise ValueError("Report too large")
        raw=p.read_bytes();d=json.loads(raw)
        row={"kind":kind,"path":str(p.resolve()),"sha256":digest(raw),
             "status":d.get("status","descriptive"),"assay":d.get("assay"),
             "reference_csv_sha256":d.get("reference_csv_sha256"),
             "software_version":d.get("software_version"),"scope":"unverified_local_report"}
        if kind=="source_holdout":
            row["baseline"]=d["baseline"]["metrics"];row["candidate"]=d["candidate"]["metrics"]
            row["source_sha256"]=d.get("source_sha256");row["lock_sha256"]=d.get("lock_sha256")
            lock=folder/"source_lock.json";src=folder/"candidate.py"
            row["local_hash_links_match"]=lock.is_file() and src.is_file() and digest(lock.read_bytes())==d.get("lock_sha256") and digest(src.read_bytes())==d.get("source_sha256")
        elif kind=="paired_holdout":row["aggregate"]=d.get("aggregate");row["joint_acceptance"]=d.get("joint_acceptance")
        elif kind=="scalar_reference":row["replicate_agreement"]=d.get("replicate_agreement");row["valid_fields"]=d.get("valid_fields");row["expected_fields"]=d.get("expected_fields")
        elif kind=="comparison":row["matched_fields"]=len(d.get("rows",[]));row["failed_fields"]=len(d.get("failures",[]))
        elif kind=="public_benchmark":row["datasets"]=[{k:v for k,v in s.items() if k in ("dataset","evaluated","expected_pairs","mean_dice","median_dice","sha256","error")} for s in d.get("datasets",[])]
        elif kind=="channel_reference":row["aggregate"]=d.get("aggregate");row["evaluated_fields"]=len(d.get("fields",[]));row["failed_fields"]=len(d.get("failures",[]))
        elif kind=="public_source_audit":
            row["scope"]="execution_or_external_algorithm_only"
            row["real_images_computed"]=d.get("real_images_computed");row["independent_reference_fields"]=d.get("independent_reference_fields")
            row["datasets"]=[{k:v for k,v in s.items() if k in ("id","evidence_kind","computed","independent_reference_fields","error","source")} for s in d.get("datasets",[])]
        elif kind=="validation_campaign":
            row["real_fields_evaluated"]=d.get("real_fields_evaluated");row["synthetic_fields_evaluated"]=d.get("synthetic_fields_evaluated");row["datasets"]=d.get("datasets")
        elif kind=="calibration":row["remote_calls"]=d.get("remote_calls");row["scope"]="calibration_only"
        rows.append(row)
    return {"schema":1,"reports":rows,"limitations":"Report hashes are snapshots, not signatures. Linked files may be absent; independent data and scientific validity require review. No automatic promotion."}
