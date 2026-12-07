"""Read-only local inventory of built-in algorithms and content-addressed versions.
No execution, network access, copying, deletion or automatic activation.
"""
import json,re
from pathlib import Path
from . import __version__
from .adaptive import fingerprint
from .source_studio import studio_fingerprint
from .source_registry import load_source,fixed_settings
from .recipe_registry import load_version
from .source_nuclear import SOURCE_ASSAYS
from .assay_dialog import DEFAULTS

MAX_ENTRIES=2000
MAX_BYTES=128000
ID=re.compile(r"[0-9a-f]{64}\.json")

def builtins():
    rows=[]
    for assay in sorted(DEFAULTS):
        modes=["default"]
        if assay in ("bodipy","tandem"):modes.append("local_contrast")
        elif assay in ("edu","if","if_multi","tunel"):modes.append("otsu")
        elif assay=="microglia":modes.extend(("distance_peaks","adaptive_peaks"))
        elif assay in ("scratch","scratch_pair"):modes.extend(("multiscale","gradient","entropy","robust_texture"))
        elif assay in ("transwell","colony"):modes.extend(("otsu","local","hsv","lab"))
        for mode in modes:
            rows.append({"id":"builtin:"+assay+":"+mode,"name":assay+" / "+mode,"assay":assay,
                         "kind":"builtin","status":"available","runtime":"current",
                         "version":__version__,"validation":"engineering_only_not_scientific",
                         "source_supported":assay in SOURCE_ASSAYS,"paired_sources_supported":assay in ("tandem","puncta_pair"),"path":None})
    return rows

def inventory(directories=(),job=None):
    """Scan explicit local directories only, without following symlinks or recursion.
    Invalid files stay visible as quarantined inventory records, never executable.
    """
    rows=builtins();seen=set();count=0;truncated=False;directory_errors=[]
    runtime=studio_fingerprint();recipe_runtime=fingerprint()
    for root in directories:
        root=Path(root).expanduser()
        try:
            if root.is_symlink() or not root.is_dir():raise ValueError("Directory unavailable or symlink")
            paths=sorted(root.iterdir(),key=lambda p:p.name)
        except (ValueError,OSError) as exc:
            directory_errors.append({"path":str(root),"error":str(exc)[:200]});continue
        for path in paths:
            if not ID.fullmatch(path.name) or path.is_symlink() or not path.is_file():continue
            key=str(path.resolve())
            if key in seen:continue
            seen.add(key)
            if count>=MAX_ENTRIES:truncated=True;break
            count+=1
            row={"id":path.stem,"path":key,"kind":"unknown","name":path.stem[:12],
                 "assay":None,"status":"invalid","runtime":"unknown","validation":"unverified"}
            try:
                if path.stat().st_size>MAX_BYTES:raise ValueError("Entry too large")
                entry=json.loads(path.read_text(encoding="utf-8"))
                if entry.get("status")=="user_reviewed_local_candidate":
                    entry=load_source(path,check_runtime=False)
                    current=entry["software_version"]==__version__ and entry["fingerprint"]==runtime
                    row.update(kind="source",name=entry["name"],assay=entry["assay"],
                               status=entry["status"],runtime="current" if current else "revalidation_required",
                               version=entry["software_version"],validation="local_review_only",
                               holdout_repeats=entry.get("holdout_independent_repeats"),reviewer=entry.get("reviewer"),
                               baseline=entry["holdout"]["baseline"],candidate=entry["holdout"]["candidate"],
                               source_sha256=entry["source_sha256"],image_id=entry["image_id"])
                    if job is not None:
                        row["job_compatible"]=current and job["assay"]==entry["assay"] and fixed_settings(job["settings"],entry["assay"])==entry["fixed_settings"]
                elif entry.get("status")=="candidate_review_required":
                    entry=load_version(path)
                    current=entry["software_version"]==__version__ and entry["code_fingerprint"]==recipe_runtime
                    row.update(kind="recipe",name=entry["assay"]+" / "+path.stem[:12],assay=entry["assay"],
                               status=entry["status"],runtime="current" if current else "revalidation_required",
                               version=entry["software_version"],validation="review_required",
                               baseline=entry["test_baseline"],candidate=entry["test_candidate"],
                               objective=entry["objective"])
                    if job is not None:row["job_compatible"]=False if not current or job["assay"]!=entry["assay"] else None # recipe snapshots lack full validation settings
                else:raise ValueError("Unknown version schema/status")
            except (OSError,ValueError,TypeError,KeyError,AttributeError,SyntaxError,OverflowError,RecursionError) as exc:
                row.update(status="invalid",runtime="unknown",validation="unverified",error=type(exc).__name__+": "+str(exc)[:200])
            rows.append(row)
        if truncated:break
    return {"schema":1,"software_version":__version__,"rows":rows,"truncated":truncated,"directory_errors":directory_errors,
            "limitations":"Content hashes detect changes, not authenticity. Runtime compatibility is not scientific validation. No source execution or automatic activation."}
