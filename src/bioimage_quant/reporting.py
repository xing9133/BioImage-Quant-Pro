"""Write local result bundles, sequential batch runs and replicate-aware Excel."""
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path
import csv
import json
import shutil
import tempfile
from statistics import mean
import numpy as np
import tifffile
from PIL import Image
from openpyxl import Workbook
from . import __version__
from .core import TranswellColor
from .workspace import Review, digest, mask_hash, now, write_json

def export_review(review, destination):
    destination=Path(destination)
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True,exist_ok=True)
    if digest(Path(review.sample.path).read_bytes())!=review.source_sha256:
        raise ValueError("Source changed after analysis; reopen image")
    objects,metrics=review.measure()
    _,initial=review.measure(True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        folder=Path(tmp)/"bundle"
        folder.mkdir()
        tifffile.imwrite(folder/"labels_original.tif",review.labels(True))
        tifffile.imwrite(folder/"labels_final.tif",review.labels())
        tifffile.imwrite(folder/"roi.tif",review.region.astype(np.uint8))
        Image.fromarray(review.overlay()).save(folder/"overlay.png")
        fields=["label","area_px2"]+(["area_um2"] if review.params.pixel_size_um is not None else [])
        with (folder/"objects.csv").open("w",newline="",encoding="utf-8") as f:
            writer=csv.DictWriter(f,fieldnames=fields)
            writer.writeheader()
            writer.writerows(objects)
        write_json(folder/"edit_log.json",review.audit)
        record={
            "schema":1,"software_version":__version__,"algorithm":review.algorithm,"effective_parameters":review.effective_parameters,"label_mode":"instances" if review.instance_mode else "binary",
            "assay":"transwell","device":"cpu","utc":now(),"sample":asdict(review.sample),
            "source_sha256":review.source_sha256,"shape_yxc":list(review.image.shape),
            "dtype":str(review.image.dtype),"roi_xyxy_exclusive":list(review.roi),
            "parameters":asdict(review.params),"reviewed":review.reviewed,
            "initial_metrics":initial,"metrics":metrics,
            "original_mask_sha256":review.state_hash(True),"final_mask_sha256":review.state_hash(),
            "dependencies":{p:version(p) for p in ("numpy","scipy","Pillow","tifffile","openpyxl","scikit-image","opencv-python-headless")},
            "warnings":["Connected foreground regions are not validated individual cells.","Area fraction denominator is ROI area.","Manual edits are not subjected to automatic minimum-area filtering."],
            "outputs":{p.name:digest(p.read_bytes()) for p in sorted(folder.iterdir())}
        }
        write_json(folder/"manifest.json",record)
        # Reserve the destination without replacing an existing run.
        destination.mkdir(exist_ok=False)
        try:
            for p in folder.iterdir():
                shutil.move(str(p),destination/p.name)
        except Exception:
            shutil.rmtree(destination)
            raise
    return record

def _table(sheet,headers,rows):
    sheet.append(headers)
    for row in rows:
        sheet.append(row)
        # Research labels and paths are literal data, never Excel formulas.
        for cell in sheet[sheet.max_row]:
            if isinstance(cell.value,str):
                cell.data_type="s"
    sheet.freeze_panes="A2"
    sheet.auto_filter.ref=sheet.dimensions
    for col in sheet.columns:
        width=min(60,max(12,max(len(str(c.value or "")) for c in col)+2))
        sheet.column_dimensions[col[0].column_letter].width=width

def write_workbook(path,records,failures,expected_samples):
    path=Path(path)
    if path.exists():
        raise FileExistsError(path)
    keys=["component_count","positive_area_px2","positive_area_percent","positive_area_um2","roi_area_px2"]
    wb=Workbook()
    ws=wb.active
    ws.title="Fields"
    _table(ws,["group","replicate","field","source","reviewed","source_sha256","roi","parameters","algorithm","effective_parameters"]+keys,
           [[r["sample"][k] for k in ("group","replicate","field","path")]+[r["reviewed"],r["source_sha256"],json.dumps(r["roi_xyxy_exclusive"]),json.dumps(r["parameters"]),r["algorithm"],json.dumps(r.get("effective_parameters"))]+[r["metrics"].get(k) for k in keys] for r in records])
    expected={}
    for s in expected_samples:
        expected.setdefault((s.group,s.replicate),0)
        expected[s.group,s.replicate]+=1
    grouped={}
    for r in records:
        s=r["sample"]
        grouped.setdefault((s["group"],s["replicate"]),[]).append(r)
    rows=[]
    for (group,rep),n in sorted(expected.items()):
        subset=grouped.get((group,rep),[])
        complete=len(subset)==n
        # Mean per field, not sum and not treating fields as independent n.
        vals=[mean(r["metrics"][k] for r in subset) if complete and subset and all(r["metrics"].get(k) is not None for r in subset) else None for k in keys]
        rows.append([group,rep,n,len(subset),complete,complete and all(r["reviewed"] for r in subset)]+vals)
    _table(wb.create_sheet("Replicates"),["group","replicate","expected_fields","successful_fields","complete","all_reviewed"]+["field_mean_"+k for k in keys],rows)
    _table(wb.create_sheet("Failures"),["group","replicate","field","source","error"],[[f["sample"][k] for k in ("group","replicate","field","path")]+[f["error"]] for f in failures])
    _table(wb.create_sheet("Notes"),["item","definition"],[
        ["status","Research prototype; no biological accuracy validation."],
        ["replicate","One row per independent replicate; user must verify biological independence."],
        ["field_mean","Unweighted mean across fields; not a pooled area fraction."],
        ["incomplete","Incomplete replicate means intentionally left blank."],
        ["reviewed","Automatic batch fields are unreviewed; do not imply human verification."],
        ["count","Connected regions, not validated cell instances."],
        ["units","Physical area only if pixel calibration was supplied."]
    ])
    with path.open("xb") as f:
        wb.save(f)

def run_batch(project,params,destination,progress=None):
    destination=Path(destination)
    destination.mkdir(parents=True,exist_ok=False)
    records,failures=[],[]
    for index,sample in enumerate(project.samples,1):
        try:
            review=Review(sample,params)
            records.append(export_review(review,destination/f"field_{index:05d}"))
        except Exception as exc:
            failures.append({"sample":asdict(sample),"error":f"{type(exc).__name__}: {exc}"})
        if progress:
            progress(index,len(project.samples))
    write_workbook(destination/"results.xlsx",records,failures,project.samples)
    write_json(destination/"batch_log.json",{"utc":now(),"software_version":__version__,"parameters":asdict(params),"expected":len(project.samples),"successful":len(records),"failures":failures,"reviewed":False})
    return records,failures


def restore_review(bundle):
    """Reload a saved review only after verifying its data and current source."""
    from .workspace import Sample, read_json
    from .core import Parameters
    bundle=Path(bundle)
    record=read_json(bundle/"manifest.json")
    if record.get("schema")!=1 or record.get("assay")!="transwell" :
        raise ValueError("Incompatible result bundle")
    required={"labels_original.tif","labels_final.tif","roi.tif","overlay.png","objects.csv","edit_log.json"}
    if set(record["outputs"])!=required:
        raise ValueError("Unexpected or missing bundle files")
    for name,expected in record["outputs"].items():
        if digest((bundle/name).read_bytes())!=expected:
            raise ValueError(f"Bundle hash mismatch: {name}")
    review=Review(Sample(**record["sample"]),Parameters(**record["parameters"]),tuple(record["roi_xyxy_exclusive"]))
    if review.algorithm!=record["algorithm"]:raise ValueError("Algorithm mismatch")
    if review.source_sha256!=record["source_sha256"]:
        raise ValueError("Source image changed")
    original=tifffile.imread(bundle/"labels_original.tif")
    final=tifffile.imread(bundle/"labels_final.tif")
    roi=tifffile.imread(bundle/"roi.tif")
    if not np.array_equal(original,review.labels(True)) or not np.array_equal(roi,review.region.astype(np.uint8)):
        raise ValueError("Original segmentation or ROI cannot be reproduced")
    if final.shape!=review.mask.shape or final.dtype.kind not in "iu" or np.any(final<0):
        raise ValueError("Invalid saved labels")
    review.mask=final>0
    if review.instance_mode:review.label_state=final.astype(np.int32)
    if np.any(review.mask & ~review.region) or not np.array_equal(final,review.labels()):
        raise ValueError("Invalid final connected labels")
    if review.state_hash(True)!=record["original_mask_sha256"] or review.state_hash()!=record["final_mask_sha256"]:
        raise ValueError("Mask hash mismatch")
    review.audit=read_json(bundle/"edit_log.json")
    current=review.state_hash(True)
    for event in review.audit:
        if event["operation"]=="confirm_review":
            if event["mask_sha256"]!=current:
                raise ValueError("Invalid confirmation log")
        else:
            if event["before"]!=current:
                raise ValueError("Broken edit history")
            current=event["after"]
    if current!=review.state_hash():
        raise ValueError("Edit history does not match final mask")
    confirmed=bool(review.audit and review.audit[-1]["operation"]=="confirm_review")
    if record["reviewed"]!=confirmed:
        raise ValueError("Review flag does not match audit")
    review.reviewed=confirmed
    if review.measure()[1]!=record["metrics"] or review.measure(True)[1]!=record["initial_metrics"]:
        raise ValueError("Stored measurements do not match masks")
    return review,record

def consolidate_reviewed(project, params, bundles, destination):
    """Aggregate verified reviewed fields only; no silent duplicates or missing fields."""
    destination=Path(destination)
    if destination.exists():
        raise FileExistsError(destination)
    expected={s.path:s for s in project.samples}
    selected={}
    provenance=[]
    for bundle in bundles:
        review,record=restore_review(bundle)
        s=review.sample
        if s.path not in expected or s!=expected[s.path]:
            raise ValueError(f"Review does not belong to project: {s.path}")
        if review.params!=params:
            raise ValueError(f"Review parameter mismatch: {s.path}")
        if not review.reviewed:
            raise ValueError(f"Field not confirmed: {s.path}")
        if s.path in selected:
            raise ValueError(f"Duplicate review for: {s.path}")
        selected[s.path]=record
        provenance.append({"path":str(Path(bundle).resolve()),"manifest_sha256":digest((Path(bundle)/"manifest.json").read_bytes()),"source_sha256":review.source_sha256})
    records=[selected[s.path] for s in project.samples if s.path in selected]
    failures=[{"sample":asdict(s),"error":"Missing confirmed review"} for s in project.samples if s.path not in selected]
    destination.mkdir(parents=True,exist_ok=False)
    write_workbook(destination/"reviewed_results.xlsx",records,failures,project.samples)
    write_json(destination/"consolidation_log.json",{"utc":now(),"software_version":__version__,"parameters":asdict(params),"expected":len(project.samples),"reviewed":len(records),"missing":failures,"bundles":provenance})
    return records,failures
