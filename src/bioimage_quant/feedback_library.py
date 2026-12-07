"""Local human-corrected labels for calibration only, never independent ground truth."""
import csv,json
from pathlib import Path
from copy import deepcopy
import numpy as np
import tifffile
from .assay_review import baseline,load_correction
from .workspace import digest,write_json,now
from .adaptive import canonical
from .assay_runner import load_rgb_local,load_plane
from .cell_assays import _region

def capture_batch(folder,library):
    folder,library=Path(folder),Path(library)
    job=json.loads((folder/"job.json").read_text(encoding="utf-8"))
    if job["assay"] not in ("transwell","colony"):raise ValueError("Feedback library v1 supports stained assays")
    prepared=[];seen=set()
    for i,c in enumerate(job["cases"],1):
        field=folder/f"case_{i:05d}"
        if not (field/"review/confirmation.json").is_file():raise ValueError("Review all planned fields first; incomplete batches cannot be captured")
        r=baseline(field);review=load_correction(field,job["assay"],c,job["settings"])
        ih=r["sources"]["image"]["sha256"]
        if ih in seen:raise ValueError("Duplicate image content in batch")
        seen.add(ih)
        mask=review["labels"]["labels"]
        valid=tifffile.imread(field/"roi.tif")>0
        # All paths and reviewer IDs are local only. Keep actual reviewed mask and eligible ROI.
        meta={"schema":1,"role":"calibration_only","assay":job["assay"],"image_sha256":ih,
              "image_path":r["sources"]["image"]["path"],"shape":list(mask.shape),
              "roi_sha256":digest(np.ascontiguousarray(valid,dtype=np.uint8).tobytes()),
              "baseline_manifest_sha256":review["baseline_sha256"],"review_audit":review["audit"],
              "case":{k:c[k] for k in ("group","replicate","field")}}
        prepared.append((meta,mask))
    library.mkdir(parents=True,exist_ok=True)
    saved=[]
    for meta,mask in prepared:
        ident=digest(canonical(meta));dest=library/ident
        if dest.exists():
            old=json.loads((dest/"record.json").read_text(encoding="utf-8"))
            if old["metadata"]!=meta or digest((dest/"labels.tif").read_bytes())!=old["mask_sha256"]:raise ValueError("Feedback entry changed")
        else:
            dest.mkdir()
            tifffile.imwrite(dest/"labels.tif",mask.astype(np.int32))
            write_json(dest/"record.json",{"metadata":meta,"mask_sha256":digest((dest/"labels.tif").read_bytes()),"captured_utc":now()})
        saved.append(dest)
    return saved

def load_index(library):
    index={}
    for p in sorted(Path(library).glob("*/record.json")):
        d=json.loads(p.read_text(encoding="utf-8"));m=d["metadata"]
        if p.parent.name!=digest(canonical(m)) or m.get("role")!="calibration_only" or digest((p.parent/"labels.tif").read_bytes())!=d["mask_sha256"]:raise ValueError("Corrupt feedback entry")
        index.setdefault(m["image_sha256"],[]).append((m,p.parent/"labels.tif"))
    return index

def export_reference(job,library,independent_csv,output):
    """Combine feedback for matching job fields with separately annotated test rows.
    No corrected image known to this library may enter the test partition.
    """
    if job["assay"] not in ("transwell","colony") or job["settings"].get("source_plugin") is not None:raise ValueError("Use baseline stained job")
    index=load_index(library);testfile=Path(independent_csv)
    def key(c):return tuple(c[k] for k in ("group","replicate","field"))
    tests={}
    with testfile.open(encoding="utf-8-sig",newline="") as fp:
        for r in csv.DictReader(fp):
            k=key(r)
            if k in tests or r.get("partition")!="test" or not r.get("mask"):raise ValueError("Independent CSV must contain unique test rows only")
            p=Path(r["mask"]);tests[k]=(p if p.is_absolute() else testfile.parent/p).resolve()
    rows=[];used=set()
    for c in job["cases"]:
        rgb,ih=load_rgb_local(c["image"]);k=key(c)
        exclude=load_plane(c["exclude"],c.get("exclude_channel"))[0]>0 if c.get("exclude") else None
        valid,_=_region(rgb.shape[:2],c.get("roi",job["settings"].get("roi")),exclude)
        if k in tests:
            if ih in index:raise ValueError("Known corrected image cannot be independent test")
            rows.append((*k,"test",str(tests[k])));used.add(k);continue
        vh=digest(np.ascontiguousarray(valid,dtype=np.uint8).tobytes())
        matches=[p for m,p in index.get(ih,[]) if m["assay"]==job["assay"] and m["roi_sha256"]==vh and m["case"]=={a:c[a] for a in ("group","replicate","field")}]
        if len(matches)!=1:raise ValueError("Missing or ambiguous reviewed calibration entry; resolve competing annotations first")
        rows.append((*k,"calibration",str(matches[0].resolve())))
    if used!=set(tests):raise ValueError("Independent CSV contains fields absent from job")
    # Validate split before writing, including repeat isolation and duplicate image/mask hashes.
    import tempfile
    from .adaptive import read_split
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/"combined.csv"
        with p.open("w",encoding="utf-8",newline="") as fp:
            w=csv.writer(fp);w.writerow(("group","replicate","field","partition","mask"));w.writerows(rows)
        read_split(job,p)
        with Path(output).open("xb") as fp:fp.write(p.read_bytes())
    return len(rows)
