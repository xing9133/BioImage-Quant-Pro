"""Collect installed Python distribution metadata/license texts for manual audit.
This inventory is intentionally not a legal clearance or exhaustive native DLL audit.
"""
import argparse,json,hashlib,re
from pathlib import Path
from importlib.metadata import distributions

def collect(destination):
    dest=Path(destination);dest.mkdir(parents=True,exist_ok=False);rows=[]
    for dist in sorted(distributions(),key=lambda d:(d.metadata.get("Name") or "").lower()):
        name=dist.metadata.get("Name") or "unknown"
        version=dist.version
        safe=re.sub(r"[^A-Za-z0-9_.-]","_",name+"-"+version)
        texts=[]
        for i,entry in enumerate(dist.files or []):
            parts=[p.lower() for p in entry.parts]
            if not any(p.endswith(".dist-info") or p.endswith(".egg-info") for p in parts):continue
            if not ("licenses" in parts or re.match(r"^(license|licence|copying|notice|copyright)([._-].*)?$",entry.name,re.I)):continue
            source=Path(dist.locate_file(entry))
            if not source.is_file():continue
            raw=source.read_bytes();folder=dest/safe;folder.mkdir(exist_ok=True)
            filename=f"{i:04d}-"+re.sub(r"[^A-Za-z0-9_.-]","_",source.name)
            (folder/filename).write_bytes(raw)
            texts.append({"file":safe+"/"+filename,"sha256":hashlib.sha256(raw).hexdigest()})
        rows.append({"name":name,"version":version,"license_expression":dist.metadata.get("License-Expression"),"license_field":dist.metadata.get("License"),"classifiers":[x for x in dist.metadata.get_all("Classifier",[]) if x.startswith("License ::")],"license_files":texts,"review_required":True})
    (dest/"inventory.json").write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding="utf-8")
    (dest/"README.txt").write_text("Installed Python distribution metadata only; includes build tools and does not prove what was frozen. Missing or ambiguous licenses and bundled native libraries, Python, Tcl/Tk and all notices require manual review before public release.\n",encoding="utf-8")
    print(f"Collected {len(rows)} distributions; manual audit required.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("destination");collect(p.parse_args().destination)
