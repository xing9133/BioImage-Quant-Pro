"""Local durable task journal, no prompts, secrets, images or source text."""
import json,uuid
from pathlib import Path
from .workspace import write_json,now
from .adaptive import canonical
from .workspace import digest

def journal_root():
    return Path.home()/".bioimage-quant"/"optimization-tasks"

def begin(assay,operation,provider=None,options=None,root=None):
    root=journal_root() if root is None else Path(root)
    if provider not in (None,"codex","openai","deepseek","compatible"):raise ValueError("Unknown provider")
    folder=root/uuid.uuid4().hex;folder.mkdir(parents=True,exist_ok=False)
    allowed=("rounds","budget_seconds","request_timeout","target_f1","target_dice","early_stop")
    opts={k:options[k] for k in allowed if options and k in options}
    write_json(folder/"started.json",{"schema":1,"id":folder.name,"assay":assay,"operation":operation,"provider":provider,"budget":opts,"utc":now()})
    return folder

def finish(folder,result=None,failed=False,usage=None):
    folder=Path(folder)
    start=json.loads((folder/"started.json").read_text(encoding="utf-8"))
    status="failed" if failed else "completed"
    result=result if isinstance(result,dict) else {}
    usage=usage if isinstance(usage,dict) else {}
    record={"schema":1,"id":start["id"],"started_sha256":digest(canonical(start)),"utc":now(),"status":status,
            "result_status":result.get("status"),"remote_calls":result.get("remote_calls"),
            "usage":{k:usage.get(k) for k in ("attempts","successful","known_total_tokens","unknown_usage_calls")}}
    write_json(folder/"finished.json",record)
    return record

def list_tasks(root=None):
    root=journal_root() if root is None else Path(root)
    if not root.exists():return []
    rows=[]
    for folder in sorted(root.iterdir(),key=lambda p:p.name):
        if not folder.is_dir() or folder.is_symlink():continue
        try:
            p=folder/"started.json"
            if p.stat().st_size>16000:continue
            s=json.loads(p.read_text(encoding="utf-8"))
            if s["id"]!=folder.name or s["schema"]!=1:continue
            p=folder/"finished.json"
            f=json.loads(p.read_text(encoding="utf-8")) if p.is_file() and p.stat().st_size<=16000 else None
            if f and (f["id"]!=s["id"] or f["started_sha256"]!=digest(canonical(s))):raise ValueError("Task record changed")
            rows.append({**s,"completion":f,"status":f["status"] if f else "unfinished_or_interrupted"})
        except (OSError,ValueError,KeyError,TypeError):continue
    return sorted(rows,key=lambda r:r["utc"],reverse=True)
