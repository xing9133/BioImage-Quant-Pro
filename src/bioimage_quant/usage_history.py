"""Session-local usage records: no prompt, image, source, key or endpoint stored."""
from datetime import datetime,timezone
import time,threading
from copy import deepcopy
from .workspace import write_json

def usage_counts(value):
    value=value if isinstance(value,dict) else {}
    result={}
    for k in ("prompt_tokens","completion_tokens","total_tokens"):
        v=value.get(k)
        result[k]=v if type(v) is int and v>=0 else None
    return result

class UsageHistory:
    def __init__(self):
        self._rows=[];self._lock=threading.Lock()
    def call(self,provider,model,fn,problem,*,reports_usage=False,**kw):
        counts=usage_counts(None);start=time.monotonic();status="failed"
        def received(v):
            counts.update(usage_counts(v))
        try:
            if reports_usage:kw["usage_callback"]=received
            result=fn(problem,**kw);status="success";return result
        finally:
            row={"utc":datetime.now(timezone.utc).isoformat(),"provider":provider,"model":model if provider!="codex" else None,
                 "status":status,"duration_seconds":round(time.monotonic()-start,3),"image_count":len(kw.get("images",())),
                 "revision":kw.get("previous") is not None,**counts}
            with self._lock:self._rows.append(row)
    def snapshot(self):
        with self._lock:rows=deepcopy(self._rows)
        known=[r["total_tokens"] for r in rows if r["total_tokens"] is not None]
        return {"schema":1,"scope":"current_studio_session","attempts":len(rows),"successful":sum(r["status"]=="success" for r in rows),
                "known_total_tokens":sum(known) if known else None,"unknown_usage_calls":len(rows)-len(known),"rows":rows,
                "limitations":"Reported API usage only; missing/failed/Codex usage may still be billable. Not a cost or account-wide ledger."}
    def export(self,path):
        from pathlib import Path
        write_json(Path(path),self.snapshot())
