"""Optional native Codex CLI account bridge. User-installed official CLI only.
Read-only advisory mode is not a hardened security boundary. No source editing.
"""
import json,os,shutil,subprocess,tempfile
from pathlib import Path
from .adaptive import ALLOWED,parse_proposals
from .ai_advisor import prompt_for,preview_bytes

def executable():
    names=("codex.exe","codex.ps1") if os.name=="nt" else ("codex",)
    for name in names:
        exe=shutil.which(name)
        if not exe and os.name=="nt":
            exe=next((str(Path(directory)/name) for directory in os.environ.get("PATH","").split(os.pathsep)
                      if directory and (Path(directory)/name).is_file()),None)
        if exe:return str(Path(exe).resolve())
    raise ValueError("Install the official Codex CLI and run `codex login` in a terminal before requesting ChatGPT review.")

def command_prefix():
    exe=executable()
    if os.name=="nt" and exe.casefold().endswith(".ps1"):
        shell=shutil.which("pwsh.exe") or shutil.which("powershell.exe")
        if not shell:raise ValueError("PowerShell is required to start the installed Codex CLI shim")
        return [str(Path(shell).resolve()),"-NoLogo","-NoProfile","-NonInteractive","-ExecutionPolicy","Bypass","-File",exe]
    return [exe]

def start_chatgpt_login():
    """Open a visible interactive official Codex CLI login for the user."""
    exe=executable()
    if os.name=="nt" and exe.casefold().endswith(".ps1"):
        shell=shutil.which("pwsh.exe") or shutil.which("powershell.exe")
        if not shell:raise ValueError("PowerShell is required to start ChatGPT sign-in")
        args=[str(Path(shell).resolve()),"-NoLogo","-NoProfile","-ExecutionPolicy","Bypass","-File",exe,"login"]
    else:args=[exe,"login"]
    flags=getattr(subprocess,"CREATE_NEW_CONSOLE",0) if os.name=="nt" else 0
    return subprocess.Popen(args,env=environment(),creationflags=flags)

def environment():
    # Avoid forwarding arbitrary provider keys, CI secrets or plugin configuration.
    keep={"PATH","HOME","USERPROFILE","APPDATA","LOCALAPPDATA","SYSTEMROOT","WINDIR","TEMP","TMP","TMPDIR","LANG","LC_ALL","CODEX_HOME","XDG_CONFIG_HOME","XDG_DATA_HOME","XDG_RUNTIME_DIR","DBUS_SESSION_BUS_ADDRESS"}
    return {k:v for k,v in os.environ.items() if k.upper() in keep}

def status():
    try:
        r=subprocess.run(command_prefix()+["login","status"],env=environment(),stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,encoding="utf-8",errors="replace",timeout=15,check=False)
    except subprocess.TimeoutExpired:raise ValueError("Codex status timed out") from None
    s=(r.stdout+" "+r.stderr).casefold()
    if r.returncode==0 and "logged in using chatgpt" in s:return "chatgpt"
    if r.returncode==0:return "other_auth"
    return "not_logged_in"

def schema():
    types={k:{"type":"integer"} for k in ALLOWED}
    for k in ("threshold","local_offset"):types[k]={"type":"number"}
    types["engine"]={"type":"string","enum":["purple","otsu","local","hsv","lab"]}
    types["watershed"]={"type":"boolean"}
    return {"type":"object","properties":{"candidates":{"type":"array","items":{"type":"object","properties":{"parameters":{"type":"object","properties":types,"required":sorted(types),"additionalProperties":False},"reason":{"type":"string"}},"required":["parameters","reason"],"additionalProperties":False}}},"required":["candidates"],"additionalProperties":False}

def advise(base,problem,images=(),consent=False):
    if consent is not True:raise ValueError("Explicit external transmission consent required")
    if len(images)>2:raise ValueError("At most two calibration previews")
    if status()!="chatgpt":raise ValueError("ChatGPT-authenticated Codex CLI required; run codex login. Login status is not proof of usable inference quota.")
    prefix=command_prefix()
    with tempfile.TemporaryDirectory(prefix="bioimage-codex-advice-") as tmp:
        root=Path(tmp);sch=root/"schema.json";out=root/"answer.json"
        sch.write_text(json.dumps(schema()),encoding="utf-8")
        args=prefix+["exec","--ignore-user-config","--ephemeral","--sandbox","read-only","--skip-git-repo-check","--color","never","--output-schema",str(sch),"--output-last-message",str(out)]
        for i,path in enumerate(images):
            p=root/f"preview_{i}.png";p.write_bytes(preview_bytes(path));args.extend(["--image",str(p)])
        args.append("-")
        from dataclasses import asdict
        from .core import Parameters
        prompt=prompt_for(asdict(Parameters(**base)),problem)+"\nReturn all allowed parameter keys in each candidate, retaining existing values where unchanged. Do not run tools, inspect host files or modify code."
        try:
            r=subprocess.run(args,input=prompt,encoding="utf-8",cwd=root,env=environment(),stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,timeout=180,check=False)
        except subprocess.TimeoutExpired:raise ValueError("Codex request timed out") from None
        if r.returncode!=0 or not out.is_file():raise ValueError("Codex request failed; check login, allowance, CLI version and local sandbox support")
        if out.stat().st_size>24000:raise ValueError("Codex proposal too large")
        recipes=parse_proposals(out.read_text(encoding="utf-8"),base)
        return {"candidates":[{"parameters":{k:v for k,v in r["parameters"].items() if k in ALLOWED},"reason":r["reason"]} for r in recipes]}
