import json
import pytest
from bioimage_quant import source_advisor as a
from bioimage_quant.source_studio import EXAMPLE

def test_source_advisor_mock(monkeypatch):
    from types import SimpleNamespace
    from pathlib import Path
    monkeypatch.setattr(a.codex_bridge,"status",lambda:"chatgpt")
    monkeypatch.setattr(a.codex_bridge,"executable",lambda:"codex")
    def run(args,**kw):
        assert args[args.index("--sandbox")+1]=="read-only"
        assert "segment(rgb, eligible)" in kw["input"]
        Path(args[args.index("--output-last-message")+1]).write_text(json.dumps({"source":EXAMPLE,"reason":"mock only"}))
        return SimpleNamespace(returncode=0)
    monkeypatch.setattr(a.subprocess,"run",run)
    assert a.suggest_source("weak stain",consent=True)["source"]==EXAMPLE
    with pytest.raises(ValueError):a.suggest_source("weak stain")
    with pytest.raises(ValueError):a.parse_source_answer(json.dumps({"source":"print(1)","reason":"invalid"}))


def test_revision_prompt(monkeypatch):
    from pathlib import Path
    from types import SimpleNamespace
    from bioimage_quant.source_loop import summary
    monkeypatch.setattr(a.codex_bridge,"status",lambda:"chatgpt")
    monkeypatch.setattr(a.codex_bridge,"executable",lambda:"codex")
    score={"metrics":{"dice":.5,"object_f1":.4,"absolute_count_error":3},"fields":[{"replicate":"PRIVATE","fn":3}],"independent_repeats":1}
    feedback={"baseline":summary(score),"best":summary(score),"last_failure":None}
    def run(args,**kw):
        assert "PRIVATE" not in kw["input"]
        assert "Calibration diagnostics" in kw["input"] and kw["timeout"]==23
        Path(args[args.index("--output-last-message")+1]).write_text(json.dumps({"source":EXAMPLE,"reason":"mock"}))
        return SimpleNamespace(returncode=0)
    monkeypatch.setattr(a.subprocess,"run",run)
    assert a.suggest_source("weak stain",consent=True,previous=EXAMPLE,feedback=feedback,timeout=23)["source"]==EXAMPLE


def test_api_source_mock(monkeypatch):
    import io,urllib.request
    calls=[]
    class Opener:
        def open(self,req,timeout):
            calls.append((req.full_url,json.loads(req.data),timeout))
            return io.BytesIO(json.dumps({"choices":[{"message":{"content":json.dumps({"source":EXAMPLE,"reason":"mock"})}}]}).encode())
    monkeypatch.setattr(urllib.request,"build_opener",lambda *args:Opener())
    assert a.api_source("deepseek","deepseek-flash","secret","weak stain",consent=True,timeout=240)["source"]==EXAMPLE
    assert calls[0][0]=="https://api.deepseek.com/chat/completions" and calls[0][2]==240
    assert "secret" not in json.dumps(calls)


def test_compatible_endpoint():
    assert a.compatible_endpoint("https://api.example.org/v1/")=="https://api.example.org/v1/chat/completions"
    for url in ("http://api.example.org/v1","https://user:secret@example.org/v1","https://example.org/v1?key=secret","https://example.org/v1#x"):
        with pytest.raises(ValueError):a.compatible_endpoint(url)
