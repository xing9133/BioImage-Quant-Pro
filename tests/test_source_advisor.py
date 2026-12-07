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
