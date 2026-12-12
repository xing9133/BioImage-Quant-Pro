import json
from pathlib import Path
from types import SimpleNamespace

import pytest
from PIL import Image

from bioimage_quant import codex_result_review


def _answer():
    return {
        "summary": "The overlay needs manual inspection.",
        "findings": [{
            "field": 1,
            "severity": "warning",
            "issue": "Some boundaries appear fragmented.",
            "evidence": "The overlay shows short disconnected contours.",
            "manual_check": "Compare several contours with the source image.",
        }],
        "cross_field_notes": [],
        "limitations": ["An overlay cannot establish biological accuracy."],
    }


def test_result_review_uses_chatgpt_login_and_sanitized_payload(tmp_path, monkeypatch):
    preview = tmp_path / "overlay.png"
    Image.new("RGB", (32, 24), (20, 40, 60)).save(preview)
    seen = {}
    monkeypatch.setattr(codex_result_review.codex_bridge, "status", lambda: "chatgpt")
    monkeypatch.setattr(codex_result_review.codex_bridge, "executable", lambda: "codex.exe")

    def fake_run(args, **kwargs):
        seen["prompt"] = kwargs["input"]
        seen["images"] = [args[i + 1] for i, value in enumerate(args[:-1]) if value == "--image"]
        assert len(seen["images"]) == 1
        assert "private-group" not in seen["prompt"]
        assert "private-file-path" not in seen["prompt"]
        Path(args[args.index("--output-last-message") + 1]).write_text(json.dumps(_answer()), encoding="utf-8")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(codex_result_review.subprocess, "run", fake_run)
    result = codex_result_review.review("nc_auto", [{
        "metrics": {"cell_count": 20, "valid_nc_ratio_count": 12},
        "warnings": ["Inspect boundaries."],
        "method": "marker-seeded watershed",
        "overlay": preview,
        "local_id": "private-group / private-file-path",
    }], consent=True)
    assert result["findings"][0]["severity"] == "warning"
    assert '"cell_count":20' in seen["prompt"]
    assert "private-group" not in seen["prompt"]


def test_result_review_requires_consent(tmp_path):
    with pytest.raises(ValueError, match="consent"):
        codex_result_review.review("if", [{"metrics": {}, "warnings": [], "overlay": tmp_path / "unused.png"}])


def test_result_review_rejects_bad_field_reference():
    answer = _answer()
    answer["findings"][0]["field"] = 2
    with pytest.raises(ValueError, match="finding"):
        codex_result_review._validated_report(answer, 1)
