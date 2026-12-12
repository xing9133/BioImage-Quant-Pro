import json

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


def test_result_review_uses_sign_in_with_chatgpt_and_sanitized_payload(tmp_path, monkeypatch):
    preview = tmp_path / "overlay.png"
    Image.new("RGB", (32, 24), (20, 40, 60)).save(preview)
    seen = {}
    monkeypatch.setattr(codex_result_review.siwc_chatgpt, "active_account", lambda: {"client_id": "connected"})

    def fake_request(prompt, images, timeout):
        seen["prompt"] = prompt
        seen["images"] = images
        assert len(images) == 1 and images[0].startswith(b"\x89PNG")
        assert "private-group" not in seen["prompt"]
        assert "private-file-path" not in seen["prompt"]
        return json.dumps(_answer())

    monkeypatch.setattr(codex_result_review.siwc_chatgpt, "request_review", fake_request)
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


def test_result_review_requires_connected_chatgpt_account(tmp_path, monkeypatch):
    monkeypatch.setattr(codex_result_review.siwc_chatgpt, "active_account", lambda: None)
    with pytest.raises(ValueError, match="ChatGPT"):
        codex_result_review.review("if", [{"metrics": {}, "warnings": [], "overlay": tmp_path / "unused.png"}], consent=True)


def test_result_review_requires_consent(tmp_path):
    with pytest.raises(ValueError, match="consent"):
        codex_result_review.review("if", [{"metrics": {}, "warnings": [], "overlay": tmp_path / "unused.png"}])


def test_result_review_rejects_bad_field_reference():
    answer = _answer()
    answer["findings"][0]["field"] = 2
    with pytest.raises(ValueError, match="finding"):
        codex_result_review._validated_report(answer, 1)
