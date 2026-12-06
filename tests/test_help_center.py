from bioimage_quant.help_center import TOPICS,explain_error

def test_error_help():
    assert len(TOPICS)>=8
    assert "校验" in explain_error("Source hash mismatch")
    assert "配准" in explain_error("Aligned shape required")
    assert "阈值" in explain_error("Invalid threshold")
    assert "找不到" in explain_error(FileNotFoundError("missing"))
