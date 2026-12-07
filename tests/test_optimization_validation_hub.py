import json
from bioimage_quant.optimization_tasks import begin,finish,list_tasks
from bioimage_quant.validation_catalog import inspect_run
from bioimage_quant.workspace import digest,write_json

def test_task_persistence_and_usage_without_secrets(tmp_path):
    p=begin("bodipy","自动源码迭代","deepseek",{"rounds":21,"budget_seconds":None,"key":"secret","prompt":"private"},tmp_path)
    assert list_tasks(tmp_path)[0]["status"]=="unfinished_or_interrupted"
    finish(p,{"status":"locked_not_tested","remote_calls":2,"source":"secret"},usage={"attempts":2,"known_total_tokens":None,"unknown_usage_calls":2,"rows":[{"key":"secret"}]})
    row=list_tasks(tmp_path)[0]
    assert row["completion"]["result_status"]=="locked_not_tested"
    assert row["budget"]["rounds"]==21 and row["budget"]["budget_seconds"] is None
    assert row["completion"]["usage"]["known_total_tokens"] is None
    assert "secret" not in json.dumps(row) and "private" not in json.dumps(row)
    q=begin("bodipy","源码独立测试",root=tmp_path);finish(q,failed=True)
    assert {r["status"] for r in list_tasks(tmp_path)}=={"completed","failed"}

def test_validation_report_hash_links_and_no_certification(tmp_path):
    lock=tmp_path/"source_lock.json";lock.write_text("{}",encoding="utf-8")
    src=tmp_path/"candidate.py";src.write_text("pass",encoding="utf-8")
    write_json(tmp_path/"source_evaluation.json",{"status":"review_required","baseline":{"metrics":{"dice":.7}},"candidate":{"metrics":{"dice":.8}},"lock_sha256":digest(lock.read_bytes()),"source_sha256":digest(src.read_bytes())})
    row=inspect_run(tmp_path)["reports"][0]
    assert row["local_hash_links_match"] is True
    assert row["scope"]=="unverified_local_report"
    src.write_text("changed",encoding="utf-8")
    assert inspect_run(tmp_path)["reports"][0]["local_hash_links_match"] is False

def test_public_report_and_calibration_are_separate(tmp_path):
    write_json(tmp_path/"iteration_report.json",{"status":"locked_not_tested","remote_calls":3})
    write_json(tmp_path/"bbbc019_report.json",{"datasets":[{"dataset":"SN15","evaluated":54,"expected_pairs":54,"mean_dice":.7,"rows":[{}]}]})
    rows={r["kind"]:r for r in inspect_run(tmp_path)["reports"]}
    assert rows["calibration"]["scope"]=="calibration_only"
    assert rows["public_benchmark"]["datasets"][0]["evaluated"]==54
    assert "rows" not in rows["public_benchmark"]["datasets"][0]
