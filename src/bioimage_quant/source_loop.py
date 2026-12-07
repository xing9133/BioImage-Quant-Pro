"""Bounded opt-in candidate-source iteration. Calibration only, never host execution."""
import math,time
from pathlib import Path
from copy import deepcopy
from .adaptive import read_split,evaluate_recipe
from .source_studio import MAX_FIELDS,IMAGE_ID,inspect_source,create_workspace,score_source,docker_predict,lock_candidate
from .workspace import digest,write_json

from .source_mito import TOPOLOGY_METRICS
from .source_histology import HISTO_METRICS,IOD_METRICS
from .source_microglia import MICRO_METRICS
from .source_neuro import PUNCTA_METRICS
METRICS=("dice","object_f1","absolute_count_error")
ERRORS=("fn","fp","pixel_false_negative","pixel_false_positive","reference_without_substantial_overlap","prediction_without_substantial_overlap","split_reference_candidates","merge_prediction_candidates")
FAILURES=("candidate_execution_failed","duplicate_source","invalid_proposal")

def summary(score):
    return {"metrics":{k:float(score["metrics"][k]) for k in (*METRICS,*TOPOLOGY_METRICS,*HISTO_METRICS,*IOD_METRICS,*MICRO_METRICS,*PUNCTA_METRICS) if k in score["metrics"]},
            "error_totals":{k:sum(int(r.get(k,0)) for r in score["fields"]) for k in ERRORS},
            "field_count":len(score["fields"]),"independent_repeats":int(score["independent_repeats"])}

def validate_feedback(d):
    if not isinstance(d,dict) or set(d)!={"baseline","best","last_failure"}:raise ValueError("Unexpected feedback schema")
    for k in ("baseline","best"):
        x=d[k]
        if x is None and k=="best":continue
        if not isinstance(x,dict) or set(x)!={"metrics","error_totals","field_count","independent_repeats"}:raise ValueError("Invalid aggregate feedback")
        if set(x["metrics"]) not in (set(METRICS),set((*METRICS,*TOPOLOGY_METRICS)),set((*METRICS,*HISTO_METRICS)),set((*METRICS,*HISTO_METRICS,*IOD_METRICS)),set((*METRICS,*MICRO_METRICS)),set((*METRICS,*PUNCTA_METRICS))) or set(x["error_totals"])!=set(ERRORS):raise ValueError("Unexpected metric")
        for m,v in x["metrics"].items():
            if type(v) not in (float,int) or not math.isfinite(v) or v<0 or (m in ("dice","object_f1","cldice","tissue_dice","instance_cldice","instance_soma_dice") and v>1):raise ValueError("Invalid metric")
        for v in (*x["error_totals"].values(),x["field_count"],x["independent_repeats"]):
            if type(v) is not int or v<0:raise ValueError("Invalid count")
    if d["last_failure"] not in (None,*FAILURES):raise ValueError("Invalid failure category")
    return d

def rank(score):
    m=score["metrics"]
    base=(m["object_f1"],m["dice"],-m["absolute_count_error"])
    if "instance_cldice" in m:return (m["instance_cldice"],m["instance_soma_dice"],*base,*[-m[k] for k in MICRO_METRICS[2:]])
    if "tissue_dice" in m:return (m["dice"],-m["absolute_positive_fraction_error_pp"],-m["absolute_positive_area_error_px2"],-m.get("absolute_dab_iod_error_od_px2",0))
    if "cldice" in m:return (m["cldice"],*[-m[k] for k in TOPOLOGY_METRICS[1:]],*base)
    if PUNCTA_METRICS[0] in m:return (*base,*[-m[k] for k in PUNCTA_METRICS])
    return base

def nondegrading(score,baseline):
    m,b=score["metrics"],baseline["metrics"]
    if set(m)!=set(b):return False
    if "tissue_dice" in m:
        # Connected stain regions are not cells; object F1/count are descriptive only.
        return m["dice"]>=b["dice"] and m["tissue_dice"]==b["tissue_dice"] and m["absolute_tissue_area_error_px2"]==b["absolute_tissue_area_error_px2"] and all(m[k]<=b[k] for k in ("absolute_positive_fraction_error_pp","absolute_positive_area_error_px2",*([IOD_METRICS[0]] if IOD_METRICS[0] in b else [])))
    return all(m[k]>=b[k] if k in ("dice","object_f1","cldice","instance_cldice","instance_soma_dice") else m[k]<=b[k] for k in b)

def run_loop(job,reference_csv,source,output,image_id,problem="",rounds=3,target_f1=.90,
             target_dice=.90,budget_seconds=600,consent=False,revise=None,predict=None,
             progress=None,cancel=None,request_timeout=180,early_stop=True,visual_consent=False,revise_visual=None):
    """Initial source plus user-selected number of revisions. Deadline checked between steps.
    Only aggregate calibration feedback sent, no automatic image transfer.
    """
    if consent is not True:raise ValueError("Explicit consent to remote revision and isolated execution required")
    if type(rounds) is not int or rounds<1:raise ValueError("Candidate count must be a positive integer")
    if budget_seconds is not None and (type(budget_seconds) is not int or budget_seconds<30):raise ValueError("Budget must be at least 30 seconds or None")
    if type(request_timeout) is not int or not 1<=request_timeout<=1800:raise ValueError("Request timeout must be 1–1800 seconds")
    if type(visual_consent) is not bool or (visual_consent and revise_visual is None):raise ValueError("Visual feedback requires explicit opt-in and visual advisor")
    if type(early_stop) is not bool:raise ValueError("early_stop must be boolean")
    if any(type(v) not in (int,float) or not math.isfinite(v) or not 0<v<=1 for v in (target_f1,target_dice)):raise ValueError("Invalid target")
    if not isinstance(problem,str) or len(problem)>2500:raise ValueError("Invalid problem")
    if not isinstance(image_id,str) or not IMAGE_ID.fullmatch(image_id):raise ValueError("Immutable image ID required")
    inspect_source(source);job=deepcopy(job)
    if len(job["cases"])>MAX_FIELDS:raise ValueError("Too many fields")
    split=read_split(job,reference_csv)
    if len(split["calibration"])>12:raise ValueError("Automatic iteration limited to 12 calibration fields")
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    start=time.monotonic();deadline=None if budget_seconds is None else start+budget_seconds
    def remaining():return max(request_timeout,45) if deadline is None else int(deadline-time.monotonic())
    def stopped():return (cancel is not None and cancel.is_set()) or remaining()<1
    def bounded_predict(s,a,r,i):
        if stopped():raise TimeoutError("Trial stopped")
        if predict is not None:return predict(s,a,r,i)
        return docker_predict(s,a,r,i,timeout=min(45,max(1,remaining())))
    if revise is None:
        from .source_advisor import suggest_source
        def revise(s,feedback,timeout):
            return suggest_source(problem,consent=True,previous=s,feedback=feedback,timeout=timeout,assay=job["assay"])
    baseline=evaluate_recipe(job,split["calibration"],job["settings"].get("parameters",{}))
    bs=summary(baseline);best=None;eligible=None;history=[];seen=set();failure=None;calls=0
    reason="Initial user-reviewed candidate";stop_reason="round_limit";current=source
    for number in range(1,rounds+1):
        if stopped():stop_reason="cancelled_or_budget";break
        if progress is not None:progress(f"候选 {number}/{rounds}：校准计算")
        if number>1:
            feedback=validate_feedback({"baseline":bs,"best":summary(best["score"]) if best else None,"last_failure":failure})
            calls+=1
            try:
                t=min(request_timeout,max(1,remaining()))
                if visual_consent and best is not None:
                    from .visual_feedback import calibration_panel
                    panel=calibration_panel(split["calibration"],best["score"],best["diagnostics"],out/f"revision_{number:02d}_calibration.png")
                    answer=revise_visual(best["source"],feedback,t,(str(panel),))
                else:answer=revise(best["source"] if best else current,feedback,t)
                if not isinstance(answer,dict) or set(answer)!={"source","reason"} or not isinstance(answer["reason"],str) or len(answer["reason"])>2000:raise ValueError("Invalid answer")
                inspect_source(answer["source"]);current=answer["source"];reason=answer["reason"]
            except Exception:
                failure="invalid_proposal";history.append({"round":number,"status":failure})
                write_json(out/f"round_{number:02d}_result.json",history[-1]);continue
        if stopped():stop_reason="cancelled_or_budget";break
        sha=digest(current.encode("utf-8"))
        if sha in seen:
            failure="duplicate_source";history.append({"round":number,"status":failure,"source_sha256":sha})
            write_json(out/f"round_{number:02d}_result.json",history[-1]);continue
        seen.add(sha)
        folder=out/f"round_{number:02d}";create_workspace(folder,current,reason,job["assay"])
        try:score=score_source(job,split["calibration"],current,image_id,bounded_predict,folder/"diagnostics")
        except Exception:
            failure="candidate_execution_failed";history.append({"round":number,"status":failure,"source_sha256":sha})
            write_json(out/f"round_{number:02d}_result.json",history[-1])
            if stopped():stop_reason="cancelled_or_budget";break
            continue
        failure=None;m=score["metrics"];entry={"source":current,"score":score,"round":number,"diagnostics":folder/"diagnostics"}
        if best is None or rank(score)>rank(best["score"]):best=entry
        if nondegrading(score,baseline) and rank(score)>rank(baseline):
            if eligible is None or rank(score)>rank(eligible["score"]):eligible=entry
        history.append({"round":number,"status":"scored","source_sha256":sha,"metrics":m,"nondegrading":nondegrading(score,baseline)})
        write_json(out/f"round_{number:02d}_result.json",history[-1])
        if early_stop and eligible and eligible["score"]["metrics"].get("tissue_dice",eligible["score"]["metrics"]["object_f1"])>=target_f1 and eligible["score"]["metrics"]["dice"]>=target_dice and eligible["score"]["metrics"].get("cldice",1.)>=target_dice and eligible["score"]["metrics"].get("instance_cldice",1.)>=target_dice and eligible["score"]["metrics"].get("instance_soma_dice",1.)>=target_dice:
            stop_reason="calibration_targets_met";break
    report={"status":"locked_not_tested" if eligible else "baseline_retained","stop_reason":stop_reason,"remote_calls":calls,"requested_rounds":rounds,"budget_seconds":budget_seconds,"request_timeout":request_timeout,"early_stop":early_stop,"visual_feedback_enabled":visual_consent,"elapsed_seconds":time.monotonic()-start,"targets":{"object_f1":target_f1,"dice":target_dice},"baseline":baseline,"candidate":eligible["score"] if eligible else None,"selected_round":eligible["round"] if eligible else None,"history":history,"limitations":"Calibration only. Targets are not publication criteria. Budget checked between steps; I/O and cleanup can overrun. No automatic production activation. Baseline retained if no non-degrading improvement. A completed candidate can remain available after cancellation."}
    if job["assay"] in ("mitochondria","neurite"):report["targets"]["cldice"]=target_dice
    if job["assay"]=="microglia":report["targets"].update(instance_cldice=target_dice,instance_soma_dice=target_dice)
    if job["assay"] in ("ihc","masson","sirius_red"):report["targets"]["tissue_dice"]=report["targets"].pop("object_f1")
    if eligible:lock_candidate(out,job,split,eligible["source"],image_id,baseline,eligible["score"])
    write_json(out/"iteration_report.json",report)
    return report
