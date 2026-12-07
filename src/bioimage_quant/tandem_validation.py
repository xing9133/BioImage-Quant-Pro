"""Tandem reporter identity-based classification diagnostics; no biological flux inference."""
from .error_analysis import diagnose
from .source_microglia import matches

CLASSES=("red_only","double_positive","ambiguous")

def tandem_class_scores(reference,prediction):
    """Compare aligned independent reference-derived red/green instance results.

    Reference must be generated from independent red and green masks using the
    same locked overlap rule, rather than the candidate's segmentation.
    """
    rd,_,_=diagnose(reference.labels,prediction.labels)
    gd,_,_=diagnose(reference.extra["green_labels"],prediction.extra["green_labels"])
    ref={r["label"]:r["classification"] for r in reference.objects}
    pred={r["label"]:r["classification"] for r in prediction.objects}
    mapping={j:i for i,j in matches(reference.labels,prediction.labels)}
    if any(x not in CLASSES for x in (*ref.values(),*pred.values())):raise ValueError("Unexpected tandem class")
    scores={"red_dice":rd["dice"],"red_object_f1":rd["object_f1"],"green_dice":gd["dice"],"green_object_f1":gd["object_f1"]}
    confusion={a:{b:0 for b in (*CLASSES,"missed")} for a in (*CLASSES,"spurious")}
    for j,kind in pred.items():
        confusion[ref[mapping[j]] if j in mapping else "spurious"][kind]+=1
    for i,kind in ref.items():
        if i not in mapping.values():confusion[kind]["missed"]+=1
    for kind in CLASSES:
        n=sum(v==kind for v in ref.values());m=sum(v==kind for v in pred.values())
        tp=confusion[kind][kind]
        scores[kind+"_class_f1"]=2*tp/(n+m) if n+m else None
        scores["absolute_"+kind+"_count_error"]=abs(n-m)
    for k in ("red_only_fraction_classified","red_only_to_double_positive_ratio"):
        a,b=reference.metrics[k],prediction.metrics[k]
        scores["absolute_"+k+"_error"]=abs(a-b) if a is not None and b is not None else None
    return {"metrics":scores,"confusion":confusion,"limitations":"Classes derived from independent masks and fixed overlap definition; not proof of flux."}

def joint_acceptance(rows,tolerance=1e-9):
    """Conservative engineering gate, advisory only; no activation or registration."""
    if not rows:raise ValueError("At least one independent test field required")
    improved=False;issues=[];comparable=0
    for row in rows:
        baseline,candidate=row["baseline"],row["candidate"]
        if set(baseline)!=set(candidate):raise ValueError("Metric keys differ")
        for k,b in baseline.items():
            v=candidate[k]
            if b is None and v is None:continue
            if b is None or v is None:
                issues.append({"replicate":row["replicate"],"field":row["field"],"metric":k,"reason":"changed_definedness"})
                continue
            comparable+=1
            delta=(b-v) if k.startswith("absolute_") else (v-b)
            if delta < -tolerance:
                issues.append({"replicate":row["replicate"],"field":row["field"],"metric":k,"reason":"degradation"})
            if delta > tolerance:improved=True
    return {"status":"review_required_improvement" if comparable and improved and not issues else "retain_baseline",
            "comparable_field_metrics":comparable,"issues":issues,"strict_improvement":improved,
            "limitations":"Conservative per-field nondegradation gate; not a scientific validation threshold. No automatic activation."}
