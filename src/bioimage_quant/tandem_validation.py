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
