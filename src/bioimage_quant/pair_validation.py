"""Reference-derived pair identity validation from two independently annotated instance masks."""
import argparse,csv,json
from pathlib import Path
from statistics import mean
import numpy as np
from .neuro_extra import puncta_pair
from .source_studio import validate_labels
from .source_microglia import matches
from .error_analysis import diagnose
from .assay_runner import load_plane
from .cell_assays import _region
from .workspace import digest,write_json
from .pair_sources import predict_pair,resolve_sources

def relation_scores(ref,pred):
    ra,rb=ref.labels,ref.extra["channel_b_labels"]
    pa,pb=pred.labels,pred.extra["channel_b_labels"]
    ma,_,_=diagnose(ra,pa);mb,_,_=diagnose(rb,pb)
    a_map={j:i for i,j in matches(ra,pa)}
    b_map={j:i for i,j in matches(rb,pb)}
    truth={(r["label_a"],r["label_b"]) for r in ref.extra["pairs"]}
    predicted={(r["label_a"],r["label_b"]) for r in pred.extra["pairs"]}
    tp=sum((a_map.get(i),b_map.get(j)) in truth for i,j in predicted)
    def f1(t,n,m):return 2*t/(n+m) if n+m else 1.
    out={"a_dice":ma["dice"],"b_dice":mb["dice"],"a_object_f1":ma["object_f1"],"b_object_f1":mb["object_f1"],
         "pair_tp":tp,"pair_fp":len(predicted)-tp,"pair_fn":len(truth)-tp,"pair_f1":f1(tp,len(truth),len(predicted)),
         "absolute_pair_count_error":abs(len(truth)-len(predicted))}
    for ch,refrows,predrows,mapping in (("a",ref.objects,pred.objects,a_map),("b",ref.extra["channel_b_objects"],pred.extra["channel_b_objects"],b_map)):
        # Instance identity, not merely correct overlap-positive count.
        rt={r["label"] for r in refrows if r["overlapping"]};pt={r["label"] for r in predrows if r["overlapping"]}
        t=sum(mapping.get(j) in rt for j in pt)
        out[ch+"_overlap_membership_f1"]=f1(t,len(rt),len(pt))
        for metric in ("overlapping_percent","paired_percent"):
            k=ch+"_"+metric if metric=="overlapping_percent" else "paired_"+ch+"_percent"
            x,y=ref.metrics[k],pred.metrics[k]
            out["absolute_"+k+"_error_pp"]=abs(x-y) if x is not None and y is not None else None
    out["absolute_overlap_area_error_px2"]=abs(ref.metrics["overlap_area_px2"]-pred.metrics["overlap_area_px2"])
    return out

def validate_job(job,reference_csv,output,allow_custom_source=False,predict=None):
    if job.get("schema")!=1 or job.get("assay") not in ("puncta_pair","tandem"):raise ValueError("Require paired puncta or tandem job")
    assay=job["assay"]
    if assay=="tandem":
        from .tandem import tandem
        from .tandem_validation import tandem_class_scores
        def analyze(a,b,cfg,roi,exclude,la=None,lb=None):
            return tandem(a,b,**cfg,roi=roi,exclude=exclude,corrected_labels=la,corrected_green_labels=lb)
        def scores(ref,pred):return tandem_class_scores(ref,pred)["metrics"]
    else:
        def analyze(a,b,cfg,roi,exclude,la=None,lb=None):
            return puncta_pair(a,b,**cfg,roi=roi,exclude=exclude,labels_a=la,labels_b=lb)
        scores=relation_scores
    settings=job["settings"];custom=settings.get("pair_sources") is not None
    if custom:
        if not allow_custom_source:raise ValueError("Explicit custom-source authorization required")
        resolve_sources(settings,assay)
    cfg={k:v for k,v in settings.items() if k not in ("pair_sources","roi")}
    if set(cfg)&{"labels_a","labels_b","corrected_labels","corrected_green_labels","exclude","source_plugin","cell_labels"}:raise ValueError("Invalid inline labels or settings")
    source=Path(reference_csv);raw=source.read_bytes()
    def key(c):return tuple(c[k] for k in ("group","replicate","field"))
    refs={}
    import io
    for r in csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))):
        k=key(r)
        if k in refs or r.get("partition")!="test" or not r.get("mask_a") or not r.get("mask_b"):raise ValueError("Require unique independently annotated test rows, mask_a and mask_b")
        refs[k]=[(source.parent/Path(r[q])).resolve() for q in ("mask_a","mask_b")]
    cases=job["cases"]
    if not cases or len(cases)>100 or len(refs)!=len(cases) or len({key(c) for c in cases})!=len(cases) or set(refs)!={key(c) for c in cases}:raise ValueError("Reference must exactly match 1–100 test fields")
    # Freeze hashes for both source channels and both reference masks; never use these images to tune.
    hashes={};seen=set();reps={}
    for c in cases:
        k=key(c);unit=c["replicate"]
        if unit in reps and reps[unit]!=c["group"]:raise ValueError("Repeat crosses groups")
        reps[unit]=c["group"]
        if assay=="tandem" and (c.get("labels_a") or c.get("labels_b")):raise ValueError("Tandem validation uses registered sources or built-in baseline, not prediction label files")
        if assay=="tandem" and c.get("green_labels"):raise ValueError("Remove external green labels for independent tandem validation")
        if custom and (c.get("labels_a") or c.get("labels_b")):raise ValueError("Registered source and supplied labels cannot be mixed")
        for q in ("labels_a","labels_b"):
            if c.get(q) and Path(c[q]).resolve() in refs[k]:raise ValueError("Prediction label path must not be a reference label path")
        paths=[Path(c[q]) for q in ("image","signal")]+refs[k]
        paths += [Path(c[q]) for q in ("exclude","labels_a","labels_b") if c.get(q)]
        h=[digest(p.read_bytes()) for p in paths]
        for ch in (0,1):
            ident=(h[ch],c.get(("image","signal")[ch]+"_channel"))
            if ident in seen:raise ValueError("Duplicate source channel in test fields")
            seen.add(ident)
        hashes[k]=(paths,h)
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    write_json(out/"test_started.json",{"reference_csv_sha256":digest(raw),"status":"attempted"})
    write_json(out/"job.json",job)
    rows=[]
    for c in cases:
        k=key(c);paths,h=hashes[k]
        def read(q):
            a,sha=load_plane(c[q],c.get(q+"_channel"))
            if sha!=h[paths.index(Path(c[q]))]:raise ValueError("Input changed")
            return a
        a,b=read("image"),read("signal")
        exclude=read("exclude")>0 if c.get("exclude") else None
        roi=c.get("roi",settings.get("roi"));region,_=_region(a.shape,roi,exclude)
        masks=[]
        for j,p in enumerate(refs[k],2):
            m,sha=load_plane(p)
            if sha!=h[j]:raise ValueError("Reference changed")
            masks.append(validate_labels(m,region))
        # Reference labels are not filtered by the candidate minimum area.
        reference=analyze(a,b,{**cfg,"min_area":1},roi,exclude,*masks)
        baseline=analyze(a,b,cfg,roi,exclude)
        if custom:la,lb,_=predict_pair(settings,a,b,region,predict,assay=assay)
        else:la=read("labels_a") if c.get("labels_a") else None;lb=read("labels_b") if c.get("labels_b") else None
        candidate=analyze(a,b,cfg,roi,exclude,la,lb)
        row={"group":k[0],"replicate":k[1],"field":k[2],"baseline":scores(reference,baseline),"candidate":scores(reference,candidate),"input_sha256":h}
        if assay=="tandem":
            row["confusion"]={mode:tandem_class_scores(reference,result)["confusion"] for mode,result in (("baseline",baseline),("candidate",candidate))}
        rows.append(row)
    aggregates={}
    for mode in ("baseline","candidate"):
        agg={}
        for metric in rows[0][mode]:
            by={}
            for r in rows:
                v=r[mode][metric]
                if v is not None:by.setdefault(r["replicate"],[]).append(v)
            agg[metric]={"mean":mean(mean(v) for v in by.values()) if by else None,"valid_repeats":len(by)}
        aggregates[mode]=agg
    report={"status":"review_required","assay":assay,"reference_csv_sha256":digest(raw),"fields":rows,"aggregate":aggregates,"independent_repeats":len(reps),
            "limitations":"Reference classes/relations derived from independent instance masks under locked overlap rules. No proof of flux or biological contacts. User responsible for previously unseen test data; repeated runs elsewhere cannot be prevented. No automatic tuning/promotion."}
    if assay=="tandem":
        from .tandem_validation import joint_acceptance
        report["joint_acceptance"]=joint_acceptance(rows)
    write_json(out/"pair_evaluation.json",report);return report

def main():
    p=argparse.ArgumentParser();p.add_argument("job");p.add_argument("reference_csv");p.add_argument("--output",required=True);p.add_argument("--allow-custom-source",action="store_true")
    a=p.parse_args();validate_job(json.loads(Path(a.job).read_text(encoding="utf-8")),a.reference_csv,a.output,a.allow_custom_source)
