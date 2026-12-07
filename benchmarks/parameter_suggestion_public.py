"""Retrospective real-image checks of initial parameter suggestions.
Same already viewed public example images; author algorithm masks only.
No tuning, no independent accuracy claim.
"""
import json,tempfile
from pathlib import Path
import numpy as np
from multi_assay_public_audit import tree,blob,plane
from bioimage_quant.parameter_suggest import recommend
from bioimage_quant.modern_ui import defaults
from bioimage_quant.lipid import lipid_fluorescence
from bioimage_quant.organelle import organelles

EXAMPLES=[
    ("bodipy","maxBombrun/lipidDroplets","Data/P01_F09_BODIPY.tif","Results/ProposedMethod_LDMask.tif",lipid_fluorescence),
    ("mitochondria","LMCF-IMG/Morphology_Yeast_Mitochondria","alpha_WT_control_pro_02.tif","alpha_WT_control_SEG_02.tif",organelles)
]
def main():
    rows=[]
    for assay,repo,p,q,fn in EXAMPLES:
        row={"assay":assay,"source":"https://github.com/"+repo,"image":p,"reference":q,"reference_kind":"published external algorithm mask"}
        try:
            branch,sha,items=tree(repo);paths={x["path"]:x for x in items}
            raw=blob(repo,branch,paths[p]);a=plane(raw,p);ref=plane(blob(repo,branch,paths[q]),q)
            if a.shape!=ref.shape or not set(np.unique(ref)).issubset({0,1,255}):raise ValueError("Reference is not aligned binary mask")
            ref=ref>0
            with tempfile.TemporaryDirectory() as tmp:
                path=Path(tmp)/"calibration.tif";path.write_bytes(raw)
                settings=defaults(assay)
                job={"schema":1,"assay":assay,"settings":settings,"cases":[{"group":"blind","replicate":"example","field":"1","image":str(path)}]}
                rec=recommend(job);row["suggestion"]=rec["suggestions"]
                for name,s in (("baseline",settings),("recommended",rec["settings"])):
                    res=fn(a,**s);mask=res.labels>0
                    n,m,i=int(mask.sum()),int(ref.sum()),int((mask&ref).sum())
                    row[name]={"threshold":s["threshold"],"foreground_px2":n,"reference_px2":m,"dice_external":2*i/(n+m) if n+m else None}
                    del res,mask
            row["status"]="computed"
        except Exception as e:row.update(status="failed",error=type(e).__name__+": "+str(e))
        rows.append(row)
    result={"status":"retrospective_external_algorithm_comparison","datasets":rows,"computed":sum(r["status"]=="computed" for r in rows),"independent_reference_fields":0,"limitations":"No blind human reference. mtGFP yeast not mammalian MitoTracker. Otsu may miss dim objects or oversegment; not proof of optimality."}
    Path("parameter_suggestion_public.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps(result,indent=2))
    if result["computed"]!=2:raise SystemExit(2)
if __name__=="__main__":main()
