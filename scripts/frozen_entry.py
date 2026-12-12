"""Windows portable package entry point and smoke check."""
import sys,json,tempfile,traceback
from pathlib import Path

def smoke(report):
    try:
        import tkinter as tk
        import numpy as np
        from PIL import Image
        import tifffile
        from bioimage_quant.modern_ui import Workbench
        from bioimage_quant.assay_runner import run_job
        from bioimage_quant import __version__
        from bioimage_quant.adaptive import fingerprint
        from bioimage_quant import codex_result_review
        from bioimage_quant.source_studio import studio_fingerprint
        assert codex_result_review.SCHEMA["required"]
        assert fingerprint()["source"] and studio_fingerprint()["studio"]
        root=tk.Tk();app=Workbench(root);root.update_idletasks();root.update()
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/"demo.png";a=np.full((40,40,3),235,np.uint8);a[5:10,5:10]=[145,30,155];Image.fromarray(a).save(p)
            config={"schema":1,"assay":"transwell","settings":{"parameters":{"min_area":5}},"cases":[{"group":"demo","replicate":"r","field":"1","image":str(p)}]}
            records,failures=run_job(config,Path(t)/"out")
            assert not failures and records[0]["metrics"]["object_count"]==1
            # Exercise the same RGBA -> selected RGB planes -> nuclear/cell role
            # path used when a user maps a merged fluorescence TIFF.
            yy,xx=np.ogrid[:64,:64]
            signal=np.full((64,64),35,np.uint8)
            dapi=np.zeros((64,64),np.uint8)
            cell=np.zeros((64,64),np.uint8)
            for cy,cx in ((20,20),(44,44)):
                dapi[(yy-cy)**2+(xx-cx)**2<=4**2]=230
                cell[(yy-cy)**2+(xx-cx)**2<=12**2]=210
                signal[(yy-cy)**2+(xx-cx)**2<=12**2]=80
                signal[(yy-cy)**2+(xx-cx)**2<=4**2]=190
            rgba=np.empty((64,64,4),np.uint8)
            rgba[...,0]=signal;rgba[...,1]=cell;rgba[...,2]=dapi;rgba[...,3]=255
            merged=Path(t)/"merged-rgba.tif"
            tifffile.imwrite(merged,rgba,photometric="rgb",extrasamples="unassalpha")
            nc_config={"schema":1,"assay":"nc_auto",
                "settings":{"nuclear_threshold":100,"cell_threshold":100,"background":0,"min_area":5,"seed_distance":5,"nuclear_smoothing_sigma":0,"marker_smoothing_sigma":0,"cytoplasm_inner_distance":0,"cytoplasm_outer_distance":20,"min_cytoplasmic_area":1},
                "cases":[{"group":"demo","replicate":"r","field":"rgba","image":str(merged),"image_channel":0,
                          "cell_marker":str(merged),"cell_marker_channel":1,
                          "nuclei":str(merged),"nuclei_channel":2}]}
            nc_records,nc_failures=run_job(nc_config,Path(t)/"rgba-out")
            assert not nc_failures and nc_records[0]["metrics"]["candidate_nucleus_count"]==2 and nc_records[0]["metrics"]["valid_nc_ratio_count"]==2
        app.close()
        Path(report).write_text(json.dumps({"status":"pass","version":__version__,"gui":True,"cpu_analysis":True,"rgba_nc_auto":True,"algorithm_fingerprints":True,"chatgpt_result_review_bridge":True}),encoding="utf-8")
    except Exception:
        Path(report).write_text(json.dumps({"status":"fail","traceback":traceback.format_exc()}),encoding="utf-8")
        raise SystemExit(1)
if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--self-test":smoke(sys.argv[2])
    else:
        from bioimage_quant.modern_ui import main
        main()
