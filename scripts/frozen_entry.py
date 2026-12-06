"""Windows portable package entry point and smoke check."""
import sys,json,tempfile,traceback
from pathlib import Path

def smoke(report):
    try:
        import tkinter as tk
        import numpy as np
        from PIL import Image
        from bioimage_quant.modern_ui import Workbench
        from bioimage_quant.assay_runner import run_job
        from bioimage_quant import __version__
        root=tk.Tk();app=Workbench(root);root.update_idletasks();root.update()
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/"demo.png";a=np.full((40,40,3),235,np.uint8);a[5:10,5:10]=[145,30,155];Image.fromarray(a).save(p)
            config={"schema":1,"assay":"transwell","settings":{"parameters":{"min_area":5}},"cases":[{"group":"demo","replicate":"r","field":"1","image":str(p)}]}
            records,failures=run_job(config,Path(t)/"out")
            assert not failures and records[0]["metrics"]["object_count"]==1
        app.close()
        Path(report).write_text(json.dumps({"status":"pass","version":__version__,"gui":True,"cpu_analysis":True}),encoding="utf-8")
    except Exception:
        Path(report).write_text(json.dumps({"status":"fail","traceback":traceback.format_exc()}),encoding="utf-8")
        raise SystemExit(1)
if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--self-test":smoke(sys.argv[2])
    else:
        from bioimage_quant.modern_ui import main
        main()
