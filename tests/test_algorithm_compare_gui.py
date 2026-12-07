import os,time
import pytest

@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires graphical display")
def test_comparison_gui_runs_matched_fields(tmp_path,monkeypatch):
    import copy
    import numpy as np
    import tifffile
    import tkinter as tk
    from tkinter import ttk
    from bioimage_quant import algorithm_compare_ui as ui
    from bioimage_quant.modern_ui import setup_style
    image=np.zeros((48,48),np.uint16);image[8:12,8:12]=1000;image[24:28,24:28]=400
    p=tmp_path/"image.tif";tifffile.imwrite(p,image)
    a={"schema":1,"assay":"bodipy","settings":{"threshold":500,"min_area":3},"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]}
    b=copy.deepcopy(a);b["settings"]["threshold"]=300
    monkeypatch.setattr(ui.messagebox,"askyesno",lambda *a,**k:False)
    monkeypatch.setattr(ui.filedialog,"askdirectory",lambda *a,**k:str(tmp_path))
    root=tk.Tk();setup_style(root)
    def walk(w):
        yield w
        for child in w.winfo_children():yield from walk(child)
    try:
        win=ui.open_comparison(root,a,b);root.update()
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")=="开始比较").invoke()
        field=next(w for w in walk(win) if isinstance(w,ttk.Combobox))
        deadline=time.monotonic()+15
        while not field.get() and time.monotonic()<deadline:
            root.update();time.sleep(.03)
        assert field.get()
        canvases=[w for w in walk(win) if isinstance(w,tk.Canvas)]
        assert len(canvases)==3 and all(c.find_all() for c in canvases)
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")=="放大").invoke()
        root.update()
        assert all(c.find_all() for c in canvases)
        assert len(list(tmp_path.glob("algorithm_compare_*/comparison.json")))==1
    finally:root.destroy()
