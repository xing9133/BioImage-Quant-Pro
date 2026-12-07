import os
import pytest
from bioimage_quant.modern_ui import defaults,flatten,put,parse_value,NAMES

def test_form_defaults():
    for assay in NAMES:
        d=defaults(assay);out={}
        for path,v in flatten(d):
            raw=v if isinstance(v,bool) else "" if v is None else ", ".join(map(str,v)) if isinstance(v,list) else str(v)
            put(out,path,parse_value(raw,v,path))
        assert out==d

@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_modern_start(tmp_path):
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from PIL import Image
    import numpy as np
    root=tk.Tk()
    try:
        app=Workbench(root);root.update_idletasks();root.update()
        assert len(app.nav_buttons)==33
        p=tmp_path/"demo.png";Image.fromarray(np.full((80,80,3),235,np.uint8)).save(p)
        app.cases=[{"group":"G1","replicate":"R1","field":"1","image":str(p)}];app.refresh();root.update()
        assert app.config()["cases"][0]["image"]==str(p)
        assert app.preview_image is not None
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_preview_workflow(tmp_path):
    import time
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from bioimage_quant.demo_tasks import create_demo
    root=tk.Tk()
    try:
        app=Workbench(root);app.apply_job(create_demo(tmp_path/"demo","transwell"))
        root.update_idletasks();root.update()
        app.preview()
        deadline=time.monotonic()+30
        while app.busy and time.monotonic()<deadline:
            root.update();time.sleep(.02)
        assert not app.busy and app.preview_dir is not None
        assert app.view.get()=="双图对照" and app.preview_image is not None
        app.view.set("结果摘要");app.show_view()
        assert "object_count" in app.summary_text and "\n" in app.summary_text
        app.fields[("parameters","threshold")][0].set(".25")
        assert app.preview_dir is None
        app.home();root.update()
        assert any(isinstance(w,tk.Toplevel) for w in root.winfo_children())
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_sample_review_and_dashboard_windows(tmp_path):
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from bioimage_quant.demo_tasks import create_demo
    from bioimage_quant.assay_runner import run_job
    root=tk.Tk()
    try:
        app=Workbench(root);job=create_demo(tmp_path/"demo","transwell")
        app.apply_job(job);root.update()
        app.add();root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
        assert win.title()=="样本与通道管理";win.destroy()
        app.set_roi();root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
        assert win.title()=="分析区域 ROI";win.destroy()
        out=tmp_path/"result";run_job(job,out);app.bind_results(out);root.update()
        app.review();root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
        assert "人工复核" in win.title();win.destroy()
        app.dashboard();root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
        assert win.title()=="定量结果预览";win.destroy()
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_compact_window_and_help():
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from bioimage_quant.help_center import open_help
    root=tk.Tk()
    try:
        app=Workbench(root);root.geometry("1240x650");root.update_idletasks();root.update()
        assert app.canvas.winfo_width()>180 and app.canvas.winfo_height()>120
        assert app.tree.winfo_height()>60
        open_help(root);root.update()
        assert any(isinstance(w,tk.Toplevel) and "中文帮助" in w.title() for w in root.winfo_children())
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_adaptive_lab_window():
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    root=tk.Tk()
    try:
        app=Workbench(root);root.update();app.adaptive_lab();root.update()
        assert any(isinstance(w,tk.Toplevel) and "算法实验室" in w.title() for w in root.winfo_children())
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_source_studio_window():
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from bioimage_quant.source_studio_ui import open_source_studio
    root=tk.Tk()
    try:
        app=Workbench(root);root.update();open_source_studio(root,app.config());root.update()
        assert any(isinstance(w,tk.Toplevel) and "Algorithm Studio" in w.title() for w in root.winfo_children())
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_reviewed_iba1_reuse_gui(tmp_path,monkeypatch):
    import tkinter as tk
    from tkinter import ttk
    import numpy as np
    import tifffile
    from bioimage_quant.assay_runner import run_job
    from bioimage_quant.assay_review import save_correction
    from bioimage_quant import sample_manager as sm
    a=np.zeros((32,32),np.uint16);a[8:16,8:16]=500
    p=tmp_path/"iba1.tif";q=tmp_path/"lipid.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,a)
    case={"group":"G","replicate":"M1","field":"F1","specimen_type":"tissue_section","anatomical_region":"CA1","section_id":"S1","image":str(p)}
    s={"threshold":100,"min_area":3,"soma_radius":2}
    r,f=run_job({"schema":1,"assay":"microglia","settings":s,"cases":[case]},tmp_path/"source");assert not f
    folder=tmp_path/"source"/"case_00001"
    save_correction(folder,{"labels":tifffile.imread(folder/"labels.tif")},"reviewer")
    monkeypatch.setattr(sm.filedialog,"askdirectory",lambda **kw:str(folder))
    monkeypatch.setattr(sm.messagebox,"askyesno",lambda *a,**kw:True)
    monkeypatch.setattr(sm.messagebox,"showerror",lambda *a,**kw:pytest.fail(str(a)))
    root=tk.Tk();applied=[]
    def walk(w):
        yield w
        for x in w.winfo_children():yield from walk(x)
    try:
        sm.open_manager(root,"bodipy",{"threshold":100,"min_area":3},[{**case,"image":str(q)}],lambda *a:None,applied.extend)
        root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
        tree=next(w for w in walk(win) if isinstance(w,ttk.Treeview));tree.selection_set("0")
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")=="复用已审核IBA1标签").invoke()
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")=="应用样本表").invoke()
        assert applied[0]["cells"]==str(folder/"review"/"labels.tif")
        assert applied[0]["cell_reuse"]["alignment_confirmed"]
    finally:root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_microglia_candidate_mode_gui():
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    root=tk.Tk()
    try:
        app=Workbench(root)
        app.apply_job({"schema":1,"assay":"microglia","settings":defaults("microglia"),"cases":[]})
        root.update()
        var=app.fields[("soma_mode",)][0]
        assert var.get()=="fixed"
        var.set("distance_peaks");root.update()
        assert app.config()["settings"]["soma_mode"]=="distance_peaks"
        var.set("adaptive_peaks");root.update()
        assert app.config()["settings"]["soma_mode"]=="adaptive_peaks"
    finally:
        app.tmp.cleanup();root.destroy()
