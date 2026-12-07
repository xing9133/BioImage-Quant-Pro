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
