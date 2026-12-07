import os
import pytest

@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires graphical display")
def test_hub_opens_with_local_task_and_report(tmp_path,monkeypatch):
    import tkinter as tk
    from tkinter import ttk
    from bioimage_quant import optimization_hub_ui as ui
    from bioimage_quant.optimization_tasks import begin,finish,list_tasks
    from bioimage_quant.workspace import write_json
    task=begin("bodipy","源码校准",root=tmp_path/"tasks");finish(task,{"status":"locked_not_tested"})
    monkeypatch.setattr(ui,"list_tasks",lambda:list_tasks(tmp_path/"tasks"))
    write_json(tmp_path/"campaign_report.json",{"status":"review_required","real_fields_evaluated":0,"synthetic_fields_evaluated":1,"datasets":[]})
    monkeypatch.setattr(ui.filedialog,"askdirectory",lambda **kw:str(tmp_path))
    from bioimage_quant.modern_ui import Workbench
    root=tk.Tk()
    def walk(w):
        yield w
        for child in w.winfo_children():yield from walk(child)
    try:
        app=Workbench(root);win=app.optimization_hub();root.update()
        tree=next(w for w in walk(win) if isinstance(w,ttk.Treeview))
        assert len(tree.get_children())==1
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")=="打开验证报告").invoke()
        root.update()
        assert any("synthetic_fields_evaluated" in w.get("1.0","end") for w in walk(win) if isinstance(w,tk.Text))
    finally:root.destroy()
