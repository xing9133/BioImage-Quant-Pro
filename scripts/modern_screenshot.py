"""Capture actual running quick-start and processed synthetic demo under Xvfb."""
import sys,time,tempfile
from pathlib import Path
import tkinter as tk
from PIL import ImageGrab
from bioimage_quant.modern_ui import Workbench
from bioimage_quant.demo_tasks import create_demo

def capture(window,path):
    window.update_idletasks();window.update()
    x,y=window.winfo_rootx(),window.winfo_rooty()
    ImageGrab.grab(bbox=(x,y,x+window.winfo_width(),y+window.winfo_height())).save(path)

root=tk.Tk();app=Workbench(root)
with tempfile.TemporaryDirectory() as temp:
    app.apply_job(create_demo(Path(temp)/"demo","transwell"))
    root.update_idletasks();root.update();app.preview()
    end=time.monotonic()+30
    while app.busy and time.monotonic()<end:
        root.update();time.sleep(.025)
    if app.busy or not app.preview_dir:raise RuntimeError("Demo preview failed")
    capture(root,sys.argv[1] if len(sys.argv)>1 else "modern-workbench.png")
    app.add();root.update()
    manager=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
    capture(manager,"sample-manager.png");manager.destroy()
    app.home();root.update()
    home=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
    capture(home,"quick-start.png");home.destroy()
app.close()
