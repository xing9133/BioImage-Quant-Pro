"""Capture actual running workbench using Linux Xvfb or Windows desktop."""
import sys
from pathlib import Path
import tkinter as tk
import numpy as np
from PIL import Image,ImageGrab
from bioimage_quant.modern_ui import Workbench
import tempfile
root=tk.Tk();app=Workbench(root)
with tempfile.TemporaryDirectory() as temp:
    # Synthetic preview, explicitly labelled in filename and UI.
    a=np.full((360,520,3),235,np.uint8);y,x=np.ogrid[:360,:520]
    for cy in range(22,345,32):
        for cx in range(24,503,34):
            a[(x-cx)**2+(y-cy)**2<=36]=[145,30,155]
    p=Path(temp)/"SYNTHETIC_demo.png";Image.fromarray(a).save(p)
    app.cases=[{"group":"Demo","replicate":"R1","field":"1","image":str(p)}];app.refresh()
    root.update_idletasks();root.update();app.show_view();root.update()
    root.after(600,root.quit);root.mainloop()
    x0,y0=root.winfo_rootx(),root.winfo_rooty()
    ImageGrab.grab(bbox=(x0,y0,x0+root.winfo_width(),y0+root.winfo_height())).save(sys.argv[1] if len(sys.argv)>1 else "modern-workbench.png")
app.close()
