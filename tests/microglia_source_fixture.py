"""Synthetic IBA1 cells: bright somata, weak processes."""
import numpy as np
import tifffile

SOURCE="""import numpy as np
from scipy import ndimage as ndi

def segment(rgb, eligible):
    assert rgb.ndim==2 and rgb.dtype==np.uint16
    return ndi.label((rgb>=10000)&eligible,structure=np.ones((3,3),bool))[0]
"""

def make_microglia_job(root):
    cases=[];lines=["group,replicate,field,partition,mask,soma_mask"]
    for i,partition in enumerate(("calibration","test")):
        cells=np.zeros((96,96),np.int32);somas=cells.copy()
        for ident,(y,x) in enumerate(((25,23+i*3),(67,68)),1):
            cells[y-2:y+3,x-2:x+3]=ident
            somas[y-2:y+3,x-2:x+3]=ident
            cells[y,x-12:x+13]=ident
            cells[y-12:y+13,x]=ident
        signal=np.zeros(cells.shape,np.uint16);signal[cells>0]=11000;signal[somas>0]=20000
        p=root/f"iba{i}.tif";q=root/f"cell{i}.tif";s=root/f"soma{i}.tif"
        for path,a in ((p,signal),(q,cells),(s,somas)):tifffile.imwrite(path,a)
        cases.append({"group":"SYNTHETIC","replicate":f"r{i}","field":"1","image":str(p)})
        lines.append(f"SYNTHETIC,r{i},1,{partition},{q.name},{s.name}")
    csv=root/"split.csv";csv.write_text("\n".join(lines),encoding="utf-8")
    return {"schema":1,"assay":"microglia","settings":{"threshold":15000,"soma_radius":1,"min_area":5,"seed_distance":12,"sholl_step_px":3,"sholl_max_px":15,"pixel_size_um":.5},"cases":cases},csv
