import numpy as np
import tifffile
from openpyxl import load_workbook
from bioimage_quant.assay_runner import native,run_job

def test_numpy_metrics_are_numeric_in_workbook(tmp_path):
    assert type(native(np.float64(.5))) is float
    a=np.zeros((20,20),np.uint16);a[2:7,2:7]=1000
    p=tmp_path/"a.tif";tifffile.imwrite(p,a)
    cfg={"schema":1,"assay":"if","settings":{"nuclear_threshold":500,"positive_threshold":500,"watershed":False},"cases":[{"group":"g","replicate":"r","field":"1","image":str(p),"signal":str(p)}]}
    out=tmp_path/"out";r,f=run_job(cfg,out);assert not f
    w=load_workbook(out/"results.xlsx")
    rows=list(w["Fields"].values)
    i=rows[0].index("signal_positive_area_percent")
    assert rows[1][i]==6.25
