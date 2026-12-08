import json
import numpy as np
import tifffile
from openpyxl import load_workbook
from bioimage_quant.assay_runner import run_job

def test_stop_between_fields_retains_completed_results(tmp_path):
    cases=[]
    for i in range(3):
        a=np.zeros((32,32),np.uint16);a[4:12,4:12]=500+i
        p=tmp_path/f"{i}.tif";tifffile.imwrite(p,a)
        cases.append({"group":"G","replicate":"R","field":str(i),"image":str(p)})
    job={"schema":1,"assay":"bodipy","settings":{"threshold":100,"min_area":3},"cases":cases}
    stop=[False]
    def progress(i,n):
        if i==1:stop[0]=True
    out=tmp_path/"partial"
    records,failures=run_job(job,out,progress,cancelled=lambda:stop[0])
    assert len(records)==1 and len(failures)==2
    assert all(f["error"]=="Cancelled before field started" for f in failures)
    assert (out/"case_00001"/"manifest.json").exists() and not (out/"case_00002").exists()
    log=json.loads((out/"batch_log.json").read_text())
    assert log["status"]=="cancelled_partial" and log["cancelled_fields"]==2
    wb=load_workbook(out/"results.xlsx",read_only=True)
    row=list(wb["Replicates"].values)[1]
    assert row[2:5]==(3,1,False) and all(v is None for v in row[5:])
    wb.close()
    r,f=run_job(job,tmp_path/"complete")
    assert len(r)==3 and not f and r[0]["metrics"]==records[0]["metrics"]
