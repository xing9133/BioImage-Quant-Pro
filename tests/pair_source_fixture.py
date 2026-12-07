"""Synthetic separate source trials and a new dual-channel field."""
import numpy as np
import tifffile
from neuro_source_fixture import make_neuro_job,PUNCTA_SOURCE
from bioimage_quant.source_studio import create_workspace,calibrate_source,test_source
from bioimage_quant.source_registry import register_source
from bioimage_quant.pair_sources import export_pair_job

def make_pair_sources(root,image_id,predict=None):
    paths=[]
    for ch in ("a","b"):
        p=root/ch;p.mkdir()
        job,csv=make_neuro_job(p,"puncta")
        create_workspace(p/"candidate",PUNCTA_SOURCE,assay="puncta")
        kw={} if predict is None else {"predict":predict}
        calibrate_source(job,csv,p/"candidate",p/"trial",image_id,**kw)
        test_source(p/"trial",**kw)
        paths.append(register_source(p/"trial",p/"registry",ch,"CI",True))
    a=np.zeros((64,64),np.uint16);b=a.copy();la=a.copy();lb=a.copy()
    a[33:37,8:12]=20000;la[33:37,8:12]=1
    a[45:49,40:44]=11000;la[45:49,40:44]=2
    b[33:37,10:14]=20000;lb[33:37,10:14]=1
    b[45:49,44:48]=11000;lb[45:49,44:48]=2
    for n,m in (("image_a",a),("image_b",b),("ref_a",la),("ref_b",lb)):
        tifffile.imwrite(root/(n+".tif"),m)
    c={"group":"SYNTHETIC","replicate":"new_pair","field":"1","image":str(root/"image_a.tif"),"signal":str(root/"image_b.tif")}
    job={"schema":1,"assay":"puncta_pair","settings":{"threshold_a":16000,"threshold_b":16000,"min_area":3,"pixel_size_um":.2,"max_distance_px":5,"min_overlap_fraction":.5},"cases":[c]}
    pair=export_pair_job(job,*paths,root/"pair.json")
    csv=root/"pair_test.csv";csv.write_text("group,replicate,field,partition,mask_a,mask_b\nSYNTHETIC,new_pair,1,test,ref_a.tif,ref_b.tif")
    return pair,csv
