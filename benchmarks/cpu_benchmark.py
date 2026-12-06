"""Synthetic CPU performance benchmark, one image at a time; not biological validation."""
import json
import time
import platform
import tracemalloc
import numpy as np
from bioimage_quant.core import Parameters,TranswellColor
from bioimage_quant.segmentation import ENGINES
from bioimage_quant.quality import evaluate

def fixture(size):
    y,x=np.ogrid[:size,:size]
    labels=np.zeros((size,size),np.int32)
    i=0
    for cy in range(20,size-20,56):
        for cx in range(20,size-20,56):
            i+=1
            sl=(slice(cy-14,cy+15),slice(cx-14,cx+15))
            labels[sl][(y[sl[0]]-cy)**2+(x[:,sl[1]]-cx)**2<=14**2]=i
    image=np.full((size,size,3),235,np.uint8);image[labels>0]=[145,30,155]
    return image,labels

def main():
    rows=[]
    for size in (256,512,1024):
        image,ref=fixture(size)
        for engine in ENGINES:
            for split in (False,True):
                params=Parameters(engine=engine,watershed=split,min_area=10,seed_distance=10)
                tracemalloc.start()
                t=time.perf_counter()
                r=TranswellColor().analyze(image,params)
                elapsed=time.perf_counter()-t
                _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
                rows.append({"size":size,"engine":engine,"watershed":split,"seconds":round(elapsed,4),"python_traced_peak_mib":round(peak/1048576,2),"quality":evaluate(ref,r.labels)})
    print(json.dumps({"platform":platform.platform(),"note":"Python traced allocations are not total process RSS; synthetic separated disks, not biological validation","results":rows},indent=2))
if __name__=="__main__":main()
