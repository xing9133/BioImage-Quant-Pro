"""Actual ImageJ 1.x Otsu + EDM + Analyze Particles against BBBC039 test masks.
Retrospective comparison: previous test set scores known; no new blind validation.
"""
import io,json,zipfile,hashlib,subprocess,tempfile,sys
from pathlib import Path
from statistics import mean
import numpy as np
import tifffile
from scipy import ndimage as ndi
from bbbc039_nuclei import download,index,split_names,fixture,predict,summary
from bioimage_quant.segmentation import compact
from bioimage_quant.quality import evaluate

def main(jar):
    jar=Path(jar).resolve()
    raw={k:download(k) for k in ("images","masks","metadata")}
    rows=[]
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp);java=Path(__file__).with_name("ImageJReference.java").resolve()
        subprocess.run(["javac","-cp",str(jar),"-d",tmp,str(java)],check=True)
        import os
        cp=os.pathsep.join((str(jar),tmp))
        with zipfile.ZipFile(io.BytesIO(raw["images"])) as iz,zipfile.ZipFile(io.BytesIO(raw["masks"])) as mz,zipfile.ZipFile(io.BytesIO(raw["metadata"])) as dz:
            images=index(iz,{".tif",".tiff"});masks=index(mz,{".png"});splits=split_names(dz,set(images))
            for k in sorted(splits["test"]):
                a,ref=fixture(iz,mz,images,masks,k)
                tifffile.imwrite(p/"input.tif",a)
                result=subprocess.run(["java","-Djava.awt.headless=true","-cp",cp,"ImageJReference",str(p/"input.tif"),str(p/"mask.tif")],check=True,capture_output=True,text=True,timeout=60)
                _,version,threshold,count,area=next(x for x in result.stdout.splitlines() if x.startswith("RESULT,")).split(",")
                mask=tifffile.imread(p/"mask.tif")>0
                labels=compact(ndi.label(mask,structure=np.ones((3,3),bool))[0],20)
                ours,t=predict(a,.8,14)
                rows.append({"image":k,"imagej_threshold":float(threshold),"imagej_particle_count":int(count),"imagej_particle_area":float(area),"imagej_mask_count":int(labels.max()),"imagej_mask_area":int((labels>0).sum()),"imagej":evaluate(ref,labels),"bioimage":evaluate(ref,ours),"bioimage_threshold":t})
        report={"source":"BBBC039 official test split, previously evaluated","imagej_version":version,"imagej_jar_sha256":hashlib.sha256(jar.read_bytes()).hexdigest(),"archive_sha256":{k:hashlib.sha256(v).hexdigest() for k,v in raw.items()},"imagej_pipeline":"16-bit ImageJ Otsu dark, threshold >= min, EDM watershed, 8-connected mask labels >=20 px; actual ParticleAnalyzer count/area recorded separately","bioimage_pipeline":"previously locked Otsu factor .8, seed distance 14, min area 20","imagej_summary":summary([r["imagej"] for r in rows]),"bioimage_summary":summary([r["bioimage"] for r in rows]),"particle_count_agreement_fields":sum(r["imagej_particle_count"]==r["imagej_mask_count"] for r in rows),"rows":rows}
        Path("imagej-comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
        print(json.dumps({k:v for k,v in report.items() if k!="rows"},indent=2))
if __name__=="__main__":main(sys.argv[1])
