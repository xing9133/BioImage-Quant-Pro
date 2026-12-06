import argparse, csv, hashlib, io, json
from pathlib import Path
from importlib.metadata import version
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
import tifffile
from .core import ASSAYS, Parameters
from . import __version__

def run(source,output,params,assay='transwell'):
    source,output = Path(source),Path(output)
    raw = source.read_bytes()
    with Image.open(io.BytesIO(raw)) as im:
        if getattr(im,'n_frames',1)!=1 or im.mode!='RGB':
            raise ValueError('only single-frame RGB images supported; no implicit projection or conversion')
        image=np.asarray(im).copy()
    result=ASSAYS[assay].analyze(image,params)
    output.mkdir(parents=True,exist_ok=False)
    tifffile.imwrite(output/'labels.tif',result.labels)
    mask=result.labels>0
    overlay=image.copy()
    overlay[mask & ~ndi.binary_erosion(mask)]=[0,255,0]
    Image.fromarray(overlay).save(output/'overlay.png')
    fields=['label','area_px2']+(['area_um2'] if params.pixel_size_um is not None else [])
    with (output/'objects.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=fields)
        writer.writeheader(); writer.writerows(result.objects)
    manifest={'schema_version':1,'software_version':__version__,'assay':assay,'algorithm':result.algorithm,'parameters':result.parameters,'source_name':source.name,'source_sha256':hashlib.sha256(raw).hexdigest(),'shape_yxc':list(image.shape),'dtype':str(image.dtype),'dependencies':{p:version(p) for p in ('numpy','scipy','Pillow','tifffile')},'metrics':result.metrics,'warnings':result.warnings,'outputs':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(output.iterdir())}}
    (output/'manifest.json').write_text(json.dumps(manifest,indent=2,allow_nan=False),encoding='utf-8')
    return manifest

def main():
    p=argparse.ArgumentParser(description='Research-only 2D quantification prototype')
    p.add_argument('image',type=Path); p.add_argument('--output',type=Path,required=True)
    p.add_argument('--assay',choices=ASSAYS,default='transwell'); p.add_argument('--threshold',type=float,default=.15)
    p.add_argument('--min-area',type=int,default=20); p.add_argument('--pixel-size-um',type=float)
    a=p.parse_args()
    try: result=run(a.image,a.output,Parameters(a.threshold,a.min_area,a.pixel_size_um),a.assay)
    except (OSError,ValueError) as exc: p.error(str(exc))
    print(json.dumps(result['metrics'],indent=2))
if __name__=='__main__': main()
