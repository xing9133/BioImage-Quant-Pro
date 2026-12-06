import argparse, csv, hashlib, io, json
from pathlib import Path
from importlib.metadata import version
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
import tifffile
from .core import ASSAYS, Parameters
from .segmentation import ENGINES, boundaries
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
    overlay[boundaries(result.labels)]=[0,255,0]
    Image.fromarray(overlay).save(output/'overlay.png')
    fields=['label','area_px2']+(['area_um2'] if params.pixel_size_um is not None else [])
    with (output/'objects.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=fields)
        writer.writeheader(); writer.writerows(result.objects)
    manifest={'schema_version':1,'software_version':__version__,'assay':assay,'algorithm':result.algorithm,'parameters':result.parameters,'effective_parameters':result.effective_parameters,'device':'cpu','source_name':source.name,'source_sha256':hashlib.sha256(raw).hexdigest(),'shape_yxc':list(image.shape),'dtype':str(image.dtype),'dependencies':{p:version(p) for p in ('numpy','scipy','Pillow','tifffile','scikit-image','opencv-python-headless')},'metrics':result.metrics,'warnings':result.warnings,'outputs':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(output.iterdir())}}
    (output/'manifest.json').write_text(json.dumps(manifest,indent=2,allow_nan=False),encoding='utf-8')
    return manifest

def main():
    p=argparse.ArgumentParser(description='Research-only 2D quantification prototype')
    p.add_argument('image',type=Path); p.add_argument('--output',type=Path,required=True)
    p.add_argument('--assay',choices=ASSAYS,default='transwell'); p.add_argument('--threshold',type=float,default=.15)
    p.add_argument('--min-area',type=int,default=20); p.add_argument('--pixel-size-um',type=float)
    p.add_argument('--engine',choices=ENGINES,default='purple');p.add_argument('--watershed',action='store_true');p.add_argument('--seed-distance',type=int,default=8)
    p.add_argument('--local-window',type=int,default=31);p.add_argument('--local-offset',type=float,default=.02)
    p.add_argument('--hue-low',type=int,default=125);p.add_argument('--hue-high',type=int,default=179)
    a=p.parse_args()
    try: result=run(a.image,a.output,Parameters(a.threshold,a.min_area,a.pixel_size_um,a.engine,a.watershed,a.seed_distance,a.local_window,a.local_offset,a.hue_low,a.hue_high),a.assay)
    except (OSError,ValueError) as exc: p.error(str(exc))
    print(json.dumps(result['metrics'],indent=2))
if __name__=='__main__': main()
