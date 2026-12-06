"""Field and replicate curves. Independent replicates are never replaced by cells."""
import csv
from statistics import mean
from .reporting import _table

def _rows(path):
    with path.open(encoding="utf-8",newline="") as f:return list(csv.DictReader(f))
def _field_map(out,cases,records):
    successful={(r["group"],r["replicate"],r["field"]):r for r in records}
    return [(c,out/f"case_{i:05d}",successful.get((c["group"],c["replicate"],c["field"]))) for i,c in enumerate(cases,1)]
def sholl_sheets(wb,out,records,cases,settings):
    step=settings.get("sholl_step_px",5);stop=settings.get("sholl_max_px",50);cal=settings.get("pixel_size_um")
    radii=list(range(step,stop+1,step))
    field_rows=[];by={}
    for c,folder,r in _field_map(out,cases,records):
        curve={float(q["radius_px"]):q for q in _rows(folder/"sholl_curve.csv")} if r else {}
        for radius in radii:
            q=curve.get(radius,{})
            v=float(q["mean_intersections"]) if q.get("mean_intersections") not in (None,"") else None
            n=int(q["valid_cells"]) if q else 0
            field_rows.append([c["group"],c["replicate"],c["field"],radius,radius*cal if cal is not None else None,n,v,bool(r)])
            by.setdefault((c["group"],c["replicate"],radius),[]).append(v)
    _table(wb.create_sheet("Sholl_Fields"),["group","replicate","field","radius_px","radius_um","valid_cells","mean_intersections","analysis_success"],field_rows)
    rows=[]
    for (g,rep,r),vals in sorted(by.items()):
        valid=[v for v in vals if v is not None]
        rows.append([g,rep,r,r*cal if cal is not None else None,len(vals),len(valid),mean(valid) if len(valid)==len(vals) else None])
    _table(wb.create_sheet("Sholl_Replicates"),["group","replicate","radius_px","radius_um","expected_fields","valid_fields","field_mean_intersections"],rows)
def ring_sheets(wb,out,records,cases,settings):
    width=settings.get("ring_width_px",10);count=settings.get("ring_count",3);cal=settings.get("pixel_size_um")
    fields=[];by={}
    for c,folder,r in _field_map(out,cases,records):
        allrows=_rows(folder/"plaque_rings.csv") if r else []
        for idx in range(count):
            lo,hi=idx*width,(idx+1)*width
            subset=[q for q in allrows if int(q["inner_radius_px"])==lo and q["support_complete"]=="True"]
            area=sum(int(q["ring_area_px2"]) for q in subset)
            i=sum(int(q["iba1_area_px2"]) for q in subset);d=sum(int(q["cd68_area_px2"]) for q in subset)
            v1=100*i/area if area else None;v2=100*d/area if area else None
            fields.append([c["group"],c["replicate"],c["field"],lo,hi,lo*cal if cal is not None else None,hi*cal if cal is not None else None,len(subset),area,v1,v2,bool(r)])
            by.setdefault((c["group"],c["replicate"],lo,hi),[]).append((v1,v2))
    _table(wb.create_sheet("Ring_Fields"),["group","replicate","field","inner_px","outer_px","inner_um","outer_um","complete_support_plaques","ring_area_px2","iba1_area_percent","cd68_area_percent","analysis_success"],fields)
    rows=[]
    for (g,rep,lo,hi),vals in sorted(by.items()):
        valid=[v for v in vals if v[0] is not None and v[1] is not None]
        rows.append([g,rep,lo,hi,lo*cal if cal is not None else None,hi*cal if cal is not None else None,len(vals),len(valid),mean(v[0] for v in valid) if len(valid)==len(vals) else None,mean(v[1] for v in valid) if len(valid)==len(vals) else None])
    _table(wb.create_sheet("Ring_Replicates"),["group","replicate","inner_px","outer_px","inner_um","outer_um","expected_fields","valid_fields","field_mean_iba1_area_percent","field_mean_cd68_area_percent"],rows)
