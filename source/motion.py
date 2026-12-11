# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native ureteric deformation frames and geometry-derived travelling-wave evidence."""
from sys import argv
from concurrent.futures import ThreadPoolExecutor
from author import ROOT,loft,merge,visual_leaf,ASSET
from renal import SIDES,ureter_motion
from physical import points,RIGHTS
from native_pipeline import HEADER,write_text,write_json,native,pin,cut_contours,mesh_surface

PHASES=("rest","proximal","middle","distal")
STATIONS=(-52,-88,-130)
FOLDER=ROOT/"motion-native"

def export(phase):
    folder=FOLDER/phase
    source=folder/"source.vibe"
    rows=[HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']
    files=[]
    for side in SIDES:
        rows.extend((loft(side+"_outer",ureter_motion(side,phase,False)),
                     loft(side+"_inner",ureter_motion(side,phase,True))))
        rows+=merge(side+"_wall",(side+"_outer",side+"_inner"))
        rows.append(visual_leaf(side+"_leaf",side+"_wall",side+"-abdominal-ureteric-motion-"+phase))
        files.append(f'{{key:"{side}-ureter-{phase}.10d",resource:{side}_leaf}}')
    write_text(source,"\n".join(rows)+"\nlet mut asset={files:["+ ",".join(files)+"]};\n")
    bundle=folder/"native.hmc"
    if not bundle.exists():
        native(folder,["produce","--profile","files","--quality-profile","production16","--source",source,
                       "--out",bundle,"--export-dir",folder/"export"],folder/"produce.log")
    return folder/"export"

def evaluate():
    tables={}
    for phase in PHASES:
        tables[phase]={}
        for side in SIDES:
            path=FOLDER/phase/"export"/f"{side}-ureter-{phase}.10d"
            mesh=mesh_surface(path)
            areas=[]
            for y in STATIONS:
                y=y if side=="left" else y-12
                cut=cut_contours(mesh,(0,1,0,-y*.001+.00013),all_areas=True)
                assert cut["openVertices"]==0 and len(cut["cavities"])==1,cut
                areas.append(cut["cavities"][0]["areaMm2"])
            tables[phase][side]={"asset":pin(path),"areasMm2":areas}
    for side in SIDES:
        rest=tables["rest"][side]["areasMm2"]
        for i,phase in enumerate(PHASES[1:]):
            areas=tables[phase][side]["areasMm2"]
            ratios=[area/base for area,base in zip(areas,rest)]
            assert ratios[i]<.58 and all(r>.97 for j,r in enumerate(ratios) if j!=i),ratios
            tables[phase][side]["areaRatiosToRest"]=ratios
    return write_json(ROOT/"motion-proof.json",{**RIGHTS,"pass":True,"leftAxialStationMm":STATIONS,"rightStationDescentMm":12,
        "frameOrder":PHASES,"timeSeconds":[0,.7,1.4,2.2],"scope":"Synthetic prescribed propagation. No pressure, neural control or urine transport inference.",
        "measuredNativeAnatomy":tables})

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(export,PHASES))
    print(evaluate(),flush=True)
