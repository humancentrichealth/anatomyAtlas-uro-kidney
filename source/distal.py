# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Same-frame native distal ureter field windows for continuity checks."""
from concurrent.futures import ThreadPoolExecutor
from author import CAVITIES,ROOT,loft,merge,seal,ASSET,cut,vec
from renal_polar_trial import SIDES,distal_registered
import native_pipeline as n
from physical import probe_field,world_mm
def record(side):
    folder=ROOT/"native-i-distal"/side
    source=folder/"source.vibe"
    a,b=distal_registered(side)
    rows=[n.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];',
          loft("outer",a,True,2),loft("inner",b,True,2)]
    rows+=merge("wall",("outer","inner"))
    rows.append(seal("model","wall",48,CAVITIES[0],ASSET+"#"+side+"-distal-ureter-wall"))
    rows.append(cut("sample","model",(0,1,0,.097+(0 if side=="left" else .012))))
    rows.append(f'let mut asset={{files:[{{key:"{side}-abdominal-ureter-window.10d",resource:model.asset}},{{key:"{side}-abdominal-ureter-window.sdfb",resource:model.field}},{{key:"sections/axial-{side}-abdominal-ureter-y97mm.json",resource:sample.descriptor}}]}};')
    n.write_text(source,"\n".join(rows)+"\n")
    hmc=folder/"native.hmc"
    if not hmc.exists():
        n.native(folder,["produce","--profile","files","--quality-profile","production16","--source",source,
                         "--out",hmc,"--export-dir",folder/"export"],folder/"produce.log")
    stem=folder/"export"/(side+"-abdominal-ureter-window.sdfb")
    mm=lambda p:world_mm(side,p)
    return probe_field(stem,mm((-24,-125,-4)),[mm(x) for x in [(-26.7,-151,-3),(-19.8,-88,-7),(-22.8,-52,-9.4)]],
                       [mm((-21,-108,-1.5))],True)
if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=2) as pool:
        result=dict(zip(SIDES,pool.map(record,SIDES)))
    n.write_json(ROOT/"distal-urinary-field-proof.json",result)
