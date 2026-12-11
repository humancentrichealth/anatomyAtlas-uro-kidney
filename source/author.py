# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave 74 bilateral renal author adapted from verified Wave 73 and Wave 59 Golden A."""
from concurrent.futures import ThreadPoolExecutor
from sys import argv
import native_pipeline as n
from renal import SIDES,renal_envelope,collecting,vessel,pyramid,FORKS,COLLECTING,cortical_interface,cortical_columns

ROOT=n.HERE
JOB="URO-KIDNEY"
PRODUCER="w74-p5-uro-bilateral-kidneys-calyces-ureters"
ASSET="urn:qualia:anatomy:medical-atlas:urinary:adult-reference:adult-bilateral-kidneys-cortex-medullary-pyramids-minor-major-calyces-renal-pelvis-and-abdominal-ureters-skl2:r2"
SLUG=ASSET.split(":")[-2]
CAVITIES=tuple(ASSET+"#"+s for s in ("bilateral-pelvicalyceal-urinary-collecting-lumen","renal-hilar-arteriovenous-vascular-lumen"))
WALL=ASSET+"#renal-and-ureteric-tissue"
PLANES=(
 ("coronal-bilateral-pelvicalyceal-pyramids",(0,0,1,.006)),
 ("axial-renal-hilum-pelvis",(0,1,0,-.006)),
 ("sagittal-kidney-calyces-ureter",(1,0,0,-.066)),
)
JOINTS=(
 ("retroperitoneal-reference",None,.18,(0,0,0,0)),
 ("left-renal-hilum-datum",0,.065,(0,0,0,0)),
 ("right-renal-hilum-datum",0,.065,(0,0,0,0)),
 ("left-ureter-abdominal-proximal",1,.041,(.03,.03,0,0)),
 ("left-ureter-abdominal-mid",3,.051,(.03,.03,0,0)),
 ("left-ureter-abdominal-distal",4,.048,(.03,.03,0,0)),
 ("right-ureter-abdominal-proximal",2,.041,(.03,.03,0,0)),
 ("right-ureter-abdominal-mid",6,.051,(.03,.03,0,0)),
 ("right-ureter-abdominal-distal",7,.048,(.03,.03,0,0)),
 (CAVITIES[0],0,.11,(0,0,0,0)),(CAVITIES[1],0,.040,(0,0,0,0)),
)

def vec(xs):
    return "["+",".join(n.fmt(float(x)) for x in xs)+"]"

def loft(var,rings,caps=True,samples=1):
    sections="["+",\n".join("["+",".join(vec(p) for p in ring)+"]" for ring in rings)+"]"
    return f'let {var}=capability.invoke("hypermedia.manifold.loft",{{sections:{sections},caps:{str(caps).lower()},interpolation:"linear",samples:{samples}}});'

def merge(name,parts):
    items=",".join(f'{{key:"{s}",mesh:{s}}}' for s in parts)
    return [f'let {name}_parts=capability.invoke("hypermedia.manifold.sweep_assembly_profile",{{title:"{name}",parts:[{items}]}});',
            f'let {name}=capability.invoke("hypermedia.manifold.realize_instances",{{instances:{{prototype:{name}_parts.mesh,points:[[0,0,0]]}}}});']

def branched(name,patches):
    commands=[]
    names=[]
    for i,(rings,samples) in enumerate(patches):
        p=f"{name}_{i}"
        commands.append(loft(p,rings,False,samples))
        if samples==1:
            cleaned=p+"_clean"
            commands.append(f'let {cleaned}=capability.invoke("hypermedia.manifold.realize_instances",{{instances:{{prototype:{p},points:[[0,0,0]]}}}});')
            p=cleaned
        names.append(p)
    return commands+merge(name,names)

def visual_leaf(var,mesh,role):
    return f'let {var}=capability.invoke("hypermedia.manifold.compile_10d",{{mesh:{mesh},entity_iri:"{ASSET}#{role}"}});'

def cut(var,scope,abcd):
    return f'let {var}=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:{scope}.asset,plane_abcd:{vec(abcd)}}});'

def half(var,scope,abcd):
    q,offset=abcd[:3],abcd[3]
    p=[-offset*a for a in q]
    return f'let {var}=capability.invoke("hypermedia.manifold.bisect_plane",{{mesh:{scope},plane_origin:{vec(p)},plane_normal:{vec(q)},clear_inner:false,clear_outer:true,fill_cap:false}});'

def rig():
    args=[]
    for key,parent,length,angles in JOINTS:
        iri=key if key.startswith("urn:") else ASSET+"#"+key
        p="" if parent is None else f"parent:{parent},"
        args.append(f'{{iri:"{iri}",{p}swing_twist_rad:{vec(angles)},solver_regime:0,bone_length_m:{length},segment_mass_kg:0,epistemic_tier:6,observation_method:0,confidence_q8:150,flags:0,provenance_assertion_idx:0}}')
    return 'let rigged=capability.invoke("hypermedia.kinetics.compile_skl2_rig",{source:sealed.asset,joints:['+",".join(args)+']});'

def seal(var,mesh,res,cavity,wall=WALL,refinement="",padding=0.004):
    return f'let {var}=capability.invoke("hypermedia.manifold.seal_sdf_brick_10d",{{mesh:{mesh},entity_iri:"{ASSET}",wall_iri:"{wall}",lumen_iri:"{cavity}",resolution:{res},padding:{padding},narrow_band_voxels:4.0{refinement}}});'

def build(case):
    rows=[n.HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    files={}
    parts=[]
    task=case.split("_")
    sides=SIDES if len(task)==1 else (task[1],)
    mode=task[0]
    refine=mode=="urinary" and len(task)>2 and "refine" in task[2]
    crop=mode=="urinary" and len(task)>2 and task[2].startswith("crop")
    kind=task[2].removeprefix("crop").split("refine")[0] or "base" if crop else False
    for side in sides:
        if mode in ("geometry","primary","urinary","detail"):
            outer,inner=side+"_capsule",side+"_lumen"
            shells=(renal_envelope(side,crop=kind),collecting(side,crop=kind)) if crop else (renal_envelope(side),collecting(side))
            rows+=branched(outer,shells[0])+branched(inner,shells[1])
            rows+=merge(side+"_renal_wall",(outer,inner))
            parts.append(side+"_renal_wall")
            if mode=="geometry":
                for name,key in ((outer,"capsular-envelope"),(inner,"urinary-inner-boundary"),(side+"_renal_wall","urinary-wall")):
                    rows.append(visual_leaf(name+"_leaf",name,side+"-"+key))
                    files[side+"-"+key+".10d"]=name+"_leaf"
        if mode in ("geometry","primary","vascular"):
            for role in ("artery","vein"):
                if mode=="vascular" and task[2]!=role:
                    continue
                parent=f"{side}_{role}"
                rows.extend((loft(parent+"_outer",vessel(side,role)),loft(parent+"_inner",vessel(side,role,True))))
                rows+=merge(parent,(parent+"_outer",parent+"_inner"))
                parts.append(parent)
                if mode=="geometry":
                    rows.append(visual_leaf(parent+"_leaf",parent,side+"-renal-"+role+"-wall"))
                    files[side+"-renal-"+role+"-wall.10d"]=parent+"_leaf"
        if mode=="detail":
            layer=side+"_corticomedullary_interface"
            rows.extend((loft(layer,cortical_interface(side)),visual_leaf(layer+"_leaf",layer,side+"-corticomedullary-interface")))
            files[f"layers/{side}-corticomedullary-interface.10d"]=layer+"_leaf"
            for j,column in enumerate(cortical_columns(side)):
                node=f"{side}_bertin_column_{j+1}"
                rows.extend((loft(node,column),visual_leaf(node+"_leaf",node,side+f"-renal-column-of-bertin-{j+1}")))
                files[f"layers/{side}-renal-column-of-bertin-{j+1}.10d"]=node+"_leaf"
            for i,cup in enumerate([spur[-1] for _,_,spur in FORKS]+[(*COLLECTING[-1][:3],COLLECTING[-1][3])]):
                name=f"{side}_pyramid_{i+1}"
                from renal import fitted_pyramid
                rows.append(loft(name,fitted_pyramid(side,i)))
                rows.append(visual_leaf(name+"_leaf",name,side+f"-medullary-pyramid-{i+1}"))
                files[side+f"-medullary-pyramid-{i+1}.10d"]=name+"_leaf"
    rows+=merge("wall_mesh",parts)
    if mode in ("geometry","detail"):
        rows.append(visual_leaf("full_leaf","wall_mesh","native-anatomy"))
        files["anatomy.10d"]="full_leaf"
        if mode=="geometry":
            for i,(key,abcd) in enumerate(PLANES):
                v=f"half_{i}"
                rows.extend((half(v,"wall_mesh",abcd),visual_leaf(v+"_leaf",v,key+"-exact-tissue-control")))
                files[f"controls/{key}.10d"]=v+"_leaf"
    if mode=="primary":
        rows.extend((seal("sealed","wall_mesh",56,CAVITIES[0]),rig()))
        files.update({SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"sealed.field","whole/primary-unrigged.10d":"sealed.asset"})
    if mode in ("urinary","vascular"):
        cavity=CAVITIES[mode=="vascular"]
        refinement=""
        if refine:
            a,b=(.034,.094) if task[1]=="left" else (-.094,-.034)
            drop=0 if task[1]=="left" else -.012
            y0=-.167 if task[2]=="refinefull" else -.057
            refinement=f",refinement_bounds:[{vec((a,y0+drop,-.017))},{vec((b,.047+drop,.004))}]"
        rows.append(seal("local","wall_mesh",48,cavity,wall=ASSET+"#"+case.replace("_","-")+"-wall",refinement=refinement,padding=.003 if case.endswith("refine3") else .004))
        files[case+".10d"]="local.asset"
        files[case+".sdfb"]="local.field"
        if mode=="urinary":
            cuts=PLANES
        else:
            z=.014 if task[2]=="vein" else .0035
            cuts=((f"coronal-{task[1]}-renal-{task[2]}-axial-course",(0,0,1,-z*(1 if task[1]=="left" else .96))),)
        for i,(key,abcd) in enumerate(cuts):
            v=f"cut_{i}"
            rows.append(cut(v,"local",abcd))
            files[f"sections/{case}-{key}.json"]=v+".descriptor"
    entries=[f'{{key:"{key}",resource:{resource}}}' for key,resource in files.items()]
    return "\n".join(rows)+"\nlet mut asset={files:[\n"+",\n".join(entries)+"\n]};\n"

def run(case,attempt="native-a"):
    folder=ROOT/attempt/case
    author=folder/"source.vibe"
    n.write_text(author,build(case))
    bundle=folder/"native.hmc"
    if not bundle.exists():
        n.native(folder,["produce","--profile","files","--quality-profile","production16","--source",author,
                        "--out",bundle,"--export-dir",folder/"export"],folder/"produce.log")
    return folder/"export"

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=min(3,len(argv)-2)) as pool:
        for f in [pool.submit(run,case,argv[1]) for case in argv[2:]]:
            print(f.result(),flush=True)
