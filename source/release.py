# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical renal archive and byte-identical strict native reopen."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from struct import unpack_from
import json

import native_pipeline as n
from author import ASSET,CAVITIES,JOINTS,JOB,PLANES,PRODUCER,ROOT,SLUG,WALL
from physical import RIGHTS,output
from semantics import SCOPE,OPEN,prepare,validate

CANON=ROOT/"canonical-k"
SCRIPTS=("author.py","bones.py","crossings.py","motion.py","native_pipeline.py","physical.py","semantics.py","release.py")
NATIVE_CASES=("primary","geometry","medulla","arch","arch-window","pose-early-elevation","pose-later-elevation")

def rig_readback(leaf):
    raw=n.section_bytes(leaf,16)
    cbld=n.section_bytes(leaf,8)
    version,_,count=unpack_from("<HHH",raw,4)
    assert raw[:4]==b"SKL2" and (version,count)==(2,len(JOINTS))
    rows=[]
    for i,(name,parent,length,angles) in enumerate(JOINTS):
        iri=name if name.startswith("urn:") else ASSET+"#"+name
        at=32+64*i
        ident,actual_parent=unpack_from("<QH",raw,at)
        bounds=unpack_from("<4f",raw,at+16)
        assert ident==n.q_hash(iri) and actual_parent==(65535 if parent is None else parent)
        assert all(abs(a-b)<1e-6 for a,b in zip(bounds,angles)),(name,bounds)
        if iri in CAVITIES:
            assert iri.encode("utf-8") in cbld
        rows.append({"iri":iri,"parentIndex":actual_parent,"boundAngles":bounds,"boneLengthModelM":length})
    return rows

def seal_bundle():
    bundle=CANON/(SLUG+".hmc")
    if bundle.exists():
        return bundle
    source=CANON/"canonical-pack.vibe"
    keys=[]; args=[]
    for i,(key,path) in enumerate(inventory().items()):
        kind={".sdfb":"binary",".py":"text"}.get(path.suffix,path.suffix[1:])
        handle=f"resource-{i:03d}"
        keys.append(f'{{key:"{key}",kind:"{kind}",input:"{handle}"}}')
        args.extend(("--input",handle,kind,path))
    n.write_text(source,n.HEADER.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(keys)+"\n]};\n")
    n.native(CANON,["produce","--profile","files","--quality-profile","production16","--source",source,
                 "--out",bundle,"--export-dir",CANON/"export","--present",CANON/(SLUG+".html"),*args],CANON/"pack.log")
    return bundle

def native_strict(bundle):
    strict=CANON/"strict"/bundle.name
    strict.parent.mkdir(exist_ok=True)
    if not strict.exists():
        n.native(CANON,["produce","--reopen",bundle,"--out",strict,"--export-dir",strict.parent/"export"],CANON/"strict.log")
    assert n.sha(bundle)==n.sha(strict)
    records=[]
    for key,original in inventory().items():
        selected=CANON/"export"/key
        restored=strict.parent/"export"/key
        digest=n.sha(original)
        assert n.sha(selected)==n.sha(restored)==digest,key
        records.append({"memberKey":"outputs/"+key,"sha256":digest})
    receipt=n.write_json(CANON/"strict-members.json",{**RIGHTS,"pass":True,"bundle":n.pin(bundle),
               "strict":n.pin(strict),"memberCount":len(records),"members":records})
    return strict,receipt

def native_previews(leaf,bundle):
    out=CANON/"preview"
    if not out.exists():
        n.native(CANON,["preview","--asset",leaf,"--out",out,"--hmc",bundle,"--asset-key",f"outputs/{SLUG}.10d"],CANON/"preview.log",gpu=True)
    return {k:n.pin(out/f"{name}-view-assumed.png") for k,name in (("front","front"),("side","side"),("threeQuarter","three-quarter"))}

def native_verify():
    result=json.loads(n.native(CANON,["verify-outputs",CANON/"export"],timeout=400).stdout)
    assert result["overall_technical_status"]=="pass",result
    return n.write_json(CANON/"native-verify.json",{**RIGHTS,**result})


import re
import renal_polar_trial as polar
from physical import local_fluid_routes,registered_caps,points,whole_reference_field
from crossings import surface_pair_screen
from renal_cap import raster

MODEL=ROOT/"native-k-hilum"
VESSELS={"artery":MODEL,"vein":ROOT/"native-j-hilum"}
URINE=ROOT/"native-i-cropped"
MOTION=ROOT/"motion-native"
LOCAL=("_left","_right")
FLUID="urinary"
SCRIPTS=("author.py","branch.py","renal.py","renal_polar_trial.py","crossings.py","physical.py","probe_geo.py",
         "containment.py","motion.py","renal_cap.py","distal.py","hilar.py","release.py","semantics.py","native_pipeline.py")
SEMANTICS=("element.n3","element.q42",SLUG+".q42","element.shacl.ttl","element.shex","rights/authorship.n3",
           "spatial-rules.n3","manifest.q42.yaml","species.md","source-register.json","native-vault-readback.json")

def inventory():
    paths={}
    groups=[("",MODEL/"primary"),("anatomy",MODEL/"geometry"),("detail",ROOT/"native-i-detail-solid"/"detail")]
    groups.extend((f"urinary-{side}",URINE/f"urinary_{side}_croprefine") for side in ("left","right"))
    groups.extend((f"hilar-{side}-{role}",VESSELS[role]/f"vascular_{side}_{role}") for side in ("left","right") for role in ("artery","vein"))
    groups.extend((f"motion/{phase}",MOTION/phase) for phase in ("rest","proximal","middle","distal"))
    groups.extend((f"distal-{side}",ROOT/"native-i-distal"/side) for side in ("left","right"))
    for prefix,case in groups:
        paths["authoring/native-"+prefix.replace("/","-")+".vibe" if prefix else "authoring/native-primary.vibe"]=case/"source.vibe"
        for p in sorted((case/"export").rglob("*")):
            if not p.is_file():
                continue
            key=p.relative_to(case/"export").as_posix()
            if prefix=="urinary-right" and key.startswith("sections/") and "axial-renal-hilum-pelvis" not in key:
                dest="history/unscored-native-probes/"+p.name
            elif key.startswith("sections/") or key.startswith("controls/"):
                dest=key
            else:
                dest=prefix+"/"+key if prefix else key
            assert dest not in paths,dest
            paths[dest]=p
    for key in SEMANTICS:
        paths[key]=CANON/key
    paths["evidence/native-geometry-proof.json"]=CANON/"native-geometry-proof.json"
    paths["evidence/registered-three-plane-cuts.json"]=CANON/"registered-three-plane-cuts.json"
    paths["evidence/bilateral-signed-paths.json"]=CANON/"bilateral-signed-paths.json"
    paths["evidence/solid-renal-detail-proof.json"]=ROOT/"solid-renal-detail-proof.json"
    paths["evidence/hilar-vessel-registration.json"]=MODEL/"hilar-registration-probe.json"
    paths["evidence/distal-urinary-field-proof.json"]=ROOT/"distal-urinary-field-proof.json"
    paths["evidence/whole-primary-native-signs.json"]=CANON/"whole-primary-native-signs.json"
    paths["evidence/native-peristaltic-motion.json"]=ROOT/"motion-proof.json"
    for name in SCRIPTS:
        paths["authoring/"+name]=ROOT/name
    return paths

def model_geometry(leaf,geo):
    meta=n.identity_from_10d(leaf)
    assert all(meta[k] for k in ("has_skl2","has_holo","has_sdfb","has_cbld","inline_mesh")),meta
    expected_mesh=geo/"anatomy.10d"
    assert n.section_bytes(leaf,1)==n.section_bytes(expected_mesh,1)
    topo=n.topology_probe(leaf)
    assert topo["triangles"]>=5500 and not topo["degenerateTriangles"] and len(topo["components"])==12
    assert topo["negativeComponents"]==6 and all(not row[k] for row in topo["components"] for k in ("openEdges","nonmanifoldEdges","windingDefects"))
    cross=surface_pair_screen(*points(leaf),report_limit=12)
    assert not cross["crossingPairs"],cross
    return n.write_json(CANON/"native-geometry-proof.json",{**RIGHTS,"pass":True,"primary":n.pin(leaf),"metadata":meta,"topology":topo,
        "sameNativeAnatomyMesh":n.pin(expected_mesh),"inlineMeshSectionIdentical":True,"properCrossingPairs":cross,
        "rightRenalDescentMm":12,"physicalFluidComponents":6,"hilarVascularScope":"Finite perihilar vessel segments. Their inboard ends are teaching boundaries.",
        "nativeSkl2Nodes":rig_readback(leaf)})

def source_of(member):
    p=inventory()[member]
    return n.pin(p)

def handoff():
    prepare(CANON)
    leaf=MODEL/"primary"/"export"/(SLUG+".10d")
    geo=MODEL/"geometry"/"export"
    left=URINE/"urinary_left_croprefine"
    right=URINE/"urinary_right_croprefine"
    with ThreadPoolExecutor(max_workers=3) as pool:
        geo_job=pool.submit(model_geometry,leaf,geo)
        cuts_job=pool.submit(registered_caps,geo,left,right,VESSELS)
        whole_job=pool.submit(whole_reference_field,leaf)
        field_job=pool.submit(local_fluid_routes,geo,left,right,VESSELS,leaf,polar)
        geo_proof=geo_job.result()
        cuts=cuts_job.result()
        paths=field_job.result()
        whole=n.write_json(CANON/"whole-primary-native-signs.json",whole_job.result())
    for row in cuts["localCutaways"]:
        if row["reportedLumenTriangles"] and row["physicalContours"]["cavities"]:
            source=Path(row["source"]["path"])
            row["boundaryComparison"]=raster(source,source.with_suffix(".sdfb"),Path(row["descriptor"]["path"]))
    section_proof=n.write_json(CANON/"registered-three-plane-cuts.json",{**RIGHTS,"pass":True,**cuts})
    signed=n.write_json(CANON/"bilateral-signed-paths.json",{**RIGHTS,"pass":True,"twoNamedTargets":CAVITIES,"independentFluidWindows":paths})
    targets={}
    for cavity in CAVITIES:
        candidates=[x for x in cuts["localCutaways"] if x["role"]==cavity and x.get("boundaryComparison",{}).get("trianglesWithAllVerticesInRealLumen",0)>=350 and not x["boundaryComparison"]["offTargetComponents"]]
        if cavity==CAVITIES[0]:
            assert {c["side"] for c in candidates}=={"left","right"},candidates
        else:
            assert {(c["side"],c["type"]) for c in candidates}=={(side,role) for side in ("left","right") for role in ("artery","vein")}
        best=max(candidates,key=lambda c:c["boundaryComparison"]["trianglesWithAllVerticesInRealLumen"])
        d=Path(best["descriptor"]["path"])
        desc=json.loads(d.read_bytes())
        picked=sum(g["index_count"]//3 for g in desc["pick_groups"] if g["surface_region"]==2 and g["iri"]==cavity)
        assert picked==best["reportedLumenTriangles"]>=350
        targets[cavity]={"mode":"enclosed","member":"outputs/sections/"+d.name,"sourceSha256":best["source"]["sha256"],
                         "genuineLumenTriangles":best["boundaryComparison"]["trianglesWithAllVerticesInRealLumen"],
                         "offTargetComponents":best["boundaryComparison"]["offTargetComponents"],
                         "excludedBoundaryTriangles":best["boundaryComparison"]["excludedBoundaryTriangles"],
                         "boundaryComparison":best["boundaryComparison"],"artifacts":[signed,section_proof,geo_proof],
                         "supportingRegisteredPicks":candidates}
    bundle=seal_bundle()
    final=CANON/"export"/(SLUG+".10d")
    rig=rig_readback(final)
    with ThreadPoolExecutor(max_workers=4) as pool:
        calls=(lambda:native_strict(bundle),lambda:native_previews(final,bundle),native_verify,lambda:validate(CANON,final,rig))
        tasks=[pool.submit(call) for call in calls]
        (strict,members),views,verdict,validation=[op.result() for op in tasks]
    scope=SCOPE+" Exact controls and the named finite same-frame sources retain anatomically distinct physical lumen walls."
    observed_open=OPEN+" Whole-system 56-grid signs are contextual and can alias through thin walls. The physical lumen mesh and matched native section witnesses define the sampled paths."
    if any(p["signedRoute"].get("closedRawNativeComponent") is False for p in paths):
        observed_open+=" The right proximal signed grid has a measured lateral sampling shortcut through tissue. Its independently bounded distal field, true bilateral native section picks, shared positive overlap, and physically guarded route are provided."
    evidence=[geo_proof,section_proof,signed,whole,n.pin(MODEL/"hilar-registration-probe.json"),n.pin(ROOT/"solid-renal-detail-proof.json"),n.pin(ROOT/"distal-urinary-field-proof.json"),n.pin(ROOT/"motion-proof.json"),n.pin(CANON/"native-vault-readback.json"),
              n.pin(CANON/"source-register.json"),members,verdict,validation]
    plane_reviews={}
    for i,(name,plane) in enumerate(PLANES):
        side="right" if i==1 else "left"
        row=next(c for c in cuts["localCutaways"] if c["role"]==CAVITIES[0] and c["side"]==side and tuple(c["plane"])==plane)
        plane_reviews[name]={"member":"outputs/sections/"+Path(row["descriptor"]["path"]).name,"planeABCD":plane,
          "reason":"Exact roster plane. The full-system native tissue control retains the same coordinates. The same-frame registered renal field isolates the side-specific true urinary pick.",
          "wholeTissueControl":n.pin(geo/"controls"/(name+".10d"))}
    target=n.write_json(CANON/"target-review-inputs.json",{**RIGHTS,"pass":True,"bundle":n.pin(bundle),"targetReviews":targets,"planeReviews":plane_reviews})
    evidence.append(target)
    files={"leaf":n.pin(final),"field":n.pin(final.with_suffix(".sdfb")),"bundle":n.pin(bundle),
           "elementVault":n.pin(CANON/"element.q42"),"structureVault":n.pin(CANON/(SLUG+".q42"))}
    selection=n.write_json(ROOT/"selection.json",{**RIGHTS,"job":JOB,"assetId":ASSET,"producer":PRODUCER,"scope":scope,
        "openScope":observed_open,"mode":"repaired","packageRoot":ROOT.as_posix(),"files":files,"threeViews":views,
        "strictHmc":n.pin(strict),"reviewEvidence":evidence})
    paths={Path(selection["path"]),ROOT/"motion-proof.json"}
    paths.update(inventory().values())
    paths.update(p for p in CANON.rglob("*") if p.is_file() and p.suffix!=".lock" and "/strict/export/" not in p.as_posix())
    report=n.write_json(ROOT/"producer-handoff.json",{**RIGHTS,"schema":"qualia.anatomy.producer-handoff/v1","job":JOB,"assetId":ASSET,
        "producer":PRODUCER,"memberKey":"outputs/"+SLUG+".10d","scope":scope,"openScope":observed_open,
        "reopenMatch":True,"threeViews":views,"strictHmc":n.pin(strict),"targetReviews":targets,"planeReviews":plane_reviews,
        "artifacts":[n.pin(p) for p in sorted(paths)]})
    print(json.dumps({"bundle":n.pin(bundle),"selection":selection,"handoff":report}),flush=True)

if __name__=="__main__":
    handoff()
