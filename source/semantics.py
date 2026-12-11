# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native renal ontology and signed role validation."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json,os,subprocess
import native_pipeline as n
from author import ASSET,CAVITIES,JOINTS,JOB,PLANES,PRODUCER,ROOT,SLUG,WALL
from renal import SIDES,FORKS

NS="https://schema.qualiadb.org/medical-atlas#"
RIGHTS={"copyright":n.RIGHTS,"license":n.LICENSE,"licenseUrl":n.LICENSE_IRI}
BASE=ROOT.parents[1]
GOLDEN=BASE/"anatomy-wave59/limb-ankle-subtalar-r2/author.py"
DESCENDANT=BASE/"anatomy-wave73/limb-shoulder-girdle-humerus-r2/author.py"
LEGACY=Path("C:/github/anatomy/working/medical-atlas/production-wave-71/evidence/packages/left-kidney-r2")
SCOPE=("Synthetic bilateral adult kidneys, cutaway renal cortical and medullary anatomy, renal collecting systems, "
       "abdominal ureter courses and separate hilar arterial and venous reference segments in one metre frame.")
OPEN=("Finite teaching endpoints at the abdominal ureters and the sampled renal hilar vessels. "
      "Intrarenal vascular microcirculation, aorta and vena cava, pelvic ureters and bladder are outside this specimen. "
      "The ureteric contraction is a prescribed geometrical demonstration. Clinical, privacy, live visitor and external validation holds remain.")
HEAD=n.HEADER+f"""@prefix a: <{NS}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix dc: <http://purl.org/dc/elements/1.1/> .
@prefix fma: <http://purl.org/sig/ont/fma/> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
"""
PARTS=("fibrous-capsule","renal-cortex","columns-of-bertin","medullary-pyramids","papillae","minor-calyces",
       "major-calyces","renal-pelvis","abdominal-ureter","renal-artery","renal-vein")
STUDIES={
 "Adult cadaveric pelvicalyceal patterns and papillary organization":"https://pmc.ncbi.nlm.nih.gov/articles/PMC5264190/",
 "Adult cadaveric minor calyces and infundibular variants":"https://pmc.ncbi.nlm.nih.gov/articles/PMC6595142/",
 "Hilar artery, vein and pelvis disposition variants":"https://pmc.ncbi.nlm.nih.gov/articles/PMC10439307/",
}
def term(role):
    return f"<{ASSET}#{role}>"

def query(vault,sql):
    return json.loads(n.native(vault.parent,["sparql","--vault",vault,"--query",sql,"--format","json","--limit",1000]).stdout)["bindings"]

def lexical(value):
    return str(value).split("^^",1)[0].strip('"').strip("<>")

def docs():
    root=f"<{ASSET}>"
    lines=[HEAD,f'{root} a a:BilateralAdultKidneys ; dct:creator "Timothy Charles Holborn" ; dct:rights "{n.RIGHTS}" ; dc:rights "{n.RIGHTS}" ; dct:license <{n.LICENSE_IRI}> .']
    for side in SIDES:
        organ=term(side+"-kidney")
        lines.extend((f"{root} a:namedKidney {organ} .",
                      f'{organ} a a:RenalOrgan ; a:laterality "{side}" ; skos:closeMatch <http://purl.obolibrary.org/obo/UBERON_0002113> .'))
        for role in PARTS:
            lines.append(f'{term(side+"-"+role)} a a:RenalPart ; a:componentRole "{role}" ; a:partOf {organ} .')
        for role,bounds in (("fibrous-capsule",(0,.05)),("renal-cortex",(.05,.29)),("columns-of-bertin",(.14,.7)),("medullary-pyramids",(.26,.88)),("papillae",(.78,.96))):
            lines.append(f"{term(side+'-'+role)} a:dMin {bounds[0]} ; a:dMax {bounds[1]} .")
        for part in ("minor-calyces","major-calyces","renal-pelvis","abdominal-ureter"):
            lines.append(f'{term(side+"-"+part)} a:registeredPath <{CAVITIES[0]}> .')
        for role in ("artery","vein"):
            lines.append(f'{term(side+"-renal-"+role)} a:registeredPath <{CAVITIES[1]}> .')
        for up,down in zip(("minor-calyces","major-calyces","renal-pelvis"),("major-calyces","renal-pelvis","abdominal-ureter")):
            lines.append(f'{term(side+"-"+up)} a:drainageSequence {term(side+"-"+down)} .')
    for cavity,role in zip(CAVITIES,("UrinaryCollectingLumen","HilarVascularLumen")):
        lines.extend((f"{root} a:registeredCavity <{cavity}> .",
                      f'<{cavity}> a a:{role} ; a:windowPolicy "native-finite-teaching-window" .'))
    lines.append(f'<{CAVITIES[1]}> a:connectivityPolicy "four independent native compartments for two renal arteries and two renal veins" .')
    for key,plane in PLANES:
        lines.append(f'{term(key)} a a:ExactReferenceSection ; a:sectionKey "{key}" ; a:planeABCD "{plane}" .')
    for key,_,_,_ in JOINTS[:-2]:
        lines.append(f'{root} a:registeredJoint {term(key)} .')
    shacl=HEAD+"""@prefix sh: <http://www.w3.org/ns/shacl#> .
a:RenalShape a sh:NodeShape ; sh:targetClass a:BilateralAdultKidneys ; sh:property a:RenalPair ; sh:property a:TargetPair .
a:RenalPair a sh:PropertyShape ; sh:path a:namedKidney ; sh:minCount 2 ; sh:maxCount 2 ; sh:nodeKind sh:IRI .
a:TargetPair a sh:PropertyShape ; sh:path a:registeredCavity ; sh:minCount 2 ; sh:maxCount 2 ; sh:nodeKind sh:IRI .
a:OrganShape a sh:NodeShape ; sh:targetClass a:RenalOrgan ; sh:property a:Laterality .
a:Laterality a sh:PropertyShape ; sh:path a:laterality ; sh:minCount 1 ; sh:maxCount 1 ; sh:in ("left" "right") .
"""
    shex=n.HEADER+f"""PREFIX a: <{NS}>
<BilateralAdultKidneys> {{ a:namedKidney IRI {{2}} ; a:registeredCavity IRI {{2}} }}
<RenalOrgan> {{ a:laterality ["left" "right"] }}
<NativeWindow> {{ a:windowPolicy ["native-finite-teaching-window"] }}
"""
    manifest=n.HEADER+f"""schema: yaml-ld-q42/v2
assetId: "{ASSET}"
asset_id: "{ASSET}"
jobId: {JOB}
type: BilateralAdultKidneys
qualityProfile: production16
geometry: {SLUG}.10d
field: {SLUG}.sdfb
clinicalStatus: held-pending-qualified-review
frame:
  units: metre
  axes: [left lateral, superior, anterior]
sections: outputs/sections
strata:
  L0: Signed renal and vessel wall geometry
  L1: Native SKL2 ureteric reference chain
  L2: Prescribed ureteric wall deformation stages
  L3: Molecular biochemistry outside teaching geometry
  L4: Teaching renal cortex and medullary organization
  L5: Public medical atlas provenance
  L6: L6QuantumPhysics
  L6QuantumPhysics: Outside this geometry scope
rights:
  copyright: "{n.RIGHTS}"
  license: "{n.LICENSE}"
  licenseIri: "{n.LICENSE_IRI}"
"""
    species=n.HEADER+f"""# Bilateral adult kidneys and abdominal ureters

{SCOPE}

{OPEN}

The right kidney is 12 mm inferior in the specimen registration. The transverse sign convention is positive to the subject's left. Each kidney has separate renal collecting system and hilar vascular marks. Paired urinary collecting cavities have separate abdominal endpoints. Arterial and venous teaching windows have no arteriovenous shunt.
"""
    return {"element.n3":"\n".join(lines)+"\n","element.shacl.ttl":shacl,"element.shex":shex,
            "rights/authorship.n3":HEAD+f'{root} dct:creator "Timothy Charles Holborn" ; dct:rights "{n.RIGHTS}" ; dc:rights "{n.RIGHTS}" ; dct:license <{n.LICENSE_IRI}> .\n',
            "spatial-rules.n3":HEAD+"{ ?x a:partOf ?y . ?y a:partOf ?z . } => { ?x a:partOf ?z . } .\n",
            "manifest.q42.yaml":manifest,"species.md":species}

def prepare(root):
    for key,contents in docs().items():
        n.write_text(root/key,contents)
    previous=[n.pin(p) for p in LEGACY.glob("*") if p.suffix in (".q42",".10d",".sdfb",".hmc")]
    vocab=[n.read_label(n.VAULT_UBERON,"http://purl.obolibrary.org/obo/UBERON_0002113","kidney"),
           n.read_label(n.VAULT_FMA,"http://purl.org/sig/ont/fma/fma7203","Kidney")]
    n.write_json(root/"source-register.json",{**RIGHTS,"goldenAuthor":n.pin(GOLDEN),"verifiedDescendant":n.pin(DESCENDANT),
        "historicalUnilateralNativeFiles":previous,"historicScope":"Reference comparison. New bilateral mesh is authored independently.",
        "primaryAnatomyStudies":STUDIES,"nativeOntologyReadback":vocab,"synth":n.pin(n.SYNTH,n.SYNTH_SHA)})
    joints=f"SELECT ?p WHERE {{ <{ASSET}> <{NS}registeredJoint> ?p . }}"
    components=f"SELECT ?r ?p WHERE {{ ?r <{NS}componentRole> ?p . }}"
    gates=f"SELECT ?c WHERE {{ <{ASSET}> <{NS}registeredCavity> ?c . }}"
    rights=f"SELECT ?r WHERE {{ <{ASSET}> <http://purl.org/dc/elements/1.1/rights> ?r . }}"
    results=[]
    for name in ("element",SLUG):
        vault=root/(name+".q42")
        if not vault.exists():
            n.native(root,["compile","--source",root/"element.n3","--out",vault,"--format","n3"],root/(name+".compile.log"))
        target=query(vault,gates)
        part=query(vault,components)
        rig=query(vault,joints)
        license=query(vault,rights)
        assert {lexical(row["?c"]) for row in target}==set(CAVITIES),target
        assert len(part)==len(PARTS)*2 and len(rig)==len(JOINTS)-2 and len(license)==1,(part,rig,license)
        results.append({"vault":n.pin(vault),"cavities":target,"components":part,"skl2Nodes":rig,"rights":license})
    n.write_json(root/"native-vault-readback.json",{**RIGHTS,"pass":True,"vaults":results})

def validate(root,leaf,rig):
    _,_,lo,hi=n.mesh_sections(leaf)
    parts={
        "height_or_length_m":(hi[1]-lo[1],"Derived"),
        "body_mass_kg":("Unmeasured","ModelAssumption"),
        "cortical_bmd_g_cm3":("Unmeasured","ModelAssumption"),
        "kinematic_solver_regime":("Prescribed bilateral ureteric smooth-muscle contraction wave","ModelAssumption"),
        "joint_swing_twist_limits":([r["boundAngles"] for r in rig],"Derived"),
        "musculotendon_actuation_pathways":("Outside this renal engineering specimen","ModelAssumption"),
        "multiscale_strata_l0_l6":(["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived"),
    }
    fields=[{"name":k,"value":v,"claim_basis":basis} for k,(v,basis) in parts.items()]
    n.write_json(root/"parameter-ledger.json",{**RIGHTS,"subjectClass":"HumanAnatomy","fields":fields})
    payload={"subject_class":"HumanAnatomy","asset_10d_path":str(leaf),"fields":fields,
        "data_ttl":(root/"element.n3").read_text(encoding="utf-8"),"shapes_ttl":(root/"element.shacl.ttl").read_text(encoding="utf-8")}
    requests=(
        {"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26","capabilities":{},"clientInfo":{"name":PRODUCER,"version":"1"}}},
        {"jsonrpc":"2.0","method":"notifications/initialized"},
        {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":payload}},
    )
    assert n.sha(n.SYNTH)==n.SYNTH_SHA
    env=dict(os.environ,SYNTH_INPUT_ROOT="C:/github",SYNTH_OUTPUT_ROOT=str(ROOT))
    result=subprocess.run([str(n.SYNTH),"mcp"],cwd=root,env=env,input="\n".join(map(json.dumps,requests))+"\n",
                          capture_output=True,encoding="utf-8",timeout=180,check=True)
    rows=[json.loads(line) for line in result.stdout.splitlines() if line.startswith("{")]
    response=next(x["result"] for x in rows if x.get("id")==2)
    doc=response.get("structuredContent") or json.loads(response["content"][0]["text"])
    assert doc["status"]=="pass" and doc["shacl_extension_validation"]["conforms"],doc["qudt_and_citation_violations"]
    return n.write_json(root/"native-model-validation.json",{**RIGHTS,**doc})


