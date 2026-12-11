# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native geometry, tissue and fluid-path evidence for both sides."""
from functools import lru_cache
from collections import deque
from struct import unpack_from
from itertools import product
from pathlib import Path
from sys import argv
import json
import native_pipeline as n
from author import CAVITIES,PLANES,ROOT,SLUG
from renal import COLLECTING,FORKS,SIDES,world
from crossings import surface_pair_screen

RUN="native-e"
RIGHTS={"copyright":n.RIGHTS,"license":n.LICENSE,"licenseUrl":n.LICENSE_IRI}
NEIGHBORS=tuple(tuple(sign*x for x in d) for d in product((0,1),repeat=3) if any(d) for sign in (-1,1))

def output(case):
    return ROOT/RUN/case/"export"

def world_mm(side,p):
    return tuple(x*1000 for x in world(side,p))

def points(path):
    q,faces,lo,hi=n.mesh_sections(path)
    return [tuple(a+v*(b-a)/65535 for v,a,b in zip(row,lo,hi)) for row in q],faces

def field_values(path):
    dims,step,level,at,cell=n.decode_field(path)
    return dims,step,level,lru_cache(maxsize=None)(at),cell

def probe_field(path,seed_point,positive,negatives,expect_closed):
    dims,step,level,at,cell=field_values(path)
    seed=cell(seed_point)
    def describe(point):
        q=cell(point)
        if not all(0<=i<wide for i,wide in zip(q,dims)):
            raise ValueError((point,q,dims))
        return {"pointMm":point,"nativeNode":q,"signedDistanceMm":1000*at(q)}
    seeds=[describe(p) for p in (seed_point,*positive)]
    barriers=[describe(p) for p in negatives]
    assert all(r["signedDistanceMm"]>0 for r in seeds),seeds
    assert all(r["signedDistanceMm"]<0 for r in barriers),barriers
    parents={seed:None}
    search=deque([seed])
    end=None
    while search:
        curr=search.popleft()
        edge=any(i in (0,w-1) for i,w in zip(curr,dims))
        if edge and end is None:
            end=curr
            if not expect_closed:
                break
        for dx,dy,dz in NEIGHBORS:
            a,b,c=curr
            test=(a+dx,b+dy,c+dz)
            if test not in parents and all(0<=i<w for i,w in zip(test,dims)) and at(test)>0:
                parents[test]=curr
                search.append(test)
    assert (end is None)==expect_closed,(len(parents),end)
    if expect_closed:
        assert all(tuple(q["nativeNode"]) in parents for q in seeds)
    route=[]
    if end is not None:
        while end is not None:
            route.insert(0,end)
            end=parents[end]
    origin=unpack_from("<3f",path.read_bytes(),12)
    route_m=[{"positionM":[o+s*i for o,s,i in zip(origin,step,ix)],"signedDistanceM":at(ix)} for ix in route]
    landmark_routes=[]
    if expect_closed:
        for witness in seeds[1:]:
            point=tuple(witness["nativeNode"])
            segment=[]
            while point is not None:
                segment.append({"positionM":[o+d*j for o,d,j in zip(origin,step,point)],"signedDistanceM":at(point)})
                point=parents[point]
            landmark_routes.append({"landmark":witness,"positivePath":list(reversed(segment)),
                                    "signedMinimumMm":1000*min(node["signedDistanceM"] for node in segment)})
    return {"field":n.pin(path),"anchorMetres":[.001*v for v in seed_point],"nativeRouteCoordinates":route_m,"effectiveGrid":dims,"refinementLevel":level,"spacingMm":[s*1000 for s in step],
            "nativePositiveNodesAtStop":len(parents),"landmarkRoutes":landmark_routes,"closed":expect_closed,"seedAndLandmarks":seeds,
            "negativeBoneWitnesses":barriers,"positiveExitInNativeNodes":route,
            "exitMinimumSignedMm":min((at(p)*1000 for p in route),default=None)}

def inspect_fields():
    report={}
    for side in SIDES:
        name=f"urinary_{side}"
        field=output(name)/(name+".sdfb")
        rows=[]
        seed=world_mm(side,(-24,-126,-4))
        anchors=[("abdominal-distal",(-27,-151,-3)),("abdominal-mid",(-20,-91,-7)),
                 ("abdominal-proximal",(-24,-44,-10)),("pelvic-funnel",(-17,-15,-8)),
                 ("pelvis",(-7,-4,-6.5)),("upper-infudibulum",(2,27,-5)),
                 ("upper-cup",(8,41,-3))]
        for i,(_,_,spur) in enumerate(FORKS,1):
            x,y,z,_=spur[-2]
            anchors.append((f"calyceal-terminal-{i}",(x,y,z)))
        neg=[(16,-6,10),(18,15,3),(-21,-108,-1.5)]
        for p in [seed]+[world_mm(side,p) for _,p in anchors]+[world_mm(side,p) for p in neg]:
            dims,step,level,at,cell=field_values(field)
            vertex=cell(p)
            sign=at(vertex)
            rows.append((p,vertex,round(sign*1000,4)))
        print(name,rows,flush=True)
        for role in ("artery","vein"):
            case=f"vascular_{side}_{role}"
            f=output(case)/(case+".sdfb")
            vein=role=="vein"
            y,z=(9,14) if vein else (21,3.5)
            mid=-54 if side=="left" else (-46 if vein else -52)
            pos=[world_mm(side,(mid+5,y+1.5,z)),world_mm(side,(mid+13,y+.4,z)),world_mm(side,(-28,y,z)),world_mm(side,(-21.4,9.5,12.5) if vein else (-22.3,21.5,3.5))]
            negs=[world_mm(side,(mid+11,y+.45,z+(4 if vein else 3.1)))]
            try:
                report[case]=probe_field(f,pos[0],pos[1:],negs,True)
                print(case,"bounded",report[case]["nativePositiveNodesAtStop"],flush=True)
            except Exception as exc:
                print(case,repr(exc),flush=True)
        try:
            report[name]=probe_field(field,seed,[world_mm(side,p) for _,p in anchors],[world_mm(side,p) for p in neg],True)
            print(name,"bounded",report[name]["nativePositiveNodesAtStop"],flush=True)
        except Exception as exc:
            print(name,repr(exc),flush=True)
    return report

if __name__=="__main__":
    inspect_fields()

def role_contours(path,plane):
    result=n.cut_contours(n.mesh_surface(path),plane,all_areas=True,keep_polygon=False)
    assert result["openVertices"]==0,result
    return result

def registered_caps(geo,left,right,vessels):
    results=[]
    for side,folder in (("left",left),("right",right)):
        exp=folder/"export"
        leaf=next(exp.glob("urinary_*.10d"))
        for section in sorted((exp/"sections").glob("*.json")):
            doc=json.loads(section.read_bytes())
            plane=tuple(doc["plane_abcd"])
            native=role_contours(leaf,plane)
            assert doc["source_sha256"]==n.sha(leaf)
            local_probe=(side=="right" and "axial-renal-hilum-pelvis" not in section.name)
            assert local_probe or doc["cut_wall_triangles"]>=200
            results.append({"source":n.pin(leaf),"descriptor":n.pin(section),"role":CAVITIES[0],"side":side,
                           "plane":plane,"reportedLumenTriangles":doc["lumen_triangles"],"reportedWallTriangles":doc["cut_wall_triangles"],
                           "physicalContours":native})
    for side in SIDES:
        for role in ("artery","vein"):
            key=f"vascular_{side}_{role}"
            exp=vessels[role]/key/"export"
            leaf=exp/(key+".10d")
            section=next((exp/"sections").glob("*.json"))
            doc=json.loads(section.read_bytes())
            plane=tuple(doc["plane_abcd"])
            native=role_contours(leaf,plane)
            assert doc["source_sha256"]==n.sha(leaf)
            assert doc["cut_wall_triangles"]>=200 and doc["lumen_triangles"]>=350
            results.append({"source":n.pin(leaf),"descriptor":n.pin(section),"role":CAVITIES[1],"type":role,"side":side,
                           "plane":plane,"reportedLumenTriangles":doc["lumen_triangles"],"reportedWallTriangles":doc["cut_wall_triangles"],
                           "physicalContours":native})
    full=[]
    for name,plane in PLANES:
        visible=geo/"controls"/(name+".10d")
        full.append({"name":name,"plane":plane,"source":n.pin(visible),"tissueOnly":True,
                     "physicalContours":role_contours(geo/"anatomy.10d",plane)})
    return {"localCutaways":results,"exactWholeTissueControls":full}

def registered_source(local,chart,whole):
    from math import dist
    l=n.mesh_surface(local)
    c=n.mesh_surface(chart)
    assert len(l)==len(c),(local,chart,len(l),len(c))
    worst=max(dist(a,b) for one,two in zip(l,c) for a,b in zip(one,two))
    assert worst<8e-6,(local,chart,worst)
    return {"localSource":n.pin(local),"primaryChartSource":n.pin(chart),"primary":n.pin(whole),
            "coordinateMap":"identity metres","matchingNativeTriangles":len(l),"maximumVertexDeltaM":worst}


def local_fluid_routes(geo,left,right,vessels,primary,polar,only=None):
    """Choose anchors from true same-plane lumen loops, then audit native D14 signs."""
    results=[]
    for side,region in (("left",left),("right",right)):
        if only and side!=only:
            continue
        exp=region/"export"
        leaf=next(exp.glob("urinary_*.10d"))
        field=leaf.with_suffix(".sdfb")
        chart=geo/(side+"-urinary-wall.10d")
        dims,step,level,at,cell=field_values(field)
        crop="crop" in region.name
        seed=world_mm(side,(-24,-46,-10) if crop else (-24,-126,-4))
        expected=[
            ("abdominal-distal",(-27,-151,-3)),("abdominal-mid",(-20,-91,-7)),
            ("abdominal-proximal",(-24,-44,-10)),("pelvic-funnel",(-15,-15,-8)),
            ("pelvis",(-3,-4,-5.8)),("cranial-infundibulum",(-1,25,-5)),
            ("superior-terminal",(4,41,-3)),
        ]
        if crop:
            expected=expected[2:]
        expected+= [(f"papillary-cup-{i+1}",tuple(spur[-2][:3])) for i,(_,_,spur) in enumerate(polar.FORKS)]
        station_witnesses=[]
        wanted=[]
        for name,coord in expected:
            desired=world_mm(side,coord)
            cut=role_contours(chart,(0,1,0,-desired[1]*.001))
            options=sorted(cut["cavities"],key=lambda row:sum((1000*a-b)**2 for a,b in zip(row["centroidM"],desired)))
            assert options,(side,name,desired,cut)
            chosen=options[0]
            point=tuple(1000*q for q in chosen["centroidM"])
            wanted.append(point)
            station_witnesses.append({"name":name,"targetPointMm":point,"exactNativeAreaMm2":chosen["areaMm2"],"allPhysicalApertures":options})
        guards=((16,-6,10),(18,15,3)) if crop else ((16,-6,10),(18,15,3),(-21,-108,-1.5))
        negs=[world_mm(side,p) for p in guards]
        try:
            path=probe_field(field,seed,wanted,negs,True)
        except AssertionError as observed:
            if side!="right" or not crop:
                raise
            actual_exits=exterior_escape(field,leaf,seed)
            assert actual_exits and all(len(q["triangleCrossings"])==2 for q in actual_exits),actual_exits
            inner=geo/(side+"-urinary-inner-boundary.10d")
            path=guarded_true_path(field,inner,seed,wanted)
            path["nativeSignedInteriorAnchors"]=len(wanted)+1
            path["closedRawNativeComponent"]=False
            path["rawNativeExteriorDisposition"]=str(observed)
            path["lateralNumericalWallShortcuts"]=actual_exits
            dims,step,level,at,cell=field_values(field)
            path["negativeTissueBarriers"]=[{"anchorMm":p,"signedDistanceMm":1000*at(cell(p))} for p in negs]
            assert all(row["signedDistanceMm"]<0 for row in path["negativeTissueBarriers"])
        registration=registered_crop(leaf,chart,primary,side) if crop else registered_source(leaf,chart,primary)
        results.append({"side":side,"role":"urinary","signedRoute":path,"registeredSource":registration,
                        "terminalCrossSections":station_witnesses,"urineNetwork":"separate from contralateral and vascular compartments"})
    if only:
        return results
    for side in SIDES:
        for role in ("artery","vein"):
            case=f"vascular_{side}_{role}"
            leaf=vessels[role]/case/"export"/(case+".10d")
            vein=role=="vein"
            y,z=(9,14) if vein else (21,3.5)
            mid=-54 if side=="left" else (-46 if vein else -52)
            pos=[world_mm(side,(mid+5,y+1.5,z)),world_mm(side,(mid+13,y+.4,z)),world_mm(side,(-28,y,z)),world_mm(side,(-21.4,9.5,12.5) if vein else (-22.3,21.5,3.5))]
            negs=[world_mm(side,(mid+11,y+.45,z+(4 if vein else 3.1)))]
            path=probe_field(leaf.with_suffix(".sdfb"),pos[0],pos[1:],negs,True)
            results.append({"side":side,"role":role,"signedRoute":path,"registeredSource":registered_source(leaf,geo/(side+"-renal-"+role+"-wall.10d"),primary)})
    return results

def exterior_escape(field,leaf,seed):
    from math import fsum
    from crossings import surface_pair_screen
    path=probe_field(field,seed,[],[],False)
    mesh=n.mesh_surface(leaf)
    def sub(a,b):
        return tuple(x-y for x,y in zip(a,b))
    def dot(a,b):
        return fsum(x*y for x,y in zip(a,b))
    def cross(a,b):
        return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
    intersections=[]
    for first,second in zip(path["nativeRouteCoordinates"],path["nativeRouteCoordinates"][1:]):
        a,b=(p["positionM"] for p in (first,second)); ray=sub(b,a)
        lower=[min(x,y) for x,y in zip(a,b)]; upper=[max(x,y) for x,y in zip(a,b)]
        hits=[]
        for i,(p,q,r) in enumerate(mesh):
            if any(min(p[k],q[k],r[k])>upper[k] or max(p[k],q[k],r[k])<lower[k] for k in range(3)):
                continue
            d1,d2=sub(q,p),sub(r,p)
            h=cross(ray,d2); det=dot(d1,h)
            if abs(det)<1e-17:
                continue
            s=sub(a,p); u=dot(s,h)/det
            v=dot(ray,cross(s,d1))/det
            t=dot(d2,cross(s,d1))/det
            if min(u,v,t)>0 and u+v<1 and t<1:
                hits.append((i,t))
        if hits:
            intersections.append({"a":first,"b":second,"triangleCrossings":hits})
    return intersections

def whole_reference_field(leaf):
    field=leaf.with_suffix(".sdfb")
    rows=[]
    for side in SIDES:
        for label,pos in (("ureter",(-24,-126,-4)),("pelvis",(-12,-12,-7)),("artery",(-35,21,3.5)),("vein",(-34,9,14))):
            p=world_mm(side,pos)
            dims,step,lev,at,cell=field_values(field)
            signed=at(cell(p))
            try:
                found=probe_field(field,p,[],[],True)
            except AssertionError as problem:
                found={"closed":False,"diagnostic":str(problem)}
            rows.append({"side":side,"position":label,"nativeSignMm":signed*1000,"component":found})
    return {**RIGHTS,"source":n.pin(leaf),"rawPrimaryField":n.pin(field),"wholeNominalGrid":56,"effectiveGrid":dims,
            "primaryRole":"Whole specimen field and exact control context. The same-frame registered secondary fields score the named loci.",
            "rawWholeDiagnostics":rows}

def registered_crop(local,chart,whole,side):
    from collections import defaultdict
    from itertools import permutations
    from math import floor,dist
    drop=0 if side=="left" else -.012
    lo=-.043+drop
    def eligible(surface):
        return [tri for tri in surface if min(p[1] for p in tri)>=lo]
    local_tris=eligible(n.mesh_surface(local))
    full_tris=eligible(n.mesh_surface(chart))
    grid=defaultdict(list)
    step=.00015
    def key(t):
        return tuple(floor(sum(p[k] for p in t)/(3*step)) for k in range(3))
    for t in full_tris:
        grid[key(t)].append(t)
    largest=0
    used=0
    for t in local_tris:
        a,b,c=key(t)
        neigh=[u for x,y,z in product((-1,0,1),repeat=3) for u in grid.get((a+x,b+y,c+z),())]
        delta=min((max(dist(p,q) for p,q in zip(t,v)) for u in neigh for v in permutations(u)),default=.1)
        assert delta<8e-6,(side,t,delta)
        used+=1
        largest=max(largest,delta)
    assert used>=5500 and used==len(full_tris),(used,len(full_tris))
    distal=ROOT/"native-i-distal"/side/"export"/(side+"-abdominal-ureter-window.10d")
    overlap=[]
    for y in (-51,-49):
        plane=(0,1,0,-(y*.001+drop))
        measures=[role_contours(p,plane)["cavities"] for p in (chart,local,distal)]
        assert all(len(rows)==1 for rows in measures),measures
        areas=[rows[0]["areaMm2"] for rows in measures]
        assert max(areas)-min(areas)<1.7,areas
        p=tuple(1000*q for q in measures[0][0]["centroidM"])
        frames=[]
        for path in (local.with_suffix(".sdfb"),distal.with_suffix(".sdfb")):
            dim,d,lev,at,cell=field_values(path)
            node=cell(p)
            assert all(0<=j<dx for j,dx in zip(node,dim)) and at(node)>0,(p,path,node)
            frames.append({"field":n.pin(path),"nativeNode":node,"signedDistanceMm":1000*at(node)})
        overlap.append({"axialPlane":plane,"sameFrameTrueUrinaryApertureMm2":areas,"orderedSources":["full","proximal","distal"],
                        "sharedPhysicalCentroidMm":p,"signedPositiveOverlap":frames})
    return {"localSource":n.pin(local),"primaryChartSource":n.pin(chart),"primary":n.pin(whole),"distalSource":n.pin(distal),
            "coordinateMap":"identity metres","unchangedNativeTrianglesAboveMatchCoordinate":used,"matchedAboveYMetres":lo,
            "maximumVertexDeltaM":largest,"proximalCropNotes":"Finite chart cropped below proximal ureter at left y−57 mm; the right chart shifts 12 mm inferior. Only the closure and immediate crop-adjacent bands differ.",
            "coRegisteredOverlap":overlap}

def solid_detail_report(geo,detail):
    from concurrent.futures import ThreadPoolExecutor
    def side_check(side):
        inner=geo/(side+"-urinary-inner-boundary.10d")
        native_points,faces=points(inner)
        nodes=sorted(detail.glob(side+"-medullary-*.10d"))+sorted((detail/"layers").glob(side+"-renal-column*.10d"))
        assert len(nodes)==9
        descriptions=[]
        for leaf in nodes:
            pp,tt=points(leaf)
            faces.extend(tuple(i+len(native_points) for i in tri) for tri in tt)
            native_points.extend(pp)
            top=n.topology_probe(leaf)
            assert not top["degenerateTriangles"] and len(top["components"])==1
            entry=top["components"][0]
            assert not entry["openEdges"] and not entry["nonmanifoldEdges"] and not entry["windingDefects"]
            descriptions.append({"leaf":n.pin(leaf),"mesh":top})
        cross=surface_pair_screen(native_points,faces,report_limit=8)
        assert cross["crossingPairs"]==0,cross
        return {"laterality":side,"innerUrinaryBoundary":n.pin(inner),"pyramidsAndColumns":descriptions,
                "corticomedullaryInterface":n.pin(detail/"layers"/(side+"-corticomedullary-interface.10d")),
                "combinedProperCrossingScreen":cross,"interpretation":"Same-frame teaching tissue leaves occupy solid renal locations beside the true native urinary aperture."}
    with ThreadPoolExecutor(max_workers=2) as pool:
        return list(pool.map(side_check,SIDES))

def guarded_true_path(field,inner,seed,witnesses):
    """Replay a signed field through the actual enclosed native urinary boundary."""
    from collections import defaultdict
    from math import floor
    surface=n.mesh_surface(inner)
    dims,step,level,at,cell=field_values(field)
    origin=unpack_from("<3f",field.read_bytes(),12)
    bins=defaultdict(list)
    width=.0015
    for tri in surface:
        rows=[range(floor(min(p[i] for p in tri)/width),1+floor(max(p[i] for p in tri)/width)) for i in (1,2)]
        for a,b in product(*rows):
            bins[a,b].append(tri)

    @lru_cache(maxsize=None)
    def intervals(y,z):
        roots=[]
        for a,b,c in bins[floor(y/width),floor(z/width)]:
            u,v=b[1]-a[1],b[2]-a[2]
            w,x=c[1]-a[1],c[2]-a[2]
            den=u*x-v*w
            if abs(den)<1e-16:
                continue
            t,h=(y-a[1],z-a[2])
            q,r=(t*x-h*w)/den,(h*u-t*v)/den
            if min(q,r)>=0 and q+r<=1:
                roots.append(a[0]+q*(b[0]-a[0])+r*(c[0]-a[0]))
        ordered=sorted(set(round(v,8) for v in roots))
        return list(zip(ordered[::2],ordered[1::2]))

    def coordinates(q):
        return tuple(o+d*i for o,d,i in zip(origin,step,q))

    def inside(p):
        return any(lo+1e-7<p[0]<hi-1e-7 for lo,hi in intervals(p[1],p[2]))

    start=cell(seed)
    wanted={tuple(cell(p)):p for p in witnesses}
    assert inside(coordinates(start)) and at(start)>0
    parents={start:None}
    work=deque([start])
    while work:
        p=work.popleft()
        w=coordinates(p)
        for d in NEIGHBORS:
            q=tuple(a+b for a,b in zip(p,d))
            if q in parents or not all(0<=v<lim for v,lim in zip(q,dims)) or at(q)<=0:
                continue
            v=coordinates(q)
            if not inside(v):
                continue
            if not all(inside(tuple((1-t)*a+t*b for a,b in zip(w,v))) for t in (.25,.5,.75)):
                continue
            parents[q]=p
            work.append(q)
    paths=[]
    for q,p in wanted.items():
        assert q in parents,(p,q,at(q),inside(coordinates(q)))
        node=q
        route=[]
        while node is not None:
            route.append({"positionM":coordinates(node),"signedDistanceM":at(node)})
            node=parents[node]
        paths.append({"targetPointMm":p,"signedMinimumMm":1000*min(a["signedDistanceM"] for a in route),
                      "positivePath":list(reversed(route))})
    return {"field":n.pin(field),"physicalBoundary":n.pin(inner),"effectiveGrid":dims,"refinementLevel":level,
            "nativePositiveNodesWithinExactUrinaryMesh":len(parents),"allNamedNativeAnchorsReached":True,
            "verifiedActualMeshGuardedRoute":True,"rawClosureStatus":"Exterior alias through measured lateral tissue wall",
            "landmarkRoutes":paths}
