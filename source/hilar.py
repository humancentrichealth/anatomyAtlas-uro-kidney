# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure medial capsular interception and vessel registration in physical metres."""
from concurrent.futures import ThreadPoolExecutor
from sys import argv
from author import ROOT
from renal_polar_trial import SIDES,world,vessel
from physical import points,RIGHTS
import native_pipeline as n

def radial_hits(surface,axis,p):
    u,v=((axis+1)%3,(axis+2)%3)
    results=[]
    for a,b,c in surface:
        if not min(a[u],b[u],c[u])<=p[u]<=max(a[u],b[u],c[u]) or not min(a[v],b[v],c[v])<=p[v]<=max(a[v],b[v],c[v]):
            continue
        dx,dy=b[u]-a[u],b[v]-a[v]
        ex,ey=c[u]-a[u],c[v]-a[v]
        den=dx*ey-dy*ex
        if abs(den)<1e-16:
            continue
        px,py=p[u]-a[u],p[v]-a[v]
        fa,fb=(px*ey-py*ex)/den,(dx*py-dy*px)/den
        if min(fa,fb)>=0 and fa+fb<=1:
            results.append(a[axis]+fa*(b[axis]-a[axis])+fb*(c[axis]-a[axis]))
    return sorted(set(round(i,8) for i in results))

def measure(root):
    evidence={}
    for side in SIDES:
        geo=root/(side+"-capsular-envelope.10d")
        mesh=n.mesh_surface(geo)
        for role in ("artery","vein"):
            ring=vessel(side,role)[-1]
            tube=root/(side+"-renal-"+role+"-wall.10d")
            tube_vertices,_=points(tube)
            ring_native=[min(tube_vertices,key=lambda actual:sum((a-b)**2 for a,b in zip(expected,actual))) for expected in ring]
            from math import dist
            ring_delta=max(dist(a,b) for a,b in zip(ring,ring_native))
            assert ring_delta<5e-6,(side,role,ring_delta)
            ring=ring_native
            anchor=tuple(sum(p[k] for p in ring)/len(ring) for k in range(3))
            direction=1 if side=="left" else -1
            ax=radial_hits(mesh,0,anchor)
            med=(min if direction>0 else max)(ax)
            intercept=[]
            for x,y,z in ring:
                vals=radial_hits(mesh,0,(x,y,z))
                point=(min if direction>0 else max)(vals) if vals else None
                if point is not None:
                    intercept.append([tuple(round(v*1000,4) for v in (x,y,z)),round(direction*(point-x)*1000,4),
                                      round((point/.001-66) if side=="left" else -(point/.001+66)/.97,4)])
            local_yz=(anchor[1],anchor[2])
            samples=[]
            for dy in (-15,-10,-5,0,5,10,15):
                for dz in (-10,-5,0,5,10):
                    hits=radial_hits(mesh,0,(0,anchor[1]+dy*.001,anchor[2]+dz*.001))
                    if hits:
                        val=(min if direction>0 else max)(hits)
                        samples.append([dy,dz,val*1000,direction*(anchor[0]-val)*1000])
            vrole={**RIGHTS,"source":n.pin(geo),"vesselSource":n.pin(root/(side+"-renal-"+role+"-wall.10d")),
                   "renalFacingEndAnchorMm":[x*1000 for x in anchor],"medialHilarInterceptionMm":med*1000,
                   "centreClearanceMm":direction*(med-anchor[0])*1000,"minPeripheralClearanceMm":min(i[1] for i in intercept),
                   "maxPeripheralClearanceMm":max(i[1] for i in intercept),
                   "limitingCapsuleLocalXmm":min(i[2] for i in intercept),"witnesses":intercept,
                   "nativeFittedRimMaximumVertexDeltaM":ring_delta,"capsularRecessNeighbourhoodMm":samples,
                   "maximumInwardPenetrationPastMeasuredFlankingCapsularLevelMm":max(i[3] for i in samples)}
            evidence[(side+"-"+role)]=vrole
    return evidence

if __name__=="__main__":
    r=measure(ROOT/argv[1]/"geometry/export")
    for name,x in r.items():
        print(name,x["centreClearanceMm"],x["minPeripheralClearanceMm"],x["maxPeripheralClearanceMm"],x["limitingCapsuleLocalXmm"],flush=True)
    print(n.write_json(ROOT/argv[1]/"hilar-registration-probe.json",r))
