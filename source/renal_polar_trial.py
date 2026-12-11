# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Bilateral renal capsular envelope, collecting casts and registered regional walls."""
from math import cos, sin, pi, exp, hypot
from branch import branches

MM=.001
SIDES=("left","right")

def world(side,p):
    x,y,z=p
    return ((66+x if side=="left" else -66-.97*x)*MM,(y if side=="left" else y-12)*MM,(z if side=="left" else .96*z)*MM)

def rings(stations,n=48,indent=False):
    result=[]
    for x,y,z,rx,rz in stations:
        row=[]
        for i in range(n):
            t=2*pi*i/n
            h=(max(0,-cos(t))**6)*exp(-((y-5)/29)**2) if indent else 0
            row.append(((x+rx*cos(t)+(5.3-4.7*exp(-((y+5)/11)**2))*h)*MM,y*MM,(z+(rz+(3.5*exp(-((y+7)/10)**2) if indent else 0))*sin(t)*(1-.07*cos(t)))*MM))
        result.append(row)
    return result

CAPSULE=[
 (0,55,0,1.3,1.0),(1,53,0,8,6),(2,50,0,13,9.5),(3,46,0,18,11.8),
 (4,41,-1,22,14),(4,35,-1,24.5,16),(4,29,-1.4,26,17.4),(4,23,-1.5,26.8,18.3),
 (4,17,-1.2,26.7,19.2),(4,11,-1.4,26.1,20.1),(4,5,-1.4,25,20),
 (4,-2,-1.5,24.4,19.8),(5,-10,-1.4,23.9,19.9),(6,-15,-1,21,18.8),
 (7,-21,-1,20.5,18),(7,-27,-.6,20,17.4),(7,-33,-.5,18.7,15.6),
 (7,-39,0,16,12.8),(7,-44,0,12.6,9.4),(7,-48,0,8,6),(7,-51.5,0,2,1.6),
]
URETER_EXTERIOR=[
 (-19,-17,-10,10),(-24,-23,-11,7.1),(-25,-31,-11,5.9),(-24,-44,-10,5.5),
 (-22,-57,-9,5.4),(-20,-73,-8,5.2),(-20,-90,-7,5.0),(-21,-108,-6,5.1),
 (-24,-126,-4,5.2),(-26,-145,-3,5.1),(-27,-164,-3,5),
]
COLLECTING=[
 (-27,-162,-3,2.6,2.5),(-27,-154,-3,2.75,2.7),(-26,-145,-3,2.8,2.8),
 (-24,-126,-4,2.8,2.8),(-21,-108,-6,2.8,2.75),(-20,-90,-7,2.8,2.7),
 (-20,-73,-8,2.75,2.7),(-22,-57,-9,2.9,2.85),(-24,-44,-10,3,2.9),
 (-25,-31,-11,3.25,3.2),(-24,-24,-11,3.65,3.4),(-21,-19,-10,4.7,3.9),
 (-15,-14,-8,6.0,4.7),(-7.8,-9,-5.7,6.2,5.1),(-5,-4,-5.8,8.0,6.0),
 (-4,1,-5.8,8.6,6.3),(-1,7,-5.4,7.3,5.8),(1,13,-5.1,6.8,5.4),
 (2,19,-5.1,6.3,5),(4,26,-5.2,5.8,4.8),(6,32,-5,5.4,4.5),(7,38,-4,5.8,4.6),
 (8,42,-3,6.3,4.5),(8,44,-3,5,3.8),
]
FORKS=[
 (13,True,[(-3,-5,-6,2.2),(4,-4,-6,3.1),(10,-7,-6,3.4),(15,-13,-5.5,4.0),(17,-22,-5,4.2),(16,-29,-4,5.1),(14,-34,-3.5,4.3)]),
 (16,True,[(4,11,-5,3.6),(10,12,-5,3.3),(14,13,-5,4.3),(17,14,-5,4.8),(20,15,-5,4.4)]),
 (18,False,[(-2,22,-5,2.9),(-7,25,-5,2.9),(-9,29,-4,3.5),(-11,32,-4,4.55),(-12,34,-4,3.8)]),
 (20,True,[(11,35,-5,2.9),(14,37,-5,3.1),(17,39,-5,4.15),(17,42,-5,3.4)]),
]

def transfer(side, r, flip=False):
    # Ring traversal reverses only when required by reflection or inward material normal.
    return [[world(side,[a/MM for a in p]) for p in (row[::-1] if ((side=="right")!=flip) else row)] for row in r]

def renal_envelope(side, crop=False):
    ureter=[row for row in URETER_EXTERIOR if not crop or row[1]>=-57]
    if crop=="shift":
        ureter=ureter[:-1]+[(-22.77,-52,-9.38,5.44)]
    elif crop=="short":
        ureter=[row for row in URETER_EXTERIOR if row[1]>=-31]
    return [(transfer(side,p,True),n) for p,n in branches(rings(CAPSULE,indent=True),[(12,False,ureter)],splay=True)]

def collecting(side, negative=True, crop=False):
    count=11 if crop=="short" else (8 if crop else 0)
    if crop=="short":
        cap=(-24.72,-29,-11,3.36,3.26)
    elif crop=="shift":
        cap=(-23.08,-50,-9.54,2.95,2.88)
    else:
        cap=(-22.3,-55,-9.15,2.92,2.86)
    stations=([cap] if crop else [])+COLLECTING[count:]
    shift=count-1 if crop else 0
    return [(transfer(side,p,negative),n) for p,n in branches(rings(stations),[(i-shift,s,sp) for i,s,sp in FORKS],.00048,13-shift)]

def tube(stations,n=48):
    out=[]
    for i,(x,y,z,ry,rz) in enumerate(stations):
        before,after=stations[max(0,i-1)],stations[min(len(stations)-1,i+1)]
        dx=after[0]-before[0]
        dy=after[1]-before[1]
        length=hypot(dx,dy)
        out.append([((x-dy/length*ry*cos(t))*MM,(y+dx/length*ry*cos(t))*MM,(z+rz*sin(t))*MM)
                    for t in (2*pi*j/n for j in range(n))])
    return out

def vessel(side, role, inside=False):
    vein=role=="vein"
    z=14 if vein else 3.5
    y=9 if vein else 21
    medial= -54 if side=="left" else (-46 if vein else -52)
    radius=5.75 if vein else 4.75
    trim=2 if inside else 0
    end=-17.45 if vein else -19.13
    end_z=11.55 if vein else 3.5
    end_r=4.3 if vein else 4.15
    thick=2.25 if inside else 0
    span=[(medial+trim,y+2,z+.3,radius-.65),(medial+3.5,y+2,z+.3,radius-.3),
          (medial+8,y+1.2,z+.2,radius),(medial+14,y+.2,z,radius),
          (-27,y,z,radius),(-24,y+.15,z-.5 if vein else z,radius-.3),
          (end-trim,y+.55,end_z,end_r)]
    path=tube([(x,y,z,r-thick,.9*r-thick) for x,y,z,r in span])
    slope=.65 if vein else .12
    # Hilar-facing rims conform to the capsular recess in coronal projection.
    for i,factor in ((-2,.25),(-1,1.0)):
        basis_z=span[i][2]*MM
        path[i]=[(x+factor*slope*(point_z-basis_z),point_y,point_z) for x,point_y,point_z in path[i]]
    return transfer(side,path,not inside)

def pyramid(side, cup):
    cx,cy,cz,r= cup
    sign=-1 if cy<-20 else 1
    stations=[(cx+out,cy+sign*dy,cz+up,rx,rz) for dy,out,up,rx,rz in
       ((-.4,0,0,.45,.45),(1,.2,0,1.4,1.3),(2.8,.45,.8,2.7,2.5),
        (4.6,1.6,1.1,min(r,4.3),3.6),(6.4,2,1.7,min(r+1,5.3),4.4))]
    return transfer(side,rings(stations,32),sign<0)

def cortical_interface(side):
    stations=[(x,y*.88,z,rx*.76,rz*.74) for x,y,z,rx,rz in CAPSULE]
    return transfer(side,rings(stations,48,True),True)

def cortical_columns(side):
    positions=[(9,7,8),(3,23,7.5),(10,31,7.5),(3,38,7)]
    return [transfer(side,rings([(x,y+d,z,rx,rz) for d,rx,rz in
        ((-2.4,.8,1.0),(-1.5,2.0,3.0),(0,2.8,4.4),(1.5,2.1,3.0),(2.4,.7,1.1))],24))
        for x,y,z in positions]

def ureter_motion(side,phase,inside):
    # Finite abdominal window, with a traveling radial contraction at fixed wall station.
    ctr={"rest":None,"proximal":-52,"middle":-88,"distal":-130}[phase]
    stations=[]
    for y in range(-150,-35,2):
        for a,b in zip(COLLECTING,COLLECTING[1:]):
            if a[1]<=y<=b[1]:
                f=(y-a[1])/(b[1]-a[1])
                x,z,rx,rz=(a[j]+f*(b[j]-a[j]) for j in (0,2,3,4))
                break
        activated=.34*exp(-((y-ctr)/12.0)**2) if ctr is not None else 0
        if inside:
            if y in (-150,-36):
                continue
            rx*=1-activated
            rz*=1-activated
        else:
            # Map contracted lumen to a local incompressible wall cross section.
            wall_area_parameter_x=(rx+2.35)**2-rx**2
            wall_area_parameter_z=(rz+2.35)**2-rz**2
            rx=((rx*(1-activated))**2+wall_area_parameter_x)**.5
            rz=((rz*(1-activated))**2+wall_area_parameter_z)**.5
        stations.append((x,y,z,rx,rz))
    return transfer(side,rings(stations,32),inside)

def distal_registered(side):
    from branch import centre
    drop=0 if side=="left" else -.012
    outer,_=renal_envelope(side)[2]
    inner,_=collecting(side)[1]
    exterior=[row for row in outer if centre(row)[1]<=-.0439+drop]
    inside=[row for row in inner if centre(row)[1]<=-.0439+drop]
    edge=inside[-1]
    prior=inside[-2]
    # A finite end plane below the native shared Y=-44 mm ring gives a wall.
    new=[[a+(b-a)*2/13 for a,b in zip(pa,pb)] for pa,pb in zip(edge,prior)]
    inside[-1]=new
    return exterior,inside

def fitted_pyramid(side,index):
    """Register a solid medullary pyramid behind the actual papillary terminal face."""
    from branch import centre
    pieces=collecting(side,False)
    rows=pieces[2+3*index][0] if index<4 else pieces[-2][0]
    x,y,z=centre(rows[-1])
    direction=-1 if index==0 else 1
    boundary=(min if direction<0 else max)(p[1] for p in rows[-1])
    rings_mm=((.9,.22),(1.6,.5),(2.4,.9),(3.35,1.4),(4.45,2.15),(5.5,2.8))
    return [[(x+r*MM*cos(t),boundary+direction*d*MM,z+r*MM*sin(t))
             for t in (direction*2*pi*j/32 for j in range(32))] for d,r in rings_mm]
