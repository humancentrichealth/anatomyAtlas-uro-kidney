# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Registered branch ring patches adapted from the native Wave 65 fetal model."""
from math import atan2, hypot, sin, cos, pi
MM=0.001

def split_ring(ring):
    """Divide a parent ring into oriented daughter sockets sharing a diameter."""
    i, j = len(ring)//4, 3*len(ring)//4
    a, b = ring[i], ring[j]
    seam = [[(1-f)*x + f*y for x,y in zip(a,b)]
            for f in (k/24 for k in range(1,24))]
    return ring[i:j+1] + seam[::-1], ring[j:] + ring[:i+1] + seam


def centre(ring):
    return tuple(sum(p[i] for p in ring)/len(ring) for i in range(3))


def normal_basis(first, second):
    return 0.0, 1.0


def angles(ring, basis):
    mid = centre(ring)
    return [atan2((p[1]-mid[1])*basis[0] + (p[2]-mid[2])*basis[1], p[0]-mid[0]) for p in ring]


def rounded(point, theta, basis, radius_mm):
    ry, rz = basis
    radius = radius_mm * MM
    return [point[0] + radius*cos(theta), point[1] + radius*sin(theta)*ry, point[2] + radius*sin(theta)*rz]


def redistribute(ring, theta, basis):
    """Re-sample an existing circle at the asymmetric angles of the weld socket."""
    mid = centre(ring)
    angle_samples = angles(ring, basis)
    ordered = sorted(zip(angle_samples, ring))
    expanded = [(ordered[-1][0]-2*pi,ordered[-1][1]),*ordered,(ordered[0][0]+2*pi,ordered[0][1])]
    result=[]
    for raw in theta:
        sample=atan2(sin(raw),cos(raw))
        for (lo,p),(hi,q) in zip(expanded, expanded[1:]):
            if lo <= sample <= hi:
                fraction = (sample-lo)/(hi-lo)
                result.append([(1-fraction)*x+fraction*y for x,y in zip(p,q)])
                break
    return result


def ring_cap(ring, first, papilla=0.0):
    x,y,z = centre(ring)
    pole = [(x,y-papilla,z)] * len(ring)
    return [pole,ring] if first else [ring,pole]


def partition_x(ring, side, seam, clearance):
    left=min(p[0] for p in ring)
    right=max(p[0] for p in ring)
    span=right-left
    if side:
        new_left=max(left,seam+clearance)
        new_right=max(right,new_left+.25*span)
    else:
        new_right=min(right,seam-clearance)
        new_left=min(left,new_right-.25*span)
    return [[new_left+(x-left)*(new_right-new_left)/span,y,z] for x,y,z in ring]

def branches(rings, forks, papilla=0.0, curved_fork=None, splay=False):
    """Generate native loft patches for a capped, branched cutter."""
    parts=[]
    active=rings
    parts.append((ring_cap(active[0],True),1))
    for index, positive, spur in forks:
        start = max((prior for prior,_,_ in forks if prior<index), default=0)
        parts.append((active[start:index+1],2))
        fork_ring=active[index]
        phase = max(range(len(fork_ring)), key=lambda j: fork_ring[j][0])
        aligned = fork_ring[phase:] + fork_ring[:phase]
        negative_ring, positive_ring = split_ring(aligned)
        seam=(max(p[0] for p in negative_ring)+min(p[0] for p in positive_ring))*.5
        y0=centre(fork_ring)[1]
        def divide(y):
            return max(-.018,seam-1.30*abs(y-y0)) if splay else seam
        branch_slot, main_slot = (positive_ring,negative_ring) if positive else (negative_ring,positive_ring)
        flow = normal_basis(centre(active[index-1]),centre(active[index+1]))
        branch_theta = angles(branch_slot,flow)
        spur_rings = [branch_slot]
        if index==curved_fork:
            for k,(x,y,z,radius) in enumerate(spur):
                prev=spur[max(0,k-1)] if k else tuple(v/MM for v in centre(branch_slot))+(0,)
                nxt=spur[min(len(spur)-1,k+1)]
                tx,ty=nxt[0]-prev[0],nxt[1]-prev[1]
                norm=hypot(tx,ty)
                ratio=min(1,k/2)
                ux=(1-ratio)+ratio*ty/norm
                uy=-ratio*tx/norm
                dn=hypot(ux,uy)
                raw=[[(x+radius*cos(theta)*ux/dn)*MM,(y+radius*cos(theta)*uy/dn)*MM,
                      (z+radius*sin(theta))*MM] for theta in branch_theta]
                if k<2:
                    raw=partition_x(raw,positive,seam,.0006)
                spur_rings.append(raw)
        else:
            for x,y,z,radius in spur:
                raw=[rounded((x*MM,y*MM,z*MM),theta,flow,radius) for theta in branch_theta]
                spur_rings.append(raw if splay and centre(raw)[1]<-.031 else partition_x(raw,positive,divide(centre(raw)[1]),.0006))
        parts.extend(((spur_rings,2),(ring_cap(spur_rings[-1],False,papilla),1)))
        main_theta = angles(main_slot,flow)
        next_rings = [main_slot]
        for following in range(index+1,len(active)):
            basis=normal_basis(centre(active[following-1]),centre(active[min(following+1,len(active)-1)]))
            # Ease from the seam's angular density to uniform points before the next junction.
            uniform = [main_theta[0] + j*2*pi/len(main_theta) for j in range(len(main_theta))]
            factor = min(1,(following-index)/3)
            phase = [theta + factor*atan2(sin(u-theta),cos(u-theta)) for theta,u in zip(main_theta,uniform)]
            raw=redistribute(active[following],phase,basis)
            interval=sorted((centre(fork_ring)[1],max(i[1] for i in spur)*MM if index==curved_fork else spur[-1][1]*MM))
            if interval[0]-1e-7<=centre(raw)[1]<=interval[1]+.0001:
                raw=partition_x(raw,not positive,divide(centre(raw)[1]),.0006)
            next_rings.append(raw)
        active = [None]*index + next_rings
    last = forks[-1][0]
    parts.extend(((active[last:],2),(ring_cap(active[-1],False,papilla),1)))
    return parts
