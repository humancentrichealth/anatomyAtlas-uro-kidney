# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Inspect renal tissue enclosure from sealed native Cartesian geometry."""
from collections import defaultdict
from math import floor
from pathlib import Path
from sys import argv
from native_pipeline import mesh_sections,mesh_surface

def screen(path):
    outer=mesh_surface(path/"left-capsular-envelope.10d")
    quantized,_,lo,hi=mesh_sections(path/"left-urinary-inner-boundary.10d")
    vertices=[tuple(a+q*(b-a)/65535 for q,a,b in zip(row,lo,hi)) for row in quantized]
    grid=defaultdict(list)
    bin_width=.002
    for t in outer:
        i,j=(min(floor(p[k]/bin_width) for p in t) for k in range(2))
        I,J=(max(floor(p[k]/bin_width) for p in t) for k in range(2))
        for a in range(i,I+1):
            for b in range(j,J+1):
                grid[a,b].append(t)
    points=defaultdict(list)
    for x,y,z in vertices:
        x+=3e-8; y+=4e-8
        hits=[]
        for a,b,c in grid[floor(x/bin_width),floor(y/bin_width)]:
            dx,dy=b[0]-a[0],b[1]-a[1]; ex,ey=c[0]-a[0],c[1]-a[1]
            den=dx*ey-dy*ex
            if abs(den)<1e-15:
                continue
            u=((x-a[0])*ey-(y-a[1])*ex)/den
            v=(dx*(y-a[1])-dy*(x-a[0]))/den
            if min(u,v)>=0 and u+v<=1:
                hits.append(a[2]+u*(b[2]-a[2])+v*(c[2]-a[2]))
        roots=sorted(set(round(q,7) for q in hits))
        if sum(r<z for r in roots)%2==0:
            points[round(y*1000,0)].append((round(1000*(x-.066),2),round(z*1000,2),[round(r*1000,2) for r in roots]))
    for y,records in sorted(points.items()):
        print(y,len(records),records[0],records[len(records)//2],records[-1])

if __name__=="__main__":
    screen(Path(argv[1]))
