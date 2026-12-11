# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Read and test the actual quantized native bilateral mesh."""
from sys import argv
import native_pipeline as n
from crossings import surface_pair_screen
from author import PLANES,ROOT
from pathlib import Path

def test(source):
    parts={}
    for p in sorted(source.glob("*.10d")):
        surface=n.mesh_surface(p)
        topology=n.topology_probe(p)
        print(p.name,topology,flush=True)
        quantized,faces,mn,mx=n.mesh_sections(p)
        vertices=[tuple(lo+q*(hi-lo)/65535 for q,lo,hi in zip(vertex,mn,mx)) for vertex in quantized]
        cross=surface_pair_screen(vertices,faces)
        print(cross,flush=True)
        parts[p.stem]={"source":n.pin(p),"nativeTopology":topology,"properCrossings":cross,
                        "cardinal":[dict(name=k,plane=a,native=n.cut_contours(surface,a,True)) for k,a in PLANES]}
    return n.write_json(source.parent/"probe-mesh.json",{"parts":parts})

if __name__=="__main__":
    print(test(Path(argv[1])),flush=True)
