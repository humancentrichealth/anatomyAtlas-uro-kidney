# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Independent renal vessel closure test at the actual hilar-directed ends."""
from physical import *
from concurrent.futures import ThreadPoolExecutor
def test(side,role):
    key=f"vascular_{side}_{role}"
    g=ROOT/("native-k-hilum" if role=="artery" else "native-j-hilum")/key/"export"
    f=next(g.glob("*.sdfb"))
    vein=role=="vein"
    y,z=(9,14) if vein else (21,3.5)
    mid=-54 if side=="left" else (-46 if vein else -52)
    mm=lambda p:world_mm(side,p)
    seeds=[mm(x) for x in [(mid+5,y+1.5,z),(mid+13,y+.4,z),(-28,y,z),(-21.4,9.5,12.5) if vein else (-22.3,21.5,3.5)]]
    neg=[mm((mid+11,y+.45,z+(4 if vein else 3.1)))]
    result=probe_field(f,seeds[0],seeds[1:],neg,True)
    print(key,result["nativePositiveNodesAtStop"],[p["signedDistanceMm"] for p in result["seedAndLandmarks"]],flush=True)
    return key,result
if __name__=="__main__":
    with ThreadPoolExecutor(4) as pool:
        results=[pool.submit(test,s,r) for s in SIDES for r in ("artery","vein")]
        for result in results:
            try:
                result.result()
            except Exception as e:
                print(repr(e),flush=True)
