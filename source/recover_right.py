# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from physical import *
from concurrent.futures import ThreadPoolExecutor
from time import sleep
BASES=[
    ("native-i-polar/urinary_right_refinefull",(-24,-126,-4)),
    ("native-i-cropped/urinary_right_cropshort",(-24,-26,-11)),
    ("native-i-cropped/urinary_right_croprefine3",(-24,-46,-10)),
    ("native-i-cropped/urinary_right_cropshortrefine3",(-24,-26,-11)),
]
def test(item):
    k,a=item
    exp=ROOT/k/"export"
    for i in range(180):
        f=next(exp.glob("*.sdfb"),None)
        if f is not None:
            break
        sleep(5)
    if f is None:
        return
    try:
        p=probe_field(f,world_mm("right",a),[],[],True)
        print(k,"bounded",p["nativePositiveNodesAtStop"],flush=True)
    except AssertionError as exc:
        print(k,repr(exc),flush=True)
if __name__=="__main__":
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(test,BASES))
