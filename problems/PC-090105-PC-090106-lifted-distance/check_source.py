"""Optional source audit for the frozen QuantumExpanders.jl files."""
import ast
from hashlib import sha256
from pathlib import Path
import re
import runpy
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

d=runpy.run_path(str(Path(__file__).with_name("instance.py")))
CASES="987fa879352a5872e96259d1a083a53cbcdc5d7bcba1ed7fd82a131edc1483be"
CONSTRUCTOR="e42e10f6f3014cf020e95b53396a383199266ba568ba253ab40e77bf92cc744b"


def read(path,digest):
    raw=Path(path).read_bytes()
    assert sha256(raw).hexdigest()==digest
    return raw.decode("utf-8")


def main():
    cases=read(sys.argv[1],CASES)
    read(sys.argv[2],CONSTRUCTOR)
    for label, key in [("H844","HA"),("G844","GA"),("H633","HB"),("G633","GB")]:
        block=cases.split(label+" = [",1)[1].split("]",1)[0]
        assert tuple("".join(row.split()) for row in block.strip().split(";"))==d[key]
    entries=cases.split("cases = [",1)[1].split("name = ")[1:]
    for case,k in [(5,8),(6,16)]:
        s=entries[case-1].split("dz = ",1)[0]
        assert "p1 = 1:8" in s and "group = (18, 3)" in s
        assert "ca = :c844" in s and "cb = :c633" in s
        assert "n = 864," in s and f"k = {k}," in s
        for field in ["A","B","p2"]:
            raw=re.search(r"\b"+field+r" = (\[.*?\])",s,re.DOTALL).group(1)
            data=ast.literal_eval(raw)
            if field=="p2":
                assert tuple(j-1 for j in data)==d["P"][case]
            else:
                assert [d["cycles"](*spec) for spec in data]==d[field]
        print("Case",case,"matches both pinned source hashes, local matrices, cycles and permutations")


if __name__=="__main__":
    main()
