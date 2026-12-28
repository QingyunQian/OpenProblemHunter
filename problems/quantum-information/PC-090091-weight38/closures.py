"""Optional check of the two ways to count zero-syndrome leaves, independent of acceptance."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import sys
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import replay38 as driver

check = driver.require
# Each pair is (producer terminal count, reader zero-syndrome count).
cases = {44:(3,4), 170:(2,3), 280:(5,6), 357:(4,5), 365:(1,2), 366:(9,10), 369:(65,74)}
marker = "if(!present){"
diagnostic = r"""
          bool closed = true;
          for (int w=0; w<9; ++w) if (sy.a[w]) closed=false;
          if (closed) {
             printf("EARLY %d %d %d",u,v,sig);
             for(int j=0;j<depth;++j) printf(" %d",sel[j]);
             puts("");
          }
"""


def main():
    deps = Path(sys.argv[1]).resolve()
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    check(1 <= jobs <= len(cases), "jobs")
    published = {}
    for line in (HERE / "result.txt").read_text().splitlines():
        row = line.split()
        if row and row[0].isdecimal() and len(row) == 13:
            published[int(row[0])] = row
    check(set(published) == set(range(driver.PARTS)), "reader records")
    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work)
        base, old = driver.prepare(deps, tmp)
        pay, hx, hz = old.audit(18, 30, False)
        payload = pay(38, False)
        code = (tmp / "p38.cc").read_text()
        check(code.count(marker) == 1, "missing early return")
        src, exe = tmp / "diag.cc", tmp / "diag"
        src.write_text(code.replace(marker, marker+diagnostic))
        subprocess.run([os.environ.get("CXX","c++"), "-O3", "-march=native",
                        "-std=c++17", str(src), "-o", str(exe)], check=True)
        first = (1 << 540) - 1
        span = old.span(hx)
        check(len(span)==538, "rank")

        def rerun(i):
            path = tmp / f"{i}.bin"
            out = base.run(exe, path, i, 384, payload)
            row = published[i]
            check(base.digest(path) == row[2], "different tree")
            lines = out.splitlines()
            header = lines.pop().split()
            a, b = cases[i]
            check(header == ["nodes", row[3], "zero_syndrome", str(a), "logicals", "0"],
                  "terminal count")
            check(b == int(row[8]) and len(lines) == b-a, "missing closure")
            for line in lines:
                tag, *fields = line.split()
                u, v, sig, *support = map(int, fields)
                check(tag == "EARLY" and sig == 0, "early logical")
                check(len(set(support)) == len(support) <= 38, "repeated site")
                z = old.word(support)
                check(not any(old.dot(z, r) for r in hz), "nonzero syndrome")
                check(not old.extend(span.copy(), z), "outside X span")
                pair = hx[u] ^ hx[v]
                check(pair.bit_count() == 10, "not a pair of overlapping rows")
                cost = lambda s: (s.bit_count(), (s & first).bit_count())
                check(cost(z ^ pair) < cost(z), "pair does not improve")
            return i, a, b, lines

        with ThreadPoolExecutor(jobs) as pool:
            records = list(pool.map(rerun, cases))
        for i, a, b, lines in records:
            print("part",i,"producer",a,"reader",b,"early",len(lines),"same tree")
            for line in lines:
                print(line)
        total = sum(len(r[-1]) for r in records)
        check(total == 15, "early total")
        print("PASS",total,"early pair returns with zero syndrome, all X stabilizers")


if __name__ == "__main__":
    main()
