"""Regenerate every part with a zero-syndrome reader leaf and check its supports."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import sys
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import replay40 as driver

check = driver.require
early = r"""
          bool closed = true;
          for (int w=0; w<9; ++w) if (sy.a[w]) closed=false;
          if (closed) {
             printf("EARLY %d %d %d",u,v,sig);
             for(int j=0;j<depth;++j) printf(" %d",sel[j]);
             puts("");
          }
"""
normal = r"""
          printf("CLOSED %d",sig);
          for(int j=0;j<depth;++j) printf(" %d",sel[j]);
          puts("");
"""


def instrument(tmp):
    src, exe = tmp / "diag.cc", tmp / "diag"
    code = (tmp / "p40.cc").read_text()
    for marker, addition in [("if(!present){", early), ("terminal++;emit(0);", normal)]:
        check(code.count(marker) == 1, "instrumentation anchor")
        code = code.replace(marker, marker + addition)
    src.write_text(code)
    subprocess.run([os.environ.get("CXX","c++"), "-O3", "-march=native",
                    "-std=c++17", str(src), "-o", str(exe)], check=True)
    return exe


def regenerate(base, tmp, exe, payload, i):
    with tempfile.TemporaryDirectory(dir=tmp) as name:
        tree = Path(name) / f"{i}.bin"
        out = base.run(exe, tree, i, driver.PARTS, payload)
        return base.digest(tree), out


def read_public(path):
    rows = {}
    for line in path.read_text().splitlines():
        row = line.split()
        if row and row[0].isdecimal() and len(row) == 13:
            i = int(row[0])
            check(i not in rows and row[9] == "0", "reader record")
            rows[i] = row
    check(set(rows) == set(range(driver.PARTS)), "reader records")
    return {i: rows[i] for i in sorted(rows) if int(rows[i][8]) > 0}


def verify(old, hx, hz, published, records):
    first = (1 << 540) - 1
    span = old.span(hx)
    check(len(span) == 538 and len(published) == len(records), "rank or record count")
    regular = extra = different = 0
    for (i, row), (digest, out) in zip(published.items(), records):
        check(digest == row[2], "different tree")
        lines = out.splitlines()
        header = lines.pop().split()
        n = sum(t.startswith("CLOSED ") for t in lines)
        b = int(row[8])
        check(header == ["nodes", row[3], "zero_syndrome", str(n), "logicals", "0"],
              "terminal count")
        check(len(lines) == b, "missing closure")
        print("part", i, "producer", n, "reader", b, "early", b-n, "same tree")
        regular += n
        extra += b-n
        different += (b > n)
        for line in lines:
            tag, *fields = line.split()
            check(tag in ("CLOSED", "EARLY"), "unexpected tag")
            if tag == "EARLY":
                u, v = map(int, fields[:2])
                fields = fields[2:]
                check(0 <= u < 540 and 0 <= v < 540, "row")
            sig, *support = map(int, fields)
            check(sig == 0 and 0 < len(set(support)) == len(support) <= 40, "support")
            check(all(0 <= q < 1080 for q in support), "index")
            z = old.word(support)
            check(not any(old.dot(z, r) for r in hz), "nonzero syndrome")
            check(not old.extend(span.copy(), z), "outside X span")
            if tag == "EARLY":
                pair = hx[u] ^ hx[v]
                check(pair.bit_count() == 10, "not a pair of overlapping rows")
                cost = lambda s: (s.bit_count(), (s & first).bit_count())
                check(cost(z ^ pair) < cost(z), "pair does not improve")
            print(line)
    print("parts", len(published), "different counts", different)
    print("PASS", regular, "regular and", extra, "early closures, all X stabilizers")


def main():
    deps = Path(sys.argv[1]).resolve()
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    check(1 <= jobs <= driver.PARTS, "jobs")
    published = read_public(HERE / "result.txt")
    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work)
        base, old = driver.prepare(deps, tmp)
        pay, hx, hz = old.audit(18, 30, False)
        exe = instrument(tmp)
        payload = pay(40, False)
        with ThreadPoolExecutor(jobs) as pool:
            records = list(pool.map(
                lambda i: regenerate(base, tmp, exe, payload, i), published))
        verify(old, hx, hz, published, records)


if __name__ == "__main__":
    main()
