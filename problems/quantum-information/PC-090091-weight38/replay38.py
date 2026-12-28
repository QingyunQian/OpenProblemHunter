"""Reproduce the BB_1080_4 exclusion through weight 38 on a CPU."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import ModuleType

HERE = Path(__file__).resolve().parent
PRODUCT = "37e72ae335ace6b2de445ed475b043e339c2ac5a6283b641555451522555618f"
READER = "2a3a04ec45344a26d44e72c1bc4049e81e0dd0e9fa82cbf41f2d026f12ef0f55"
DEPS = {
    "verify_all.py": "19347c770bf18b8355f70cd35ed8142057e99c04cd1e13ecfb03a53031877f57",
    "replay.py": "ad231458df54841a07f4082e2dd88c911a97c813734290d06ccc2d4871647ff8",
    "patch_reader.py": "d437db6bebf002826cc3efb81774047a6e8447b4c6950646d68f05824b3afb74",
    "generator.patch": "bc698b22c6081f186e726a62d19f131ecb91263ea65e1f22f641804f6bb9858e",
}
PARTS = 384


def require(test, message):
    if not test:
        raise ValueError(message)


def read_module(path):
    mod = ModuleType(path.stem)
    mod.__file__ = str(path)
    data = path.read_bytes()
    if path.name in DEPS:
        require(hashlib.sha256(data).hexdigest() == DEPS[path.name], path.name)
    exec(compile(data, str(path), "exec"), mod.__dict__)
    return mod


def prepare(deps, tmp):
    # First reproduce the two source files of #11113 from the pinned
    # #3486 source. Apply the new changes to their respective sides.
    for name, digest in DEPS.items():
        data = (deps / name).read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, "dependency " + name)
    sys.modules["patch_reader"] = read_module(deps / "patch_reader.py")
    base = read_module(deps / "replay.py")
    old = base.sources(deps / "verify_all.py", tmp)
    subprocess.run(["patch", "--fuzz=0", "-s", "-o", "p38.cc", "produce.cc",
                    str(HERE / "active.patch")], check=True, cwd=tmp)
    delta = read_module(HERE / "patch38.py")
    (tmp / "r38.cc").write_text(delta.patch((tmp / "reader.cc").read_text()))
    for source, output, expected in [("p38.cc", "produce", PRODUCT),
                                     ("r38.cc", "reader", READER)]:
        require(base.digest(tmp / source) == expected, "wrong " + source)
        subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                        "-march=native", str(tmp / source), "-o", str(tmp / output)],
                       check=True)
    return base, old


def controls(base, old, tmp):
    tree, pre = tmp / "small.bin", tmp / "small.pre"
    for n, m, cap, expected, hits in [(9, 15, 14, 2798, 0), (9, 15, 16, 14333, 1),
                                      (18, 30, 26, 1236692, 0), (18, 30, 22, 76540, 0)]:
        pay, hx, hz = old.audit(n, m, False)
        base.run(tmp / "produce", tree, 0, 1, pay(cap, False))
        out = base.run(tmp / "reader", tree, 0, 1, pay(cap, True), pre, rc=hits)
        found = [line for line in out.splitlines() if line.startswith("LOGICAL ")]
        require(len(found) == hits and f"checked {expected} " in out, "control count")
        for line in found:
            support = list(map(int, line.split()[1:]))
            old.verify_logical(hx, hz, support, 16)
        print("control", n, m, cap, "nodes", expected, "logicals", hits)
    # The last test was at cap 22. Recompute with three independent files.
    parts = []
    for i in range(3):
        base.run(tmp / "produce", tree, i, 3, pay(22, False))
        out = base.run(tmp / "reader", tree, i, 3, pay(22, True), pre)
        parts.append((out, pre.read_bytes()))
    require(base.combine(tmp, pay(22, True), parts)["checked"] == 76540, "partition")
    clean = tree.read_bytes()
    for damaged in (clean[:-1], clean + b"\0", bytes([clean[0] ^ 1]) + clean[1:]):
        tree.write_bytes(damaged)
        proc = subprocess.run([str(tmp / "reader"), str(tree), "2", "3", str(pre)],
                              input=pay(22, True), capture_output=True)
        require(proc.returncode == 2 and b"INVALID" in proc.stderr, "corruption test")
    print("truncation, extension and changed root rejected")


def summarize(base, tmp, folder, payload, records):
    require(len(records) == PARTS, "incomplete record set")
    base.display(folder, records)
    total = base.combine(tmp, payload, records)
    require(total["logicals"] == 0 and total["frontier"] == 11348, "failed proof")
    print("PASS 40 <= dX = dZ <= 48")


def full(base, old, tmp, folder, jobs, mode):
    pay, _, _ = old.audit(18, 30, True)
    produce_data, check_data = pay(38, False), pay(38, True)

    def part(i):
        tree, pre = folder / f"{i}.bin", tmp / f"{i}.pre"
        if mode == "generate":
            require(not tree.exists(), "existing tree " + str(tree))
            base.run(tmp / "produce", tree, i, PARTS, produce_data)
        out = base.run(tmp / "reader", tree, i, PARTS, check_data, pre)
        return out, pre.read_bytes()

    with ThreadPoolExecutor(jobs) as pool:
        records = list(pool.map(part, range(PARTS)))
    summarize(base, tmp, folder, check_data, records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("deps", type=Path, help="directory with four pinned dependencies")
    parser.add_argument("--mode", choices=("controls", "generate", "verify"), default="controls")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--trees", type=Path, default=Path("trees38"))
    args = parser.parse_args()
    require(1 <= args.jobs <= PARTS, "jobs")
    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work).resolve()
        base, old = prepare(args.deps.resolve(), tmp)
        controls(base, old, tmp)
        if args.mode != "controls":
            if args.mode == "generate":
                args.trees.mkdir(parents=True, exist_ok=True)
            full(base, old, tmp, args.trees.resolve(), args.jobs, args.mode)


if __name__ == "__main__":
    main()
