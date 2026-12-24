"""Unpack a compact LZMA upper-triangle PQGT certificate back to an exact check.py .npz file."""
import argparse
import glob
import io
import json
import lzma
import os

import numpy as np


def unpack(in_prefix_or_file, out_npz):
    if os.path.exists(in_prefix_or_file):
        with open(in_prefix_or_file, "rb") as f:
            comp = f.read()
    elif os.path.exists(f"{in_prefix_or_file}.npz.xz"):
        with open(f"{in_prefix_or_file}.npz.xz", "rb") as f:
            comp = f.read()
    else:
        parts = sorted(glob.glob(f"{in_prefix_or_file}.npz.xz.part*"))
        if not parts:
            raise FileNotFoundError(f"No packed archive found for {in_prefix_or_file}")
        buf = bytearray()
        for p in parts:
            with open(p, "rb") as f:
                buf.extend(f.read())
        comp = bytes(buf)

    raw_bytes = lzma.decompress(comp)
    with np.load(io.BytesIO(raw_bytes), allow_pickle=False) as f:
        meta = json.loads(str(f["__meta__"]))
        out = {}
        for k, info in meta["arrays"].items():
            if info["kind"] == "raw":
                out[k] = f[k]
            elif info["kind"] == "triu":
                n = info["n"]
                sh = info["shift"]
                tri = f[k].astype(np.int64)
                if sh > 0:
                    tri = tri << sh
                mat = np.zeros((n, n), dtype=np.int64)
                iu = np.triu_indices(n)
                mat[iu] = tri
                mat[(iu[1], iu[0])] = tri
                out[k] = mat
            else:
                raise ValueError(f"Unknown array kind: {info['kind']}")
    np.savez(out_npz, **out)
    print(f"Unpacked {out_npz} ({os.path.getsize(out_npz)/1e6:.2f} MB, {len(out)} arrays, shift={meta['shift']})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp", help="archive path or prefix")
    ap.add_argument("out_npz")
    a = ap.parse_args()
    unpack(a.inp, a.out_npz)


if __name__ == "__main__":
    main()
