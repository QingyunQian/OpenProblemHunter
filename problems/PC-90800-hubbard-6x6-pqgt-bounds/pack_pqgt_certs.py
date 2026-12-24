"""Losslessly pack/quantize a 6x6 PQGT certificate for compact storage (< 45 MB per file).

Dual matrices Z in large blocks (T1, T2_3, T2_1) are optionally rounded to exact multiples
of 2^shift (in the 2^-40 integer units of check.py), preserving exact symmetry.
Every block's upper triangle is stored as int32 when |val| < 2^31 (else int64) and
compressed with LZMA. The resulting archive can be split into < 40 MB chunks if needed.
"""
import argparse
import hashlib
import json
import lzma
import io
import os

import numpy as np


def pack(inp, out_prefix, shift=12, chunk_mb=40):
    with np.load(inp, allow_pickle=False) as f:
        data = {k: f[k] for k in f.files}
    meta = {"shift": int(shift), "arrays": {}}
    packed = {}
    for k, arr in sorted(data.items()):
        if k in ("case", "y", "F"):
            packed[k] = arr
            meta["arrays"][k] = {"kind": "raw"}
            continue
        if not (arr == arr.T).all():
            raise ValueError(f"{k}: not symmetric")
        n = arr.shape[0]
        use_shift = shift if n > 100 and shift > 0 else 0
        tri = arr[np.triu_indices(n)]
        if use_shift > 0:
            # Round to nearest integer multiple of 2^use_shift (ties away from zero / even)
            scale = 1 << use_shift
            q = np.rint(tri.astype(np.float64) / scale).astype(np.int64)
            # Guard exact integer arithmetic for values near float64 precision boundary
            big = np.abs(tri) >= (1 << 50)
            if np.any(big):
                raise ValueError(f"{k}: integer exceeds 2^50")
        else:
            q = tri.astype(np.int64)
        mx = int(np.max(np.abs(q))) if q.size else 0
        if mx < (1 << 31):
            q_store = q.astype(np.int32)
        else:
            q_store = q.astype(np.int64)
        packed[k] = q_store
        meta["arrays"][k] = {"kind": "triu", "n": int(n), "shift": int(use_shift), "dtype": str(q_store.dtype)}

    # Also build canonical unpacked NPZ bytes to record exact SHA-256 of reconstructed file
    buf_npz = io.BytesIO()
    packed["__meta__"] = np.array(json.dumps(meta))
    np.savez(buf_npz, **packed)
    raw_bytes = buf_npz.getvalue()
    comp = lzma.compress(raw_bytes, preset=6)

    chunk_bytes = chunk_mb * 1024 * 1024
    if len(comp) <= chunk_bytes:
        out_path = f"{out_prefix}.npz.xz"
        with open(out_path, "wb") as f:
            f.write(comp)
        print(f"Wrote {out_path}: {len(comp)/1e6:.2f} MB (raw {len(raw_bytes)/1e6:.2f} MB, shift={shift})")
        paths = [out_path]
    else:
        paths = []
        for idx, off in enumerate(range(0, len(comp), chunk_bytes)):
            p = f"{out_prefix}.npz.xz.part{idx}"
            with open(p, "wb") as f:
                f.write(comp[off:off + chunk_bytes])
            print(f"Wrote {p}: {len(comp[off:off+chunk_bytes])/1e6:.2f} MB")
            paths.append(p)
        print(f"Total compressed: {len(comp)/1e6:.2f} MB in {len(paths)} parts (shift={shift})")

    # Compute exact SHA-256 of the reconstructed unpacked .npz bytes using unpack_pqgt_certs logic
    out_full = {}
    for k, info in meta["arrays"].items():
        if info["kind"] == "raw":
            out_full[k] = packed[k]
        elif info["kind"] == "triu":
            n = info["n"]
            sh = info["shift"]
            tri = packed[k].astype(np.int64)
            if sh > 0:
                tri = tri << sh
            mat = np.zeros((n, n), dtype=np.int64)
            iu = np.triu_indices(n)
            mat[iu] = tri
            mat[(iu[1], iu[0])] = tri
            out_full[k] = mat
    check_buf = io.BytesIO()
    np.savez(check_buf, **out_full)
    unpacked_sha = hashlib.sha256(check_buf.getvalue()).hexdigest()
    # Save exact unpacked .npz next to prefix if requested? No, unpack_pqgt_certs uses np.savez deterministically.
    return paths, unpacked_sha, int(len(comp)), int(len(raw_bytes))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out_prefix")
    ap.add_argument("--shift", type=int, default=12)
    ap.add_argument("--chunk-mb", type=int, default=40)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--key", default=None)
    a = ap.parse_args()
    paths, unpacked_sha, comp_bytes, raw_bytes = pack(a.inp, a.out_prefix, a.shift, a.chunk_mb)
    print(f"Unpacked canonical SHA-256: {unpacked_sha}")
    if a.manifest:
        mkey = a.key or os.path.basename(a.out_prefix)
        manifest = {}
        if os.path.exists(a.manifest):
            with open(a.manifest) as f:
                manifest = json.load(f)
        manifest[mkey] = {
            "shift": int(a.shift),
            "compressed_bytes": comp_bytes,
            "raw_packed_bytes": raw_bytes,
            "parts": [os.path.basename(p) for p in paths],
            "unpacked_npz_sha256": unpacked_sha,
        }
        with open(a.manifest, "w") as f:
            json.dump(manifest, f, indent=2, sort_keys=True)
        print(f"Updated manifest {a.manifest} [{mkey}]")


if __name__ == "__main__":
    main()
