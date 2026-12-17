#!/usr/bin/env python3
"""
Magic-Crystal +/-k Defect-Doping Seed Generator for Tammes Spherical Codes.
Takes optimal high-symmetry crystal packings at nearby magic numbers M (e.g.,
162 = I(4,0), 252 = I(5,0), 212 = I(4,1), 220 = D5, 392 = I(5,2), 402 = D5,
108/112, etc.) and generates diverse N-point doped seed configurations by:
  - M > N: deleting (M - N) points (poles, lowest/highest-degree vertices,
           antipodal pairs, localized clusters, or random subsets)
  - M < N: inserting (N - M) points greedily into the largest Voronoi voids
           on S^2 (evaluated over 4096 Fibonacci test directions), plus
           random void-perturbed variants.
Outputs binary seed files readable by `tammes_gpu_v2 --load`.
"""

import argparse
import struct
import numpy as np
from pathlib import Path


def read_bin(path: Path):
    with open(path, "rb") as f:
        N, K = struct.unpack("<ii", f.read(8))
        out = []
        for _ in range(K):
            c = struct.unpack("<d", f.read(8))[0]
            X = np.frombuffer(f.read(N * 3 * 8), dtype=np.float64).reshape(N, 3).copy()
            out.append((c, X))
    return N, out


def write_bin(path: Path, N: int, configs):
    with open(path, "wb") as f:
        f.write(struct.pack("<ii", N, len(configs)))
        for c, X in configs:
            f.write(struct.pack("<d", float(c)))
            f.write(np.ascontiguousarray(X, dtype=np.float64).tobytes())


def fibonacci_sphere(M: int) -> np.ndarray:
    idx = np.arange(M, dtype=np.float64) + 0.5
    cz = 1.0 - 2.0 * idx / M
    r = np.sqrt(np.maximum(0.0, 1.0 - cz * cz))
    phi = np.pi * (3.0 - np.sqrt(5.0)) * idx
    return np.stack([r * np.cos(phi), r * np.sin(phi), cz], axis=1)


def max_cos(X: np.ndarray) -> float:
    G = X @ X.T
    np.fill_diagonal(G, -2.0)
    return float(np.max(G))


def build_geodesic_icosa(h: int, k: int) -> np.ndarray:
    """
    Construct exact Goldberg/Caspar-Klug geodesic icosahedral sphere of size
    M = 10*(h^2 + h*k + k^2) + 2 from first principles (pure geometry, zero external tables).
    """
    phi = 0.5 * (1.0 + np.sqrt(5.0))
    verts = np.array([
        [0, 1, phi], [0, -1, phi], [0, 1, -phi], [0, -1, -phi],
        [1, phi, 0], [-1, phi, 0], [1, -phi, 0], [-1, -phi, 0],
        [phi, 0, 1], [-phi, 0, 1], [phi, 0, -1], [-phi, 0, -1],
    ], dtype=np.float64)
    verts /= np.linalg.norm(verts, axis=1, keepdims=True)

    # Find 20 triangular faces (edge length between nearest neighbors: dot = 1/sqrt(5) = 0.44721)
    G = verts @ verts.T
    faces = []
    for i in range(12):
        for j in range(i + 1, 12):
            if G[i, j] < 0.4:
                continue
            for l in range(j + 1, 12):
                if G[i, l] > 0.4 and G[j, l] > 0.4:
                    faces.append((i, j, l))
    assert len(faces) == 20

    # For k == 0, simple barycentric subdivision of each face by h gives exact 10*h^2 + 2!
    if k == 0:
        pts = []
        for (a, b, c) in faces:
            va, vb, vc = verts[a], verts[b], verts[c]
            for u in range(h + 1):
                for v in range(h + 1 - u):
                    w = h - u - v
                    p = (u * va + v * vb + w * vc)
                    p /= np.linalg.norm(p)
                    pts.append(p)
        pts = np.array(pts)
        # Deduplicate shared edges/vertices
        uniq = []
        for p in pts:
            if not uniq or np.max(np.array(uniq) @ p) < 1.0 - 1e-8:
                uniq.append(p)
        return np.array(uniq)

    # General (h, k) Caspar-Klug via triangular lattice inside each equilateral face
    # Basis e1 = (1, 0), e2 = (1/2, sqrt(3)/2); face vector T = h*e1 + k*e2
    e1 = np.array([1.0, 0.0])
    e2 = np.array([0.5, np.sqrt(3.0) / 2.0])
    T1 = h * e1 + k * e2
    T2 = -k * e1 + (h + k) * e2
    det = T1[0] * T2[1] - T1[1] * T2[0]
    bary_coords = []
    lim = h + k + 2
    for m in range(-lim, lim + 1):
        for n in range(-lim, lim + 1):
            p2 = m * e1 + n * e2
            # Solve u*T1 + v*T2 = p2
            u = (p2[0] * T2[1] - p2[1] * T2[0]) / det
            v = (T1[0] * p2[1] - T1[1] * p2[0]) / det
            w = 1.0 - u - v
            if u >= -1e-9 and v >= -1e-9 and w >= -1e-9:
                bary_coords.append((max(0.0, u), max(0.0, v), max(0.0, w)))

    # Orient each face consistently outward so chiral (h,k) matches across edges!
    pts = []
    for (a, b, c) in faces:
        va, vb, vc = verts[a], verts[b], verts[c]
        if np.dot(np.cross(vb - va, vc - va), va + vb + vc) < 0:
            vb, vc = vc, vb
        for (u, v, w) in bary_coords:
            p = u * va + v * vb + w * vc
            p /= np.linalg.norm(p)
            pts.append(p)
    uniq = []
    for p in pts:
        if not uniq or np.max(np.array(uniq) @ p) < 1.0 - 1e-7:
            uniq.append(p)
    return np.array(uniq)


def dope_to_target(X_src: np.ndarray, target_N: int, n_variants: int, seed: int):
    rng = np.random.default_rng(seed)
    M = X_src.shape[0]
    grid = fibonacci_sphere(6000)
    out = []

    if M == target_N:
        out.append((max_cos(X_src), X_src.copy()))
        for v in range(1, n_variants):
            X = X_src + 0.02 * rng.normal(size=X_src.shape)
            X /= np.linalg.norm(X, axis=1, keepdims=True)
            out.append((max_cos(X), X))
        return out

    if M > target_N:
        drop = M - target_N
        # Compute per-point max dot (tightest / most stressed points)
        G = X_src @ X_src.T
        np.fill_diagonal(G, -2.0)
        p_stress = np.max(G, axis=1)
        order_stress = np.argsort(-p_stress)
        # Also detect antipodal pairs
        for v in range(n_variants):
            if v == 0 and drop == 1:
                # Delete point 0 (often a pole / 5-fold vertex!)
                kill = [0]
            elif v == 1 and drop == 1:
                kill = [int(order_stress[0])]
            elif v < M and drop == 1:
                kill = [v]
            elif v == 0 and drop == 2:
                # Delete most antipodal pair (0 and argmin X.X[0])
                opp = int(np.argmin(X_src @ X_src[0]))
                kill = [0, opp]
            elif v < 12 and drop == 2:
                i0 = int(rng.integers(0, M))
                opp = int(np.argmin(X_src @ X_src[i0]))
                kill = [i0, opp]
            elif v < 24:
                # Delete `drop` points from a localized cluster or highest stress
                i0 = int(order_stress[v % min(M, 30)])
                near = np.argsort(-(X_src @ X_src[i0]))[:drop]
                kill = list(near)
            else:
                kill = list(rng.choice(M, size=drop, replace=False))
            keep = [i for i in range(M) if i not in set(kill)]
            X = X_src[keep].copy()
            # Mild jitter so symmetry breaks cleanly
            amp = 0.005 + 0.03 * (v % 7) / 6.0
            X += amp * np.sqrt(12.56 / target_N) * rng.normal(size=X.shape)
            X /= np.linalg.norm(X, axis=1, keepdims=True)
            out.append((max_cos(X), X))
    else:
        add = target_N - M
        for v in range(n_variants):
            X = X_src.copy()
            # Rotate grid randomly per variant
            for _ in range(add):
                # Find largest Voronoi voids on S^2
                dots = grid @ X.T
                max_d = np.max(dots, axis=1)
                # Pick among top 10 deepest voids
                top_voids = np.argsort(max_d)[:min(15, len(max_d))]
                choice = top_voids[0] if v == 0 else top_voids[int(rng.integers(0, len(top_voids)))]
                pt = grid[choice] + 0.02 * rng.normal(size=3)
                pt /= np.linalg.norm(pt)
                X = np.vstack([X, pt[None, :]])
            amp = 0.005 + 0.03 * (v % 7) / 6.0
            X += amp * np.sqrt(12.56 / target_N) * rng.normal(size=X.shape)
            X /= np.linalg.norm(X, axis=1, keepdims=True)
            out.append((max_cos(X), X))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", type=int, required=True)
    ap.add_argument("--geodesic", nargs=2, type=int, default=None, help="h k for Goldberg icosahedral sphere")
    ap.add_argument("--src_bin", type=str, default=None, help="Load top crystal(s) from .bin file")
    ap.add_argument("--variants", type=int, default=64)
    ap.add_argument("--seed", type=int, default=777)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()

    all_out = []
    if args.geodesic is not None:
        h, k = args.geodesic
        X = build_geodesic_icosa(h, k)
        print(f"[dope] Built Goldberg I({h},{k}) with M={len(X)} points -> doping to target N={args.target}")
        all_out.extend(dope_to_target(X, args.target, args.variants, args.seed))
    if args.src_bin is not None:
        M, cfgs = read_bin(Path(args.src_bin))
        print(f"[dope] Loaded {len(cfgs)} crystals of size M={M} from {args.src_bin} -> doping to N={args.target}")
        per = max(8, args.variants // min(len(cfgs), 4))
        for idx, (_, X) in enumerate(cfgs[:4]):
            all_out.extend(dope_to_target(X, args.target, per, args.seed + 997 * idx))

    write_bin(Path(args.out), args.target, all_out)
    print(f"[dope] Wrote {len(all_out)} doped seed configs of size N={args.target} to {args.out}")


if __name__ == "__main__":
    main()
