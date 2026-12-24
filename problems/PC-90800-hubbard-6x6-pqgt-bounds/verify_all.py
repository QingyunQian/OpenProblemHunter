"""Master end-to-end verification script for PC-90800 (6x6 t-t' Hubbard PQGT bounds).

Runs strictly unmodified proposer check.py on all four 6x6 SDP certificates (PQG and PQGT
for t' = 0 and t' = -1/5), verifies both 6x6 MPS upper-bound certificates with TWO
independent left-canonical spectral-norm checkers (pure-Python Higham Fraction checker
and standalone BLAS-free C99 IEEE-754 directed-rounding checker), runs all unit and
adversarial tests, and verifies Questions A, B, and C in exact Fraction arithmetic.

Usage: python3 -W error -B verify_all.py [--workers N]
"""
import argparse
import glob
import hashlib
import json
import lzma
import os
import subprocess
import sys
import tempfile
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
CERTS = os.path.join(HERE, "certificates")

PROPOSER_BASELINE_SHA256 = {
    "sdp.py": "ed2d6abc4ed4632ed29eb4af25ab82cc5fdf6f5546d7592fa7dcbf83464cbaa2",
    "check.py": "68ceae97177cec996bca768cb44914240141094bd46911307d1740c9c342a987",
    "check_upper.py": "64d82a048bfd302b56c20a5a0d855ba38e3391e50d0687d3c514fb63acfa0ccb",
    "test_maps.py": "9c974200e604fda8b48816597d57267ae2df519c8da6925cbd2e62e88ea194f0",
    "certificates/6x6_N32_tp0_PQG.npz": "647cd4b95aba2e1c15d762ffed205275f1ce392aca90d63e6848e745a2e55a2b",
    "certificates/6x6_N32_tp-0.2_PQG.npz": "6e553081b67c19801cd95d2233343014725eae3892dc8754438595025309807e",
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_json_cmd(cmd, cwd=HERE, env=None):
    proc = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, env=env)
    if proc.returncode != 0:
        print(f"COMMAND FAILED ({proc.returncode}): {' '.join(cmd)}", file=sys.stderr)
        print("STDOUT:", proc.stdout, file=sys.stderr)
        print("STDERR:", proc.stderr, file=sys.stderr)
        sys.exit(1)
    return json.loads(proc.stdout)


def run_check_cmd(cmd, cwd=HERE):
    proc = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True)
    if proc.returncode != 0:
        print(f"COMMAND FAILED ({proc.returncode}): {' '.join(cmd)}", file=sys.stderr)
        print("STDOUT:", proc.stdout, file=sys.stderr)
        print("STDERR:", proc.stderr, file=sys.stderr)
        sys.exit(1)
    print(proc.stdout, end="")


def unpack_mps_cert(tag, dst_path, manifest):
    prefix = os.path.join(CERTS, f"6x6_N32_{tag}_mps.umps")
    umps_xz = prefix + ".xz"
    parts = sorted(glob.glob(umps_xz + ".part*"))
    if os.path.exists(umps_xz):
        with lzma.open(umps_xz, "rb") as fin, open(dst_path, "wb") as fout:
            fout.write(fin.read())
        src = dst_path
    elif parts:
        buf = bytearray()
        for p in parts:
            with open(p, "rb") as f:
                buf.extend(f.read())
        with open(dst_path, "wb") as fout:
            fout.write(lzma.decompress(bytes(buf)))
        src = dst_path
    elif os.path.exists(prefix):
        src = prefix
    else:
        raise FileNotFoundError(f"No MPS certificate found for {tag}")
    mkey = f"6x6_N32_{tag}_mps"
    if mkey in manifest and "unpacked_umps_sha256" in manifest[mkey]:
        got_sha = sha256_file(src)
        exp_sha = manifest[mkey]["unpacked_umps_sha256"]
        assert got_sha == exp_sha, f"MPS SHA-256 mismatch for {tag}: {got_sha} != {exp_sha}"
        print(f"  Unpacked MPS SHA-256 verified ({tag}): {got_sha}")
    return src


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=1,
                    help="Worker processes for pure-Python MPS upper-bound checker (default: 1)")
    args = ap.parse_args()

    print("=" * 72)
    print("PC-90800 END-TO-END CERTIFIED VERIFICATION")
    print("=" * 72)

    # 0. Verify unmodified proposer baseline SHA-256 hashes
    print("\n[0/6] Verifying unmodified proposer baseline SHA-256 hashes ...")
    for rel, exp in PROPOSER_BASELINE_SHA256.items():
        got = sha256_file(os.path.join(HERE, rel))
        assert got == exp, f"Baseline SHA-256 mismatch for {rel}: {got} != {exp}"
        print(f"  OK {rel} ({got[:16]}...)")

    # 1. Run proposer unit/map checks (baseline sanity)
    print("\n[1/6] Running proposer test_maps.py ...")
    run_check_cmd([sys.executable, "-B", "test_maps.py"])

    # 2. Run MPS checker unit & adversarial rejection tests
    print("\n[2/6] Running test_check_mps.py ...")
    run_check_cmd([sys.executable, "-W", "error", "-B", "test_check_mps.py"])

    # 3. Compile standalone BLAS-free C99 directed-rounding interval verifier
    print("\n[3/6] Compiling check_mps_interval.c (-O2 -frounding-math -fno-fast-math) ...")
    c_bin = os.path.join(tempfile.gettempdir(), "pc90800_check_mps_interval")
    run_check_cmd(["gcc", "-O2", "-frounding-math", "-fno-fast-math", "-fopenmp",
                   os.path.join(HERE, "check_mps_interval.c"), "-lm", "-o", c_bin])

    # 4. Exact SDP certification (Questions A & C) via unmodified proposer check.py
    print("\n[4/6] Certifying 6x6 PQG and PQGT SDP intervals with unmodified check.py ...")
    manifest_path = os.path.join(CERTS, "packed_manifest.json")
    with open(manifest_path) as f:
        manifest = json.load(f)

    sdp_res = {}
    with tempfile.TemporaryDirectory() as td:
        for tp_key, tag in [("0", "tp0"), ("-1/5", "tp-0.2")]:
            pqg_path = os.path.join(CERTS, f"6x6_N32_{tag}_PQG.npz")
            r_pqg = run_json_cmd([sys.executable, "-B", "check.py", pqg_path])
            sdp_res[("PQG", tp_key)] = r_pqg
            print(f"  PQG  (t'={tp_key:>4}): [{r_pqg['optimum_per_site_at_least']}, {r_pqg['optimum_per_site_at_most']}] "
                  f"width={r_pqg['width_per_site']:.3e} ok={r_pqg['width_within_tolerance']}")

            # Unpack compact lossless PQGT certificate & verify SHA-256
            prefix = os.path.join(CERTS, f"6x6_N32_{tag}_PQGT")
            unpacked = os.path.join(td, f"6x6_N32_{tag}_PQGT.npz")
            run_check_cmd([sys.executable, "-B", "unpack_pqgt_certs.py", prefix, unpacked])
            got_sha = sha256_file(unpacked)
            exp_sha = manifest[f"6x6_N32_{tag}_PQGT"]["unpacked_npz_sha256"]
            assert got_sha == exp_sha, f"SHA-256 mismatch for {tag}: {got_sha} != {exp_sha}"
            print(f"  Unpacked SHA-256 verified: {got_sha}")

            r_pqgt = run_json_cmd([sys.executable, "-B", "check.py", unpacked])
            sdp_res[("PQGT", tp_key)] = r_pqgt
            print(f"  PQGT (t'={tp_key:>4}): [{r_pqgt['optimum_per_site_at_least']}, {r_pqgt['optimum_per_site_at_most']}] "
                  f"width={r_pqgt['width_per_site']:.3e} ok={r_pqgt['width_within_tolerance']}")
            assert r_pqgt["width_within_tolerance"] is True, f"PQGT width exceeds 1e-4 for t'={tp_key}!"

    # 5. Dual independent certified upper bounds on E_0/36 (Question B)
    print("\n[5/6] Certifying 6x6 MPS upper bounds with Python Higham AND C99 directed-rounding checkers ...")
    mps_py_res = {}
    mps_c_res = {}
    with tempfile.TemporaryDirectory() as td:
        for tp_key, tag in [("0", "tp0"), ("-1/5", "tp-0.2")]:
            mps_path = unpack_mps_cert(tag, os.path.join(td, f"{tag}.umps"), manifest)

            py_cmd = [sys.executable, "-B", "check_mps_upper.py", mps_path]
            py_env = os.environ.copy()
            if args.workers > 1:
                py_cmd.extend(["--workers", str(args.workers)])
                py_env["OPENBLAS_NUM_THREADS"] = "1"
                py_env["OMP_NUM_THREADS"] = "1"
                py_env["MKL_NUM_THREADS"] = "1"
            r_py = run_json_cmd(py_cmd, env=py_env)
            r_c = run_json_cmd([c_bin, mps_path])
            mps_py_res[tp_key] = r_py
            mps_c_res[tp_key] = r_c

            # Verify exact overlap between the two independent checkers!
            py_lo, py_hi = Fraction(r_py["b_lo_exact"]), Fraction(r_py["b_hi_exact"])
            c_lo, c_hi = Fraction(float(r_c["energy_per_site_lo"])), Fraction(float(r_c["energy_per_site_hi"]))
            assert max(py_lo, c_lo) <= min(py_hi, c_hi), (
                f"Checker intervals disagree for t'={tp_key}: Py=[{float(py_lo)}, {float(py_hi)}], C=[{float(c_lo)}, {float(c_hi)}]"
            )
            print(f"  MPS Py (t'={tp_key:>4}): [{r_py['energy_per_site_at_least']}, {r_py['energy_per_site_at_most']}] "
                  f"width={r_py['error_width']:.3e} D={r_py['max_bond_dim']} max_c2={r_py['max_c2_left_iso']:.9f}")
            print(f"  MPS C  (t'={tp_key:>4}): [{r_c['energy_per_site_lo']:.12f}, {r_c['energy_per_site_hi']:.12f}] "
                  f"width={r_c['error_width']:.3e} terms={r_c['direct_terms']} time={r_c['elapsed_s']}s")

    # 6. Rigorous resolution of Questions A, B, and C in exact Fraction arithmetic
    print("\n[6/6] Exact Fraction verdict summary for Questions A, B, and C:")
    tol_A = Fraction(1, 10000)
    tol_B = Fraction(1, 10)
    G_intervals = {}
    for tp_key in ("0", "-1/5"):
        a_pqgt = Fraction(sdp_res[("PQGT", tp_key)]["optimum_per_site_at_least"])
        u_pqgt = Fraction(sdp_res[("PQGT", tp_key)]["optimum_per_site_at_most"])
        a_pqg = Fraction(sdp_res[("PQG", tp_key)]["optimum_per_site_at_least"])
        u_pqg = Fraction(sdp_res[("PQG", tp_key)]["optimum_per_site_at_most"])
        b_py = Fraction(mps_py_res[tp_key]["b_hi_exact"])
        b_c = Fraction(float(mps_c_res[tp_key]["energy_per_site_hi"]))
        b = min(b_py, b_c)

        assert u_pqgt - a_pqgt <= tol_A, f"Question A failed for t'={tp_key}"
        gap_B = b - a_pqgt
        assert gap_B <= tol_B, f"Question B (yes) failed for t'={tp_key}: b - a = {float(gap_B)}"
        g_lo = a_pqgt - u_pqg
        g_hi = u_pqgt - a_pqg
        G_intervals[tp_key] = (g_lo, g_hi)
        print(f"  t'={tp_key:>4}:")
        print(f"    Question A: p*_PQGT/36 in [{float(a_pqgt):.9f}, {float(u_pqgt):.9f}]  (width={float(u_pqgt-a_pqgt):.3e} <= 1e-4: PASS)")
        print(f"    Question B: E_0/36 in [{float(a_pqgt):.9f}, {float(b):.9f}],  b - a = {float(gap_B):.9f} <= 0.10  -> YES (PASS)")
        print(f"    Question C: G({tp_key}) in [{float(g_lo):.9f}, {float(g_hi):.9f}]")

    g0_lo, g0_hi = G_intervals["0"]
    g2_lo, g2_hi = G_intervals["-1/5"]
    if g2_hi < g0_lo:
        print(f"\n  CONCLUSION C: G(-1/5) < G(0) PROVED (separation >= {float(g0_lo - g2_hi):.9f})")
    elif g0_hi < g2_lo:
        print(f"\n  CONCLUSION C: G(-1/5) > G(0) PROVED (separation >= {float(g2_lo - g0_hi):.9f})")
    else:
        raise AssertionError("Question C intervals overlap!")

    if os.path.exists(c_bin):
        os.remove(c_bin)
    print("\nALL VERIFICATIONS PASSED!")


if __name__ == "__main__":
    main()
