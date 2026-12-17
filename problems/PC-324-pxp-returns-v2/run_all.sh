#!/bin/bash
# Complete independent end-to-end build, certification, and exact-rational verification
# for PC-324 PXP Return Bounds (Strengthened Breakthrough v2).
set -euo pipefail

DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$DIR/data"

echo "=== [1/6] Compiling pure-integer C++17 certifiers ==="
clang++ -O3 -std=c++17 -pthread "$DIR/cert_universal.cpp" -o "$DIR/cert_universal"
clang++ -O3 -std=c++17 -pthread -framework Accelerate "$DIR/cert_periodic_k8.cpp" -o "$DIR/cert_periodic_k8"
clang++ -O3 -std=c++17 -pthread -framework Accelerate "$DIR/cert_highk_neel.cpp" -o "$DIR/cert_highk_neel"
clang++ -O3 -std=c++17 -pthread -framework Accelerate "$DIR/cert_highk_mopt.cpp" -o "$DIR/cert_highk_mopt"

echo "=== [2/6] Theorem 1B: Adaptive branch-and-bound universal certifier (t in [0.40, 5.10], ALL legal I) ==="
"$DIR/cert_universal" "$DIR/data/universal_cells.csv"

echo "=== [3/6] Theorem 2/3 Tier 1: All 34 canonical primitive motifs of p <= 10 (k=8, r_calc=11, t in [2, 7]) ==="
"$DIR/cert_periodic_k8" "$DIR/data/periodic_k8_cells.csv" "$DIR/data/periodic_k8_worst_witnesses.csv"

echo "=== [4/6] Theorem 2 Tier 2A: High-k Neel breakthrough (k=15, r_calc=10, s in [2.22, 2.58]) ==="
"$DIR/cert_highk_neel" "$DIR/data/neel_k15_cells.csv" "$DIR/data/neel_k15_worst_A.bin"

echo "=== [5/6] Theorem 3 Tier 2B: Capped Fuchs-Caves positive-operator non-Neel rate bounds ==="
"$DIR/cert_highk_mopt" 00001   10 10 200 514 557 5.0 "$DIR/data/mopt_00001.csv"
"$DIR/cert_highk_mopt" 100     12  9 200 334 377 4.0 "$DIR/data/mopt_100_w1.csv"
"$DIR/cert_highk_mopt" 100     13 11 200 670 699 3.5 "$DIR/data/mopt_100_w2.csv"
"$DIR/cert_highk_mopt" 001     14 12 200 690 699 0.0 "$DIR/data/mopt_001_w2_end.csv"
"$DIR/cert_highk_mopt" 0010010 14 11 200 588 639 3.5 "$DIR/data/mopt_0010010.csv"

echo "=== [6/6] Master 100% Exact Integer & Rational (fractions.Fraction) Verification Suite ==="
python3 "$DIR/verify_all.py" | tee "$DIR/verification_output.txt"
echo "=== ALL CERTIFICATIONS AND EXACT-RATIONAL AUDITS PASSED ==="
