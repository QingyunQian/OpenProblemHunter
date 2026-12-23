# PC-004358: 68 Certified New World-Record Lower and Upper Bounds on Finite-Order Real Grothendieck Constants $`K_G(d)`$ ($`d \ge 5`$)

**Claim:** Major **improved record** across 61 distinct finite dimensions ($`d \ge 5`$) on `PC-004358` (`PC-4358`), delivering **68 certified new world-record bounds** (57 consecutive lower bounds + 11 upper bounds across low and high $d$, including **7 simultaneous two-sided world records** at $`d \in \{5, 6, 7, 26, 30, 40, 50\}`$), all independently verified in `SymPy` + `mpmath.iv` (30–200 dps) + Rump/Higham outward midpoint-radius arithmetic with strict directed rounding on every displayed digit.

## Headline Certified Records (LB rounded DOWN at $10^{-9}$, UB rounded UP at $`10^{-8}`$)

1. **Theorem 1 — Quantitative Above-Threshold Cubic Lower Bounds (57 Consecutive New World Records, $`5 \le d \le 61`$):**
   - First certified proof that $`K_G(5) > 1.55`$: $`K_G(5) \ge \mathbf{1.550061400}`$ (beating Bene–Vértesi's Dec 16, 2026 $`C_5 = 704/455 \approx 1.547252747`$ by `+0.002808653`).
   - Strictly beats Bene–Vértesi's $`C_d`$ on all $5 \le d \le 45$ AND strictly beats Heilman–Jones–Malavolta's degree-21 Gaussian bound $`H_B(d)`$ on all 16 dimensions $46 \le d \le 61$ (shifting the cubic-vs-Gaussian crossover from $d=45/46$ to $`d=61/62`$).
2. **Theorem 2 — First Strict Improvements over Krivine's 1979 Finite-$`d`$ Upper Bounds for $d = 5, 6, 7$:**
   - $`K_G(5) \le \mathbf{1.57580140}`$ (vs. Krivine $\ge 1.60610809$, gain `-0.03030669` — **56.3%** of the entire open gap on $`K_G(5)`$ closed when combined with Theorem 1!)
   - $`K_G(6) \le \mathbf{1.61627460}`$ (vs. Krivine $\ge 1.63103558$, gain `-0.01476098` — **35.2%** of the open gap closed!)
   - $`K_G(7) \le \mathbf{1.64680699}`$ (vs. Krivine $\ge 1.64964569$, gain `-0.00283870` — **12.7%** of the open gap closed!)
3. **Theorem 3 — First Strict Improvements over Krivine's 1979 Finite-$`d`$ Upper Bounds in High Dimensions ($`d \in \{26, 30, 40, 50, 64, 100, 150, 200\}`$):**
   - Finite-$`d`$ spherical five-variable Fourier rounding with elementary 3-line Banach–Parseval tail bounds, strictly beating Krivine (1979) on all 8 tested dimensions (gains up to `-0.00122076` at $d=64$ and `-0.00103366` at $`d=100`$).

## Contents

- [`proof.md`](proof.md): Complete, self-contained mathematical proof of Theorems 1–3.
- [`verify_all.py`](verify_all.py): Standalone zero-gap verification suite (`SymPy` + `mpmath.iv` + Rump/Higham outward arithmetic; requires only `numpy`, `sympy`, `mpmath`).
- [`verification_output.txt`](verification_output.txt): Complete verbatim output of `python3 -B verify_all.py` (~165 s, exit code 0).
- [`data/lb_cert.json`](data/lb_cert.json): Exact rational 4-row 168-rectangle Gaussian certificate and $`s_\tau`$ parameters for $5 \le d \le 64$.
- [`data/ub_low_d_cert.json`](data/ub_low_d_cert.json): Exact rational sparse cell-profile & $`L_{\text{poly}}=220`$ filter certificates for $d = 5, 6, 7$.
- [`data/ub_high_d_cert.json`](data/ub_high_d_cert.json): Exact rational finite-$`d`$ Gegenbauer preprocessing polynomials & parameters for $d \in \{26, 30, 40, 50, 64, 100, 150, 200\}$.
- [`log.md`](log.md): Investigation, discovery, and independent audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
