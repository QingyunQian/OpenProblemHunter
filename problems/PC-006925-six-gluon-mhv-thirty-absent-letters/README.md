# PC-006925: Absence of Thirty Symbol Letters from Planar Two-Loop MHV Six-Gluon QCD Hard Functions

First-principles derivation and exact-arithmetic verification of why all 30 missing symbol letters (out of the 167 planar two-loop six-point integral letters through weight four) drop out of the leading-colour planar two-loop six-gluon MHV QCD hard functions—and why 11 of them (Groups 1 and 2a) reappear in NMHV while 19 (Groups 2b, 2c, and 3) remain absent across all helicities and quark-loop powers.

## Summary of Main Results

1. **Group 3 (12 box-triangle letters $\{W_{52..57}, W_{70..75}\}$ — absent in ALL helicities & $N_f$):**
   - In the planar canonical differential equations, $W_{70} = s_{12}s_{56} + (s_{34}-s_{56})s_{123}$ enters weight 4 exclusively via one 6-propagator box-triangle column (`HB[66] = DP[159]`).
   - Its exact DE coefficient for every planar master integral equals the 4D hard-$p_3$-collinear composite residue $-2(R_\infty - R_{D_{12}} - R_{D_{10}}) = -2R_\alpha - 4R_\infty$ at $y_1^* = z_3 - \frac{s_{12}}{s_{123}-s_{12}}p_3$ (where $s_{56} - (y_1^*-z_5)^2 = -W_{70}/(s_{123}-s_{12})$), verified across all 13/13 relevant planar master integrals.
   - By 4D massless little-group scaling, every renormalizable spin-1 gauge 3-point vertex ($ggg$, $gq\bar q$, $qg\bar q$, $g\phi\bar\phi$) has net helicity $|h_1+h_2+h_3|=1$, giving a universal simple collinear zero $(u - u_*)^{+1}$ that cancels the $1/(u - u_*)$ Jacobian pole identically for all helicities (MHV, NMHV, $\overline{\mathrm{MHV}}$) and all $N_f$. Scalar $\phi^3$ theory (no little-group zero) gives a nonzero rational residue on all four branches, proving sharpness.

2. **Groups 2b & 2c (7 parity-odd invariants $\{W_{123..128}=\epsilon_{ijkl}, W_{138}=\Delta_6\}$ — absent in ALL helicities & $N_f$):**
   - Across all five boundary-equipped planar families (`PT, HBB, DB, PB, HB`, 461 master integrals) and `DP` (via `utWeight4[2] = utWeight4[58] - utWeight4[70]`), within every fixed orientation the IR-finite weight-4 projection onto $\{W_{123..128}, W_{138}\}$ has rank $\le 1$ (entry 4 only) and is 100% spanned by `PT[1]` (`= HB[9] = PB[4]`).
   - All 28 terms of `PT[1]` collapse identically to $-\frac{\varepsilon^4}{16}\frac{\epsilon(1,2,3,5)\,\mu_{11}}{D_1 D_2 D_3 D_4 D_{11} D_{12} D_{13}} \equiv 0$ in $D=4$. Pointwise Catani IR cancellation removes all $\mu_{ij}\times(1/\varepsilon)_{\mathrm{IR}}$ finite remainders, explaining both why $W_{123..128}$ appear in bare $A^{(2)}$ and why all 7 letters cancel in $H^{(2)}$ for all helicities.

3. **Group 2a (2 individual 3-mass-triangle roots $\{W_{118}=r_1, W_{119}=r_2\}$ — absent in MHV, present in NMHV):**
   - $\sigma_{1,2}$-odd (entry-4) contributions require a $1/r_{1,2}$ prefactor from the strictly-NMHV ($n_-=3$) 3-mass-triangle 3-cut (surviving in NMHV via `DP[257], DP[249]`).
   - For $\sigma_{1,2}$-even IR-finite functions ($\mathcal{S}_3=0$), subtracting $2\times$ the weight-3 IR-finiteness identity cancels 100% of $\rho=+2$ (4-propagator sunrise-triangle) sources—explaining why $W_{118}, W_{119}$ appear in bare MHV $A^{(2)}$ yet vanish upon IR subtraction—leaving exclusively six $\rho\in\{-2,+4,+6\}$ subsectors (`DP[96,145,109,164]`, `HB[75]`, `HB[72]`), every single one of which has strictly NMHV ($n_-=3$) 4D cuts.

4. **Group 1 (9 double-triangle root letters $\{W_{167..175}\}$ — absent in MHV, present in NMHV):**
   - Isolated in the canonical DE exclusively to weight-4, entry 4 of the 3 cyclic images of the IR-finite 5-propagator double-triangle `DP[197] = DB[39]`, whose 5-cut has four 4-point tree vertices ($n_-^{\mathrm{ext}} = 4\times 2 - 5 = 3$, strictly NMHV).

## Files

- `proof.md` — Complete, self-contained mathematical proof of Theorems 1–4, lemmas, sharpness controls, and cross-checks.
- `verify_all.py` — Standalone exact-arithmetic Python 3 verification suite (standard library only; also supports `--de-dir` for full 461-integral canonical DE replay against the `arXiv:2501.01847` repository).
- `verification_output.txt` — Exact stdout of `python3 verify_all.py`.
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted session trajectory.
- `SHA256SUMS` — SHA-256 checksums of all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```

Expected exit code: `0`, ending with `ALL VERIFICATION CHECKS PASSED (0 ERRORS, EXACT RATIONAL ARITHMETIC)`.
