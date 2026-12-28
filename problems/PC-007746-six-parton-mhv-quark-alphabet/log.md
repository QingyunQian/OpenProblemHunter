# Research and Verification Log for PC-7746

## Problem

**PC-7746** (`PC-007746`): *The 137-letter maximal-weight alphabet for six-parton MHV channels with quarks.*

Determine whether the 137 symbol letters $A_{137}$ appearing across the weight-four symbols of the three inequivalent planar two-loop six-gluon MHV hard functions suffice for the weight-four symbols in every planar massless two-loop six-parton MHV external-quark channel after subtracting the iterated infrared dipole terms at maximal weight.

## Primary Sources Opened and Verified

1. S. Carrôlo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, `arXiv:2602.02783` (`main_v2.tex` §§2–7 + Appendices; ancillary files `ggggggoneloop.m`, `ggggggmmpppp.m`, `ggggggmpmppp{,Nf1}.m`, `ggggggmppmpp{,Nf1,Nf2}.m`, `triplecollinearsplit.m`).
2. S. Carrôlo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, `arXiv:2606.27801` (Loops and Legs 2026 proceedings, §5 discussion of the 137-letter reduced alphabet out of 167 weight-four letters).
3. J. M. Henn, A. Matijašić, J. Miczajka, T. Peraro, Y. Xu, and Y. Zhang, `arXiv:2501.01847` (`Alphabet.m`, `Relations4DLetters.m`, `Weight1..4SymbolBasis.m`, `DE_{dp,hb,pb,db,pt}.m`).
4. S. Abreu, J. Dormans, F. Febres Cordero, H. Ita, B. Page, and V. Sotnikov, `arXiv:1904.00945` (`anc/Tools/Subtraction.m` verifying exact leading-color quark dipole rules `gammaGG = gammaUD = gammaGU`, `gammaUUb = 0`; all 12 five-parton two-loop remainders `anc/TwoLoopRemainders/*.txt`).

## Key Milestones and Verification Checks

1. **Channel & $N_f$ Classification:**
   - Chirality conservation forces $N_- = 3$ for three quark–antiquark pairs, ruling out six-quark MHV amplitudes.
   - Exhaustive orbit enumeration modulo $D_6$, charge conjugation, and flavor interchange classifies all planar leading-color six-parton MHV external-quark channels into exactly 9 inequivalent channels: 4 `2q4g`, 3 `4q2gA`, and 2 `4q2gB` (with identical-flavor leading-color partial amplitudes coinciding with distinct-flavor ones up to leg relabeling).
   - Kissing-box combinatorics rules out $N_f^2$ at maximal weight four across all external-quark channels ($H_6^{[\frac12,\frac12],(2)} = 0$).
   - 4D quadruple-cut box census shows 5 of 9 $N_f^1$ channels have zero active one-loop boxes (purely IR-finite two-loop prescriptive integrals) and 13 active external-quark sectors (+ 2 six-gluon calibrations) contain 53 active one-loop boxes, all 53/53 strictly isolated at their spurious poles $\langle jk \rangle = 0$.

2. **Exact $+1$ Penta-Box Pairing Verification:**
   - Constructed exact $\mathbb{Q}[i]$ Weyl-basis $4 \times 4$ Dirac matrices, polarization vectors, and literal color-ordered QCD Feynman vertices ($V_{3g}$, $V_{q\bar q g}$, $A_4(gggg)$, $A_4(\bar q q gg)$, $A_4(\bar q q \bar Q Q)$), verified to satisfy Dirac completeness, polarization completeness, exact four-point Ward identities, and exact gauge-reference independence.
   - Verified exact ratio $R^{\text{pb}}_{6,jkl} / R^{\text{pb}}_{6,jlk} = +1$ across all 9 external-quark channels and 2 six-gluon calibrations for both `2b <-> 2b` and asymmetric `2a <-> 2c` topologies at both $N_f^0$ and $N_f^1$ (closed internal fermion loop). Hence all genuinely two-loop IR-finite prescriptive integrals lie strictly inside $V_{137}$.

3. **Quotient-$E_{48}$ Inhomogeneous Elimination & Non-Cyclic Dipole Shuffle Invariance:**
   - Extracted the exact 626-dimensional dimensionless subspace $V_{626}$ of `Weight4SymbolBasis.m` (945 symbols on 167 letters) and the exact 48-dimensional extra-30 quotient $E_{48} = V_{626}/V_{137} = 26(W_{118,119}) + 6(W_{123..128}) + 1(W_{138}) + 3(G_2) + 12(G_3)$.
   - Verified explicitly that enlarging $V_{137}$ by all 5,016 non-cyclic dipole shuffle products (`W[1..6]^4`, `W[1..6]^2 \shuffle S_2`, `W[1..6] \shuffle S_3^{\text{clean}}`, `S_2^{1L} \shuffle S_2^{1L}`—all strictly inside $A_{137}$) leaves the quotient images of `TC_odd` (dim 45), `C29` (dim 30), and `SOFT_6` strictly unchanged inside $E_{48}$, while for every one-loop box spurious pole the dipole term $-I_6^{(1)} A_{jk}^{(1)}$ vanishes identically at $\langle jk \rangle = 0$ by one-loop spurious-pole cancellation in $D = 4 - 2\epsilon$.
   - Reconstructed all quotient generators (`T_c1`, `E_sp_02`, `E_sp_03`, `E_coll_0`, `E_tc_0`, `E_soft6`) over exact $\mathbb{Q}$ (`Fraction`) and verified exact zero survivors across all 15 active sectors (0/55..62 on all 13 non-`4qB Nf1` sectors from `SP + C29 + TC_odd` alone, and 0/3 on both `4qB Nf1` sectors upon adding the universal soft-gluon limit $p_6 \to 0$).

4. **Standalone Verification:**
   - Packaged all six verification modules into self-contained standard-library-only `verify_all.py`, verified all checks pass with zero errors, and archived exact output in `verification_output.txt`.
