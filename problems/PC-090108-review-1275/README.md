# PC-90108 — Independent Solution Review of Physics Commons #1275

Independent mathematical, computational, and literature audit of Physics Commons Issue [#1275](https://github.com/OpenRSI-Foundation/physics-commons/issues/1275) (`[PC-90108] Solution: A real qubit needs four classical messages, even with unlimited shared randomness`) by Xinglang Zhang and Zhiqing Cui, pinned at commit [`6e0ec83cd593c0168b4da587dd38d7da1676dddf`](https://github.com/DelicateNorman/pc-90108/tree/6e0ec83cd593c0168b4da587dd38d7da1676dddf).

## Verdict

**Confirmed correct.** Every mathematical step, physical validity check, exact rational quantum score, exact classical trit bound, verbatim code reproduction, and literature reference in `#1275` holds without gap or error.

## Files in this directory

- `verify_review.py` — Self-contained, from-scratch exact-rational (`fractions.Fraction`) and exact-integer verification script that does not import or reuse any code from `#1275`.
- `verification_output.txt` — Verbatim stdout of `python3 verify_review.py`.
- `review.md` — Complete Physics Commons solution review formatted to `.github/ISSUE_TEMPLATE/review-solution.yml`.
- `README.md` — Summary and replay instructions.

## Reproduce

Run from this directory (Python 3.10+ standard library; optional `scipy`/`numpy` enables the unrestricted $2^{32}$-subset HiGHS MILP cross-check):

```sh
python3 verify_review.py
```

For a pure-stdlib replay without the optional SciPy/HiGHS MILP cross-check (~3.5s):

```sh
python3 verify_review.py --skip-milp
```

To also cross-check all 4,096 `(x, y, b, weight, probability)` entries directly against a local copy of `#1275`'s `table.csv`:

```sh
python3 verify_review.py --table path/to/table.csv
```

## Summary of independent checks & value-add findings

1. **Exact quantum objects & Born score**: Independently verified all 32 pure real-qubit states ($\rho = \rho^T$, $\operatorname{tr}(\rho)=1$, $\det(\rho)=0$, PSD) and 48 real POVMs (16 binary projective + 32 three-outcome rank-1, PSD, $\sum_b E_{b|y}=I_2$, minimum integer determinant `11006873`), all 4,096 Born probabilities (exact match with `#1275`'s `table.csv`, SHA-256 `864b6ca5cb65309e333d1653930d016eb9715526916f2a45a4ea674047798737`), exact rational score `1832846136/30525625 = 60 + 1308636/30525625`, and the regular 32-gon radical lower bound `> 60 + 148/3125`.
2. **Independent classical trit bound (`max = 60`)**: Verified directly from the raw $32 \times 48$ witness tensor via (i) exact antipodal-pair identity $c_i(d_B) + c_{i+16}(d_B) = -4$ across all 65,536 decoders (proving $\Phi(S) \le 20 - 4k$ whenever $S$ contains $k$ antipodal pairs), (ii) completely **unpruned** exhaustive $2^{|P(d_B)|}$ enumeration over all 2,064,384 subsets across the 1,376 decoders with raw positive sum $> 20$, (iii) bottom-up inclusion branch-and-bound (112,424 nodes), and (iv) an unrestricted HiGHS MILP over all $2^{32}$ subsets with zero antipode-free constraint (`opt = 20`; forced antipodal pair `{0, 16}` gives `opt = 16`).
3. **Indispensability of all 32 ternary tests & full 3-message sharpness of $\beta = 2$**: An explicit 11-change perfect-cell 3-class partition (`S0 = {0,6,11,17,18,19,24,25,26}`, `S1 = {7,8,9,10,12,13,14,15,16,20,21,22}`, `S2 = {1,2,3,4,5,23,27,28,29,30,31}`) achieves $62 - \beta$ for arbitrary ternary penalty $\beta \ge 0$ and contains only $L_0$. By $\mathbb{Z}/32$-rotation, dropping **any single** ternary measurement $T_r$ raises the full 3-message classical maximum to $\ge 62 > 60.048235$. Explicit perfect-cell 3-class partitions also attain **65** at $\beta=1$ and **76** at $\beta=0$ (binary-only, 15 changes, 0 diagonal errors). The exact 4-message classical maximum of $W$ is **80** (attained by four 8-arcs).
4. **Exact critical noise thresholds & binary penalty sharpness**: Preparation white noise, unpadded measurement noise, and 3-outcome padded measurement noise all yield identical uniform-noise score `-128`, giving the exact joint visibility threshold $(1-s)(1-t) > v_{\text{crit}}^{\text{rat}} = 1434704375/1435031534$ ($\eta_{\text{crit}}^{\text{rat}} = 327159/1435031534 \approx 2.2798 \times 10^{-4} \approx 1/4386.34$, sharpening `#1275`'s `1/5000` check; regular 32-gon $\eta_{\text{crit}}^{\text{reg}} \approx 2.5650 \times 10^{-4} \approx 1/3898.62$). With $\beta=2$, the exact minimal binary diagonal penalty keeping the single-message bound at 20 is $\alpha_{\min} = 8/3$.
