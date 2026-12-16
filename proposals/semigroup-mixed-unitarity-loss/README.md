# Loss of Mixed Unitarity After a Positive Time in a Unital Quantum Dynamical Semigroup

Supporting verification code for the Physics Commons problem proposal asking whether a finite-dimensional unital quantum dynamical semigroup $\{\Phi_t = e^{t\mathcal{L}}\}_{t \ge 0}$ on $M_d(\mathbb{C})$ can be mixed unitary at some positive time $s > 0$ and fail to be mixed unitary at a later time $t > s$ (equivalently, whether $t_0 < t_1$ can occur in Theorem 5.4 of Bhat and Devendra, `arXiv:2512.23598v3`).

## Quick start

```bash
python3 verify.py
```

Running `verify.py` executes five calibrations in ~2 seconds:

1. **GKLS & unital CPTP verification ($d = 3$, Example 5.11 of Bhat–Devendra `2512.23598v3`)**: Checks Hermitian preservation, $\mathcal{L}(I_3) = 0$, $\operatorname{Tr}(\mathcal{L}(X)) = 0$, the GKLS positivity criterion $\Pi_\perp J(\mathcal{L}) \Pi_\perp \succeq 0$, and CPTP/unitality of $\Phi_{0.5}$ and $\Phi_{4.0}$ for $\mathcal{L}(X) = \frac{1}{2}(\operatorname{Tr}(X)I_3 - B X^T B^*) - X$ with $B = \bigl(\begin{smallmatrix}1&0&0\\0&0&-1\\0&1&0\end{smallmatrix}\bigr)$.
2. **Non-mixed-unitarity at small time ($t = 0.5 < t_* \approx 1.403352$)**: Evaluates the exact witness $W_\Gamma = J(\Gamma)$ of Lemma 5.7 / Example 5.11, confirming $\langle W_\Gamma, J(\mathcal{L})\rangle = -1/9$, exact agreement with Bhat–Devendra's analytical formula for $\langle W_\Gamma, J(\Phi_t)\rangle$, the exact Mendl–Wolf singular-value lower bound $\min_{U \in U(3)} \langle W_\Gamma, J(\operatorname{Ad}_U) \rangle = 0$, and multi-start optimization over $U(3)$.
3. **Eventual mixed-unitarity at large time ($t = 4.0$)**: Synthesizes and verifies an explicit 23-term convex combination $\Phi_{4.0} = \sum_j p_j \operatorname{Ad}_{U_j}$ ($p_j > 0, \sum_j p_j = 1, U_j \in U(3)$) matching $J(\Phi_{4.0})$ to $\sim 10^{-13}$.
4. **Always-mixed-unitary contrast (Remark 5.3 of `2512.23598v3`)**: For the untwisted Werner–Holevo generator $\mathcal{L}_{\mathrm{WH}}(X) = \frac{1}{2}(\operatorname{Tr}(X)I_3 - X^T) - X$, constructs an exact analytic 61-term icosahedral $\mathrm{SO}(3)$ mixed-unitary decomposition at $t = 0.5$ matching $J(\Phi_{0.5})$ to $\sim 10^{-16}$.
5. **Negative controls**: Verifies that an invalid witness is refuted by $U(3)$ optimization and that a non-GKLS generator ($-\mathcal{L}$) is rejected.

## Checking a candidate counterexample

To test a candidate witness (`L_mat`, `s`, `t`, `p_s`, `U_s`, `W_t`) stored in a NumPy `.npz` archive:

```bash
python3 verify.py --check-npz candidate_semigroup.npz
```

## Dependencies

- Python 3.11+
- `numpy`, `scipy`

## Files

- `verify.py` — standalone verifier and calibration suite
- `verification_output.txt` — exact output of `python3 verify.py`
- `issue_draft.md` — full Physics Commons problem proposal text
- `title.txt` — proposed GitHub issue title
