# Exact Two-Copy Value of the Quantum Cloning Game

Supporting verification code for the Physics Commons problem proposal asking for the exact optimal winning probability $\omega^*(\mathrm{QCG}_2^{\times 2})$ of two parallel repetitions of the unrestricted two-player quantum cloning game.

## Quick start

```bash
python3 verify.py
```

Running `verify.py` executes five calibrations in under 1 second:

1. **Single-copy game $\mathrm{QCG}_2$**: Exact symbolic (SymPy) verification that $\omega^*(\mathrm{QCG}_2) = \frac{1}{2}\lVert \Gamma^A + \Gamma^B\rVert = \frac{3}{4}$, attained by $\lvert \varphi \rangle = (\lvert \Phi^+\rangle_{RA}\lvert 0\rangle_B + \lvert \Phi^+\rangle_{RB}\lvert 0\rangle_A)/\sqrt{3}$ and matched by the single-copy cap matrix $\frac{1}{2}\lVert N_1 \rVert = \frac{3}{4}$, contrasted with the prior parallel-repetition upper-bound base $\cos^2(\pi/8) = \frac{2+\sqrt{2}}{4}$.
2. **Challenge-independent two-copy value (Naig–Fenner Prop. 4.4)**: Exact verification that challenge-independent strategies achieve optimal value $9/16 = 0.5625$.
3. **Naig–Fenner Theorem 4.1 counterexample**: Exact symbolic (SymPy) verification of the $64 \times 64$ integer operator $K = 4H$, its characteristic polynomial, and $Kw = (5+\sqrt{17})w$, plus independent evaluation via the general finite-dimensional strategy evaluator (both without ancillas and with an ancilla path $\dim E_A = 2$) and the $16 \times 16$ block Gram matrix, confirming winning probability $(5+\sqrt{17})/16 \approx 0.570194101601$ and all block norms $\lVert M_{x,y} \rVert \le (N_2)_{x,y}$.
4. **Naig–Fenner Corollary 5.1 & Proposition 3.2**: Exact symbolic spectrum of the $4 \times 4$ directional cap matrix $N_2$, verifying $\frac{1}{4}\lVert N_2 \rVert = (11+\sqrt{65})/32 \approx 0.595695554634 < \cos^4(\pi/8)$, together with exact tightness of the loop cap $\lVert M_{01,10}\rVert = 1/2$ and chain cap $\lVert M_{11,00}\rVert = 1/4$.
5. **Negative control**: Confirms that an invalid non-unitary response operator is cleanly rejected.

## Checking a candidate strategy

To evaluate any finite-dimensional unitary strategy `(U_00, U_01, U_10, U_11, V_00, V_01, V_10, V_11)` (with optional `psi` or `rho`) saved in a NumPy `.npz` archive:

```bash
python3 verify.py --check-npz candidate_strategy.npz
```

## Dependencies

- Python 3.11+
- `numpy`, `sympy`

## Files

- `verify.py` — standalone strategy evaluator and calibration suite
- `verification_output.txt` — exact output of `python3 verify.py`
- `issue_draft.md` — full Physics Commons problem proposal text
- `title.txt` — proposed GitHub issue title
