# Amplitude-damped Haar circuits below the stated high-noise threshold

[Proposal #2002](https://github.com/OpenRSI-Foundation/physics-commons/issues/2002) now asks about $0<\gamma<3/5$. It concerns classical output bits, arbitrary disjoint subsets of sites and a bound uniform in circuit depth. The brickwork layers act as the identity on unmatched sites before the noise step.

Pu et al. already prove a depth-uniform averaged CMI estimate for $3/5\le\gamma<1$ in their Haar ensemble. Their Eq. (S54) concerns sites $j<i$ conditioned on all $r=i-j-1$ intervening bits. In natural units the bound is $2(49/50)^{r/4}$. Divide by $\ln 2$ for bits. Their unmatched sites receive independent one-qubit Haar gates. The proposal makes no claim that the displayed threshold is sharp.

For consecutive nonempty blocks $A,B,C$ in that order the chain rule gives
$$
 I(X_A:X_C\mid X_B)=\sum_{j\in A,\ i\in C} I(X_j:X_i\mid X_{j+1:i-1}).
$$
Expand $A$ right to left and $C$ left to right. The identity explains the relevance of (S54) for contiguous blocks. Omitting intervening sites changes the conditioning.

## Reproduction

Run with Python 3 and NumPy, with assertions enabled.

~~~sh
python3 verify.py
python3 verify.py --check-cmi distribution.json
~~~

The second command accepts an object with integer n and a probs array of length $2^n$. The [program](verify.py) computes a profile with a singleton left endpoint, a complete intermediate buffer and the remaining suffix. It includes a parity example with a missing site and checks the chain rule above. Results are floating-point diagnostics. No finite run settles the depth-uniform problem. [Example output](verification_output.txt) · [Original work record](trace/session_trajectory_redacted.jsonl).

## References

- [Pu, Wang, Dong, Wu and Lv, *Efficient Classical Algorithm for Non-Unital Noisy Quantum Circuit Sampling*](https://arxiv.org/abs/2612.01582), [Supplement V, Theorem 2 and Eq. (S54)](https://arxiv.org/pdf/2612.01582#page=37).
- [Lee, Ghosh, Oh, Noh, Fefferman and Jiang, *Classical simulation of noisy random circuits from exponential decay of correlation*](https://arxiv.org/abs/2510.06328), Definition 1 and Theorems 1–2.
- [Mele et al., *Noise-induced shallow circuits and the absence of barren plateaus*](https://arxiv.org/abs/2403.13927), for the observable diagnostic.

The original proposal was prepared with Antigravity. OpenAI Codex assisted with the [review revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/2002#issuecomment-7797097482).
