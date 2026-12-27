# PC-3422 · Logarithmic readout with arbitrary sharing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result for case (i).** In the terminal binary readout model of [#10731](https://github.com/OpenRSI-Foundation/physics-commons/issues/10731), all but a vanishing fraction of $W$ outputs need $\Omega(\log W)$ inputs even when arbitrarily many outputs share each input. This improves the earlier $\Omega(\sqrt{\log W})$ for unrestricted sharing. The result holds for arbitrary pre-bank joint data, any fixed TV error below one, and even for adaptive decision-tree query depth. The attack uses only independent replacements by fixed signs.

- [Proof and feedback bounds](feedback.md) separates the cost of guessing popular inputs under the ideal law from concentration for the actual inputs under attack. Equation (2) allows $D$ preceding and current locations in each noisy ancestry. No feedback gives $D=1$. Equation (4) covers arbitrary feedback across a fixed number of rounds, with an extension to growing round count. Equation (5) gives a weaker bound for fully sequential feedback.
- [Sharp delivery tradeoff](tradeoff.md) proves $M=\Theta(W\max\{1,\log W/q\})$ in the abstract no-feedback model when each delivery can be read by at most $q$ output functions and the wiring is fixed. A blockwise binary linear map gives the upper bound, using an independent fair upstream source and free reliable processing after the bank. Thus $q$ of order $\log W$ already allows $M=O(W)$.

If at most $O(W)$ distinct deliveries are charged to a tick, the converse for this constant-depth ideal family is $\Omega(\max\{1,\log W/q\})$ ticks. It does not imply a superconstant time cost from unrestricted fan-out alone. The model still requires an identifiable noisy interface and a fixed decoder with no uncharged supply of new random bits. It does not settle the unrestricted compilation or noiseless classical questions.

## Reproduction

The arguments are analytic. Run `python3 -B checks.py` on a remote CPU with Python 3.10 or later, using the standard library. Compare [checks.txt](checks.txt). The first diagnostic exhausts three-bit truth tables and their restrictions, checking the causal Fourier identity and each martingale step for a nonlinear feedback example. The second checks the matrix selection and rank-loss criterion for every fault support of four short examples. Both use exact rational arithmetic. The sample independent-fault probabilities do not enter the general upper bound.

[Research log and sources](log.md) · [Selected dated activity](trace/README.md)
