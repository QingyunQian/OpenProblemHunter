# Sources and exact checks for PC-005552

* [Brunner, Gisin and Scarani, Sec. IV A, Eq. (14)](https://arxiv.org/pdf/quant-ph/0412109#page=5) describe the 4-by-3 one-box inequality and a numerical comparison around π/7.8. They prove a small-angle obstruction. Our test uses a nine-cycle and an additional pole setting, with two rows per cycle site. The full interval here follows from a rational check after division by the vanishing factor.
* [Tang, Wang and Bai, Finite Nonsignalling Resources Suffice to Simulate Entangled Qubits](https://arxiv.org/abs/2610.32319) supply a finite state-dependent upper bound for exact simulation with multiple boxes. Our lower bound concerns the one-box question and uses no upper-bound result.

## Reproduction

Run `python3 verify.py`. The single-process remote CPU run printed

```
maxima for fixed pole types [50, 40, 50, 50, 50, 50]
intervals 16384 scaled margin floor (millionths) 353
PASS
```

The first test computes the exact cyclic optimum for all six pole types by dynamic programming. The second checks strict violation on the continuum of angles by rational lower bounds, including a positive bound on the normalized score gap at the product limit. No optimizer or floating-point arithmetic is used for certification.

## AI assistance

OpenAI Codex assisted with prior-work review, the search for cyclic inequalities by linear optimization, the derivation of the analytic strategy and the exact verifier. The search used symmetry to select a candidate. The certified one-box upper bound permits fully asymmetric protocols.
