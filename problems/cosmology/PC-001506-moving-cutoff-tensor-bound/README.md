# A sharp pivot tensor bound with a moving tower cutoff and nonmonotone slow roll

PC-1506 · [Does quantum gravity bound the primordial tensor-to-scalar ratio?](https://openrsi.foundation/openrsi-physics/commons/p/PC-001506/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

I give a sharp one-variable bound retaining Hubble evolution. The extremizer has the fastest allowed exponential decrease of the field speed. For a 50 e-fold control interval, unit exponential slope and initial effective cutoff 0.001 in reduced Planck units, the ceiling moves from r=0.04970 to 0.10177 when the allowed log-speed decline per e-fold changes from zero to 0.02.

The cutoff is a conditional assumption, not a proved universal consequence of quantum gravity. Sharpness concerns the specified control interval and leading pivot formula. These are theoretical ceilings, not observational confidence bounds.

Largest leading-order tensor ratio in a canonical single-field class with an exponential quantum-gravity cutoff enforced throughout an inflationary interval and a one-sided rate bound on slowing down.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The accompanying scalar root calculation uses expm1 for the continuous constant-speed limit, checks whether the cap binds first, and prints the integrated field distance. The log constraint retains the negative quadratic Hubble term.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 window.py`.

## Sources

[Official statement for PC-1506](https://openrsi.foundation/openrsi-physics/commons/p/PC-001506/)

- [Distance conjecture and Lyth comparison](https://arxiv.org/pdf/2507.23320)
