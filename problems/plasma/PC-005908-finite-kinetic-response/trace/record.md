
- 2026-12-27 20:58:41 UTC — Checked the official problem, the 2026 electron-transport review, prior Padé Landau-fluid closures and waterbag reductions. The target became a reversible finite-state transfer test for linear kinetic processes, a shape criterion in parallel magnetized Vlasov–Poisson, and explicit held-out momentum and heat predictions. GitHub all-state search including PC-5908 returned [].

- 2026-12-27 20:59:52 UTC — Ran python3 -I verify.py (renamed on the remote CPU for isolation). Output

```
Sun Dec 27 20:59:51 UTC 2026
k=2 wp^2=1 s=2, momentum (314/1657, 0i) parallel heat (-96/1657, 0i)
PASS: 36 held-out kinetic vs fluid transfer tests with six moments each
```

- 2026-12-27 21:00:02 UTC — Derived the rational velocity-derivative test and used a uniform convolution of a third-order Lorentzian as a smooth nonrational marginal. Independent kinetic residues at shifted poles and a six-equation linear solver agreed in 36 cases. No measured data or nonlinear simulations were used.

- 2026-12-27 21:05:10 UTC — Searched for waterbag classifications. Jones–Morrison discuss source-free reconstruction conditions, and Burby treats singular distributions. Added a distinct controlled-observability argument deriving invariance from restarts and density-only observations, then finite-dimensional tangency. Added rational tests for the nonlinear edge equations.

- 2026-12-27 21:05:18 UTC — Ran python3 -I verify.py (renamed on the remote CPU for isolation). Output

```
Sun Dec 27 21:05:17 UTC 2026
k=2 wp^2=1 s=2, momentum (314/1657, 0i) parallel heat (-96/1657, 0i)
PASS: 36 held-out kinetic vs fluid transfer tests with six moments each
PASS: four-edge Jacobian determinant 17280 and 48 nonlinear moment identities
```
