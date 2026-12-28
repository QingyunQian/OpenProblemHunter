# Research log for PC-15733

## Research and verification record

2026-12-28 UTC

- 10:12–10:15. Read the Commons model, original preprint abstract and indexed extracts. Direct PDF and HTML retrieval failed. No solid speed or accurately resolved common tangent was available from the material consulted. The numerical tests therefore use explicitly illustrative inputs.
- 10:15–10:19. Derived the two-longitudinal-mode determinant and common-tangent perturbation. Kept the lattice registration calculation separate since the uniform first-order dipolar term vanishes. A remote execution attempt timed out.
- 10:19:35. Remote single-thread Python 3 run as second of two independent standard-library scripts, exit 0. Run `python3 verify.py` to reproduce these extracts.

      branches (1.0, 1.45) (1.04, 1.9) analytic 0.1327541387 h96 0.1327555604 rel 1.071e-05
      mixed excess 0.010298485
      h 1.0 hollow -0.1454389 bridge -0.0997103817 AA 0.301913445
      h 3.0 hollow -2.03239584e-07 bridge -1.3549331e-07 AA 4.06479935e-07

Checked convergence over six separations of the acoustic integral and compared two lattice truncations. The registry test uses static point sites. It does not infer a quantum solid at those separations.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

No extrapolation to close layers. A numerical prediction for a particular repulsive core still requires solid and liquid branch data.
