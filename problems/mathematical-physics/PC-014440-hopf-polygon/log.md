# PC-14440 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 12:45 reviewed the marked polygon question and the related complete-invariant question PC-14439. The prescribed height is an action coordinate, so the second Hamiltonian can have a different value at the focus.
- By 12:47 checked [fake and hidden corner conventions](https://arxiv.org/pdf/1810.06915) and [multiple-pinched fiber data](https://arxiv.org/pdf/1909.03501). The Hopf pair constraints give a nonnegative reduced Jacobian and a correction to the area below each mark.
- At 12:48:19, a standard Python 3 run on a remote low-priority CPU returned these checks.

```
PASS 2783 Hopf products, moments and Jacobians
half contribution 0.011140846020699527 target 0.011140846016432676
height 0.31 Hamiltonian y 0.28771830796713466
height 0.68 Hamiltonian y 0.5988591539835674
PASS fake and hidden integer-shear fixtures
```

- By 12:52 checked [the earlier explicit-family approach](https://arxiv.org/abs/2307.10670), documented the polar charts and the locally finite convention, and verified the winding jump in the two real-entry gauges. No independently chosen normal-form pieces are used in the construction.
