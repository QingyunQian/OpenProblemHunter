# PC-14442 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 03:45 UTC read the Commons question and consulted Palmer's discussion, the connectedness paper and the Hamiltonian complexity-one classification literature linked in the README. The distinction between the underlying torus action and the partition by connected leaves affects which comparisons are allowed.
- Developed a model-coordinate test by removing isotropy orbits, comparing the angular forms, and testing their smooth extension. The kernel over an identity quotient map is computed by rotation invariance on the slice. Its abelian group law permits a degree-two existence test and the degree-one marked classification.
- At 03:48:07 UTC ran `python3 verify.py` on a remote CPU with Python 3.12.3 under the transferred filename verify14442.py. The exact test verifies the form identity in Section 6 for each ordered basis pair and all integer shifts from −3 through 3.

```
PASS marking shear for torus dimension 2
PASS marking shear for torus dimension 3
PASS marking shear for torus dimension 5
```

This tests the example. The general classification and existence argument is a proof using smooth functions and sheaves.
