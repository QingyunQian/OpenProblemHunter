# Verification and research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [index](README.md) gives the assumptions and dependencies of each result. The work supplies partial progress on [PC-90445](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90445). The [dated record](trace/README.md) summarizes research and verification milestones.

## Reading order

1. The depth inequality in [depth.md](depth.md), Sections 1–3, is independent of the rank theorems. Its only nontrivial finite certificate is the three-variable quadratic inequality. Both the interval prescription and the exact certificate are included. [The size–depth tradeoff](saturation.md) uses the same verified inequality, including strict signs in its transverse directions. This first estimate gives an absolute positive exponent. The [quartic proof](power.md) gives the explicit coefficient $1/2$ using its own exact finite certificate. The [four-step obstruction](port_limit.md) gives a limitation of the same technique. [The bidirectional estimate](overlap.md) uses actual anticommutations, and [frames.md](frames.md) treats both a two-axis version and the cost of using all three axes.
2. [thresholds.md](thresholds.md) defines propagated correction weights and constructs two simultaneous logical identities. [branching.md](branching.md) uses these identities for three symbols, proves a local graph statement and derives a rank bound. The last step locating the gates is in [depth.md](depth.md), Sections 4–5.
3. [cuts.md](cuts.md) considers ordinary cut wire segments in a Clifford circuit. The depth reduction is proved in [quotient.md](quotient.md), Section 4. At a cut the recorded values come from the truncated prefix, and the injected errors follow the original suffix. Using the truncated circuit for both factors would in general miss paths through two cuts.
4. [deletion.md](deletion.md) treats modifications of CSS equations. Sections 1–2 require a bound on the combined modification. Sections 4–5 replace it by a bound on the individual blocks, using their temporal order. The fixed involution there is needed to prove that the completed vectors span the normalizer. [quotient.md](quotient.md) gives a concrete family of equations and an independent obstruction. [transfer.md](transfer.md) treats a separate two-pivot setting.

## Reproduction

Use Python 3.10 or newer with assertions enabled. There are no third-party dependencies. From this directory run

```sh
python3 -B -Werror replay.py
```

The [driver](replay.py) runs each finite test as a fresh Python process and compares its standard output byte for byte with the indicated text file. The complete ten-test replay was run with Python 3.12.3 on a remote CPU at low scheduling priority. Every comparison passed.

| Test | Saved output | Checks |
|---|---|---|
| [Thresholds](check_thresholds.py) | [threshold_checks.txt](threshold_checks.txt) | All $4^9$ Paulis for the small Shor syndrome calibration, two larger generalized Shor encoders, missing labels and missing corrections |
| [Branching](check_branching.py) | [branching_checks.txt](branching_checks.txt) | Nine thresholds, mixed-edge incidence and cycle labels, including three cases where a cycle obstructs the rank inference |
| [Depth](check_depth.py) | [depth_checks.txt](depth_checks.txt) | Cubic-field signs by rational intervals, the exact null vector, all 720 two-qubit symplectic maps, and a failed growth bound at base $1.8$ |
| [Bidirectional overlap](check_overlap.py) | [overlap_checks.txt](overlap_checks.txt) | 86 anticommuting pairs, path connectivity, and an example requiring a reversal |
| [Trajectory frames](check_frames.py) | [frames_checks.txt](frames_checks.txt) | All 720 inverse actions, 2,592 branching frames, 64 three-step sequences and a hypercube counterexample to a support estimate |
| [Fourth powers](check_power.py) | [power_checks.txt](power_checks.txt) | 72 initial cones, 850 total nodes, signs in the real cubic field and exact polynomial subdivision |
| [Wire cuts](check_cuts.py) | [cuts_checks.txt](cuts_checks.txt) | Three distance-two codes, 460 linear syndrome sections and a missing correction |
| [Quotient trajectories](check_quotient.py) | [quotient_checks.txt](quotient_checks.txt) | Local commutation, 220 trajectories, the weight cost of removing shortcuts and a failure at the distance threshold |
| [CSS deletion](check_deletion.py) | [deletion_checks.txt](deletion_checks.txt) | Bases of both kernels for 56 choices of removed edges, invertibility of the correction, logical rank and omitted lifts |
| [Two pivots](check_transfer.py) | [transfer_checks.txt](transfer_checks.txt) | Four alternating-coupling matrices, a perturbed commutation equation and explicit weight-six logicals |

The sample codes have limited parameters and are used to test identities and failure cases. The asymptotic results rest on the proofs. The tests do not decide whether the requested family exists.

## Relation to earlier work

The source comparison used [the problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533), [Zhu et al.](https://arxiv.org/abs/2612.26879v1) and the results linked from the [index](README.md). The binary-label graph argument is a weighted use of the standard depth reduction described in [these notes](https://www.cs.toronto.edu/~toni/Courses/PvsNP/Lectures/lecture9.pdf#page=2). The code-specific ingredients are the Pauli propagation estimates, the rank and correction identities, and conditions under which modified CSS equations admit simultaneous correction.
