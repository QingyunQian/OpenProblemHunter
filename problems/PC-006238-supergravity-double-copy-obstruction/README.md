# PC-6238 · A fixed analytic supergravity and its tree amplitudes

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Submission #1631](https://github.com/OpenRSI-Foundation/physics-commons/issues/1631)

**Partial result.** The unrestricted double-copy question remains open. The earlier universal disproof is withdrawn.

The main result in [§4 of proof.md](proof.md) fixes a single convergent gauge kinetic function before the choice of the two gauge theories. The polarization-summed on-shell data of the target have infinite transcendence degree. This excludes every tree construction algebraic over a fixed finite list of real constants, including projections of arbitrary finite size. The soft-scaling argument extends this result to a class of infinite towers. A separate measure-zero argument covers a specified countable catalogue of finite-dimensional locally Lipschitz families for almost every choice of the series.

The four-point results have independent assumptions. Section 2 tests both crossed channels in a massless four-fermion current representation. Section 3 tests ordinary adjoint massless KLT products with the polynomial and scaling conditions stated there. Unrestricted functions, kernels, contact ambiguities and arbitrary projections require further work.

## Reproduce the finite checks

Run from this directory with Python 3.12 and its standard library.

```sh
python3 -IS verify_all.py > replay.txt
diff -u verification_output.txt replay.txt
```

The six checks cover the analytic majorant and tree valence, the elastic and crossed spinor identities, complementary minors, a degree-four evaluation matrix, helicity and scaling arithmetic, and the contact tensor norm. Stage 6 checks the kinematics at two rational polygons and the norm through twelve scalar legs. No finite computation establishes the analytic or all-multiplicity statements. See [the proof](proof.md) for the arguments and [the log](log.md) for the changes to the original submission.
