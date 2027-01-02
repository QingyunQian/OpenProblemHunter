# Tool record for PC-1277

Problem-specific public tool events, 2 January 2027 UTC, Codex. Times below are preserved at result capture. Machine addresses, paths, unrelated activity and private inputs have been removed. This is a curated tool record with reproducible calculations.

- 09:49:40. Read the PC-001277 official statement from d748192cf6b50812d5ffac5fc63a15d1baada4c1. The geometry-held-out option is explicit.
- 09:49:45. All-state GitHub title query. Found #15920, a partial submission.
- 09:49:48 and 09:50:40. Searches on molecular PV vibrational derivatives, atomic projections and H2X2 torsion. Read the earlier Issue's specific limitation and consulted the sources in the paper. Direct DOI access was incomplete. The new reference values are our own calculations.
- 2027-01-02 09:53:00 UTC. Consulted the PySCF spinor, Dirac HF and X2C interfaces. 2027-01-02 09:56:47 UTC. Read weak-charge and gamma-five conventions and Sunaga and Saue.
- 09:57:21. Verified the PySCF 2.11.0 Linux wheel against its PyPI digest and used a private installation on a remote CPU. An initial direct download had stalled.
- 09:59:54. Preliminary 6-31G spinor and quadrature test at a trial dihedral. Oxygen 0 direct and local contractions before weak prefactors were −2.43267644e−6 and −2.23248060e−6 for DCHF. Discarded this pilot geometry and basis from the fit.
- 10:02:31. After correcting the mass array type, the 6-31G* RHF path calculation returned frequencies beginning at 407.87560561 and 1145.02852859 inverse cm. [Geometry output](../paths_log). Corrected the tuple assembly of the atomic blocks before molecular prediction.
- 10:04:56. Calculated equilibrium and torsional development data. [Initial table](../pilot1.log).
- 10:06:57. All-state body checks for three PC-number spellings and the problem name identified no additional matching benchmark.
- 10:07:30. Two-channel fit from the origin and signed 0.35 torsional displacements. Output excerpt follows.

```text
train 0 -0.35 +0.35 [[43.48599737 41.8027252 ]
 [46.60432527 46.63533296]
 [29.97227929 24.95500749]] [269.80412395206554, 326.92776132763197, 144.28040315849972]
coefficients, condition [-6.0246407  12.91011347] 31.725209910282313
0.0 [43.48599737 41.8027252 ] 277.69041579347396 269.80412395206554
-0.1 [45.51776148 44.48665756] 300.0996383560975 294.4788592509748
0.1 [40.58303924 38.11297425] 247.54459206140496 239.39059545351785
site and spin-free control (array([[ 2.17430021e+01,  2.09013663e+01],
       [ 2.17429953e+01,  2.09013589e+01],
       [-1.70193977e-23, -1.817
```

- 10:09:10. Evaluated that model during the development scan. The stretch response had the wrong sign. Output excerpt follows.

```text
1 -0.05 P=262.963377 ref=272.285809 residual=-9.322432
1 0.05 P=292.983357 ref=267.395179 residual=25.588178
1 -0.15 P=235.046121 ref=277.466908 residual=-42.420787
1 0.15 P=325.450740 ref=262.789789 residual=62.660951
```

- 10:09:57. Completed [development scan](../holdout.log), including a mirror and a tightened solve. Added a linear O–O-distance modulation and the outer stretch pair to calibration. No previously viewed point is counted among the twelve transfer cases.
- 10:10:28. Ran isotopes.py fit and recorded the frozen file before the reference run.

```text
three coefficients [-4.4774172  11.2393215  22.90670094] condition number 45.82050600001862
modes [('HH', array([ 407.8756, 1145.0285])), ('DD', array([ 298.5684, 1107.3788])), ('HD', array([ 357.5335, 1140.6422]))]
DD 0 -0.24 310.925095
DD 0 0.24 217.112397
DD 1 -0.1 273.796981
DD 1 0.1 273.796946
HD 0 -0.24 315.164745
HD 0 0.24 203.84171
HD 1 -0.1 250.343548
HD 1 0.1 299.222348
mix -0.18 -0.08 315.35733
mix -0.18 0.08 304.442246
mix 0.18 -0.08 216.501101
mix 0.18 0.08 213.048122
e5f792d113afcda118a0a6c51349d8ebd091402c6db4a7782e94dbaa61a5532f  frozen.json
```

- 10:15:47. Ran isotopes.py test. SHA-256 before and after follows. Every output row is retained [here](../transfer.log).

```text
e5f792d113afcda118a0a6c51349d8ebd091402c6db4a7782e94dbaa61a5532f  frozen.json
e5f792d113afcda118a0a6c51349d8ebd091402c6db4a7782e94dbaa61a5532f  frozen.json
```

- 10:16:20. Ran validate.py on the frozen set. [Full diagnostics](../diagnostics.txt). The energy MAE, RMS error and maximum absolute error were 4.032710, 5.510156 and 15.255882 in units of 1e−21 Hartree.
- 10:18:19. Ran a direct finite-field difference.

```text
field sign 1 energy -150.8715034258678
field sign -1 energy -150.87150343126365
central estimate 269.79307676811004
expectation 269.80412395206554 difference -0.01104718395549753
PASS
```

- 10:21:38. Repeated the official and all-state title checks. Same question, no matching full result found.
