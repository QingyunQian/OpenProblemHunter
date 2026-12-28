# Reproduction record for PC-2439

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
w, R, T20 66748815283800.61 7.52823248523747e-11 509.8429757278291
grav, E2, 2E1, M2, ratio 4.149065520224623e-46 2.94e-11 1.0012121345506602e-19 4.109402491755847e-20 1.4112467755866063e-35
2E1 sensitivity 2.4058346178168496e-20 3.8493353885069593e-19
radius pc, max line-centre optical depth estimate 0.36418071175390865 0.00029542418321118474
CMB occupation, all-excited rate and W 5.54911196626266e-82 246627519995.58347 1.736046121028141e-09
C, P, tau, x2, gravitons/s, W, photons/m2/s, shot, signal 1e-12 3.0531637288153463e-14 32850937272.593372 0.0010029929013827023 247365651.8411907 1.7412419358642011e-12 146495.86290526137 1.470738077037527e-07 1.3630069114477908e-35
C, P, tau, x2, gravitons/s, W, photons/m2/s, shot, signal 1e-10 3.0531637288153464e-12 7549268572.36457 0.023049152984229115 5684555438.4992285 4.001439263125515e-11 3366529.863775821 3.0680100702386686e-08 3.13224099365132e-36
C, P, tau, x2, gravitons/s, W, photons/m2/s, shot, signal 1e-08 3.0531637288153464e-10 96761149.14956525 0.02954276309419445 7286058395.738227 5.1287599274129595e-11 4314978.267666097 2.7099339766401498e-08 4.0146834763377334e-38
photons needed even without collisions 5.02104454936255e+69
```

A negative observability result for the specified transition and source. The sensitivity ceiling uses only the E2 rate and is insensitive to uncertainty in the suppressed channels.
