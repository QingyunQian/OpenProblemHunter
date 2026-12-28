# Reproduction record for PC-12810

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt 0 1e+100 7.804111e-08 8.327963 0.2939839 0.01334192 0.01227252 0.99994
z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt 0 3.0 7.804111e-08 1.596916 0.07394192 0.06957851 0.0159253 0.9999094
z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt 0.5 1e+100 1.300181e-08 8.399583 0.2957643 0.01322817 0.01125297 0.9999469
z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt 0.5 3.0 1.300181e-08 0.6694997 0.03239072 0.1659614 0.01525403 0.9999101
z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt 0.8 1e+100 5.981154e-09 8.409915 0.2960204 0.01321192 0.01050988 0.9999514
z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt 0.8 3.0 5.981154e-09 0.1908358 0.009451609 0.5822342 0.01374257 0.9999037
z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt 1.2 1e+100 2.777045e-09 8.889766e-08 7.083076e-09 1290180 0.4691448 0
z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt 1.2 3.0 2.777045e-09 8.889766e-08 7.083076e-09 1290180 0.4691448 0
z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt 2.0 1e+100 1.005091e-09 3.906897e-09 1.150182e-09 3.829034e+07 2.039544 0
z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt 2.0 3.0 1.005091e-09 3.906897e-09 1.150182e-09 3.829034e+07 2.039544 0
exterior no-go for z>=1.2 1.578262900783838e-06
```

A conditional physical prediction with prescribed ionizing spectrum, geometry and recombination response. It does not infer individual blazar parameters or model metal-line emissivities.
