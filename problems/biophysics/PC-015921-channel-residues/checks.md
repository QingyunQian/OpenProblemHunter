# Reproduction record for PC-15921

Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
g [0.68941235 0.77847084] gate residues [[-0.43156391  0.07157643  0.84894886]
 [-0.35963659  0.05964702  1.06118608]] times [[0.23676688 8.51601076 5.45858469]
 [0.15784459 5.67734051 3.63905646]]
mean rightmost (-0.12072164505531655+0j)
local E rightmost (-0.12064512669225035+0j)
local I rightmost (-0.17933813990840897+0j)
0 Hz E response to E drive (0.8806929313776893+0j) I response (0.030881930209095076+0j)
8 Hz E response to E drive (0.9119009272824032+0.1548128929207253j) I response (0.03252086283696422+0.00395228794093861j)
cell,gate,rel. E,rel. I 0 0 0.0011876 0.0011876
cell,gate,rel. E,rel. I 0 1 0.0057648 0.0057648
cell,gate,rel. E,rel. I 0 2 0.0501090 0.0501090
cell,gate,rel. E,rel. I 1 0 0.0000003 0.0004677
cell,gate,rel. E,rel. I 1 1 0.0000017 0.0025301
cell,gate,rel. E,rel. I 1 2 0.0000210 0.0307765
60 Hz E response to E drive (2.3415223210847036-0.47055805857613614j) I response (0.06792282341151704-0.08177089250034437j)
cell,gate,rel. E,rel. I 0 0 0.0225637 0.0225637
cell,gate,rel. E,rel. I 0 1 0.0098988 0.0098988
cell,gate,rel. E,rel. I 0 2 0.1808869 0.1808869
cell,gate,rel. E,rel. I 1 0 0.0000054 0.0065588
cell,gate,rel. E,rel. I 1 1 0.0000049 0.0058517
cell,gate,rel. E,rel. I 1 2 0.0001267 0.1525565
160 Hz E response to E drive (0.3018488267020909-0.9481593000950292j) I response (-0.017203998079510775+0.006638888542881511j)
cell,gate,rel. E,rel. I 0 0 0.0232843 0.0232843
cell,gate,rel. E,rel. I 0 1 0.0016431 0.0016431
cell,gate,rel. E,rel. I 0 2 0.0292605 0.0292605
cell,gate,rel. E,rel. I 1 0 0.0000008 0.0146929
cell,gate,rel. E,rel. I 1 1 0.0000001 0.0021959
cell,gate,rel. E,rel. I 1 2 0.0000033 0.0572279
amplitude,max response discrepancy 0.01 1.7401970261920116e-05
amplitude,max response discrepancy 0.005 4.350375738240104e-06
```

The observable is a complex population voltage, with stable rest and balanced synaptic blocks. The example is a conductance-based model with illustrative synapses, not a fit to a particular animal or a theory of suprathreshold rates.
