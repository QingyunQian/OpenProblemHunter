# Reproduction record for PC-10210

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
graph 0 4000 trajectories, observed survival at 4,8,16,32 [0.2595, 0.13275, 0.07075, 0.0355]
T, central test at u=7/8, S/T^2, exact survival at j=T-1
32 29/32 0.514648 1/31
48 43/48 0.509983 1/47
128 113/128 0.503845 1/127
192 169/192 0.502577 1/191
512 449/512 0.500973 1/511
768 673/768 0.500649 1/767
2048 1793/2048 0.500244 1/2047
3072 2689/3072 0.500163 1/3071
8192 7169/8192 0.500061 1/8191
12288 10753/12288 0.500041 1/12287
graph 1 4000 trajectories, observed survival at 4,8,16,32 [0.2475, 0.12725, 0.05925, 0.02925]
T, central test at u=7/8, S/T^2, exact survival at j=T-1
32 5/8 0.514648 1/31
48 9/8 0.621094 1/47
128 5/8 0.503845 1/127
192 9/8 0.613688 1/191
512 5/8 0.500973 1/511
768 9/8 0.61176 1/767
2048 5/8 0.500244 1/2047
3072 9/8 0.611274 1/3071
8192 5/8 0.500061 1/8191
12288 9/8 0.611152 1/12287
degree permutation through 65535
```

The size distribution has a power-law envelope. Refractoriness suppresses within-burst echoes. The matched four-model empirical comparison and time-warping test are open.
