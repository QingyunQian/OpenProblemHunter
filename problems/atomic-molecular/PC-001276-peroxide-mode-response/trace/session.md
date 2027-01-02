# Selected tool record for PC-1276

All events UTC 2027-01-02. Local identities, credentials, machine paths, and material from other problems omitted.

- 10:10:18 and 10:14:37. Literature lookup including the [gradient paper](https://arxiv.org/abs/2102.09897) and [mode selection rules](https://arxiv.org/abs/2509.26407). Read the problem and reused coordinate/weak matrix routines. The requested outputs are both derivatives across modes.
- 10:22:30. Initial fixed-density trial gave mode 0 slope −276.75752 and curvature −591.29590. It had used a theoretical zero for the central stationarity residual in a second difference. This is unsafe when a small numerical residual is divided by the squared step. Discarded this trial.
- 10:28:45. All-state repository searches for the two ID forms in issue bodies returned zero hits. Related searches found other problems.
- 10:29:09. Reran with the measured center subtraction. Offset −0.00097763949, first curvature −575.40885. Retained the diagnostic in corrected.txt.
- 10:31:19–10:32:08. Completed the three separate relaxed displacement batches. Center property 269.7922736854 after graph refinement. The files contain the initial and refined properties separately.
- 10:38:03. Completed refined.py on six modes with residual correction at fixed Fock. Center subtraction −0.00095255893, band gap 0.6945080, adjoint relative residual below 1e−13.
- 10:43:03. Paired displacement differences and twofold mode tests. All six detected parities as expected, largest numerical parity defect below 6e−6.
- 10:51:19. Refreshed official PC-001276 card and issue form. No matching submission in the title search.
- 10:51:33. Finished a second step pair on the same six modes.
- 10:53:28. Repeated the comparison with both prediction stencils. Excerpt from compare.py follows.

```text
error max [0.0005874  0.00115035] mean [0.00017203 0.00043782]
unrefined max [0.00446048 0.64018852] mean [0.0025657  0.28738368]
step max [2.96792706e-06 5.96127154e-04] mean [1.36847616e-06 3.08049400e-04]
test-step max [0.21391406 0.22531836] mean [0.05444442 0.05886818]
direct-1 max 0.00017528038734582196 mean 6.672705582138969e-05
frozen tangent-2 max 297.3713713370333 mean 101.76006836349973
```

The executable sequence, convergence caveats and raw data are linked from the [reproduction notes](../log.md).
