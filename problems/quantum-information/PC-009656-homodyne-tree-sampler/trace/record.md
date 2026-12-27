# PC-9656 · Research log (UTC, 2026-12-27)

- 20:37–20:43. Read the founding task, checked accepted and all-status issues, then examined arXiv:1707.09245 and arXiv:2404.07115. Searched low-rank and limited-connectivity simulation algorithms. Selected the occupied principal block rather than global matrix rank.
- 20:43–20:46. Derived a Gaussian conditional mean statistic, a differentiation rule to merge two tree nodes, and error bounds for dyadic sampling before the output rotation. The numerical test compares the derivative rule to direct Gaussian pairings.
- 20:46:41. A first remote single-thread test passed the empty prefix then stopped on an assertion requiring cut rank at most two. That bound applies to K in this sample, whereas conditioning on individual quadratures can increase the rank of Q. Changed the test to use the proved 6w bound and print discrepancies.
- 20:47:18. Remote Python 3/NumPy rerun on prefixes of lengths 0, 3, 7 and 8 gave ranks 0, 3, 2, 2 and moment values 1, 1.92602825221, 0.283703451781, 0.273071353275. Maximum absolute difference between methods was 1.87e-14. The check covers the contraction, not a full grid sampler.
