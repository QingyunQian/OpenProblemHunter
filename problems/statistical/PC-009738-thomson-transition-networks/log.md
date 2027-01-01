# Research record for PC-9738

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [original research log](https://github.com/QingyunQian/OpenProblemHunter/blob/86fe2e2c9f7034eed80f5b65ca3b6507693fb5ce/problems/statistical/PC-009738-thomson-transition-networks/log.md) records the first investigation. Results from that version are superseded where the review identified errors. The attached session file is historical.

Tail fits, model comparison and growth diagnostics conditional on the sampled networks. None is assumed to have reached saturation.

## 2027-01-01 07:23:27 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15830#issuecomment-8249643555)

Compared the thirteen networks with the source sizes, checked last-stage additions, separated converged searches from unique states, and reran final-component fits. Reported both N = 120 protocols and the endpoint mismatches. Limited all conclusions to observed subnetworks.

Run `python3 verify_all.py --n-boot 1000 --workers 2` with NumPy and SciPy. This replays the numerical spot checks, growth counts, component sizes, final tail fits and synthetic examples using the archived data. It does not certify every edge or saturation.
