# PC-6061 · Method and checks

Derive the signed work kernel in Jacobi coordinates and integrate the circular phase in the straight impulse model. Match to hyperbolic scattering from either star and include quadratic recoil and the exit channel. Validate on three speed and mass combinations, each with 200,000 importance proposals. Preliminary barycentric integration had significant roundoff on the very closest passages. The final code tracks the displacement from a nearby star and rechecks total energy, endpoint work, outgoing state, tolerance and starting distance. Comparison with the published Student shape uses explicitly stated scale calibrations.

[Official snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/e5196e01eccd5c497b9ec73f8e0fe27a9a554a04/data) · [Dated activity](trace/activity.jsonl)

Developed with Codex. This is one problem from a shared session.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
