# PC-12436 · Method and checks

I subtracted paired propagators to get a linear slice and looked for null directions at infinity eliminating two quadrics without radicals. Four other directions force singularities of the projected quartic. I checked the affine Jacobian, four Hessians, degree-nine Jacobian space rank and character basis by exact arithmetic. To use the Fermat period expansion at a singular endpoint I introduced a square-root base change and checked holomorphic extension in the two local charts at every node.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/8221689d80323e7e17af4b0d4ad60a16c801efc7/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

## Revision

Section 5 fixes the chart, volume multiplier, waypoint and square-root lift, and gives a path-selection rule for other inputs. It certifies the smooth part of the path, removes the four endpoint factors in the determinant test, and uses the simultaneous resolution of Section 3. The period table uses the momenta of Section 2 and includes both the original Jacobian and the change of homogeneous coordinates. The calculation compares two Taylor transports and two endpoint grids, then checks isotropy and positivity in the Pham basis. Numerical uncertainties are reported separately from the analytic formula. The transport and path-certificate routines are shared between PC-12436 and PC-12438. Each archive contains its own runnable copy.

[Review response](revision.md)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
