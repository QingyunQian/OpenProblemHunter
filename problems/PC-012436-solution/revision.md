# PC-12436 · Response to the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9823#issuecomment-8113824132)

Section 5 fixes the chart, volume multiplier, waypoint and square-root lift, and gives a path-selection rule for other inputs. It certifies the smooth part of the path, removes the four endpoint factors in the determinant test, and uses the simultaneous resolution of Section 3. The period table uses the momenta of Section 2 and includes both the original Jacobian and the change of homogeneous coordinates. The calculation compares two Taylor transports and two endpoint grids, then checks isotropy and positivity in the Pham basis. Numerical uncertainties are reported separately from the analytic formula. The transport and path-certificate routines are shared between PC-12436 and PC-12438. Each archive contains its own runnable copy.

[Revised result](proof.md) · [Verification](output.txt) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/e96ab77fea80a4ccfb60a6f4b98c394f08778b0a/problems/PC-012436-solution)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
