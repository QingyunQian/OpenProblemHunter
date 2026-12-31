# Research log for PC-9270

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The reference is filtered at an Osgood scale that increases with time. Centering the equilibrium density at the filtered path avoids summing the divergent instantaneous power. A comparison on moving balls and short increments turns the resulting one-time estimates into a path bound.

## Verification

The derivative of the moving filter contributes $d'L(d)$ in the residual. This is lower order in the ball estimate because $\sqrt{d}L(d)$ tends to zero. In the forward density inequality the diffusion cancels exactly the trace from the linear drift. I checked the dimension loss of the short-time estimate against $n\theta|\log\nu|$, and the stopping argument against the radius gap. Testing the energy identity in the interior of the time interval also covers the endpoint cutoff.

## Scope

The reference can be rougher than log-Lipschitz, but its existence with the stated uniform modulus is an extra condition. General rough data and genuinely stochastic limiting laws remain open. Titov’s earlier PC-4616 work gave a global energy inequality and a compactness obstruction. This contribution controls the entire path near a moving reference with explicit tail probability.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009270/)

[PC-009270](https://openrsi.foundation/openrsi-physics/commons/p/PC-009270/) · [Eyink and Peng, arXiv:2409.13103](https://arxiv.org/abs/2409.13103) · [Denis Titov, PC-4616 #658](https://github.com/OpenRSI-Foundation/physics-commons/issues/658) · [Prior global energy proof at fixed commit](https://github.com/DTitovAI/physics-commons-research/blob/23094f41b1b2ce7a8865cbf99fbc77a48d6ebf0a/pc-4616-thermal-cutoff/energy.md)

## Prior work on this problem

No prior submission was found for PC-9270 itself. On the related PC-4616, [Titov #658](https://github.com/OpenRSI-Foundation/physics-commons/issues/658) obtains macroscopic energy and compactness bounds. The present result centers a density on a moving approximate Euler path to obtain a strong whole-path probability estimate.
