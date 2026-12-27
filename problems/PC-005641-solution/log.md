# PC-5641 · Method and checks

I started with the two modulated chains of Tao, Zhang and Xu. Exploring several sech centers revealed stationary solutions of both signs of the constrained Hessian. I used the positive branches to test the full frozen spectrum, then a direct time evolution to measure transport. A coarse Newton step failed near a soft part of the five-site branch. I reduced the predictor spacing and subdivided adaptively to validate whole intervals between knots by contraction. I added integer residual tests, a position check on the ring and a rational homotopy check at periodic and antiperiodic Bloch momenta. The record retains the failed step and an earlier position check with the wrong array origin.

The final dynamics includes changes of tolerance and size. An alternating nonlinear dimer model gives a complementary analytic test of the finite-speed criterion. I checked its rotating-frame formula and stability under a small extra Kerr term against direct integration.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/8221689d80323e7e17af4b0d4ad60a16c801efc7/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

## Revision

I credited Tao, Zhang and Xu for both stability and slow transport and separated those observations from the finite-ring certificate. I retained the rephasable dimer as a linear control. At on-site Kerr strength 1.8 I proved a positive frozen Hessian bound, enclosed both strokes including the uncertain outgoing masses by integer polynomial residuals and checked selected displacements independently with complex amplitudes.

[Review response](revision.md)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
