# PC-6242 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

- 2026-12-29 02:59:14 to 03:10:46 UTC. Read the problem and its sources from the official snapshot, screened previous titles, searched for the Killing-vector construction, Weyl doubling, Brill–Lindquist data and chiral gravity. Derived (1) by separating the Hessian into pole contributions. Chose a three-centre example to test the curvature obstruction to static lapse data.
- By 2026-12-29 03:10:46 UTC. The remote CPU run of `verify.py` with SymPy obtained det E = −16/343, positive discriminant, zero Euclidean stabilizer, the chiral contraction and the single-centre coefficient. These checks use exact arithmetic. They do not determine the metric away from the initial slice.
- The accompanying proof gives the analytic no-Killing argument and specifies the volume input and branch for the spacetime construction.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.
