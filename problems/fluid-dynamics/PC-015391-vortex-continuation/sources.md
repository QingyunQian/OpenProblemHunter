# Prior work and scope

- [Physics Commons PC-15391](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15391), official founding statement asking for conditions or an obstruction. The all-state GitHub search including this identifier gave no matches.
- [Wu, Recent progress in mathematical analysis of vortex sheets](https://arxiv.org/pdf/math/0304399), background on regularity loss and the continuation problem.
- [Lopes Filho, Nussenzveig Lopes and Schochet, A criterion for the equivalence of the Birkhoff–Rott and Euler descriptions](https://arxiv.org/pdf/math/0502215), prior weak descriptions and regular-sheet equivalence. The symmetrized vorticity identity and logarithmic compactness mechanism are classical.
- [Shao, Wei and Zhang, Self-similar algebraic spiral vortex sheets of 2-D incompressible Euler equations](https://arxiv.org/pdf/2505.03309), a different construction of exact spiral sheets. We impose no prescribed spiral similarity law.

The trace test is a direct sufficient condition with an explicit continuation. The array characterization uses one sign, finite circulation, bounded second moment, local space-time kinetic energy and curve carriage at almost every time. It gives a stronger sufficient test for every time. Neither the existence of a particular analytic singularity with symmetric trace nor universal continuation is asserted. Run `python3 -I verify.py` for rational checks of the kernel signs, second moment and symmetrization. The compactness proof is analytic.
