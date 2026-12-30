# PC-15728 · Vacuum-dimer calibration exposes unresolved projection errors in the polaron comparison

**Partial result.** This is a negative benchmark at one two-body parameter point, with a finite-difference check. It gives no converged polaron energy, residue, cloud population, phase boundary or many-body ordering.

The omitted dimer is now tested with both engines, two time steps and two trial parameters. The discrepancy is larger than the internal error estimates in several runs.

## Two-body target

Use one bath boson in vacuum, mass ratio one, reduced mass 1/2 and Gaussian range one. The zero-energy radial solution normalized at the origin fixes g by \(u'(10)/(10u'(10)-u(10))=0.05\), giving \(g=-5.68514589\). Solve
\[
 -u''/2+(\mu g/2)e^{-r^2}u=\mu E u,\quad u(0)=0.
\]
Matching to the decaying tail at radius 6.5 gives \(\kappa=0.05185994,\ \mu E=-\kappa^2/2=-0.00134473\). Independently impose a second Dirichlet condition on [0,L]. [The tridiagonal check](radial.txt) at L=320 gives −0.0013468930, −0.0013452681, −0.0013448621 with spacings .02, .01, .005. The last changes by about \(4\times10^{-10}\) on comparing L=160 to 320. Second-order Richardson cancellation at the last two spacings gives about −0.00134473.

## Projection tests

[The program](audit.py) invokes the earlier kernels directly. Each line below lists the two reduced energies for trial parameter 0.25 then 1.0. DMC uses 256 walkers and doubles the number of steps at half step size. PIGS uses 24 chains with half lengths 32 and 64 at the respective steps.

|kernel|step|0.25|1.0|
|---|---|---|---|
|DMC|.010|−.00125|+.02819|
|DMC|.005|−.00352|+.02562|
|PIGS|.080|+.02696|+.07550|
|PIGS|.040|+.06991|+.23955|

The largest nominal standard error is about 0.0194. The interactions, trial settings and projection lengths in this new test are specified by the driver. They are not a reconstruction of undocumented run settings. At fixed imaginary-time extent halving the step need not remove projection bias. Here the first DMC value is close while its refinement overshoots, and PIGS even has the opposite sign. A projection extent of order five is short relative to the inverse binding energy. This diagnostic cannot apportion the disagreement among finite projection, sampling, trial and implementation errors.

The old dimer reruns disagreed, the tetramer result moved from about −.0345 to −.00855, and the shipped hexamer discrepancy was 3.01 nominal standard deviations. The claimed universal 1.14 bound is withdrawn. Trial dependence of Z from .906 to .694 and population from 1.15 to 1.89, a time-step change from 7.38 to 11.02, and the absence of a matched bath-size study preclude the previous many-body error claims. In addition the triple-excitation model uses a hybrid Born coefficient in quadratic and cubic terms. Its spectrum supplies no variational bound for the local Gaussian QMC Hamiltonian. No fraction of a common correlation gap is inferred.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015728/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14129#issuecomment-8209993517) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/d6eec1f6d13a2196b54c1c9273fea4a4b04894a5/problems/atomic-molecular/PC-015728-bose-polaron-strong-coupling-ground-state) · [Sources and checks](README.md)
