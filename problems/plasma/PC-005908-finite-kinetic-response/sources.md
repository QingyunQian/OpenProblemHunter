# Sources and comparison

- [Physics Commons PC-5908](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5908), official founding statement. All-state GitHub search including this number returned no match.
- [Electron-Mediated Transport in Space, Astrophysical, and Laboratory Plasmas](https://link.springer.com/article/10.1007/s11214-026-01328-0), survey motivating the transfer question.
- [Landau-fluid Padé closure paper, PRL 121, 135101](https://link.aps.org/accepted/10.1103/PhysRevLett.121.135101), prior rational approximations of kinetic response functions.
- [Besse et al., waterbag model](https://www.oca.eu/images/LAGRANGE/pages_perso/nbesse/pub/NBesse_m3as12.pdf), prior finite-fluid reductions for special distributions.
- [Phase space eigenfunctions with applications to continuum kinetic simulations](https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/phase-space-eigenfunctions-with-applications-to-continuum-kinetic-simulations/ECC63D4A5FB32ABC7A462418D0E3E49E), conventional linear phase-space response and its Cauchy integral.

Finite-rank realization, Fourier inversion and linearized Vlasov response are standard. We use these to classify transfer by rationality of the **velocity derivative**, derive the minimal field count with Poisson feedback, and construct and test a six-moment closure for smooth broadened marginals. The result is exact for the specified linear response class. It leaves general nonlinear turbulent processes open.

Run `python3 -I verify.py` to compare 36 independent rational residue calculations at new wave numbers with the Laplace-transformed six fluid equations. This is a kinetic calculation, not an empirical fit or observational validation.

## Nonlinear comparison

- [Jones and Morrison, Closures of the Vlasov–Poisson System](https://www.sherwoodtheory.org/sherwood04/program/1E29.pdf), conference abstract describing source-free consistency constraints on parametric reconstructions. This abstract does not specify a classification theorem.
- [Burby, Variable-moment fluid closures with Hamiltonian structure](https://www.nature.com/articles/s41598-023-45416-5), including exact reductions with singular velocity distributions and the waterbag moment inversion method.
- [Gibbons and Tsarev, Reductions of the Benney Equations](https://www.ma.ic.ac.uk/~jgibbons/PAPER2.PDF), related hydrodynamic reductions where the field is linked to spatial gradients. Independent control of the force and the gradients is important here.

The waterbag evolution and moment inversion are established methods. The additional argument starts from an observable-only prediction requirement with restart and shows, by a switch of controls and Fourier uniqueness, why the full local lift must remain invariant. Tangency then classifies regular ordinary-density charts. The search did not locate this same controlled observability statement. No priority is claimed for the waterbag ansatz itself.
