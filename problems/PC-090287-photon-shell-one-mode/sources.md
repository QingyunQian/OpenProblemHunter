# Primary Sources Opened and Verified

Every source listed below was directly retrieved, opened, and inspected during this investigation. No citation, theorem, equation, or numerical benchmark was invented or quoted from memory.

1. **Physics Commons Problem PC-90287 (`OpenRSI-Foundation/physics-commons` Issue `#2742`)**
   - Title: *The one-mode radial instability conjecture for self-gravitating photon shells*
   - URL: `https://github.com/OpenRSI-Foundation/physics-commons/issues/2742`
   - Inspected: Complete issue specification, regularity hypotheses on $f(E,L)$, single-shell / single-bound-well conditions, positive inner product $\langle\cdot,\cdot\rangle$, master operator $H$, Morse index formulation $\operatorname{ind}(H)=1$, and context comments.

2. **Carsten Gundlach (2017)**
   - Title: *The Einstein–Vlasov system in spherical symmetry II: spherical perturbations of static solutions*
   - Publication: *Physical Review D* 96, 084008 (2017)
   - arXiv: `https://arxiv.org/abs/1708.07191` (LaTeX e-print source `staticvlasov_perturbations.tex`, read in full)
   - Inspected: Exact linearized spherical Einstein–Vlasov equations in area-radial coordinates, odd/even decomposition $(\psi,\phi)$, positive inner product $\langle\psi_1,\psi_2\rangle$, turning-point Dirichlet condition $\psi|_{r_\pm(Q)}=0$, master operator $H = A^\dagger A - c_4 P$, Hamiltonian/momentum constraint reconstruction, zero-mode identification, and Section IV.5 numerical benchmarks for $k = 1$ ($\alpha_c = 0.2968$, $\lambda_0 = -0.0446$, $\sigma = 1.41$) and $k = 1/2$ ($\alpha_c = 0.2874$, $\lambda_0 = -0.0445$, $\sigma = 1.36$) at $u_1/M^2 \to 27$.

3. **Carsten Gundlach (2016)**
   - Title: *The Einstein–Vlasov system in spherical symmetry: reduction of the equations of motion and classification of single-shell static solutions, in the limit of massless particles*
   - Publication: *Physical Review D* 94, 124046 (2016)
   - arXiv: `https://arxiv.org/abs/1610.08908` (LaTeX e-print source `staticvlasov.tex`, read in full)
   - Inspected: Reduction of massless static distributions $f(E,L) = k(Q,F)$ via the integrated profile $\bar{k}(Q) = \int_0^\infty k(Q,F) F^3\,dF$, dimensionless static ODE system in $(u, b)$ and $s = \ln(r/r_{1-})$, Ansatz 1/2/3 shell classification, thin-shell Buchdahl limit $\Gamma \to 8/9$, lip threshold $u_1/M^2 = 27$, and single-shell parameter space structure.

4. **Carsten Gundlach, David Hilditch, and José M. Martín-García (2025)**
   - Title: *Critical Phenomena in Gravitational Collapse*
   - arXiv: `https://arxiv.org/abs/2507.07636` (LaTeX e-print source `critphen_lrr_maintext.tex`, Section IV.3 inspected)
   - Inspected: Updated review of Type I critical collapse in the spherically symmetric massless Einstein–Vlasov model, static photon-shell critical solutions, and the open status of the one-mode radial instability conjecture.

5. **Arman Akbarian and Matthew W. Choptuik (2014)**
   - Title: *Critical collapse in the spherically-symmetric Einstein–Vlasov model*
   - Publication: *Physical Review D* 90, 104023 (2014)
   - arXiv: `https://arxiv.org/abs/1409.5176` (LaTeX e-print source `paper.tex`, inspected)
   - Inspected: Nonlinear dynamical evolution of massless Einstein–Vlasov initial data and explicitly constructed static shells (Section IV.B and Table II: $0.80 \lesssim \Gamma \lesssim 0.89$, $2.0 \lesssim Z_c \lesssim 2.4$, Type I lifetime scaling $\sigma = 1.43 \pm 0.07$ consistent with a single unstable radial mode).

6. **Håkan Andréasson (2008)**
   - Title: *Sharp bounds on $2m/r$ of general spherically symmetric static objects*
   - Publication: *Journal of Differential Equations* 245 (2008), 2243–2259
   - arXiv: `https://arxiv.org/abs/gr-qc/0702137` (LaTeX e-print source `sup2moverreanew.tex`, Theorem 1 and generalized TOV derivation inspected)
   - Inspected: Theorem 1 proving $\sup_{r>0} 2m(r)/r \le \frac{(1+2\Omega)^2 - 1}{(1+2\Omega)^2}$ for any admissible static spherically symmetric matter triplet $(\rho, p, p_T)$ obeying $\rho \ge 0$, $p \ge 0$, and $p + 2p_T \le \Omega\rho$; for massless Vlasov matter $p + 2p_T = \rho$ ($\Omega = 1$), yielding the sharp Buchdahl bound $\sup_{r>0} 2m(r)/r \le 8/9$ used in Theorem 4a ($r_\Gamma > \frac{9}{8}M$).
