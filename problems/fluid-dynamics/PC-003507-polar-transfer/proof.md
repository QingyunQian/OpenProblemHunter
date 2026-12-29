# Downscale polar elastic transfer peaks at integer-pair creation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Model and energy accounting

The problem permits different constitutive parameters. Here is a sign measurement for a specified defect-turbulent state, together with a budget usable in other states. Let \(A_{ij}=\partial_j u_i,\ E=(A+A^T)/2,\ \Omega=(A-A^T)/2\), and use averages per unit area. With \(q_{i\alpha}=\partial_i p_\alpha\),

\[
 {\cal F}=\left\langle {a\over4}(1-|p|^2)^2+{K\over2}|q|^2\right\rangle,
 \qquad h=a(1-|p|^2)p+K\Delta p,\qquad
 p_t=T+\Gamma h,\quad T=-u\cdot\nabla p+(\Omega+\lambda E)p .
\]

Use incompressible Stokes balance \(0=-\nabla P+\eta\Delta u+\nabla\cdot(\sigma^e+\sigma^a)\), divergence on the second index, with

\[
 \sigma^a=-\zeta(pp^T-|p|^2 I/2),\qquad
 \sigma^e=-Kqq^T+(ph^T-hp^T)/2-\lambda(ph^T+hp^T)/2.
\]

The distortion stress is retained for exact work balance. Isotropic terms can be absorbed into pressure. Integration by parts gives
\(\langle\sigma^e:A\rangle=-\langle h\cdot T\rangle\).
In particular the local potential contributes a periodic divergence to the advection integral. The full balance is

\[
 \dot{\cal F}=\zeta\langle p\cdot E p\rangle-2\eta\langle E:E\rangle-\Gamma\langle |h|^2\rangle .
\]

At each nonzero wavevector \(k\), pressure drops out and
\[
 0=-\eta k^2|\widehat u|^2+
 \operatorname{Re}\left[\widehat u^*\cdot i(\widehat{\sigma^e}+\widehat{\sigma^a})k\right].
\]
This distinguishes external work and stress exchange. The active work acts through the velocity. Adding it again to the polarization equation would count it twice.

## A conservative transfer of gradient energy

Define the skew transport on a two-index field \(r\) and its complementary stretching terms by

\[
 {\cal A}r=-u\cdot\nabla r+\Omega r+r\Omega^T,\quad
 B=-E q+\lambda q E^T+C,\quad C_{i\alpha}=[(\partial_i\Omega+\lambda\partial_i E)p]_\alpha.
\]

Differentiating the polarization equation gives \(q_t={\cal A}q+B+\Gamma\nabla h\). The rotation on the derivative index comes from \(-A^Tq\). With Fourier coefficients normalized by area, the requested mode energy and rate are
\[
 e_k=K|\widehat q_k|^2/2,\quad
 \dot e_k=K\operatorname{Re}\left[
 \widehat q_k^*:(\widehat{{\cal A}q}_k+\widehat B_k+\Gamma\widehat{\nabla h}_k)\right].
\]

Each term is evaluated separately. The first sums to zero by incompressibility and antisymmetry on each index. The second exchanges energy with flow, the last is molecular relaxation including possible conversion from local potential energy. Only the complete free energy has negative semidefinite molecular dissipation. Since \({\cal A}\) is skew for frozen flow, the real transfer between any two orthogonal spectral bands is antisymmetric. This choice includes the two rigid rotations among conservative terms. Below we also report advection on its own.

Take Gaussian multiplier \(G_\ell(k)=\exp(-\ell^2 k^2/2)\), writing bars for filtering. Define the local flux with ordinary transport of the resolved gradient removed,

\[
 \Pi_\ell(x)=K\bar q:({\cal A}\bar q-\overline{{\cal A}q}),\quad
 \langle\Pi_\ell\rangle=-K\sum_k G_\ell(k)^2\operatorname{Re}
         [\widehat q_k^*:\widehat{{\cal A}q}_k].
\]

In particular uniform translation and uniform rotations cancel. The spatial average is the export from the weighted low modes into the complementary high modes. Equivalently it is a positive weighted average of sharp cumulative fluxes by integration against \(-dG_\ell^2\). Locally this choice has a continuity equation with advective current \(u K|\bar q|^2/2\) and right hand side \(-\Pi_\ell+K\bar q:(\bar B+\Gamma\nabla\bar h)\). Local divergences could change a different localization convention. Here the commutator specifies it completely.

## Numerical test

Take \(a=K=\Gamma=\eta=1,\ \lambda=0.4,\ \zeta=8\), zero mean velocity and side 32. Four independent initializations use mean polarity \((0.8,0)\) plus independent normal components of width 0.25, spectrally projected. The code solves Stokes exactly on each retained mode and evolves polarization with integrating-factor Adams–Bashforth of order two for diffusion, with a first-order startup. A strict disk of integer radius \(n/4\) de-aliases the cubic term and all products of retained fields. The molecular field is projected before stress multiplication. Primary resolution is \(96^2\), step 0.005, seeds 101–104, ending at 130. A separate \(128^2\) run uses half step, seed 105 and ends at 110. Save every 0.1. Allow two adjacent snapshots either side and measure from time 30. This gives 999 primary frames per run and 799 refined frames.

The independent double-precision analysis reconstructs flow from each saved polarization. At finite cutoff the exchange identity acquires a small residual
\(\epsilon=W_{\rm active}-D_{\rm visc}+\langle h\cdot T\rangle
=-\langle P[a(1-|p|^2)p]\cdot (u\cdot\nabla p)\rangle\)
for spectral projection \(P\). This term is computed separately and checked to \(10^{-10}\), as are skew conservation and the decomposition of filtered flow work. Maximum \(|\epsilon|\) falls from \(5.92\,10^{-5}\) to \(2.42\,10^{-6}\) on refinement. Pooled work, viscous and molecular dissipation are 1.85684, 1.66300 and 0.19382. Total energy drift from endpoints is \(3.1\,10^{-5}\) per time, versus the sampled budget \(2.9\,10^{-5}\). The following transfer rates use averages over primary frames.

| Filter width | Advection export | Rotation export | Exchange input | Molecular change |
|---:|---:|---:|---:|---:|
| 0.65 | 0.01162 | 0.01252 | 0.12804 | −0.10395 |
| 1.20 | 0.01061 | 0.01046 | 0.04706 | −0.02602 |

For a localized test, detect winding on each plaquette by signed crossings of the positive real axis by its polygon in polarization space. Counts of opposite charges must agree. Match equal signs across successive frames by maximum cardinality and then minimum total periodic distance, allowing displacements up to one. On the first visible frame, an unmatched core must persist for two more links. Match these new opposite signs within two length units, using the same assignment rule. Centre each disk at the periodic pair midpoint. Reverse time for deaths. Continuing single cores have links to both adjacent frames and are the comparison population. This defines *resolved* events. Very short-lived pairs or rapid displacements can be missed or misclassified.

| Disk radius | Filter width | Birth (1,146 pairs) | Death (1,132 pairs) | Continuing (53,405 core frames) |
|---:|---:|---:|---:|---:|
| 1 | 0.65 | 0.07559 | 0.01684 | 0.03345 |
| 1 | 1.20 | 0.05882 | 0.01563 | 0.03061 |
| 2 | 0.65 | 0.04553 | 0.01613 | 0.02346 |
| 2 | 1.20 | 0.04054 | 0.01472 | 0.02288 |

The averages weight instances equally. With unit disk and width 0.65, taking **runs** as independent units gives birth minus continuing \(+0.04209\) with standard error 0.00100, and death minus continuing \(-0.01679\) with standard error 0.00085. Both signs hold in all twenty consecutive within-run blocks. The refined values for birth, death and continuing are 0.06976, 0.01522 and 0.03251 across 255, 250 and 15,068 instances. The measured number of pairs changes from 7.31 to 10.15 per frame in that realization, so the event rate is less well controlled than the flux ordering.

## Interpretation

There is a directed transfer around integer-pair birth. For the unit disk at 0.65 the birth export resolves into 0.04663 by advection of the gradient pattern and 0.02896 by differential rotation. Continuing cores give 0.02596 and 0.00749. Thus relative to continuing cores, spatially varying rotations and advection both contribute appreciably to the excess. Transport creates finer spatial variation of the gradient by phase mixing and rotation of its two indices. Flow stretching supplies gradient energy and molecular relaxation removes it. A disappearing pair shows **weaker positive** export. Its negative excess is not an inverse flux.

This is an event-conditioned measurement of a signed conservative budget in a defect-turbulent regime. It does not identify a universal sign from the winding alone, establish that the events cause the ambient flux, or infer a constant-flux inertial range. Overlapping event disks preclude simply adding their averages as independent contributions to the box budget.
