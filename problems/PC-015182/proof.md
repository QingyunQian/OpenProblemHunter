# Photon counting projects the anomalous current along a different axis

I use the leading light–matter coupling order of the [PHD calculation](https://arxiv.org/abs/2512.14174), retaining **all emitter-number powers at that order**. The atomic and eight-site results below are new integrations at integer harmonics. They test the pattern across the resonances, without claiming a pointwise reproduction of the paper's peak-selected samples.

## Finite-copy identity

Strip common photon coupling and mode phase factors, which cancel out of the count ratio. Let $p$ be the final unit vector of one driven emitter and $Y_1,Y_2$ its one- and two-current insertion vectors. With $U$ the unitary driven propagator, $p(t)=U(t,0)p(0)$, define them by
$$
Y_1(t)=\int_0^t U(t,s)e^{i\omega s}j(s)p(s)\,ds,\quad
Y_2(t)=2\int_0^t U(t,s)e^{i\omega s}j(s)Y_1(s)\,ds.
$$
The factor two orders the two insertions. Use the linear current coupling of the perturbative photon formula; no independent two-photon contact vertex is added. Write
$$
Y_1=\mu p+\chi,\quad Y_2=(\mu^2+b)p+2\mu\chi+w,\quad
\chi,w\perp p,\quad I=|\mu|^2,\quad v=\|\chi\|^2 .
$$
Here $v$ is the positive normal connected two-time integral, and $b$ is the ordered anomalous connected integral. In Heisenberg notation, with $j$ centered for the correlators,
$$
v=\int dt\,ds\,e^{i\omega(s-t)}\langle\Delta j(t)\Delta j(s)\rangle,\quad
b=2\int_{s<t}dt\,ds\,e^{i\omega(s+t)}\langle\Delta j(t)\Delta j(s)\rangle .
$$
The ordered product matters even for a pure initial state.

For $N$ independent identical emitters with common optical phase, orthogonalize by the subset of final emitters perpendicular to $p$. The intensity is $D=N^2 I+Nv$. The second factorial moment is
$$
|N^2\mu^2+Nb|^2+N\|2N\mu\chi+w\|^2+2N(N-1)v^2 .
$$
The last term comes from $2\chi_i\chi_j$ for each unordered distinct pair, the middle from one disturbed emitter and the first from the undisturbed sector. Thus with $P=\Re(\mu^{*2}b)/I$,
$$
g^{(2)}-1={2N^3I(v+P)+N^2(|b|^2+4\Re[\mu^*\langle\chi,w\rangle]+v^2)+N(\|w\|^2-2v^2)\over (N^2I+Nv)^2}.
$$
At a dark harmonic use the unexpanded formula if $D>0$. Two-time data are generally insufficient at finite $N$: the overlap with $w$ and its norm require third and fourth order information. The leading bright term is $2(v+P)/(NI)$. A small $v/(NI)$ alone need not control the remainder if $|b|/(NI)$ is appreciable.

In the same conventions the minimum quadrature excess, up to a common positive coupling factor, is $N(v-|b|)$. Photon counting projects $b$ onto the phase of $\mu^2$ rather than optimizing the quadrature, and divides by $I$. Consequently a large $|b|$ may increase squeezing without any corresponding increase in the measured count anomaly. The two effects can be separated numerically.

## Calculations

The program `verify.py` implements both recurrences, independently evaluates the orthogonal sum and expanded formula, and prints the lower-order remainder. Atomic units are used for the atom. The vector potential is a sine-squared envelope times a cosine carrier. For the atom take the reported soft core 0.816, field 0.053, carrier 0.057 and 20 cycles. Use $j=k+A$ and midpoint kinetic propagation between potential half steps. In the kinetic step $j$ commutes with the Hamiltonian. With $z=j\int_{\rm step} e^{i\omega s}ds$ the two triangular updates are $Y_2\gets Y_2+2zY_1+z^2p$ and $Y_1\gets Y_1+zp$. The common scalar vector-potential contribution integrates to zero at the listed harmonics in the continuous pulse. Prepare the ground state by imaginary time. The coarse FFT grid has 6144 points with spacing 0.4 and 16500 steps. The finer grid has 10240 points with spacing 0.32 and 30000 steps. Both are periodic. In particular they are **not** the original masked 6000-unit box.

For the periodic spinful half-filled eight-site ring use hopping units, $U=12,V=4$, Peierls phase $2\sin^2(\pi t/T)\cos(t/2)$, $T=40\pi$. These use the exact field convention $F_0=t_0/a$, not the rounded decimal. The current is the phase derivative of the hopping Hamiltonian, with a constant conversion factor omitted. Construct all 4900 four-up/four-down configurations and the fermionic seam signs. Diagonalize the ground state, obtain its translation eigenvalue $-1$, and project onto the corresponding 618-dimensional subspace. Check intertwining of the full hopping with the projected operator. Integrate the coupled Schrödinger recurrences by RK4 with 18000 and 32000 steps. The two systems are separately normalized. Cross-system absolute magnitudes below have no common units.

## Decomposition on the refined grids

|emitter and order|$I$|$v-\lvert b\rvert$|$P/\lvert b\rvert$|$v+P$|$g^{(2)}-1$|bright term|
|---|---|---|---|---|---|---|
|atom 5|0.000555|−1.97|0.762|2.95|0.106|0.106|
|atom 7|0.000388|−5.07|−0.919|−4.61|−0.209|−0.238|
|atom 9|0.001084|−13.56|0.863|12.62|0.247|0.233|
|atom 11|0.000209|−3.58|0.621|2.88|0.301|0.276|
|atom 13|0.000503|−0.80|−0.210|0.096|0.004|0.004|
|ring 11|0.137|−2.81|−0.707|−1.856|−0.0264|−0.0271|
|ring 13|0.891|−10.41|0.816|8.94|0.0202|0.0201|
|ring 15|1.180|−19.74|−0.947|−18.66|−0.0313|−0.0316|
|ring 17|0.411|−7.43|0.998|8.07|0.0396|0.0393|
|ring 19|0.00581|−6.75|0.690|4.86|2.945|1.675|
|ring 21|0.181|−1.99|0.990|2.25|0.0250|0.0249|
|ring 23|0.113|−1.17|0.432|0.695|0.0124|0.0123|

Atomic $N=10^5$, ring $N=10^3$. The atomic ninth harmonic has a substantially larger projected numerator than the eleventh, but also over five times the coherent intensity, inverting the count ordering. The projection changes sign between seven and nine although both are squeezed. On the ring, 13, 15 and 17 have projection signs $+,-,+$. The largest squeezing factor in this group is at 15. Its count magnitude falls below that of 17 because the coherent intensity is almost three times larger. At 19 the coherent line is weak and the full correction is large. It would be misleading to treat this as a peak-picked bright line or to extrapolate the leading expression there.

The ring count excess at 15 changes from $-0.031283$ to $-0.031288$ under refinement. For the atom at 9 it changes from $0.271$ to $0.247$, and at 11 from $0.322$ to $0.301$. The near cancellation at 13 is particularly sensitive. Thus the ordering and sign tests are more reliable than the atomic decimals. Extracting exactly the published frequency samples and repeating with their propagation boundary and windows would be needed for a point-by-point reproduction. The identity itself holds at all frequencies within the current-insertion approximation.

Use `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` to reproduce the checks. See [the complete sampled output](trace/check.txt).
