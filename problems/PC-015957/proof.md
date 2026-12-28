# Translated frequency masks for same-photon feed-forward between time and frequency qudits

The first output label chooses the second basis coherently before detection, as in the earlier qubit schemes. The qudit-specific step is to compensate the byproduct X⁻ᵐ by changing the frequency mask to X⁻ᵐ E Xᵐ. This requires d cyclic translations, with no physical shift beyond the edge of the finite frequency register. A live output still needs a delayed correction or a tracked frame.

[Vallone et al., PRL 100, 160502](https://arxiv.org/pdf/0712.1889) set a qubit basis using another degree of freedom of the same photon. [Lib and Bromberg, Nature Photonics (2024), Supplement §4](https://arxiv.org/html/2309.10464v2) give a general same-photon implementation for qubit feed-forward. Both precede this application. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9448#issuecomment-8109160435).

I give a measurement pattern, its mode transformations, a reference-assisted verification and an error budget. The demonstration is analytic on the encoded modes. No laboratory count data are claimed.

## Registers and conventions

Write $\omega=e^{2\pi i/d}$, $F_{ba}=\omega^{ba}/\sqrt d$, $X|a\rangle=|a+1\rangle$, $Z|a\rangle=\omega^a|a\rangle$, and use modular indices. The graph edge multiplies $|j,k\rangle$ by $\omega^{jk}$. Use the path $R,T,B,O$, with the internal time $T$ and frequency $B$ on one photon. $R,O$ are the time and frequency of its partner. Equal-label convention for each correlated pair is achieved by relabeling an anticorrelation. Indeed the correlated resource
\[
 d^{-1}\sum_{j,k}\omega^{jk}|j,j,k,k\rangle_{R,T,B,O}
\]
becomes the four-site path by applying $F$ at the outer two sites. The extra Fourier gates can be part of the outer analyzer.

Consider first an arbitrary input at $T$ and two plus-state successors $B,O$ with both graph edges in place. At $T$ apply $FD$ and record the computational output $m$, for a diagonal phase mask $D$. Had the last edge been deferred, the state arriving at $B$ would be
\[
 d^{-1/2}X^{-m} FD|\psi\rangle .
\]
This follows by summing the graph coefficients $\omega^{jk+mj}D_{jj}\psi_j/d$. The $B,O$ edge commutes with the entire $T$ operation, so it can be included after this step in the calculation.

## An adaptive operation with no intermediate detection

Choose a second diagonal gate $E$. In the coherent output port $m$ apply
\[
 E_m=X^{-m} E X^m,\qquad (E_m)_{kk}=E_{k+m,k+m}.
\]
Then analyze $B$ with $F$ and detect the two labels together as $(m,n)$. The unnormalized map to $O$ is
\[
 K_{mn}=d^{-1} X^{-n} F E_m X^{-m}FD
       =d^{-1} X^{-n} Z^{-m} F E F D .
\]
Hence every one of the $d^2$ outcomes has probability $1/d^2$ for every input, including an input entangled with an arbitrary reference. A Pauli frame $Z^m X^n$ on $O$ corrects every branch. For a live output this can be applied after the two-label readout using a delay on the partner. For terminal generalized Pauli measurements even that wait is unnecessary: for $X^a Z^b$ the conjugation by the correction obeys
$(Z^m X^n)^\dagger X^a Z^b (Z^m X^n)=\omega^{bn-am} X^a Z^b$.
Relabel the measured eigenvalue by that factor. This last relabeling handles only the residual Paulis. The setting-dependent gate $E_m$ is actually applied **before** the destructive event.

The physical measurement on the first photon is one unitary followed by one joint mode readout,
\[
 (I\otimes F)\left(\sum_m |m\rangle\langle m|\otimes E_m\right)(FD\otimes I).
\]
Its action on arbitrary two-register inputs agrees with sequential measurement because the remaining controlled operations never mix the recorded $m$ ports. It therefore also works on the path above. There the input at $T$ is half of the normalized maximally entangled state $(I\otimes F)|\Phi_d\rangle_{R,T}$. The corrected state on $R,O$ is the Choi vector of $F E F D F$. Both of these outer registers can be measured on the partner photon. In particular the pattern tests an entire quantum map without preparing an unknown qudit by postselection.

## A qutrit check falsifying a fixed second setting

For $d=3$ take $D=I$, $E=\mathrm{diag}(1,1,-1)$. The three masks have negative entries in columns $2,1,0$ in order. Omitting the control and keeping the advertised frame changes the middle gate to $X^m E X^{-m}$. For each nonzero $m$ its normalized trace overlap with $E$ is $-1/3$, so the Choi fidelity is $1/9$ independently of $n$. The diagonal ratio has two minus signs and one plus sign. It is not a qutrit Pauli up to phase. Conjugation by $F$ preserves Paulis, so no alternative residual Pauli correction can implement this gate without the adaptive change. Averaging all nine outcomes with the advertised frame gives fidelity $11/27$ for the omitted-control experiment and one for the controlled circuit.

## Optical compilation

1. Synchronize a lossless time-to-port switch with the pulse train and equalize delays. Put the phases of $D$ on these paths and use a $d$-port Fourier interferometer common to all frequencies. Compensate known delay phases for each path and frequency. Its output paths are the $m$ register. Nothing is measured here.
2. In each output path a static line-by-line phase mask applies $E_{k+m,k+m}$. This is a table of $d$ circular translations of a single mask. No real-time detector, routing decision based on a click, or conditional photon source is involved.
3. Demultiplex the frequency modes, translate them coherently to a common carrier on distinct paths, and interfere on a Fourier multiport for each $m$. The $d^2$ output modes encode both results. For an ideal equal-spacing frequency register the translations are single-mode frequency conversions on already demultiplexed paths. A closed finite-bin shift by an unbounded frequency translation without wraparound is unnecessary. Ancillary paths that are mixed must have no unobserved timing, spectral or polarization labels.

This requires parallel hardware for the conditional masks and final analyzers. The two logical measurements use one photon detection and one optical pass with no active feed-forward latency between them. It saves adaptive rounds and incurs no probability penalty from choosing favorable outcomes. There is no hardware-independent assertion of a clock-rate advantage once routing loss or source brightness is included.

## Certification and tolerances

For each outcome group, verify the corrected Choi state by undoing the known target on the output mode, then measuring $Z\otimes Z^{-1}$ and $X\otimes X$ on the reference-output pair in separate trials. Their commuting eigenvalue-one projectors have joint range exactly $|\Phi_d\rangle$ for composite as well as prime $d$. Thus Choi fidelity is at least one minus the sum of the two failure probabilities. For the non-Pauli inverse target in this diagnostic one can use a delayed partner or full tomography and evaluate the Pauli frame in the reconstructed data. Also test the uniform outcome frequencies to detect selective loss. The analytic ideal failure probabilities vanish.

For isometric logical stages whose operator norm deviations, including leakage, sum to $\delta$, telescoping the stages gives output vector error at most $\delta$ even on a reference. Model a detection by a coherent record before tracing. The average corrected Choi fidelity counting flagged loss as failure is at least $1-\delta^2$ for a perfect input and calibrated downstream checks. This follows by projecting the error onto the complement of the ideal acceptance subspace. An input trace distance $\eta$ subtracts at most a further $\eta$. An average bound alone cannot certify the weakest branch, which is why the suggested diagnostic retains all outcome labels.
