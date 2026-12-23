# Three orientation harmonics exclude every planar classical free-flight ensemble

Witnessing free rotational interference without a fitted classical angular-speed law.

I derive a sharp three-time inequality on two orientation harmonics for a classical planar axis. A head-tail symmetric five-mode quantum rotor exceeds it by .88, even though each time uses an independent destructive readout. The experiment and control of out-of-plane motion remain open.

## A sharp free-flight inequality

Use a planar unoriented axis angle $\theta$ modulo $\pi$. In independent, identically prepared runs measure $A=\langle\cos2\theta(0)\rangle$, $B=\langle\cos2\theta(2h)\rangle$, and $C=\langle\cos4\theta(h)\rangle$. No joint tracking is required. Under free uniform rotation the complex variables $z=e^{2i\theta(0)}$, $w=e^{2i\theta(2h)}$ satisfy $zw=e^{4i\theta(h)}$. Therefore

$$C+\tfrac12(A-B)^2\le1$$

by $E|z-\bar w|^2=2-2C$ and Jensen. This holds with arbitrary correlations between initial orientation and angular speed. At every prescribed difference $A-B\in[-2,2]$ it is attained by a deterministic path with real parts $(A-B)/2,-(A-B)/2$ and opposite imaginary parts. If the angular acceleration has magnitude bounded by $a$, the centered second difference in angle is at most $ah^2$ and the ceiling increases by at most $2ah^2$. This requires genuinely planar dynamics or a calibrated equivalent phase defect.

## Quantum test

For moment of inertia $I$ use modes $e^{2im\theta}/\sqrt\pi$ with integer $m$. Their phases are $e^{-2i\hbar m^2 t/I}$. At $T=\pi I/\hbar$ the state revives. Use $h=T/4$. At $2h$ the phases are $(-1)^m$, flipping the second harmonic. At $h$ every coherence between $m$ and $m+2$ has phase one, preserving the fourth harmonic. In particular for a uniform positive superposition on $L$ consecutive modes,

$$A=1-1/L,\quad B=-A,\quad C=1-2/L.$$

At $L=5$ the score is 1.88. The completely momentum-dephased state has zero score. This uses a higher harmonic in addition to ordinary mean alignment.

With symmetric additive angle blur of known transfers $r_2,r_4$, and coherence factors $v_2,v_4$ for the late and middle harmonics respectively, the expected raw score is $.6 r_4 v_4+.32 r_2^2(1+v_2)^2$. For the classical comparison use corrected means with simultaneous error intervals, or apply the same blur model to the null. For simultaneous additive errors $\epsilon$ on each corrected mean use $C-\epsilon+\tfrac12[|A-B|-2\epsilon]_+^2$ as a conservative score. Even $\epsilon=.1$ leaves 1.48 in the ideal example. Rotation about a second uncontrolled axis is outside the free planar null.

## Sources

[Physics Commons PC-6626](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6626) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/331.json)

Background abstract — Quantum rotations of nanoparticles (https://arxiv.org/abs/2102.00992)
