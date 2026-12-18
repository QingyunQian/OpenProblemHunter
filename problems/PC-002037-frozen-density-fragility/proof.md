# Which elastic information is missing from glass fragility plots?

Here is a conditional microscopic mechanism with a family prediction and null interventions. Assume classical vibrations in the fitted temperature range, well separated vibrational and structural times, and a glass frozen at the same fictive temperature as the liquid-side $T_g$ convention. All moduli below are unrelaxed on the scale of structural transitions but include fast cage adjustment. Use $k_B=1$.

## Two parts of a scattering signal

Write the small but nonzero wave-vector density amplitude as a frozen mean plus a longitudinal displacement contribution. Normalize the static structure factor per particle. For classical harmonic displacements about each minimum, equipartition in a volume $V$ gives $\langle|q u_L|^2\rangle=T/(VM)$ with $M=K+4G/3$. Since $\delta\rho_q=-iN q u_L$, the inelastic weight is $\rho T/M$ for number density $\rho$. The frozen weight $S_f$ is the variance of the mean amplitude divided by $N$. The two add by conditional centering. Therefore
$$f_0(T)=[1+\rho T/(M S_f)]^{-1},\qquad \alpha=\rho T_g/(M S_f).$$
Take the acoustic modes as resolved before extrapolating to zero momentum. Zero-point motion, partial density probes, unresolved relaxations and anharmonicity change the separation. Measure $S_f$ absolutely or from the frozen configurations, not from a fitted fragility.

## A transition-state realization

Each large mesoscopic cage contains many parallel elastic motifs. A motif has a stiff ground conformation and a more compliant excited conformation of cost $E$ and entropy difference $\log d$. For shear $\gamma$ its quadratic energy density is $G_0(1-\lambda n)\gamma^2/2$ with occupation $n=0,1$ and $0<\lambda<1$. Give the two conformations identical preferred shear and identical bulk coefficient $K_0$. No linear stress term occurs. Fast deformation holds occupations fixed. In the equilibrated liquid the parallel sum self-averages to
$$G(T)=G_0(1-\lambda p(T)),\qquad p=d e^{-E/T}/(1+d e^{-E/T}).$$
Here $E,d$ include basin entropy corrections. Assume equilibrium between attempts and a frozen motif composition during the swift crossing. For a local structural coordinate with two equivalent arrangements and a saddle requiring shear $\gamma_*$ in volume $v$, the stored elastic work is $A G(T)$, $A=v\gamma_*^2/2$. One exact coarse model imposes a shear profile zero at both minima and $\gamma_*$ at the saddle, with transition-state rate $\nu\exp[-A G(T)/T]$ in each direction. In the self-averaging limit fluctuations of the work vanish at fixed $A,T$ (equivalently use many spring contributions of weight $1/N$). The sign autocorrelation has lifetime $\tau=\tau_0\exp[A G(T)/T]$ with $\tau_0=1/(2\nu)$. Cooperative changes of $A$ are excluded in this realization.

Put $L=\log_{10}(\tau_g/\tau_0)$, $p_g=p(T_g)$, $x=E/T_g$ and $R=K_0/G(T_g)$. Direct differentiation gives
$$m/L=1+\lambda x p_g(1-p_g)/(1-\lambda p_g),\quad
R=(K_0/G_0)/(1-\lambda p_g),\quad
\alpha=\frac{\rho A}{L\ln 10\, S_f(R+4/3)}.$$
Thus barrier softening, not just stiffness, enters the slope. The last equation uses frozen moduli equal to the glass-transition unrelaxed ones and the same activation volume convention.

## A family with both positive correlations

Vary only $\lambda$ keeping $E,d,K_0,G_0,A,\nu$ fixed. Parameterize by $R$ and set $R_0=K_0/G_0$. Then $x=E L\ln10\,R/(A K_0)$ and
$$m/L=1+x(1-p_g)(R/R_0-1).$$
This is strictly increasing on the physical branch since $p_g$ decreases with $x$. At fixed $R$ check $0\le(1-R_0/R)/p_g<1$. The fitted scattering slope rises too provided
$$-d\log[S_f/(\rho A)]/d\log R>R/(R+4/3)$$
for fixed $L$. For instance a frozen random reference dilation field with independent longitudinal cells and variance proportional to $T_g/K_0$ gives $S_f=b\rho T_g/K_0$. This follows by freezing a Gaussian preferred volume strain mode with free energy $VK_0|e|^2/(2b)$ and $\delta\rho_q=-Ne$. Take that preferred strain fixed during vibrations, with no coupling to the shear gate. Then $\alpha=R/[b(R+4/3)]$ is increasing. The frozen variance is an independent test of the mechanism. The Poisson ratio $(3R-2)/(6R+2)$ is also increasing.

With the same shear gates but constant $S_f/\rho$, the $\alpha$ correlation reverses. Changing $E$ and compensating $d$ to keep $p_g$ fixed leaves both fast observables and $T_g$ fixed yet changes $m$. A broader breakdown test for the activated ansatz is to compare $m/L-1$ with $-T_g\,d\log G/dT$ on the equilibrated side. A varying activation volume adds $-T_g\,d\log A/dT$ with fixed prefactor. Changing the quench protocol can alter frozen scattering without changing equilibrium kinetics. These tests distinguish the proposed mechanism from a universal mapping of glass observables into fragility. The model gives sufficient and falsifiable family conditions, not a fit to any particular glass.
