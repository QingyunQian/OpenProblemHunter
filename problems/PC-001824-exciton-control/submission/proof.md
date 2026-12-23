# Sharp unread-intervention bound under site-conditional control mismatch

How to calibrate a two-time site-occupation witness when the control can hide cancelling disturbances.

Using only two control marginals per site and a two-sided preparation density-ratio bound, I obtain the exact largest classical shift of the later binary record. The bound accounts for hidden opposite disturbances and allows measured detection errors. It needs actual calibrated pigment data.

## Model

Randomize whether to apply an unread intermediate dephasing operation and always record later occupation of a fixed group of sites. Include the empty state in the initial site list when needed. For definite initial site $s$ calibrate the later binary report with intervention (probability $u_s$) and without ($v_s$). Incorporate readout noise in those probabilities. Assume that within each site the hidden preparation law of target runs has density $w$ relative to the calibration law with $l\le w\le h$, $0\le l<1<h$. Use a common conditional response model for both ensembles. Fresh instrument randomness can be included in the hidden variable without changing its density ratio. This is a sensitivity model. Agreement of the two controls cannot itself certify a density-ratio bound, particularly for hidden vibrational states.

For a single site drop subscripts and set

$$d=u-v,\quad a=\min(u,1-v),\quad b=a-d,\quad r=(1-l)/(h-l).$$

The sharp upper shift of the target report is

$$B(u,v)=l d+(h-l)\{\min(r,a)-[r+b-1]_+\}.$$

The lower shift is $-B(v,u)$. For known target weights $\pi_s$ average with these weights. A weight polytope can be optimized by a linear program.

## Proof

Couple the two potential reports arbitrarily. Their difference $D$ takes values $1,0,-1$. If the positive mass is $z$, negative mass is $z-d$, and $\max(0,d)\le z\le a$. The ratio can be written $w=l+(h-l)f$ with $0\le f\le1$ and $Ef=r$. Maximize $E fD$ by filling the positive set first and the negative set last. This gives $\min(r,z)-[r+z-d-1]_+$. The expression is nondecreasing in $z$ on the feasible interval since $z+(z-d)\le1$ prevents the negative term from increasing before the first saturates. Use $z=a$. The extreme coupling and filling rule construct the attaining model, using additional hidden subtypes if needed.

## Control application

For equal controls $.1$ and bounds $l=.8,h=1.2$, the allowed shift is .04. This remains true even though the measured control difference is zero. With interval data, maximize the displayed piecewise linear expression over the control rectangles, e.g. by introducing the four joint masses and four target masses with componentwise ratio inequalities. If target readout differs from controls by at most $\delta$ in each arm add $2\delta$. Use simultaneous uncertainty bounds including the target rates.

As a design comparison use a two-site equal superposition, unread complete site dephasing, and a final balanced recombination reporting the original bright port. Ideal target probabilities are one without intervention and one half with it. Site-localized calibrations yield one half in both arms. The same preparation-ratio bounds permit .2 classically, leaving .3 before errors. The comparison requires independent constraints on pulse action and hidden preparation mismatch in the actual complex.

## Sources

[Physics Commons PC-1824](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1824) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/91.json)

Background abstract — Leggett-Garg Inequalities (https://arxiv.org/abs/1304.5133)
