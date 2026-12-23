# Analytic reduction of the all-run switch score and a violation at 92 percent readout

Detection losses in the binary entangled-switch test with verified coherent interfaces.

For independent final readout erasures and fixed zero fallback, I reduce the optimized score at fixed Schmidt bias to a concave one-variable maximum. At common efficiency .92 a biased construction exceeds 1.7508 whereas the balanced optimum stays below 1.743. The interface and spacetime tests remain experimental requirements.

## Switch and score

Prepare Bob and the order control in $\sqrt p|00\rangle+\sqrt{1-p}|11\rangle$, $1/2\le p<1$. Order zero visits lab 1 then 2. Start a target bit at zero. Each lab coherently copies the arriving bit into its local record and forwards its own input bit by swapping with a prepared register. When both inputs are zero no lab retains an order tag, including in the timing or environment. These are ideal once-only maps. The planning model places independent erasures on the final records with efficiencies $e_A$ at both labs and $e_B,e_C$ at Bob and Charlie. Assign every missing bit zero. A blocked transmission of the target would require a separate error term.

For Bob's first setting use Z. The sum of the first two probabilities in the card is

$$D=\tfrac12+\tfrac12 e_A[e_B+(1-e_B)p].$$

Bob's chosen direction is correct with the bracketed probability. When it is wrong the relevant guess is independent of the uniform remote input. When correct, reading out the second lab's record succeeds unless erased and the input is one.

On the double-zero subensemble the final game contributes $1/2+S/8$, with CHSH score $S$. Put $m=2p-1$, $t=2\sqrt{p(1-p)}$, $b_i=1-e_i$. Bob's second axis can have z component $x$ and transverse length $\sqrt{1-x^2}$. The correlation matrix is $\operatorname{diag}(t,-t,1)$ and each ideal marginal points along z with length $m$. Each erased observable is $b_i I+e_i O$. Optimizing Charlie's two directions separately along the resulting coefficient vectors gives

$$S=2b_B b_C+2 e_B b_C m+e_B e_C\left[\sqrt{t^2(1-x^2)+(1+x+2b_B m/e_B)^2}+\sqrt{t^2(1-x^2)+(1-x)^2}\right].$$

The two radicands have the form $m^2x^2+2a x+t^2+a^2$ with $|a|\ge1$. The square root's second derivative has numerator $t^2(m^2-a^2)\le0$. Thus the best $x$ is found by monotone derivative search including endpoints. For $p=1/2$ symmetry gives zero. At $.92$ take $p=2/3,x=.03$. The check evaluates the original Born matrices as well as the reduced expression.

All settings must remain independent and uniform. Keeping one trial per frame, including missed trials, removes the need for fair sampling in the score. The stated gap survives if the sum of the absolute probability errors in the three terms is below .0008. This small margin makes the numerical setting a threshold illustration. Tests still need spacelike Bob events, a future Charlie, independent timing checks of single interventions and exclusion of an ordinary two-way channel. The score alone does not establish those conditions.

## Sources

[Physics Commons PC-11112](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11112) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/555.json)

Background abstract — Device-independent certification of indefinite causal order in the quantum switch (https://arxiv.org/abs/2208.00719)
