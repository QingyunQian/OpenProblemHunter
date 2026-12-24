# PC-3517 · A necessary horizontal band for signed inertial heat transport on faster steady branches

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can exact no-slip convection states transport heat faster than the one-third power law?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3517)

**Partial result**. Necessary horizontal localization of the signed inertial contribution at each plate for a faster-than-one-third steady branch.

If $N=Nu\ge cR^{1/3+\epsilon}$ with $R=Ra$, a positive fixed fraction of the near-wall heat flux must come from the inertial Stokes response between horizontal frequencies $c^\prime N^2/\sqrt R$ and $CR^{1/4}\sqrt N$. The unsigned wall dissipation estimate is auxiliary.

This gives an obstruction and diagnostic for faster steady branches. It neither constructs such a branch nor excludes concentration in the indicated strips.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

## Scope of the revision

The proof records the precise scope and prior work.

[Details and comparison](proof.md). Revision assisted by OpenAI Codex (GPT-6).

## Baseline valid for every steady solution

For $N\ge2$ let $h=2/N$ and $E=\int_0^h D(z)\,dz$. Integrating the flux identity gives $\int_0^h\langle wT\rangle dz\ge Nh-1=1$. No slip and Cauchy–Schwarz give $\langle w^2\rangle(z)\le zE$, hence

$$1\le\int_0^h\sqrt{zE}\,dz=\tfrac23 h^{3/2}\sqrt E,\qquad E\ge9N^3/32.$$

Reflection gives the other plate. The restriction $N\ge2$ simply keeps the strip inside the cell. This elementary bound already uses a thinner strip in the large-flux regime (it also implies $N=O(\sqrt R)$ by total dissipation). At fixed Prandtl number the later strip estimate alone therefore provides no new localization. The substantive condition is the **sign and horizontal frequency band of the inertial contribution**, which does not follow from this unsigned integral.
