# PC-9206 · Unrestricted squashing of a Haar tensor by an operator norm criterion on its support

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Equality of squashed entanglement and half the mutual information in semiclassical holographic states](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9206)

**Partial result**. The random tensor test suggested on the problem card, with one Haar vertex, two observed boundary legs of dimension $`d`$, and a complementary leg of dimension $`r\le d`$. The infimum allows arbitrary quantum extensions. This does not prove the assertion for smooth gravitational duals.

With probability tending to one, $`2E_{\rm sq}=I(A:B)+O(\log\log d)=2\log d-\log r+O(\log\log d)`$. A deterministic sufficient condition involves just one centered marginal channel on the support. The error is independent of both purifying dimensions, even for highly nonuniform Schmidt spectra.

This is a single-vertex random tensor result. Entropies are in bits. The channel condition is sufficient and would require a separate argument for a physical CFT.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
