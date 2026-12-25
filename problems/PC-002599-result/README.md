# PC-2599 · A network lower bound and a transfer-length cancellation for the tiny graphite threshold voltage

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of the small Josephson-like current–resistance product reported in cleaved pyrolytic graphite](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2599)

**Partial result**. An exclusion result and a quantitative device interpretation. The same voltage scale admits shunting and ordinary threshold explanations under explicit tests. No identification of a condensate in the specimen.

For any unfrustrated sinusoidal junction graph the two-terminal critical voltage product is at least the smallest local junction product times the spanning Josephson fraction of normal conductance. The reported scale would require a fraction below 2.3 parts per million for a 50 meV tunnel gap if measured two-terminal. Conversely the measured transfer geometry can hide voltage division, and remote attenuation cancels out of the product under specified conditions.

The theorem applies to a stable static branch with no frustration or premature switching. Four-contact transfer resistance is not subject to a two-terminal bound without a geometric factor. Gaps from other graphite samples are conditional comparisons only.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
