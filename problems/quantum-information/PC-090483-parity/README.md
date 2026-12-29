# PC-90483 · A necessary local condition at the hashing transition

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** At a full-support positive-hashing law where no finite stabilizer beats hashing, a reliable family attaining hashing cannot contain a linear packing of disjoint bounded regions with $q\ge B$. Here $q$ is the squared posterior sign mean averaged over an invariant observation and $B$ is the affinity of the local syndrome law against a specified translate. This holds in particular at the unknown depolarizing transition. A stronger statement bounds the loss from the supremal normalized finite stabilizer gain at any full-support Pauli law.

* [Proof and definitions](proof.md). Restrict one parity across copies per disjoint test. The improvements add and the construction preserves bounded locality for fixed replication. Even equality in the local comparison gives a strict improvement.
* [Examples and certificates](examples.md). A 27-site comparison at total depolarizing error $0.16556$ uses coarsened records. A 39-site GHZ state at $0.186693$ gives a separation with full records. An independent bit and phase example gives a gain above the original three-site blocks exceeding $0.000011$ bits per physical qubit.
* [Log](log.md) and [selected records](trace/README.md).

This is a restriction on possible attaining sequences. It does not change the known interval for the depolarizing transition, prove that every family violates the test or classify additional general Pauli laws.

## Reproduce

Use Python 3.10 or newer, with assertions enabled. There are no package dependencies.

    python3 -IB -Werror parity_check.py
    python3 -IB -Werror small.py

Compare [rational certificates](parity_check.txt) and [small-block enumeration](small.txt). The first program uses rational enclosures throughout. The second is a floating-point diagnostic with tolerance $10^{-10}$ on the entropy identity and bounds. It directly enumerates all errors on two copies of each small block, with two full-support noise laws. Neither program formally verifies the theorem.
