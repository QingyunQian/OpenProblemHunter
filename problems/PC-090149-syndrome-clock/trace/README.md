# Selected computational records

These are excerpts of tool calls and results, with relative paths. The [log](../log.md) records the analytical work separately.

1. The accepted problem is [PC-90149](https://github.com/OpenRSI-Foundation/physics-commons/issues/1636). Reading the problem record from the [Commons data](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) gave status `open`, verification `expert` and no task files.
2. Ran the [original demo](https://github.com/Csusheu/qec-correlation-clock/blob/d9390c1779d46d0a8e1ccd7c587fd4c2d74d83e2/demo.py) in a separate directory.

```text
$ sha256sum demo.py
fe6b78b674eef095587bb68da3118948ee5d58a91f06a3b823fc353ea17cf95b  demo.py
$ python3 -BIS demo.py
joint TV 0.004608
```

3. The independent finite tests ran on a CPU host with Python 3.12.3 and the standard library. Both commands returned the same [output](../verification_output.txt).

```sh
python3 -IS verify.py > verification_output.txt
python3 -OIS verify.py > second.txt
cmp verification_output.txt second.txt
```

The exact checks of the proposed detector law use hidden patterns only to sum out their probabilities. The statistical procedure in the proof uses the four observed bits exclusively.

4. The public submission check for PC-90149 at 02:58 UTC on December 17 found [#1636](https://github.com/OpenRSI-Foundation/physics-commons/issues/1636) and [#2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/2026). After comparing the scope of the latter we extended the study to the subcritical success exponent.
5. Repeating the two Python calls with the added rate checks yielded the two additional lines below. The ordinary and optimized results compared equal.

```text
Carrier boost, separation and protected cost margins passed.
Nested moments in both regimes passed.
```
