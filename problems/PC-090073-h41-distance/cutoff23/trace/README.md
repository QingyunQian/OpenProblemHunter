# Selected command and output trace

The [chronological notes](../log.md) summarize the work with OpenAI Codex. The files here preserve selected computational tool calls and outputs. Private connection details, personal paths and unrelated work have been omitted. This is a redacted selection, not a complete native session export. Commands below use paths relative to the release and omit file transfers.

1. Compared [the original H41 arrays](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/examples/catalogue/paper/LS-H41-3X8.json) with the reconstruction using `python3 -IS ../spectrum/instance.py H41.json`. Last line of the output was `All matrices and the sector exchange match the pinned input.`
2. The weight-21 run used `builder21.py` and the first product-index solver. The two process logs are [even](21-even.txt) and [odd](21-odd.txt). The numerical results are in [records21.txt](../records21.txt).
3. The subsequent planning call `python3 -BS replan.py 200000000 22 23` produced [cumulative sizes](plans.txt). The files were renamed to `plan22.txt` and `plan23.txt`. The [even](22-even.txt) and [odd](22-odd.txt) cutoff-22 logs correspond to [records22.txt](../records22.txt).
4. For the last search, `sha256sum align.cpp plan23.txt columns.txt dispatch.py` on both machines returned the same output.

```text
bf834bdad210661305e511308b422be456e5377fa1ffbb65f8094d7315d7aaef  align.cpp
dbe84cd8f4e08f418b3535635d707a6b09ae9ffe6638bf1058c7e2e091b7765d  plan23.txt
0b23143e80f2086269988fcbf04b04ebdbca3cbab3a448a026fc7563d94ecc0f  columns.txt
d730f5fd6ba5813010142db292b5c52231256bd4710e52048526bb159ee1c55d  dispatch.py
```

5. The [original launcher](long.py) ran next to `dispatch.py` in the experiment directory with arguments 0 and 1 for [even](23-even.txt) and [odd](23-odd.txt) shard IDs. It relies on an adjacent directory from the preceding search and Linux memory statistics. For reproduction use the [packaged driver](../verify.py), which invokes the same task list directly. Each worker writes one result. The two calls to `python3 -BS collect.py 23 --subset` were combined by numeric sort on the first field to give [records23.txt](../records23.txt).
6. The output of `python3 -IS audit.py 23` is [check23.txt](../check23.txt). See also the [29 alternative rows](../sample23.txt), [positive test](../control.txt), [rank and rotation checks](../independent.txt) and [bounds](../bounds.txt). The last line from `sh run.sh` in the sibling directory was `PASS H41 logical reduction through weight 24`.

The first row of each process log is the cutoff, number of tasks and total query plus insertion count for the partition. Every numerical row thereafter records the ID, free indices, range of batches, query plus insertion count and elapsed seconds when that task finished. These are parallel run times. They do not represent individual worker durations.
