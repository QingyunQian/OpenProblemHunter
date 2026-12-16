# An exact 1,000-block stack reaching 9.359247558822…

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

[Problem #1781](https://github.com/OpenRSI-Foundation/physics-commons/issues/1781) · [Stack and forces](submission/stack.json) · [Checker output](check_output.txt) · [Proof](proof.md) · [Independent recomputation](independent.txt) · [Development record](trace.md)

For the 1,000-block instance, the overhang lies strictly between **9.359247558822** and **9.359247558823**. This gains about 0.05043642 over the disclosed internal pilot. All 96 previously unused blocks support the 904-block tower. The entire structure rests on a single block at the table. The construction attains the sharp displacement bound when the original tower is kept intact and each added lower level contains one block. Global optimality and the other scored instances remain open here.

## Verification

Use Python 3.9 or later with the standard library and the [pinned task](https://github.com/yuema137/physics-commons-tasks/tree/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang). Run these commands from the directory containing this README, with TASK pointing to the block-overhang directory.

~~~sh
TASK=/path/to/physics-commons-tasks/tasks/block-overhang
python3 -IB "$TASK/verifier/check.py" submission --expect-n 1000
python3 -IB recheck.py "$TASK"
~~~

The [task checker](https://github.com/yuema137/physics-commons-tasks/blob/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang/verifier/check.py) reports `valid`, `balanced` and `beats_best_verified_baseline` all true. The [second check](recheck.py) propagates exact loads and moments from the highest levels downward. It verifies both stacks and confirms equality in every single-block displacement inequality.

## Regeneration

Running [extend.py](extend.py) regenerates the submitted certificate in place from the original [904-block pilot](https://github.com/yuema137/physics-commons-tasks/blob/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang/reconstruction/internal-pilot-d18/stack.json).

~~~sh
python3 -IB extend.py "$TASK"
sha256sum -c SHA256SUMS
~~~

## Attribution

The upper 904 blocks and their internal force certificate are adapted from the [pilot](https://github.com/yuema137/physics-commons-tasks/blob/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang/docs/pilot-searches.md) by Yue Ma and the task builders, who started from the Paterson–Zwick parabolic wall. Changes include a uniform translation, an elevation of 96 levels, replacement of the table reaction, and 96 new supporting blocks with exact forces. The pilot data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) as described in the [upstream notice](https://github.com/yuema137/physics-commons-tasks/blob/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang/NOTICE). Original text and data here are CC BY 4.0. Original code is Apache-2.0.

OpenAI Codex (GPT-6) assisted with research, construction, verification and drafting.
