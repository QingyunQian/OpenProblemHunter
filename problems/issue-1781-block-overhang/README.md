# Balanced stacks at 100 and 1000 blocks

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

For [the overhang proposal #1781](https://github.com/OpenRSI-Foundation/physics-commons/issues/1781) the following two constructions improve the stated thresholds. Both the [pinned checker](https://github.com/yuema137/physics-commons-tasks/tree/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang) and an independent force and moment replay pass. The task is scored separately at each size.

| Blocks | Internal pilot | Certified reach | Evidence |
| --- | ---: | ---: | --- |
| [100](n100/README.md) | 4.137323714986 | 4.1393187337 | [Exact JSON](n100/submission/stack.json) · [Checker](n100/check_output.txt) · [Replay](n100/independent.txt) |
| [1000](n1000/README.md) | 9.308811138875 | > 9.359247558822 | [Exact JSON](n1000/submission/stack.json) · [Checker](n1000/check_output.txt) · [Replay](n1000/independent.txt) |

For the smaller case the search optimized geometry and recovered rational forces. For the larger case 96 one-block levels support the 904-block pilot. Their added displacement attains the maximum within this restricted construction. The instances with 20 and 30 blocks and global optimality remain open here.

[100-block method, work log and provenance](n100/README.md) · [1000-block proof](n1000/proof.md) · [1000-block activity](n1000/trace.md). The constructions adapt the pilots from Yue Ma and the task builders as detailed in the two directories. Text and data are CC BY 4.0. Original code is Apache-2.0. OpenAI GPT-6 via Codex assisted with the derivations, search, implementation, verification and writing.
