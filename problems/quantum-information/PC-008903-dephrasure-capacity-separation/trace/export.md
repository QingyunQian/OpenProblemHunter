# PC-8903 · Contributing session, redacted excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement and proof](../submission/solution.md) · [Original draft](input.md) · [Time log and coordinating review](session.md)

## Reading this record

The turn in the archived Codex conversation has start and finish times 1798736700 and 1798740268 (Unix seconds). Only the work on this problem is included. The research prompt is represented by the [public problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008903/). Private conversation, identifiers, unrelated tasks and machine details are omitted.

The ordered entries below are excerpts from the contributing turn. Each entry preserves the query, public assistant message or command result that was retained. The GitHub entries include the status and duration returned in the export. Web and GitHub response bodies are unavailable in this view. The minute range comes from the original session's own notes. File creation and last-write times come from the retained files, converted from UTC+08 to UTC. These times anchor the sequence. No per-message timestamps are present in this export. The [separate review log](session.md#recorded-events-in-the-coordinating-session) carries its own timestamps.

## 2026-12-31 17:42–17:47 UTC · Research before the handoff

**1 · github.fetch_file**

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","path":"data/commons/p/445.json"}
    completed (708 ms)

**2 · github.search_issues**

    {"query":"\"PC-8903\" OR \"PC-008903\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":35}
    completed (1030 ms)

**3 · Web**

    {"type":"search","query":"\"dephrasure\" \"private\" \"capacity\" 2026 separation upper bound dephasing channel feedback","queries":null}

**4 · Web**

    {"type":"search","query":null,"queries":["\"dephrasure\" \"coherent information\" all blocklength private capacity perturbations superadditivity 2026","\"dephrasure\" \"private\" \"n\" finite block lengths strict inequality Siddhu 2026","\"private capacity\" \"dephrasure\" \"strictly\" coherent information perturbation 2026"]}

**5 · Web**

    {"type":"findInPage","url":"https://arxiv.org/pdf/2507.16920","pattern":"Proposition 4"}

**6 · Web**

    {"type":"findInPage","url":"https://arxiv.org/pdf/2507.16920","pattern":"dephrasure"}

**7 · github.search_issues**

    {"query":"\"PC-08903\" OR \"PC-008903\" OR \"dephrasure\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":35}
    completed (770 ms)

**8 · Web**

    {"type":"search","query":null,"queries":["\"dephrasure channel\" \"arbitrary block\" private coherent information gap capacity finite strict perturbative","\"private capacity\" \"coherent information\" \"dephrasure\" 2026 regularization theorem generalized erasures"]}

**9 · github.fetch_file**

    {"repository_full_name":"unbowedgod/openrsi-physics-submissions","path":"PC-306/submission/proof.md","ref":"e3c86b3de2366944c34cc3cb9d979ede8cec0b26"}
    completed (517 ms)

**10 · Shell**

    ls problems/PC-008901-dephrasure-private-superadditivity; cat problems/PC-008901-dephrasure-private-superadditivity/proof.md
    ls: problems/PC-008901-dephrasure-private-superadditivity: No such file or directory
    cat: problems/PC-008901-dephrasure-private-superadditivity/proof.md: No such file or directory
    exit 1

**11 · github.fetch_file**

    {"repository_full_name":"QingyunQian/OpenProblemHunter","path":"problems/PC-008901-dephrasure-private-superadditivity/proof.md","ref":"68b7213de71d0ebc9c84aeb5a7b3c8d59a9951ce"}
    completed (822 ms)

**12 · Web**

    {"type":"search","query":null,"queries":["\"dephrasure\" \"private capacity\" \"strict\" separation 2026 \"dephrasure\" Hernandez qubit capacity upper bound 8903","\"dephrasure\" \"sharp\" \"Hernandez\" dephasing private threshold maximum 2026"]}

**13 · github.search_issues**

    {"query":"\"strict mixed-input converse\" in:title","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":3}
    completed (689 ms)

**14 · Web**

    {"type":"findInPage","url":"https://arxiv.org/pdf/2306.12343","pattern":"Corollary 2.3"}

**15 · Assistant**

> PC-8903 找到了完整证明。新的量子容量上界适用于任意块长，和此前两次使用信道的私有信息下界结合，就能证明两种容量严格分离。我会补上无需运行脚本的解析论证，并单独标明旧证书支持的具体参数。

**16 · github.search_issues**

    {"query":"\"PC-8903\" OR \"PC-08903\" OR \"PC-008903\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":35}
    completed (4806 ms)

**17 · github.fetch_file**

    {"repository_full_name":"QingyunQian/OpenProblemHunter","path":"problems/PC-008901-dephrasure-private-superadditivity/verification_output.txt","ref":"68b7213de71d0ebc9c84aeb5a7b3c8d59a9951ce"}
    completed (477 ms)

**18 · Web**

    {"type":"findInPage","url":"https://arxiv.org/pdf/2306.12343","pattern":"(2.22)"}

## 2026-12-31 17:47:41 UTC · Manuscript file created

Last write 17:47:41 UTC. The contributing session wrote the manuscript with a here document, exit 0, no standard output. The coordinating session read it with `cat 8903_record.json` (directory removed), exit 0. These are excerpts of its output, decoded from the solution field, in order. The full handoff manuscript is linked [here](input.md).

```text
The earlier threshold result [3] and complement argument [4] already bound both capacities by $\max(0,(1-q)t^2-q)\ln 2$. The new step retains the signed integral for each of two side systems and uses a slope constraint in it. This gives the nonlinear bound (1) on quantum transmission. In contrast the comparison between one-use private and coherent information in [1] by itself does not separate the regularized capacities.

[…]

is nondecreasing on $[0,1]$. In fact $F(G-sM)+s/2=\|G-sM\|_1/2$ since $\operatorname{Tr}G=0$ and $\operatorname{Tr}M=1$. This is convex and even in $s$ by phase conjugation and invariance of trace norm under an overall minus sign. It is therefore nondecreasing for $s\ge0$. Meanwhile $F(TG-sTM)$ is nonincreasing. This proves the constraint and in particular $0\le2L(s)\le1-s$ since $L(1)=0$.

[…]

Thus replacing $2L(s)$ by $(r-s)_+$ increases the signed integral or leaves it unchanged. For $0\le u\le1$,

[…]

Now purify an arbitrary $n$-input density matrix by $R$. At site $i$ apply the dilations at **all other sites**. Use $Y=B_{<i} E_{>i}$ and $Z=E_{<i} B_{>i}$, so $RYZA_i$ is pure. Summing (4) over $i$ telescopes to

[…]

Indeed for the first input transmitted the environment is a mixture of the vectors $\phi_0\otimes(c,s)$, $\phi_1\otimes(s,c)$ with weights $f/2$ each and $\phi_0\otimes(1,0)$, $\phi_1\otimes(0,1)$ with weights $\epsilon/2$ each. Its Gram matrix splits by even and odd combinations. For the other erasure pattern conjugate the input by swap and then by $Z\otimes Z$, which restores both pure-state projectors.
```

## 2026-12-31 17:48:21 UTC · Exact verifier file created

The next file write after the draft was `cat > 8903_verify.py` with a here document (exit 0). [Recovered program](../verify.py). The following two entries are adjacent in the retained turn.

    {"type":"findInPage","url":"https://arxiv.org/pdf/quant-ph/0304127","pattern":"(53)"}
    ssh -o BatchMode=yes -o ConnectTimeout=6 [host] 'date -u;uptime'
    ssh: connect to host [redacted] port 22: Operation timed out
    exit 255 (5892 ms)

This was a connection probe. No verification output was obtained in that attempt. The original submission relied on the published certificate cited as [5]. The events file was written at 17:48:53 UTC.

## 2027-01-01 UTC · New verification during revision

Replayed `python3 verify.py` on a remote CPU with assertions enabled. Standard output follows.

```text
At p=q=1/8, in bits
Two-use orbit private information: (548775777097, 548775777098) x 10^(-12)
Twice quantum upper bound U: (548775426047, 548775426048) x 10^(-12)
Enclosure of achieved rate minus U per use: (175525, 175526) x 10^(-12)
```

This checks the explicit example separately from the analytic existence proof.
