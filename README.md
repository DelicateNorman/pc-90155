# Square-root distance with exceptional columns

Partial solution to [PC-90155](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90155) by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Proof PDF](proof.pdf) · [Source, hypotheses and references](proof.md) · [Work log](log.md) · [Diagnostics](checks.txt) · [Dated research operations](trace/actions.jsonl)

For a CSS presentation of bounded check weight mark all columns on the X side with more than two incidences. Join marked columns that share a Z check. The distance is $O(\sqrt n)$ if the sum of the squared ranks of the corresponding Z submatrices over these components is $O(n)$. There are also rank-only and short-correction variants. The graph part builds on Hastings's method. We charge both the length of moves after elimination and the cost of lifting a logical operator.

One corollary for general Pauli stabilizers: at each site sort the occurrence counts of its three nonidentity labels as $a\ge b\ge c$. If each generator has weight at most four, $k>0$ and each site satisfies $b+c\le1$ or $a+c\le2$, then $d^2\le112n$. This allows unbounded local degree. A separate CSS family covered by the block theorem has linearly many disjoint Fano obstructions in each of its two column matroids.

The general problem without any incidence or reduction hypothesis remains open here. We do not prove a bound on $kd^2$.

## Optional diagnostics

No official checker. The proof is analytic. These finite tests use only the standard library of Python 3 (tested on 3.12.3); leave assertions enabled.

    python3 -B example.py
    python3 -B spaces.py
    python3 -B audit.py

The last script uses binary elimination from example.py. The subspace enumeration in spaces.py uses explicit sets of vectors instead. See log.md for scope and negative controls.

Text and data CC BY 4.0; code Apache-2.0. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, writing and verification.
