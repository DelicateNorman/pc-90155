---
title: "Square-root distance from a graph after deleting exceptional columns"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90155 · partial result"
---

# Results

PC-90155 asks whether weight at most four for some stabilizer generating set implies $d=O(\sqrt n)$ whenever at least one qubit is encoded [Q, W]. We prove a sufficient condition that permits a linear number of exceptions to a column-incidence restriction, without imposing a cap on the number of checks meeting a qubit. It does not settle arbitrary generating sets.

First use CSS notation. All linear algebra is over $\mathbb F_2$. Write $X,Z$ for the spaces spanned by the rows of $H_X,H_Z$, with $X\perp Z$, $k=n-\dim X-\dim Z>0$. The pure distances $d_X,d_Z$ are the least weights in $Z^\perp\setminus X$ and $X^\perp\setminus Z$, respectively. The distance is $d=\min(d_X,d_Z)$, since the two parts of a centralizer element satisfy their respective tests separately. Rows need not be independent.

**Theorem 1 (blocks of exceptions).** Let both check weights be at most an integer $w\ge2$. Mark a set $B$ of columns such that on $U=[n]\setminus B$ each column of $H_X$ has weight at most two. Partition $B$ into blocks $B_i$ such that **each given Z row meets at most one block**. Take
$$
 r_i=\operatorname{rank} H_Z[:,B_i],\qquad
 A_i=\operatorname{supp}\big(H_Z[J_i,U]\big)
$$
where $J_i$ selects $r_i$ given Z rows forming a basis upon restriction to $B_i$, and support here means the set of columns hit. In particular $|A_i|\le(w-1)r_i$. The same $U$ column can be in many $A_i$.

Set $D_w=\sum_{j=0}^{w}(2w-2)^j$. Then
$$
 \boxed{\displaystyle d^2\le 8\left((w-1)n+(w-1)^2 D_w\sum_i r_i^2\right).}
 \tag{1}
$$
Thus $\sum r_i^2=O(n)$ suffices at fixed $w$, even with unbounded individual ranks. It suffices in particular that all blocks have bounded rank. The roles of X and Z can be interchanged. For a simple criterion on the three Pauli multiplicities on each physical qubit, see (9) below. One may form the blocks by joining marked positions in common Z rows and taking connected components.

Two variants are useful.

* **Rank alone.** Drop the X row weight bound, retain the Z row weight bound and use one block of rank $r$. Write $A$ for its pivot support in $U$. Then
$$
 d\ \le\ \max\{r+1,|A|\}+\sqrt{8(w-1)n}.
 \tag{2}
$$
In particular, rank $O(\sqrt n)$ suffices without a block decomposition.
* **Local corrections.** Again allow arbitrary X row weights. Put $r=\operatorname{rank} H_Z[:,B]$. Suppose there are $r$ vectors in $Z$ whose restrictions to $B$ are a basis with an identity submatrix in some $r$ columns of $B$, each vector having weight at most $s$ **on $U$**. Suppose each given Z row restricts on $B$ to a sum of at most $m$ of these basis vectors (one can take $m=w$), and $\ker H_Z[:,B]$ has a spanning set of weight at most $b$ (take $b=0$ for the zero space). Then
$$
 d^2\le \max\{b^2,\ 8((w-1+ms)n+sr)\}.
 \tag{3}
$$
For example, if each marked column can individually be singled out on $B$ by one given Z row, take $b=0$, $s=w-1$, $m=w$. Other Z rows may then meet several singleton blocks.

The block and local tests do not require that either check space of the original code have a generating matrix with at most two ones per column. We give a family with distance exactly $L$, $n=25L^2/4+L$ for even $L\ge4$, and linearly many disjoint obstructions to such a presentation on **both** sides. We also give an application to general Pauli checks by doubling.

**Context.** The graph case is related to Hastings [H, Section III, Lemma 2], who proves a square-root bound for LDPC codes on 2-complexes by growth around a minimum cocycle. We use that principle. A column of weight one can be completed by a common extra check (the sum of all rows), as in Hsieh, Li and Lin [L, Lemma A.4]. Our weighted version works directly on the original edge set, including dangling ends, and charges for long moves and for lifting a logical operator through a puncture. We use separate ends in (1) so a common extra vertex cannot spoil a neighborhood bound.

Wang et al. [G, Theorem III.9] prove the stronger $kd^2=O(n)$ for weight four and exactly two checks of each type at each qubit. They discuss the at-most-two case after their proof. We address the distance question, not that stronger rate-distance tradeoff. The $kd=O(n\log n)$ estimate of [L, Theorem 7.1] allows the sparse side to depend on the qubit; it does not itself imply the desired square-root result for small $k$. Our hypotheses also differ from [L, Theorem 7.2], which assumes bounded total qubit degree.

# A weighted graph lemma

Consider a CSS code on $N$ coordinates whose X presentation has column weights at most two. Regard the coordinates as edges of a multigraph with the checks as vertices. Give each missing end its own free terminal leaf. Thus a zero column is an isolated edge and parallel edges are allowed. A vector belongs to $X^\perp$ iff it has even incidence at every nonterminal. Use the **line graph** metric on edges: two distinct edges are adjacent if they meet, necessarily at a check vertex. Write $B_j(e)$ for the edge ball of radius $j$.

Give each edge a real cost $c_e\ge1$, with $c(S)=\sum_{e\in S}c_e$. Suppose $Z$ has a generating family such that for any two distinct edges $e,f$ in one generator,
$$
 \operatorname{dist}(e,f)\le c_e .
 \tag{4}
$$
In particular this holds in either direction. Let $D_X$ be the least cost of an X logical and let $d_Z$ retain its ordinary weight convention.

**Lemma.** If $k>0$, then $\delta=\min(D_X,d_Z)$ satisfies
$$
 \delta^2\le8 c([N]).
 \tag{5}
$$

**Small balls.** Every member of $X^\perp$ supported inside $B_j(e)$ is a sum of such vectors of weight at most $2j+1$. Indeed the graph on these edges is connected. Starting with both ends of $e$ as roots, a breadth-first forest inside the ball has depth at most $j$: an edge chain of length at most $j$ from $e$ puts each end at vertex distance at most $j$ from a root. Join the trees by $e$. The resulting tree has diameter at most $2j+1$. Pair the odd terminal vertices arbitrarily (there are evenly many) and subtract their tree paths. The remainder has even degree everywhere and is a sum of fundamental cycles by eliminating each nontree edge. Each such edge has at least one end at depth at most $j-1$ (it meets the preceding edge of a shortest line path); its other end has depth at most $j$. Thus its tree path has length at most $(j-1)+1+j=2j$, even if it uses the root link. Its fundamental cycle has length at most $2j+1$. There is no nontree edge for $j=0$. The tree paths themselves satisfy the parity constraint. This also covers the isolated edge and two-edge cycles.

**Clearing.** Choose a minimum-cost X logical with support $L$ and $e\in L$. If $2j+1<d_Z$, every $X^\perp$ vector in the ball belongs to $Z$, by the short spanning set just proved. Consequently $L$ is orthogonal to the kernel of the X check matrix restricted to the ball columns. Its restriction is thus a sum of restricted X rows. Add those rows, omitting any not meeting the ball. The new representative is zero on $B_j(e)$ and changes elsewhere only in $B_{j+1}(e)\setminus B_j(e)$. Minimality implies
$$
 c(B_{j+1}(e)\setminus B_j(e))\ge c(L\cap B_j(e)).
$$

**Growth.** On $L$ join edges in a common given Z generator satisfying (4). Each connected component separately has even overlap with every such generator. At least one component represents a nontrivial logical since $L$ does. Strict positivity of costs and minimality imply $L$ is connected in this adjacency. If $L$ leaves the ball, follow a simple path in this adjacency from $e$ up to the first exit. The sum of costs on its pre-exit edges is at least $j+1$, by (4) and the triangle inequality. If it does not leave, the full cost is at least $\delta$.

Set $m_0=\lceil(\delta-1)/2\rceil$. For $0\le j<m_0$ we have $2j+1<\delta$. The shells are disjoint, giving
$$
 c([N])\ge1+\frac{m_0(m_0+1)}2\ge\frac{(2m_0+1)^2}8\ge\frac{\delta^2}8.
$$
This proves (5).

**How to arrange (4).** If a Z row has weight less than $d_Z$, each line-connected component separately belongs to $Z$: it lies in $X^\perp$ since incident edges of the row belong to the same component, and is too light to be logical. Thus we may replace that generator by its components. We can pay for a component of size $h$ by assigning cost at least $\max(1,h-1)$ to each of its edges, since it is connected. In particular if Z weights are bounded by $w$, ordinary distance satisfies
$$
 d\le\sqrt{8(w-1)N}.
 \tag{6}
$$
Indeed if $d_Z\le w$, use $d^2\le wN$ directly. Otherwise apply (5) at constant cost $w-1$; $D_X\ge d_X$. There is no hypothesis on the degree of check vertices or on the number of Z generators using an edge.

# Elimination and lifting

Here are the details of puncturing, including the logical spaces. For $B$ and $U$ as above put
$$
 X'=X|_U,\qquad Z'=\{v|_U:v\in Z,\ v|_B=0\}.
$$
Vertical bars mean restriction. These are orthogonal. Write $r=\operatorname{rank}H_Z[:,B]$. Suppose $\ker H_Z[:,B]$ is spanned by vectors of weight $\le b$ and $d_X>b$. One can always take $b=r+1$, by expressing each nonbasis column in a column basis and using the resulting fundamental dependencies. Then there is no X logical supported on $B$: the spanning vectors extended by zero are in $Z^\perp$, hence in $X$ by weight. The zero extension identifies the kernel with the part of $X$ supported there. Therefore
$$
 \dim X'=\dim X-(|B|-r),\qquad \dim Z'=\dim Z-r,
$$
and $k'=k$. A Z logical of the new code extends by zero to a Z logical of the original code, proving $d_Z'\ge d_Z$.

Select pivot vectors $p_1,\dots,p_r$ in $Z$ whose restrictions form a basis on $B$. For a given generator $g\in Z$ write $g|_B=\sum_t\lambda_t p_t|_B$. The corrected rows
$$
 \left(g+\sum_t\lambda_t p_t\right)\big|_U
 \tag{7}
$$
generate $Z'$ by linearity, since the correction is zero on any vector with zero restriction to $B$.

To lift an X logical $x'$ on $U$, it suffices to solve
$$
 \langle x_B,p_t|_B\rangle=\langle x',p_t|_U\rangle
 \quad(1\le t\le r).
 \tag{8}
$$
Indeed (7) already pairs to zero, so the lift lies in $Z^\perp$ and is nontrivial since its restriction lies outside $X'$. A column information set on $B$ gives a solution of weight at most $r$ there. Thus $d_X'\ge d_X-r$. If the pivot matrix on $B$ is block diagonal it suffices to pay $r_i$ only for each block whose pivot support on $U$ meets $x'$. This is an upper bound on the cost of a particular lift, even when different blocks use the same $U$ coordinate.

## Proof of (2)

We may suppose $d>\max(r+1,|A|)$. Apply the preceding operation and now its X/Z interchange to the coordinates $A\subseteq U$. The second operation preserves $k$ because $d_Z'\ge d_Z>|A|$, so no Z logical is supported on $A$ and one can use $b=|A|$ in the interchanged argument. It reduces Z distance by at most $|A|$, with no further X loss. By (7) the final Z space is generated by the original rows restricted to $U\setminus A$, of weight at most $w$.

The second operation keeps X vectors vanishing on $A$ and deletes those coordinates. Append the row sum to $H_X[:,U]$ so each column has two ones or none. Regard zero columns as loops. The row span is the set of cuts of this multigraph. A cut vanishes on $A$ exactly when its vertex labels are constant on each connected component formed by $A$. Hence the final X space is the cut space after contracting those components, still admitting a matrix of column weights $\le2$. Apply (6) to finish (2).

## Proof of (3)

Suppose $d>b$ and use the specified basis in (7). All resulting Z generators have weight at most $w+ms$. If $d_Z\le w+ms$, use $d^2\le(w+ms)n$. Otherwise split into connected components as above. Use the identity columns in (8), so the cost outside $U$ is at most the number of nonzero right-hand sides. This is where systematic form matters.

Give each edge of $U$ cost $w-1+ms$ plus the number of pivot vectors using it. This covers both the moves in (4) and the weight of a lift: the latter is bounded by $|x'|$ plus the total pivot incidences on its support. Thus $D_X'\ge d_X$ and $d_Z'\ge d_Z$. The total cost is at most $(w-1+ms)n+sr$. Now (5) gives (3).

## Proof of (1)

Put $r_*=\max_i r_i$ (zero with no blocks). The kernel on $B$ splits over the blocks, so take $b=r_*+1$. We can suppose $d>w+(w-1)r_*$, since otherwise $d^2\le 2w^2+2(w-1)^2r_*^2$ suffices when $n\ge w$; if $n<w$ simply use $d\le n$. Apply (7) with the given block pivots. Each corrected row either has original weight at most $w$ without a correction, or is supported in $A_i$ together with at most $w-1$ other edges, for a **single** $i$. All these rows have weight below $d_Z'$, so split them into line-connected components.

In the graph with separate terminal leaves let $N_i$ be the radius-$w$ neighborhood of $A_i$ in the line graph. Its cardinality is at most $D_w |A_i|$, since the line degree is at most $2w-2$. Set
$$
 c_e=w-1+(w-1)\sum_{i:e\in N_i} r_i .
$$
A component meeting the pivot support of its correction lies in $N_i$, since at most $w-1$ of its edges are outside $A_i$. Its size is at most $w-1+(w-1)r_i$. A component not meeting the pivot support has size at most $w$. Thus (4) holds. The same costs dominate the blockwise lift bound after (8). Their sum is at most $(w-1)n+(w-1)^2 D_w\sum_i r_i^2$, proving (1) by (5).

# General Pauli checks

Use the standard symplectic double [D, Section 3, (3)]. Ignore phases and choose at each site any two distinct nonidentity single-site Paulis as the ordered symplectic basis. Write $H$ for the generator matrix on these $2n$ coordinates and $J$ for the permutation swapping each local pair. Then $HJH^T=0$. Use the CSS pair
$$
 H_X=H,\qquad H_Z=HJ .
$$
Thus $2n-2\operatorname{rank}H=2k>0$ and row weights are at most eight for the problem's input. An X logical is exactly a vector $v$ with $HJv=0$ outside the row span of $H$ (identifying rows with columns); Z logicals are their images under $J$. The binary weight of such a logical is between its physical support size and twice that size. In particular **both** distances of this CSS code are at least the original $d$.

Consequently (1)–(3) hold for the original $d$ with the tests performed on $(H,HJ)$ and the right sides using $2n$ and $w=8$. For example, mark coordinates of $H$ of incidence greater than two. Join two marked coordinates if their swapped partners occur in the same input row. If the component ranks on $HJ$ have squared sum $O(n)$ then $d=O(\sqrt n)$. Even the no-exception case permits three different Pauli labels at a site: one occurrence each of the three labels gives column weights two and two. The tests concern a chosen generating presentation and local bases; there is no assumption of a global X/Z split on the physical qubits.

**A local multiplicity criterion.** At a physical site let $a\ge b\ge c$ be the sorted counts of the three nonidentity labels in the given weight-four generators. Suppose at each site
$$
 b+c\le1 \quad\text{or}\quad a+c\le2.
 \tag{9}
$$
Then $d^2\le112n$. This includes all sites of total degree at most three, the pattern $(2,2,0)$ and arbitrarily large $(a,1,0)$; the choices may vary from site to site.

Choose as basis the two most frequent labels (resolve ties arbitrarily). In $H$ the two local columns have weights $a+c,b+c$. Mark only the columns of weight greater than two. By (9) at most one is marked per site and each marked column of $HJ$ has weight at most one. Thus the nonzero restrictions of the given Z rows to the marked columns have disjoint supports. The kernel there is spanned by singletons on zero columns and pairs within equal nonzero columns. If $d>8$, erase the marked columns by (7) with those nonzero restricted rows as pivots. They have an identity submatrix and are the only rows needing correction; they vanish upon correction. The remaining generators have weight at most eight. Use the proof of (3) with base cost seven in place of $w-1+ms$ and at most seven extra incidences per pivot. The total cost is at most $7(2n-|B|)+7r\le14n$, since $r\le|B|$. Thus (5) gives $d^2\le112n$. If $d\le8$ this bound is automatic.

# Example with two nongraphic check spaces

Here is a weight-four family where neither side can be put into column weight two by just choosing other generators of that check space. Even deleting $o(n)$ columns on one side does not suffice. It illustrates the block result; it is not asserted to be a new code up to general Clifford transformations.

**Base.** Fix even $L\ge4$. Take a cylinder of unit squares, circumference $L$, height $L$, periodic in the first coordinate. Above every other top edge attach a strip one square wide and $L$ squares high along just that edge. In each strip select the left side edges between heights $L+2j+1$ and $L+2j+2$, $0\le j<L/2$. These $M=L^2/4$ selected edges $e$ are vertex disjoint and their endpoints have degree at most three.

For each selected $e$ take a separate disk consisting of a hexagon in cyclic order $R,b,S,c,T,a$, a center $O$ and spokes $OR,OS,OT$. Its three quadrilateral faces are $A=OTaR$, $B_0=ORbS$ and $C=OScT$. For the cylinder with strips and all these disks put qubits on edges, X rows on vertex stars, and Z rows on face boundaries. The degrees are at most four, and the checks commute. There is one encoded qubit: each disk and strip is contractible and the cylinder has first homology of dimension one. Equivalently the vertex rank is vertices minus components, and the face rows are independent by starting at free boundary edges and propagating across adjacent faces.

**Extra columns.** For each disk add two columns $t,s$ to the X matrix, equal to the sums of the following triples of old columns:
$$
 t: OR+bS+cT,\qquad s: bS+Sc+e .
$$
Append zeros to the old Z rows. For each new qubit append the Z row consisting of that qubit and its triple. These rows commute with X by construction. The X incidences are $O,R,b,S,c,T$ for $t$, and $b,c$ and the two ends of $e$ for $s$. Thus vertex weights stay at most four. Every row has weight at most four, and one can take all positive pure checks since CSS orthogonality allows reordering any product with all X factors first, with no sign. The new rows have distinct unit pivots and X rank does not change, so $k=1$. The checks and qubits form a connected incidence graph via the checks using $s$. There are
$$
 n=2L^2+L+3L^2/2+11M=25L^2/4+L
$$
qubits. The $2M$ new columns have X weight six or four and can be taken as singleton blocks of rank one in (1); they also satisfy (3).

**Distance.** Each Z logical can be reduced by the new Z rows to an old Z logical, replacing new edges by their triples. Its cylinder-with-strips part must wind nontrivially modulo two. For instance each of the $L$ vertical seams between adjacent columns counts the horizontal edges crossing that seam, including in strips. The seam parity is zero on all face boundaries and one on a horizontal rim. It therefore detects the unique nonzero old homology class. The seam sets are disjoint. Since each new edge contributes at most one edge to the cylinder with strips, the original weight is at least $L$. A horizontal rim remains nontrivial by the unit pivots and has length $L$.

Every X logical restricts to an old X logical: the new coordinates are forced by the new Z equations, with exactly the same extension rule as for X rows. It must pair oddly with each of the $L+1$ disjoint horizontal rings of the original cylinder since these all belong to the same nonzero logical class, and the X/Z pairing on logical quotients is nondegenerate by orthogonal complementation. Hence $d_X\ge L+1$, and $d=L$.

**Column obstructions.** A binary matrix with all column weights at most two represents a graphic column matroid: as in (2) append the row sum. Deleting columns, or contracting by taking the quotient by the span of specified columns, keeps it graphic by graph deletion and contraction. A rank-three restriction with seven distinct nonzero columns is impossible for such a matroid. Indeed a simple graph of incidence rank three has at most six edges (component ranks are vertex counts minus one). The seven columns give the binary Fano plane. Their dependence relations are unchanged under replacement of a row generating set by any other with the same span.

For each disk separately we exhibit this obstruction, writing $uv$ for an edge. Delete all columns except those to be contracted or retained below.

* For X contract $bS,Sc,aR$ and retain $OR,OS,OT,Rb,cT,Ta,t$. The first six retained columns give all pairs on $O,R,S,T$ after contraction and $t$ gives the sum of all four vertices.
* For Z contract $s,OT$ and retain $t,OR,bS,cT,OS,Rb,Ta$. The $s$ column first removes the extra Z coordinate for its triple. The $OT$ column identifies $A,C$. Use coordinates $A=C,B_0,$ and the new Z check for $t$. The retained columns in order are $001,111,011,101,110,010,100$.

These obstruction sets are disjoint across disks. At least $M$ column deletions are required on either side to destroy them all. This argument is about the two given CSS check spaces, not arbitrary changes mixing physical qubits or exchanging local Pauli axes.

# References and scope

* [Q] [PC-90155](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90155), [proposal #1806](https://github.com/OpenRSI-Foundation/physics-commons/issues/1806); [QIQCOP Zoo](https://qiqc-op.com/problem/op_ad474bf3083462b6/).
* [W] Wei et al., [Theory of low-weight quantum codes](https://arxiv.org/pdf/2601.19848v2), especially Theorem 5 and Section IV.
* [G] Wang et al., [Check-weight-constrained quantum codes: Bounds and examples](https://arxiv.org/pdf/2601.15446v1), Theorems III.7, III.9 and discussion on page 9.
* [H] Hastings, [Quantum Codes on Graphs](https://arxiv.org/pdf/2308.10264v1), Section III, especially Definition 2 and Lemma 2. His convention for the two check types is interchanged here.
* [L] Hsieh, Li and Lin, [Simplified Quantum Weight Reduction with Optimal Bounds](https://arxiv.org/pdf/2510.09601v2), Section 7.1.1 and Appendix A.
* [D] Burton, Durso-Sabina and Brown, [Genons, Double Covers and Fault-tolerant Clifford Gates](https://arxiv.org/pdf/2406.09951v1), Section 3, equation (3).
* Compare the clearing argument with Bravyi and Terhal, [A no-go theorem for a two-dimensional self-correcting quantum memory based on stabilizer codes](https://arxiv.org/pdf/0810.1983v2), Lemma 1.

All estimates are analytic. The supplied finite tests are optional. The argument has no control of (1) for a single block of rank comparable with $n$, absent additional structure. No general existence of a good presentation or short correction system for all weight-four codes is claimed.
