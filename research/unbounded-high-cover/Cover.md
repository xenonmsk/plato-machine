---
title: "Unbounded high-vertex sets in minimal clique-payer obstructions"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=2.2cm
fontsize: 11pt
---

**Abstract.** We show that the number of high vertices in an optimal triangle transversal is unbounded even for inclusion-minimal induced obstructions to triangle-free edge payers in $K_4$-free graphs. More precisely, for every sufficiently large integer $N$, there is such an obstruction inside an $N$-vertex host, and every minimum-cardinality triangle cover with a minimum number of internal edges has $h=\Omega(N^{1/8}/\sqrt{\log N})$ high vertices. This rules out an absolute cap on the high-vertex count as a method for resolving the clique-payer problem. The original numerical Erdős problem 151 remains open. The proof uses the probability bounds of Rödl, Ruciński and Schacht and an exact common-neighbor incidence inequality. We also give an all-order Boolean representation of a specified triangle-free payer construction.

## 1. Definitions and distinction from Erdős 151

Let $G$ be a finite simple graph on $n$ vertices. An *owner* is a maximal (by inclusion) clique of size at least two. A *payer* is a triangle-free spanning subgraph containing an edge of every owner of $G$. Write $b(G)$ for the maximum size of a vertex set containing no entire owner, and $H(n)$ for the minimum independence number of a triangle-free graph on $n$ vertices. Erdős problem 151 asks whether $b(G)\ge H(n)$ for every graph $G$ [1]. A payer is sufficient: an independent set in the payer contains no whole owner. It is not assumed to be necessary for the numerical inequality.

A triangle cover is a set $C\subseteq V(G)$ meeting every triangle. Let $D=V(G)- C$. The cover is called optimal if it has minimum cardinality and, subject to that, minimizes the number of edges of $G[C]$. Every vertex of a minimum-cardinality cover has two adjacent neighbors in $D$. A low vertex has exactly two neighbors in $D$; let $L$ be the set of these vertices, $\ell=|L|$. The remaining vertices form the high set $A=C- L$ with $h=|A|$. The theorem concerns these high vertices, not the independence number bound in the original problem.

Two low vertices cannot have distinct exterior pairs that overlap in one vertex $x$: replacing both in $C$ by $x$ would give a smaller triangle cover, since each moved low vertex has only its distinct surviving exterior neighbor. Nor can two nonadjacent lows share the same exterior pair; the same replacement works. Hence lows are partitioned into clique fibres $L_i$, whose associated adjacent pairs $\{x_i,y_i\}$ are pairwise disjoint. In a $K_4$-free graph each fibre is a singleton. An exterior vertex has either precisely the low neighbors in one fibre or no low neighbor. An owner with one exterior vertex and only low vertices is impossible: the other endpoint of its fibre pair would extend the clique. These statements use actual incidences in the graph.

## 2. A random host with controlled sparse subgraphs and codegrees

Call a graph triangle-Ramsey if every red/blue edge coloring contains a monochromatic triangle. In a $K_4$-free graph, triangles are maximal cliques. Consequently a payer exists exactly when there is a red/blue edge coloring avoiding monochromatic triangles: red pays every triangle, and all edges that are in no triangle may safely be added to red.

We use Rödl, Ruciński and Schacht [2, Lemmas 3–4, equations (2)–(3)]. With their $k=3$, $r=2$, $R=6$ and binary logarithm, their probability estimate applies to the independent-edge random graph $F\sim G(N,p)$ with
$$ C_N=2^{5\sqrt{\log_2N\,\log_2 3}}\,6^{16}, \qquad p=C_N N^{-1/2}. $$
The factor $C_N$ is subpower in $N$, not a constant times $\sqrt{\log N}$. In particular $C_N^2/\log N\to\infty$ and $C_N^5/\sqrt N\to0$. For all sufficiently large $N$ the explicit lower bound on $N$ required in [2] holds and $p\le 1/2$. Lemma 3 gives
$$ \Pr(F\text{ is }K_4\text{-free})>\exp(-C_N^6 N), $$
while Lemma 4 gives, for an absolute $c>0$,
$$ \Pr(F\text{ is not triangle-Ramsey})\le \exp(-c C_N N^{3/2}). $$

We require two further decreasing events (deleting edges preserves them):
 
1. No nonempty set of $s\le N^{3/10}$ vertices spans at least $4s$ edges.
2. Every pair of distinct vertices has at most $L_N=\lceil16 C_N^2\rceil$ common neighbors.

For $s<9$ the first forbidden event is impossible. For each $s\ge9$, its probability is bounded by the union bound
$$ \binom Ns\binom{\binom s2}{4s}p^{4s}
\le\left(\frac{e^5}{8^4}\frac{s^3 C_N^4}{N}\right)^s. $$
The base is at most $O(N^{-1/10}C_N^4)=N^{-1/10+o(1)}$ for the stated range of $s$. Summing the resulting geometric tail gives $o(1)$. For a fixed pair the common-neighbor count is binomial with mean at most $C_N^2$, because the two edges through each potential common neighbor are independent and are disjoint from the other such edge pairs. The probability of at least $L_N$ common neighbors is at most $(e/16)^{L_N}$. A union bound over the fewer than $N^2$ pairs gives $o(1)$, since $C_N^2/\log N\to\infty$.

The two events thus have joint probability $1-o(1)$. They and $K_4$-freeness are decreasing events in a finite independent Bernoulli product space. The Harris inequality [3] implies that their joint probability is at least $(1-o(1))\exp(-C_N^6 N)$. This lower bound dominates the failure probability of the triangle-Ramsey event, since the ratio of the two exponential bounds is $\exp[-C_N N(c\sqrt N-C_N^5)]\to0$. Therefore, for every sufficiently large integer $N$, there exists a $K_4$-free triangle-Ramsey graph $F_N$ satisfying both conditions. No logarithmic bound on the pair codegree is asserted.

## 3. Exact incidence bound and unbounded high-vertex count

**Theorem.** For every sufficiently large integer $N$, some $N$-vertex $K_4$-free graph contains an induced inclusion-minimal graph $U$ with no payer, and every optimal triangle cover of $U$ has
$$ h=\Omega(N^{1/8}/\sqrt{\log N}). $$
This is a structural obstruction, not a counterexample to the numerical Erdős problem.

**Proof.** Choose an inclusion-minimal induced triangle-Ramsey $U$ inside $F_N$. As noted above, $U$ has no payer and every proper induced subgraph has one.

By Bikov [4, Theorem 8.2], an edge-minimal triangle-Ramsey graph with clique number three has minimum degree at least eight. Such a minimal triangle-Ramsey subgraph of $U$ must span $U$, since otherwise a proper induced subgraph would already be triangle-Ramsey. Thus $\delta(U)\ge8$. The same minimum-degree fact can be independently checked by enumerating the triangle-free neighborhoods of order at most seven and all their edge colorings: each coloring admits an extension at a new vertex. The supplied control gives this exhaustive finite local test, which applies at any order of the host.

Since $e(U)\ge4|U|$, condition 1 gives $|U|>N^{3/10}$. Fix any optimal cover $C$ as in Section 1.

Every exterior vertex $x$ has an owner triangle containing exactly one member of $D$, namely $x$. Otherwise take a payer of $U-x$ and add all edges from $x$ to its exterior neighbors and all globally bare edges incident to $x$. The exterior neighbors are independent, so this adds no triangle in the payer. All owners containing $x$ are then paid (either bare or with at least two exterior vertices). Every surviving original owner remains an owner after deletion of $x$. This contradicts the choice of $U$.

If $x$ is not in any low pair, it must have at least two high neighbors. Suppose it has exactly two, $a,b$. The preceding claim forces $ab$ to be an edge. Each exterior neighbor of $x$ sees at most one of $a,b$, since otherwise these four vertices form a $K_4$; the exterior neighbors are independent. The graph induced on all neighbors of $x$ is therefore bipartite, with $a,b$ in opposite parts. Given a payer of $U-x$, color the new spokes to one part red and to the other blue; all triangles containing $x$ are paid and no red triangle is created. Add globally bare edges. Again this contradicts minimality. It follows that every unpaired exterior vertex satisfies $d_A(x)\ge3$.

If $x,y$ are the exterior pair of low vertex $c$, replacing $c$ by $x$ keeps a triangle cover of the same cardinality: the moved low has only one remaining exterior neighbor. By the second optimality condition,
$$ d_A(x)=d_{C-\{c\}}(x)\ge d_C(c) = d(c)-2\ge6, $$
and the same holds for $y$. Thus every paired exterior vertex has at least six high neighbors.

Count pairs of high vertices and their common neighbors in $D$ in two ways. By the codegree bound in $F_N$, which also holds in $U$,
$$
L_N\binom h2\ \ge\ \sum_{\{a,b\}\subseteq A}|N_D(a)\cap N_D(b)|
=\sum_{x\in D}\binom{d_A(x)}2.
$$
The $2\ell$ paired exterior vertices each contribute at least 15 and the others at least 3. Writing $d=|D|$ and $|U|=d+\ell+h$ gives
$$ L_N\binom h2\ge 15(2\ell)+3(d-2\ell)=3(|U|-h)+21\ell. $$
This is an exact deterministic moment on the same induced graph, not an independence approximation.

If $h\ge |U|/2$ the lower bound is immediate. Otherwise $L_N h^2/2>3|U|/2$, and using $L_N\le17 C_N^2$ gives $h\ge c_0 N^{3/20}/C_N$ for an absolute $c_0>0$. Since $C_N=N^{o(1)}$, eventually $C_N\le N^{1/40}$, so $h=\Omega(N^{1/8})$ already follows. The incidence estimate also gives $h\ge c_0\sqrt{|U|}/C_N$ after decreasing $c_0$ if necessary. As $|U|>N^{3/10}$, we have $C_N=|U|^{o(1)}$. Thus the same family satisfies $h\ge |U|^{1/2-o(1)}$. These bounds hold for each optimal cover of the chosen graph. $\square$

Adding $|U|$ isolated vertices shows why this structural witness need not contradict the numerical problem: the padded graph on $2|U|$ vertices has $b\ge |U|+1$, while the balanced complete bipartite graph shows $H(2|U|)\le |U|$. Our result therefore rules out a fixed high-vertex cap for the structural approach but makes no claim of numerical failure.

## 4. A conditional all-order 2-SAT extension

We now allow arbitrary clique number. The graph need not be $K_4$-free. Prescribe red and blue colourings on the edges of $G[L]$ and $G[A]$, each without a monochromatic triangle. Choose a head of each blue high-high edge. Let $P_0$ consist of the red high-high edges, all exterior edges and, for each maximal triangle with two high vertices and one exterior vertex whose high-high edge is blue, the spoke from that holder to the chosen head. Assume $P_0$ is triangle-free.

Assign a Boolean variable $z_e$ to every high-low edge $e$ (1 blue, 0 red). For low vertex $c$ and its exterior endpoint $x$, let $T(c,x)$ be the set of variables of high-low edges belonging to a maximal triangle with vertices $c$, $x$ and a high vertex. A variable has at most one exterior holder: if both endpoints were holders, the triangle would extend to a clique of size four.

Construct $P$ by adding to $P_0$ the red low-low and mixed edges, each spoke $cx$ having at least one trigger variable equal to 1 in $T(c,x)$, and every globally bare edge. The following clauses are necessary and sufficient for this representation to give a triangle-free $P$ and a proper combined core palette:
 
* In a mixed core triangle, forbid both mixed edges red when its fixed same-side edge is red, and both blue when that edge is blue.
* For triggers at opposite endpoints of a low pair, forbid both blue.
* Across a red low-low edge $cd$, forbid simultaneous blue triggers at their common exterior endpoint.
* If a high spoke $xa$ lies in $P_0$ and $ca$ is an edge, forbid a trigger at $cx$ being blue while $ca$ is red.

These clauses are of size at most two. To see exactness, partition actual triangles by the numbers of exterior, low and high vertices. Two exterior vertices and one low give the second clause. One exterior vertex and two lows give the third. One exterior, one low and one high give the fourth. All-core mixed triangles give the first; the remaining triangles are already controlled by the prescribed palettes and $P_0$. Bare edges occur in no triangle, so they cannot create a missing case. Conversely every nontrivial clause violation produces a forbidden triangle or a monochromatic core triangle.

When the formula is satisfiable, each owner is paid: an owner with at least two exterior vertices has a red exterior edge, and one with at least three core vertices has a red core edge. A remaining nonbare owner is a maximal triangle with one exterior and two core vertices. A red core edge pays it directly; a blue high-high edge uses its prescribed head, a blue mixed edge uses its triggered low spoke, and a low-low owner with one exterior vertex is impossible by Section 1. Thus the representation gives $b(G)\ge H(n)$ whenever its explicit hypotheses and SAT condition hold. This is not a characterization of every possible payer.

When the high set is independent, there are no fixed high-high edges or fixed high spokes. The remaining graph of binary clauses forbids only equal bit pairs (00 or 11) and no pair receives incompatible clause types. The opposite-endpoint clause uses the same low vertex, while the other two types use distinct lows. A same-high pair of variables for adjacent lows cannot also have a shared exterior holder. The common high, both lows and that holder would induce a clique on four vertices, contradicting maximality of a triggering triangle. The universal contact graph on the variables includes all candidate pairs before the low palette is chosen. If each component has bipartite blocks except at most one odd-cycle block, every possible signing is satisfiable. Root the block-cut tree at the odd cycle when present and at any block otherwise. Alternate values in bipartite blocks, respecting the value already assigned at the parent articulation. On an odd cycle choose one edge, give its endpoints the allowed common value, and alternate along the remaining even path. Extend along the block-cut tree. The property is preserved by deleting edges. In particular every pseudoforest is included. This excludes the entire indicated independent-high class at arbitrary order, provided the required low palette exists.

## 5. Inequalities for admissible vertex sets in the original graph

Call a vertex set admissible if it contains no entire maximal clique of the original graph of size at least two. For a subset $X$ of vertices let $b_{\mathrm{amb}}(X)$ be the maximum cardinality of an admissible subset of $X$. This is not the same as recomputing maximal cliques inside $G[X]$. Let $B_D$ denote the graph on $D$ of edges that are globally bare in $G$. Set $Q_i=L_i\cup\{x_i,y_i\}$. By the fibre structure in Section 1 the only owners contained in $D\cup L$ meeting both $D$ and $L$ are those $Q_i$ that are themselves maximal in $G$. For an independent set $I$ in $B_D$, let $\beta(I)$ be the maximum size of a low set containing no entire original owner in $L$ and no entire $L_i$ for which $Q_i$ is an original owner and $x_i,y_i\in I$. Then the exact identity is
$$ b_{\mathrm{amb}}(D\cup L)=\max_{I\ \mathrm{independent\ in}\ B_D} (|I|+\beta(I)). $$
Indeed these are all of the original owner restrictions in $D\cup L$; in particular a high-extendable $Q_i$ is not imposed as an owner.

For any collection $T$ of fibres let $M_T$ be the matching of their exterior pair edges. Let $\beta_T$ be the maximum cardinality of an admissible subset of the low vertices with the additional restriction that no selected $L_i$ with $Q_i$ an original owner is wholly included. Here $D-M_T$ denotes the graph induced on the exterior vertices with the edges of the matching removed. An independent set of $D-M_T$ contains at most one endpoint of each pair outside $T$, so
$$ b(G)\ge\alpha(D-M_T)+\beta_T. $$
If $b(G)=\alpha(D)+b_{\mathrm{amb}}(L)$, this gives the simultaneous bounds on the loss of admissible vertices for every choice $T$:
$$ \alpha(D-M_T)-\alpha(D)\le b_{\mathrm{amb}}(L)-\beta_T. $$

Let $\mathcal A$ contain the trace $Q\cap C$ of each original owner with exactly one exterior vertex, including cross bare edges. Every trace meets the high set. For an admissible subset of the core $S$, write $X(S)$ for the set of actual exterior holders of traces contained in $S$. An ordinary independent exterior set disjoint from $X(S)$ extends $S$ to an admissible set, and conversely this disjointness is necessary among independent exterior extensions. Hence
$$ b(G)\ge |S|+\alpha(D-X(S)). $$

At a hypothetical first numerical failure of order $n$, every proper induced subgraph satisfies the numerical bound. Original surviving owners remain maximal after deletion, and $H(n)$ is integer-valued, nondecreasing and increases by at most one. Thus $b(G)=k=H(n-1)$ and $n=R(3,k+1)$. Set $M(a)=R(3,a+1)-1$ for $a\ge1$ and $M(0)=H(0)=0$. For every admissible subset of the core $S$, either $|S|>k$ is an immediate contradiction or
$$ |X(S)|\ge |D|-M(k-|S|). $$
If $Y\subseteq C$ hits every trace, an admissible set in $C-Y$ can be combined with an independent exterior set. Consequently $H(|D|)+H(|C|-|Y|)\le k$ by the smaller-order hypothesis. This implies
$$ h\ge\tau(\mathcal A)\ge |C|-M(k-H(|D|)), $$
unless $H(|D|)>k$ already gives a contradiction. These inequalities concern the entire hypothetical first numerical failure, not the structural obstruction $U$ in Section 3. They are necessary conditions, not a proof that a sufficiently large admissible set always exists.

## 6. Scope and reproducibility

The independent arithmetic and graph-checking code compares literal maximal cliques, actual triangle support formulas and the four local clause types. It also checks the finite neighborhood extension test used above (all 28,735 edge colorings of the unlabeled triangle-free graphs through order seven). These checks supplement, rather than replace, the all-order proofs.

The numerical problem remains open. One route would be to prove that every hypothetical first counterexample admits the specified construction or contains an admissible set of the required size. An unrestricted numerical failure cannot be inferred merely from a structural payer obstruction. AI systems contributed to the analysis, writing and internal checks. This preprint has not received external peer review.

## References

[1] Erdős Problem 151, <https://www.erdosproblems.com/151>; formal statement <https://lefttosolve.com/p/Erdos151.erdos_151>.

[2] V. Rödl, A. Ruciński and M. Schacht, *An exponential-type upper bound for Folkman numbers*. Primary text, Lemmas 3–4: <https://www.math.uni-hamburg.de/home/schacht/2017/Folkman.pdf>.

[3] T. E. Harris, A lower bound for the critical probability in a certain percolation process, *Proceedings of the Cambridge Philosophical Society* 56 (1960), 13–20.

[4] A. Bikov, *Small minimal (3,3)-Ramsey graphs*, Theorem 8.2, <https://arxiv.org/abs/1604.03716v1>.
