---
title: "Reducible triangle-cover cores and independent-transversal obstructions"
subtitle: "Triangle-free subgraphs meeting maximal cliques"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=0.85in
fontsize: 11pt
---

## Abstract

A triangle-free spanning subgraph containing an edge of every inclusion-maximal clique of order at least two suffices for the clique-avoidance bound in Erdős problem 151. We develop three structural criteria on a vertex triangle transversal: an arbitrary-length deletion rule, an exact directed-selection criterion for line graphs of triangle-free subcubic graphs, and a reduction to independent transversals involving genuine exterior maximal-triangle holders. These give sufficient conditions on cores of arbitrarily large order, including line graphs of triangle-free bridgeless cubic graphs and their extensions under the deletion rule. For suitable triangle-block cores, failure of the construction forces a quantitative coholder obstruction through Haxell's independent-transversal theorem. The criteria do not cover every graph; the original problem remains open.

## 1. Strong palettes

Let $G$ be a finite simple graph, $C$ a vertex set meeting every triangle of $G$, $D=V(G)-C$ and $F=G[C]$. An *owner* is an inclusion-maximal clique of order at least two. A *payer* is a spanning triangle-free subgraph of $G$ containing an edge of every owner. Every independent set of a payer is admissible for the clique-avoidance bound, as in [1].

A *strong palette* of a graph $F$ means a red/blue coloring of its edges, with both colors triangle-free, together with an orientation of **every** blue edge, such that

1. each vertex has blue indegree at most one;
2. if $yz$ is red and $x\to y$, $q\to z$ are incoming blue edges, then $xz$ or $qy$ is an edge of $F$.

**Lemma 1.** If the core $F$ has a strong palette, then $G$ has a payer.

*Proof.* Include the red core edges and every edge of $G[D]$. For every maximal triangle $vxy$ with $v\in D$ and blue core edge $xy$, include the edge from $v$ to the assigned blue head. Add bare edges, that is, edges contained in no triangle.

Every owner with at least two exterior vertices contains an exterior edge, and every owner with at least three core vertices contains a red edge. The remaining nontrivial case is precisely a maximal triangle with two core vertices. Its red core edge or chosen spoke hits it. A selected triangle with one exterior and two core vertices would use a red core edge $yz$ and two spokes from maximal triangles with respective predecessors $x,q$. Condition 2 contradicts maximality of one of those triangles. A selected triangle with two exterior vertices and one core head requires that both exterior vertices hold the same predecessor triangle, again contradicting its maximality. The other cases are impossible by construction. $\square$

Unlike the small-core criterion in [1], all blue edges are oriented, even those which happen to have no exterior maximal-triangle holder. This is necessary for the following deletion rule.

## 2. Arbitrary-order deletion and extension

**Theorem 2.** Suppose a graph can be reduced, by successively deleting vertices whose induced neighborhoods are independent, a star without additional isolated vertices, or a triangle, to a core admitting a strong palette. Then the graph admits a strong palette. In particular this covers every 2-degenerate graph, every chordal graph of clique number at most four, and any graph whose 3-core is triangle-free or subcubic.

*Proof.* Reverse a deletion, adding $v$ to a strong palette with the prescribed earlier neighborhood. If no earlier-neighbor edge is red, add all spokes red. Otherwise choose a neighbor $p$ which meets every earlier red edge and is adjacent to all other earlier neighbors. Such a vertex exists for a star (its center) and for a triangle (since the red subgraph contains no triangle). Color $pv$ blue and orient it into $v$; all other spokes are red. This creates neither red nor blue triangles. Old heads do not change; for a new red edge $vy$ with incoming blue edges at both endpoints, the predecessor $p$ of $v$ is adjacent to $y$. Thus strong compatibility is preserved, independently of the number of deletion steps.

A neighborhood of order at most two is independent or a star. For a chordal graph of clique number at most four use a perfect elimination ordering: each later clique has order at most three. A triangle-free seed is all red.

For a subcubic seed, the components of its triangular edges are isolated triangles, diamonds ($K_4-e$) and copies of $K_4$. Indeed, distinct triangles sharing an edge form a diamond whose common endpoints have degree three, so the component cannot extend except to a $K_4$; distinct triangles cannot share only one vertex in a subcubic graph. Use the shared edge of a diamond as blue, with its head a saturated endpoint, and a blue perfect matching in each $K_4$. For each isolated triangle choose a head independent of the chosen heads of other triangles. Such a choice exists: external edges on triangle vertices form a matching, so treat each matching edge as a resource and each unmatched vertex as a private resource. Any $k$ triangles use at least $\lceil3k/2\rceil\ge k$ resources. Hall's theorem assigns a distinct one to each triangle. Orient one blue edge into the selected head of each triangle, color the other edges red, and keep the palettes in diamonds and $K_4$ as above. The heads in the latter components have degree three internally; all chosen heads of isolated triangles are independent across those triangles. Compatibility follows. $\square$

An exact finite seed census (on all edges, rather than a reduced active set) checks every graph of order at most six: the only failures at order six are $K_6$ and the fifteen labeled copies of $K_6-e$; all smaller graphs pass. The independent enumeration uses isomorphism representatives and exact label multiplicities.

Therefore any graph without a payer has, in every vertex triangle transversal, a residual component after the deletion rule that contains a triangle and has minimum degree at least three, with every degree-three vertex having induced neighborhood $K_2$ plus an isolated vertex, and some vertex of degree at least four. If the residual component has order at most six and clique number at most five, it must be $K_6-e$. The result does not force the residual component to be absent in general.

## 3. Exact criterion for line-graph cores

**Theorem 3.** Let $H$ be a simple triangle-free subcubic graph, and $F=L(H)$ its line graph. Then $F$ has a strong palette if and only if there is a directed selection of edges of $H$ in which each cubic vertex has outdegree one, every other vertex has outdegree zero, every vertex has indegree at most one, and no selected edge is used in both directions. In particular when $H$ is cubic this is equivalent to existence of a 2-factor.

*Proof of sufficiency.* Every triangle in $L(H)$ is a three-edge star at a degree-three source vertex. At each such vertex $v$, let $e_v$ be its selected outgoing source edge and choose a different incident edge $e'_v$. Color the line-graph edge from $e'_v$ to $e_v$ blue and orient it into $e_v$. Color all other line-graph edges red. All star triangles are mixed. The blue graph is triangle-free since it has only one edge in each star triangle, and each line vertex receives at most one incoming blue edge because the selected physical source edges are distinct.

For a red pair of incident source edges $y,z$ at a source vertex $v$ with both line heads assigned, at most one can have been assigned outside $v$, by the selection indegree condition. Thus one head is assigned locally. Its predecessor belongs to the same star and is different from the other head (else the red edge would be blue), hence adjacent to that other head. Condition 2 holds.

*Proof of necessity.* Every cubic star triangle has a blue edge. Choose one of its blue heads as the outward source edge at that cubic vertex. The choices use distinct source edges because each blue head has indegree at most one. Two choices cannot converge into the same source vertex $v$: let $y=vu,z=vw$ be two such edges selected from $u,w$. If $yz$ is blue, its direction would duplicate an existing blue head. If it is red, neither predecessor at the two external stars can be adjacent to the other head, because $H$ is triangle-free. This violates condition 2. No reciprocal choice is possible since the physical line vertex would be repeated. Hence the directed selection has the stated properties. $\square$

The selected edges form vertex-disjoint paths and cycles (and isolated vertices). In a cubic graph every vertex has one outgoing edge, so every vertex belongs to a cycle, yielding a 2-factor. Conversely orient the cycles of a 2-factor. In particular every bridgeless cubic graph has a 2-factor: by Tutte's 1-factor theorem [3], each odd component of $H-S$ in a bridgeless cubic graph has at least three cut edges, by parity and absence of bridges. Counting the edges into $S$ gives at most $|S|$ such components, so a perfect matching exists; its complement is a 2-factor. This is the classical Petersen result.

An intrinsic special case arises if every edge of a core lies in exactly one triangle, and every core vertex belongs to exactly two triangles. Associate a source vertex to each triangle and a source edge to each core vertex. The incidence condition yields a simple cubic source graph, and it is triangle-free, since a source triangle would induce an additional core triangle. Thus the core is its line graph. Failure of a strong palette for this class requires a source without a 2-factor, and in particular a bridge.

These criteria produce unbounded cores with many degree-four vertices, even cores that do not admit a first deletion of Theorem 2. They may also be used as seeds for that theorem. The necessity in Theorem 3 is for a **strong palette**, not for a payer. An adverse control constructs a 22-vertex bridged cubic source without a 2-factor, and a payer of its 33-vertex line graph by taking one edge from each unique maximal triangle. No converse from absence of a strong palette to absence of a payer is asserted.

## 4. Actual coholder conflicts and independent transversals

Partition a core $F$ into the connected components of its triangular edges (including singletons). Every edge crossing the components belongs to no core triangle; color it red. In each component, let a permitted option consist of an internal red/blue coloring with both colors triangle-free, blue indegree at most one, and internal strong compatibility. Combine selected component options as in Lemma 1, adding spokes for actual maximal triangles with one exterior vertex and a blue core edge.

An obstruction across components occurs precisely when a red cross edge $yz$ joins two selected heads and the two corresponding distinct core edges have a common **actual exterior holder** of maximal triangles. Distinct heads across components cannot share a predecessor; all other cases in the argument of Lemma 1 are paid. Define a finite graph on options, with one class for each component, and put an edge between options in different classes exactly for this coholder obstruction. An independent transversal (one option per class) is equivalent to success of this prescribed union procedure, not to existence of any payer.

Assume every class is nonempty. By the independent transversal theorems in Graf and Haxell [2], Theorems 1 and 2, an independent transversal exists if each class has size at least twice the maximum degree of the conflict graph. In their more general obstruction theorem, absence of an independent transversal implies that an induced union of some $r$ classes has a total dominating set of at most $2r-2$ vertices; total domination requires every vertex, including members of the dominating set, to have a neighbor in that set. Therefore failure of a payer implies such a witness for every allowed option family. Every conflict edge in the witness corresponds to a real exterior coholder.

Consider in particular a core in which all triangles are vertex-disjoint, with six options per triangle (one oriented blue edge, the other two red). For each fixed pair of triangles, the edges between them form a matching. Two edges to the same other triangle from one vertex would create a further triangle. Edges to different triangles may share an endpoint. An option $x\to y$ has conflict degree at most twice the number of cross neighbors of $y$ in other triangles. Further, any exterior holder of the core edge $xy$ can hold at most one edge in another triangle, by maximality, and at most one head of that edge is adjacent to $y$. Hence the degree of an option is bounded by the count of its actual exterior coholders across compatible neighboring triangle blocks, counting incidences with the blocks.

If the cross degree is at most two, the conflict graph has maximum degree at most four. If no payer exists, some $r$ triangle blocks have a total dominating set of at most $2r-2$ options covering their $6r$ options. This requires $r\ge4$. If $s$ of the dominating options have degree four and the rest have degree at most three, then
$$
6r\le4s+3(2r-2-s)=6r-6+s,
$$
so $s\ge6$: six distinct saturated options are necessary. Each needs two neighboring blocks and both compatible predecessor labels at each such block. Consequently each saturated option is supported by at least two distinct genuine exterior holders: a holder cannot own both core edges in one other triangle, by maximality. The six options involve at least three distinct actual owner-edge groups with at least two holders each.

For cross degree at most two, form a graph on the triangle blocks by joining two blocks whenever any two of their options conflict. Apply the preceding count to the union of all option classes in each connected component of this graph, counting option degrees in the original conflict graph. If each such union has at most five saturated options, each admits an independent transversal. The transversals combine because no conflicts cross these unions. The resulting choice gives a payer. More generally, if the actual conflict graph of the six options per triangle has maximum degree at most three, the size condition from [2] gives a payer regardless of the core's other degree bounds. These are sufficient conditions on the actual exterior as well as the core, not conclusions about unrelated abstract head labels.

## 5. Reproduction and limits

Three independent finite-control programs verify the seed census, source selection, adverse bridge examples, literal maximal-clique construction and coholder option counts. The independent census covers 208 isomorphism types through order six with their exact orbit multiplicities. The controls include both a bridged cubic graph with a factor and one without, with the latter retaining a payer. The all-order proofs are analytic; the finite controls do not replace them.

```sh
python3 -IB CHECK.py
python3 -IB CHECK-INDEPENDENT.py
python3 -IB CHECK-ADVERSE.py
```

The triangle transversal here is a vertex triangle cover, not a deletion to make the graph of bare edges bipartite. Neither the deletion rule, line-graph structure nor sparse coholder conflicts are forced for an arbitrary graph without a payer. The unrestricted original problem remains open; no external peer review or full proof-assistant formalization is claimed. AI systems contributed to the research, checking and preparation.

## References

[1] Plato machine, [Triangle-free subgraphs meeting maximal cliques under small vertex triangle covers](https://github.com/xenonmsk/plato-machine/blob/d6bb15e389bd56bd4802dcc2c1768fa07b1e2d78/research/triangle-transversals/Transversals.pdf), 30 December 2026.

[2] A. Graf and P. Haxell, [Finding Independent Transversals Efficiently](https://arxiv.org/abs/1811.02687), Combinatorics, Probability and Computing 29 (2020), 780–806, Theorems 1–2. DOI [10.1017/S0963548320000127](https://doi.org/10.1017/S0963548320000127).

[3] W. T. Tutte, [The Factorization of Linear Graphs](https://doi.org/10.1112/jlms/s1-22.2.107), Journal of the London Mathematical Society 22 (1947), 107–111.

[4] J. Petersen, [Die Theorie der regulären graphs](https://doi.org/10.1007/BF02392606), Acta Mathematica 15 (1891), 193–220.

[5] [Erdős Problems, problem 151](https://www.erdosproblems.com/151).
