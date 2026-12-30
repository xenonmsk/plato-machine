---
title: "Triangle-free subgraphs meeting maximal cliques under small vertex triangle covers"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=0.85in
fontsize: 11pt
---

## Abstract

Let $G$ be a finite simple graph, and let $\tau_{\triangle}(G)$ denote the minimum cardinality of a vertex set meeting every triangle. We prove that $G$ has a spanning triangle-free subgraph containing an edge of every inclusion-maximal clique of order at least two in each of the following classes:

1. $\omega(G)\le5$ and $\tau_{\triangle}(G)\le6$, without a degree restriction;
2. $\omega(G)\le4$ and $\tau_{\triangle}(G)\le7$, without a degree restriction;
3. $\Delta(G)\le13$, $\omega(G)\le5$ and $\tau_{\triangle}(G)\le7$.

A finite certificate on at most seven vertices and analytic arguments for nine residual cores suffice; the order of the exterior is unrestricted. If $b(G)$ denotes the maximum cardinality of a set containing no entire maximal clique of order at least two and $a(n)$ is the minimum independence number of a triangle-free graph on $n$ vertices, then $b(G)\ge a(|V(G)|)$ in these classes. This gives a partial result toward Erdős problem 151, not a resolution of the original problem [2].

## 1. Minimal induced counterexample

An *owner* is an inclusion-maximal clique of order at least two. A *payer* is a spanning triangle-free subgraph containing an edge of every owner; every independent set of such a subgraph is admissible for $b(G)$. A bare edge is an edge contained in no triangle.

Suppose that one of the classes in the abstract contains a graph $G$ without a payer. Choose an induced subgraph $U$ minimal under inclusion among subgraphs without a payer for their own maximal cliques. If $C$ is a vertex triangle transversal in $G$, its intersection with $V(U)$ is one in $U$, which we again denote by $C$. Set $D=V(U)- C$. The graph $U[D]$ is triangle-free. All adjacency and maximality statements below refer to $U$.

**Lemma 1.** At every vertex $v$ of $U$, the induced graph $L(v)$ on those neighbors $x$ for which $vx$ belongs to a triangle is nonbipartite.

*Proof.* If $L(v)$ is bipartite, take a payer of $U-v$. Include the bare edges incident to $v$ and all edges from $v$ to one side of the bipartition. This creates no triangle. The owners avoiding $v$ remain maximal in $U-v$, whereas each owner through $v$ of order at least three has two adjacent sites in $L(v)$ and therefore an edge from $v$ to the chosen side. Owners of order two are bare edges. This constructs a payer of $U$, a contradiction. $\square$

At any exterior vertex $v\in D$, exterior neighbors induce no edges in the link. At most one core neighbor gives a bipartite link. Exactly two core neighbors $x,y$ also gives a bipartite link if $xy$ is absent or if $\{v,x,y\}$ is a maximal triangle: in the latter case no exterior neighbor attaches to both $x,y$. Consequently every exterior vertex holding a maximal triangle with a core edge must have at least three core neighbors.

Let $F=U[C]$. An edge $xy$ of $F$ is *active* if some $v\in D$ forms a maximal triangle $\{v,x,y\}$. If both endpoints are universal in $F$, the edge is inactive, since any holder would have precisely two core neighbors. This is the only inactive-edge test needed in the classification.

## 2. Orientation certificate

Color $F$ red and blue, with neither color containing a triangle, and orient its active blue edges. Suppose

1. Every core vertex has at most one incoming active blue edge.
2. Whenever $yz$ is red and $x\to y$, $q\to z$ are oriented active blue edges, at least one of $xz,qy$ belongs to $F$.

Take all red core edges and all edges of $U[D]$. For every maximal triangle $\{v,x,y\}$ with $v\in D$ and blue core edge $xy$, take the spoke from $v$ to its assigned head. Add bare edges.

This hits every owner. Those with at least two exterior vertices contain an exterior edge, those with at least three core vertices contain a red edge since blue is triangle-free, and with one exterior and two core vertices the selected spoke or red core edge suffices. Bare edges handle owners of order two.

If a selected triangle has one exterior vertex $v$ and two core vertices $y,z$, it uses a red edge $yz$ and two selected spokes with predecessors $x,q$. By condition 2, either $z$ extends the maximal triangle $vxy$ or $y$ extends $vqz$. Both are impossible. A triangle with two exterior vertices $v,w$ and common core head $y$ requires the same predecessor $x$ by condition 1, so $w$ extends the maximal triangle $vxy$. All other triangles are excluded by construction. Thus the certificate yields a payer.

We also use the following relaxation. Permit exactly one head $y$ to receive two incoming blue edges $xy,zy$, preserving condition 2. If a minimal nonpayer admits such a certificate, the only possible obstruction is an exterior edge between a holder of the maximal triangle with core edge $xy$ and one with core edge $zy$. Each holder sees its own predecessor but not the other, since otherwise it extends the other holder's maximal triangle. We refer to this as the *repeated-head implication*. Orienting extra inactive edges in the certificate is harmless; an inactive edge requires no spoke.

A related cut certificate appears in Mattioni [1]. No numerical bound from that work is used here.

## 3. Exact classification of small cores

For each $F$ on $m\le7$ vertices enumerate the orbits of labeled graphs under adjacent vertex transpositions. The bit order is lexicographic on unordered vertex pairs, starting with the least significant bit. Skip graphs containing $K_6$. The eligible edge set consists of edges other than those between two universal vertices. Enumerate every blue subset of eligible edges of size at most $m$, every subset of the remaining edges, and check that both colors are triangle-free. For every eligible blue edge enumerate the possible head, rejecting duplicate heads and any violation of condition 2. Orientations of inactive edges can be discarded. The exact enumeration uses no heuristic or assumed exterior graph.

| Core size | Labeled graphs | Contain $K_6$ | Noncertified |
|---:|---:|---:|---:|
| 6 | 32,768 | 1 | 0 |
| 7 | 2,097,152 | 421 | 2,660 |

All smaller cores admit certificates. The 2,660 noncertified labeled graphs consist of exactly nine isomorphism types, all having clique number five:

| Representative mask | Orbit size |
|---:|---:|
| 113631 | 105 |
| 113663 | 420 |
| 262143 | 35 |
| 375791 | 210 |
| 376319 | 840 |
| 376830 | 105 |
| 393151 | 420 |
| 458751 | 420 |
| 1015807 | 105 |

The independent enumeration employs all permutations of single-vertex extensions instead of transposition orbits, with a different coloring and orientation search. Both algorithms are included. The first two cases in the abstract follow without a degree restriction. We next eliminate all nine cores in a minimal nonpayer with maximum degree at most thirteen. The order of the exterior remains unrestricted.

## 4. Six residual cores containing a six-vertex block
The six representatives 113631, 113663, 375791, 376319, 376830 and 393151 contain a common six-vertex subgraph $J$ obtained from $K_6$ by deleting the edge $ab$. Write $Y$ for the other four vertices of $J$ and $c$ for the seventh vertex of the core. In the stated order, the neighbourhood of $c$ in $J$ is empty, a single vertex of $Y$, a single twin, a vertex of $Y$ and a twin, both twins, or a vertex of $Y$ and both twins. Here and below the twins are a and $b$. We rule out all six representatives in a minimal counterexample $U$ with maximum degree at most thirteen.

### 4.1. Orientation with one repeated head

Partition $J$ into five classes, the four singletons in $Y$ and the pair $\{a,b\}$. Choose a cyclic order of these classes. Colour edges joining consecutive classes blue and all remaining edges red. Both colour classes are triangle-free because the corresponding graphs on the five classes are complementary 5-cycles.

The blue graph consists of three internally disjoint paths between the two singleton classes adjacent to the twin class. Two paths have length two, one through each twin, and the third has length three. For any prescribed pair of edges incident to a vertex $y$ of $J$, we can choose the cyclic order to make both edges blue. If their other endpoints belong to distinct classes, put those classes on either side of the class of $y$. If they are the two twins, place the twin class next to $y$.

Orient the two prescribed edges towards $y$. If $y$ has blue degree two, deleting $y$ leaves a connected unicyclic graph. Direct its cycle cyclically and its remaining edges away from the cycle. If $y$ has blue degree three, deleting $y$ leaves a tree. Direct the third edge incident to $y$ away from $y$ and root the tree at its other endpoint. Direct all tree edges away from the root. In either case each other vertex has indegree one.

For a red edge in $J$ the classes of its endpoints are distinct and nonconsecutive. Any blue predecessor of one endpoint therefore belongs to a different class from the opposite endpoint and is adjacent to it. Thus the compatibility condition of §2 holds.

To extend the colouring to $c$, colour all edges from $c$ to $J$ red if its neighbourhood in $J$ contains no red edge. Otherwise the list of six neighbourhoods shows that there is a vertex $x$ in $Y$ adjacent to $c$ such that every red edge in the neighbourhood contains $x$. Colour $cx$ blue and orient it towards $c$. Colour the other edges at $c$ red. The remaining neighbours of $c$ have no red edge between them, and $c$ has only one blue edge. Compatibility at every red edge incident to $c$ follows because $x$ is adjacent to every other neighbour of $c$ in $J$.

Orientations on inactive blue edges impose no additional requirement on the chosen subgraph. Thus the repeated-head implication of §2 applies to each prescribed pair of edges in $J$. For every pair $yx$, $yz$, there must be adjacent exterior vertices $v$, $w$ such that $vxy$ and $wyz$ are maximal triangles. Otherwise the construction would give a payer of $U$.

### 4.2. Eight exterior neighbours

Fix $y$ in $Y$. For $x$ in $J$ other than $y$, let $W_x$ be the set of exterior vertices $v$ for which $vxy$ is a maximal triangle. Each $W_x$ is nonempty and independent. Between any two such sets there is an edge, by §4.1. Membership in two sets requires their indices to be nonadjacent, so only $A$ = $W_a$ and B = $W_b$ can overlap. The edge between $A$ and B has its endpoints in $A\backslash B$ and $B\backslash A$ because each set is independent.

We show that the union of the five sets contains at least eight vertices. If the sets are disjoint, at most two can be singletons, since three singleton sets would form a triangle in $D$. If $A$ and B have at least two common vertices and the union contains at most seven vertices, the other three sets must be singletons, giving the same contradiction.

Suppose $A$ and B have exactly one common vertex $o$ and the union has at most seven vertices. Beyond the three other nonempty sets, the two nonempty differences and $o$, there is room for only one further vertex. The three other sets cannot all be singletons, so they have sizes 2, 1 and 1, while $A$ = $\{a_0,o\}$ and B = $\{b_0,o\}$. Let $s$ and $t$ be the two singleton vertices. They are adjacent. Each of $A$ and B must have an edge to $s$ and an edge to $t$, and no vertex in $D$ is adjacent to both $s$ and $t$. Consequently $o$ is adjacent to one of $s$,$t$, while both $a_0$ and $b_0$ are adjacent to the other. The required edge $a_0 b_0$ then gives a triangle in $D$.

Each $y$ in $Y$ already has five neighbours in $J$. Since its degree in $U$ is at most thirteen, it has exactly eight exterior neighbours, all in the five sets, and is not adjacent to $c$. This excludes the three neighbourhoods of $c$ meeting $Y$.

### 4.3. Counting neighbours of c

For each $y$ in $Y$ let $u_y$ be the sum of the sizes of the three sets indexed by $Y$ minus $\{y\}$. These sets are disjoint and cannot all be singletons, so $u_y\ge 4$. An exterior vertex cannot form maximal triangles with two distinct edges of $U[Y]$, since one of the other endpoints would extend the first triangle. Hence the number $M$ of distinct exterior vertices forming a maximal triangle with an edge of $U[Y]$ is half the sum of the four values $u_y$. Each of these vertices is adjacent to $c$. Indeed, any other neighbour in $J$ would extend its maximal triangle, and §1 requires at least three neighbours in the core.

Write $T_y=W_a\cup W_b$ at $y$. The four sets $T_y$ are pairwise disjoint and disjoint from the $M$ vertices just counted. An exterior vertex forming a maximal triangle with $y$ and a twin cannot be adjacent to any other vertex of $Y$.

Suppose $v$ belongs to $W_a$ and is not adjacent to $c$. Its core neighbours are exactly $y$, a and $b$, by §1. $A$ maximal triangle $vya$ precludes any exterior neighbour of $v$ adjacent to both $y$ and a. If $vyb$ were also maximal, the analogous restriction would hold for $y$ and $b$. The bipartition $\{y\}$, $\{a,b\}$ of the core part of the link would then extend to the entire link, since the exterior neighbours of $v$ are independent. This contradicts Lemma 1. For the same reason there must be an exterior neighbour $w$ of $v$ adjacent to $y$ and $b$. This $w$ cannot be adjacent to a, since it would extend $vya$.

Every exterior neighbour of $y$ belongs to one of the five sets. The vertex $w$ cannot form a maximal triangle with $y$ and another vertex $z$ of $Y$, since $b$ would extend that triangle. Thus $w$ belongs to $W_b\backslash W_a$. It must be adjacent to $c$, because it has at least three core neighbours and cannot be adjacent to a second vertex of $Y$. Interchanging a and $b$ gives the symmetric assertion.

In particular, every $T_y$ contains a neighbour of $c$. If $u_y$ = 4, there must be at least two. Otherwise the sole neighbour of $c$ in $T_y$ would belong exclusively to one of the two sets, and all other members of $T_y$ would belong exclusively to the opposite set. The first set would therefore be a singleton. The three sets indexed by the other vertices in $Y$ have sizes 2, 1 and 1, so there would again be three singleton sets and a triangle in $D$.

Let $q$ count the vertices $y$ with $u_y\ge 5$. Then $M\ge8+q/2$, and the sets $T_y$ together contribute at least $2(4-q)+q=8-q$ additional neighbours of $c$. Thus $c$ has at least $16-q/2\ge14$ exterior neighbours, contradicting the degree bound.

## 5. Three remaining cores

For masks 262143, 458751 and 1015807, the script WEDGES.py checks the repeated-head certificates described in §2. It enumerates red and blue edge colourings with no monochromatic triangle. It omits orientations on edges whose endpoints are both universal, and tests the other blue edges for compatibility with exactly one repeated head. It verifies 30, 50 and 30 distinct repeated pairs, respectively. In the first and last cases this includes all pairs of nonuniversal neighbours at every universal vertex, three pairs and six pairs respectively. The middle case includes every eligible pair, in particular all six pairs of path vertices at each universal vertex. The program checks each witness directly. Inactive edges included in the orientation require no spoke. The repeated-head implication still forces adjacent exterior vertices forming the two prescribed maximal triangles.

For the first and last multipartite cores, the corresponding patterns can also be seen in a $K_{3,2}$ formed by three paths of length two and in two $K_{2,2}$ cycles sharing a vertex. In the latter graph, one incoming edge from each cycle can give the unique repeated head at the shared vertex. In the five-class quotient, the two 5-cycles ensure compatibility at every red edge. The enumeration concerns only the core. No exterior graph is enumerated.

### 5.1. Parts of sizes 3, 1, 1, 1 and 1

Let $Y$ consist of the four singleton vertices, and let $A=\{a,b,c\}$ be the independent part of size three. Fix $y$ in $Y$. For any two distinct twins $x$ and $z$, the certificate with incoming edges $x\to y$ and $z\to y$ gives adjacent exterior vertices $v$ and $w$ such that $vyx$ and $wyz$ are maximal triangles. Neither $v$ nor $w$ can be adjacent to another vertex of $Y$. Also $v$ cannot be adjacent to $z$, since it would extend $wyz$, and $w$ cannot be adjacent to $x$. Both vertices have at least three core neighbours by §1. Writing $t$ for the third twin, their core neighbourhoods are therefore $\{y,x,t\}$ and $\{y,z,t\}$ respectively. Neither forms a maximal triangle with $y$ and $t$, since the other vertex extends that triangle.

For this $y$ all six ordered choices of the twin forming a maximal triangle and the second neighbouring twin must occur. They require distinct exterior vertices, since their core neighbourhoods or their maximal triangles differ. Each twin belongs to four of the six neighbourhoods. The exterior vertices obtained for different $y$ are disjoint, as each is adjacent to just one vertex of $Y$. Each twin consequently has at least sixteen exterior neighbours, contradicting the degree bound.

### 5.2 Complete multipartite core with parts 2, 2, 1, 1, 1
Fix a universal vertex $y$ and a twin pair $a_1,a_2$ in one of the two parts of size two. For mask 1015807 the verified list includes the repeated pair $a_1\to y$, $a_2\to y$. Here is an explicit certificate. Call the other two universal vertices $z,t$ and the other twin pair $b_1,b_2$. Colour consecutive classes in the cycle $y,A,z,B,t,y$ blue, where $A=\{a_1,a_2\}$ and $B=\{b_1,b_2\}$. All other core edges are red. Orient $z\to a_i\to y$ for $i=1,2$ and $z\to b_1\to t\to b_2\to z$. Only the inactive edge $ty$ is left unoriented. Both quotient colours are cycles of length five, and a blue predecessor of one red endpoint belongs to a different class from the opposite endpoint. Thus the compatibility condition holds. By Section 2 a minimal nonpayer would have adjacent exterior vertices $v,w$ holding maximal triangles $vya_1$ and $wya_2$. By Section 1, $v$ has at least three core neighbors. Every core vertex outside $\{y,a_1,a_2\}$ is adjacent to both $y$ and $a_1$, so none can be adjacent to $v$. Hence $v$ sees $a_2$. But then $v$ extends $wya_2$, a contradiction. This exclusion needs no degree bound.

### 5.3 Three universal vertices joined to a four-vertex path (458751)
In mask 458751 the four nonuniversal vertices induce a path $p_1p_2p_3p_4$. Fix a universal vertex $y$. The certificate with repeated head $p_2\to y\gets p_4$ requires adjacent exterior vertices $v$ and $w$ forming maximal triangles $vyp_2$ and $wyp_4$. Every core vertex other than $y$, $p_2$ and $p_4$ is adjacent to both $y$ and $p_2$, so $v$ cannot be adjacent to any of them. Since $v$ has at least three core neighbours, it must be adjacent to $p_4$. It then extends $wyp_4$, a contradiction. The same reasoning applies to $p_3$ and $p_1$. This exclusion uses no degree bound.

Apply §3 to the minimal induced counterexample of §1, with its inherited clique and degree bounds and the restriction of the triangle cover. The direct certificates handle cores of order at most six and all seven-vertex cores except the nine types excluded above. This proves the third case in the abstract. The first two cases followed from §3 without a degree bound. The hypotheses describe sufficient classes of graphs. The argument leaves the general numerical problem of Erdős, Gallai and Tuza open.

## 6. Reproduction and limits

The two independent algorithms reproduce the exact small-core enumeration. The second uses single-vertex extensions and all permutations, rather than adjacent transposition orbits. Both directly verify the orientations. The attached wedge script checks the required repeated-head pairs. In the independent replay all 2,097,152 labeled seven-vertex graphs were covered, including 421 excluded by a six-clique, 2,094,071 with sufficient certificates, and 2,660 labeled graphs in the nine residual classes. The analytic part rules out the nine residual cores, without enumerating ambient graphs. Additional controls include 344 exclusive-witness allocations and 450 finite graph examples. These check the construction without restricting the order of the exterior.

Run Python with assertions enabled:

```sh
python3 -IB CHECK.py
python3 -IB WEDGES.py
python3 -IB CHECK-INDEPENDENT.py
```

The triangle cover is a vertex triangle transversal, not deletion making the graph of bare edges bipartite and not an edge triangle transversal. The original, unrestricted problem remains open in this work. Proof and numerical certificate methods were independently checked internally on 30 December 2026. No external peer review or complete proof-assistant formalization is claimed. AI systems contributed to the research, checking and preparation.

## References

[1] C. Mattioni, *Independent sets and induced bipartite subgraphs in K4-free edge-Ramsey graphs for triangles*, December 2026, [§2, Lemmas 3–4](https://hexagonmath.org/pdf/2612.10028v1).

[2] P. Erdős, T. Gallai and Z. Tuza, *Discrete Mathematics*, 1992, [Problem 1](https://doi.org/10.1016/0012-365X(92)90681-5); [Erdős Problems, 151](https://www.erdosproblems.com/151).
