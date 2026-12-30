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

We also use the following relaxation. Permit exactly one head $y$ to receive two incoming blue edges $xy,zy$, preserving condition 2. If a minimal nonpayer admits such a certificate, the only possible obstruction is an exterior edge between a holder of the maximal triangle with core edge $xy$ and one with core edge $zy$. Each holder sees its own predecessor but not the other, since otherwise it extends the other holder's maximal triangle. We refer to this as the *repeated-head implication*. Orienting extra inactive edges in the certificate is harmless; no spoke is owed for such an edge.

A related cut certificate appears in Mattioni [1]. No numerical bound from that work is used here.

## 3. Exact classification of small cores

For each $F$ on $m\le7$ vertices enumerate the orbits of labeled graphs under adjacent vertex transpositions. The bit order is lexicographic on unordered vertex pairs, starting with the least significant bit. Skip graphs containing $K_6$. The eligible edge set consists of edges other than those between two universal vertices. Enumerate every blue subset of eligible edges of size at most $m$, every subset of the remaining edges, and check that both colors are triangle-free. For every eligible blue edge enumerate the possible head, rejecting duplicate heads and any violation of condition 2. Orientation of an edge which happens to be inactive can be discarded. The exact enumeration uses no heuristic or assumed exterior graph.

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

The independent enumeration employs all permutations of single-vertex extensions instead of transposition orbits, with a different coloring and orientation search. Both algorithms are included. Statements (i) and (ii) follow. We next eliminate all nine cores in a minimal nonpayer with maximum degree at most thirteen. The order of the exterior remains unrestricted.

## 4. Six residual cores containing a six-vertex block
Six residual seven-vertex cores 113631,113663,375791,376319,376830,393151 consist of six-vertex block J=K6−edge, with nonadjacent twins a,b and four mutual universal-within-J vertices Y, and extra vertex c. Its neighbor set in J respectively empty; single old universal; single twin; one old universal plus one twin; both twins; one old universal plus both twins (verified directly from exact bit list in CHECK.py). We show these six cores are impossible in a minimal nonpayer of maximum degree at most thirteen.

Use any cyclic order on five quotient parts of J (four singleton Y and twin part {a,b}), blue adjacent quotient classes, red others. Both triangle-free. Blue graph on J theta with two length2 paths through twins and a length3 path between two neighboring singleton vertices of twin class; 6 vertices7 edges. Any two edges incident at any J vertex y can be made blue by selecting cyclic order: if endpoints same twin class, place that class adjacent y; if distinct quotient classes, choose them as y's two neighbors; if y twin, choose two singleton neighbor classes freely. In theta, any specified incident pair can be unique repeated-head pair with all others indegree1. At degree2 repeated y, y-deleted connected unicyclic graph, orient cycle cyclically and remaining tree branches away from cycle, and both edges toward y. At degree3 repeated y, y-deleted tree; choose third edge y→root, orient tree away from root and chosen pair toward y. Connectedness and tree/unicyclic direct from theta. All red-edge predecessor compatibilities inside J automatic: red endpoints different nonconsecutive quotient classes, blue predecessor adjacent class to its head, hence different class from opposite red endpoint, so actual adjacent. Orient all blue edges even if actual inactive; extra inactive orientation harmless (no spokes owed).
Extend palette to c. If its neighbors have no red edge, color all c-J edges red. Otherwise choose x∈N(c) meeting every red edge in its neighbor graph and adjacent to all other N(c) vertices; exists for listed N patterns (one universe plus twin(s): choose universal; when neighbors two twins nonadjacent no red edge; ≤1 trivial). Color only cx blue and orient x→c (new unused head c); all others red. No red triangle through c since remaining neighbors no red edge, no blue triangle because ≤1 blue spoke. Red predecessor compatibility involving c automatic by x adjacency to other c-neighbors (and if no blue, no head). Thus for every wedge in J an isolated repeated pair certificate exists. In a nonpayer, every wedge must force actual adjacent exterior holders for two distinct core edges.

At old universal y∈Y define five actual holder sets W_x={v∈D: {v,y,x} true maximal triangle}, x∈J minus {y}. Each nonempty by wedge conflict. Each independent (two adjacent holders of same actual edge extend owner), and every distinct pair of groups has actual exterior edge between them. The 3 groups indexed by other universals and 2 twin groups all disjoint except possible overlap of two twin groups: two coholding labels must be nonadjacent in J by maximality. Twin groups A,B have nonempty exclusive parts A minus B and B minus A, because required conflict edge connects exclusive vertices (shared cannot be adjacent to same-group holder). Prove union of five groups ≥8 true exterior vertices:
- If A∩B empty, three singleton groups impossible (forced cross edges form actual triangle in triangle-free exterior D), so ≥3 groups size≥2, total≥8.
- If overlap size≥2 and union≤7, exclusive minimum and three other nonempty groups consume 5 plus overlap 2; all three other groups singleton, contradiction.
- If overlap one and union≤7, only one extra over minimal6. Need duplicate one of three other groups to avoid three singleton groups, leaving two singleton groups with actual edge st and twin groups exactly {a0,o},{b0,o}. Each twin group must connect to both s,t using distinct members (no triangle with st). Shared o then adjacent one singleton, both a0,b0 adjacent other (if o adjacent both impossible). Exclusive forced a0b0 edge makes exterior triangle, contradiction.
Hence y≥8 exterior neighbors. Since internal J degree5 and Δ≤13, y cannot be adjacent extra c. Immediately excludes listed shapes where c adjacent old universal. Remaining shapes c adjacent no old universal, to zero, one or both twins. Every old universal exactly eight exterior neighbors, all actual triangle holders in five sets. No unrelated exterior neighbors.

For each y define u_y=sum sizes of three universal-pair groups, ≥4 by same three singleton triangle argument; groups disjoint. Let M number of all actual exterior holders of six old universal-universal edges. Six global groups disjoint (two different edges among mutually adjacent universals would extend one true triangle), M=(Σ_y u_y)/2. Each such holder v must have c in actual C-neighborhood, because two old universal endpoints adjacent every other vertex of J, so its core neighborhood otherwise exactly endpoints, impossible by nonbipartite link and owner maximality (§1).

Let T_y union of two twin-holder groups at y; T_y disjoint from all universal-pair groups, and T_y disjoint across distinct y (seeing another old universal would extend original triangle with y and twin). For v∈T_y with no contact c, say owns y-a triangle. It cannot see another old universal (extends owner), and must see b (or just y,a, forbidden). So S=N_C(v)={y,a,b}. If owns both y-a and y-b triangles, every actual exterior link node attaches only to one side of S star bipartition {y} vs {a,b} (both mixed pairs forbidden by maximality); hence L(v) bipartite, contradiction. It has exclusive owner y-a and there must be some actual exterior neighbor w adjacent to both y and b (without this mixed attachment, same bipartition extends; y,a mixed forbidden). By maximality of v-y-a, w not adjacent a. Since y saturated all eight neighbors are actual block holders, w with y,b and not a cannot own y-z for another old universal z (b adjacent y,z,w extends), so w owns y-b. Its C-neighborhood cannot be exact y,b, so must contact c. Hence any non-c twin-holder forces opposite exclusive c-contact holder in same y groups. A c-contact overlap holder never supplies this opposite-exclusive requirement. Uses actual supported link nonbipartiteness, not artificial independent groups.

Therefore T_y has ≥1 c-contact (if all touch, both twin groups have exclusive holders; if any not, argument). If u_y=4, T_y has ≥2 c-contacts: if only one, all noncontacts lie exclusively in other twin group by opposite-exclusive requirement (overlap without c impossible); touched group then singleton. Three old universal-pair groups sizes2,1,1 make two other singleton groups. Forced pair cross edges among these three singleton groups create exterior triangle. Contradiction. Let q count y with u_y≥5. Then M≥8+q/2 while number distinct twin c-contacts ≥(4−q)*2+q=8−q. All these vertices mutually distinct as counted (different y, no universal-pair holders), so c has at least 16−q/2≥14 actual exterior neighbors. Violates Δ≤13 regardless of internal c degree. Eliminates six exact residual shape types in selected U for arbitrary orders, not merely finite host counts. All arithmetic/physical conditions on same U.

The remaining three exact 7-core types are handled next.

## 5. Three remaining cores

For 262143 (complete multipartite 3,1,1,1,1), 458751 (complement P4 plus three isolated in complement), 1015807 (complete multipartite 2,2,1,1,1), check exact isolated repeated-wedge palettes on the core by WEDGES.py. This enumerates all triangle-free two-colorings F, ignores ONLY universal-universal inactive edges, assigns all remaining blue edges heads allowing unique repeated head (≤2) and all cross predecessor compatibility. It verifies every found witness directly. It yields 30,50,30 distinct repeated wedges respectively. In first and last, includes every pair of non-universal neighbors of every singleton universal (3 pairs each first,6 each last); middle includes every eligible wedge on all sites, in particular all 6 pairs among four path vertices at each singleton universal. Because orientations may include extra actually inactive eligible edges (no spokes owed), in a nonpayer every such isolated repeated pair forces literal exterior edge between exclusive private triangle holders by §2. Wedges are fixed small-core certificate witnesses, not enumeration of outer graphs. Alternative analytic explanations of the first/last palettes: K3,2 active theta (three length2 paths) and two K2,2 active cycles sharing one singleton (figure-eight), with at most one repeated head. For figure-eight, any one incoming edge from each cycle can be unique repeated pair at shared site. Red predecessor compatibility automatic in quotient C5 for complete multipartite cores.

### 5.1 Complete multipartite core with parts 3, 1, 1, 1, 1
Four singleton universal vertices Y and three nonadjacent twins A={a,b,c}. At y∈Y let W_x exterior holders of inclusion-maximal triangles for each x∈A. For each distinct x,z the exact isolated repeated-wedge certificate forces adjacent v∈W_x,w∈W_z. Each holder of true y-x must see ≥3 core vertices (from minimal link), and cannot see any other universal because extends its owner. Moreover v cannot see z since it is adjacent to w which owns genuine y-z triangle, and w cannot see x. Thus their C-neighbor sets exactly {y,x,t} and {y,z,t}, where t is the third twin. Neither owns y-t triangle: the other adjacent exterior holder sees y,t and extends it. Thus the six ordered types (owner twin, other nonowner twin) all physically required at every y, distinct because different exact profiles or different sole true owner. Each given twin belongs to 4 of these 6 profiles at every y (twice owner, twice nonowner). Across four y these holders distinct (seeing other y extends true owner). Every twin has ≥16 actual exterior neighbors, contradiction Δ≤13 (even ignoring its 4 core neighbors). Whole case is excluded.

### 5.2 Complete multipartite core with parts 2, 2, 1, 1, 1
Three singleton universals y and two twin classes A={a1,a2},B={b1,b2}. Fix any singleton y (core degree6, so at most7 exterior neighbors). Exact wedge certificates force every A-group to conflict with every B-group; in particular each of four actual holder sets W_x nonempty. For v∈W_{a1}, true y-a1 owner prohibits contact with every other universal or B-class vertex (all common core neighbors), so its core mask exactly {y,a1,a2} by at least3 contacts. Cannot own both y-a1 and y-a2: link bipartite, since C-neighbor star with all crossing pairs forbidden in exterior attachments. Since link nonbipartite and y,a1 mixed outside attachment forbidden, must have actual exterior neighbor w adjacent y,a2 but not a1 (else extends true triangle). Such w is not in ANY of four holder sets at y: any A holder must see both A twins, whereas B holder cannot see A vertices (common core neighbor extends). This nonholder witness must have opposite exclusive A contact. Symmetric statements all four groups; hence all groups disjoint, and for each class there are at least two distinct nonholder witnesses (their contact requirements mutually incompatible). For two groups within same class no adjacency is possible because each sees both twins and same y; we only use forced A-B conflicts.

Let L total active holder vertices at y, L≥4, M number of other exterior neighbors at y ≤7−L. At least2 nonholders implies L≤5.
If L=4, each group singleton and forced A-B conflicts are actual complete cross edges among four holders. Same-class opposite witness requirements are incompatible; a nonholder serving one A and one B group would be adjacent to both actual group holders (the witnesses must physically attach), and that actual A-B edge makes exterior triangle. Thus four distinct witnesses required, M≥4, contradiction.
If L=5, M≤2, hence exactly2 nonholders, and in each class both must be used with opposite exclusive contacts. Therefore for each class every holder of a given group must attach to its unique compatible nonholder (the other has wrong twin contact, no third, holder cannot serve). Each nonholder then attaches to every holder of its corresponding A group and every holder of its corresponding B group. That A-B pair forced actual cross edge makes exterior triangle. Contradiction. Thus entire type impossible Δ≤13, no fictitious disjoint witness counting.

### 5.3 Three universals joined to actual P4 (458751)
The four nonuniversals in actual C form path p1-p2-p3-p4 (its complement also P4), and three universal singleton vertices. Fix any universal y. Exact wedge cert gives forced actual adjacency between W_{p2},W_{p4} along isolated repeated pair p2→y,p4→y. But any W_{p2} holder v must have exact C-neighbors {y,p2,p4}: p4 is p2's only core nonneighbor besides itself; all other sites common to y,p2 and would extend true owner; ≥3 core contacts forced. Therefore v cannot be adjacent to ANY W_{p4} holder w, since v sees y,p4 and would extend genuine {w,y,p4}. Contradiction. No degree cap is needed for this particular type. Similarly the p3,p1 pair. This uses actual maximality and minimum link, no imagined label reciprocity.

Consequently **every finite graph G with Δ(G)≤13, ω(G)≤5, and a vertex triangle transversal C of size at most seven has a full triangle-free payer of all inclusion-maximal owners of size≥2.** Suppose not and take minimal induced nonpayer U inheriting Δ,ω and C∩U. If |C∩U|≤6 direct palette, or size7 not one of nine direct palette; all nine now excluded. This proves the three classes in the theorem. The hypotheses are not forced in a general counterexample, and the original problem remains open in this work.

## 6. Reproduction and limits

The two independent algorithms reproduce the exact small-core enumeration. The second uses single-vertex extensions and all permutations, rather than adjacent transposition orbits. Both directly verify the orientations. The attached wedge script checks the required repeated-head pairs. In the independent replay all 2,097,152 labeled seven-vertex graphs were covered, including 421 excluded by a six-clique, 2,094,071 with sufficient certificates, and 2,660 labeled graphs in the nine residual classes. The analytic part rules out the nine residual cores, without enumerating ambient graphs. Additional controls include 344 exclusive-witness allocations and 450 finite actual-host examples: these are controls, not a proof by bounded host search.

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
