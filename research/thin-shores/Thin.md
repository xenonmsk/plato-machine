# Seven vertices outside triangles suffice from order 69

This supplement strengthens the result in [Bare](https://github.com/xenonmsk/plato-machine/blob/689a212a5c943905ce283a47bded56d2dc4e4b03/research/bare-edges/Bare.tex). We use its notation and inequalities (1)–(4). A set is free if it contains no entire inclusion-maximal clique of size at least two in the original graph; $b(G)$ is the largest size of a free set. An edge is bare if it belongs to no triangle. The proof below applies to arbitrary finite simple graphs under the stated structural hypotheses; it was independently checked within the project, not externally peer reviewed.

**Theorem.** If the graph of bare edges is bipartite, \(n\ge69\), and at least **seven** vertices lie in no triangle, then \(b(G)\ge14\). For orders 67 and 68 the published eight-vertex sufficient condition remains valid.

Suppose \(b(G)\le13\). Fix a colour class \(U\) of the graph of bare edges and write \(u=|U|\). Let \(a\) count the vertices of \(U\) in no triangle of \(G\), and put \(d=13-a\). Among the largest free subsets of \(U\), choose a set \(S\) inducing the fewest edges. In \(H=G[S_0]\) the \(m=n_2\) isolated pairs from two-contact vertices are components. Write \(R\) for the graph on all remaining vertices, \(r=e(R)\), \(v=|V(R)|=b-2m\). As in Bare,
\[
 T=2r-n_3+L,\qquad T\ge n_3+L,\qquad r+L\le T.
\]

## The trace count

Let \(q\) count distinct traces across all \(D\) outside vertices in the class and \(t\) be the minimum number of vertices meeting every edge of H. For a fixed trace C the vertices having that trace are pairwise nonadjacent. Call these vertices its holders. Otherwise either would extend the other's relevant clique. Deleting a vertex cover of H from S permits insertion of all holders of C together. Indeed, every one of their traces contains an edge, and no clique contains two holders. Thus C occurs at most t times. At most one holder has C as its only trace, since two could replace any one vertex of C. Counting incidences gives
\[
                    2D\le q(t+1). \tag{A}
\]
This counts distinct sets of contacts that actually occur as traces, not the maximal cliques of H.

Here is an extra restriction when \(T=r\). In this case \(L=0,\ n_3=r\), and the charges for two- and three-contact vertices exhaust every directed edge of H. All those charges come from pair traces, since a triangular triple would consume six arrows instead of two. No four-contact vertex can have a common point x in all its traces. Otherwise choose another point z in one such trace. The arrow \(x\to z\) was used already, so the two holders can replace x together if nonadjacent, while adjacency extends the earlier holder's triangle. Both are impossible.

Consequently all traces are pairs in this equality case. To see this, a four-contact vertex with a trace of size at least three has a common point in all traces. For a four-clique this is immediate. For a triangle consider the adjacency of the fourth point to it. Zero or one neighbour gives the triangle and at most one pendant pair. Two neighbours give two intersecting triangles. Three neighbours give a four-clique. Taking a nonempty subfamily cannot destroy the common point. Hence \(q\le m+r\) when \(T=r\).

## Three small slack bounds

We prove
\[
 (b\le11,\ T\le5)\Rightarrow D\le28,\quad
 (b\le10,\ T\le4)\Rightarrow D\le21,\quad
 (d\le8,\ b\le8,\ T\le4)\Rightarrow D\le14.
\]
In each case denote the upper bounds on b and T by B and K. For \(r=0,\ldots,K\), use \(2m+v\le B\), \(\binom v2\ge r\), and
\[
 t\le m+\min\{r,\max(0,v-1)\}.
\]
Subtract one from the \(v-1\) bound when R has a nonedge, since the complement of two nonadjacent vertices covers its edges. When \(r<K\), the residual graph has at most four edges, hence at most one triangle, and no larger clique. For \(r\le2\) it has no triangle. Use \(q\le m+r+\mathbf1_{r\ge3}\) for \(r<K\), and \(q\le m+r\) for \(r=K\) by the equality case. One can tighten the cover bound for \(r=3\) by separating the triangle case, where \(t\le m+2\), from the triangle-free case, where \(q\le m+3\).

For clarity, with \(B=11\) and \(r\le2\), \(m+r\le6\). At \(r=3\), either \(q\le7\) or \(q\le8,\ t\le6\). At \(r=4,5\) we have \(m\le3\). If \(m=3\), \(v\le5\) and \(t\le6\). If \(m\le2\), \(q,t\le7\). This proves the first bound. With \(B=10\) and \(r\le2\), \(q\le5\). At \(r=3,4\), \(m\le3,\ q\le7\). If \(m=3\), \(v\le4\) so \(t\le5\). Otherwise \(q\le6\). This proves the second.

With \(d\le B=8\) and \(r\le2\), \(q\le4\). At \(r=3,4\), \(m\le2\). Unless \(q=6\), (A) gives \(D\le15\), with 15 possible only if \(q=t=5\). But \(q=5\) requires \(m\ge1\), and for \(m=1\) and \(r=4\) we have \(v\le6\), where four edges on at most six vertices have a cover of size at most three (cover two incident edges first). For \(m=2\), \(v\le4\) gives \(t\le4\). At \(r=3,m=1\) clearly \(t\le4\). Thus \(q=5\) cannot give 15.

If \(q=6\), then \(m=2,\ v\le4,\ t\le4\). To reach \(D=15\) every trace must have exactly four holders, every trace occurs as a sole trace, and every other holder has exactly two traces. If \(r=3\), R must contain a triangle. Its triple can occur alone at most once. A second trace for the same holder would have to be a separate matching pair since none of the edges of the triple could itself be a trace at that holder. A vertex with both traces must therefore have at least five contacts. As \(L\le T-r\le1\), at most one holder can have that many contacts. Four holders are impossible.

If \(r=4\), equality \(T=r\) holds. All six edges occur as traces. Each of the four edges of R has four holders, giving 32 incidences of their endpoints with holders, counted with multiplicity. A holder with four contacts and two traces has disjoint pairs by the no-common-point argument. A holder with three contacts can have two overlapping pairs, but this accounts for at most one repeated incidence. There are just \(n_3=4\) such holders. Thus at least 28 distinct edges run from R to Y. Yet the maximum degree in F gives at most \(dv-2r\le24\) such edges, a contradiction.

## Application

With \(a=1\), \(u\le44\). Indeed, \(s\le12\) gives \(u\le45\), equality requiring \(T=0,D=33\), contrary to (1). At \(s=13,u\ge45\) we have \(d=12,g\le3\), so \(64\le72-10T\), again impossible by (1). For \(a=2,3,5\), equality in the earlier bounds \(42,37,28\) respectively forces \(s=13\) by \(4D\le db\). The corresponding triples \((d,D,T_{\max})\) are \((11,29,5),(10,24,4),(8,15,4)\), all excluded above. Hence the upper bounds on \(u\) for the respective values of \(a\) \(0,1,\ldots,7,\ge8\) are
\[
                 46,\ 44,\ 41,\ 36,\ 32,\ 27,\ 24,\ 21,\ 19.
\]
If the two colour classes together contain at least seven vertices outside all triangles, the sum of the corresponding bounds is at most 68. This contradicts \(n\ge69\). No assumption on how the host graph was selected is used. The cases with a nonbipartite bare graph and the unrestricted problem are not settled by this result.
