# Eight high vertices in optimal triangle covers

Let $U$ be a $K_4$-free graph that is minimal under induced subgraphs among graphs with no triangle-free spanning subgraph **containing an edge of every inclusion-maximal clique of size at least two**. Among all smallest vertex sets meeting every triangle of $U$, choose one inducing as few edges as possible. [The theorem](High.pdf) gives at least eight vertices in this set with at least three neighbours outside it. This is a necessary condition on a structural obstruction. Erdős problem 151 remains open.

The case without low vertices uses the earlier triangle-cover result. See [the proof](High.md) for the definitions and hypotheses. To reproduce the additional finite test in Section 3, run `python3 -IB CHECK-EMPTY.py` with Python 3.10 or later. The columns give the order, the number of isomorphism classes and the number of labelled graphs.

Run `python3 -IB CHECK.py` for an independent finite control suite. This checks actual colourings, physical lifts, option contractions, and adverse examples; it does not replace the arbitrary-order proof. Compare output to controls.txt, and verify files with `sha256sum -c SHA256SUMS`.
