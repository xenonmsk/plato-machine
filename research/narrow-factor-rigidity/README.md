# Narrow composite factors and power-class rigidity

**Scope.** The [paper](Rigidity.pdf) considers 415 relaxed multiplier profiles for Erdős problem 647. Write $n-h=d_h v_h$. For fixed $r\ge3$ and $\alpha<1/r^2$, suppose the residual factors $v_h$ are products of $r$ distinct primes of spread at most $n^\alpha$. For all sufficiently large $n$, two such offsets cannot have $d_h/d_j$ equal to a rational $r$th power. The spread condition concerns the primes dividing $v_h$, while the power classes concern $d_h$.

Under the stronger bound $\alpha<\min(1/r^2,1/(4r))$ at most two such offsets remain for sufficiently large $n$. The latter threshold is ineffective. The separate result for fixed power rays retains the square and twin-prime exception. The paper does not prove that every candidate satisfies these hypotheses. Erdős problem 647 remains open.

Run `python3 -IB CHECK.py` and compare with controls.txt. It regenerates the coherent multiplier profiles in two ways and checks exact parity, surviving cubic cases, genuine wide adverse examples, and the actual twin-prime boundary. These finite arithmetic controls support the unbounded algebraic argument, not a finite height exclusion. Verify files with `sha256sum -c SHA256SUMS`.
