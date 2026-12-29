# How the finite checks enclose the flow

[Geometry](Geometry.md) derives the field on the rectangle. The [paper](../Escape.pdf) explains how the event count and strict endpoint inequalities convert a finite flight into a global conclusion. A failed numerical test has no mathematical implication. Each box must pass at the supplied precision in the verification described here.

## Parameter and error sets

Each scalar in the code is enclosed by
$$
 P(X,Y)+\sum_{j=1}^8 b_j z_j+[-r,r],
 \qquad |X|,|Y|,|z_j|\le1.
$$
$P$ has total degree at most four, with monomials listed by degree and then increasing $Y$ power. $X,Y$ represent the two initial interval coordinates. The other eight variables are shared across the state vector to control the wrapping of correlated errors. The launch weights involve only $X,Y$ and independent remainder bounds.

Addition is coefficientwise. A product keeps polynomial terms up to total degree four and all constant times noise terms. If $b_0$ now denotes the sum of absolute noise coefficients plus $r$ and $b_i$ the sum of absolute polynomial coefficients at degree $i>0$, the product of states $a,b$ adds the following to its independent error:
$$
 |a_{00}|r_b+|b_{00}|r_a+
 \sum_{i,j=0}^4 a_i b_j\,
 \mathbf{1}_{i=0\text{ or }j=0\text{ or }i+j>4}.
$$
This is exactly the triangle bound for all discarded terms. In this display the double subscript $00$ denotes the actual constant coefficient. The code also maintains the sum of all absolute coefficient bounds including the constant, called the norm here.

To invert a positive scalar or take its square root, split off its central coefficient $c$ and put $d=(x-c)/c$. Require $c>0$ and a norm bound $q$ on $d$ strictly below $.95$. Expand $(1+d)^{-1}$ or $(1+d)^{1/2}$ through degree four and add $q^5/(1-q)$ to the remainder before restoring the constant factor. The omitted scalar coefficients have absolute value at most one. The result encloses the entire range, without a branch choice for a negative argument.

## Convergence on a time step

Write $z\in[0,1]$ for the fraction of a fixed step of length $h$. The code computes $N=12$ time coefficients of the field and hence the state coefficients through index $N$ by the ordinary differential recurrence $y_{n+1}=h f_n/(n+1)$. These coefficients are themselves enclosed as above. For positive square roots use
$$
 q_0=\sqrt{a_0},\qquad 2q_0 q_n=a_n-\sum_{i=1}^{n-1}q_i q_{n-i}.
$$
For reciprocals, $q_0=1/a_0$ and $q_n=-q_0\sum_{i=1}^n a_i q_{n-i}$.

An accepted step also supplies an absolute-sum tail proof. For the field expression tree keep coefficients $0,\ldots,N-1$. Suppose the absolute sum for the **state** indices $>N$ in each component is bounded by $b$. Thus each input tail at indices $\ge N$ is bounded by $|y_N|+b$. Denote the sum of the retained norms of a scalar series by $A$, its tail by $a_*$ and the norm bound on products of two retained polynomials at indices $\ge N$ by $M(a,b)$. Explicitly
$$
 M(a,b)=\sum_{1\le i<N}|a_i|\sum_{N-i\le j<N}|b_j|.
$$
Then a product tail is bounded by $M(a,b)+a_*(B+b_*)+b_* A$. The other operations use the following checks.

* For $q=1/a$ let $d$ be a positive lower bound for $a_0-\sum_{i\ge1}|a_i|$. Then take $q_*=(M(a,q)+a_*Q)/d$. This follows by isolating the term $a_0 q_n$ and summing the coefficient inequalities.
* For $q=\sqrt a$ let $d$ be a positive lower bound for $2q_0-2\sum_{i=1}^{N-1}|q_i|$. Put $b_0=a_*+M(q,q)$. Require $4.01 b_0<d^2$ and take $q_*=2b_0/d$, rounded outwards. This is a supersolution of $d q_*\ge b_0+q_*^2$. In particular the root stays positive on the entire step because the tail is less than $d/2$.

At the field outputs the step requires $h f_* /(N+1)\le b$ in every component. This test does not assume that the Taylor series already converges on the requested step. Start with the finite initial coefficients. If the sums of the state tails up to a finite index $k\ge N$ are bounded by $b$, all expression tails up to $k$ obey the displayed bounds by their recurrences. For the square root the terms on the right involve strictly smaller root indices once $q_0 q_n$ is isolated, so use induction over the partial sums there. The integration test proves the state tail bound up to $k+1$. Thus all series are absolutely summable on $|z|\le1$ and so is the derivative of the state. The series solve the ODE by multiplication and integration of absolutely convergent series. Uniqueness identifies the physical prefix wherever it exists. The code uses each individual final $h f_* /(N+1)$ as its endpoint-tail radius.

The whole-step tube of each component is its enclosed initial value enlarged by the sum of the absolute nonconstant coefficients and the tail. At the endpoint the polynomial and shared noise coefficients are summed with signs. This gives the enclosure used in the next step.

## Reconditioning the error variables

Apply the diagonal weights $(1,1,1,2,2,2,1/2,1/2)$ to the eight error rows. Let the scaled linear noise matrix be $Z$ and the scaled independent radii be $r$. A candidate square matrix $Q$ is computed by Gram–Schmidt. Its generation need not be accurate. Check independently that $\epsilon=\|Q^TQ-I\|_\infty<.001$. Let $b_i$ bound the $i$th component of $Q^T(Zz+[-r,r])$ in absolute value, using row sums of $|Q^T Z|$ and $|Q^T|r$. Inverting $Q^TQ$ gives the enclosure
$$
 Zz+[-r,r]\subset
 Q\prod_i[-w_i,w_i],\qquad
 w_i=b_i+2\epsilon\max_j b_j,
$$
since $\|(Q^TQ)^{-1}-I\|_\infty\le\epsilon/(1-\epsilon)$. The weights are inverted after this operation. The eight parameters in the new parallelepiped need not be the old parameters. The launch parameters $X,Y$ are unchanged. Uniform treatment of the former independent errors ensures containment even if their actual values depend on $X,Y$.

## Arithmetic assumptions and the margin in the checker

The numerical layer assumes IEEE binary64 arithmetic in round-to-nearest mode with correctly rounded addition, multiplication, division and square root. The supplied build disables contractions. Reassociation and fast-math are excluded. These are computer-assisted enclosures subject to compiler and hardware assumptions.

Write $u=2^{-53}$. For each primitive bound the code uses relative inflation $\epsilon_0=2^{-44}=512u$ and adds $10^{-245}$ in absolute scale. The helper for positive upper bounds is $x(1+\epsilon_0)+10^{-245}$. Signed lower bounds use $x-|x|\epsilon_0-10^{-245}$, with upper bounds obtained by reflecting the lower bound. This absolute allowance covers normal/subnormal transition errors. Scalar norms at a checked model operation must be finite and below $10^{100}$. The accepted reciprocal and root arguments have central values between $10^{-9}$ and $10^{12}$. Time-tail divisors must exceed $.01$.

To check the margin, expand a single primitive into signed products and sums. For a sum of products with at most $m$ rounded operations along any path from a factor to the output, the sum of absolute errors is at most $mu/(1-mu)$ times the sum of the absolute exact terms, plus the underflow allowance. This follows by distributing the rounding factors through the sum. Cancellation therefore uses the sum of absolute terms as scale. The following are conservative counts for the degree-four, twelve-step-coefficient code.

* In a convolution with at most 12 product terms a kept monomial receives at most nine products per pair of time coefficients in two variables. Summing them costs fewer than 170 operations along any path, even counting serially. The total absolute size of all kept products is bounded by the sum of the products of input norms, used in the model's final radius inflation. Discarded positive terms are accumulated with fewer than 48 operations on a path. The norm scale itself uses at most 25 operations. These combined losses leave room below $512u$ even allowing for final rounding and the conversion of the scalar rational factors.
* Each absolute sum in a model norm, tube, orthogonality check or error-space row involves fewer than 32 terms. The off-diagonal dot products carry their own absolute scale $\|Q_i\|_1\|Z_j\|_1$ or $\|Q_i\|_1\|Q_j\|_1$. Rounding of each reconstructed row is absorbed in the independent radius, with input scale $20\max b_j$ divided by the row weight.
* The tail expression tree inflates each node separately. The triangular omitted-product sum uses at most 24 additions and one multiplication along a path. Other scalar tails, the geometric-series factor, comparisons of squared norms and the local chart conversions use fewer operations per inflation. The constant $4.01$ in the square-root test leaves an explicit margin beyond rounding of the quadratic bound.

These checks bound rounding in the implemented enclosure formulas. They are separate from the error terms of the mathematical series. Replaying accepted cells or using a second arithmetic implementation checks different risks. No ordinary floating-point trajectory is a substitute for these tests.


## End-to-end checks

The verifier tests all forty rectangles of the same width and both full faces separately. It prints the true binary64 endpoints in hexadecimal. The Python driver converts these strings to exact rationals and checks every threshold, the two face locations, the whole horizontal tiling, the vertical width and the word. It also verifies the bootstrap and force remainder inequalities with exact rational arithmetic, bounding π via the alternating arctangent series and Machin’s identity. Four deliberately changed transcripts are rejected for each mesh. See [the driver](verify.py). Its input consists of the sources and scalar thresholds. The two example logs are outputs only.
