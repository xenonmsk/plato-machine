# Which closed motions maximize the time per relative turn?

Fix the [retrograde branch](README.md) with masses $(1,1,1/8)$, $G=1$ and energy −1. Let $\rho=u/(1+u)$ range over $(0,1/49]$. Denote the physical time of one relative revolution by P. This is a four-quarter block. If $\rho=j/d$ in lowest terms the least labelled inertial period is **dP**, and the windings are $(d-j,-j,-j)$. We maximize **P** under a cap on d. Competitors may have nonzero total angular momentum J.

## Continuous optimum

The relative revolution ends with a common rotation through $-2\pi\rho$. The moment of inertia and its derivative repeat. The virial identity therefore gives mean kinetic energy one. The abbreviated action $\int p\,dq$ on the block equals 2P. Its derivative along the energy surface is the final canonical one-form minus the initial one, evaluated on total endpoint variations. Indeed variation of the Hamilton action contributes the negative energy times the change in duration, which cancels the endpoint time term from adding energy times duration. The common rotation cancels the initial-state term and leaves $-2\pi J\,d\rho$. Thus
$$
 P'(\rho)=-\pi J(\rho).
$$
This action argument is adapted from the parallel theoretical study of the project. It does not require closing the orbit in the inertial frame.

The [strict derivative signs](README.md#proof-of-injectivity) give a unique interior maximum at the cancelling ratio $\rho_*$. In the notation of that proof,
$$
 \frac{0.6077}{3\rho(1-\rho)}<B'(\rho)<\frac{1.3913}{3\rho(1-\rho)},\qquad
 J=v\sqrt{e/2}(1-\exp(-B)).
$$
Here e is the positive binding energy before scaling. The first factor lies between 0.48 and 0.52 because $1/1.042<2e<(1+0.081/4)/0.958$ by the distance bounds, $\varepsilon<0.081$ and the virial identity. Put $A=16(0.6077)$ and $z=|\rho-\rho_*|$. Then $|B|\ge Az$ and $|1-\exp(-B)|\ge Az/(1+Az)$. Integration proves
$$
 P(\rho_*)-P(\rho)\ \ge \frac{3.14(0.48)A}{2(1+A/49)}z^2>6z^2\quad(z>0).
$$

## Discrete optimization

[The solver](optimum.py) uses the fixed-mass root interval to find its neighbours among fractions with denominator at most the cap. Their determinant is one and their denominators sum to more than the cap. Every other admissible fraction has a smaller P than one of these two by strict monotonicity. The algorithm discards a neighbour outside the domain. It reports uncertainty if the root interval itself contains a fraction under the cap.

For a candidate and the entire root interval contained in $[a,b]$, put $L=0.6077/(3b(1-b))$ and $U=1.3913/(3a(1-a))$. Along the comparison segment the two logarithmic distances are bounded by $Lz$ and $Uz$. With $z_-\le z\le z_+$ the loss lies between
$$
 \frac{3.14(0.48)L z_-^2}{2(1+Lz_+)},\quad
 \frac{(22/7)(0.52)U z_+^2}{2(1-Uz_+)}.
$$
The upper bound is used only for $Uz_+<1$ and follows from $\exp(t)-1\le t/(1-t)$ there. When the bounds overlap, two candidate flights suffice for a direct comparison. Without adequate inputs the solver retains both.

| Cap on d | Maximizing inner turns | Magnitude of outer turns |
|---:|---:|---:|
| 100 | 68 | 1 |
| 1,000 | 747 | 11 |
| 10,000 | 6,859 | 101 |
| 100,000 | 54,057 | 796 |
| 1,000,000 | 659,346 | 9,709 |
| 1,000,000,000 | 674,057,925 | 9,925,636 |
| 10¹² | 235,788,912,387 | 3,472,038,278 |
| 10¹⁵ | 51,611,048,777,435 | 759,982,880,912 |
| 10¹⁸ | 642,489,244,628,003,890 | 9,460,780,950,083,069 |
| 10²¹ | 752,586,943,010,302,533,217 | 11,081,991,291,287,031,826 |

For the first four caps the [point records](sample/maxima.json) use 224 bits and order 22. At cap 10¹⁵ the [two additional flights](sample/long.json) use 384 bits, order 40, 144 steps and radius $2^{-224}$. The left time per relative turn exceeds the right by between $1.45362927049\times10^{-58}$ and $1.45362928942\times10^{-58}$. Both boxes are identified with the family by strict inclusion. At the other five caps the derivative bounds decide the order without individual integrations. The large winding counts are consequences of symmetry and arithmetic.

Run from this directory. The last two commands show the high-precision point inputs.

```sh
python optimum.py
python optimum.py --through 1000000000000000
bash ../annuli/build.sh
../annuli/build/long 51611048777435 -759982880912 144 224 --mass 1 8
../annuli/build/long 940041546380967 -13842297328163 144 224 --mass 1 8
```

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents.
