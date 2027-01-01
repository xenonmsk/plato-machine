# Two local predictions to test

These models concern the equal-mass Euler construction. The [finite comparisons](README.md) do not depend on either model.

## Period shift

Let $\theta$ be the positive argument of the selected eigenvalue of the section map, and let $\beta$ be the coefficient of $r^2$ in its angle increment. Use a mode $V$ such that the first-order node displacement is $r\,\mathrm{Re}(e^{i\phi}V)$. In the [Euler chart](../../docs/validation.md#the-finite-problem) the canonical one-form restricts at zero angular momentum to $\alpha=(2u+x)\,da+(u+2x)\,db$. Define the oriented area coefficient $\sigma=d\alpha(\mathrm{Re}\,V,-\mathrm{Im}\,V)$.

For a small detuning $\delta=\pi\ell/m-\theta$ with $\delta/\beta>0$, the prediction is

```math
D=\frac{T_\star}{mP}-1
\ \simeq\ -\frac{\sqrt{|E|}\,\sigma}{4\beta P}\,\delta^2,\qquad
U\simeq\frac{9|V_a+V_b|^2}{32}\frac{\delta}{\beta}.
```

Here $E$ is the parent energy in the Euler normalization, $P$ its invariant period and $U$ the [mean squared displacement](README.md#what-the-enclosures-show). The estimate for $U$ uses the mean of the squared first harmonic over the reduced phase fraction. Multiplying $V$ by a complex constant scales both $\sigma$ and $\beta$ by its squared modulus. The sign of $\beta$ alone misses the orientation of the central plane.

### Why this coefficient appears

Use the two flight maps $A,B$ and the reversal $R$ from the [seed screen](../../docs/seeds.md#how-the-screen-works). Work locally where they define a smooth matching map $F$ by $B=R A F$. In formulas with differential forms, use the full reduced state at the endpoint before choosing chart coordinates.

1. At fixed energy the variation of the abbreviated action $\int p\,dq$ is its endpoint one-form minus its initial one-form. The right flight starts with time reversal, a half-turn and a permutation. Its initial one-form pulls back to $-\alpha$. Adding the right flight and the left flight from $F$ cancels the two endpoint terms because $R$ reverses momenta. Their total positive action $S$ satisfies $dS=\alpha-F^*\alpha$.
2. If the branch continues through the reflected chain, its full circuit has $2m$ steps. Reflect the nodes in reverse order with the involution exchanging the two flights. At either brake, reversal fixes the endpoint. Each original flight then enters twice. The virial identity for a periodic Newtonian trajectory gives $\oint p\,dq=2|E|T$. The average action per step is therefore $T_\star/(m\sqrt{|E|})$.
3. **Model assumption.** On a central surface take the integrable map $F(r,\phi)=(r,\phi+\theta+\beta r^2+O(r^4))$ with smooth radial expansion. Use a primitive $(\sigma r^2/2+O(r^4))\,d\phi$ with radial coefficient, modulo a differential whose contribution telescopes on a circuit. The radial term of $dS$ gives $S(r)-S(0)=-\sigma\beta r^4/4+O(r^6)$. Substitute $\delta=\beta r^2+O(r^4)$ and divide by the parent action $P/\sqrt{|E|}$.

For the area calculation, write $(a,b,u,v)=(-1,1,u,v)$ at the symmetric node. Differentiating the constraints with $x=u,w=v$ there gives
```math
dw=dv-3v(da+db),\qquad
3u\,dx=\tfrac54(da-db)-3u\,du-3v(dv+dw).
```

The calculation supplies a conditional leading term. A proof for the actual map would have to control the central reduction, resonant terms, return branches and errors along the whole family. The finite experiment gives no such uniform bounds.

### Observed residuals

`report.py --action` uses the stored seed estimates of $\theta,\beta$ and recomputes the unit mode with compensated flights for each atlas parent. It rejects an angle discrepancy of $10^{-6}$ radians or more. A01 uses $V=2Z$ and the matching fixed predictor coefficients. There is no fit to child periods. Relative errors below are $|\widehat D/D-1|$ on the **shift**. They are unrelated to the width of the period enclosure.

| Sample | Correct sign | Sign from −β alone | Median error | Worst error |
|---|---:|---:|---:|---:|
| A01 | 100/100 | 100/100 | 0.21% | 0.74% |
| Atlas | 100/100 | 52/100 | 1.05% | 24.44% |

The largest error occurs at `S0919_11_1_1`. Seven atlas errors exceed 10%. For each of the 14 parents with at least two fractions, average $|D|$ at each fraction and take a log slope against $|\delta|$ at the nearest two. These slopes range from 1.974 to 2.005. Two points cannot establish an exponent. The search already selected successful continuations using these predictors.

## Opposite signs

For two solutions with the same parent and $(m,\ell)$, define

```math
R_m=m\,\frac{|D_+-D_-|}{|D_++D_-|}
           \frac{U_++U_-}{|U_+-U_-|}.
```

The 18 such pairs in the atlas have odd $m$ and even $\ell$, hence rotation order $m$. The rational enclosures give $3.3302<R_m<4.0928$ for all 18. Sixteen lie within 5% of four. The exceptions are rows 60 and 1409 with $m=13$. **Every interval excludes exact equality to four.** Row 28 with $m=41$ gives $4.002347649361410<R_m<4.002347649361424$. A separate S68 example at $m=5$ gives about 3.99636.

A simple mechanism suggests a comparison with four. Consider two stationary phases $s=\pm1$ of a weak resonant term in a one-mode Hamiltonian, with $n=m/2$, $I_0=\delta/b>0$ and $b\ne0$.

```math
H_s(I)=-\delta I+\tfrac12 bI^2+s\varepsilon I^n,\qquad
I_s=I_0-s\,\frac{n\varepsilon}{b}I_0^{n-1}+O(\varepsilon^2).
```

At fixed $I_0,m,b$ as $\varepsilon\to0$, stationarity gives $H_s(I_s)=-bI_0^2/2+s\varepsilon I_0^n+O(\varepsilon^2)$. If $U_s$ tracks $I_s$ and $D_s$ tracks $H_s(I_s)$ up to common nonzero factors, the ratio tends to $2m/n=4$. This requires errors smaller than the **splittings**, a much stronger condition than small errors on the two values. Phase dependence of the observable or coupling to other modes can change the result. This limit does not describe increasing $m$ at fixed perturbation.

The resonant term is motivated by [Gelfreich and Gelfreikh on elliptic fixed points](https://arxiv.org/abs/0809.1614). Their planar setting does not establish this model for a four-dimensional saddle-centre map. The two input signs label guesses and need not always lead to distinct returns.

## A prospective test

A first trial outside the 27 parents failed. From a previous numerical screen of 54 other starts, the least recorded condition number selected [Sofia Euler row 3266](../../docs/references.md#origin-of-the-seed). Among eligible fractions with $m\le20$, the smallest absolute detuning gave $\ell/m=1/4$. Before shooting, the forecasts were $D\approx+3.549\times10^{-10}$ and $U\approx3.849\times10^{-8}$. The primary criterion required both signs to converge with the predicted sign of $D$ and relative error below 10% on $D$. The secondary criterion used the same tolerance on $U$. A failed shot counted as a failure with no replacement.

With one worker, the positive-sign Newton correction left the local branch. The negative-sign shot failed to locate the required section crossing. Both criteria failed. There is no measured shift for this case and no conclusion about existence. To repeat, supply row 3266 in the [Euler format](../../docs/seeds.md#input-convention), forecast with arguments `4 1` and run `generate_from_seed` separately for each sign. Numerical outcomes can depend on the build.

For further testing, save `forecast.py` output for new parents before shooting. Retain failures and both signs, compare against independent period boxes and report results by parent. A reversal of the within-parent order, a sign mismatch or a large residual is evidence against exporting the pattern to that regime. For other masses, derive the section, the pullback of $\sum_i m_i v_i\,dq_i$ and the step count again. Exchanging unequal bodies generally breaks the symmetry used here.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
