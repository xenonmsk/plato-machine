# Prior work on the ordering of orbital periods

Literature check, 30 December 2026. Scope limited to the signed period comparison in the [equal-mass construction](../verification/annuli/branch.md) and the [unequal-mass study](../verification/asymmetric/README.md).

**Assessment.** Periodic lunar families, direct and retrograde branches, energy scaling and the harmonic responses used here all have substantial precedents. The narrower result worth testing against prior work is a reversal of the order of two least inertial periods, at fixed masses, fixed energy and matched absolute winding counts. I found no explicit statement of that reversal in the sources inspected. This is a bounded search and does not establish priority.

## What would count as the same result?

Fix positive masses $(a,b,c)$ in that order, with the first two forming the inner binary. At $G=1$ and energy $E=-1$, compare the **least labelled periods** $T_+,T_-$ of two planar Newtonian motions with inertial pair windings $(p,n,n)$ and $(p,-n,-n)$, for coprime $p>n>0$. Physical time is measured in a nonrotating frame. Equivalent energy normalizations may be compared through $T|E|^{3/2}$. Time reversal changes all winding signs together. The comparison here reverses only the outer sense.

Several superficially similar statistics answer different questions.

* A return up to rotation through an angle $\varphi$ gives a labelled inertial return after q copies if $\varphi/(2\pi)$ has reduced denominator q and the labels agree. Establishing the least period also requires excluding earlier returns. An irrational rotation does not close by repetition.
* The relative phase advances by $2\pi(p-n)$ in one comparison member and $2\pi(p+n)$ in the other. Matching a count in a rotating frame or a word exponent on shape space can pair different trajectories.
* A fixed Jacobi constant in a rotating restricted model does not fix the inertial energy of three positive masses. A secular precession rate alone does not supply the two physical periods.

## Direct overlap with lunar theory

[Moulton (1906), pp. 537–577](https://doi.org/10.1090/S0002-9947-1906-1500767-1) treated planar periodic solutions of the first kind in the general three-body problem. The scope is documented in the [contemporary review indexed by zbMATH](https://zbmath.org/2649106) and [Deprit, Henrard and Rom (1971), introduction and Table I](https://articles.adsabs.harvard.edu/pdf/1971AJ.....76..273D) (DOI 10.1086/111117). The latter authors discuss the conversion between frequency parameters and discrepancies in higher coefficients. The original 1906 text was not available for a full equation-by-equation audit. Existence of a lunar continuation alone would be a poor priority claim.

**There is a specific numerical overlap.** Write $M=a+b$, $H=M+c$, $d=(a-b)/M$, $f=(M/H)^{1/3}$ and $u=n/p$. The following comparisons refer to the [proposed action calculation](../verification/asymmetric/clock.md). They identify inputs to that calculation which can already be obtained from classical series.

1. **Second harmonic.** Fitzpatrick's [lunar variation, equations 11.217–218](https://farside.ph.utexas.edu/teaching/celestial/Celestial/node105.html) gives radial and longitudinal coefficients with constant and linear terms $(-1,-19/6)$ and $(11/8,59/12)$ in the [mean-motion ratio, equation 11.75](https://farside.ph.utexas.edu/teaching/celestial/Celestial/node102.html). These are precisely the dimensionless first two terms of the second-harmonic response here after taking out the tidal amplitude $(c/H)u^2$. In the equal-unit-mass notation, multiply the coefficients C and D in the [branch calculation](../verification/annuli/branch.md#the-radial-response-and-thickness) by two before comparing.
2. **First harmonic.** The [parallactic inequality, equations 11.248–249 and 11.258–259](https://farside.ph.utexas.edu/teaching/celestial/Celestial/node107.html), already gives $15/16$ and $-15/8$ for the dimensionless radial and longitudinal response. The [Earth–Moon–Sun approximation, equations 11.31–32 and discussion following 11.39](https://farside.ph.utexas.edu/teaching/celestial/Celestial/node100.html), treats the outer body as dominant. Agreement of coefficients does not establish the general finite-mass result.
3. **Comparable masses.** [Georgakarakos (2002), equations 6–12](https://arxiv.org/pdf/1408.5462#page=2), [journal version](https://doi.org/10.1046/j.1365-8711.2002.05936.x), obtains an outer-frequency contribution to the inner eccentricity vector. With period ratio $X=1/u$, his mass factor is $m_*=-df$. The coefficient of that rotating vector in our convention is therefore $-(15/16)(c/H)df\,u^{5/3}$. This matches the leading first-harmonic response of the proposed branch. To see the sign, a small radial displacement $A\cos\theta$ and longitude displacement $-2A\sin\theta$ give first-order eccentricity components $(-A\cos\theta,A\sin\theta)$ in the instantaneous radial and transverse basis, to leading order in the slow frequency. His initial-value calculation also contains integration constants. Identifying a single forced term does not identify periodic trajectories. See also [the revised equations (2009), §2](https://arxiv.org/pdf/0811.1146#page=2) and [journal version](https://doi.org/10.1111/j.1365-2966.2008.14143.x).

An algebraic cross-check helps separate the older inputs from the proposed period law. In the stationary quadratic action the second-harmonic contribution is half the forcing paired with the response. The two forcing coefficients are $3/2,-3/2$ and each squared harmonic has mean $1/2$. Consequently the derivative of this action term with respect to signed frequency at zero, after extracting the squared tidal amplitude, is

$$
 \frac{3}{8}\left(-\frac{19}{6}-\frac{59}{12}\right)=-\frac{97}{32}.
$$

Subtracting the positive sense from the negative sense gives the odd coefficient $97/16$. The squared first-harmonic coefficient is $(15/16)^2=225/256$. Both numbers thus have identifiable antecedents. This calculation alone leaves open the sign of the first-harmonic action, cancellation of other terms, conversion to equal energy and control of the remainder. Those are separate steps in the proposed derivation.

## Which orbit comparisons have already been made?

| Source and location | Overlap | Distinction relevant to the period question |
|---|---|---|
| [Hénon (1976), abstract](https://doi.org/10.1007/BF01228647) and [Janković, Dmitrašinović and Šuvakov (2020), introduction](https://www.scl.rs/papers/MJankovic_2020_CPC.pdf#page=2) | Hénon follows an equal-mass family to a hierarchical retrograde limit and studies planar linear stability. The later paper reviews both senses and mass variation. | Identifying a direct or retrograde family is already established practice. One would still have to match the two inertial winding triples and compare the two normalized periods. |
| [Janković and Dmitrašinović (2016), Fig. 1 and Table I](https://arxiv.org/pdf/1604.08358#page=2), [journal version](https://doi.org/10.1103/PhysRevLett.116.064301) | Compares energy-rescaled angular momentum and period for direct and retrograde branches, and tests a topological period rescaling for satellites. | This is the closest fixed-energy comparison found. The variables in the plot are angular momentum and period. The satellite statistic divides the period by a word exponent. Neither operation imposes the matched winding test above. |
| [Li and Liao (2020), §§II–III](https://arxiv.org/pdf/2008.13550#page=2) | A large unequal-mass continuation study in the Broucke–Hadjidemetriou–Hénon family. | The authors specify relative returns with a rotation angle and describe the new sample as retrograde. This sample alone lacks the opposite-sense controls for the signed period gap. |
| [Tremaine (2023), abstract and §§1–2](https://arxiv.org/abs/2304.01257), [journal version](https://doi.org/10.1093/mnras/stad1029) | Derives higher-order secular dynamics for hierarchical triples, including Brown's Hamiltonian. | Eliminating fast phases by averaging has a different objective. A proposed equivalent derivation should reconstruct both periods and justify the same sign and energy conventions. |
| [On doubly symmetric periodic orbits (2023), §2.1](https://doi.org/10.1007/s10569-023-10135-6) and [Hristov et al. (2025), abstract](https://arxiv.org/abs/2503.00432) | Quarter-period conditions are known for symmetric problems, including Hill's lunar problem and equal-mass free fall. | The target here uses three positive masses, with nonzero initial velocities. An assessment of the family or its computational cost needs a separate comparison. |

## Defensible claims and remaining risk

* The [finite comparison](../verification/asymmetric/README.md#finite-results) gives opposite signs at neighbouring integer p for three choices of inner pair. The two endpoints in each comparison are distinct winding classes. A sign change between two integers does not by itself produce an intervening periodic solution of equal period.
* The [action expansion](../verification/asymmetric/clock.md#mean-action-through-the-two-odd-powers) proposes a competition between a mass-asymmetry term of order $u^{13/3}$ and a response of order $u^5$ in the period difference divided by p. The finite data and the local asymptotic statement have separate evidentiary requirements. In particular, a second independent interval implementation for the unequal-mass comparison would strengthen it.
* An earlier result could be expressed in synodic time, an action integral or an energy–frequency relation. These alternatives make priority especially difficult to settle by keyword search. The strongest unresolved historical check is to transform the finite-mass lunar series and the original family tables to the same inertial time and winding conventions. Proving coincidence with a specific named family also requires a branch identification.

## Search record

Checked on 30 December 2026. Searches used public topic terms in the general web index, arXiv full-text search and zbMATH Open. Bibliographic details were checked against publisher records, Crossref, arXiv and the NASA ADS scan where available. The search used the following groups of terms.

| Topic | Search terms and follow-up |
|---|---|
| Period ordering | “prograde”, “retrograde”, “direct”, “period difference”, “fixed energy”, “winding numbers”, “hierarchical three-body”, “scaled period”, “orbital periods”. Checked the definition of a return and the time and energy normalization. |
| Families | “Broucke Hadjidemetriou Hénon”, “periodic solutions of the first kind”, “S-type”, “lunar theory”, “Hill”, “Moulton”, “synodic”. Checked the historical family references in the papers above. |
| Underlying terms | “variational orbit”, “parallactic inequality”, “hierarchical triple”, “short period eccentricity”, “quadrupole squared”, “octupole”, “Brown's Hamiltonian”. Compared harmonic normalization and mass dependence. |
| Catalogue probes | The zbMATH queries `ti:(lunar) & ti:(periodic) & cc:70F*` and `ti:(Hadjidemetriou) & ti:(Broucke)` identified the Moulton and Janković–Dmitrašinović records. Search hits were treated as leads. |

The audit covers the accessible passages cited above. Some publisher and catalogue pages restricted automated access. The two MNRAS studies of eccentricity and the treatment of Brown’s Hamiltonian are linked to open manuscripts as well as journal records. The audit remains an internal, non-exhaustive review. No claim of worldwide priority is made.

Plato machine. Research direction by Konstantin Maltsev. Literature search and comparison by AI agents. [AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
