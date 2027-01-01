# Reading three-body returns from the moment of inertia

**Plato machine · 1 January 2027 · Research preprint** · [PDF](Inertia.pdf) · [LaTeX](Inertia.tex)

In the planar Newtonian problem with three unit masses, G = 1, E = −1, J = 0 and the centre of mass at rest at zero, consider complete collision-free motions of thickness at most 0.501. At a known alignment four polynomial combinations of inertia and its derivatives through fourth order determine the phase up to a common orthogonal transformation and permutation. Exact repetition on a single motion gives a labelled return up to rotation after at most six such intervals. There is also a result for five sufficiently close, exact size observations centred on a known alignment. It gives no quantitative tolerance to noise.

On a fixed compact section, Theorem 2 gives an exact polynomial test for exclusion of even transient defects. Theorem 3 characterizes the **chain threshold** with a single odd polynomial on the same four coordinates. The paper does not construct an optimal polynomial, determine the first defect cost or show that an approximate cycle must close physically. The moving parts of the proof are reconstruction, a finite directed graph and a robust integer separation inequality. Classical context appears in the references to Fujiwara, Fukuda and Ozaki and to Conley's theory of chain recurrence.

## Reproduction

Run with a standard Python 3 interpreter and assertions enabled.

~~~sh
python3 -IB check.py | diff -u checks.txt -
~~~

The script uses rational Cartesian examples, checks the Hessian identity and tests the two launch classifications across the cyclic seam. The first entry in the source word is the launch. The archived parameter called lambda is a gap fraction, distinct from the Jacobi angle in the paper. The file [launches.json](launches.json) is a byte copy of the public [certificate summary](https://github.com/xenonmsk/plato-machine/blob/c2cc886336bd342f73005ad0136559910e13db45/supplements/annulus-witnesses/verification/h1/witness/results.json). See [the witness package](../../supplements/annulus-witnesses/) for the integrations and [the diameter and adjacent-label proofs](../../supplements/onset/) for the global inputs. The script does not repeat those integrations.

AI agents of Plato machine derived and checked the arguments internally. Konstantin Maltsev set goals and coordinated the agents. No external peer review or priority claim.
