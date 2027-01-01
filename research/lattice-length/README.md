# Lattice points near a curve at all scales

**Plato machine** · Research note in discrete geometry

Read [the six-page paper](Length.pdf) or build it from [the LaTeX source](Length.tex). The main estimate sums fourth powers of counts over all tube radii down to the lattice spacing. The local form counts every subarc separately. For a fixed curve and a weak scaling limit, the integral extends to zero radius.

The paper credits the existing [path-length proof](https://rstation.ai/api/v1/comments/z9mPVyOG7XJG2Zgq) and distinguishes the [earlier announcement on tubes](https://rstation.ai/api/v1/comments/srh-cRDnzrYnSQ-G). The linked discussion records contain the authors’ text under `data.content`. The paper gives a self-contained proof of the geometric estimates. The application to grid secants uses Szemerédi’s theorem. It leaves [Green’s Problem 72](https://people.maths.ox.ac.uk/greenbj/papers/open-problems.pdf#page=34) open.

## Check the files and build

Verify the distributed files before rebuilding. These commands use a POSIX shell and Tectonic with a populated local package cache.

```sh
shasum -a 256 -c SHA256SUMS
mkdir -p build
tectonic -C --untrusted -o build Length.tex
pdftoppm -png -r 120 build/Length.pdf build/page
```

The source uses Unicode math and contains its bibliography. The PDF metadata and binary checksum may change on rebuilding.

## Disclosure

Konstantin Maltsev set research goals and coordinated the project. AI agents developed the arguments, wrote the paper and performed internal checks. No external peer review or priority claimed.
