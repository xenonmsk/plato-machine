# Reconstructing an atlas path

Open the [offline atlas](../../site/index.html), select a record and use the shooting-node slider to inspect one pair of short flights. The complete view follows a release from rest through the next simultaneous stop. In an exact brake orbit the bodies traverse the same spatial paths in reverse during the second half-period.

Every drawing uses the **numerical shooting data**, including when the record has an interval witness. For the scope of an existence or instability result, use the [chain verifier](../../verification/arb_chain/README.md) and its corresponding evidence.

## What the drawing shows

- The horizontal scale bar measures distance relative to the longest side at release. Both axes use this same length scale. The view fits the whole path of the selected record.
- Bodies 1 and 2 start at (−½, 0) and (½, 0). Body 3 starts at the displayed normalized vertex. The original label order is listed under *Sampling and joint checks*. A single translation, rotation, scale and optional reflection are applied to the entire reconstructed path.
- Solid dots denote the beginning of the displayed span and rings denote its end. With a single shooting node selected, they delimit its two flights. These internal boundaries generally have nonzero velocity. The faint background shows the complete half-period.
- The samples are **unequally spaced in time**. Lines between them are compressed spatial approximations. They cannot determine a collision, the minimum separation, a syzygy time or the relative speed. An intersection of plotted paths need not represent bodies at the same time.

## Reproduce

Run these commands from the source root. The first uses the Python standard library to inspect stored data. It checks the link to each candidate, the compressed coordinate payload, the normalized start, the other brake, all neighbouring leg positions and the three mutual distances at each Euler node. The velocities are absent from the drawing, so this check can inspect only their reported residuals.

```sh
python -I atlas/reproduction/paths_check.py
```

For fresh integration, use Python 3.10 or newer with NumPy and a C++17 compiler on Linux or macOS. The builder compiles a library in a temporary directory and uses a single worker. It needs neither a network connection nor interval software.

```sh
python atlas/reproduction/paths.py -o rebuilt.js
python -I atlas/reproduction/paths_check.py rebuilt.js
```

To preserve the uncompressed numerical samples between invocations add `--cache path-to-cache`. Use an empty directory for a fresh run. Do not reuse a cache after changing the integrator or computing environment. The cache is intended only for local experiments with the drawing tolerance. Supply `--replace` to overwrite an existing output. Exact bytes may depend on the compiler, platform and libraries.

## Numerical controls

The [capture routine](paths.cpp) calls the [modified midpoint extrapolation kernel](midpoint.cpp) on each of the two legs of each shooting node. The [Cartesian checker](cartesian.py) reconstructs the launch from the fixed energy and the node coordinates. This avoids extrapolating the entire long orbit from a single rounded start. Sampling uses the finer of the two numerical control profiles, with step factor 0.13 and extrapolation tolerance 2 × 10⁻²³.

The [builder](paths.py) reverses the left flight at each node, changes its velocity signs, undoes the relevant half-turn and permutation, and aligns the labelled edge to the incoming endpoint by a unit rotation. It applies that rotation to both flights. The program checks every position and velocity join, including the two legs at the same Euler node. It also compares the first and last reconstructed triangles with the supplied brakes and measures the speed at both ends. Each of these maximum per-body discrepancies must be at most 3 × 10⁻⁷ in the original shooting units.

Generation requires the sampled crossing word to agree, a sampled minimum distance of at least 10⁻⁷, endpoint dilatation magnitudes at most 2 × 10⁻⁶ and maximum drift in energy, angular momentum and the sums of positions and velocities at most 10⁻¹⁰. The normalized release must agree with the table to within 10⁻⁶. These are numerical consistency criteria.

## Spatial encoding

Each flight of each body is simplified separately by the Douglas–Peucker algorithm, measuring distance to a finite line segment. Every leg endpoint is retained. The default tolerance is 0.0004 times the larger extent of the complete drawing. Each coordinate is rounded on a common 16-bit grid. The maximum distance from a source vertex to its decoded segment must be below the requested tolerance plus 0.000011, in units of the larger extent. This criterion concerns the sampled vertices only. It does not bound the distance to the continuous trajectory.

The [path file](../../site/paths.js) contains an assignment to `window.orbitPaths`. Each record carries the candidate and geometry digests, the common bounds, the body order and diagnostics. Decode the Base64 payload one body at a time, with 2m legs per body. Each leg starts with an unsigned 16-bit point count and contains that many unsigned 16-bit coordinate pairs, all little-endian. Multiply each component by the larger extent divided by 65,535 and add the corresponding lower bound.

---

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
