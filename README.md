# Hard-ball collisions beyond a single packing

**Daniel Duncan** · Independent Researcher · ORCID [0009-0007-4983-5980](https://orcid.org/0009-0007-4983-5980) · [Research website](https://danielduncanresearch.com/)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24597215.svg)](https://doi.org/10.5281/zenodo.24597215) · [CC BY 4.0](LICENSE)

**Keywords** · Hard balls, pinned billiards, tangent cones, elastic collisions, dynamical systems, semi-dispersing billiards, geometry

[Paper (PDF)](ball-collisions.pdf) · [LaTeX source](ball-collisions.tex) · [Verification files](anc/)

## Abstract

At a fixed packing of four equal balls, the tangent cone allows at most seven reflections, even if the approaching contacts are fired in any order. Four moving disks can collide ten times. Inversions for chains and positive subset sums for stars give the upper bound. A change in velocity invisible to the contact normals adds at least 2⌊n/4⌋ collisions to Qiu's planar construction for every n ≥ 4. An m-leaf star attains 2<sup>m</sup> − 1 reflections in its least possible dimension m − 1 among stars with pairwise nonpositive leaf dot products. Moving trajectories reach at least 2<sup>n−1</sup> + 1 in dimension n − 2 for every n ≥ 4. Interval replay gives nineteen collisions for five balls and fifty-two for seven in three dimensions.

## Main results

**Theorem 1.** Over all packings of four equal balls in ℝ<sup>d</sup>, d ≥ 2, the maximum number of pinned firings is seven. The same maximum holds for regular timed paths in a single tangent cone. For a contact chain of n equal balls in any dimension, the sharp bound in both models is n(n − 1)/2.

**Theorem 2.** For every n ≥ 4, MaxCol(n, 2) ≥ N<sub>n−1</sub> + 2⌊n/4⌋, where N<sub>n−1</sub> is Qiu's planar count. In particular, four moving disks reach at least nine collisions analytically (and ten by interval-verified replay).

**Theorem 3.** For m ≥ 2, an m-leaf star with pairwise nonpositive leaf dot products attains 2<sup>m</sup> − 1 timed reflections in ℝ<sup>m−1</sup>, and this is the least dimension for attaining that count in this class. For n ≥ 4, MaxCol(n, n − 2) ≥ 2<sup>n−1</sup> + 1.

## Reproducing the verification

Python 3.10 or newer and `python-flint` 0.9.0.

```sh
python -m pip install python-flint==0.9.0
```

Run from the repository root.

```sh
cd anc
python -B verify.py
```

A successful run prints `Rational cone star: 15 reflections` and reports the counts and elapsed seconds for 15 trajectory replays. The expected counts include 10 for 4 disks, 1,203 for 16 disks, and 19 and 52 for the two three-dimensional examples.

## Repository contents

| File | Contents |
| --- | --- |
| [ball-collisions.pdf](ball-collisions.pdf) · [ball-collisions.tex](ball-collisions.tex) | Manuscript and LaTeX source |
| [anc/verify.py](anc/verify.py) | Checks the rational cone star for Theorem 3 and replays the planar and spatial examples |
| [anc/trajectories.json](anc/trajectories.json) | Exact initial states and prescribed collision sequences for the 15 examples |

## Citation

Cite the [Zenodo version of the manuscript](https://doi.org/10.5281/zenodo.24597215). Verification code and data are also covered by [CC BY 4.0](LICENSE).

```bibtex
@misc{duncan2026hardballs,
  author       = {Duncan, Daniel},
  title        = {{Hard-ball collisions beyond a single packing}},
  year         = {2026},
  month        = nov,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24597215},
  url          = {https://doi.org/10.5281/zenodo.24597215},
  keywords     = {Hard balls, pinned billiards, tangent cones, elastic collisions, dynamical systems, semi-dispersing billiards, geometry},
  copyright    = {Creative Commons Attribution 4.0 International}
}
```

## Related work by the author

[Stable billiard orbits on the 112.5° line](https://github.com/Vexpatrix/barrier-112-5-billiards) · [Stable billiard orbits at the flat corner](https://github.com/Vexpatrix/ultra-obtuse-billiards) · [A fourteen-point Gömböc and a mono-monostatic wire frame](https://github.com/Vexpatrix/point-mass-gomboc)
