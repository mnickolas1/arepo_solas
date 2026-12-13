Arepo_SOLAS version
====================

Modified from the AREPO public version for the SOLAS project.

On top of the public release it adds a stellar evolution and feedback model in which winds,
supernovae and radiation are all drawn from one set of stellar evolutionary tracks, an on-the-fly
ray-tracing radiative transfer module that runs on the Delaunay connectivity of the Voronoi mesh,
non-equilibrium chemistry and cooling through a modified GRACKLE, feedback-aware timestep limiters,
and a domain decomposition that balances the extra work channels. The mesh construction,
hydrodynamics and gravity solver of public AREPO are unchanged. It is aimed at high resolution:
star-by-star simulations of clusters and giant molecular clouds at one end, isolated galaxies with
stellar-population star particles at the other.

Details of the physical models implemented can be found in this [high level description](https://github.com/solas-sims/arepo_solas/wiki/Code) and in [these technical details](https://github.com/solas-sims/arepo_solas/wiki/Parameters).

What it adds
============

| Component | Main flags | Source |
|---|---|---|
| Star particle framework | `STARS`, `STAR_PARTICLES=0\|1\|2` | `src/stars/star.c`, `star_particle.c` |
| Feedback tables and interpolation | derived `STAR_FEEDBACK_ACTIVE` | `src/stars/star_tables.c`, `star_interpolation.c` |
| Winds and supernovae | `WIND`, `SUPERNOVAE`, or `STAR_FEEDBACK` | `src/stars/star_feedback.c` |
| Radiative transfer | `RADIATION`, or the four channels individually | `src/stars/star_radiation*.c` |
| Chemistry and cooling | `COOLING`, `USE_GRACKLE`, `GRACKLE_CHEMISTRY`, `METALS` | `src/cooling/` |
| Star formation | `USE_SFR`, `AGORA_SF`, `JEANS_SF`, `INDIVIDUAL_STAR_BY_STAR_FORMATION` | `src/star_formation/` |
| Timestep limiters | `TIMESTEP_LIMITER`, `RT_TIMESTEP`, `RT_LONG_TIMESTEP` | `src/time_integration/`, `src/stars/star_update.c` |

Requirements
============

MPI, GSL, GMP, HDF5, and the SOLAS fork of GRACKLE, which also pulls in `gfortran` and `quadmath`.
The Makefile expects GRACKLE under `$HOME/Codes/grackle`; adjust `GRACKLE_INCL` and `GRACKLE_LIB`
for another location. FFTW is needed only with `PMGRID`, `hwloc` only with `IMPOSE_PINNING`.

Building and running
====================

Copy the templates, choose a `SYSTYPE`, and build:

```bash
cp Template-Config.sh Config.sh
cp Template-Makefile.systype Makefile.systype
make
```

`check.py` runs over the sources to catch options that are used but not declared; options
deliberately absent from `Template-Config.sh` are listed in `defines_extra`. The SOLAS options are
collected under the *SOLAS additions* heading of `Template-Config.sh`, and the Makefile enforces the
dependencies between them.

Besides the initial conditions, a feedback run needs the stellar feedback tables (`StarTablesFile`)
and the CLOUDY metal cooling tables shipped with GRACKLE (`GrackleDataFile`). `AGORA/Config.sh` and
`AGORA/param.txt` are a complete worked example: an isolated Milky Way-mass disc with winds,
supernovae, all four radiation channels, a long radiation timestep and measured domain weights.

Related repositories
====================

- [grackle](https://github.com/mnickolas1/grackle) — the modified chemistry and cooling library this
  code links against.
- [stellar_feedback_support](https://github.com/mnickolas1/stellar_feedback_support) — builds the
  stellar feedback tables read through `StarTablesFile`, and the band-averaged opacities compiled
  into the radiative transfer module.

How to contribute
=================

1. Fork from or create a `new branch` at the [official repository](https://github.com/solas-sims/arepo_solas).
2. Make your changes in a new, appropriately named branch (e.g. `starformation` or `bh_feedback`).
    * All git commit messages should loosely follow the [standard format outlined here](http://tbaggery.com/2008/04/19/a-note-about-git-commit-messages.html).
    * Ensure your new code is commented enough so that others can understand what it's doing. If possible, update the [wiki](https://github.com/solas-sims/arepo_solas/wiki) as well.
3. Issue a [pull request](https://help.github.com/en/articles/about-pull-requests) to the official repository.

### IMPORTANT

1. Direct pushes to the `main` have been disabled; one has to merge through a PR. Code review is not enforced but having a PR will help you check whether you had inadvertently changed something.
2. Delete stale branches after merging.
