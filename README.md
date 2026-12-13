Arepo_SOLAS version
====================

Modified from the AREPO public version for the SOLAS project.

On top of the public release it adds a stellar evolution and feedback model in which winds,
supernovae and radiation are all drawn from one set of stellar evolutionary tracks, an on-the-fly
ray-tracing radiative transfer module that runs on the Delaunay connectivity of the Voronoi mesh,
non-equilibrium chemistry and cooling through a modified GRACKLE, feedback-aware timestep limiters,
and a domain decomposition that balances the extra work channels. 

Details of the physical models implemented can be found on the [wiki](https://github.com/mnickolas1/arepo_solas/wiki).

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
