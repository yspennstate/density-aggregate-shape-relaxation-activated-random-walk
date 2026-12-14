# Density, aggregate shape and relaxation for activated random walk

Yitzchak Shmalo, December 2026.

For symmetric activated random walk, we derive several consequences of convergence of the stationary density on wired cubes to the infinite-volume critical density ρ_c. On finite lattice sets with sufficiently small boundary fraction, stationary density and the driven mass curve have exponentially small probabilities of a fixed error, at volume scale. In dimensions d ≥ 2, the sites visited by m particles released at the origin fill an asymptotic ball of volume m/ρ_c, and the rescaled sleepers have density ρ_c in this ball. We obtain a quadrature inequality for distributed sources. On cubes in d ≥ 4, after any fixed positive number of additions per site from empty, observations at O(log L) sites suffice to distinguish the configuration from stationarity with vanishing error, even after the density has reached its plateau. The distinguishing test is independent of the cube hypothesis. A separate argument on the line gives almost sure activity at the critical density for independent Poisson input.

## Files

- `density-aggregate-shape-relaxation-activated-random-walk.tex`, `.pdf`: the paper.
- `finite_check.py`: exact rational checks of the single-site and pair observable identities on the killed four-dimensional cube of side two (Python 3 with SymPy). Run `python finite_check.py`.
- `finite_check.txt`: its output.

The stationary cube limit used as an input is proved in Y. Shmalo, *The density and hockey-stick limits for activated random walk on lattice cubes*, Zenodo (2026), https://doi.org/10.5281/zenodo.25144946.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25151397 (all versions); current version https://doi.org/10.5281/zenodo.25160414
