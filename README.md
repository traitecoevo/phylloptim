# phylloptim

phylloptim models a leaf's gas exchange with the plant's water supply made explicit. Farquhar-von Caemmerer-Berry photosynthesis is coupled to a soil-to-root-to-stem-to-leaf water path with Weibull vulnerability curves, and the stomata settle wherever an optimality model says the leaf does best, so stomatal closure under drought is derived rather than fitted. The model is a set of C++ headers with an R interface on top, and one solve takes a few microseconds.

## Who it is for

- **Ecophysiologists comparing stomatal optimality models.** Nine of them (TF24, ProfitMax, Cowan-Farquhar, Joshi-Stocker, CMax, SOX, JW26, least-cost and TF24_floor) are solved by one optimiser at identical drivers, with Medlyn's empirical model alongside.
- **Anyone fitting leaf or hydraulic traits to data with gradients**: Hamiltonian MCMC, multilevel models that pool across individuals or species, and optimisations over many parameters, all of which need exact gradients of the solved operating point rather than finite differences of a nested root-find.
- **Modellers who need a leaf inside a larger model.** [plant](https://github.com/traitecoevo/plant) runs it inside every TF24 plant, and because the headers need no R, a C++ program or a Python extension can use them too.

## Why this and not another leaf package

`plantecophys`, `tealeaves` and `bigleaf` are stronger on empirical stomatal models and leaf energy balance, and `plantecophys` ships ready-made fits such as A-Ci curves. phylloptim is the one to use when the hydraulic path matters or a fit needs gradients. Among them it alone has an explicit root and stem architecture with an optimality solve, and runs several optimality models side by side under one solver. It also returns exact gradients of every solved output at a few microseconds a solve, where the others difference or grid-search, so Hamiltonian MCMC, multilevel models and fast fits over many parameters become practical. And it is built to be called millions of times from inside another model. [COMPARISON.md](COMPARISON.md) compares them feature by feature.

## Install

```r
install.packages("pak")
pak::pak(c("traitecoevo/odelia", "traitecoevo/phylloptim"))
```

odelia is named as well because it is not on CRAN, and phylloptim compiles against its headers. If you use plant, install plant instead, which brings the phylloptim it was built against.

## Quickstart

```r
library(phylloptim)

# One operating point: soil water potential (a positive magnitude, MPa) and light
leaf_solve(psi_soil = 2, PPFD = 900)

# A drought response is one vectorised call, here under two of the nine models
psi <- seq(0.5, 5, length.out = 20)
tf24 <- leaf_solve(psi_soil = psi, PPFD = 900)
cf77 <- leaf_solve(psi_soil = psi, PPFD = 900, model = "CF77")
cbind(psi, gc_TF24_floor = tf24$gc, gc_CF77 = cf77$gc)

# Exact derivatives of the operating point with respect to traits
leaf_gradient(psi_soil = 2, PPFD = 900, pars = c("vcmax_25", "stem_P50"))$gradient
```

Each row of `leaf_solve()` is a solved operating point: assimilation `A`, conductance `gc`, leaf water potential `psi_leaf`, the marginal cost of water `lambda`, and more. Traits are set with `leaf_traits()` and solver settings with `leaf_control()`.

## Where to go next

- [The models](vignettes/the-models.Rmd) (`vignette("the-models")`): what is being solved, the nine models side by side, and why the marginal cost of water is their common currency. Start here.
- [Leaf gas exchange from R](vignettes/phylloptim.Rmd): the tour of the R interface, including what each call costs.
- [Fitting](vignettes/fitting.Rmd): a calibration with the exact gradients.
- [Using phylloptim from C++](vignettes/cpp-interface.Rmd): the headers without R, from C++, Python or another R package; and [the derivative surface](vignettes/derivative-surface.Rmd), for a model that differentiates through the leaf.
- [NEWS.md](NEWS.md): what changed in each release and whether results moved.

## Part of the plant family

phylloptim is one of a family of packages around [plant](https://github.com/traitecoevo/plant), a model of forest demography: [odelia](https://github.com/traitecoevo/odelia) solves its differential equations and phylloptim supplies its leaf. The [overstorey](https://traitecoevo.github.io/overstorey/) site has the guides and theory for the family. To ask a question, report a problem or propose a change, see the family's [contributing guide](https://github.com/traitecoevo/plant-meta/blob/main/CONTRIBUTING.md).

## Citation and licence

`citation("phylloptim")` gives the reference. phylloptim is licensed AGPL (>= 3), inherited from plant.
