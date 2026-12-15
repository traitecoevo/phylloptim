# The leaf is homogeneous of degree one in light and everything it holds per
# unit leaf area. A leaf at a fraction E of some light gives the same c_i and
# potentials, and E times the fluxes, as a leaf at the full light whose
# capacities, conductances and hydraulic cost are all 1/E as large.
#
# A model of a crown depends on this. One solve at a crown's mean light then
# stands exactly for a crown whose capacity and conductance are distributed in
# proportion to light, which is how plant's TF24 reads its mean-light crown. A
# term added to the leaf per unit area that does not scale this way ends that
# reading, and this file is where it shows.
#
# The identity needs a fixed leaf temperature: with the energy balance on,
# temperature follows absorbed light and no scaling of the traits restores it.

FULL_PPFD <- 1800
STEM_CONDUCTANCE <- 3.14e-05
ROOT_RESISTANCE <- 1500
PER_AREA_TRAITS <- c("vcmax_25", "jmax_25", "R_d_25", "g_min", "TF24_cost_scale")

traits_divided_by <- function(traits, E, names = PER_AREA_TRAITS) {
  for (n in names) traits[[n]] <- traits[[n]] / E
  traits
}

# Largest relative difference between a leaf at E times the light and E times a
# leaf at the full light, over the intensive outputs and the scaled fluxes.
worst_scaling_error <- function(shaded, sunlit, E, intensive, fluxes) {
  same <- vapply(intensive, function(n) abs(sunlit[[n]] / shaded[[n]] - 1),
                 numeric(1))
  scaled <- vapply(fluxes, function(n) abs(E * sunlit[[n]] / shaded[[n]] - 1),
                   numeric(1))
  max(same, scaled)
}

test_that("TF24_floor scales with light on the leaf route", {
  traits <- leaf_traits(g_min = 0.005)
  for (psi in c(0.1, 1.5)) for (E in c(0.5, 0.05)) {
    shaded <- leaf_solve(psi_soil = psi, PPFD = FULL_PPFD * E,
                         leaf_specific_conductance_max = STEM_CONDUCTANCE,
                         traits = traits, route = "leaf")
    sunlit <- leaf_solve(psi_soil = psi, PPFD = FULL_PPFD,
                         leaf_specific_conductance_max = STEM_CONDUCTANCE / E,
                         traits = traits_divided_by(traits, E), route = "leaf")
    expect_lt(worst_scaling_error(shaded, sunlit, E, c("ci", "psi_leaf"),
                                  c("A", "E", "profit", "hydraulic_cost")),
              1e-12)
  }
})

test_that("TF24_floor scales with light on the collar route", {
  # plant's route. The soil-to-collar resistance is per unit leaf area too, so
  # it scales with the rest.
  traits <- leaf_traits(g_min = 0.005)
  for (psi in c(0.1, 1.5)) for (E in c(0.5, 0.05)) {
    shaded <- leaf_solve(psi_soil = psi, PPFD = FULL_PPFD * E,
                         leaf_specific_conductance_max = STEM_CONDUCTANCE,
                         root_network = series_resistance(ROOT_RESISTANCE),
                         traits = traits, route = "collar")
    sunlit <- leaf_solve(psi_soil = psi, PPFD = FULL_PPFD,
                         leaf_specific_conductance_max = STEM_CONDUCTANCE / E,
                         root_network = series_resistance(ROOT_RESISTANCE * E),
                         traits = traits_divided_by(traits, E), route = "collar")
    expect_lt(worst_scaling_error(shaded, sunlit, E,
                                  c("ci", "psi_leaf", "collar"),
                                  c("A", "E", "profit", "hydraulic_cost")),
              1e-12)
  }
})

test_that("TF24_floor scales with light over a layered soil", {
  # Root carbon per unit leaf area sets every resistance of the network, so
  # dividing it by E scales the network. The layered collar solve iterates, so
  # the identity holds to its tolerance and not to rounding.
  depth <- list(c(0.2, 0.6, 1.2))
  root_carbon <- c(0.05, 0.03, 0.01)
  for (psi in list(c(0.2, 0.3, 0.4), c(2.0, 1.0, 0.5))) for (E in c(0.5, 0.05)) {
    shaded <- leaf_solve(psi_soil = list(psi), PPFD = FULL_PPFD * E,
                         soil_depth = depth,
                         leaf_specific_conductance_max = STEM_CONDUCTANCE,
                         root_network = root_network_from_carbon(root_carbon,
                                                                 depth[[1]]),
                         supply = leaf_supply_multilayer(), route = "collar")
    sunlit <- leaf_solve(psi_soil = list(psi), PPFD = FULL_PPFD,
                         soil_depth = depth,
                         leaf_specific_conductance_max = STEM_CONDUCTANCE / E,
                         root_network = root_network_from_carbon(root_carbon / E,
                                                                 depth[[1]]),
                         traits = traits_divided_by(leaf_traits(), E),
                         supply = leaf_supply_multilayer(), route = "collar")
    expect_lt(worst_scaling_error(shaded, sunlit, E,
                                  c("ci", "psi_leaf", "collar"),
                                  c("A", "E", "profit")),
              1e-7)
    expect_lt(max(abs(E * unlist(sunlit$uptake) / unlist(shaded$uptake) - 1)),
              1e-7)
  }
})

test_that("a per-area quantity left unscaled breaks the identity", {
  # The check that the tolerances above can fail: hold one member of the set
  # and the leaf at mean light is no longer the scaled leaf, by percent.
  E <- 0.2
  shaded <- leaf_solve(psi_soil = 1, PPFD = FULL_PPFD * E,
                       leaf_specific_conductance_max = STEM_CONDUCTANCE,
                       route = "leaf")
  for (held in c("TF24_cost_scale", "R_d_25")) {
    traits <- traits_divided_by(leaf_traits(), E,
                                setdiff(PER_AREA_TRAITS, held))
    sunlit <- leaf_solve(psi_soil = 1, PPFD = FULL_PPFD,
                         leaf_specific_conductance_max = STEM_CONDUCTANCE / E,
                         traits = traits, route = "leaf")
    expect_gt(abs(E * sunlit$A / shaded$A - 1), 1e-2)
  }
})
