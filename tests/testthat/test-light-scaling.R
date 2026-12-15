# The leaf is homogeneous of degree one in light and everything it holds per
# unit leaf area. A leaf at a fraction f of some light gives the same c_i and
# potentials, and f times the fluxes, as a leaf at the full light whose
# capacities, conductances and hydraulic cost are all 1/f as large.
#
# A model of a crown depends on this. One solve at a crown's mean light then
# stands exactly for a crown whose capacity and conductance are distributed in
# proportion to light, which is how plant's TF24 reads its mean-light crown. A
# per-area term that does not scale this way ends that reading; these tests
# fail for one that is active at the settings they use.
#
# The identity needs a fixed leaf temperature: with the energy balance on,
# temperature follows absorbed light and no scaling of the traits restores it.
#
# The set scaled is TF24_floor's. Another curve's cost parameters would join it.

FULL_PPFD <- 1800
STEM_CONDUCTANCE <- 3.14e-05
ROOT_RESISTANCE <- 1500
PER_AREA_TRAITS <- c("vcmax_25", "jmax_25", "R_d_25", "g_min", "TF24_cost_scale")

# The identity is exact in the equations; the solves stop at a tolerance, which
# is what this bound allows for.
SOLVE_FLOOR <- 1e-9

traits_divided_by <- function(traits, fraction, names = PER_AREA_TRAITS) {
  for (n in names) traits[[n]] <- traits[[n]] / fraction
  traits
}

# Largest relative difference between a leaf at `fraction` of the light and
# `fraction` times a leaf at the full light: the potentials and c_i compared as
# they are, the fluxes after scaling.
worst_scaling_error <- function(shaded, sunlit, fraction,
                                intensive = c("ci", "psi_leaf"),
                                fluxes = c("A", "E", "profit", "hydraulic_cost")) {
  same <- vapply(intensive, function(n) abs(sunlit[[n]] / shaded[[n]] - 1),
                 numeric(1))
  scaled <- vapply(fluxes,
                   function(n) abs(fraction * sunlit[[n]] / shaded[[n]] - 1),
                   numeric(1))
  max(same, scaled)
}

test_that("TF24_floor scales with light on the leaf route", {
  traits <- leaf_traits(g_min = 0.005)
  for (psi in c(0.1, 1.5)) for (fraction in c(0.5, 0.05)) {
    shaded <- leaf_solve(psi_soil = psi, PPFD = FULL_PPFD * fraction,
                         leaf_specific_conductance_max = STEM_CONDUCTANCE,
                         traits = traits, route = "leaf")
    sunlit <- leaf_solve(psi_soil = psi, PPFD = FULL_PPFD,
                         leaf_specific_conductance_max =
                           STEM_CONDUCTANCE / fraction,
                         traits = traits_divided_by(traits, fraction),
                         route = "leaf")
    expect_lt(worst_scaling_error(shaded, sunlit, fraction), SOLVE_FLOOR)
  }
})

# A leaf on the collar route, plant's, with a series resistance from soil to
# collar. `held` names members of the scaled set to leave at their values.
collar_scaling_error <- function(psi, fraction, held = character()) {
  scale_of <- function(name) if (name %in% held) 1 else fraction
  traits <- leaf_traits(g_min = 0.005)
  shaded <- leaf_solve(psi_soil = psi, PPFD = FULL_PPFD * fraction,
                       leaf_specific_conductance_max = STEM_CONDUCTANCE,
                       root_network = series_resistance(ROOT_RESISTANCE),
                       traits = traits, route = "collar")
  sunlit <- leaf_solve(psi_soil = psi, PPFD = FULL_PPFD,
                       leaf_specific_conductance_max =
                         STEM_CONDUCTANCE / scale_of("stem conductance"),
                       root_network = series_resistance(
                         ROOT_RESISTANCE * scale_of("root resistance")),
                       traits = traits_divided_by(
                         traits, fraction, setdiff(PER_AREA_TRAITS, held)),
                       route = "collar")
  worst_scaling_error(shaded, sunlit, fraction,
                      intensive = c("ci", "psi_leaf", "collar"))
}

test_that("TF24_floor scales with light on the collar route", {
  # The soil-to-collar resistance is per unit leaf area too, so it scales with
  # the rest.
  for (psi in c(0.1, 1.5)) for (fraction in c(0.5, 0.05)) {
    expect_lt(collar_scaling_error(psi, fraction), SOLVE_FLOOR)
  }
})

test_that("every member of the scaled set is needed", {
  # The check that the bound above can fail: leave any one member at its value
  # and the leaf at the lower light is no longer the scaled leaf, by percent.
  for (held in c(PER_AREA_TRAITS, "stem conductance", "root resistance")) {
    expect_gt(collar_scaling_error(psi = 1, fraction = 0.2, held = held), 1e-2)
  }
})

test_that("TF24_floor scales with light over a layered soil", {
  # Root carbon per unit leaf area sets every resistance of the network, so
  # dividing it by the fraction scales the network. Both profiles are ones the
  # leaf opens on: a leaf that declines to open has fluxes near zero, and their
  # ratio tests nothing.
  depth <- list(c(0.2, 0.6, 1.2))
  root_carbon <- c(0.5, 0.3, 0.1)
  traits <- leaf_traits(g_min = 0.005)
  for (psi in list(c(0.2, 0.3, 0.4), c(1.5, 0.8, 0.4))) {
    for (fraction in c(0.5, 0.05)) {
      shaded <- leaf_solve(psi_soil = list(psi), PPFD = FULL_PPFD * fraction,
                           soil_depth = depth,
                           leaf_specific_conductance_max = STEM_CONDUCTANCE,
                           root_network =
                             root_network_from_carbon(root_carbon, depth[[1]]),
                           traits = traits,
                           supply = leaf_supply_multilayer(), route = "collar")
      sunlit <- leaf_solve(psi_soil = list(psi), PPFD = FULL_PPFD,
                           soil_depth = depth,
                           leaf_specific_conductance_max =
                             STEM_CONDUCTANCE / fraction,
                           root_network = root_network_from_carbon(
                             root_carbon / fraction, depth[[1]]),
                           traits = traits_divided_by(traits, fraction),
                           supply = leaf_supply_multilayer(), route = "collar")
      expect_gt(shaded$A, 1)
      expect_lt(worst_scaling_error(shaded, sunlit, fraction,
                                    intensive = c("ci", "psi_leaf", "collar")),
                SOLVE_FLOOR)
    }
  }
})
