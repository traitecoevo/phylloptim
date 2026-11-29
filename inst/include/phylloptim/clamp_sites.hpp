// -*-c++-*-
#ifndef PHYLLOPTIM_CLAMP_SITES_HPP_
#define PHYLLOPTIM_CLAMP_SITES_HPP_

#include <cstddef>
#include <memory>
#include <vector>

namespace phylloptim {

// Where this model replaces a value by a bound, or a leaf reaches one, counted.
// The stomatal corner E_s >= 0 is the one bound kept; every other is a refusal at
// the entry point or a smooth form. The corner is counted, not refused, because
// it is part of the model: the value function is C1 there and the argmax has
// one-sided derivatives. The leaf-to-air vapour deficit's floor at the dew point
// is a smooth form, counted where a leaf reaches it, the deficit below
// vpd_leaf_min: below it the leaf would condense, which the model leaves out.
// The floor has two sites: every read below it, which is the search's
// incidence, and the seat a solve leaves the leaf at, which is the state's.
//
// A consumer keeping its own tally folds these in rather than sharing an enum: a
// header-only model cannot depend on the consumer that includes it.
// ⚠️ Append only: a consumer mirrors this list by position.
enum clamp_site {
  // The stomatal flux read as zero where the hydraulic flux falls short of the
  // residual flux: at the operating point only by rounding at the wet bound, but
  // routinely in the derivative probes just wet of it.
  CLAMP_STOMATAL_FLUX = 0,
  // The vapour deficit read below vpd_leaf_min, where a leaf cooled by the
  // energy balance reaches the dew point and the soft floor holds it: every such
  // read, on every candidate a search tries.
  CLAMP_VPD_LEAF_FLOOR,
  // The deficit a solve leaves the leaf with there: once as each solve,
  // replay or prescribed point returns, whatever its kind, and once as the
  // derivative surface places the held coordinates at that point, at any
  // scalar. A restore after a probe counts none. The surface places once per
  // operating_collar or outputs call that is handed no HeldCoords, so a caller
  // sharing one placement between them counts one, a caller sharing none two.
  CLAMP_VPD_LEAF_SEATED,
  CLAMP_SITE_COUNT
};

inline const char* clamp_site_name(int site) {
  switch (site) {
  case CLAMP_STOMATAL_FLUX:          return "stomatal_flux";
  case CLAMP_VPD_LEAF_FLOOR:         return "vpd_leaf_floor";
  case CLAMP_VPD_LEAF_SEATED:        return "vpd_leaf_seated";
  }
  return "unknown";
}

// The tally, behind a shared pointer so a copy still reports: plant copies its
// strategy per cohort and discards it, which would take a plain member's counts
// with it.
//
// The counts are plain integers, so two copies sharing a tally must not solve at
// the same time. A copy that will, on a thread of its own, takes a tally of its
// own first (detach), and its counts are added back afterwards (add).
//
// detach() leaves the old tally to whoever else holds it and starts this one
// empty, so counts only this object held are gone. Assigning one counter to
// another shares the tally again. add() leaves the other tally as it was, and
// adds nothing where the two are already one tally.
struct clamp_counter {
  std::shared_ptr<std::vector<std::size_t>> counts =
    std::make_shared<std::vector<std::size_t>>(CLAMP_SITE_COUNT, 0);

  void note(int site) const { ++(*counts)[site]; }
  std::size_t at(int site) const { return (*counts)[site]; }
  void clear() const { counts->assign(CLAMP_SITE_COUNT, 0); }
  void detach() {
    counts = std::make_shared<std::vector<std::size_t>>(CLAMP_SITE_COUNT, 0);
  }
  void add(const clamp_counter& other) const {
    if (other.counts == counts) {
      return;
    }
    for (std::size_t i = 0; i < counts->size() && i < other.counts->size(); ++i) {
      (*counts)[i] += (*other.counts)[i];
    }
  }
};

}  // namespace phylloptim

#endif
