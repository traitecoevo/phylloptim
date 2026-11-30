# phylloptim 0.42.4

- A leaf supplied again at another air pressure now forms its Michaelis constant at that pressure. With the leaf temperature, O2 and traits unchanged it kept the `km` of the first pressure it saw, because the cache of temperature-dependent parameters was not keyed on `atm_kpa` (#293).
- That moves results for one `Leaf` reused across air pressures with the energy balance and thermal damage off: `leaf_solve()` at its default `reuse = TRUE` over rows that differ in `atm_kpa`, or `set_drivers()` again on the same leaf. At `psi_soil = 1` and `leaf_solve()`'s other defaults a row at 90 kPa after one at 101.3 was 1.5% low in assimilation, and one at 70 kPa 5% low.
- A leaf solved with the energy balance on, then switched off (`use_energy_balance_`) and supplied the same drivers, now re-forms those parameters at the air temperature. It kept the ones from the last leaf temperature the solve tried: 19% low in assimilation for a leaf 2.7 C above air at 30 C.
- A `set_physiology()` refused for an unset `R_d_25`, or for a thermal cost with `T50` not above `Tcrit`, no longer leaves the cache valid over the parameters it had half written.
- A leaf supplied once, the gradients and the golden files do not move.

# phylloptim 0.42.3

- `Leaf::detach_clamp_counts()` gives a copied leaf a clamp tally of its own, where it otherwise counts into the tally of the leaf it was copied from, and `Leaf::add_clamp_counts()` adds another leaf's counts to this one's. The shared tally is not synchronised, so a caller solving copies on several threads detaches each and adds its counts back (#291, traitecoevo/plant#903). No result moves.

# phylloptim 0.42.2

- The uptake's slope in the collar is analytic at a layer's gravity balance, where the uptake is smooth; `duptake_dpsi` reports NaN only at a zero collar and at equal potentials outside the quadrature arm (#288).
- A shut leaf whose wet bound sits on a single conducting layer's balance now reports `lambda_emergent`, where it reported NaN: 80 psi_leaf golden rows, each within 2.3e-13 of the same point on one layer and 2.3e-12 on three. Nothing else moves.

# phylloptim 0.42.1

- A rooted layer's uptake no longer reads exactly zero in a 1e-8 MPa band around its gravity balance; the general formula, which passes smoothly through zero, carries the balance too. Inside the band, a shut leaf's zero-uptake collar was wherever the root-find stopped, and its step in from there drew no flow or some as rounding fell (hazard 19). The tape never had the band, so forward and tangent differed there too (#286).
- Results move where the collar sits at a layer's balance, which in the golden grid is a layered supply with one layer at its soil bound (the single-layer and three-layer grids are bit-identical). There a leaf's near-zero quantities (conductance, flux, hydraulic cost) move by up to 3.5e-3 relative, assimilation by under 1e-6, and profit by under 1e-6 except on LeastCost at beta 2 (up to 1.7e-3). The open leaf's wet bound now stops at its bracket tolerance rather than on an exact zero, so a point placed from it moves more: the golden quarter-way points by up to 2e-3 in profit and 3e-4 in assimilation. Interior solves move at rounding level, and the recorded gradients by at most 1.3e-10.

# phylloptim 0.42.0

- With the energy balance on, the leaf-to-air vapour deficit's floor at the dew point is smooth: `vpd_leaf_min + w softplus((d - vpd_leaf_min) / w)` at `w = vpd_leaf_floor_width` (0.005 kPa), in place of `max(d, vpd_leaf_min)`. The hard floor was a kink in the marginal profit. An optimum could sit on it over a range of drivers, and the derivative surface's collar row there was wrong: 0.007 against a re-solve's zero. `Leaf::leaf_vpd_slope_at` is the deficit's slope in leaf temperature (#284, traitecoevo/plant#819).
- Results move only for a leaf whose deficit is between 0.18 kPa below the floor and 0.19 above it, about a kelvin either side of its dew point. The golden files are bit-identical, and so is plant's TF24 default baseline. Off the energy balance nothing moves.
- The boundary layer's soft floor under its split of the CO2 path, `bl_co2_split_floor_width`, is 0.05 rather than 0.01. At the narrower width the floor's band was stiff: a leaf driven onto it gave plant's TF24f tracked collar a rate Jacobian of -730 per year against steps of 0.007 yr, and the stand gradient diverged (traitecoevo/plant#819: 15 relative at 5 years; at this width under 3e-8 at 1 to 5 years). Every energy-balance leaf moves: the split by at most 2.1e-8 at a physical point, a solved leaf's conductance by up to 1.8e-7 and its profit and fluxes by up to 4e-8 (the psi_leaf optima golden is regenerated; the other golden files do not move). `stom_cond_H2O()` and `boundary_layer_split_slope_at` invert the floor exactly, on the floor too, where they used to assume the plain series, and the slope's refusal reads a fixed d of 0.4 rather than 30 widths.
- `vpd_leaf_floor` and `vpd_leaf_seated` still count a deficit below `vpd_leaf_min`; a seated deficit is no longer exactly `vpd_leaf_min`.

# phylloptim 0.41.0

- A rooted layer's potential is no longer a kink in the uptake. A layer's mean root conductivity over a span shorter than 2e-3 MPa, and than 1e-2 of the span's lower potential, is Simpson's rule on the integral's slope rather than the difference of two reads of the integral over the span. That difference lost the digits the span was short of, and the mean's derivative in the collar and the soil lost them twice: 6x wrong at a span of 1e-8 MPa, 9% at 1e-7 and 1e-3 at 1e-6, against a long-double reference at the default curve. The marginal profit was noisy within micro-MPa of a layer's potential for the same reason. plant's TF24f stand gradient took those rows wherever a stage landed near a layer, and was 1.7% wrong on its test stand (traitecoevo/plant#871). A span past the end of the curve conducts nothing, as before.
- `duptake_dpsi` and the one-pass walk return the slope, not NaN, with the collar on a layer's potential; NaN stays at a zero collar, and at equal potentials or a gravity balance outside the quadrature's span.
- `marginal_slope_at`'s position stencil is a central difference at every collar; probes no longer keep clear of a layer's potential, and `Leaf::marginal_kink_clearance` is gone. A TF24f gradient it used to refuse, where no stencil kept clear, now answers.
- Golden files move at rounding level only: 32 cells in 4 of 672 operating points (worst 1.1e-13 relative) and 34 cells in 6 of 27360 psi_leaf rows (worst 1.6e-14). Primitives are bit-identical.

# phylloptim 0.40.3

- At a kink in the uptake, the collar gradient differences the uptake rather than the leaf potential, keeping the stem's slopes analytic. Within a step of the continuity root the old difference asked for a leaf potential the stem could not carry and threw; a run that retries the step moved on, but plant's invasion replay, which cannot, died on it (#282).
- Results move only at such a kink: the golden files are bit-identical, and a plant TF24 stand that reached one moved its fitness by 2e-6.

# phylloptim 0.40.2

- The vapour deficit's floor has a second clamp site, `vpd_leaf_seated`, appended after `vpd_leaf_floor`: the deficit a solve leaves the leaf with at `vpd_leaf_min`, counted once as each solve, replay or prescribed point returns, whatever its kind, and once as the derivative surface places the held coordinates at that point. A restore after a probe (the curvature's, `marginal_slope_at`'s) puts back a point already counted and counts none, so an interior and a boundary seat each count one on the solve and one on the surface; a caller that hands the surface no `HeldCoords` to share between `operating_collar` and its outputs call places twice and counts two. `vpd_leaf_floor` keeps counting every read that floors, on every candidate a search tries, which on plant's robustness sweep ran about a thousand times the number of solves that seated a leaf there; a consumer reporting how often a leaf reached the dew point reads the new site. For C++ users `CLAMP_SITE_COUNT` is 3; a consumer mirroring the list by position picks the site up by appending. No number moves (#278).

# phylloptim 0.40.1

- `set_physiology` refuses a negative `leaf_specific_conductance_max` by name. With the energy balance on, it used to refuse the leaf temperature range that conductance implied. Zero is still seated: a leaf with no stem shuts. No number moves (traitecoevo/plant#832).
- The leaf temperature range refusal names its ends coldest first, whichever order they reach it in. It used to label a reversed pair's hot end as the cold one.

# phylloptim 0.40.0

- `Leaf::marginal_slope_at<K>(psi, a, b, coordinate)` is the one difference of the marginal profit's slope in the collar. In the potential (`SlopeCoordinate::Potential`) it is the curvature's stencil, and `profit_curvature_at_collar` is now that call. In the collar's logit position between the interval's ends a and b (`SlopeCoordinate::Position`), its probes keep 3e-6 MPa clear of every rooted layer's potential, where uptake has a kink, and never straddle one. Either leaves the leaf as it found it.
- plant's TF24f takes its tracked collar's slope from it rather than from a copy of the stencil (traitecoevo/plant#822). `Leaf::collar_at_position` is the position's collar.
- No number moves: the curvature is bit-identical, and the golden files do not move (#276).

# phylloptim 0.39.0

- A caller of the derivative surface can share work it repeated. `profit_curvature_at_collar` puts the leaf back on the bracket it already holds, rather than preparing it again, wherever that bracket is not a search's provisional first one, as after a replay. `place_held_coords` places the held coordinates at a prescribed collar, so that the marginal there and `billed_outputs_at` read one placement. `operating_collar` takes the interior curvature floor as an argument, defaulting to `Leaf::interior_curvature_floor`. The vapour deficit's floor at `vpd_leaf_min` is counted as a clamp site, `vpd_leaf_floor`, so a consumer can see where a leaf reached the dew point. No number moves (#275).
- In plant, a TF24 stand gradient takes about 7% fewer instructions with these, and a TF24f one about 6%.

# phylloptim 0.38.0

- The root-finders are odelia's (`odelia::root`, odelia 0.11.2), and `uniroot.hpp` is gone. Its `util::uniroot`, `util::uniroot_smooth` and `util::uniroot_smooth_bracket` become `util::bisect`, `util::toms748` and `util::toms748_bracket`, with the same arguments; each call keeps its method, so no number moves. The `DESCRIPTION` credit for `uniroot.hpp` goes with the file.
- A root-find is refused when its final bracket still misses the tolerance, not when it has used `max_iterations`: one converging on its last allowed iteration now returns, and a bisection that stopped short of the tolerance is refused. The refusal is still infeasible with code `root_find_iterations`, its message now `did not converge` with odelia's reason. A bracket with no sign change is odelia's `BracketError`, a `std::domain_error`: what Boost's TOMS748 raised, where Boost's bisection raised a `std::runtime_error`. The one bisection, the Medlyn ci solve, catches `std::exception`, so it sees either.
- Needs odelia 0.11.2, which carries the root-finders.

# phylloptim 0.37.0

- With the energy balance on, transpiration may cool a leaf at most 25 K below its temperature when shut. `set_physiology` checks the leaf temperature range up to that flux rather than up to the stem's limit `k_max G(inf)`, so a short, well-plumbed leaf is no longer refused for a temperature below the Tetens pole (traitecoevo/plant#785, #267).
- An optimum on the limit is `"boundary-cold"`, for which the trait gradient is `"no-gradient"` for now; a prescribed point past it is refused. ProfitMax still normalises over the stream to `psi_crit`, and refuses by name a leaf whose stream there reaches the pole.
- Results move only where the stem could cool a leaf more than 25 K, a well-plumbed leaf in hot, still air; the golden files do not move.

# phylloptim 0.36.0

- **Breaking:** the trait gradient is one forward pass of the derivative surface, on every curve, both routes, both supplies and with the thermal-damage layer on. `leaf_gradient()` and `leaf_gradient_batch()` lose `method`, `step`, `stationarity_tol` and `fast_stem_curve`, and their results lose `method` and `stationarity`, with no aliases: there is no difference to tune and no fallback to choose. A gradient costs the same whatever `pars` asks for.
- Rows agree with a difference of the whole solve to its own precision: the referee's worst row falls from 5e-4 to 5e-5. Most recorded gradients move by less than 1e-6 relative; the few that move more are rows near zero, or rows where the old difference was the one in error. A pinned optimum's rows are its bound's, exact where they were a difference of the solve.
- `status` is the kind the solve recorded: a leaf shut past the end of its stem curve is `"pinned"`, not `"no-gradient"`. A prescribed `psi` reproduces the solving path to rounding, not to the bit, and one whose leaf potential lies in the stem curve's tail is `"no-gradient"`. The `gradient_active_set` condition is gone ([#261](https://github.com/traitecoevo/phylloptim/issues/261)).

# phylloptim 0.35.0

- The derivative surface's rows are exact with a cuticle. Where the stem's ceiling caps the residual flux, as with `g_min = 5e-3` on a dry soil, rows in the stem traits and in `g_min` were wrong by up to 100%. With the energy balance on, the `g_min` row was wrong by up to 30% even at `g_min = 0`. No solve moves, and a leaf with no cuticle and the energy balance off records the same tape ([#250](https://github.com/traitecoevo/phylloptim/issues/250)).
- For C++ users, the parameter pack gains `par_NIR` after `par_PPFD` (`n_leaf_pars` is 37), so with the energy balance on a derivative in the intercepted near-infrared reaches leaf temperature. `passive_pars()` fills it from `NIR_int_`; `gradient::n_theta` does not change ([#257](https://github.com/traitecoevo/phylloptim/issues/257)).

# phylloptim 0.34.0

- **Breaking:** TF24's bound cost and profit are named for the curve, beside its other names: `$hydraulic_cost_TF()` is `$hydraulic_cost_TF24()` and `$profit_psi_leaf_TF()` is `$profit_psi_leaf_TF24()`, with no aliases. For C++ users, `hydraulic_cost_TF_kernel` is `hydraulic_cost_TF24_kernel`, and `MultiLayerRoots::soil_number_of_depths_` is an `int`. No number moves.

# phylloptim 0.33.3

- `plot_model_overview()` draws its profit panel at the leaf's own soil potential: given a leaf at a soil other than 1 MPa, the panel's curve used to disagree with the optimum it marked. The figure also hands a caller's leaf back on its own model.
- `leaf_gradient()` and `leaf_gradient_batch()` refuse `LeastCost_beta` on another curve with the same description `leaf_solve()` gives, a unit-cost ratio, where they called it a price of water.

# phylloptim 0.33.2

- Every solve is a little cheaper: each Newton step of the ci solve takes its residual and slope from one pass of the kernel, about 2% fewer instructions per collar solve and 4.5% per leaf-route solve. Results move by rounding only: profit by at most 2e-12 relative, ci by at most 4e-11 Pa; recorded trait gradients move at their finite-difference noise.
- Under ProfitMax with the energy balance on, the search for |A|max reads dA/dpsi directly rather than as TF24's condition plus its cost slope, two terms that cancelled only to rounding; those results move by at most 7e-15 relative.

# phylloptim 0.33.1

- ProfitMax solves about a third faster on either route: with the energy balance off, its normaliser |A|max is read at `psi_crit` in one evaluation rather than searched for. The collar solve of every curve is 2-3% faster. No number moves.
- A prescribed collar potential (`$evaluate_root_collar_psi()`) and a replay refuse a curve's unset parameter by name, as the solve does; they used to report a non-finite objective.
- For C++ users, the unused `Leaf` members `atm_vpd`, `ca`, `atm_kpa`, `atm_o2_kpa` and `leaf_temp` are gone (the drivers are `set_physiology`'s arguments), as are `util::identical`, `util::clamp` and `Leaf::stem_curve_integral_inverse_deriv` ([#248](https://github.com/traitecoevo/phylloptim/issues/248)).

# phylloptim 0.33.0

- For C++ users, the derivative surface (`operating_collar()`, `billed_outputs_at()`, `physical_outputs_at()`) follows the energy balance on every curve, where it refused a leaf with it on ([#225](https://github.com/traitecoevo/phylloptim/issues/225)). Leaf temperature moves with the stem's flux and with light, and the rows carry it through the capacities, the deficit, the cuticle and the first-order condition; ProfitMax's |A|max is read where |A| peaks. With the energy balance off every number and every tape is unchanged.

# phylloptim 0.32.2

- Internal: one central difference in leaf temperature serves the optimiser and every temperature slope, one forward pass gives the first-order conditions' dA/dci on both routes, and every exit of the collar search classifies its point through one call. No number moves.

# phylloptim 0.32.1

- `leaf_damage_gradient()` takes every input's derivative in one forward pass, on XAD's forward-mode scalar carrying all 17 directions, in place of a hand-written dual number and a pass per input. For all 17 inputs, the default, it is about 6 times faster; asking for one or two inputs costs what asking for all of them does. Derivatives move by at most 2e-15 relative; nothing else moves.

# phylloptim 0.32.0

- Under `LeastCost` a leaf that cannot fix carbon at any opening (in the dark, or too hot) is reported closed at its wet end on both routes, as under SOX and JW26. It used to be opened to `psi_crit` on the leaf route, since a negative `A/W` is largest at the largest `W`, and refused on the collar route.
- Under `ProfitMax` the collar route reports a leaf with no objective (in the dark, or with a soil drier than `psi_crit`) as the leaf route does: closed, with zero profit and `NA` lambda. It used to report a profit from normalisers that were not positive, be refused, or fail on a very dry soil. Its derivative surface refuses such a point by name.
- Only those results move ([#184](https://github.com/traitecoevo/phylloptim/issues/184)).

# phylloptim 0.31.0

- The derivative surface serves every curve, from each curve's own definition, in place of TF24 and TF24_floor only. Its outputs gain `carbon`, `A` less the part of the cost that is carbon spent (only TF24's hydraulic cost is), beside `profit`, the objective; plant grows on `carbon`. `physical_outputs_at()` also returns `A`, `E`, `psi_leaf`, `ci` and `gc`, for fitting. ([#239](https://github.com/traitecoevo/phylloptim/issues/239)).
- New `$carbon` and a `carbon` column of `operating_point()` and `leaf_solve()`, appended last.
- **Breaking:** `shadow_cost` is the price part of every difference curve's cost: the whole cost on CF77, JS22 and CMax (it was 0), unchanged on TF24 and TF24_floor, and `NA` on SOX, JW26, LeastCost and ProfitMax (it was 0). No other number moves.

# phylloptim 0.30.2

- Under `ProfitMax`, on either route, `$hydraulic_cost_` and the `hydraulic_cost` column of `operating_point()` are `NA`, as under SOX, JW26 and LeastCost; on a reused leaf they reported the last other curve's cost. ProfitMax's own costs are `$hydraulic_cost_norm_` and `$thermal_cost_`. Nothing else moves ([#209](https://github.com/traitecoevo/phylloptim/issues/209)).

# phylloptim 0.30.1

- Trait gradients that include `stem_c` or `root_c` no longer rebuild a vulnerability table for every observation: a leaf keeps the last eight tables it built, so a batch builds each perturbed table once. A full gradient now costs about what one without those two traits costs. No number moves ([#236](https://github.com/traitecoevo/phylloptim/issues/236)).

# phylloptim 0.30.0

- **Breaking:** the stem route is the leaf route. No conductance sits between the top of the stem and the leaf, so the potential it optimises is the leaf's: `route = "stem"` is `route = "leaf"` (in `leaf_solve()`, both gradients, `$set_model()` and `$model_route()`), and the `psi_stem` column of `leaf_solve()`, `operating_point()` and the gradients is `psi_leaf`. Names about the stem itself keep `stem`: `stem_P50`, `stem_c`, `psi_crit` and the stem curve. There are no aliases: the old names are gone.
- **Breaking:** every bound member and C++ name that meant that potential follows: `opt_psi_stem_` is `opt_psi_leaf_`, and `psi_stem` reads `psi_leaf` in `profit_psi_stem_*`, `dprofit_dpsi_stem*`, `optimise_psi_stem_single`, `evaluate_psi_stem_at`, `psi_stem_to_ci`, `transpiration_to_psi_stem`, `set_leaf_states_rates_from_psi_stem` and `find_psi_stem_from_psi_root`. `$stem_wet_bound()` is `$leaf_wet_bound()`, as is the infeasibility code of that name (`leaf_infeasible_codes()`), `gradient::Route::Stem` is `Route::Leaf`, and the header `leaf_stem_routes.hpp` is `leaf_route.hpp`.
- **Breaking:** on the leaf route `resistance` is no longer a gradient parameter: the route pins the stem's upstream end at `psi_soil`, so its row was exactly zero. Naming it is refused with that reason; it remains one on the collar route over the single-potential supply.
- No number moves ([#234](https://github.com/traitecoevo/phylloptim/issues/234)).

# phylloptim 0.29.0

- **Breaking:** one set of defaults everywhere, in `Leaf`, `leaf_model()`, `leaf_solve()`, `leaf_batch()`, `leaf_gradient()` and `leaf_gradient_batch()`: the `TF24_floor` model, plant's, on the stem route over the single-potential supply. The multi-layer supply (`supply = leaf_supply_multilayer()`, or `$set_supply_multilayer()`, which also seats the collar route) and the collar route (`route = "collar"`) are asked for. To reproduce earlier default results, pass `supply = leaf_supply_multilayer(), model = "TF24", route = "collar"`. `model = "collar"` is gone. `align_curves()` aligns on the stem route as before, so its answers do not move.
- **Breaking:** `TF24_floor_lambda_o` defaults to 0, as plant's does, where `TF24_floor` is `TF24` bit for bit; it used to be refused unset. A `TF24_floor` gradient's default `pars` includes it.
- Every cost curve has a trait gradient on both routes.
- `leaf_gradient()` is `leaf_gradient_batch()` with one observation: it crosses into C++ once rather than over a hundred times, and its result names its `route`. An entry it cannot determine (a refused point's gradient, a stem route's `collar`) is `NaN`, as the batch's always was, where it was `NA`. Its errors are classed as the batch's are: an infeasible point is a `phylloptim_infeasible` condition, and no error is a `C++Error`.
- Gradients can move in the last bit: the composite now lets the compiler fuse one multiply-add it used to round twice to match an R twin that is gone. 3 of the 100 cells recorded at 0.28.0 move, by at most one ulp.
- ProfitMax at a prescribed collar potential (`$evaluate_root_collar_psi()`) seeds its normalisers, as its solve does; on a leaf whose drivers were just set it used to fail with a non-finite profit ([#232](https://github.com/traitecoevo/phylloptim/issues/232)).

# phylloptim 0.28.0

- **Breaking:** `$lambda`, `$lambda_molar` and the `lambda` column of `operating_point()` and `leaf_solve()` report the marginal cost of water of the curve the leaf is set to, on the route it was solved; they used to report TF24's whatever curve was set. `$lambda_emergent` and the `lambda_emergent` column, which held that number, are gone: read `lambda`. `$lambda_multilayer` is gone too: on the collar route `$lambda` is that number, for every curve.
- One form, the cost's slope over the transpiration's in carbon, now gives every curve's marginal cost of water. It moves by rounding for six curves, and by the stem table's accuracy (about 1e-12 at the default curve) for CF77, TF24_floor and LeastCost, whose λ was their price or closed form exactly. Under SOX, JW26 and LeastCost a leaf that cannot fix carbon reports `lambda` as `NA`, as it does at a shut collar, where it used to report a negative number. Nothing else moves.
- `cost_curve_parameters()` lists each curve's parameters and defaults from the curves' definitions, which the package's own parameter tables now read; `$curve_cost()`, `$curve_profit()` and `$curve_lambda()` evaluate any curve by name at a stem potential, whatever the leaf is set to.
- For C++ users, `marginal_cost_water()` and `marginal_cost_water_multilayer()` are removed and `marginal_cost_water_molar()` is `lambda_molar()`: `lambda_emergent()` is the one λ a leaf reports. A curve's `Curve<K>` no longer holds λ, and its parameters state whether their defaults are aligned ([#230](https://github.com/traitecoevo/phylloptim/issues/230)).

# phylloptim 0.27.5

- For C++ users, each curve's `Curve<K>` states the shape of its objective (a difference, a product, a ratio or a normalised value) and holds the factor that shape composes with assimilation: SOX's and JW26's reduction factors, LeastCost's weighted resource use and ProfitMax's normalised hydraulic cost. One evaluator per shape computes every curve's profit. No result changes and every bound method keeps its name ([#228](https://github.com/traitecoevo/phylloptim/issues/228)).

# phylloptim 0.27.4

- For C++ users, each cost curve is one definition, `phylloptim::Curve<K>` in `leaf_cost_curves.hpp`: its name, the parameters it owns and their defaults, its properties, and its cost, the cost's slopes and its marginal cost of water. A curve missing a piece is a compile error naming it. No result changes and every bound method keeps its name ([#226](https://github.com/traitecoevo/phylloptim/issues/226)).

# phylloptim 0.27.3

- `$find_root_collar_psi()` solves the curve the leaf is set to, on the collar route, and refuses what that curve refuses (TF24_floor without its price, for one); it used to solve TF24 whatever curve was set. A leaf on the default model is unchanged.
- `leaf_gradient(model = "collar")` on a reused leaf set to another curve differentiates TF24's collar route, as a fresh leaf does, at a solved or a prescribed `psi`. It used to solve TF24 and test the point against the other curve, reporting it pinned, and to differentiate the other curve at a prescribed `psi`. The leaf is left set to the model the gradient used, as the stem routes already left it, and solved on that route.
- `leaf_gradient_batch()` uses a `step` you name wherever it takes a finite difference (`method = "fd"`, or a pinned row under `"auto"`), as `leaf_gradient()` does; it used to ignore it there ([#219](https://github.com/traitecoevo/phylloptim/issues/219)).
- For C++ users, the derivative surface (`operating_collar()`, `billed_outputs_at()`) refuses a leaf with the energy balance on. It held leaf temperature at the solve's value, so its rows differed from a difference of the solve, by up to the whole row ([#224](https://github.com/traitecoevo/phylloptim/pull/224)).

# phylloptim 0.27.2

- The leaf solve is about 11% faster, and plant's seasonal stand about 15%: the solver no longer recomputes the roots' water uptake three times for each candidate. Results do not change ([#214](https://github.com/traitecoevo/phylloptim/issues/214)).

# phylloptim 0.27.1

- Evaluating a leaf at a stem potential you choose (`evaluate_psi_stem_at()`) now reports that point's marginal cost of water (`lambda_emergent`); it used to report the value left over from the previous solve. Nothing else changes.
- `leaf_gradient_batch()` now refuses prices the way `leaf_solve()` does: a price the chosen model does not use is an error, and so is `model = "TF24_floor"` without `TF24_floor_lambda_o`, instead of an error in every row.
- `leaf_solve()` takes one price for all rows and refuses a vector; for a price per observation, use `leaf_batch()`, which now accepts one ([#207](https://github.com/traitecoevo/phylloptim/issues/207)).

# phylloptim 0.24.0 – 0.27.0

- **0.27.0**: the solver now decides reliably whether a leaf's best opening is at the dry end of its range or just short of it; the decision used to flip under tiny changes of input, so results jumped. Only such leaves move, by about one part in a billion in profit, but a finite difference over a whole plant run notices: plant must recapture its reference gradients (its drought and seasonal sweeps move by about 1%), and its seasonal stand runs 2% slower ([#205](https://github.com/traitecoevo/phylloptim/pull/205)).
- **0.26.2**: a faster solve for the leaf's internal CO₂: the leaf solve is about 21% faster and plant's TF24 stands about 22%; results move only in the last few digits ([#203](https://github.com/traitecoevo/phylloptim/pull/203)).
- **0.26.0 – 0.26.1**: under SOX and JW26 a leaf that cannot fix carbon at any opening (in the dark, say) is reported closed, with no water flow, instead of fully open or refused; a leaf that can photosynthesise is unchanged. For C++ users, the derivatives handed to plant for a closed leaf whose roots outlast its stem are corrected; nothing returned to R changes ([#201](https://github.com/traitecoevo/phylloptim/pull/201), [#202](https://github.com/traitecoevo/phylloptim/pull/202)).
- **0.25.0**: water flow near the dry end of the vulnerability curves is computed accurately where rounding used to lose it, so a leaf no longer shuts early at about 12.4 MPa and roots keep conducting to the end of their curve (15.4 MPa at the default traits, was 14.5). For C++ users, `Leaf::stem_capacity_floor` is removed ([#199](https://github.com/traitecoevo/phylloptim/pull/199)).
- **0.24.0**: with the energy balance on, CO₂ crosses the leaf's boundary layer at that layer's own diffusion rate rather than the stomata's, so photosynthesis rises slightly (a median 0.3–0.8%, at most 1.4%). With the energy balance off nothing changes ([#197](https://github.com/traitecoevo/phylloptim/pull/197)).

Full notes: `git show d972042:NEWS.md`.

# phylloptim 0.21.0 – 0.23.1

- **0.23.0 – 0.23.1**: for C++ users, the derivative functions plant uses are renamed (for example `collar_at` is `operating_collar` and `outputs_at` is `billed_outputs_at`; the full list is in the PRs). Results and the R interface are unchanged ([#195](https://github.com/traitecoevo/phylloptim/pull/195), [#198](https://github.com/traitecoevo/phylloptim/pull/198)).
- **0.22.1 – 0.22.2**: with a single soil potential, a very small series resistance (10 or less) on a dry soil no longer makes the solver report a leaf closed that should be open (its profit was up to 1.14 too low); a resistance below 0.01 is refused ([#194](https://github.com/traitecoevo/phylloptim/pull/194), [#196](https://github.com/traitecoevo/phylloptim/pull/196)).
- **0.22.0**: inputs outside the model's range are refused instead of silently clamped. `set_drivers()` refuses a vapour-pressure deficit at or below zero or above saturation, and drivers that would heat a leaf past what the model can evaluate; the old clamp of leaf temperature to −40–70 °C, with `leaf_temp_min` and `leaf_temp_max`, is gone. A stem potential outside the feasible range and a negative damage state are refused too, and `leaf_gradient()` reports `"refused"` where it said `"clamped"`. Results change only near the old clamps ([#191](https://github.com/traitecoevo/phylloptim/pull/191)).
- **0.21.0**: for TF24, TF24_floor, ProfitMax, JS22 and CMax the search for the best opening now runs to the end of the stem's vulnerability curve instead of stopping at its critical potential `psi_crit`, so a leaf that was held there can open further; SOX, JW26, CF77 and LeastCost still stop at `psi_crit`. The statuses `"boundary-crit"` and `"boundary-root-crit"` become `"boundary-dry"`, and the integer codes of later statuses shift. For C++ users, `supply_psi_crit`, `root_psi_crit_at`, `invert_stem_curve*`, `eval_stem_curve` and `closed_form::PastLastKnot` are removed ([#188](https://github.com/traitecoevo/phylloptim/pull/188)).
- **0.21.0**: the vulnerability curves are read from a smoother, more accurate table that a change of P50 no longer rebuilds; values move only far down the significant digits, and the leaf solve is 1–4% slower (plant's TF24 stands about 11%) ([#188](https://github.com/traitecoevo/phylloptim/pull/188)).

Full notes: `git show v0.26.2:NEWS.md`.

# phylloptim 0.17.0 – 0.20.0

- **0.20.0**: models with a level parameter now default to the value that gives TF24's stomatal conductance at one reference environment (`align_curves()`): `JS22_gamma` 1.0 → 0.4718, `CMax_a` 0.6 → 0.6386, and `CF77_lambda_` and `LeastCost_beta`, which had no default, now 107751 and 51.60. Set the old values to reproduce earlier JS22 and CMax results; TF24's results do not change. The documentation is now a website ([#179](https://github.com/traitecoevo/phylloptim/pull/179)).
- **0.19.0**: a new trait, `g_min`, the cuticular conductance: the water a leaf loses through its surface with the stomata shut (default 0; `leaf_traits(g_min = )`). `leaf_solve()` and `operating_point()` gain a last column, `residual_flux`. For C++ users, `set_traits()` takes `g_min` as its sixteenth argument and the parameter numbering shifts (`n_theta` is 35). At `g_min = 0` an open leaf is unchanged ([#185](https://github.com/traitecoevo/phylloptim/pull/185)).
- **0.19.0**: a leaf too dry, too dark or too hot to open is reported as a closed leaf with ordinary values, never an error. The status `"shade-death"` is removed (later codes shift), as are `set_shutdown_state()`, `ci_assigned()`, the `no_flow_*()` functions and `root_limit_binds_first()`; closed leaves' values change ([#185](https://github.com/traitecoevo/phylloptim/pull/185)).
- **0.18.0**: thermal damage follows Bison & Michaletz (2026), every rate with the same form of temperature response. Removed: `impair_H_`, `impair_Tmid_`, `k_i_Tref_`, `m_rep_`, `t_rep_cut_` and `$logistic_()`; added: `k_i_Tiso_`, `k_rec_Ea_` and `k_mat_Ea_`; `k_i_` and `k_i_baseline_` default to 276 per day (were 0.5). The damage layer is off by default, so nothing else changes ([#186](https://github.com/traitecoevo/phylloptim/pull/186)).
- **0.17.0**: profit no longer jumps as a leaf closes, because respiration no longer switches off abruptly at shutdown or in the dark. The status `"determined"` is removed (later codes shift) and `respiration_temp_deriv()` is `temp_deriv()`; only closed leaves change ([#177](https://github.com/traitecoevo/phylloptim/pull/177)).

Full notes: `git show v0.26.2:NEWS.md`.

# phylloptim 0.16.0 – 0.16.4

- **0.16.4**: `transpiration()`, `stom_cond_CO2()` and `psi_stem_to_ci()` refuse a stem wetter than the soil instead of returning a negative flow. The solver never asks for one, so results are unchanged ([#181](https://github.com/traitecoevo/phylloptim/pull/181)).
- **0.16.3**: `model_registry()` lists every equation and parameter with its units, source and the code that evaluates it ([#168](https://github.com/traitecoevo/phylloptim/pull/168)).
- **0.16.2**: the Medlyn route reported its conductance to water vapour as its conductance to CO₂, 1.6 times too high; it now reports CO₂ (`ci` and `A` are unchanged), its soil-moisture factor stays between 0 and 1, and a leaf at zero deficit no longer returns `Inf` ([#130](https://github.com/traitecoevo/phylloptim/pull/130)).
- **0.16.1**: the leaf's internal CO₂ is solved more tightly, removing small numerical noise that could distort gradients; profit moves by at most 3e-8, and a solve costs about 5% more ([#173](https://github.com/traitecoevo/phylloptim/pull/173)).
- **0.16.0**: requires odelia 0.10.0 or later. For C++ users, odelia's reverse-mode names change (`adjoint_scalar`, `supply_derivatives`, `with_slope<T>`, `set_direction`), and `Leaf::pair<T>` is replaced by `odelia::with_slope<T>`. Results are unchanged ([#164](https://github.com/traitecoevo/phylloptim/pull/164)).

Full notes: `git show v0.26.2:NEWS.md`.

# phylloptim 0.15.0 – 0.15.4

- **0.15.4**: on the collar route, `lambda_emergent` is the chosen model's marginal cost of water; it was always TF24's (wrong by up to 146% for CF77). The unused fields `count`, `psi_stem`, `opt_ci_` and `f_r` are removed from R. With the energy balance on, stem optima move very slightly ([#171](https://github.com/traitecoevo/phylloptim/pull/171)).
- **0.15.3**: gradients are available wherever the solve returns an answer, including very dry soils. For C++ users, `closed_form_integral()` and `closed_form_curve()` gain an argument, removed again in 0.21.0 ([#160](https://github.com/traitecoevo/phylloptim/pull/160)).
- **0.15.2**: new outputs `gb_H2O` (the boundary layer's conductance) and `gs_stomatal_H2O` (the stomata's own); `gs_H2O` is still the total. With the energy balance on, LeastCost's `lambda_emergent` changes slightly ([#169](https://github.com/traitecoevo/phylloptim/pull/169), [#170](https://github.com/traitecoevo/phylloptim/pull/170)).
- **0.15.1**: with the energy balance on, SOX, JW26 and ProfitMax find their true optimum, which could be 0.1 MPa or more away at high light, and the fast closed-form method refuses the energy balance, under which it overstated photosynthesis by 15–178%. With the energy balance off nothing changes ([#121](https://github.com/traitecoevo/phylloptim/pull/121), [#167](https://github.com/traitecoevo/phylloptim/pull/167)).
- **0.15.0**: a ninth model, `LeastCost` (Prentice et al. 2014, which minimises the cost per unit of carbon gained), with a dimensionless `LeastCost_beta`. For C++ users the parameter numbering shifts (`n_theta` is 35), so a hand-written `theta` needs the extra entry ([#137](https://github.com/traitecoevo/phylloptim/pull/137)).

Full notes: `git show v0.15.4:NEWS.md`.

# phylloptim 0.12.0 – 0.14.1

- **0.14.1**: with a single soil potential, a soil drier than the stem can draw from gives a closed leaf instead of an error ([#158](https://github.com/traitecoevo/phylloptim/pull/158)).
- **0.14.0**: with the energy balance on, the longwave radiation balance follows air temperature and humidity instead of a fixed −40 W m⁻², so a leaf below about 40 °C is 0.6–2.8 K cooler and its profit 22–25% higher. `longwave_net_offset` is removed; if you overwrite `ra_` with a combined convective and radiative resistance, set `g_rad_` to 0 as well ([#120](https://github.com/traitecoevo/phylloptim/pull/120)).
- **0.13.0**: the trait `a` is renamed `phi_J`, the quantum yield per absorbed photon: `leaf_traits(a = x)` becomes `leaf_traits(phi_J = x / 0.85)`, and likewise in `Leaf()`, `set_traits()`, `l$a` and `leaf_gradient(pars = "a")`. New absorptances `alpha_PAR_` (0.85) and `alpha_NIR_` (0.20), and `PPFD` is the light the leaf intercepts. At the defaults nothing changes ([#162](https://github.com/traitecoevo/phylloptim/pull/162)).
- **0.13.0**: with the energy balance on, set `l$NIR_int_`, the near-infrared the leaf intercepts (about `PPFD / 4.57` in daylight, 0 under LEDs), or `set_physiology()` refuses. The leaf absorbs less radiation (345 W m⁻² instead of 657 at PPFD 1500) and runs a median 7.9 °C cooler. `sw_abs_per_par` is removed ([#162](https://github.com/traitecoevo/phylloptim/pull/162)).
- **0.12.0**: an optional thermal-damage layer (`use_thermal_damage_`, off by default) tracks how much of the leaf is functional, impaired and damaged as its temperature varies, with `$damage_rates()`, `leaf_damage_trajectory()` and `leaf_damage_gradient()`. For C++ users its inputs join the parameter numbering, so a hand-filled `theta` must recount. Off, nothing changes ([#162](https://github.com/traitecoevo/phylloptim/pull/162)).

Full notes: `git show v0.15.4:NEWS.md`.

# phylloptim 0.10.0 – 0.10.3

- **0.10.1 – 0.10.3**: odelia is a minimum version (`odelia (>= 0.8.0)`) rather than a pinned one, so a package using both pins odelia once; no code changes ([#153](https://github.com/traitecoevo/phylloptim/pull/153), [#154](https://github.com/traitecoevo/phylloptim/pull/154), [#155](https://github.com/traitecoevo/phylloptim/pull/155)).
- **0.10.0**: the leaf hands a model that contains it, such as plant, the exact derivatives of its solved state (`vignette("derivative-surface")`); requires odelia 0.7.0 or later ([#136](https://github.com/traitecoevo/phylloptim/pull/136)).
- **0.10.0**: the vulnerability curves are tabulated more finely (`vulnerability_curve_ncontrol` is 400, was 100), so results move slightly; a leaf held at a bound is placed more precisely, and `leaf_gradient(method = "ift")` refuses one by name ([#136](https://github.com/traitecoevo/phylloptim/pull/136)).
- **0.10.0**: `evaluate_root_collar_psi` and `dprofit_droot_collar_psi` use the chosen model rather than always TF24, and a replayed point hands plant the same derivatives its solve did ([#136](https://github.com/traitecoevo/phylloptim/pull/136)).

Full notes: `git show v0.10.3:NEWS.md`.

# phylloptim 0.6.0 – 0.9.2

- **0.9.0 – 0.9.2**: under CF77, TF24_floor, JS22 and CMax the collar solve maximised the wrong objective; their optima move by up to 0.35 MPa, each to a higher profit. Soil layers can differ in thickness: for C++ users `root_network_from_carbon()` takes a vector of widths and `layer_thickness()` is `layer_thicknesses()`; a graded profile had up to 3.7 times the root resistance it should ([#134](https://github.com/traitecoevo/phylloptim/pull/134), [#135](https://github.com/traitecoevo/phylloptim/pull/135), [#141](https://github.com/traitecoevo/phylloptim/pull/141), [#144](https://github.com/traitecoevo/phylloptim/pull/144)).
- **0.8.0**: `leaf_solve()` reports the chosen model's `lambda_emergent` (its `lambda` column is always TF24's), and a reused leaf no longer carries a price over from a closed leaf before it ([#133](https://github.com/traitecoevo/phylloptim/pull/133)).
- **0.7.0**: a new model, `TF24_floor`, TF24 plus a price of water `TF24_floor_lambda_o`; `leaf_solve()` and `leaf_batch()` take the prices; `set_model()` takes a method, where `"closed"` is a fast approximation for TF24 and CF77; and CF77 can close as the soil dries, set through `theta`, `theta_fc` and `theta_w` ([#128](https://github.com/traitecoevo/phylloptim/pull/128), [#131](https://github.com/traitecoevo/phylloptim/pull/131), [#132](https://github.com/traitecoevo/phylloptim/pull/132)).
- **0.6.0**: seven optimality models behind one solver: choose one with `l$set_model(curve, route)` and solve with `l$optimise()`, which replace the per-model functions; `leaf_solve()` and `leaf_gradient()` take `model =`; every model reports `lambda_emergent`; `plot_model_overview()` draws the model ([#126](https://github.com/traitecoevo/phylloptim/pull/126)).
- **0.6.0** renames: `leaf_supply_single()` is `leaf_supply_singlelayer()`; the vulnerability traits are `stem_P50`, `stem_c`, `root_P50` and `root_c` (convert a published curve with `weibull_p50_c()`), with `stem_b`, `psi_crit`, `root_b` and `root_psi_crit` derived; `beta2`, `cost_scale_TF24` and `lambda_` are `TF24_beta2`, `TF24_cost_scale` and `CF77_lambda_`; `evaluate_psi_stem_by()` and `dprofit_dpsi_stem_by()` are `evaluate_psi_stem_at()` and `dprofit_dpsi_stem_checked()`; `perturb_stem_b()` is `perturb_stem_P50()`; the statuses `PinnedWet`/`PinnedDry` are `"boundary-soil"`/`"boundary-crit"`. Removed: the prescribed-lambda Sperry optimiser, `profitmax_scan_n_` and `leaf_behaviour_fingerprint()` ([#126](https://github.com/traitecoevo/phylloptim/pull/126)).

Full notes: `git show v0.10.3:NEWS.md`.

# phylloptim 0.1.0 – 0.5.2

- **0.5.0 – 0.5.2**: `lambda_` is an input that nothing overwrites; a closed leaf reports one leaf temperature, which changes energy-balance results at shutdown; the unused field `lambda_analytical_` is removed ([#111](https://github.com/traitecoevo/phylloptim/pull/111), [#117](https://github.com/traitecoevo/phylloptim/pull/117), [#118](https://github.com/traitecoevo/phylloptim/pull/118)).
- **0.4.0**: an infeasible input raises a condition class you can catch, rather than a message to match; `Tleaf` and `gs_H2O` are outputs and the H₂O:CO₂ diffusion ratio can be set; the exact gas constant and molar mass of water move results slightly ([#101](https://github.com/traitecoevo/phylloptim/pull/101), [#102](https://github.com/traitecoevo/phylloptim/pull/102), [#103](https://github.com/traitecoevo/phylloptim/pull/103), [#106](https://github.com/traitecoevo/phylloptim/pull/106), [#108](https://github.com/traitecoevo/phylloptim/pull/108)).
- **0.3.0**: `R_d_25` is a trait and respiration rises with temperature (`rd_to_vcmax_ratio_` is removed); diffusion is driven by the leaf-to-air vapour-pressure deficit, which lowers `gs` and `A` with the energy balance on; the vulnerability curves cover their full range, which moves results; Sperry's ProfitMax model; trait gradients; traits can be read back ([#86](https://github.com/traitecoevo/phylloptim/pull/86), [#89](https://github.com/traitecoevo/phylloptim/pull/89), [#90](https://github.com/traitecoevo/phylloptim/pull/90), [#93](https://github.com/traitecoevo/phylloptim/pull/93), [#99](https://github.com/traitecoevo/phylloptim/pull/99)).
- **0.2.0**: the package is phylloptim and callable from R (`Leaf`, `leaf_solve()`, `leaf_supply_singlelayer()`, `leaf_gradient()`, `leaf_gradient_batch()`); `set_physiology()` takes root resistances instead of root carbon; the solver finds the optimum more precisely, which moves results ([#30](https://github.com/traitecoevo/phylloptim/pull/30), [#36](https://github.com/traitecoevo/phylloptim/pull/36), [#47](https://github.com/traitecoevo/phylloptim/pull/47), [#63](https://github.com/traitecoevo/phylloptim/pull/63)).
- **leaf 0.1.0**: the first versioned release, for plant to pin. `set_physiology()` takes 10 arguments, not 14; every water potential is a positive number (a magnitude), so `root_collar_psi_` is `opt_root_psi_` and `dE_from_soil_dpsi_collar` returns a positive conductance; `mass_root_prop` is `root_carbon_per_leaf_area`, per unit leaf area; `b` and `c` are `stem_b` and `stem_c`, and `g1_TF24` is `cost_scale_TF24` ([#29](https://github.com/traitecoevo/phylloptim/pull/29)).

Full notes: `git show v0.10.3:NEWS.md`.
