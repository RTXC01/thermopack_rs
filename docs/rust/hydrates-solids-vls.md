# Hydrates, Coupled Solids, Solid Saturation, and VLS Qualification

This document records the scope, architecture, live exact-source Fortran parity,
independent verification, domain limits, and release benchmark baselines for the
native Rust port of:

- `src/solideos.f90` -> `rust/src/solideos.rs`
- `src/solid_saturation.f90` -> `rust/src/solid_saturation.rs` and `rust/src/solid.rs`
- `src/vls.f90` -> `rust/src/vls.rs`
- `src/hydrate.f90` -> `rust/src/hydrate.rs`
- `src/hydrate_curves.f90` -> `rust/src/hydrate_curves.rs`
- `h2o_gibbs` / `co2_gibbs` fluid-reference coupling (`solid_water_with_fluid_reference`, `SolidEos<M>`)

## Architecture and Reuse

- **Fluid-solid coupling (`FluidSolidModel` + `SolidEos<M>`)**: Generic over any
  fluid EOS implementing `FluidSolidModel`, with native implementations for
  `Cubic`, `Cpa`, and `&T`. Reuses existing `SolidWater` (`h2o_gibbs`),
  `SolidCo2` (`co2_gibbs`), `IdealGas`, `Cubic` 10-block `residual_helmholtz_tv`
  / `residual_helmholtz_and_pressure_tv_unit` / `tp_flash` / `phase_envelope` /
  `mixture_critical_point`, and `Cpa` `state_tp` / `residual_helmholtz_tv_unit`.
- **Ice Ih and dry ice reference closure**: `SolidEos::solid_init` aligns solid
  entropy and enthalpy shifts (`s0`, `h0`) directly to the coupled fluid EOS at
  the component reference point (`T0_H2O = 273.152519 K`, `P0_H2O = 101325 Pa`
  for `H2O`; EOS triple point `(T_tr, P_tr)` for `CO2`). `solid_water_with_fluid_reference`
  and `solid_water_saturation` expose the same coupling for pure ice Ih.
- **Solid saturation & VLS envelopes (`solid_saturation.rs`, `solid.rs`)**:
  Preserves all existing pure solid APIs (`SolidGibbs`, `solid_co2_with_fluid_reference`,
  `solid_co2_saturation`, `solid_saturation`) and adds EOS-scaled melting and
  sublimation correlations (`melting_line_scaled_to_eos`, `sublimation_line_scaled_to_eos`),
  multicomponent solid-fluid residuals/extrapolation (`sat_solid`, `solid_point_on_envelope`,
  `newton_extrapolate_solid`, `solid_fluid_eq_single_comp`), three-phase VLS
  Newton systems (`sat_fun_newton_three_ph`, `sat_diff_newton_three_ph`,
  `solid_point_on_envelope_three_ph`, `newton_extrapolate_three_ph`,
  `triple_line_diff`, `triple_area_edge`, `three_phase_line_temperature`,
  `three_phase_critical_point`, `is_critical_three_phase`, `solve_for_zero_beta`,
  `get_esv`), and single/multicomponent VLS phase envelopes
  (`solid_envelope_plot_single`, `solid_envelope_plot`).
- **Vapor–liquid–solid interface (`vls.rs`)**: Ports `vls_thermo`,
  `vls_specific_volume`, `vls_enthalpy` (physical `Cp`) + `vls_enthalpy_baseline`,
  `vls_entropy`, multiphase aggregation (`mp_specific_volume`, `mp_enthalpy`,
  `mp_entropy`), VLWS inverse phase mapping and aggregation
  (`inverse_phase_mapping_vlws`, `specific_volume_vlws`, `specific_enthalpy_vlws`,
  `specific_entropy_vlws`, `format_current_phases`, validating every phase's
  finiteness, non-negativity, and normalization independently before bulk closure),
  and `SolidEos::vls_tp_flash` evaluating every registered solid present in the
  feed (restricting the pure-solid shortcut to genuinely pure feeds with zero
  non-solid components), solving `S+fluid` directly in the well-scaled
  residual-fluid composition coordinate `u = z*[is]` with direct component
  balances and certified fugacity residuals (preserving positive trace-component
  inventory down to `z_non_s = 1e-15`), resolving homogeneous phases directly
  under the coupled EOS (including CPA), reusing `two_phase_tp_flash` stability
  evidence to short-circuit certified `S+fluid` branches without redundant
  convex fallbacks, qualifying fluid-only candidates' tangent planes before
  accepting a fluid-only split or ruling out solid formation (attempting
  competing fluid-branch and solid-branch recovery or propagating
  `Error::NotConverged`), solving ternary 3-phase `V+L+S` via a feed-independent
  4x4 chemical-equilibrium system with exact 2x2 lever-rule verification and
  common-tangent certification against competing fluid roots and simplex trial
  compositions, and returning explicit `Error::Unsupported` for unported CPA
  mixture VLE stability/splits or simultaneous multi-solid precipitation.
- **Clathrate hydrates (`hydrate.rs`, `hydrate_curves.rs`)**: Ports structure I
  (sI) van der Waals–Platteeuw cell model with all 7 shipped Kihara database
  records (covering `CO2` and `C1`; non-guest / unlisted species such as `N2`,
  `O2`, `AR`, and `H2S` receive zero Langmuir constants with the shipped data),
  allocation-free 61-point Gauss–Kronrod `K61` Langmuir integration, water
  reference fugacity via either coupled ice Ih (`use_solid_eos = true`) or
  Poynting-corrected saturation (`use_solid_eos = false`), empty-hydrate fugacity,
  physical `fugacity_water_in_hydrate_tpx` + `baseline_fugacity_water_in_hydrate_tpx`,
  full TVn derivatives `fugacity_water_in_hydrate_tvn` (differentiating
  `f_i = n_i * a_i` directly before any log floor so zero-loading guest mole
  derivatives are exact), and 1-phase, 2-phase, and 3-phase fluid + hydrate
  Newton/extrapolation/continuation solvers plus
  `HydrateModel<Cubic>::map_hydrate_appearance_curve`.

## Live Exact-Source Fortran Parity

`tools/rust_port/validate_hydrates_solids_vls.py` compiles and runs
`tools/rust_port/hydrates_solids_vls_probe.f90` directly against the exact-source
Fortran reference library (`.reference/thermopack.dll` / `libthermopack.so`),
runs all 5 live upstream defect probes (requiring finite tagged defect
observations and failing closed on crashes, missing runtimes, or `NaN`), and
checks 47 pinned numerical cases (**459 probe-emitted scalars, 446 asserted
scalar outputs**) in `tests/fixtures/hydrates_solids_vls.csv` via
`tests/hydrates_solids_vls.rs`. The remaining 13 emitted scalars are explicitly
accounted for and manifest-validated for finiteness and count: 10 `H2O` `compdb`
triple-point metadata columns (left unchanged by Fortran `initIce`) and 3
`HYDRATE_MAP` adaptive point-count / midpoint columns (`HYDRATE_MAP` qualifies
the 4 endpoint coordinates `T_lo, P_lo, T_hi, P_hi` only).

| Category | Cases | Models / Coverage |
|---|---:|---|
| `SOLID_COUPLED` | 7 | `H2O` (SRK, PR, CPA-SRK, pure & `CO2,H2O`), `CO2` (PR, pure & `CO2,N2`): `s0`, `h0`, `ln f`, `d/dT`, `d/dP`, `v`, `h`, `dh/dT` (baseline), `dh/dP`, `s`, `ds/dT`, `ds/dP`, triple `(T, P)` (12/14 asserted for `H2O`, 14/14 for `CO2`) |
| `SOLID_FORMING` | 3 | `is_forming_solid` for `CO2,N2` (PR, forming & non-forming) and `CO2,H2O` (SRK, liquid) |
| `VLS_SINGLE` | 4 | `vls_thermo`, `vls_specific_volume`, `vls_enthalpy_baseline`, `vls_entropy` across `SOLIDPH`, `VAPPH`, `LIQPH` |
| `VLS_VLWS` | 2 | `specific_volume_vlws`, `specific_enthalpy_vlws`, `specific_entropy_vlws` on multiphase VLWS states |
| `SOLID_SINGLE_EQ` | 3 | `solid_fluid_eq_single_comp` across vapor and liquid solid-fluid equilibrium branches |
| `SOLID_POINT_ENV` | 3 | `solid_point_on_envelope` + `newton_extrapolate_solid` (fixed `T` & fixed `P`, vapor & liquid) |
| `SOLID_THREE_PH` | 3 | `triple_area_edge` (lower/upper), `three_phase_line_temperature`, `triple_line_diff` (`CO2,N2` binary & `CO2,C1,N2` ternary) |
| `SOLID_CORR_SCALED` | 4 | `sublimation_line_scaled_to_eos` and `melting_line_scaled_to_eos` on SRK and PR |
| `HYDRATE_KERNEL` | 5 | `P_triple`, Kihara `w/(kT)`, integrand + `(T, r)` derivatives, `r0`/`dr0/dT`, and Langmuir `(C, dC/dT)` across `DEFAULT` and `AVALONITIS` (`CO2` and `C1` guests; zero constants verified for `N2`) |
| `HYDRATE_POYNTING` | 2 | `poynting_water_ice` (`fug_w`, baseline `df/dT`, `df/dP`) at 210 K and 260 K |
| `HYDRATE_TVN` | 6 | `fugacity_water_in_hydrate_tvn` (`fug_wh`, `df/dT`, `df/dV`, `df/dn`), `baseline_fugacity_water_in_hydrate_tpx`, and `pure_water_melting_temperature` across SRK, PR, and CPA-SRK, both `use_solid_eos = true` and `false` |
| `HYDRATE_CURVE_1PH` | 3 | `newton_single_phase_fluid_hydrate_curve` under `LogT`, `LogV`, and `LogP` specifications |
| `HYDRATE_CURVE_2PH` | 1 | `newton_two_phase_fluid_hydrate_curve` at `beta = 0.99` on `CO2,H2O` (SRK) |
| `HYDRATE_MAP` | 1 | `map_hydrate_appearance_curve` on `CO2,H2O` (`0.9999, 0.0001`, SRK, 1 kPa to 15 MPa) — endpoint-only qualification (`T_lo, P_lo, T_hi, P_hi`; 4 of 7 emitted scalars asserted) |
| Live defect probes | 5 | Verified live against `.reference/thermopack.dll` (`hydrate_tpx_missing_x`, `hydrate_kihara_unmatched_fallback`, `hydrate_poynting_dt`, `solid_fluid_eq_spect`, `solid_h2o_cp_mw`) |

Note: `validate_hydrates_solids_vls.py` is wired into `.github/workflows/rust.yml`
(`--self-test` under `python` and `python -O` in `native`, and live
`--compiler /usr/bin/gfortran-13` execution in `source-parity`).

## Independent Rust Verification

`tests/hydrates_solids_vls.rs` additionally qualifies behavior beyond raw
source parity (especially where upstream Fortran has defects):

- Melting-point reference closure (`ln f_ice == ln f_liquid`) at `(273.152519 K, 101325 Pa)` on SRK, PR, and CPA-SRK.
- Centered finite-difference verification of physical `H2O` `solid_enthalpy` `dt` (without double molar-mass scaling).
- Centered finite-difference verification of `sat_solid` (`df_dt`, `df_dp`, exact `df_dbeta_sol`) and `sat_diff_newton_three_ph` across `Triple`, `VarFluid` (`beta = 0.3, 0.7`), and `VarSolid`, including inactive zero-feed components (`z = [0.95, 0.05, 0.0]`).
- `solid_fluid_eq_single_comp` `FixedPressure <-> FixedTemperature` round-trip closure.
- `vls_tp_flash` phase-identity, fugacity (`< 1e-10`), common-tangent stability, and material-balance (`< 1e-12`) verification across single-phase vapor, binary `S+V`, trace-nonfreezing `PR CO2/N2` (`195 K / 500 kPa`, `z_N2 = 1e-6`, `1e-8`, and `1e-15`, matching independent vapor-space bisection `y_CO2 = 0.2235422949490763`, `beta_v = z_N2 / (1 - y_CO2)`, relative nitrogen inventory closure `< 1e-10`, `fug < 1e-11`, `bal < 1e-14`, and liquid trial `TPD > +0.3`), ternary `208 K / 3 MPa` stable `V+S` (`PR CO2/C1/N2`, `z = [0.92, 0.056, 0.024]`, confirming unstable `S+L` is rejected), all five genuine ternary 3-phase `V+L+S` benchmark states (`PR CO2/C1/N2`, `212.9..213.3 K / 3 MPa`), common-tangent-certified feed-independent `PR CO2/C1/H2O` `208 K / 3 MPa` `V+L+S` across all four feeds `[0.75, 0.125, 0.125]`, `[0.5, 0.25, 0.25]` (`[0.29216139, 0.25021983, 0.45761878]`, rejecting the metastable fluid-only `L2+L1` split that had `TPD = -0.2002` and wrongly ruled out solid), `[0.75, 0.10, 0.15]` (`[0.11686455585054, 0.15013191524223, 0.73300352890723]`), and `[0.92, 0.056, 0.024]` (all converging to the invariant `Vapor(C1-rich) + Liquid(H2O-rich) + Solid(CO2)` pair with `fug < 1e-11`, `bal < 1e-13`, and `TPD >= 0` across competing trials), fluid-only tangent qualification on `PR CO2/C1/H2O` without solids registered (never returning an uncertified metastable split), pure-H2O CPA vapor (`373.15 K / 50 kPa`, `v ≈ 0.061153 m^3/mol`) and ice, explicit `Error::Unsupported` for CPA mixtures, multi-solid registration (`CO2` + `H2O`, confirming pure-water feed resolves to solid ice and simultaneous dual-solid precipitation returns `Error::Unsupported`), and `inverse_phase_mapping_vlws` / `VlsState::new` per-phase validation (including globally balancing negative and unnormalized phase inputs).
- Sampled offline ternary stability screening across 15,876 `(T, P, z)` states (6 PR mixtures: `CO2/C1/N2`, `CO2/C1/H2O`, `CO2/N2/H2O`, `H2O/C1/C2`, `CO2/C1/C3`, `CO2/N2/C2`; checking all returned fluid-only and solid-bearing states against a 16x16 simplex fluid TPD grid plus solid chemical potential): `15,113` `Ok` returns with `0` unstable or unclosed returns (`minTPD >= -1e-5`, `fug <= 1e-8`, `bal <= 1e-8`), and `763` explicit `Err(NotConverged)` outcomes (`CO2/C1/N2`: 0 err; `CO2/C1/H2O`: 327 err; `CO2/N2/H2O`: 375 err; `H2O/C1/C2`: 20 err; `CO2/C1/C3`: 37 err; `CO2/N2/C2`: 4 err — failing closed in 3-fluid-phase `V+L1+L2` / `L1+L2+S` or strongly immiscible regimes outside 2-fluid / single-solid `V+L+S` scope).
- Physical `fugacity_water_in_hydrate_tpx == fugacity_water_in_hydrate_tvn` agreement on both `Cubic` (SRK) and `Cpa` (CPA-SRK) mixtures, plus one-sided FD regression of zero-loading guest mole derivative `df_dn[CO2]` on SRK `C1/CO2/H2O` at `270 K`, `1e-3 m^3`, `n = [0.99, 0.0, 0.01]`.
- Strict fixture-manifest validation in `tests/hydrates_solids_vls.rs` with negative tests rejecting truncated (35-row), wrong-header, wrong-scalar-count, `NaN`, and tag-mismatched override files.
- Centered finite-difference verification of `fugacity_water_in_hydrate_tvn` (`df_dt`, `df_dv`, `df_dn`), exact `poynting_water_ice` `df_dt`, and all three hydrate curve analytic Jacobians (`hyd_single_diff_newton_tv`, `hyd_twoph_diff_newton_tv`, and the fixed `hyd_threeph_diff_newton_tv` row `2*nc+1`).

## Supported Domain Limits and Remaining Gaps

- **Solid EOS species**: `H2O` (ice Ih via `SolidWater`, `0 < T <= 500 K`, `-1 MPa <= P <= 1000 MPa` in the underlying IAPWS-06 correlation) and `CO2` (dry ice via `SolidCo2`, Trusler 2011 polynomial below the CO2 critical region). Multiple solids (`CO2` and `H2O`) may be registered on a `SolidEos` instance for per-solid properties and single-solid-at-a-time `vls_tp_flash` selection; simultaneous precipitation of two distinct solid species at a single `(T, P, z)` returns `Error::Unsupported`.
- **Hydrate structure & guests**: Structure I (`sI`) clathrate hydrate only (matching `src/hydrate.f90`), requiring `H2O` in the mixture. The 7 shipped Kihara records in `KIHARA_DATABASE` cover **`CO2` and `C1`** (5 records for `CO2`, 2 for `C1`); other species (`N2`, `O2`, `AR`, `H2S`, etc.) receive zero Langmuir constants with the shipped parameter table.
- **Multi-phase hydrate appearance curves**: `HydrateModel<Cubic>::map_hydrate_appearance_curve` maps single-phase and two-phase fluid + hydrate appearance segments (including trace-water mixtures crossing the host-fluid condensation envelope via Gibbs stability + minimum-Gibbs phase-jump detection). Live `HYDRATE_MAP` qualification checks the 4 endpoint coordinates `(T_lo, P_lo, T_hi, P_hi)` for one `CO2,H2O` curve. Three-phase `L1+L2+V` fluid-envelope tracing (`multi_phase_envelope_tv`) is not yet ported; the standalone 3-phase hydrate Newton and extrapolation primitives (`hyd_threeph_fun_newton_tv`, `hyd_threeph_diff_newton_tv`, `newton_three_phase_fluid_hydrate_curve`, `hyd_threeph_newton_tv_extrapolate`) are implemented and finite-difference verified.
- **VLS flash scope**: `SolidEos::vls_tp_flash` supports `Cubic` fluid models across single-phase fluid, pure solid, two-phase `S+V`/`S+L` (with residual fluid stability verified), and three-phase `V+L+S`. For `Cpa`, pure-component / single-active-component feeds resolve directly under CPA (vapor, liquid, or solid); multicomponent `Cpa` flashes return explicit `Error::Unsupported` until general CPA mixture VLE stability/flash support is implemented.

## Release Benchmark Baselines

Measured in isolation (no concurrent test activity) with
`cargo bench --bench hydrates_solids_vls` (5 rounds, release profile with thin
LTO, Windows x86_64). The `vls_tp_flash_binary_sv` benchmark runs the 10
unchanged binary `PR CO2/N2` inputs (`T = 192.0..196.5 K`, `500 kPa`,
`z = [0.95, 0.05]`, all resolving to `[Vapor, Solid]`), and
`vls_tp_flash_ternary_vls` runs a preflight assertion verifying every benchmark
temperature (`PR CO2/C1/N2`, `z = [0.92, 0.056, 0.024]`, `3 MPa`,
`T = 212.9..213.3 K`) reaches a common-tangent-certified 3-phase `V+L+S`
assemblage:

| Benchmark | Median | Min | Max | Checksum |
|---|---:|---:|---:|---:|
| `solid_eos_h2o_srk_thermo` | 166.6 ns | 163.9 ns | 221.2 ns | `-5.039064e5` |
| `solid_eos_co2_pr_thermo` | 173.8 ns | 166.6 ns | 210.1 ns | `-1.677577e5` |
| `solid_eos_h2o_cpa_thermo` | 164.7 ns | 161.5 ns | 209.7 ns | `-4.752802e5` |
| `hydrate_langmuir_kihara_co2_n2_h2o` | 3.53 us | 3.31 us | 3.59 us | `1.701844e0` |
| `hydrate_fugacity_tvn_srk` | 5.78 us | 5.69 us | 6.19 us | `1.771705e6` |
| `hydrate_fugacity_tvn_cpa` | 31.29 us | 30.64 us | 31.70 us | `1.444775e6` |
| `hydrate_curve_2ph_newton_srk` | 75.70 us | 73.93 us | 84.94 us | `5.294676e5` |
| `solid_three_phase_line_co2_n2` | 400.99 us | 392.53 us | 419.98 us | `4.315541e5` |
| `vls_tp_flash_binary_sv` | 40.18 us | 38.86 us | 41.80 us | `1.873007e3` |
| `vls_tp_flash_ternary_vls` | 103.40 us | 98.01 us | 120.73 us | `2.779310e2` |

Compared against the prior heads (`919ca8ee`, where redundant stability checks and
convex fallback drove `vls_tp_flash_binary_sv` to `431.59 us` under `cargo bench`
and `416–422 us` in standalone serialized release probes vs `46–53 us` at
`edce6574`, and `851e08fa`, where feed-coupled ternary `V+L+S` ran in `395.68 us`),
reusing `two_phase_tp_flash` stability evidence preserves `vls_tp_flash_binary_sv`
at `40.18 us` (`40.87 us` median / `39.66–43.34 us` range in standalone
un-LTO'd serialized release runs with identical checksum `1.873007e3` and
`[Vapor, Solid]` phase identities), while the feed-independent 4x4 ternary
coexistence solver brings `vls_tp_flash_ternary_vls` down to `103.40 us`
(`100.37 us` standalone, checksum `2.779310e2`, ~3.8x faster than `851e08fa` and
~3.5x faster than `919ca8ee`'s uncertified `360.58 us`) with full common-tangent
stability certification enabled. Across all four `PR CO2/C1/H2O` `208 K / 3 MPa`
feeds (`[0.5, 0.25, 0.25]`, `[0.75, 0.125, 0.125]`, `[0.75, 0.10, 0.15]`,
`[0.92, 0.056, 0.024]`), standalone certified `V+L+S` averages `688.41 us` median
(`660.84–776.44 us`, checksum `1.414983e2`).
