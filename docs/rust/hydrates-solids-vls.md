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
  `specific_entropy_vlws`, `format_current_phases`), and `SolidEos::vls_tp_flash`
  handling fluid-only, pure solid, two-phase S+V/S+L, and three-phase V+L+S
  equilibria with exact fugacity and material-balance closure.
- **Clathrate hydrates (`hydrate.rs`, `hydrate_curves.rs`)**: Ports structure I
  (sI) van der Waals–Platteeuw cell model with all 7 Kihara database records
  (`CO2`, `C1`, `N2`, `O2`, `AR`, `H2S`), allocation-free 61-point Gauss–Kronrod
  `K61` Langmuir integration, water reference fugacity via either coupled ice Ih
  (`use_solid_eos = true`) or Poynting-corrected saturation (`use_solid_eos = false`),
  empty-hydrate fugacity, physical `fugacity_water_in_hydrate_tpx` +
  `baseline_fugacity_water_in_hydrate_tpx`, full TVn derivatives
  `fugacity_water_in_hydrate_tvn`, and 1-phase, 2-phase, and 3-phase fluid +
  hydrate Newton/extrapolation/continuation solvers plus
  `HydrateModel<Cubic>::map_hydrate_appearance_curve`.

## Live Exact-Source Fortran Parity

`tools/rust_port/validate_hydrates_solids_vls.py` compiles and runs
`tools/rust_port/hydrates_solids_vls_probe.f90` directly against the exact-source
Fortran reference library (`.reference/thermopack.dll` / `libthermopack.so`),
runs all 5 live upstream defect probes, and checks 47 pinned numerical cases in
`tests/fixtures/hydrates_solids_vls.csv` via `tests/hydrates_solids_vls.rs`:

| Category | Cases | Models / Coverage |
|---|---:|---|
| `SOLID_COUPLED` | 7 | `H2O` (SRK, PR, CPA-SRK, pure & `CO2,H2O`), `CO2` (PR, pure & `CO2,N2`): `s0`, `h0`, `ln f`, `d/dT`, `d/dP`, `v`, `h`, `dh/dT` (baseline), `dh/dP`, `s`, `ds/dT`, `ds/dP`, triple `(T, P)` |
| `SOLID_FORMING` | 3 | `is_forming_solid` for `CO2,N2` (PR, forming & non-forming) and `CO2,H2O` (SRK, liquid) |
| `VLS_SINGLE` | 4 | `vls_thermo`, `vls_specific_volume`, `vls_enthalpy_baseline`, `vls_entropy` across `SOLIDPH`, `VAPPH`, `LIQPH` |
| `VLS_VLWS` | 2 | `specific_volume_vlws`, `specific_enthalpy_vlws`, `specific_entropy_vlws` on multiphase VLWS states |
| `SOLID_SINGLE_EQ` | 3 | `solid_fluid_eq_single_comp` across vapor and liquid solid-fluid equilibrium branches |
| `SOLID_POINT_ENV` | 3 | `solid_point_on_envelope` + `newton_extrapolate_solid` (fixed `T` & fixed `P`, vapor & liquid) |
| `SOLID_THREE_PH` | 3 | `triple_area_edge` (lower/upper), `three_phase_line_temperature`, `triple_line_diff` (`CO2,N2` binary & `CO2,C1,N2` ternary) |
| `SOLID_CORR_SCALED` | 4 | `sublimation_line_scaled_to_eos` and `melting_line_scaled_to_eos` on SRK and PR |
| `HYDRATE_KERNEL` | 5 | `P_triple`, Kihara `w/(kT)`, integrand + `(T, r)` derivatives, `r0`/`dr0/dT`, and Langmuir `(C, dC/dT)` across `DEFAULT` and `AVALONITIS` |
| `HYDRATE_POYNTING` | 2 | `poynting_water_ice` (`fug_w`, baseline `df/dT`, `df/dP`) at 250 K and 270 K |
| `HYDRATE_TVN` | 6 | `fugacity_water_in_hydrate_tvn` (`fug_wh`, `df/dT`, `df/dV`, `df/dn`), `baseline_fugacity_water_in_hydrate_tpx`, and `pure_water_melting_temperature` across SRK, PR, and CPA-SRK, both `use_solid_eos = true` and `false` |
| `HYDRATE_CURVE_1PH` | 3 | `newton_single_phase_fluid_hydrate_curve` under `LogT`, `LogV`, and `LogP` specifications |
| `HYDRATE_CURVE_2PH` | 1 | `newton_two_phase_fluid_hydrate_curve` at `beta = 0.99` on `CO2,H2O` (SRK) |
| `HYDRATE_MAP` | 1 | `map_hydrate_appearance_curve` on `CO2,H2O` (`0.9999, 0.0001`, SRK, 1 kPa to 15 MPa) verifying single-phase vapor -> two-phase CO2 VLE -> single-phase liquid CO2 endpoint parity |
| Live defect probes | 5 | Verified live against `.reference/thermopack.dll` (`hydrate_tpx_missing_x`, `hydrate_kihara_unmatched_fallback`, `hydrate_poynting_dt`, `solid_fluid_eq_spect`, `solid_h2o_cp_mw`) |

Note: `validate_hydrates_solids_vls.py` is wired into `.github/workflows/rust.yml`
(`--self-test` under `python` and `python -O` in `native`, and live
`--compiler /usr/bin/gfortran-13` execution in `source-parity`).

## Independent Rust Verification

`tests/hydrates_solids_vls.rs` additionally qualifies behavior beyond raw
source parity (especially where upstream Fortran has defects):

- Melting-point reference closure (`ln f_ice == ln f_liquid`) at `(273.152519 K, 101325 Pa)` on SRK, PR, and CPA-SRK.
- Centered finite-difference verification of physical `H2O` `solid_enthalpy` `dt` (without double molar-mass scaling).
- Centered finite-difference verification of `sat_solid` (`df_dt`, `df_dp`, exact `df_dbeta_sol`) and `sat_diff_newton_three_ph` (`VarFluid` at `beta = 0.3, 0.7` and `VarSolid`).
- `solid_fluid_eq_single_comp` `FixedPressure <-> FixedTemperature` round-trip closure.
- `vls_tp_flash` equilibrium fugacity (`< 1e-8`) and material-balance (`< 1e-12`) closure across single-phase vapor, binary `S+V`, and ternary `V+L+S`, plus `inverse_phase_mapping_vlws` validation guards and single/mixture `solid_envelope_plot`.
- Physical `fugacity_water_in_hydrate_tpx == fugacity_water_in_hydrate_tvn` agreement on both `Cubic` (SRK) and `Cpa` (CPA-SRK) mixtures.
- Centered finite-difference verification of `fugacity_water_in_hydrate_tvn` (`df_dt`, `df_dv`, `df_dn`), exact `poynting_water_ice` `df_dt`, and all three hydrate curve analytic Jacobians (`hyd_single_diff_newton_tv`, `hyd_twoph_diff_newton_tv`, and the fixed `hyd_threeph_diff_newton_tv` row `2*nc+1`).

## Supported Domain Limits and Remaining Gaps

- **Solid EOS species**: `H2O` (ice Ih via `SolidWater`, `0 < T <= 500 K`, `-1 MPa <= P <= 1000 MPa` in the underlying IAPWS-06 correlation) and `CO2` (dry ice via `SolidCo2`, Trusler 2011 polynomial below the CO2 critical region). Only one active solid species per `SolidEos` instance (matching upstream `solid_init` single-solid array layout).
- **Hydrate structure & guests**: Structure I (`sI`) clathrate hydrate only (matching `src/hydrate.f90`), requiring `H2O` in the mixture and guest Kihara parameters from `KIHARA_DATABASE` (`CO2`, `C1`, `N2`, `O2`, `AR`, `H2S`; non-guest components receive zero Langmuir constants).
- **Multi-phase hydrate appearance curves**: `HydrateModel<Cubic>::map_hydrate_appearance_curve` maps single-phase and two-phase fluid + hydrate appearance segments (including trace-water mixtures crossing the host-fluid condensation envelope via Gibbs stability + minimum-Gibbs phase-jump detection). Three-phase `L1+L2+V` fluid-envelope tracing (`multi_phase_envelope_tv`) is not yet ported; the standalone 3-phase hydrate Newton and extrapolation primitives (`hyd_threeph_fun_newton_tv`, `hyd_threeph_diff_newton_tv`, `newton_three_phase_fluid_hydrate_curve`, `hyd_threeph_newton_tv_extrapolate`) are implemented and finite-difference verified.
- **VLS flash scope**: `SolidEos::vls_tp_flash` supports cubic and CPA fluid models for single-phase fluid, pure solid, two-phase `S+V`/`S+L`, and three-phase `V+L+S` (`Cubic` fluid VLE); `CPA` three-phase `V+L+S` flashes await general CPA mixture VLE flash support.

## Release Benchmark Baselines

Measured with `cargo bench --bench hydrates_solids_vls` (5 rounds, release profile with thin LTO, Windows x86_64):

| Benchmark | Median | Min | Max |
|---|---:|---:|---:|
| `solid_eos_h2o_srk_thermo` | 220.0 ns | 199.1 ns | 233.2 ns |
| `solid_eos_co2_pr_thermo` | 221.0 ns | 194.0 ns | 238.8 ns |
| `solid_eos_h2o_cpa_thermo` | 233.7 ns | 226.3 ns | 248.7 ns |
| `hydrate_langmuir_kihara_co2_n2_h2o` | 3.31 us | 3.21 us | 3.46 us |
| `hydrate_fugacity_tvn_srk` | 5.48 us | 5.41 us | 5.71 us |
| `hydrate_fugacity_tvn_cpa` | 38.76 us | 35.62 us | 42.48 us |
| `hydrate_curve_2ph_newton_srk` | 76.37 us | 71.88 us | 84.30 us |
| `solid_three_phase_line_co2_n2` | 399.87 us | 396.34 us | 466.08 us |
| `vls_tp_flash_binary_sv` | 52.77 us | 50.95 us | 55.10 us |
| `vls_tp_flash_ternary_vls` | 48.23 us | 47.17 us | 55.21 us |
