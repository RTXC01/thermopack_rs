# CPA second derivatives & mixing, UMR/VTPR, HV/WS, apparent composition, tuning, and complex model initializers

This document records the scope, qualification, verified upstream defects, and
release hot-path performance of the native Rust ports covering:

- Complete **CPA** second `(T, V, n)` Helmholtz derivatives, TP state
  derivatives, and cubic mixing (`VdW`, `HuronVidal1`, `HuronVidal2`,
  `WongSandler` / `cbMixWSCPA`, `HvWongSandler`),
- **UMR / VTPR** and **HV / Wong-Sandler** (`cbMixHVWongSandler`,
  `fidel_alpha`) cubic mixing rules and power-mean covolume mixing
  (`b_exponent` / `lowcase_bij` / `calc_bmix_cubic`),
- **`src/apparent_composition.f90`** (`rust/src/apparent_composition.rs`),
- **`src/tuning.f90`** (`rust/src/tuning.rs`, plus `Unifac` group-interaction
  getters/setters and critical-parameter redefinition),
- **`src/complexmodelinit.f90`** (`rust/src/complex_model.rs`: `init_vtpr`,
  `init_umr`).

## Architecture & reuse

- `rust/src/cpa.rs` composes `Cubic` with the shared Wertheim TPT1 association
  engine in `rust/src/association.rs` (`AssociationParams::for_cpa`,
  `AssociationRdfProvider`), replacing all prior finite-difference derivatives in
  `PreparedCpa` (`pressure_and_derivatives`, `fugacity_coefficients`, `state`,
  `volume`, `saturation_pressure`) with exact analytical derivatives and fixing
  the prior `PreparedCpa::state` `s_total` double-counting of `R ln Z`.
  `Cpa::with_options` preserves the legacy EOS-agnostic binary parameter lookup,
  while `Cpa::with_cpa_options` exposes explicit EOS-specific `"CPA-SRK"` /
  `"CPA-PR"` selection, cubic mixing rules, and Peneloux volume translation
  (`CpaOptions::volume_translation`, `set_volume_translation_enabled`,
  `enable_volume_translation`). `PreparedCpa::volume` filters for
  pressure-closing, mechanically stable roots (`dP/dV < 0`) and returns a sole
  stable root for `Liquid`, `Vapor`, and `MinimumGibbs`; `PreparedCpa::saturation_pressure`
  re-prepares whenever its argument differs from the prepared temperature.
- `Cubic::residual_helmholtz_tv` and `PreparedState::residual_helmholtz_tv_unit`
  provide the complete 10-block reduced residual Helmholtz energy (`F..F_nn`) in
  unit-mole coordinates with exact Euler scaling across all cubic mixing rules,
  alpha correlations, quantum beta (carrying the full temperature-dependent
  covolume jet through UNIFAC/UMR/VTPR attraction and explicitly rejecting
  variable-beta combinations on HV/NRTL/WS/HVWS), power-mean `b_exponent`, and
  volume translation.
- `wong_sandler::hv_wong_sandler_mix` and `hv_wong_sandler_ab_values` implement
  the exact analytic equivalent of Fortran `calc_Q_HVNRTL` without hyperdual
  overhead, and fix pre-existing asymmetric `(tau_ij, alpha_ij)` transpose
  indexing in `rust/src/excess_gibbs.rs` (`hv_nrtl_kernel` and `hv_nrtl_value`).
- `apparent_composition::ApparentComposition` ports `apparent_constructor`,
  `apparent_to_real_mole_numbers`, `real_to_apparent_diff`,
  `real_to_apparent_differentials`, `TP_lnfug_apparent`, and `getModFugacity`
  (atomic in-place validation, equal-dimension nonidentity dissociation, and
  zero-stoichiometry guards so absent salts do not produce `NaN` for present
  salts).

## Live exact-source parity & independent qualification

Pinned live Fortran parity is implemented in
`tools/rust_port/cpa_cubic_tuning_probe.f90` and
`tools/rust_port/validate_cpa_cubic_tuning.py`, integrated into both the
`native` (`--self-test` under `python` and `python -O`) and `source-parity`
jobs of `.github/workflows/rust.yml`.

- **Committed fixture**: `tests/fixtures/cpa_cubic_tuning.csv` (verified by
  `tools/rust_port/verify_fixtures.py` and `tests/fixtures/cpa_cubic_tuning.metadata.json`).
- **57 live exact-source cases (1,246 scalar comparisons)** across 8 categories
  with pinned unique case IDs, categories, and expected output tags validated
  independently in both `tests/cpa_cubic_tuning.rs` and
  `tools/rust_port/validate_cpa_cubic_tuning.py`:
  - `CPA_TVN` (19 cases): pure `H2O` (4C, 2B `SINTEF`, original CS RDF), `MEOH`,
    `ETOH`, `NH3` (`3B-SINTEF`, `4B-SINTEF`), binary `H2O+CO2`/`CO2+H2O`,
    `H2O+ETOH`, `H2O+MEOH` (`Standard` and `Elliot`), `H2O+C1`, `H2O+C3`,
    ternary `H2O+MEOH+C1`, and CPA with `HV1`, `HV2`, and `WSCPA` (`1e-10` rel /
    `1e-11` abs on all 10 Helmholtz blocks and `X_k`).
  - `CPA_TP` (10 cases): liquid and vapor `v`, `Z`, `H_res`, `H`, `S_res`, `S`,
    `ln(phi)` with all analytical `(T, P, n)` derivatives and speed of sound,
    including `WSCPA` (`1e-8` rel / `1e-9` abs).
  - `CUBIC_TVN` (8 cases) & `CUBIC_TP` (4 cases): `MixingRule::Umr` (via
    `init_cubic(..., mixing='UMR')`), `MixingRule::Vtpr`, `init_vtpr`, and
    tuned binary/ternary `HVWongSandler` (`1e-10` TVN, `1e-8` TP). Note: live
    exact-source cases qualify `MixingRule::Umr` directly; `init_umr` /
    `init_umr_with_refs` are verified independently in Rust because upstream
    `complexmodelinit::init_UMR` aborts on `"UMR"` alpha lookup.
  - `FIDEL` (4 cases): `fidel_alpha` (`1e-12` rel).
  - `BMIX` (2 cases): `lowcase_bij` and `calc_bmix_cubic` at `s = 4/3` and
    `s = 2.0` (`1e-12` rel).
  - `APPARENT` (3 cases): `H2O+NaCl`, `H2O+NaCl+CaCl2` (common ion `Cl-`), and
    identity mapping across all mole, Helmholtz-differential, fugacity, and
    `mod_fugacity` outputs (`1e-10` rel).
  - `TUNING` (7 cases): `HV2`, `WS`, `TWU`/`MC`/`QUANTUM` beta, alpha names
    (`SW`/`PR78`), asymmetric `kij` + `lij`, quadratic volume shift, and active
    UNIFAC group-interaction getter (`1e-10` rel).
- **7 live upstream Fortran defect probes** verified directly against
  `.reference/thermopack.dll` (`init_umr`, `cpa_hv1_init`, `cpa_hv2_init`,
  `cpa_setkijandji`, `cpa_setlijandji`, `cpa_setkij_single`,
  `vtpr_bmix_defect`, `apparent_nan`, `scheme_1ea`). All 8 verified upstream
  defects are documented in [baseline-defects.md](baseline-defects.md).
- **Independent Rust verification (`tests/cpa_cubic_tuning.rs`)**:
  - Central finite-difference checks of all 10 TVN Helmholtz blocks and Maxwell
    symmetry across CPA (`VdW`, original RDF, `Elliot`, `HV2`, `WS`, `CPA-PR`
    `HvWongSandler`, constant and temperature-dependent quadratic volume-shifted
    CPA), `init_vtpr` (`s = 4/3`, including quantum beta covolume-jet FD
    closure), `init_umr` (`s = 2.0`), and `QuantumCubic` + `b_exponent = 2.0`,
    plus `fugacity_derivatives_into` and TP partial-molar vs raw-mole
    conventions.
  - Single-root CPA liquid recovery (280 K / 500 kPa pure `H2O` for `Liquid`,
    `Vapor`, and `MinimumGibbs`), positive-pressure conditioning-aware closure
    at ultra-low pressures (300 K / `1e-8 Pa` and 500 K / `1e-10 Pa`), active
    translated physical-volume boundary recovery on both sides of `P_limit`
    (`c = 1.7948982543002408e-5`, interior `V = 1e-13 m^3/mol` and `P_limit - 0.001/-0.005 Pa`
    liquid roots vs sole-vapor fallback at `P_limit + 0.001/+0.005 Pa`),
    EOS-coordinate cancellation-free `P_n` / partial molar volume extensivity
    and binary shifted CPA FD/Gibbs-Duhem checks, and prepared saturation
    temperature mismatch re-preparation.
  - Euler homogeneity (`F = sum_i n_i F_n[i] + V F_V`), scaling invariance from
    `1e-140` to `1e12` mol (`calc_bmix_cubic` down to `5e-201` mol), and exact
    zero-mole infinite-dilution `X_k` / `F_n` limits.
  - Equal-dimension nonidentity dissociation, asymmetric salt-salt fugacity
    Jacobian row/column order (`Na+/K+`), multi-salt absent-ion non-`NaN` and
    atomic `mod_fugacity` rollback in `ApparentComposition`; atomic CPA
    association updates; legacy vs EOS-specific CPA-PR selection; WS dimension
    and `HvWongSandler` guards; unified variable-beta + WS/HVWS rejection across
    both value (`ExtCsp::shape_factors`, `ExtCsp::volume_tp`) and derivative
    (`ExtCsp::pressure_tv`, `Cubic::prepare`) paths; `set_unifac_group_interaction`;
    rollback-safe `redefine_critical_parameters`; and negative fixture-validator
    tests.

## Hot-path release performance (`cargo bench --bench cpa`)

Directly measured with `cargo bench --bench cpa` (`--release` profile, Windows
x86_64, 5 rounds per benchmark; checksums emitted directly by `rust/benches/cpa.rs`).
Constant-beta excess-Gibbs models (`NRTL`, `HV1`, `HV2`, ordinary `VTPR`/`UMR`)
keep the lean allocation-free constant-beta path (`excess_gibbs_cubic_mix_with_covolume`),
while dynamic/quantum beta dispatches to `excess_gibbs_cubic_mix_with_covolume_jet`.
On already-valid CPA hot paths (`cpa_h2o_280k_vol_liquid`), no fallback bracketing
runs; on one-root opposite-phase fallback (`cpa_h2o_280k_vol_vapor` and
`cpa_h2o_280k_vol_min_gibbs`), early spinodal-bounce detection, downward 32-step
EOS-volume scanning, and safeguarded Newton-bisection bound fallback latency:

| Benchmark | Median | Min | Max | Raw Checksum |
|---|---:|---:|---:|---:|
| `cpa_h2o_pressure_and_derivs` | 3.14 us | 3.10 us | 3.39 us | `5.054958e5` |
| `cpa_h2o_state` | 4.79 us | 4.58 us | 6.09 us | `3.781296e6` |
| `cpa_h2o_280k_vol_liquid` (direct root) | 30.20 us | 29.36 us | 31.41 us | `8.851706e3` |
| `cpa_h2o_280k_vol_vapor` (one-root fallback) | 200.90 us | 187.96 us | 209.73 us | `1.770341e3` |
| `cpa_h2o_280k_vol_min_gibbs` (one-root fallback) | 206.45 us | 200.55 us | 217.63 us | `1.770341e3` |
| `cpa_bin_tvn_prepared` (10-block TVN) | 8.81 us | 8.29 us | 8.90 us | `-1.025117e5` |
| `cpa_bin_state_tp` (root + full TP derivs) | 51.91 us | 49.24 us | 57.50 us | `1.412377e5` |
| `cpa_hv2_tvn_prepared` | 8.45 us | 7.71 us | 9.14 us | `-1.959235e6` |
| `cubic_hvws_prepare_tvn` (analytic Q) | 1.65 us | 1.53 us | 1.87 us | `-1.180066e4` |
| `cubic_vtpr_prepare_tvn` (`s = 4/3`) | 4.47 us | 4.11 us | 5.38 us | `-4.150228e4` |
| `cubic_umr_prepare_tvn` (`s = 2.0`) | 4.64 us | 4.47 us | 4.89 us | `-2.464302e4` |
| `apparent_tp_lnfug_3x5` | 0.44 us | 0.43 us | 0.59 us | `1.792586e5` |

## Remaining gaps outside this PR

- Generic mixture flashes, phase envelopes, spinodals, and critical-point
  solvers for CPA remain with the equilibrium/flash roadmap entries.
- Electrolyte EOS models consuming `ApparentComposition` remain with their own
  roadmap entry.
