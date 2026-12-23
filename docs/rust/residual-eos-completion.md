# Residual-EOS Family Completion (Roadmap PR 8)

This milestone completes the residual-EOS family surfaces assigned to roadmap
PR 8 while keeping generic multi-model flashes (PR 9), generic saturation &
critical solvers (PR 10), and FFI/packaging in their later milestones.

## Scope & Architecture

- **Three-parameter cubics (`SW` and `PT`)** — `rust/src/cubic.rs`,
  `rust/src/alpha.rs`, `rust/src/excess_gibbs.rs`, `rust/src/tuning.rs`,
  `rust/src/thermo_model.rs`:
  - Full Schmidt–Wensel (`CubicKind::SchmidtWenzel`, `"SW"`) and Patel–Teja
    (`CubicKind::PatelTeja`, `"PT"`) pure/mixture EOS with component-specific
    `(m1_i, m2_i)` parameters, mole-fraction-averaged mixture `(m1, m2)` and
    exact composition derivatives, `Classic`/`Twu`/`Mc` alpha correlations,
    classical VdW mixing, Peneloux volume translation, full TP/TV/virial/`F_VVV`
    derivatives, rollback-safe `redefine_critical_parameters`, and exact
    component-permutation-invariant `pseudo_critical` solves (fixing Fortran
    `src/cubic.f90:1094-1098`'s PT component-1 placeholder).
  - Non-VdW excess-Gibbs mixing rules and variable covolume `beta` on `SW`/`PT`
    fail closed with `Error::Unsupported`.
- **Non-`"DEFAULT"` multiparameter reference states** —
  `rust/src/multiparameter.rs`, `rust/src/multiparameter_ideal_mixture.rs`,
  `rust/src/thermo_model.rs`:
  - Adds `MeosReferenceState` (`Default`, `Iir`, `Nbp`, `Ashrae`, `Idgas`,
    `TriplePoint`) with `Multiparameter::with_reference_state`,
    `MultiparameterIdealMixture::with_reference_state`, and
    `ThermoModel::init_multiparameter(..., ref_state)` applying exact linear
    Helmholtz shifts `delta_a0(tau) = a1 + a2 * tau` so `P`, `Cp`, `Cv`, and
    speed of sound remain invariant while `(h, s)` satisfy the chosen reference
    definition.
- **`MultiparameterIdealMixture` (`NIST_MEOS_MIX`) completion** —
  `rust/src/multiparameter_ideal_mixture.rs`, `rust/src/multiparameter.rs`,
  `rust/src/thermo_model.rs`:
  - Adds `total_tp` (`MultiparameterIdealMixtureTotalState`) with total
    calorics (`H`, `S`, `G`, `U`, `A`, `Cp`, `Cv`, speed of sound) and full
    unconstrained mole derivatives (`dV/dn_i`, `dZ/dn_i`, `dH/dn_i`, `dS/dn_i`,
    `dG/dn_i = mu_i`, `d(mu_i)/dn_j`), plus `ideal_helmholtz_tv` dispatched via
    `ThermoModel::fideal_ne_tv`.
  - Evaluates the exact logarithmic ideal-gas density dependence directly in
    `PreparedMultiparameter::ideal_helmholtz` (no `1 / rho^2` division) and
    applies a consistent trace/zero-mole convention across TP and TV: strictly
    positive representable trace moles (including below `LOG_CUTOFF = 1e-100`,
    tested at `1e-120` in TP and `1e-160` in TV) use exact logarithms and exact
    Hessians `d(mu_i)/dn_j`, while exact zero moles use `LOG_CUTOFF`
    regularization.
  - Selective residual-only / scalar-volume facade routes (`molar_volume_tp`,
    `zfac_tp`, `fugacity_tp`, `enthalpy_tp`, `entropy_tp`, `gibbs_tp`) avoid
    unnecessary `ideal_jet` evaluations and intermediate allocations on
    `ThermoModel` calls. All direct (`total_tp`) and selective (`ThermoModel`)
    `Phase::MinimumGibbs` routes share one canonical dimensionless residual
    Gibbs decision (`g = sum_i (n_i / N) * ln_phi_i`, collapsing to
    `PhaseFlag::Single` only when `|v_l - v_v| <= 1e-12 * max(v_l, v_v)`,
    otherwise selecting `Liquid` for `g_liq <= g_vap` and `Vapor` for
    `g_vap < g_liq`). Note on near-coexistence discontinuities: because
    dimensionless `ln_phi` is reference-state invariant and avoids `H - T*S`
    cancellation noise, at a knife-edge near-tie (e.g. `C3/R134A`, `IIR`,
    `[0.6, 0.4]`, `320 K`, `1,434,400.025315989 Pa`) the canonical decision is
    guaranteed identical across all direct/selective routes and across
    `"DEFAULT"`/`"IIR"` reference states, even where `c460520`'s unshared
    `H - T*S` comparison previously rounded onto the opposite branch.
  - Preserves fail-closed `Error::Unsupported` on `fres_ne_tv` and
    `fres_vvv_tv` (matching upstream `TV_CalcFres`).
- **MBWR completion** — `rust/src/mbwr.rs`, `rust/src/mbwr_density.rs`,
  `rust/src/mbwr_initialization.rs`, `rust/src/mbwr_equilibrium/coexistence.rs`,
  `rust/src/mbwr_caloric.rs`, `rust/src/mbwr_caloric/mbwr_flash.rs`,
  `rust/src/mbwr_caloric/mbwr_response.rs`:
  - Near-critical Maxwell equal-area refinement in `coexistence.rs` (16-point
    Gauss–Legendre integral $\int_{\rho_v}^{\rho_l}(P(T,\rho)-P)/\rho^2\,d\rho$
    in linear pressure whenever the spinodal loop is narrow `< 1e-3 * P` and
    density span `< 0.25 * rho_v`, leaving ordinary temperatures untouched),
    requiring spinodal loop width `> 128 * EPSILON * P` (so `~10 * EPSILON * P`
    pressure-polynomial roundoff stays well below the loop) and converging to
    `4 * EPSILON * P` (`<= 2%` of loop width), eliminating `mu_l - mu_v`
    cancellation noise near `Tc` so coexistence pressure and endpoints remain
    smooth down to `Tc * (1 - 1.6e-10)` while failing closed when the spinodal
    loop collapses into pressure roundoff (`<= 128 * EPSILON * P`).
  - Model-specific pure flashes (`tp_flash`, `saturated_flash`, `ph_flash`,
    `ps_flash`, `uv_flash`, `sv_flash`, `equilibrium_tv`) reusing qualified
    MBWR coexistence and caloric kernels, with resilient near-critical upper
    saturation bracketing (non-monotone ladder down to `1e-11`, local stencil
    around Clapeyron extrapolation, denser interior probes, up to 20 safeguarded
    Clapeyron-Newton polish iterations plus `±4 ULP` local pressure polish, and
    conditioning-aware pressure acceptance bounded by both `2e-11 * P` and
    `1e-2 * (rho_l - rho_v) * min((dP/drho)_l, (dP/drho)_v)`, requiring
    `<= 16 * EPSILON * P` for direct early exit),
    certified homogeneous fallback outside any unresolved near-critical
    saturation band, coupled 2D `(ln T, ln rho)` homogeneous refinement with
    shared validated homogeneous volume readback across `equilibrium_properties`,
    `equilibrium_response`, and `equilibrium_speed_of_sound` (rejecting
    tampered, unstable, off-branch, or out-of-domain stored volumes), and
    consecutive-ULP coexistence endpoint refinement within `<= 64 * EPSILON * P`
    with strict caller caloric residual certification
    (`options.scaled_tolerance * cal_scale`) so exact saturated endpoints
    (`beta = 0.0` and `1.0`, including near-critical) retain `TwoPhase`
    identity across platforms while neighboring homogeneous states (`±1e-8 K`,
    `±1e-9 K`, `±1e-10 K`) remain homogeneous and close public readback within
    the requested tolerance.
  - Equilibrium TP response (`equilibrium_response`) and equilibrium speed of
    sound (`equilibrium_speed_of_sound` physical + `baseline_equilibrium_speed_of_sound`).
  - Physical SI `Mbwr::stable_density` filtering every legacy candidate for
    positivity, pressure closure, and mechanical stability and falling back to
    the bounded physical equilibrium solver (`MbwrDensityPath::BoundedPhysicalFallback`)
    when legacy seeds fail or go unstable (e.g. `C3` at `407 K, 100 MPa`, `N2`
    at `139 K, 100 MPa`), alongside exact-source `Mbwr::baseline_stable_density`
    (preserving Fortran's `MBWR_stableDensity` factor-1000 volume unit bug
    separately).
  - Repaired `PreparedMbwrDensity::find_extremum` (fixing Fortran
    `src/mbwr.f90:1443`'s inverted liquid convexity sign and certifying a
    conditioned `dP/drho` residual, requested spinodal curvature, and the
    vapor `P <= p_in` pressure cap on every `found = true` exit, including
    the liquid negative-pressure branch) and `density_meta_extrem` (fixing
    `newton_density`'s `rho_new = -1` overwrite and only publishing
    `MetaExtremum` for certified spinodals).
  - Explicit source-backed legacy metadata diagnostics (`MbwrMetadataStatus`)
    classifying all 65 database fits (`18 DefaultCriticalTable`,
    `14 DefaultCoarseGrid`, `16 ComponentDataOnly`, `1 StoredCriticalOnly`
    (`F2`), `16 CoefficientsOnly`) and `physical_density_parameters(Option<f64>)`.
- **PeTS completion** — `rust/src/pets.rs`, `rust/src/pets_equilibrium.rs`,
  `rust/src/pets_response.rs`:
  - Inherited SAFT interface hooks: `dispersion_tvn`, `hard_sphere_tvn`,
    `alpha_vdw` (`PETS_ALPHA_VDW`), `de_broglie_wavelength`, capped
    `pair_potential` / `pair_potential_with_cap` / `pair_potential_into`, and
    `estimated_critical_parameters`.
  - Analytic third-order volume derivatives (`residual_density_third`,
    `fres_vvv`).
  - Equilibrium TP response (`equilibrium_response`) and equilibrium speed of
    sound (`equilibrium_speed_of_sound` physical + `baseline_equilibrium_speed_of_sound`),
    sharing strict pure-split validation across properties, response, and both
    acoustic paths (accepting valid saturated endpoints while rejecting
    malformed compositions, phase fractions, or off-coexistence pressures).
- **Analytic non-cubic `F_VVV` (`fres_vvv_tv` and `pressure_tv().d2p_dv2`)** —
  `rust/src/association.rs`, `rust/src/multiparameter_equilibrium.rs`,
  `rust/src/mbwr.rs`, `rust/src/mbwr_caloric.rs`, `rust/src/pets.rs`,
  `rust/src/extcsp.rs`, `rust/src/cpa.rs`, `rust/src/multipol.rs`,
  `rust/src/pc_saft.rs`, `rust/src/saft_vrmie/kernel.rs`,
  `rust/src/saft_vrmie/association.rs`, `rust/src/saft_vrmie.rs`,
  `rust/src/hardsphere_wca.rs`, `rust/src/ljs.rs`, `rust/src/ljs_wca.rs`,
  `rust/src/thermo_model.rs`:
  - Exact analytic third volume derivative across all 13 TV-capable EOS
    families (`Cubic`, `Ideal`, `Cpa`, `PcSaft`, `SaftVrMie`, `ExtCsp`,
    `Multiparameter`, `Mbwr`, `Pets`, `LjsBh`, `LjsWca`, `LjsUv`, `LjsUf`),
    including exact 3rd-order envelope-theorem Wertheim TPT1 association
    (`assoc_fres_vvv`), `Jet3` Mie dispersion/chain/RDF, Gross–Vrabec
    multipolar DD/QQ/DQ, and WCA 61-point Gauss–Kronrod cavity derivatives.
  - Preserves fail-closed `Error::Unsupported` for TP-only `LeeKesler` and
    `MultiparameterIdealMixture`, and keeps `speed_of_sound_tv` on a fast
    `pressure_tv_without_d2p_dv2` path so TV acoustics incur zero extra `F_VVV`
    overhead.
- **`LJ-UV` boundary**:
  - `init_lj(model="UV")` is objectively undefined in pinned Fortran `d68c794`
    (`eosLJ_UV` is absent from `src/eosdata.f90` and aborts with `"unknown eos"`).
    `ThermoModel::init_lj("UV")` preserves fail-closed `Error::Unsupported`.

## Qualification Evidence

- **Live exact-source Fortran parity** (`tools/rust_port/validate_residual_eos_completion.py`
  + `tools/rust_port/residual_eos_completion_probe.f90` linked against pinned
  `d68c794` `.reference/thermopack.dll` / `libthermopack.so`):
  - **32 live parity cases** committed in `tests/fixtures/residual_eos_completion.csv`
    (with SHA-256 and probe hash manifest in
    `tests/fixtures/residual_eos_completion.metadata.json`, verified by
    `tools/rust_port/verify_fixtures.py`):
    - `EOSDATA` (`SW`, `PT` indices and classifiers)
    - `CUBIC3_TP` (10 `SW`/`PT` pure & mixture states across classic/TWU/MC
      alpha, liquid/vapor/MINGIBBSPH, pseudo-fluid construction, and `init_thermo`)
    - `CUBIC3_TV` (6 `SW`/`PT` pure & mixture states across all 10 `Fres`
      blocks, `pressure` + `d2P/dV2`, `U`/`A`/`S`/`H`, virials, and `speed_of_sound_TV`)
    - `PETS_SAFT_HOOKS` (4 states covering `dispersion_tvn`, `hard_sphere_tvn`,
      `alpha_vdw`, `de_broglie_wavelength`, capped `pair_potential`,
      `estimated_critical_parameters`, and homogeneous + two-phase
      `sound_velocity_2ph`)
    - `MBWR_COMPLETION` (7 `MBWR19`/`MBWR32` states covering
      `MBWR_stableDensity` and homogeneous + two-phase `sound_velocity_2ph`)
    - `MEOS_MIX_COMPLETION` (3 `NIST_MEOS_MIX` binary/ternary states covering
      residual TP properties, `phi`, and NIST `alpha0` TV `Fideal` blocks)
  - **8 fail-closed live upstream `d68c794` defect probes** (with positive and
    mutation-style negative self-tests under both `python` and `python -O`;
    documented in [baseline-defects.md](baseline-defects.md)):
    1. `lj_uv_unknown_eos`
    2. `meos_ref_state_default` vs `meos_ref_state_iir` (dead-code/no-op)
    3. `mbwr_stable_density_unit_bug`
    4. `mbwr_meta_extrem_overwrite`
    5. `tv_fres_meos_mix_stops`
    6. `tv_fres_vvv_noncubic_stops`
    7. `pt_pseudo_c1_co2` vs `pt_pseudo_co2_c1` (component-order asymmetry)
    8. `mbwr_find_extremum_liquid_sign` (inverted convexity guard)
- **Independent Rust verification** (`tests/residual_eos_completion.rs`, 16 tests):
  - Strict fixture manifest rejection (empty, bad header, truncated, tag
    mismatch, NaN, duplicate case).
  - Centered finite-difference, Euler homogeneity, zero-mole stability,
    `redefine_critical_parameters`, pure saturation, component-permutation
    `pseudo_critical` invariance, and non-VdW/variable-beta rejection for `SW`
    and `PT`.
  - Exact reference-state offset constraints and property invariance across all
    6 `MeosReferenceState` values on `C3` and `R134A`.
  - Unconstrained mole derivatives, Euler summability, Gibbs–Duhem identity,
    TV `Fideal` FD checks, strictly positive trace-mole consistency below
    `LOG_CUTOFF` (`1e-120` in TP, `1e-160` in TV), preserved zero-mole
    regularization, selective `ThermoModel` facade equivalence across
    `Vapor`, `Liquid`, and `MinimumGibbs`, and canonical near-coexistence
    (`C3/R134A`, `IIR`/`DEFAULT`, `320 K`, `1,434,400.025315989 Pa`) full-payload
    agreement across all direct and selective routes for
    `MultiparameterIdealMixture`.
  - MBWR `TP`/`PH`/`PS`/`UV`/`SV`/equilibrium-`TV` round-trips, near-critical
    latent (`190.5535317666352 K` plus `±4 ULP` neighbors and exact `beta = 0.0`
    and `1.0` endpoints across `eps in {2e-6, 1e-6, 1e-7, 6e-10, 5e-10, 3e-10,
    2e-10, 1.8e-10, 1.6e-10}`, plus `Tc * (1 - eps)` splits and cross-fluid
    `N2`/`C3` ordinary & near-critical endpoints verifying phase split, public
    readback closure, and acoustic consistency),
    near-`Pc` homogeneous (`250 K, 4,598,869.97 Pa`), both sides of both
    near-critical (`190.5535317666352 ± {1e-8, 1e-9, 1e-10} K` and
    `Tc * (1 - 2e-6) ± 1e-8 K`) and ordinary (`150 K ± 1e-5 K`)
    saturated endpoints verifying exact caller caloric tolerance on public
    `equilibrium_properties` readback, tampered stored-volume rejection, and
    phase/response/sound preservation, fail-closed rejection of noise-dominated
    spinodal loops (`Tc * (1 - 7e-11)`, `Tc * (1 - 4e-11)`) and unresolved
    near-critical bands (`Pc * (1 - 1e-14)`), isentropic FD for
    homogeneous & two-phase speed of sound, physical bounded-fallback vs
    baseline `stable_density` (`C3` 407 K / 100 MPa and `N2` 139 K / 100 MPa),
    certified vapor & liquid `find_extremum` & `density_meta_extrem` (including
    spinodal-seeded vapor cap enforcement at `1 MPa` vs `2 MPa`), and
    exhaustive 65-record `MbwrMetadataStatus` audit.
  - PeTS SAFT hooks, de Broglie scaling, capped pair potential, homogeneous &
    two-phase response/sound isentropic FD, malformed pure-split rejection, and
    `fres_vvv` FD.
  - Analytic `fres_vvv_tv` and `pressure_tv().d2p_dv2` centered FD verification
    across **27 model/variant configurations** spanning all 13 TV-capable EOS
    families, plus `Error::Unsupported` boundaries for `LeeKesler`,
    `MultiparameterIdealMixture`, and `LJ-UV`.

## Release Benchmark Measurements

Isolated release runs (`[profile.release] lto = "thin", codegen-units = 1`,
5 rounds, Windows x86_64):

### PR 8 Hot-Path Benchmarks (`cargo bench --bench residual_eos_completion`)

| Benchmark | Median (ns) | Min (ns) | Max (ns) | Checksum |
|---|---:|---:|---:|---:|
| `direct_cubic_sw_3comp_thermo` | 670.2 | 655.2 | 826.5 | `1.207645258511e4` |
| `thermo_model_sw_3comp_thermo` | 1086.9 | 1078.2 | 1111.7 | `1.207645258511e4` |
| `thermo_model_sw_3comp_pressure_tv_fvvv` | 1889.7 | 1718.9 | 2162.1 | `2.237607331947e6` |
| `direct_cubic_pt_3comp_thermo` | 651.6 | 562.4 | 738.7 | `1.159309139588e4` |
| `thermo_model_pt_3comp_thermo` | 969.9 | 922.5 | 996.8 | `1.159309139588e4` |
| `thermo_model_pt_3comp_pressure_tv_fvvv` | 1523.7 | 1473.2 | 1579.8 | `2.165064150928e6` |
| `direct_meos_mix_total_tp` | 3455.7 | 3088.2 | 3719.5 | `4.517457878568e6` |
| `thermo_model_meos_mix_calorics` | 6946.3 | 6533.9 | 8061.0 | `4.517457878568e6` |
| `direct_meos_mix_residual_tp_volume` | 3452.4 | 2844.6 | 3902.6 | `1.069448425732e2` |
| `thermo_model_meos_mix_volume_scalar` | 2175.8 | 2074.0 | 2217.6 | `1.069448425732e2` |
| `direct_meos_mix_residual_tp_fugacity` | 2822.9 | 2802.3 | 2997.3 | `3.913144197071e2` |
| `thermo_model_meos_mix_thermo` | 2283.6 | 2260.3 | 2314.4 | `3.913144197071e2` |
| `direct_meos_mix_residual_tp_enthalpy` | 3367.4 | 2871.9 | 3767.0 | `8.041638261261e4` |
| `thermo_model_meos_mix_residual_enthalpy` | 2225.8 | 2183.2 | 2300.5 | `8.041638261261e4` |
| `direct_meos_mix_fideal_tv` | 773.9 | 722.5 | 976.2 | `-5.008982353185e5` |
| `thermo_model_meos_mix_fideal_tv` | 779.5 | 763.1 | 823.3 | `-5.008982353185e5` |
| `mbwr32_c1_tp_flash_and_sound` | 48397.3 | 48198.0 | 51853.3 | `3.836280012865e6` |
| `mbwr32_c1_ph_flash_2phase` | 733672.7 | 713512.8 | 755163.2 | `3.813573522108e5` |
| `mbwr32_c1_stable_density_si` | 1042.4 | 978.6 | 1257.6 | `1.199725539331e8` |
| `pets_dispersion_and_hs_tvn` | 165.6 | 148.3 | 171.1 | `6.634395439810e2` |
| `pets_2phase_equilibrium_sound` | 19061.4 | 18649.8 | 20593.0 | `1.703371069655e6` |
| `direct_meos_c3_fres_vvv` | 3233.6 | 2941.3 | 3352.3 | `3.209512234623e-1` |
| `thermo_model_meos_c3_fres_vvv` | 2546.3 | 2513.7 | 2883.0 | `3.209512234623e-1` |
| `direct_mbwr32_c1_fres_vvv` | 181.1 | 178.6 | 245.4 | `4.897860737544e0` |
| `thermo_model_mbwr32_c1_fres_vvv` | 297.6 | 287.4 | 340.7 | `4.897860737544e0` |
| `direct_pets_fres_vvv` | 113.5 | 110.3 | 130.5 | `4.813891074129e0` |
| `thermo_model_pets_fres_vvv` | 188.8 | 144.8 | 200.9 | `4.813891074129e0` |
| `direct_cpa_h2o_c1_fres_vvv` | 3154.0 | 3010.3 | 3384.2 | `3.526208027162e2` |
| `thermo_model_cpa_h2o_c1_fres_vvv` | 3296.2 | 2445.3 | 3600.5 | `3.526208027162e2` |
| `direct_pcsaft_h2o_c1_fres_vvv` | 4112.8 | 4051.7 | 4574.8 | `2.733513603483e2` |
| `thermo_model_pcsaft_h2o_c1_fres_vvv` | 4136.5 | 4074.4 | 4697.7 | `2.733513603483e2` |
| `direct_saftvrmie_h2o_c1_fres_vvv` | 8255.6 | 8057.8 | 9617.1 | `3.361173018758e2` |
| `thermo_model_saftvrmie_h2o_c1_fres_vvv` | 8036.3 | 7578.0 | 8463.7 | `3.361173018758e2` |
| `thermo_model_extcsp_c1_c3_fres_vvv` | 2738.8 | 2547.6 | 3275.3 | `7.765363943514e1` |
| `thermo_model_ljs_wca_fres_vvv` | 4091.6 | 3923.6 | 4234.8 | `6.307918670443e0` |
| `thermo_model_ljs_uv_fres_vvv` | 4189.6 | 3812.1 | 4597.2 | `6.799830828742e0` |

All paired direct-vs-facade benchmarks assert bit-identical or `< 1e-12`
aggregate checksums. Replacing full `total_tp` dispatch on `ThermoModel`'s
residual-only and scalar-volume `NIST_MEOS_MIX` routes with selective helpers
cuts `volume_tp_value` to `2.18 µs` (vs `3.45 µs` via `residual_tp` and
`3.65–4.15 µs` before selective dispatch), `thermo` to `2.28 µs`, and residual
`enthalpy` to `2.23 µs`, while multi-property callers invoking `total_tp`
directly retain a ~2.0x speedup over three separate facade calls.

### Retained Engine Benchmarks (`cargo bench --bench thermo_model_engine`)

All 15 prior `thermo_model_engine` benchmarks retain bit-identical checksums
relative to PR 7 (`thermo_model_meos_c3_speed_of_sound_tv` median `1870.2 ns`,
`thermo_model_srk_2comp_pressure_tv` median `1131.4 ns`,
`direct_cubic_pr_3comp_volume_scalar` median `312.3 ns`).
