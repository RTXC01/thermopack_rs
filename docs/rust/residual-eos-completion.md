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
  `rust/src/multiparameter_ideal_mixture.rs`, `rust/src/thermo_model.rs`:
  - Adds `total_tp` (`MultiparameterIdealMixtureTotalState`) with total
    calorics (`H`, `S`, `G`, `U`, `A`, `Cp`, `Cv`, speed of sound) and full
    unconstrained mole derivatives (`dV/dn_i`, `dZ/dn_i`, `dH/dn_i`, `dS/dn_i`,
    `dG/dn_i = mu_i`, `d(mu_i)/dn_j`), plus `ideal_helmholtz_tv` dispatched via
    `ThermoModel::fideal_ne_tv`.
  - Preserves fail-closed `Error::Unsupported` on `fres_ne_tv` and
    `fres_vvv_tv` (matching upstream `TV_CalcFres`).
- **MBWR completion** — `rust/src/mbwr.rs`, `rust/src/mbwr_density.rs`,
  `rust/src/mbwr_initialization.rs`, `rust/src/mbwr_caloric.rs`,
  `rust/src/mbwr_caloric/mbwr_flash.rs`,
  `rust/src/mbwr_caloric/mbwr_response.rs`:
  - Model-specific pure flashes (`tp_flash`, `saturated_flash`, `ph_flash`,
    `ps_flash`, `uv_flash`, `sv_flash`, `equilibrium_tv`) reusing qualified
    MBWR coexistence and caloric kernels.
  - Equilibrium TP response (`equilibrium_response`) and equilibrium speed of
    sound (`equilibrium_speed_of_sound` physical + `baseline_equilibrium_speed_of_sound`).
  - Physical SI `Mbwr::stable_density` alongside exact-source
    `Mbwr::baseline_stable_density` (preserving Fortran's `MBWR_stableDensity`
    factor-1000 volume unit bug separately).
  - Repaired `PreparedMbwrDensity::find_extremum` (fixing Fortran
    `src/mbwr.f90:1443`'s inverted liquid convexity sign) and
    `density_meta_extrem` (fixing `newton_density`'s `rho_new = -1` overwrite).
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
    sound (`equilibrium_speed_of_sound` physical + `baseline_equilibrium_speed_of_sound`).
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
- **Independent Rust verification** (`tests/residual_eos_completion.rs`, 8 tests):
  - Strict fixture manifest rejection (empty, bad header, truncated, tag
    mismatch, NaN, duplicate case).
  - Centered finite-difference, Euler homogeneity, zero-mole stability,
    `redefine_critical_parameters`, pure saturation, component-permutation
    `pseudo_critical` invariance, and non-VdW/variable-beta rejection for `SW`
    and `PT`.
  - Exact reference-state offset constraints and property invariance across all
    6 `MeosReferenceState` values on `C3` and `R134A`.
  - Unconstrained mole derivatives, Euler summability, Gibbs–Duhem identity,
    and TV `Fideal` FD checks for `MultiparameterIdealMixture`.
  - MBWR `TP`/`PH`/`PS`/`UV`/`SV`/equilibrium-`TV` round-trips, isentropic FD
    for homogeneous & two-phase speed of sound, physical vs baseline
    `stable_density`, vapor & liquid `find_extremum` (`dP/drho == 0`) &
    `density_meta_extrem`, and exhaustive 65-record `MbwrMetadataStatus` audit.
  - PeTS SAFT hooks, de Broglie scaling, capped pair potential, homogeneous &
    two-phase response/sound isentropic FD, and `fres_vvv` FD.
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
| `direct_cubic_sw_3comp_thermo` | 851.6 | 761.6 | 1007.7 | `1.207645258511e4` |
| `thermo_model_sw_3comp_thermo` | 1107.1 | 1075.6 | 1183.5 | `1.207645258511e4` |
| `thermo_model_sw_3comp_pressure_tv_fvvv` | 1776.2 | 1731.3 | 1859.6 | `2.237607331947e6` |
| `direct_cubic_pt_3comp_thermo` | 652.0 | 605.4 | 749.5 | `1.159309139588e4` |
| `thermo_model_pt_3comp_thermo` | 1025.5 | 1007.6 | 1185.5 | `1.159309139588e4` |
| `thermo_model_pt_3comp_pressure_tv_fvvv` | 1596.7 | 1504.2 | 1702.0 | `2.165064150928e6` |
| `direct_meos_mix_total_tp` | 3666.6 | 3379.7 | 4012.4 | `4.517457878568e6` |
| `thermo_model_meos_mix_calorics` | 10212.3 | 9970.0 | 11352.1 | `4.517457878568e6` |
| `direct_meos_mix_fideal_tv` | 802.0 | 796.1 | 822.3 | `-5.008982353185e5` |
| `thermo_model_meos_mix_fideal_tv` | 899.2 | 754.9 | 939.6 | `-5.008982353185e5` |
| `mbwr32_c1_tp_flash_and_sound` | 49930.0 | 48762.6 | 51060.1 | `3.836280012865e6` |
| `mbwr32_c1_ph_flash_2phase` | 738594.6 | 724371.8 | 752486.1 | `3.813573522108e5` |
| `mbwr32_c1_stable_density_si` | 1028.2 | 916.9 | 1142.3 | `1.199725539331e8` |
| `pets_dispersion_and_hs_tvn` | 189.0 | 186.9 | 190.5 | `6.634395439810e2` |
| `pets_2phase_equilibrium_sound` | 19446.9 | 18698.3 | 20110.7 | `1.703371069655e6` |
| `direct_meos_c3_fres_vvv` | 2541.6 | 2466.5 | 2996.5 | `3.209512234623e-1` |
| `thermo_model_meos_c3_fres_vvv` | 2588.3 | 2510.6 | 2796.1 | `3.209512234623e-1` |
| `direct_mbwr32_c1_fres_vvv` | 184.3 | 174.4 | 248.4 | `4.897860737544e0` |
| `thermo_model_mbwr32_c1_fres_vvv` | 242.8 | 225.7 | 326.2 | `4.897860737544e0` |
| `direct_pets_fres_vvv` | 95.8 | 91.3 | 103.7 | `4.813891074129e0` |
| `thermo_model_pets_fres_vvv` | 138.4 | 136.8 | 181.8 | `4.813891074129e0` |
| `direct_cpa_h2o_c1_fres_vvv` | 2412.3 | 2212.1 | 2537.3 | `3.526208027162e2` |
| `thermo_model_cpa_h2o_c1_fres_vvv` | 2574.9 | 2313.4 | 2646.4 | `3.526208027162e2` |
| `direct_pcsaft_h2o_c1_fres_vvv` | 4472.6 | 4070.0 | 4843.6 | `2.733513603483e2` |
| `thermo_model_pcsaft_h2o_c1_fres_vvv` | 4262.2 | 4193.1 | 4399.4 | `2.733513603483e2` |
| `direct_saftvrmie_h2o_c1_fres_vvv` | 8728.3 | 7771.7 | 8845.8 | `3.361173018758e2` |
| `thermo_model_saftvrmie_h2o_c1_fres_vvv` | 8731.0 | 7958.6 | 9419.3 | `3.361173018758e2` |
| `thermo_model_extcsp_c1_c3_fres_vvv` | 2872.8 | 2692.3 | 2982.5 | `7.765363943514e1` |
| `thermo_model_ljs_wca_fres_vvv` | 4345.5 | 4083.4 | 4955.6 | `6.307918670443e0` |
| `thermo_model_ljs_uv_fres_vvv` | 3872.5 | 3665.8 | 4508.8 | `6.799830828742e0` |

All paired direct-vs-facade benchmarks assert bit-identical aggregate checksums
(and `direct_meos_mix_total_tp` matches `thermo_model_meos_mix_calorics` to
`< 1e-9` relative while avoiding redundant component density solves, giving a
~2.8x speedup when multiple total properties are requested together).

### Retained Engine Benchmarks (`cargo bench --bench thermo_model_engine`)

All 15 prior `thermo_model_engine` benchmarks retain bit-identical checksums
relative to PR 7 (`thermo_model_meos_c3_speed_of_sound_tv` median `1975.4 ns`,
`thermo_model_srk_2comp_pressure_tv` median `1038.0 ns`,
`direct_cubic_pr_3comp_volume_scalar` median `300.6 ns`).
