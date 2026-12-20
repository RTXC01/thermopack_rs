# Unified Thermodynamic Model Engine (Roadmap PR 7)

This milestone adds the owned, thread-safe, static-dispatch thermodynamic model
engine (`ThermoEos` and `ThermoModel`) and the generic higher-level property,
response, acoustic, consistency, and utility modules corresponding to
ThermoPack's `eosdata.f90`, `eos_container.f90`, `eos_parameters.f90`,
`eoslibinit.f90`, `eos.f90`, `eostv.f90`, `single_phase.f90`,
`single_component.f90`, `ideal.f90` (`ideal_eos`), `state_functions.f90`,
`speed_of_sound.f90`, `consistency.f90`, and `thermo_utils.f90`.

## Architecture & Module Map

- **`rust/src/eosdata.rs`**: Complete 28-entry `EosId` / `EosFamily` /
  `EosDescriptor` registry (`EOS_DESCRIPTORS`), label and sub-index lookups,
  `is_srk_eos` / `is_pr_eos` / `is_saft_eos` classifiers, `PropertyContribution`,
  `PhaseDiscriminationMethod`, `LiquidType`, and `PhaseFlag`.
- **`rust/src/helmholtz.rs`**: Shared 10-block multicomponent
  `HelmholtzDerivatives` (`f`, `f_t`, `f_v`, `f_n`, `f_tt`, `f_tv`, `f_tn`,
  `f_vv`, `f_vn`, `f_nn`) with `From<PureHelmholtz>` conversion.
- **`rust/src/ideal_eos.rs`**: Native `IdealEos` model and shared ideal-gas
  primitives (`LOG_CUTOFF`, `sideal_vn`, `ideal_helmholtz_tvn`,
  `ideal_enthalpy_mix`, `ideal_entropy_tp_mix`, `normalize_composition`).
- **`rust/src/thermo_model.rs`**:
  - Static-dispatch `ThermoEos` enum wrapping all 15 native Rust EOS families
    (`Cubic`, `Cpa`, `PcSaft`, `SaftVrMie`, `LeeKesler`, `ExtCsp`,
    `Multiparameter`, `MultiparameterIdealMixture`, `MbwrFluid`, `Pets`,
    `LjsBh`, `LjsWca`, `LjsUv`, `LjsUf`, `IdealEos`) with zero `unsafe` code
    and zero global mutable state.
  - `ThermoModel` owning the active EOS, component metadata, optional
    `ApparentComposition`, optional SRK fallback cubic (`alternative_cubic`),
    solver bounds, phase discrimination method, atomic `replace_eos` (which
    rebuilds all EOS-dependent metadata and validates any attached
    `ApparentComposition` for both real-species count and ordered real-species
    identities against the active EOS definition), and
    `redefine_critical_parameters` hook.
  - `eoslibinit` constructors (`init_thermo`, `init_cubic`, `init_cubic_pseudo`,
    `init_tc_pr`, `init_quantum_cubic`, `init_vtpr`, `init_umr`, `init_cpa`,
    `init_pcsaft`, `init_saftvrmie`, `init_quantum_saftvrmie`, `init_extcsp`,
    `init_lee_kesler`, `init_multiparameter`, `init_pets`, `init_ljs`,
    `init_lj`, `init_ideal`), keeping `alpha_ref` and `kij_ref` strictly
    independent (each truncated to Fortran's 40-byte `ref_len`) in
    `init_thermo`, applying `eoslibinit::init_cubic`'s two field widths (100-byte
    `paramref_loc` for `"tcPR"` / `"QuantumCubic"` mode activation and binary
    `kij`/`lij`/excess-Gibbs lookups; 40-byte `ref_local` for pure TWU/MC alpha
    and Peneloux volume-shift lookups), preserving the caller's reference chain
    and default `Tmin` (`80 K`) when generic `init_cubic` enables
    `"QuantumCubic"` while dedicated `init_quantum_cubic` / `Cubic::quantum`
    retains `"QuantumCubic/tcPR/DEFAULT"` and `Tmin = 2 K`, and applying the
    Redlich–Kwong alpha law by default for `"RK"` in both `init_thermo` and
    `init_cubic` (while `eos_id()` aliases `RedlichKwong` to `EosId::Srk`
    because `eosdata.f90` defines no `cbRK` sub-index;
    `as_cubic().unwrap().kind()` preserves `CubicKind::RedlichKwong`).
  - Generic `eostv` / `single_phase` TV entry points (`fres_ne_tv`, `fres_tv`,
    `fres_vvv_tv`, `fideal_ne_tv`, `fideal_tv`, `pressure_tv`,
    `baseline_pressure_tv`, `internal_energy_tv`, `free_energy_tv`,
    `entropy_tv`, `enthalpy_tv`, `chemical_potential_tv`, `thermo_tv`,
    `thermo_tvp`, `enthalpy_tvp`, `entropy_tvp`, `virial_coefficients`,
    `second_virial_coeff_matrix`, `binary_third_virial_coeff_matrix`).
  - Generic `eos` TP entry points (`thermo` including `Phase::MinimumGibbs`
    resolution, `thermodynamic_factor`, `zfac`, `specific_volume`,
    `volume_tp_value`, `molar_density`, `enthalpy`, `entropy`, `residual_gibbs`,
    `gibbs`, `single_phase_heat_capacities`, `pseudo`, `pseudo_safe`,
    `critical_param`, `mole_weight`, `comp_mole_weight`, `psat_est_pure`,
    `ideal_enthalpy_single`, `ideal_entropy_single`, `ideal_gibbs_single`, and
    `two_phase_{specific_volume,enthalpy,entropy,internal_energy}`).
  - Single-preparation cubic fast paths for `thermo`, `zfac`, `enthalpy`,
    `entropy`, and zero-allocation borrowed-slice normalization (`Cow<'_, [f64]>`)
    for exactly-normalized compositions when `apparent` is unset.
- **`rust/src/state_functions.rs`**: All 8 Michelsen `StateSpec` matrices
  (`Tp`, `Ph`, `Ps`, `Uv`, `Tv`, `Pv`, `Sv`, `Th`, both full and `simple_matrix`)
  via `get_state_func_matrix` / `get_state_func`, plus `dhdt_two_phase`,
  `dhdp_two_phase`, `dvdt_two_phase`, `dvdp_two_phase`, `dnv_dx`,
  `sv_derivatives_two_phase`, `uv_derivatives_two_phase` (all 4 derivatives
  including `dv_dp_u`/`dv_dt_u`), `joule_thomson_coeff`, and `dpdt_two_phase`.
- **`rust/src/speed_of_sound.rs`**: Generic `single_phase_speed_of_sound`,
  `two_phase_speed_of_sound`, `sound_velocity_2ph`, `speed_of_sound_tv`, and
  `SolidEos::solid_speed_of_sound` / `baseline_solid_speed_of_sound`.
- **`rust/src/consistency.rs`**: `ThermoModel::consistency` and
  `ConsistencyReport` reproducing all 9 residual groups of `consistency.f90`.
- **`rust/src/thermo_utils.rs`**: `guess_phase`, `guess_phase_tv` (all 3
  `PhaseDiscriminationMethod` modes + overrides), `is_water_component`,
  `water_component_fraction`, `calc_ln_phi_offset`, `wilson_k`,
  `wilson_k_with_offset`, `wilson_ki`, `get_n_solids`, `is_single_comp`,
  `is_two_comp`, `max_comp`, `phase_to_phase_vec`, and `phase_is_fake`.
- **`rust/src/component.rs` & `rust/src/hydrogen.rs`**: Embedded `normal_boiling_point`,
  `psat_code`, `antoine`, `antoine_t_min`, `antoine_t_max` from `compdatadb.f90`
  and `Component::est_psat` (Antoine, Michelsen, Starling, Leachman H2).

## Qualification Evidence

- **Exact-source Fortran parity**: `tools/rust_port/validate_thermo_model_engine.py`
  links `tools/rust_port/thermo_model_engine_probe.f90` against the pinned
  exact-source ThermoPack reference library (`d68c794`, MinGW-W64 gfortran 14.3.0
  locally; gfortran-13 on `ubuntu-24.04` in CI `source-parity`).
  - **78 live cases** (`2,833` probe-emitted scalars, `2,725` asserted outputs)
    in `tests/fixtures/thermo_model_engine.csv` covering:
    - `EOSDATA`: 25 EOS descriptors and `isSRK`/`isPR`/`isSAFT` classifiers.
    - `TP_MODEL`: 19 models spanning `IdealEos`, `SRK`, `PR` (including `MINGIBBSPH`),
      `tcPR`, `QuantumCubic`, `CPA-SRK`, `PC-SAFT`, `SAFT-VR-MIE`, `Lee-Kesler`,
      `ExtCSP`, `NIST_MEOS`, `MBWR32`, `PeTS`, `LJS-WCA`, `LJS-BH`, `LJS-UV`,
      and `init_thermo`.
    - `TV_MODEL`: 12 TV-capable models across `Fres`, `Fideal`, `pressure`,
      `internal_energy_tv`, `free_energy_tv`, `entropy_tv`, `enthalpy_tv`,
      `chemical_potential_tv`, `thermo_tv`, `thermo_tvp`, `enthalpy_tvp`,
      `entropy_tvp`, `speed_of_sound_TV`, `virial_coefficients`, and
      `secondVirialCoeffMatrix`.
    - `STATE_FUNCS`: 3 two-phase equilibrium states (`PR C1,C3,NC5`,
      `SRK C1,CO2`, `CPA-SRK C1,H2O`) across `getStateFuncMatrix`,
      `getStateFunc`, `dhdt/dhdp/dvdt/dvdp_twoPhase`, `dnvdX`, `SV`/`UV`
      derivatives, Joule-Thomson, `dpdt_twoPhase`, `twoPhase*`,
      `twoPhaseSpeedOfSound`, and `sound_velocity_2ph`.
    - `STATE_MATRIX`: all 8 Michelsen specs (`TP`, `PH`, `PS`, `UV`, `TV`, `PV`,
      `SV`, `TH`) plus `simpleMatrix=.true.` (`SV`, `PH`).
    - `SOLID_SOS`: `PR CO2,N2 + CO2(s)` and `SRK CO2,H2O + H2O(s)`.
    - `CONSISTENCY`: `SRK`, `CPA-SRK`, `PC-SAFT`, and `IDEAL` mixtures.
    - `THERMO_UTILS`: `SRK`, `PR`, and `CPA-SRK` across all 3 phase
      discrimination methods, overrides, `pseudo`, `pseudo_safe`, water helpers,
      `calcLnPhiOffset`, `wilsonK`, `wilsonKi`, and composition predicates.
  - **5 fail-closed live upstream defect probes** verified directly against the
    compiled Fortran library (with positive/negative and mutation-style parser
    self-tests under both `python` and `python -O`):
    1. `eostv::pressure(..., contribution=PROP_RESIDUAL)` omitting `P_res/T` in `dPdT`.
    2. `speed_of_sound::solidSpeedOfSound` using `dvsdt` for fluid `dvdt`
       (independently solving both legacy and physical 3x3 solid-fluid acoustic
       systems from raw probe derivatives to distinguish the defect from its fix).
    3. `eoslibinit::init_multiparameter` dead-code `str_eq(meos, "MEOS")` ref-state check.
    4. `single_component::enthalpy_single`/`entropy_single` MBWR `_id` variable-overwrite
       and `MBWR_Sres` pressure-response sign defects.
    5. `eostv::virial_coefficients` catastrophic cancellation of `C` at `V = 1e7`.
- **Independent Rust verification (`tests/thermo_model_engine.rs`)**:
  - Strict fixture manifest rejection tests (empty, bad header, truncated,
    tag mismatch, NaN, duplicate case).
  - Direct-vs-generic equivalence across all 15 `ThermoEos` variants.
  - Exact analytical `IdealEos` limits (`Z = 1`, `ln_phi = 0`, `G = H - TS`,
    `Cp - Cv = R`, `c = sqrt(gamma R T / M)`, zero consistency residual).
  - Centered finite-difference verification of physical `PROP_RESIDUAL` `dPdT`,
    `PROP_IDEAL` `entropy_tvp`, `F_VVV`, all 4 `uv_derivatives_two_phase`
    (including `dv_dp_u`/`dv_dt_u`), and end-to-end `ApparentComposition`
    through `ThermoModel` (including apparent ideal TP fugacity/Gibbs `dP`,
    mapped Lee–Kesler mole basis, inactive phase-split RHS zeroing, and
    consistent mass-per-apparent-mole acoustic speed in TP, TV, and two-phase
    modes, including reduced LJTS scaling by `sum(ne)/sum(z)`).
  - Constructor/state regressions for independent `alpha_ref`/`kij_ref`,
    `init_cubic`'s 40/41-byte pure-parameter (`ref_local`) and 100/101-byte
    mode/binary (`paramref_loc`) boundaries (including `tcPR`,
    `tcPR-ENGINEERING`, `QuantumCubic/tcPR-ENGINEERING`, bare `QuantumCubic`,
    dedicated `init_quantum_cubic`, and quantum fluid `H2,C1` pinned to live
    Fortran values), default `"RK"` alpha selection across
    `init_cubic`/`init_thermo`/`Cubic::new`, and atomic `replace_eos` metadata
    rebuilding + apparent-map dimension/identity validation after critical
    metadata updates.
  - Typed-error verification of PR 8 / PR 9 / PR 10 boundaries.

## Explicit Boundaries & Later-Milestone Dependencies

- **Roadmap PR 8 (Residual family completion)** — completed in PR 8 (see
  [residual-eos-completion.md](residual-eos-completion.md)), with explicit
  upstream boundaries preserved:
  - 3-parameter `SW` (Schmidt–Wensel) and `PT` (Patel–Teja) cubics: **completed**
    (TP/TV/pseudo/`F_VVV`/`redefine_critical_parameters`; non-VdW mixing and
    variable beta remain `Error::Unsupported`).
  - `LJ-UV` perturbation EOS (`init_lj("UV")`): **fail-closed `Error::Unsupported`**
    (objectively undefined in pinned Fortran `d68c794`, which aborts with
    `"unknown eos"`).
  - `MultiparameterIdealMixture` (`NIST_MEOS_MIX`) total calorics, complete
    unconstrained mole derivatives, and TV ideal-Helmholtz dispatch
    (`fideal_ne_tv`): **completed** (`fres_ne_tv` / `fres_vvv_tv` remain
    `Error::Unsupported`, matching upstream `TV_CalcFres`).
  - Non-`"DEFAULT"` multiparameter reference states (`IIR`, `NBP`, `ASHRAE`,
    `IDGAS`, `TRIPLE_POINT`): **completed** on `Multiparameter`,
    `MultiparameterIdealMixture`, and `ThermoModel::init_multiparameter`.
  - Legacy MBWR fits lacking `compdb` metadata: **explicitly classified** via
    `MbwrMetadataStatus` across all 65 fits (`F2` stored critical + explicit
    acentric factor; 16 `ComponentDataOnly`; 16 `CoefficientsOnly` failing
    closed without synthetic defaults).
  - Analytic `F_VVV` (`fres_vvv_tv` and `pressure_tv().d2p_dv2`): **completed**
    across all 13 TV-capable EOS families (`Cubic`, `Ideal`, `Cpa`, `PcSaft`,
    `SaftVrMie`, `ExtCsp`, `Multiparameter`, `Mbwr`, `Pets`, `LjsBh`,
    `LjsWca`, `LjsUv`, `LjsUf`); TP-only `LeeKesler` and
    `MultiparameterIdealMixture` preserve `Error::Unsupported`.
- **Roadmap PR 9 (Generic flashes)** — not moved here:
  - Generic multi-model `TP`, `PH`, `PS`, `UV`, `SV`, and `mu-T` flashes over
    `ThermoModel` (currently model-specific flashes live on `Cubic`, `Multiparameter`,
    `Pets`, `MbwrFluid`, and `SolidEos`).
- **Roadmap PR 10 (Generic saturation & critical points)** — not moved here:
  - Generic multi-model saturation, bubble/dew, phase envelopes, spinodals, and
    critical points over `ThermoModel`.
  - Automatic pure-component critical redefinition (`eoslibinit::redefine_critical_parameters`
    calling `calcCriticalTV` and `acentricFactorEos`) for SAFT, MBWR, PeTS, and
    LJS models; PR 7 provides the `ThermoModel::redefine_critical_parameters` hook
    (updating component criticals and rebuilding `alternative_cubic`) ready for PR 10.
- **Legacy wheel / Python / C++ packaging** — untouched in PR 7.

## Release Benchmark Measurements

Isolated release run via `cargo bench --bench thermo_model_engine` (`[profile.release] lto = "thin", codegen-units = 1`, 5 rounds, Windows x86_64):

| Benchmark | Median (ns) | Min (ns) | Max (ns) | Checksum |
|---|---:|---:|---:|---:|
| `direct_cubic_pr_3comp_thermo_stack` | 424.3 | 397.6 | 454.8 | `1.411575455869e4` |
| `direct_cubic_pr_3comp_thermo_vec` | 586.4 | 523.2 | 645.0 | `1.411575455869e4` |
| `thermo_model_pr_3comp_thermo` | 584.3 | 550.0 | 640.9 | `1.411575455869e4` |
| `direct_cubic_pr_3comp_volume_scalar` | 282.3 | 266.1 | 283.9 | `4.799050913197e1` |
| `thermo_model_pr_3comp_volume_scalar` | 309.0 | 301.2 | 322.7 | `4.799050913197e1` |
| `thermo_model_pr_3comp_enthalpy` | 1149.2 | 1113.2 | 1171.1 | `-4.291972074429e9` |
| `thermo_model_pr_3comp_speed_of_sound` | 2216.6 | 2094.1 | 2425.6 | `1.437203184215e7` |
| `thermo_model_srk_2comp_pressure_tv` | 1211.4 | 1126.3 | 1324.7 | `2.865294348036e6` |
| `thermo_model_ideal_3comp_speed_of_sound` | 137.6 | 121.5 | 158.4 | `7.276113039994e7` |
| `thermo_model_cpa_2comp_fres_tv` | 5830.5 | 5722.9 | 6023.2 | `-2.124903253657e4` |
| `thermo_model_pcsaft_2comp_fres_tv` | 2379.9 | 2364.9 | 2463.8 | `-1.326573340577e4` |
| `thermo_model_meos_c3_speed_of_sound_tv` | 1857.8 | 1812.1 | 1871.3 | `1.233709113231e7` |
| `state_functions_pr_3comp_sv_matrix` | 5252.6 | 4991.0 | 6495.1 | `1.659800408946e5` |
| `speed_of_sound_pr_3comp_two_phase` | 5462.0 | 5397.8 | 5608.5 | `3.193232856520e6` |
| `consistency_srk_3comp` | 9764.2 | 9281.1 | 9994.3 | `6.948554313563e-6` |

### Benchmark output and allocations

The three fugacity benchmarks assert bit-identical aggregate checksums
(`1.411575455869e4`), as do the two scalar-volume benchmarks (`4.799050913197e1`).
The independent review also compared each fugacity result and all derivatives
across 200 distinct input pairs and found bit-identical outputs.

All five paths allocate the same `Cubic::prepare` buffer. On the exactly
normalized benchmark inputs, the facade borrows the composition slice. The
stack fugacity path writes into caller-provided arrays, and the two owned-output
paths each allocate four result vectors. Allocation instrumentation counted
one, five, and five allocations per call for stack, direct Vec, and facade
fugacity, respectively, and one per call for each scalar-volume path.

The table measures complete calls, including cubic preparation, composition
validation, and output handling. The timing varies across runs, so these
measurements cannot isolate a static-dispatch cost.
