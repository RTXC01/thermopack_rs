//! Vapor-liquid-solid (VLS) thermodynamic interface, multiphase property
//! aggregation, VLWS phase mapping, and VLS TP equilibrium solver.
//! Ported from `src/vls.f90`.
//! Copyright thermotools and Contributors. Apache-2.0.

use std::fmt::Write as _;

use crate::cubic::Phase;
use crate::error::{Error, Result, positive};
use crate::flash::FlashPhase;
use crate::numerics::solve_linear_in_place;
use crate::solideos::{FluidSolidModel, SolidEos};

/// Phase identifier extending fluid [`Phase`] with solid and single-phase markers
/// (`VAPPH`, `LIQPH`, `SOLIDPH`, `SINGLEPH`, `MINGIBBSPH` in `thermopack_constants`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VlsPhase {
    /// Vapor phase (`VAPPH`).
    Vapor,
    /// Liquid phase (`LIQPH`).
    Liquid,
    /// Pure solid phase (`SOLIDPH`).
    Solid,
    /// Single fluid phase (`SINGLEPH`).
    Single,
    /// Minimum-Gibbs fluid phase selection (`MINGIBBSPH`).
    MinimumGibbs,
}

impl VlsPhase {
    /// Human-readable phase name matching ThermoPack `phaseIntToName`.
    pub fn name(self) -> &'static str {
        match self {
            Self::Vapor => "VAPOR",
            Self::Liquid => "LIQUID",
            Self::Solid => "SOLID",
            Self::Single => "SINGLE",
            Self::MinimumGibbs => "MINGIBBS",
        }
    }

    /// Convert a fluid `VlsPhase` to [`Phase`]. Returns `None` for [`Self::Solid`].
    pub fn to_fluid_phase(self) -> Option<Phase> {
        match self {
            Self::Vapor => Some(Phase::Vapor),
            Self::Liquid => Some(Phase::Liquid),
            Self::Single | Self::MinimumGibbs => Some(Phase::MinimumGibbs),
            Self::Solid => None,
        }
    }
}

impl From<Phase> for VlsPhase {
    fn from(phase: Phase) -> Self {
        match phase {
            Phase::Liquid => Self::Liquid,
            Phase::Vapor => Self::Vapor,
            Phase::MinimumGibbs => Self::MinimumGibbs,
        }
    }
}

/// A single phase entry in a multiphase assemblage.
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseComposition {
    /// Phase identifier (`Vapor`, `Liquid`, `Solid`, etc.).
    pub phase: VlsPhase,
    /// Molar fraction of this phase in the total mixture (-).
    pub fraction: f64,
    /// Molar composition of this phase (-).
    pub composition: Vec<f64>,
}

/// Output of `vls_thermo` (`vls::vlsThermo`).
#[derive(Debug, Clone)]
pub struct VlsThermoResult {
    /// Logarithm of fugacity coefficients `ln(phi_i)` (-).
    pub ln_fug: Vec<f64>,
    /// `d(ln phi_i)/dT` (1/K) when requested.
    pub dln_fug_dt: Option<Vec<f64>>,
    /// `d(ln phi_i)/dP` (1/Pa) when requested.
    pub dln_fug_dp: Option<Vec<f64>>,
    /// `d(ln phi_i)/dn_j` (row-major `nc x nc`, zero for solid) when requested.
    pub dln_fug_dn: Option<Vec<f64>>,
    /// Resolved phase identifier (`ophase`).
    pub phase: VlsPhase,
}

/// Output of `vls_specific_volume`, `vls_enthalpy`, or `vls_entropy`.
#[derive(Debug, Clone)]
pub struct VlsPropertyResult {
    /// Molar property value (`m^3/mol`, `J/mol`, or `J/(mol K)`).
    pub value: f64,
    /// Temperature derivative at fixed `(P, n)` when requested.
    pub dt: Option<f64>,
    /// Pressure derivative at fixed `(T, n)` when requested.
    pub dp: Option<f64>,
    /// Partial molar derivatives `d(N * prop)/dn_i` when requested.
    pub dn: Option<Vec<f64>>,
}

/// Optional phase slice passed to `inverse_phase_mapping_vlws` and `specific_*_vlws`.
#[derive(Debug, Clone, Copy)]
pub struct VlwsPhaseInput<'a> {
    /// Molar fraction of the phase (must be strictly positive when present).
    pub fraction: f64,
    /// Molar composition of the phase (length `nc`).
    pub composition: &'a [f64],
}

/// Multiphase thermodynamic state container (`type state` in `src/vls.f90`).
#[derive(Debug, Clone, PartialEq)]
pub struct VlsState {
    /// Temperature (K).
    pub temperature: f64,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Overall feed molar composition (-).
    pub feed: Vec<f64>,
    /// Present phases (`nd = phases.len()`).
    pub phases: Vec<PhaseComposition>,
}

impl VlsState {
    /// Construct a new multiphase state (`state%set_state`).
    pub fn new(
        temperature: f64,
        pressure: f64,
        feed: Vec<f64>,
        phases: Vec<PhaseComposition>,
    ) -> Result<Self> {
        let nc = feed.len();
        if nc == 0 || feed.iter().any(|v| !v.is_finite() || *v < 0.0) {
            return Err(Error::InvalidInput("finite non-negative feed required"));
        }
        for ph in &phases {
            if !ph.fraction.is_finite() || ph.fraction < 0.0 {
                return Err(Error::InvalidInput(
                    "phase fraction must be finite and non-negative",
                ));
            }
            validate_phase_composition(&ph.composition, nc)?;
        }
        Ok(Self {
            temperature,
            pressure,
            feed,
            phases,
        })
    }

    /// Replace state fields in place (`state%set_state`).
    pub fn set_state(
        &mut self,
        temperature: f64,
        pressure: f64,
        feed: &[f64],
        phases: &[PhaseComposition],
    ) -> Result<()> {
        let next = Self::new(temperature, pressure, feed.to_vec(), phases.to_vec())?;
        *self = next;
        Ok(())
    }

    /// Number of phases (`nd`).
    pub fn num_phases(&self) -> usize {
        self.phases.len()
    }
}

/// Result of a vapor-liquid-solid TP equilibrium flash.
#[derive(Debug, Clone)]
pub struct VlsFlashResult {
    /// Temperature (K).
    pub temperature: f64,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Normalized overall composition (-).
    pub feed: Vec<f64>,
    /// Equilibrium phases (vapor, liquid, and/or pure solid).
    pub phases: Vec<PhaseComposition>,
    /// Maximum fugacity-equality residual across coexisting phases (-).
    pub fugacity_residual: f64,
    /// Maximum component material-balance residual (-).
    pub mass_balance_residual: f64,
}

impl VlsFlashResult {
    /// Whether a solid phase is present in the equilibrium assemblage.
    pub fn has_solid(&self) -> bool {
        self.phases.iter().any(|p| p.phase == VlsPhase::Solid)
    }

    /// Solid molar fraction (`0.0` if no solid phase is present).
    pub fn solid_fraction(&self) -> f64 {
        self.phases
            .iter()
            .filter(|p| p.phase == VlsPhase::Solid)
            .map(|p| p.fraction)
            .sum()
    }
}

/// Map optional vapor, liquid, aqueous-water, and solid phases into a packed
/// multiphase assemblage and verify fraction-sum and component mass balances
/// (`vls::inversePhaseMappingVLWS`).
pub fn inverse_phase_mapping_vlws(
    z: &[f64],
    gas: Option<VlwsPhaseInput<'_>>,
    liquid: Option<VlwsPhaseInput<'_>>,
    water: Option<VlwsPhaseInput<'_>>,
    solid: Option<VlwsPhaseInput<'_>>,
) -> Result<Vec<PhaseComposition>> {
    let nc = z.len();
    if nc == 0 || z.iter().any(|v| !v.is_finite() || *v < 0.0) {
        return Err(Error::InvalidInput(
            "finite non-negative overall composition required",
        ));
    }
    let mut phases = Vec::with_capacity(4);
    let specs: [(&str, VlsPhase, Option<VlwsPhaseInput<'_>>); 4] = [
        ("Gas", VlsPhase::Vapor, gas),
        ("Liquid", VlsPhase::Liquid, liquid),
        ("Water", VlsPhase::Liquid, water),
        ("Solid", VlsPhase::Solid, solid),
    ];
    for (label, phase, maybe) in specs {
        if let Some(input) = maybe {
            if !input.fraction.is_finite() || input.fraction <= 0.0 {
                return Err(Error::InvalidInput(match label {
                    "Gas" => "Gas phase flagged as present, but fraction <= 0",
                    "Liquid" => "Liquid phase flagged as present, but fraction <= 0",
                    "Water" => "Water phase flagged as present, but fraction <= 0",
                    _ => "Solid phase flagged as present, but fraction <= 0",
                }));
            }
            validate_phase_composition(input.composition, nc)?;
            phases.push(PhaseComposition {
                phase,
                fraction: input.fraction,
                composition: input.composition.to_vec(),
            });
        }
    }
    if phases.is_empty() {
        return Err(Error::InvalidInput(
            "at least one VLWS phase must be present",
        ));
    }
    let beta_sum: f64 = phases.iter().map(|p| p.fraction).sum();
    if (beta_sum - 1.0).abs() > f64::EPSILON * 100.0 {
        return Err(Error::InvalidInput(
            "inversePhaseMappingVLWS: phase fractions do not sum to one",
        ));
    }
    for (i, &zi) in z.iter().enumerate() {
        let mass_i: f64 = phases.iter().map(|p| p.fraction * p.composition[i]).sum();
        let tol = (zi * f64::EPSILON * 1.0e6).max(f64::EPSILON * 100.0);
        if (mass_i - zi).abs() > tol {
            return Err(Error::InvalidInput(
                "inversePhaseMappingVLWS: component mass balance not met",
            ));
        }
    }
    Ok(phases)
}

impl<M: FluidSolidModel> SolidEos<M> {
    /// Unified fluid/solid fugacity coefficient and derivative interface
    /// (`vls::vlsThermo`).
    pub fn vls_thermo(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: VlsPhase,
        need_derivs: bool,
    ) -> Result<VlsThermoResult> {
        let nc = self.fluid().num_components();
        if phase == VlsPhase::Solid {
            let idx = self.dominant_component(z)?;
            let sf = self.solid_gibbs_fugacity(temperature, pressure, idx)?;
            let mut ln_fug = vec![0.0; nc];
            ln_fug[idx] = sf.ln_fugacity;
            if need_derivs {
                let mut dln_fug_dt = vec![0.0; nc];
                let mut dln_fug_dp = vec![0.0; nc];
                dln_fug_dt[idx] = sf.dln_fugacity_dt;
                dln_fug_dp[idx] = sf.dln_fugacity_dp;
                Ok(VlsThermoResult {
                    ln_fug,
                    dln_fug_dt: Some(dln_fug_dt),
                    dln_fug_dp: Some(dln_fug_dp),
                    dln_fug_dn: Some(vec![0.0; nc * nc]),
                    phase: VlsPhase::Solid,
                })
            } else {
                Ok(VlsThermoResult {
                    ln_fug,
                    dln_fug_dt: None,
                    dln_fug_dp: None,
                    dln_fug_dn: None,
                    phase: VlsPhase::Solid,
                })
            }
        } else {
            let fluid_phase = phase.to_fluid_phase().expect("non-solid phase");
            let fug =
                self.fluid()
                    .tp_fugacity(temperature, pressure, z, fluid_phase, need_derivs)?;
            Ok(VlsThermoResult {
                ln_fug: fug.ln_phi,
                dln_fug_dt: fug.dln_phi_dt,
                dln_fug_dp: fug.dln_phi_dp,
                dln_fug_dn: fug.dln_phi_dn,
                phase: VlsPhase::from(fug.resolved_phase),
            })
        }
    }

    /// Unified fluid/solid molar volume (m^3/mol) and optional derivatives
    /// (`vls::vlsSpecificVolume`).
    pub fn vls_specific_volume(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: VlsPhase,
        need_derivs: bool,
    ) -> Result<VlsPropertyResult> {
        let nc = self.fluid().num_components();
        if phase == VlsPhase::Solid {
            let idx = self.dominant_component(z)?;
            let sp = self.solid_specific_volume(temperature, pressure, z)?;
            if need_derivs {
                let mut dn = vec![0.0; nc];
                dn[idx] = sp.value;
                Ok(VlsPropertyResult {
                    value: sp.value,
                    dt: Some(sp.dt),
                    dp: Some(sp.dp),
                    dn: Some(dn),
                })
            } else {
                Ok(VlsPropertyResult {
                    value: sp.value,
                    dt: None,
                    dp: None,
                    dn: None,
                })
            }
        } else {
            let fluid_phase = phase.to_fluid_phase().expect("non-solid phase");
            let prop =
                self.fluid()
                    .tp_volume(temperature, pressure, z, fluid_phase, need_derivs)?;
            Ok(VlsPropertyResult {
                value: prop.value,
                dt: prop.dt,
                dp: prop.dp,
                dn: prop.dn,
            })
        }
    }

    /// Unified fluid/solid molar enthalpy (J/mol) and optional physical derivatives
    /// (`vls::vlsEnthalpy`).
    pub fn vls_enthalpy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: VlsPhase,
        need_derivs: bool,
    ) -> Result<VlsPropertyResult> {
        self.vls_enthalpy_impl(temperature, pressure, z, phase, need_derivs, false)
    }

    /// Unified fluid/solid molar enthalpy preserving upstream Fortran's extra
    /// molar-mass factor in `sh2o_heat_capacity` for solid H2O.
    pub fn vls_enthalpy_baseline(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: VlsPhase,
        need_derivs: bool,
    ) -> Result<VlsPropertyResult> {
        self.vls_enthalpy_impl(temperature, pressure, z, phase, need_derivs, true)
    }

    fn vls_enthalpy_impl(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: VlsPhase,
        need_derivs: bool,
        baseline_cp: bool,
    ) -> Result<VlsPropertyResult> {
        let nc = self.fluid().num_components();
        if phase == VlsPhase::Solid {
            let idx = self.dominant_component(z)?;
            let sp = if baseline_cp {
                self.solid_enthalpy_baseline(temperature, pressure, z)?
            } else {
                self.solid_enthalpy(temperature, pressure, z)?
            };
            if need_derivs {
                let mut dn = vec![0.0; nc];
                dn[idx] = sp.value;
                Ok(VlsPropertyResult {
                    value: sp.value,
                    dt: Some(sp.dt),
                    dp: Some(sp.dp),
                    dn: Some(dn),
                })
            } else {
                Ok(VlsPropertyResult {
                    value: sp.value,
                    dt: None,
                    dp: None,
                    dn: None,
                })
            }
        } else {
            let fluid_phase = phase.to_fluid_phase().expect("non-solid phase");
            let prop =
                self.fluid()
                    .tp_enthalpy(temperature, pressure, z, fluid_phase, need_derivs)?;
            Ok(VlsPropertyResult {
                value: prop.value,
                dt: prop.dt,
                dp: prop.dp,
                dn: prop.dn,
            })
        }
    }

    /// Unified fluid/solid molar entropy (J/(mol K)) and optional derivatives
    /// (`vls::vlsEntropy`).
    pub fn vls_entropy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: VlsPhase,
        need_derivs: bool,
    ) -> Result<VlsPropertyResult> {
        let nc = self.fluid().num_components();
        if phase == VlsPhase::Solid {
            let idx = self.dominant_component(z)?;
            let sp = self.solid_entropy(temperature, pressure, z)?;
            if need_derivs {
                let mut dn = vec![0.0; nc];
                dn[idx] = sp.value;
                Ok(VlsPropertyResult {
                    value: sp.value,
                    dt: Some(sp.dt),
                    dp: Some(sp.dp),
                    dn: Some(dn),
                })
            } else {
                Ok(VlsPropertyResult {
                    value: sp.value,
                    dt: None,
                    dp: None,
                    dn: None,
                })
            }
        } else {
            let fluid_phase = phase.to_fluid_phase().expect("non-solid phase");
            let prop =
                self.fluid()
                    .tp_entropy(temperature, pressure, z, fluid_phase, need_derivs)?;
            Ok(VlsPropertyResult {
                value: prop.value,
                dt: prop.dt,
                dp: prop.dp,
                dn: prop.dn,
            })
        }
    }

    /// Multiphase molar entropy (J/(mol K)) (`vls::mpEntropy`).
    pub fn mp_entropy(
        &self,
        temperature: f64,
        pressure: f64,
        phases: &[PhaseComposition],
    ) -> Result<f64> {
        let mut total = 0.0;
        for ph in phases {
            if ph.fraction == 0.0 {
                continue;
            }
            let s_ph = self
                .vls_entropy(temperature, pressure, &ph.composition, ph.phase, false)?
                .value;
            total += ph.fraction * s_ph;
        }
        Ok(total)
    }

    /// Multiphase molar enthalpy (J/mol) (`vls::mpEnthalpy`).
    pub fn mp_enthalpy(
        &self,
        temperature: f64,
        pressure: f64,
        phases: &[PhaseComposition],
    ) -> Result<f64> {
        let mut total = 0.0;
        for ph in phases {
            if ph.fraction == 0.0 {
                continue;
            }
            let h_ph = self
                .vls_enthalpy(temperature, pressure, &ph.composition, ph.phase, false)?
                .value;
            total += ph.fraction * h_ph;
        }
        Ok(total)
    }

    /// Multiphase molar specific volume (m^3/mol) (`vls::mpSpecificVolume`).
    pub fn mp_specific_volume(
        &self,
        temperature: f64,
        pressure: f64,
        phases: &[PhaseComposition],
    ) -> Result<f64> {
        let mut total = 0.0;
        for ph in phases {
            if ph.fraction == 0.0 {
                continue;
            }
            let v_ph = self
                .vls_specific_volume(temperature, pressure, &ph.composition, ph.phase, false)?
                .value;
            total += ph.fraction * v_ph;
        }
        Ok(total)
    }

    /// Multiphase molar enthalpy (J/mol) from VLWS variables (`vls::specificEnthalpyVLWS`).
    #[allow(clippy::too_many_arguments)]
    pub fn specific_enthalpy_vlws(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        gas: Option<VlwsPhaseInput<'_>>,
        liquid: Option<VlwsPhaseInput<'_>>,
        water: Option<VlwsPhaseInput<'_>>,
        solid: Option<VlwsPhaseInput<'_>>,
    ) -> Result<f64> {
        let phases = inverse_phase_mapping_vlws(z, gas, liquid, water, solid)?;
        self.mp_enthalpy(temperature, pressure, &phases)
    }

    /// Multiphase molar volume (m^3/mol) from VLWS variables (`vls::specificVolumeVLWS`).
    #[allow(clippy::too_many_arguments)]
    pub fn specific_volume_vlws(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        gas: Option<VlwsPhaseInput<'_>>,
        liquid: Option<VlwsPhaseInput<'_>>,
        water: Option<VlwsPhaseInput<'_>>,
        solid: Option<VlwsPhaseInput<'_>>,
    ) -> Result<f64> {
        let phases = inverse_phase_mapping_vlws(z, gas, liquid, water, solid)?;
        self.mp_specific_volume(temperature, pressure, &phases)
    }

    /// Multiphase molar entropy (J/(mol K)) from VLWS variables (`vls::specificEntropyVLWS`).
    #[allow(clippy::too_many_arguments)]
    pub fn specific_entropy_vlws(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        gas: Option<VlwsPhaseInput<'_>>,
        liquid: Option<VlwsPhaseInput<'_>>,
        water: Option<VlwsPhaseInput<'_>>,
        solid: Option<VlwsPhaseInput<'_>>,
    ) -> Result<f64> {
        let phases = inverse_phase_mapping_vlws(z, gas, liquid, water, solid)?;
        self.mp_entropy(temperature, pressure, &phases)
    }

    /// Format a diagnostic summary of a multiphase state (`vls::printCurrentPhases`).
    pub fn format_current_phases(&self, state: &VlsState) -> Result<String> {
        let mut out = String::new();
        let _ = writeln!(out, "Current temperature: {:25.16e}", state.temperature);
        let _ = writeln!(out, "Current pressure: {:25.16e}", state.pressure);
        let _ = writeln!(out, "Overall composition:");
        for &zi in &state.feed {
            let _ = writeln!(out, "{zi:25.16e}");
        }
        let _ = writeln!(out, "Current phases:");
        for ph in &state.phases {
            let mw: f64 = ph
                .composition
                .iter()
                .enumerate()
                .map(|(i, &xi)| xi * self.fluid().component_molar_mass(i))
                .sum();
            let _ = writeln!(out, "Phase: {}", ph.phase.name());
            let _ = writeln!(out, "beta: {}", ph.fraction);
            let _ = writeln!(out, "Mole weight: {mw}");
            let _ = writeln!(out, "X: {:?}", ph.composition);
            if state.temperature > 0.0 && state.pressure > 0.0 {
                let res = self.vls_thermo(
                    state.temperature,
                    state.pressure,
                    &ph.composition,
                    ph.phase,
                    false,
                )?;
                let lnf: Vec<f64> = res
                    .ln_fug
                    .iter()
                    .zip(&ph.composition)
                    .map(|(&lf, &xi)| if xi > 0.0 { lf + xi.ln() } else { 0.0 })
                    .collect();
                let _ = writeln!(out, "lnFug + ln(X): {lnf:?}");
            }
        }
        Ok(out)
    }

    /// Solve vapor-liquid-solid (VLS) isothermal-isobaric equilibrium at `(T, P, z)`.
    ///
    /// Evaluates every registered solid in [`SolidEos::solid_components`] present in
    /// the feed, checks solid stability against the equilibrium fluid assemblage,
    /// verifies fluid phase stability of every returned `S + fluid` or `V + L + S`
    /// candidate, and returns the lowest-Gibbs verified stable equilibrium (or an
    /// explicit error if no stable candidate converges or if simultaneous
    /// precipitation of multiple distinct solid species is required).
    pub fn vls_tp_flash(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
    ) -> Result<VlsFlashResult> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.fluid().num_components();
        if z.len() != nc || z.iter().any(|v| !v.is_finite() || *v < 0.0) {
            return Err(Error::InvalidInput(
                "finite non-negative feed matching component count required",
            ));
        }
        let total: f64 = z.iter().copied().sum();
        positive(total, "total composition")?;
        let feed: Vec<f64> = z.iter().map(|&v| v / total).collect();

        // Start from fluid-only TP flash and resolve any `Single` marker to its
        // concrete minimum-Gibbs phase (`Vapor` or `Liquid`) under `self.fluid()`.
        let fluid_flash = self
            .fluid()
            .two_phase_tp_flash(temperature, pressure, &feed)?;
        let (fluid_phases, fluid_betas, fluid_comps) =
            self.resolved_flash_phase_vecs(temperature, pressure, &fluid_flash, &feed)?;

        let present_solids: Vec<usize> = self
            .solid_components()
            .iter()
            .copied()
            .filter(|&idx| feed[idx] > 0.0)
            .collect();

        if present_solids.is_empty() {
            return Ok(build_vls_result(
                temperature,
                pressure,
                feed,
                fluid_phases
                    .into_iter()
                    .zip(fluid_betas)
                    .zip(fluid_comps)
                    .map(|((phase, fraction), composition)| PhaseComposition {
                        phase,
                        fraction,
                        composition,
                    })
                    .collect(),
                fluid_flash.fugacity_residual,
            ));
        }

        // Pure single-active-component check (matches any registered solid present at z = 1).
        let active_count = feed.iter().filter(|&&v| v > 1.0e-15).count();
        if active_count == 1
            && let Some(&is) = present_solids
                .iter()
                .find(|&&idx| (feed[idx] - 1.0).abs() < 1.0e-12)
        {
            let sf = self.solid_gibbs_fugacity(temperature, pressure, is)?;
            let fug_min = self.fluid().tp_fugacity(
                temperature,
                pressure,
                &feed,
                Phase::MinimumGibbs,
                false,
            )?;
            if sf.ln_fugacity < fug_min.ln_phi[is] {
                let mut z_sol = vec![0.0; nc];
                z_sol[is] = 1.0;
                return Ok(build_vls_result(
                    temperature,
                    pressure,
                    feed,
                    vec![PhaseComposition {
                        phase: VlsPhase::Solid,
                        fraction: 1.0,
                        composition: z_sol,
                    }],
                    0.0,
                ));
            }
            let best_phase = match fug_min.resolved_phase {
                Phase::Vapor => VlsPhase::Vapor,
                Phase::Liquid | Phase::MinimumGibbs => VlsPhase::Liquid,
            };
            return Ok(build_vls_result(
                temperature,
                pressure,
                feed.clone(),
                vec![PhaseComposition {
                    phase: best_phase,
                    fraction: 1.0,
                    composition: feed,
                }],
                0.0,
            ));
        }

        // Evaluate inverse fugacities of the equilibrium fluid assemblage once to test
        // every registered solid present in the feed.
        let mut inv_fugacities = Vec::with_capacity(fluid_phases.len());
        for (phase, comp) in fluid_phases.iter().zip(&fluid_comps) {
            let fluid_phase = phase.to_fluid_phase().expect("fluid phase");
            let fug = self
                .fluid()
                .tp_fugacity(temperature, pressure, comp, fluid_phase, false)?;
            inv_fugacities.push(fug.ln_phi.iter().map(|&lp| (-lp).exp()).collect());
        }

        let mut forming_solids = Vec::new();
        for &is in &present_solids {
            let (beta_s_est, ln_fugs) = self.solid_forming(
                temperature,
                pressure,
                is,
                &feed,
                &fluid_betas,
                &inv_fugacities,
            )?;
            if beta_s_est > 0.0 {
                forming_solids.push((is, ln_fugs));
            }
        }

        if forming_solids.is_empty() {
            return Ok(build_vls_result(
                temperature,
                pressure,
                feed,
                fluid_phases
                    .into_iter()
                    .zip(fluid_betas)
                    .zip(fluid_comps)
                    .map(|((phase, fraction), composition)| PhaseComposition {
                        phase,
                        fraction,
                        composition,
                    })
                    .collect(),
                fluid_flash.fugacity_residual,
            ));
        }

        // Solve single-solid equilibrium for each forming registered solid, verifying
        // both fluid stability and stability against all other registered solids.
        let mut best_stable: Option<(f64, Vec<PhaseComposition>, f64)> = None;
        let mut multi_solid_required = false;

        for (is, ln_fugs) in forming_solids {
            if let Ok((g_cand, phases_cand, resid_cand)) =
                self.solve_single_solid_vls(temperature, pressure, &feed, is, ln_fugs, &fluid_flash)
            {
                if self.other_registered_solid_forming(
                    temperature,
                    pressure,
                    &feed,
                    is,
                    &phases_cand,
                )? {
                    multi_solid_required = true;
                    continue;
                }
                let better = best_stable
                    .as_ref()
                    .is_none_or(|(best_g, ..)| g_cand < *best_g);
                if better {
                    best_stable = Some((g_cand, phases_cand, resid_cand));
                }
            }
        }

        if let Some((_, phases, resid)) = best_stable {
            return Ok(build_vls_result(temperature, pressure, feed, phases, resid));
        }

        if multi_solid_required {
            return Err(Error::Unsupported(
                "simultaneous precipitation of multiple distinct solid species is not supported",
            ));
        }

        Err(Error::NotConverged(
            "VLS equilibrium did not converge to a stable phase assemblage",
        ))
    }

    #[allow(clippy::type_complexity)]
    fn resolved_flash_phase_vecs(
        &self,
        temperature: f64,
        pressure: f64,
        flash: &crate::flash::FlashResult,
        feed: &[f64],
    ) -> Result<(Vec<VlsPhase>, Vec<f64>, Vec<Vec<f64>>)> {
        match flash.phase {
            FlashPhase::TwoPhase => Ok((
                vec![VlsPhase::Vapor, VlsPhase::Liquid],
                vec![flash.vapor_fraction, flash.liquid_fraction],
                vec![flash.vapor.clone(), flash.liquid.clone()],
            )),
            FlashPhase::Vapor => Ok((vec![VlsPhase::Vapor], vec![1.0], vec![feed.to_vec()])),
            FlashPhase::Liquid => Ok((vec![VlsPhase::Liquid], vec![1.0], vec![feed.to_vec()])),
            FlashPhase::Single => {
                let fug = self.fluid().tp_fugacity(
                    temperature,
                    pressure,
                    feed,
                    Phase::MinimumGibbs,
                    false,
                )?;
                let resolved = match fug.resolved_phase {
                    Phase::Vapor => VlsPhase::Vapor,
                    Phase::Liquid | Phase::MinimumGibbs => VlsPhase::Liquid,
                };
                Ok((vec![resolved], vec![1.0], vec![feed.to_vec()]))
            }
        }
    }

    fn other_registered_solid_forming(
        &self,
        temperature: f64,
        pressure: f64,
        feed: &[f64],
        active_solid: usize,
        phases: &[PhaseComposition],
    ) -> Result<bool> {
        let other_solids: Vec<usize> = self
            .solid_components()
            .iter()
            .copied()
            .filter(|&idx| idx != active_solid && feed[idx] > 0.0)
            .collect();
        if other_solids.is_empty() {
            return Ok(false);
        }
        let mut fluid_betas = Vec::new();
        let mut inv_fugs = Vec::new();
        for ph in phases {
            if ph.phase == VlsPhase::Solid || ph.fraction <= 0.0 {
                continue;
            }
            let fp = ph.phase.to_fluid_phase().expect("fluid phase");
            let fug =
                self.fluid()
                    .tp_fugacity(temperature, pressure, &ph.composition, fp, false)?;
            fluid_betas.push(ph.fraction);
            inv_fugs.push(fug.ln_phi.iter().map(|&lp| (-lp).exp()).collect());
        }
        for js in other_solids {
            let (beta_js, _) =
                self.solid_forming(temperature, pressure, js, feed, &fluid_betas, &inv_fugs)?;
            if beta_js > 1.0e-10 {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Solve single-solid equilibrium for solid component `is`, returning ONLY a
    /// stability-verified candidate `(g_dimless, phases, fugacity_residual)`.
    fn solve_single_solid_vls(
        &self,
        temperature: f64,
        pressure: f64,
        feed: &[f64],
        is: usize,
        ln_fugs: f64,
        fluid_flash: &crate::flash::FlashResult,
    ) -> Result<(f64, Vec<PhaseComposition>, f64)> {
        let nc = feed.len();
        let mut z_sol = vec![0.0; nc];
        z_sol[is] = 1.0;

        let mut stable_candidates: Vec<(f64, Vec<PhaseComposition>, f64)> = Vec::new();
        let mut vls_seeds: Vec<(f64, f64, Vec<f64>, Vec<f64>)> = Vec::new();

        // 1. Try 2-phase fluid+solid candidates (Vapor+Solid and Liquid+Solid) and
        // strictly verify residual-fluid stability before accepting any S+fluid state.
        let mut checked_betas: Vec<f64> = Vec::with_capacity(2);
        for phase in [Phase::Vapor, Phase::Liquid] {
            if let Ok((beta_sol, z_star, resid)) =
                self.solve_two_phase_fluid_solid(temperature, pressure, feed, is, ln_fugs, phase)
            {
                if checked_betas
                    .iter()
                    .any(|&b_prev| (b_prev - beta_sol).abs() < 1.0e-10)
                {
                    continue;
                }
                checked_betas.push(beta_sol);
                let sub_flash = self
                    .fluid()
                    .two_phase_tp_flash(temperature, pressure, &z_star)?;
                if sub_flash.phase == FlashPhase::TwoPhase {
                    vls_seeds.push((
                        beta_sol,
                        sub_flash.vapor_fraction,
                        sub_flash.vapor,
                        sub_flash.liquid,
                    ));
                    continue;
                }
                let stable = self
                    .fluid()
                    .fluid_stability(temperature, pressure, &z_star)?;
                if !stable {
                    continue;
                }
                let fug_min = self.fluid().tp_fugacity(
                    temperature,
                    pressure,
                    &z_star,
                    Phase::MinimumGibbs,
                    false,
                )?;
                if fug_min.resolved_phase != phase {
                    continue;
                }
                let g = self.dimensionless_gibbs_fluid_solid(
                    temperature,
                    pressure,
                    beta_sol,
                    &z_star,
                    phase,
                    is,
                    ln_fugs,
                )?;
                stable_candidates.push((
                    g,
                    vec![
                        PhaseComposition {
                            phase: VlsPhase::from(phase),
                            fraction: 1.0 - beta_sol,
                            composition: z_star,
                        },
                        PhaseComposition {
                            phase: VlsPhase::Solid,
                            fraction: beta_sol,
                            composition: z_sol.clone(),
                        },
                    ],
                    resid,
                ));
            }
        }

        // Also seed 3-phase V+L+S from the initial 2-phase fluid flash if present.
        if fluid_flash.phase == FlashPhase::TwoPhase {
            vls_seeds.push((
                0.25 * feed[is],
                fluid_flash.vapor_fraction,
                fluid_flash.vapor.clone(),
                fluid_flash.liquid.clone(),
            ));
        }

        // 2. Try direct 3-phase V+L+S Newton from all collected seeds.
        let mut found_3ph = false;
        for (bs_init, bv_init, y_init, x_init) in vls_seeds {
            if let Ok(cand) = self.verify_and_package_three_phase_vls(
                temperature,
                pressure,
                feed,
                is,
                ln_fugs,
                bs_init,
                bv_init,
                &y_init,
                &x_init,
            ) {
                stable_candidates.push(cand);
                found_3ph = true;
            }
        }

        // 3. If no verified stable candidate succeeded yet (or a 3-phase seed failed
        // direct Newton), solve the 1D convex equilibrium-fluid potential
        // `g(beta_sol) = ln f_is(fluid_flash(z*(beta_sol))) - ln_fugs = 0` on
        // `[0, feed[is])` and polish the bracketed state.
        if (stable_candidates.is_empty()
            || (!found_3ph && fluid_flash.phase == FlashPhase::TwoPhase))
            && let Ok(cand) =
                self.solve_convex_equilibrium_vls(temperature, pressure, feed, is, ln_fugs)
        {
            stable_candidates.push(cand);
        }

        stable_candidates
            .into_iter()
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .ok_or(Error::NotConverged(
                "VLS equilibrium did not converge to a stable phase assemblage",
            ))
    }

    /// Solve `g(beta_sol) = ln f_is(fluid_flash(z*(beta_sol))) - ln_fugs = 0` by
    /// monotone 1D bracketing over the equilibrium fluid flash (convex total Gibbs
    /// energy in `beta_sol`), then polish with coupled Newton and verify stability.
    fn solve_convex_equilibrium_vls(
        &self,
        temperature: f64,
        pressure: f64,
        feed: &[f64],
        is: usize,
        ln_fugs: f64,
    ) -> Result<(f64, Vec<PhaseComposition>, f64)> {
        let nc = feed.len();
        let eval_eq_fluid = |beta_sol: f64| -> Result<(f64, crate::flash::FlashResult, Vec<f64>)> {
            let mut z_star = feed.to_vec();
            z_star[is] = feed[is] - beta_sol;
            if z_star[is] <= 0.0 || 1.0 - beta_sol <= 0.0 {
                return Err(Error::InvalidInput("solid fraction out of bounds"));
            }
            let inv = 1.0 / (1.0 - beta_sol);
            for v in &mut z_star {
                *v *= inv;
            }
            let fl = self
                .fluid()
                .two_phase_tp_flash(temperature, pressure, &z_star)?;
            let ln_f_is = match fl.phase {
                FlashPhase::TwoPhase => {
                    let fug_l = self.fluid().tp_fugacity(
                        temperature,
                        pressure,
                        &fl.liquid,
                        Phase::Liquid,
                        false,
                    )?;
                    fug_l.ln_phi[is] + fl.liquid[is].ln()
                }
                FlashPhase::Vapor => {
                    let fug = self.fluid().tp_fugacity(
                        temperature,
                        pressure,
                        &z_star,
                        Phase::Vapor,
                        false,
                    )?;
                    fug.ln_phi[is] + z_star[is].ln()
                }
                FlashPhase::Liquid => {
                    let fug = self.fluid().tp_fugacity(
                        temperature,
                        pressure,
                        &z_star,
                        Phase::Liquid,
                        false,
                    )?;
                    fug.ln_phi[is] + z_star[is].ln()
                }
                FlashPhase::Single => {
                    let fug = self.fluid().tp_fugacity(
                        temperature,
                        pressure,
                        &z_star,
                        Phase::MinimumGibbs,
                        false,
                    )?;
                    fug.ln_phi[is] + z_star[is].ln()
                }
            };
            Ok((ln_f_is - ln_fugs, fl, z_star))
        };

        let mut lo = 0.0_f64;
        let mut hi = feed[is] * (1.0 - 1.0e-12);
        let (mut g_lo, _, _) = eval_eq_fluid(lo)?;
        if g_lo <= 0.0 {
            return Err(Error::NotConverged("solid not stable at beta_sol = 0"));
        }
        let (mut g_hi, _, _) = eval_eq_fluid(hi)?;
        while g_hi >= 0.0 && hi < feed[is] * (1.0 - 1.0e-15) {
            hi = 0.5 * (hi + feed[is]);
            g_hi = eval_eq_fluid(hi)?.0;
        }
        if g_hi >= 0.0 {
            return Err(Error::NotConverged(
                "failed to bracket convex equilibrium solid fraction",
            ));
        }

        let mut best_state: Option<(f64, f64, crate::flash::FlashResult, Vec<f64>)> = None;
        for iter in 0..70 {
            // Hybrid secant / bisection step preserving strict bracket [lo, hi].
            let secant = if iter % 3 != 0 && (g_lo - g_hi).abs() > 1.0e-14 {
                lo + g_lo * (hi - lo) / (g_lo - g_hi)
            } else {
                0.5 * (lo + hi)
            };
            let margin = 0.05 * (hi - lo);
            let beta_mid = if secant > lo + margin && secant < hi - margin {
                secant
            } else {
                0.5 * (lo + hi)
            };
            let (g_mid, fl_mid, z_star_mid) = eval_eq_fluid(beta_mid)?;
            let keep = best_state.as_ref().is_none_or(|(bg, ..)| g_mid.abs() < *bg);
            if keep {
                best_state = Some((g_mid.abs(), beta_mid, fl_mid.clone(), z_star_mid.clone()));
            }
            if g_mid.abs() < 1.0e-11 || (hi - lo) <= 1.0e-13 * feed[is].max(1.0) {
                best_state = Some((g_mid.abs(), beta_mid, fl_mid, z_star_mid));
                break;
            }
            if g_mid > 0.0 {
                lo = beta_mid;
                g_lo = g_mid;
            } else {
                hi = beta_mid;
                g_hi = g_mid;
            }
        }

        let (g_abs, beta_star, fl_star, z_star) = best_state.ok_or(Error::NotConverged(
            "convex VLS bracketing produced no state",
        ))?;
        if fl_star.phase == FlashPhase::TwoPhase {
            // Polish 3-phase V+L+S with coupled Newton from the exact bracketed state.
            if let Ok(cand) = self.verify_and_package_three_phase_vls(
                temperature,
                pressure,
                feed,
                is,
                ln_fugs,
                beta_star,
                fl_star.vapor_fraction,
                &fl_star.vapor,
                &fl_star.liquid,
            ) {
                return Ok(cand);
            }
            // If bracket already closed to high precision, verify full 3-phase residuals directly.
            if g_abs < 1.0e-8 {
                let beta_v = fl_star.vapor_fraction * (1.0 - beta_star);
                let beta_l = fl_star.liquid_fraction * (1.0 - beta_star);
                return self.package_verified_three_phase(
                    temperature,
                    pressure,
                    feed,
                    is,
                    ln_fugs,
                    beta_v,
                    beta_l,
                    beta_star,
                    fl_star.vapor,
                    fl_star.liquid,
                );
            }
            return Err(Error::NotConverged(
                "3-phase VLS polish did not converge from bracketed equilibrium",
            ));
        }

        // Single-phase fluid at beta_star: resolve concrete phase and verify stability.
        // Polish locally around `beta_star` using the exact final bracket `[lo, hi]`
        // (never restarting from `beta_sol = 0`, where a different metastable root may exist).
        let fug_min =
            self.fluid()
                .tp_fugacity(temperature, pressure, &z_star, Phase::MinimumGibbs, false)?;
        let phase = fug_min.resolved_phase;
        let (beta_sol, z_star_p, resid) = if g_abs < 1.0e-10 {
            (beta_star, z_star, g_abs)
        } else {
            self.solve_two_phase_fluid_solid_in_bracket(
                temperature,
                pressure,
                feed,
                is,
                ln_fugs,
                phase,
                lo,
                hi,
                beta_star,
            )?
        };
        let reflash = self
            .fluid()
            .two_phase_tp_flash(temperature, pressure, &z_star_p)?;
        if reflash.phase == FlashPhase::TwoPhase
            || !self
                .fluid()
                .fluid_stability(temperature, pressure, &z_star_p)?
        {
            return Err(Error::NotConverged(
                "polished S+fluid candidate failed residual fluid stability check",
            ));
        }
        let g = self.dimensionless_gibbs_fluid_solid(
            temperature,
            pressure,
            beta_sol,
            &z_star_p,
            phase,
            is,
            ln_fugs,
        )?;
        let mut z_sol = vec![0.0; nc];
        z_sol[is] = 1.0;
        Ok((
            g,
            vec![
                PhaseComposition {
                    phase: VlsPhase::from(phase),
                    fraction: 1.0 - beta_sol,
                    composition: z_star_p,
                },
                PhaseComposition {
                    phase: VlsPhase::Solid,
                    fraction: beta_sol,
                    composition: z_sol,
                },
            ],
            resid,
        ))
    }

    #[allow(clippy::too_many_arguments)]
    fn verify_and_package_three_phase_vls(
        &self,
        temperature: f64,
        pressure: f64,
        feed: &[f64],
        is: usize,
        ln_fugs: f64,
        bs_init: f64,
        bv_init: f64,
        y_init: &[f64],
        x_init: &[f64],
    ) -> Result<(f64, Vec<PhaseComposition>, f64)> {
        let (beta_v, beta_l, beta_s, y, x, _resid) = self.solve_three_phase_vls(
            temperature,
            pressure,
            feed,
            is,
            ln_fugs,
            bs_init,
            bv_init,
            y_init,
            x_init,
        )?;
        self.package_verified_three_phase(
            temperature,
            pressure,
            feed,
            is,
            ln_fugs,
            beta_v,
            beta_l,
            beta_s,
            y,
            x,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn package_verified_three_phase(
        &self,
        temperature: f64,
        pressure: f64,
        feed: &[f64],
        is: usize,
        ln_fugs: f64,
        beta_v: f64,
        beta_l: f64,
        beta_s: f64,
        y: Vec<f64>,
        x: Vec<f64>,
    ) -> Result<(f64, Vec<PhaseComposition>, f64)> {
        let nc = feed.len();
        if !(beta_v > 1.0e-12 && beta_l > 1.0e-12 && beta_s > 1.0e-12) {
            return Err(Error::NotConverged(
                "3-phase VLS candidate has non-positive phase fraction",
            ));
        }
        let max_dx = y
            .iter()
            .zip(&x)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        let fv = self
            .fluid()
            .tp_fugacity(temperature, pressure, &y, Phase::Vapor, false)?;
        let fl = self
            .fluid()
            .tp_fugacity(temperature, pressure, &x, Phase::Liquid, false)?;
        if max_dx < 1.0e-7 && (fv.volume - fl.volume).abs() < 1.0e-6 * fl.volume.max(1.0e-12) {
            return Err(Error::NotConverged(
                "3-phase VLS candidate collapsed to trivial vapor-liquid split",
            ));
        }
        let mut max_fug_resid = 0.0_f64;
        for i in 0..nc {
            if feed[i] > 0.0 {
                let lnf_v = fv.ln_phi[i] + y[i].ln();
                let lnf_l = fl.ln_phi[i] + x[i].ln();
                max_fug_resid = max_fug_resid.max((lnf_v - lnf_l).abs());
            }
        }
        let lnf_l_s = fl.ln_phi[is] + x[is].ln();
        let lnf_v_s = fv.ln_phi[is] + y[is].ln();
        max_fug_resid = max_fug_resid
            .max((lnf_l_s - ln_fugs).abs())
            .max((lnf_v_s - ln_fugs).abs());
        if !max_fug_resid.is_finite() || max_fug_resid > 1.0e-8 {
            return Err(Error::NotConverged(
                "3-phase VLS candidate failed fugacity closure",
            ));
        }
        let g_3ph = self.dimensionless_gibbs_vls(
            temperature,
            pressure,
            beta_v,
            &y,
            beta_l,
            &x,
            beta_s,
            ln_fugs,
        )?;
        let mut z_sol = vec![0.0; nc];
        z_sol[is] = 1.0;
        Ok((
            g_3ph,
            vec![
                PhaseComposition {
                    phase: VlsPhase::Vapor,
                    fraction: beta_v,
                    composition: y,
                },
                PhaseComposition {
                    phase: VlsPhase::Liquid,
                    fraction: beta_l,
                    composition: x,
                },
                PhaseComposition {
                    phase: VlsPhase::Solid,
                    fraction: beta_s,
                    composition: z_sol,
                },
            ],
            max_fug_resid,
        ))
    }

    #[allow(clippy::too_many_arguments)]
    fn dimensionless_gibbs_fluid_solid(
        &self,
        t: f64,
        p: f64,
        beta_sol: f64,
        z_star: &[f64],
        phase: Phase,
        _is: usize,
        ln_fugs: f64,
    ) -> Result<f64> {
        let fug = self.fluid().tp_fugacity(t, p, z_star, phase, false)?;
        let mut g_fluid = 0.0;
        for (&xi, &lnphi) in z_star.iter().zip(&fug.ln_phi) {
            if xi > 0.0 {
                g_fluid += xi * (xi.ln() + lnphi);
            }
        }
        Ok((1.0 - beta_sol) * g_fluid + beta_sol * ln_fugs)
    }

    #[allow(clippy::too_many_arguments)]
    fn dimensionless_gibbs_vls(
        &self,
        t: f64,
        p: f64,
        beta_v: f64,
        y: &[f64],
        beta_l: f64,
        x: &[f64],
        beta_s: f64,
        ln_fugs: f64,
    ) -> Result<f64> {
        let fv = self.fluid().tp_fugacity(t, p, y, Phase::Vapor, false)?;
        let fl = self.fluid().tp_fugacity(t, p, x, Phase::Liquid, false)?;
        let mut gv = 0.0;
        let mut gl = 0.0;
        for i in 0..y.len() {
            if y[i] > 0.0 {
                gv += y[i] * (y[i].ln() + fv.ln_phi[i]);
            }
            if x[i] > 0.0 {
                gl += x[i] * (x[i].ln() + fl.ln_phi[i]);
            }
        }
        Ok(beta_v * gv + beta_l * gl + beta_s * ln_fugs)
    }

    /// Solve `ln(phi_fluid[is](Z*)) + ln(Z*[is]) - ln_fugs = 0` for `beta_sol in (0, z[is])`.
    fn solve_two_phase_fluid_solid(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        is: usize,
        ln_fugs: f64,
        phase: Phase,
    ) -> Result<(f64, Vec<f64>, f64)> {
        let lo_init = 0.0;
        let hi_init = z[is] * (1.0 - 1.0e-14);
        self.solve_two_phase_fluid_solid_in_bracket(
            t,
            p,
            z,
            is,
            ln_fugs,
            phase,
            lo_init,
            hi_init,
            0.5 * (lo_init + hi_init),
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn solve_two_phase_fluid_solid_in_bracket(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        is: usize,
        ln_fugs: f64,
        phase: Phase,
        lo_init: f64,
        hi_init: f64,
        beta_init: f64,
    ) -> Result<(f64, Vec<f64>, f64)> {
        let nc = z.len();
        let eval = |beta_sol: f64| -> Result<(f64, f64, Vec<f64>)> {
            let mut z_star = z.to_vec();
            z_star[is] = z[is] - beta_sol;
            if z_star[is] <= 0.0 || 1.0 - beta_sol <= 0.0 {
                return Err(Error::InvalidInput(
                    "solid fraction exceeds component amount",
                ));
            }
            let inv = 1.0 / (1.0 - beta_sol);
            for v in &mut z_star {
                *v *= inv;
            }
            let fug = self.fluid().tp_fugacity(t, p, &z_star, phase, true)?;
            let f = ln_fugs - fug.ln_phi[is] - z_star[is].ln();
            let dn = fug.dln_phi_dn.as_ref().unwrap();
            let mut df_dbs = 0.0;
            for j in 0..nc {
                let dzj = if j == is {
                    (z_star[is] - 1.0) * inv
                } else {
                    z_star[j] * inv
                };
                df_dbs -= dn[is * nc + j] * dzj;
            }
            df_dbs -= (z_star[is] - 1.0) * inv / z_star[is];
            Ok((f, df_dbs, z_star))
        };

        let (f_lo, _, _) = eval(lo_init)?;
        if f_lo >= 0.0 {
            return Err(Error::NotConverged(
                "solid not stable against this fluid phase",
            ));
        }

        // Maintain bracket [lo, hi] with f(lo) < 0 < f(hi).
        let mut lo = lo_init;
        let mut hi = hi_init;
        let (mut f_hi, _, _) = eval(hi)?;
        while f_hi < 0.0 && hi < z[is] * (1.0 - 1.0e-15) {
            hi = 0.5 * (hi + z[is]);
            f_hi = eval(hi)?.0;
        }
        if f_hi < 0.0 {
            return Err(Error::NotConverged("failed to bracket solid fraction"));
        }

        let mut beta = if beta_init > lo && beta_init < hi {
            beta_init
        } else {
            0.5 * (lo + hi)
        };
        for _ in 0..80 {
            let (f, df, z_star) = eval(beta)?;
            if f.abs() < 1.0e-11 {
                return Ok((beta, z_star, f.abs()));
            }
            if f < 0.0 {
                lo = beta;
            } else {
                hi = beta;
            }
            if (hi - lo) <= 1.0e-14 * hi.max(1.0) {
                return Ok((beta, z_star, f.abs()));
            }
            let cand = if df.is_finite() && df.abs() > 1.0e-15 {
                beta - f / df
            } else {
                0.5 * (lo + hi)
            };
            beta = if cand > lo && cand < hi {
                cand
            } else {
                0.5 * (lo + hi)
            };
        }
        Err(Error::NotConverged(
            "fluid-solid fraction solver did not converge",
        ))
    }

    /// Coupled Newton solver for 3-phase V-L-S equilibrium at fixed `(T, P, z)`.
    /// Unknowns: `u = [ln K_1..nc, beta_v_rel, beta_sol]` where `X_i = Z*_i / (1 - beta_v_rel + beta_v_rel * K_i)`,
    /// `Y_i = K_i * X_i`, `Z* = (z - beta_sol * e_is) / (1 - beta_sol)`.
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn solve_three_phase_vls(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        is: usize,
        ln_fugs: f64,
        beta_sol_init: f64,
        beta_v_rel_init: f64,
        y_init: &[f64],
        x_init: &[f64],
    ) -> Result<(f64, f64, f64, Vec<f64>, Vec<f64>, f64)> {
        let nc = z.len();
        let active: Vec<usize> = (0..nc).filter(|&i| z[i] > 0.0).collect();
        let m = active.len();
        if m < 3 {
            // Gibbs phase rule: binary cannot have 3 phases at generic fixed (T, P).
            return Err(Error::NotConverged(
                "3-phase VLS at fixed (T, P) requires at least 3 active components",
            ));
        }
        let dim = m + 2; // ln K_a (m), beta_v_rel, beta_sol
        let mut u = vec![0.0; dim];
        for (idx, &a) in active.iter().enumerate() {
            let k_a = (y_init[a] / x_init[a].max(1.0e-30)).clamp(1.0e-12, 1.0e12);
            u[idx] = k_a.ln();
        }
        u[m] = beta_v_rel_init.clamp(1.0e-6, 1.0 - 1.0e-6);
        u[m + 1] = beta_sol_init.clamp(1.0e-9, z[is] * (1.0 - 1.0e-6));

        for _ in 0..80 {
            let beta = u[m];
            let beta_sol = u[m + 1];
            if beta <= 0.0 || beta >= 1.0 || beta_sol <= 0.0 || beta_sol >= z[is] {
                return Err(Error::NotConverged("VLS 3-phase exited physical simplex"));
            }
            let inv_f = 1.0 / (1.0 - beta_sol);
            let mut z_star = vec![0.0; nc];
            for &a in &active {
                z_star[a] = if a == is {
                    (z[is] - beta_sol) * inv_f
                } else {
                    z[a] * inv_f
                };
            }
            let mut k_full = vec![1.0; nc];
            let mut x = vec![0.0; nc];
            let mut y = vec![0.0; nc];
            for (idx, &a) in active.iter().enumerate() {
                let ka = u[idx].exp();
                k_full[a] = ka;
                let denom = 1.0 - beta + beta * ka;
                x[a] = z_star[a] / denom;
                y[a] = ka * x[a];
            }

            let fl = self.fluid().tp_fugacity(t, p, &x, Phase::Liquid, true)?;
            let fv = self.fluid().tp_fugacity(t, p, &y, Phase::Vapor, true)?;

            let mut res = vec![0.0; dim];
            for (idx, &a) in active.iter().enumerate() {
                res[idx] = u[idx] + fv.ln_phi[a] - fl.ln_phi[a];
            }
            res[m] = active.iter().map(|&a| y[a] - x[a]).sum();
            res[m + 1] = fl.ln_phi[is] + x[is].ln() - ln_fugs;

            let norm = res.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            if norm < 1.0e-10 {
                let beta_v = beta * (1.0 - beta_sol);
                let beta_l = (1.0 - beta) * (1.0 - beta_sol);
                return Ok((beta_v, beta_l, beta_sol, y, x, norm));
            }

            let dnl = fl.dln_phi_dn.as_ref().unwrap();
            let dnv = fv.dln_phi_dn.as_ref().unwrap();

            let mut jac = vec![0.0; dim * dim];
            // Derivatives w.r.t. ln K_b
            for (col, &b) in active.iter().enumerate() {
                let factor = x[b] * y[b] / z_star[b];
                let dxb = -beta * factor;
                let dyb = (1.0 - beta) * factor;
                for (row, &a) in active.iter().enumerate() {
                    let mut val = dnv[a * nc + b] * dyb - dnl[a * nc + b] * dxb;
                    if row == col {
                        val += 1.0;
                    }
                    jac[row * dim + col] = val;
                }
                jac[m * dim + col] = factor;
                let mut s_val = dnl[is * nc + b] * dxb;
                if b == is {
                    s_val += dxb / x[is];
                }
                jac[(m + 1) * dim + col] = s_val;
            }
            // Derivatives w.r.t. beta (col m)
            let mut dx_db = vec![0.0; nc];
            let mut dy_db = vec![0.0; nc];
            for &a in &active {
                let c = -(y[a] - x[a]) / z_star[a];
                dx_db[a] = x[a] * c;
                dy_db[a] = y[a] * c;
            }
            for (row, &a) in active.iter().enumerate() {
                let mut val = 0.0;
                for &b in &active {
                    val += dnv[a * nc + b] * dy_db[b] - dnl[a * nc + b] * dx_db[b];
                }
                jac[row * dim + m] = val;
            }
            jac[m * dim + m] = active.iter().map(|&a| dy_db[a] - dx_db[a]).sum();
            let mut s_db = dx_db[is] / x[is];
            for &b in &active {
                s_db += dnl[is * nc + b] * dx_db[b];
            }
            jac[(m + 1) * dim + m] = s_db;

            // Derivatives w.r.t. beta_sol (col m + 1)
            let mut dx_ds = vec![0.0; nc];
            let mut dy_ds = vec![0.0; nc];
            for &a in &active {
                let mult = if a == is {
                    (1.0 - 1.0 / z_star[is]) * inv_f
                } else {
                    inv_f
                };
                dx_ds[a] = x[a] * mult;
                dy_ds[a] = y[a] * mult;
            }
            for (row, &a) in active.iter().enumerate() {
                let mut val = 0.0;
                for &b in &active {
                    val += dnv[a * nc + b] * dy_ds[b] - dnl[a * nc + b] * dx_ds[b];
                }
                jac[row * dim + m + 1] = val;
            }
            jac[m * dim + m + 1] = active.iter().map(|&a| dy_ds[a] - dx_ds[a]).sum();
            let mut s_ds = dx_ds[is] / x[is];
            for &b in &active {
                s_ds += dnl[is * nc + b] * dx_ds[b];
            }
            jac[(m + 1) * dim + m + 1] = s_ds;

            let mut step: Vec<f64> = res.iter().map(|v| -v).collect();
            solve_linear_in_place(&mut jac, &mut step)?;

            // Damped step with simplex feasibility + residual backtracking line search.
            let mut alpha: f64 = 1.0;
            for &s in &step[..m] {
                if s.abs() > 2.0 {
                    alpha = alpha.min(2.0 / s.abs());
                }
            }
            if step[m] < 0.0 && u[m] + alpha * step[m] <= 0.0 {
                alpha = alpha.min(0.8 * u[m] / (-step[m]));
            } else if step[m] > 0.0 && u[m] + alpha * step[m] >= 1.0 {
                alpha = alpha.min(0.8 * (1.0 - u[m]) / step[m]);
            }
            if step[m + 1] < 0.0 && u[m + 1] + alpha * step[m + 1] <= 0.0 {
                alpha = alpha.min(0.8 * u[m + 1] / (-step[m + 1]));
            } else if step[m + 1] > 0.0 && u[m + 1] + alpha * step[m + 1] >= z[is] {
                alpha = alpha.min(0.8 * (z[is] - u[m + 1]) / step[m + 1]);
            }

            let mut accepted = false;
            for _ in 0..16 {
                let b_new = u[m] + alpha * step[m];
                let bs_new = u[m + 1] + alpha * step[m + 1];
                if b_new > 1.0e-10
                    && b_new < 1.0 - 1.0e-10
                    && bs_new > 1.0e-12
                    && bs_new < z[is] * (1.0 - 1.0e-10)
                {
                    let mut u_try = u.clone();
                    for k in 0..dim {
                        u_try[k] += alpha * step[k];
                    }
                    let inv_try = 1.0 / (1.0 - bs_new);
                    let mut z_try = vec![0.0; nc];
                    for &a in &active {
                        z_try[a] = if a == is {
                            (z[is] - bs_new) * inv_try
                        } else {
                            z[a] * inv_try
                        };
                    }
                    let mut x_try = vec![0.0; nc];
                    let mut y_try = vec![0.0; nc];
                    for (idx, &a) in active.iter().enumerate() {
                        let ka = u_try[idx].exp();
                        let denom = 1.0 - b_new + b_new * ka;
                        x_try[a] = z_try[a] / denom;
                        y_try[a] = ka * x_try[a];
                    }
                    if let (Ok(fl_t), Ok(fv_t)) = (
                        self.fluid().tp_fugacity(t, p, &x_try, Phase::Liquid, false),
                        self.fluid().tp_fugacity(t, p, &y_try, Phase::Vapor, false),
                    ) {
                        let mut r_try = (fl_t.ln_phi[is] + x_try[is].ln() - ln_fugs).abs();
                        r_try = r_try.max(
                            active
                                .iter()
                                .map(|&a| y_try[a] - x_try[a])
                                .sum::<f64>()
                                .abs(),
                        );
                        for (idx, &a) in active.iter().enumerate() {
                            r_try = r_try.max((u_try[idx] + fv_t.ln_phi[a] - fl_t.ln_phi[a]).abs());
                        }
                        if r_try.is_finite() && (r_try < norm || alpha < 1.0e-3) {
                            u = u_try;
                            accepted = true;
                            break;
                        }
                    }
                }
                alpha *= 0.5;
            }
            if !accepted {
                return Err(Error::NotConverged(
                    "3-phase VLS Newton line search failed to maintain feasibility",
                ));
            }
        }
        Err(Error::NotConverged(
            "3-phase VLS Newton solver did not converge",
        ))
    }
}

fn validate_phase_composition(comp: &[f64], nc: usize) -> Result<()> {
    if comp.len() != nc || comp.iter().any(|v| !v.is_finite() || *v < 0.0) {
        return Err(Error::InvalidInput(
            "phase composition must be finite, non-negative, and match feed length",
        ));
    }
    let sum: f64 = comp.iter().copied().sum();
    if (sum - 1.0).abs() > 1.0e-6 {
        return Err(Error::InvalidInput(
            "phase composition must be normalized to sum to one",
        ));
    }
    Ok(())
}

fn build_vls_result(
    temperature: f64,
    pressure: f64,
    feed: Vec<f64>,
    phases: Vec<PhaseComposition>,
    fugacity_residual: f64,
) -> VlsFlashResult {
    let mut max_mb = 0.0_f64;
    for (i, &zi) in feed.iter().enumerate() {
        let sum_i: f64 = phases.iter().map(|p| p.fraction * p.composition[i]).sum();
        max_mb = max_mb.max((sum_i - zi).abs());
    }
    VlsFlashResult {
        temperature,
        pressure,
        feed,
        phases,
        fugacity_residual,
        mass_balance_residual: max_mb,
    }
}
