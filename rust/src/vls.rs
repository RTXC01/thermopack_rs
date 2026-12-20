//! Vapor-liquid-solid (VLS) thermodynamic interface, multiphase property
//! aggregation, VLWS phase mapping, and VLS TP equilibrium solver.
//! Ported from `src/vls.f90`.
//! Copyright thermotools and Contributors. Apache-2.0.

use std::fmt::Write as _;

use crate::R;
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
        let feed: Vec<f64> = if (total - 1.0).abs() == 0.0 {
            z.to_vec()
        } else {
            z.iter().map(|&v| v / total).collect()
        };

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
        let active_count = feed.iter().filter(|&&v| v > 1.0e-15).count();
        let q_non_s: f64 = feed
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != is)
            .map(|(_, &v)| v)
            .sum();
        if q_non_s <= 0.0 {
            return Err(Error::InvalidInput(
                "mixture solid-fluid equilibrium requires positive non-solid feed amount",
            ));
        }

        let mut z_sol = vec![0.0; nc];
        z_sol[is] = 1.0;

        let mut stable_candidates: Vec<(f64, Vec<PhaseComposition>, f64)> = Vec::new();
        let mut vls_seeds: Vec<(f64, f64, Vec<f64>, Vec<f64>)> = Vec::new();

        // 1. Try 2-phase fluid+solid candidates (Vapor+Solid and Liquid+Solid) solved
        // directly in the well-scaled residual-fluid composition variable `u = z*[is]`,
        // reusing the stability evidence produced by `two_phase_tp_flash`.
        let mut checked_states: Vec<(f64, f64)> = Vec::with_capacity(2);
        for phase in [Phase::Vapor, Phase::Liquid] {
            if let Ok(cand) = self.solve_two_phase_fluid_solid(
                temperature,
                pressure,
                feed,
                is,
                q_non_s,
                ln_fugs,
                phase,
            ) {
                if checked_states.iter().any(|&(u_prev, v_prev)| {
                    (u_prev - cand.u).abs() <= 1.0e-10 * cand.u.max(1.0e-12)
                        && (v_prev - cand.volume).abs() <= 1.0e-6 * cand.volume.max(1.0e-12)
                }) {
                    continue;
                }
                checked_states.push((cand.u, cand.volume));

                // `two_phase_tp_flash` already runs tangent-plane stability on `z_star` and
                // returns single-phase only when `stability.stable == true`, along with the
                // minimum-Gibbs volume. Reuse that certificate directly.
                let sub_flash =
                    self.fluid()
                        .two_phase_tp_flash(temperature, pressure, &cand.z_star)?;
                if sub_flash.phase == FlashPhase::TwoPhase {
                    vls_seeds.push((
                        cand.beta_sol,
                        sub_flash.vapor_fraction,
                        sub_flash.vapor,
                        sub_flash.liquid,
                    ));
                    continue;
                }
                let v_min = sub_flash
                    .vapor_volume
                    .or(sub_flash.liquid_volume)
                    .unwrap_or(cand.volume);
                if (v_min - cand.volume).abs() > 1.0e-5 * v_min.max(cand.volume).max(1.0e-12) {
                    // `phase` solved a metastable root rather than the minimum-Gibbs root.
                    continue;
                }
                // For 3+ active components, also check competing pure-component / boundary
                // trial compositions against the single-fluid tangent plane (catching
                // immiscible phases missed by 2-trial Wilson-K stability).
                if active_count >= 3 {
                    let d_single: Vec<f64> = (0..nc)
                        .map(|i| {
                            if feed[i] > 0.0 && cand.z_star[i] > 0.0 {
                                cand.ln_phi[i] + cand.z_star[i].ln()
                            } else {
                                0.0
                            }
                        })
                        .collect();
                    if let Err((w_trial, trial_phase, _)) = self.certify_common_tangent_stability(
                        temperature,
                        pressure,
                        feed,
                        &cand.z_star,
                        &cand.z_star,
                        &d_single,
                        false,
                    ) {
                        let (y_s, x_s) = if trial_phase == Phase::Vapor {
                            (w_trial, cand.z_star.clone())
                        } else {
                            (cand.z_star.clone(), w_trial)
                        };
                        vls_seeds.push((cand.beta_sol, 0.5, y_s, x_s));
                        continue;
                    }
                }
                let resolved_phase =
                    concrete_vls_phase(sub_flash.phase, temperature, pressure, v_min);
                let g = dimensionless_gibbs_from_ln_phi(
                    cand.beta_f,
                    cand.beta_sol,
                    &cand.z_star,
                    &cand.ln_phi,
                    ln_fugs,
                );
                stable_candidates.push((
                    g,
                    vec![
                        PhaseComposition {
                            phase: resolved_phase,
                            fraction: cand.beta_f,
                            composition: cand.z_star,
                        },
                        PhaseComposition {
                            phase: VlsPhase::Solid,
                            fraction: cand.beta_sol,
                            composition: z_sol.clone(),
                        },
                    ],
                    cand.fugacity_residual,
                ));
            }
        }

        // By convexity of `G_tot(beta_sol) = G_fluid*(z - beta_sol * e_is) + beta_sol * mu_s`,
        // a stationary point `mu_is(z*) == mu_s` whose residual fluid `z*` is globally
        // stable is already the global equilibrium. Avoid redundant 3-phase / convex work.
        if !stable_candidates.is_empty() {
            return stable_candidates
                .into_iter()
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .ok_or(Error::NotConverged(
                    "VLS equilibrium did not converge to a stable phase assemblage",
                ));
        }

        // 2. For 3+ active components, attempt certified 3-phase V+L+S Newton from all
        // collected two-phase residual seeds (plus the initial fluid split if present),
        // skipping redundant common-tangent certifications when multiple seeds converge
        // to the same 3-phase root.
        if active_count >= 3 {
            if fluid_flash.phase == FlashPhase::TwoPhase {
                vls_seeds.push((
                    0.25 * feed[is],
                    fluid_flash.vapor_fraction,
                    fluid_flash.vapor.clone(),
                    fluid_flash.liquid.clone(),
                ));
            }
            let mut seen_3ph: Vec<(f64, f64, f64)> = Vec::new();
            for (bs_init, bv_init, y_init, x_init) in vls_seeds {
                if let Ok(cand) = self.solve_and_certify_three_phase_vls(
                    temperature,
                    pressure,
                    feed,
                    is,
                    ln_fugs,
                    bs_init,
                    bv_init,
                    &y_init,
                    &x_init,
                    &mut seen_3ph,
                ) {
                    stable_candidates.push(cand);
                    // Common-tangent certification proves global Gibbs optimality for
                    // this single-solid assemblage; no further 3-phase seeds needed.
                    break;
                }
            }
        }

        // 3. Convex 1D equilibrium-fluid fallback in well-scaled `u = z*[is]` coordinates
        // when direct solves did not yet produce a certified stable assemblage.
        if stable_candidates.is_empty()
            && let Ok(cand) =
                self.solve_convex_equilibrium_vls(temperature, pressure, feed, is, q_non_s, ln_fugs)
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

    /// Solve `g(u) = ln f_is(fluid_flash(z*(u))) - ln_fugs = 0` by monotone 1D
    /// bracketing in the well-scaled residual-fluid composition `u = z*[is]` on
    /// `(0, feed[is]]`, then polish and certify common-tangent stability.
    fn solve_convex_equilibrium_vls(
        &self,
        temperature: f64,
        pressure: f64,
        feed: &[f64],
        is: usize,
        q_non_s: f64,
        ln_fugs: f64,
    ) -> Result<(f64, Vec<PhaseComposition>, f64)> {
        let nc = feed.len();
        let active_count = feed.iter().filter(|&&v| v > 1.0e-15).count();
        let eval_eq_fluid =
            |u: f64| -> Result<(f64, f64, f64, crate::flash::FlashResult, Vec<f64>)> {
                let (beta_sol, beta_f, z_star) = residual_fluid_from_u(feed, is, q_non_s, u)?;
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
                        fug.ln_phi[is] + u.ln()
                    }
                    FlashPhase::Liquid => {
                        let fug = self.fluid().tp_fugacity(
                            temperature,
                            pressure,
                            &z_star,
                            Phase::Liquid,
                            false,
                        )?;
                        fug.ln_phi[is] + u.ln()
                    }
                    FlashPhase::Single => {
                        let fug = self.fluid().tp_fugacity(
                            temperature,
                            pressure,
                            &z_star,
                            Phase::MinimumGibbs,
                            false,
                        )?;
                        fug.ln_phi[is] + u.ln()
                    }
                };
                Ok((ln_f_is - ln_fugs, beta_sol, beta_f, fl, z_star))
            };

        let mut u_hi = feed[is];
        let (mut g_hi, _, _, _, _) = eval_eq_fluid(u_hi)?;
        if g_hi <= 0.0 {
            return Err(Error::NotConverged("solid not stable at beta_sol = 0"));
        }

        let mut u_lo = 0.5 * feed[is];
        let mut g_lo = eval_eq_fluid(u_lo)?.0;
        while g_lo >= 0.0 && u_lo > 1.0e-300 {
            u_lo *= 0.1;
            g_lo = eval_eq_fluid(u_lo)?.0;
        }
        if g_lo >= 0.0 {
            return Err(Error::NotConverged(
                "failed to bracket convex equilibrium solid fraction",
            ));
        }

        let mut seen_3ph: Vec<(f64, f64, f64)> = Vec::new();
        let mut tried_3ph_coarse = false;
        let mut tried_3ph_fine = false;
        let mut best_state: Option<(f64, f64, f64, f64, crate::flash::FlashResult, Vec<f64>)> =
            None;
        for iter in 0..70 {
            // Hybrid secant / geometric-or-arithmetic bisection preserving strict bracket [u_lo, u_hi].
            let mid_fallback = if u_hi / u_lo.max(1.0e-300) > 100.0 {
                (u_lo * u_hi).sqrt()
            } else {
                0.5 * (u_lo + u_hi)
            };
            let secant = if iter % 3 != 0 && (g_hi - g_lo).abs() > 1.0e-14 {
                u_lo - g_lo * (u_hi - u_lo) / (g_hi - g_lo)
            } else {
                mid_fallback
            };
            let margin = 0.05 * (u_hi - u_lo);
            let u_mid = if secant > u_lo + margin && secant < u_hi - margin {
                secant
            } else {
                mid_fallback
            };
            let (g_mid, bs_mid, bf_mid, fl_mid, z_star_mid) = eval_eq_fluid(u_mid)?;
            // As soon as the convex bracket enters a 2-phase fluid region near equilibrium,
            // polish with coupled 3-phase Newton + common-tangent certification instead of
            // burning dozens of outer `two_phase_tp_flash` iterations.
            if active_count >= 3 && fl_mid.phase == FlashPhase::TwoPhase {
                let trigger = (!tried_3ph_coarse && g_mid.abs() < 5.0e-2)
                    || (!tried_3ph_fine && g_mid.abs() < 1.0e-4);
                if trigger {
                    if g_mid.abs() < 1.0e-4 {
                        tried_3ph_fine = true;
                    } else {
                        tried_3ph_coarse = true;
                    }
                    if let Ok(cand) = self.solve_and_certify_three_phase_vls(
                        temperature,
                        pressure,
                        feed,
                        is,
                        ln_fugs,
                        bs_mid,
                        fl_mid.vapor_fraction,
                        &fl_mid.vapor,
                        &fl_mid.liquid,
                        &mut seen_3ph,
                    ) {
                        return Ok(cand);
                    }
                }
            }
            let keep = best_state.as_ref().is_none_or(|(bg, ..)| g_mid.abs() < *bg);
            if keep {
                best_state = Some((
                    g_mid.abs(),
                    u_mid,
                    bs_mid,
                    bf_mid,
                    fl_mid.clone(),
                    z_star_mid.clone(),
                ));
            }
            if g_mid.abs() < 1.0e-11 || (u_hi - u_lo) <= 8.0 * f64::EPSILON * u_hi.max(1.0e-300) {
                best_state = Some((g_mid.abs(), u_mid, bs_mid, bf_mid, fl_mid, z_star_mid));
                break;
            }
            if g_mid < 0.0 {
                u_lo = u_mid;
                g_lo = g_mid;
            } else {
                u_hi = u_mid;
                g_hi = g_mid;
            }
        }

        let (g_abs, u_star, beta_star, beta_f_star, fl_star, z_star) = best_state.ok_or(
            Error::NotConverged("convex VLS bracketing produced no state"),
        )?;

        if fl_star.phase == FlashPhase::TwoPhase {
            // Polish and certify 3-phase V+L+S (including common-tangent check & trial re-seeding).
            if let Ok(cand) = self.solve_and_certify_three_phase_vls(
                temperature,
                pressure,
                feed,
                is,
                ln_fugs,
                beta_star,
                fl_star.vapor_fraction,
                &fl_star.vapor,
                &fl_star.liquid,
                &mut seen_3ph,
            ) {
                return Ok(cand);
            }
            // If bracket closed cleanly without needing Newton, still certify common tangent.
            if g_abs < 1.0e-8 {
                let beta_v = fl_star.vapor_fraction * beta_f_star;
                let beta_l = fl_star.liquid_fraction * beta_f_star;
                if let Ok(cand) = self.package_certified_three_phase(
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
                ) {
                    return Ok(cand);
                }
            }
            return Err(Error::NotConverged(
                "3-phase VLS polish failed convergence or common-tangent certification",
            ));
        }

        // Single-phase fluid at u_star: polish locally inside [u_lo, u_hi] and reuse
        // the `two_phase_tp_flash` stability certificate.
        let v_init = fl_star
            .vapor_volume
            .or(fl_star.liquid_volume)
            .unwrap_or_else(|| {
                self.fluid()
                    .tp_volume(temperature, pressure, &z_star, Phase::MinimumGibbs, false)
                    .map(|r| r.value)
                    .unwrap_or(1.0e-4)
            });
        let phase = match concrete_vls_phase(fl_star.phase, temperature, pressure, v_init) {
            VlsPhase::Vapor => Phase::Vapor,
            _ => Phase::Liquid,
        };
        let cand = self.solve_two_phase_fluid_solid_in_u_bracket(
            temperature,
            pressure,
            feed,
            is,
            q_non_s,
            ln_fugs,
            phase,
            u_lo,
            u_hi,
            u_star,
        )?;
        let reflash = self
            .fluid()
            .two_phase_tp_flash(temperature, pressure, &cand.z_star)?;
        if reflash.phase == FlashPhase::TwoPhase {
            if active_count >= 3 {
                let mut seen_3ph = Vec::new();
                return self.solve_and_certify_three_phase_vls(
                    temperature,
                    pressure,
                    feed,
                    is,
                    ln_fugs,
                    cand.beta_sol,
                    reflash.vapor_fraction,
                    &reflash.vapor,
                    &reflash.liquid,
                    &mut seen_3ph,
                );
            }
            return Err(Error::NotConverged(
                "polished S+fluid candidate failed residual fluid stability check",
            ));
        }
        let v_min = reflash
            .vapor_volume
            .or(reflash.liquid_volume)
            .unwrap_or(cand.volume);
        if (v_min - cand.volume).abs() > 1.0e-5 * v_min.max(cand.volume).max(1.0e-12) {
            return Err(Error::NotConverged(
                "polished S+fluid candidate did not match minimum-Gibbs fluid root",
            ));
        }
        if active_count >= 3 {
            let d_single: Vec<f64> = (0..nc)
                .map(|i| {
                    if feed[i] > 0.0 && cand.z_star[i] > 0.0 {
                        cand.ln_phi[i] + cand.z_star[i].ln()
                    } else {
                        0.0
                    }
                })
                .collect();
            if let Err((w_trial, trial_phase, _)) = self.certify_common_tangent_stability(
                temperature,
                pressure,
                feed,
                &cand.z_star,
                &cand.z_star,
                &d_single,
                false,
            ) {
                let (y_s, x_s) = if trial_phase == Phase::Vapor {
                    (w_trial, cand.z_star.clone())
                } else {
                    (cand.z_star.clone(), w_trial)
                };
                let mut seen_3ph = Vec::new();
                return self.solve_and_certify_three_phase_vls(
                    temperature,
                    pressure,
                    feed,
                    is,
                    ln_fugs,
                    cand.beta_sol,
                    0.5,
                    &y_s,
                    &x_s,
                    &mut seen_3ph,
                );
            }
        }
        let resolved_phase = concrete_vls_phase(reflash.phase, temperature, pressure, v_min);
        let g = dimensionless_gibbs_from_ln_phi(
            cand.beta_f,
            cand.beta_sol,
            &cand.z_star,
            &cand.ln_phi,
            ln_fugs,
        );
        let mut z_sol = vec![0.0; nc];
        z_sol[is] = 1.0;
        Ok((
            g,
            vec![
                PhaseComposition {
                    phase: resolved_phase,
                    fraction: cand.beta_f,
                    composition: cand.z_star,
                },
                PhaseComposition {
                    phase: VlsPhase::Solid,
                    fraction: cand.beta_sol,
                    composition: z_sol,
                },
            ],
            cand.fugacity_residual,
        ))
    }

    /// Solve 3-phase V+L+S and certify the common tangent against competing fluid
    /// roots and compositions. If a destabilizing trial composition is found, re-seed
    /// Newton with the competing phase (up to 2 rounds) and only accept a candidate
    /// that passes full common-tangent certification.
    #[allow(clippy::too_many_arguments)]
    fn solve_and_certify_three_phase_vls(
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
        seen_roots: &mut Vec<(f64, f64, f64)>,
    ) -> Result<(f64, Vec<PhaseComposition>, f64)> {
        let mut queue: Vec<ThreePhaseSeed> =
            vec![(bs_init, bv_init, y_init.to_vec(), x_init.to_vec(), 0)];
        let mut best_certified: Option<VlsCandidate> = None;

        while let Some((bs, bv, y0, x0, depth)) = queue.pop() {
            let Ok((beta_v, beta_l, beta_s, y, x, _resid)) = self.solve_three_phase_vls(
                temperature,
                pressure,
                feed,
                is,
                ln_fugs,
                bs,
                bv,
                &y0,
                &x0,
            ) else {
                continue;
            };
            let root_sig = (beta_s, y[is], x[is]);
            if seen_roots.iter().any(|&(s, yi, xi)| {
                (s - root_sig.0).abs() < 1.0e-7
                    && (yi - root_sig.1).abs() < 1.0e-7
                    && (xi - root_sig.2).abs() < 1.0e-7
            }) {
                continue;
            }
            seen_roots.push(root_sig);
            match self.package_certified_three_phase_or_trial(
                temperature,
                pressure,
                feed,
                is,
                ln_fugs,
                beta_v,
                beta_l,
                beta_s,
                y.clone(),
                x.clone(),
            ) {
                Ok(cand) => {
                    let better = best_certified
                        .as_ref()
                        .is_none_or(|(best_g, ..)| cand.0 < *best_g);
                    if better {
                        best_certified = Some(cand);
                    }
                }
                Err(Some((w_trial, trial_phase))) if depth < 2 => {
                    // Re-seed replacing one fluid phase with the destabilizing trial phase.
                    if trial_phase == Phase::Vapor {
                        queue.push((beta_s, 0.5, w_trial.clone(), x.clone(), depth + 1));
                        queue.push((beta_s, 0.5, w_trial, y, depth + 1));
                    } else {
                        queue.push((beta_s, 0.5, y.clone(), w_trial.clone(), depth + 1));
                        queue.push((beta_s, 0.5, x, w_trial, depth + 1));
                    }
                }
                Err(_) => {}
            }
        }

        best_certified.ok_or(Error::NotConverged(
            "3-phase VLS candidate failed convergence or common-tangent stability certification",
        ))
    }

    #[allow(clippy::too_many_arguments)]
    fn package_certified_three_phase(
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
        self.package_certified_three_phase_or_trial(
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
        .map_err(|_| {
            Error::NotConverged(
                "3-phase VLS candidate failed fugacity closure or common-tangent stability",
            )
        })
    }

    #[allow(clippy::too_many_arguments)]
    fn package_certified_three_phase_or_trial(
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
    ) -> std::result::Result<VlsCandidate, Option<DestabilizingTrial>> {
        let nc = feed.len();
        if !(beta_v > 1.0e-12 && beta_l > 1.0e-12 && beta_s > 1.0e-12) {
            return Err(None);
        }
        let max_dx = y
            .iter()
            .zip(&x)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        let Ok(fv) = self
            .fluid()
            .tp_fugacity(temperature, pressure, &y, Phase::Vapor, false)
        else {
            return Err(None);
        };
        let Ok(fl) = self
            .fluid()
            .tp_fugacity(temperature, pressure, &x, Phase::Liquid, false)
        else {
            return Err(None);
        };
        if max_dx < 1.0e-7 && (fv.volume - fl.volume).abs() < 1.0e-6 * fl.volume.max(1.0e-12) {
            return Err(None);
        }
        let mut max_fug_resid = 0.0_f64;
        let mut d_common = vec![0.0; nc];
        for i in 0..nc {
            if feed[i] > 0.0 {
                let lnf_v = fv.ln_phi[i] + y[i].ln();
                let lnf_l = fl.ln_phi[i] + x[i].ln();
                max_fug_resid = max_fug_resid.max((lnf_v - lnf_l).abs());
                d_common[i] = 0.5 * (lnf_v + lnf_l);
            }
        }
        let lnf_l_s = fl.ln_phi[is] + x[is].ln();
        let lnf_v_s = fv.ln_phi[is] + y[is].ln();
        max_fug_resid = max_fug_resid
            .max((lnf_l_s - ln_fugs).abs())
            .max((lnf_v_s - ln_fugs).abs());
        if !max_fug_resid.is_finite() || max_fug_resid > 1.0e-8 {
            return Err(None);
        }

        // Certify the common tangent plane `d_common` against competing fluid roots
        // and compositions across the full active composition simplex.
        if let Err((w_trial, phase_trial, _tpd)) = self.certify_common_tangent_stability(
            temperature,
            pressure,
            feed,
            &y,
            &x,
            &d_common,
            true,
        ) {
            return Err(Some((w_trial, phase_trial)));
        }

        let mut gv = 0.0;
        let mut gl = 0.0;
        for i in 0..nc {
            if y[i] > 0.0 {
                gv += y[i] * (y[i].ln() + fv.ln_phi[i]);
            }
            if x[i] > 0.0 {
                gl += x[i] * (x[i].ln() + fl.ln_phi[i]);
            }
        }
        let g_3ph = beta_v * gv + beta_l * gl + beta_s * ln_fugs;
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

    /// Certify that no competing fluid root or composition has a negative tangent-plane
    /// distance `TPD(w, phase) = sum_i w_i * (ln w_i + ln phi_i(w, phase) - d_i) < -1e-7`
    /// against the candidate's common chemical potentials `d`.
    ///
    /// Returns `Ok(())` if stable, or `Err((w_best, phase_best, tpd_min))` with the most
    /// destabilizing feasible composition found.
    #[allow(clippy::too_many_arguments)]
    fn certify_common_tangent_stability(
        &self,
        temperature: f64,
        pressure: f64,
        feed: &[f64],
        y: &[f64],
        x: &[f64],
        d: &[f64],
        check_opposite_roots: bool,
    ) -> std::result::Result<(), (Vec<f64>, Phase, f64)> {
        const TPD_TOL: f64 = -1.0e-7;
        let nc = feed.len();
        let active: Vec<usize> = (0..nc).filter(|&i| feed[i] > 0.0).collect();
        let m = active.len();
        if m < 2 {
            return Ok(());
        }

        let mut best_neg: Option<(f64, Vec<f64>, Phase)> = None;
        let mut record = |tpd: f64, w: &[f64], ph: Phase| {
            if tpd.is_finite() && tpd < TPD_TOL && best_neg.as_ref().is_none_or(|(b, ..)| tpd < *b)
            {
                best_neg = Some((tpd, w.to_vec(), ph));
            }
        };

        let eval_tpd = |w: &[f64], ph: Phase| -> Option<(f64, Vec<f64>)> {
            let fug = self
                .fluid()
                .tp_fugacity(temperature, pressure, w, ph, false)
                .ok()?;
            let mut tpd = 0.0;
            for &i in &active {
                if w[i] > 0.0 {
                    tpd += w[i] * (w[i].ln() + fug.ln_phi[i] - d[i]);
                }
            }
            Some((tpd, fug.ln_phi))
        };

        // 1. Check returned phase compositions on the opposite fluid root.
        if check_opposite_roots {
            if let Some((tpd, _)) = eval_tpd(y, Phase::Liquid) {
                record(tpd, y, Phase::Liquid);
            }
            if let Some((tpd, _)) = eval_tpd(x, Phase::Vapor) {
                record(tpd, x, Phase::Vapor);
            }
        }

        // 2. Build multi-start `(seed, trial_phase)` pairs covering all active simplex
        // vertices (both roots), midpoint (both roots), and Wilson-K vapor/liquid seeds.
        let mut trials: Vec<(Vec<f64>, Phase)> = Vec::new();
        let eps_v = 1.0e-6;
        for &k in &active {
            let mut w = vec![0.0; nc];
            for &i in &active {
                w[i] = if i == k {
                    1.0 - eps_v * (m - 1) as f64
                } else {
                    eps_v
                };
            }
            trials.push((w.clone(), Phase::Vapor));
            trials.push((w, Phase::Liquid));
        }
        if m >= 3 && check_opposite_roots {
            let mut mid = vec![0.0; nc];
            for &i in &active {
                mid[i] = 0.5 * (y[i] + x[i]);
            }
            trials.push((mid.clone(), Phase::Vapor));
            trials.push((mid, Phase::Liquid));
        }
        let mut wilson_k = vec![1.0; nc];
        for &i in &active {
            let (tc, pc, acf) = self.fluid().component_critical(i);
            let k = (pc / pressure) * (5.373 * (1.0 + acf) * (1.0 - tc / temperature)).exp();
            wilson_k[i] = if k.is_finite() {
                k.clamp(1.0e-30, 1.0e30)
            } else {
                1.0
            };
        }
        let refs: &[(&[f64], bool)] = if check_opposite_roots {
            &[(y, true), (x, false), (x, true), (y, false)]
        } else {
            &[(y, true), (y, false)]
        };
        for &(base, is_vap) in refs {
            let mut w = vec![0.0; nc];
            let mut s = 0.0;
            for &i in &active {
                let val = if is_vap {
                    base[i] * wilson_k[i]
                } else {
                    base[i] / wilson_k[i]
                };
                w[i] = val;
                s += val;
            }
            if s.is_finite() && s > 0.0 {
                for &i in &active {
                    w[i] /= s;
                }
                trials.push((w, if is_vap { Phase::Vapor } else { Phase::Liquid }));
            }
        }

        // 3. Run Michelsen stationary-point successive substitution directly against
        // the common tangent `d`, exiting early once a trial falls into an existing
        // equilibrium phase's basin with non-negative TPD.
        let mut w_next = vec![0.0; nc];
        for (mut w, trial_phase) in trials {
            for iter in 0..20 {
                let Some((tpd, ln_phi)) = eval_tpd(&w, trial_phase) else {
                    break;
                };
                record(tpd, &w, trial_phase);
                let mut sum_w = 0.0;
                for &i in &active {
                    let expo = (d[i] - ln_phi[i]).clamp(-500.0, 500.0);
                    let wi = expo.exp();
                    w_next[i] = wi;
                    sum_w += wi;
                }
                if !sum_w.is_finite() || sum_w <= 0.0 {
                    break;
                }
                let inv_s = 1.0 / sum_w;
                let mut step_diff = 0.0_f64;
                let mut dist_y = 0.0_f64;
                let mut dist_x = 0.0_f64;
                for &i in &active {
                    let wn = w_next[i] * inv_s;
                    step_diff = step_diff.max((wn - w[i]).abs());
                    dist_y = dist_y.max((wn - y[i]).abs());
                    dist_x = dist_x.max((wn - x[i]).abs());
                    w[i] = wn;
                }
                let in_trivial_basin = tpd >= TPD_TOL && (dist_y < 5.0e-4 || dist_x < 5.0e-4);
                let converged = (step_diff < 1.0e-6 && tpd >= TPD_TOL)
                    || (step_diff < 1.0e-8)
                    || (iter >= 2 && in_trivial_basin);
                if converged {
                    if let Some((tpd_f, _)) = eval_tpd(&w, trial_phase) {
                        record(tpd_f, &w, trial_phase);
                    }
                    break;
                }
            }
        }

        if let Some((tpd_min, w_best, phase_best)) = best_neg {
            Err((w_best, phase_best, tpd_min))
        } else {
            Ok(())
        }
    }

    /// Solve `ln(phi_fluid[is](Z*(u))) + ln(u) - ln_fugs = 0` directly in the
    /// well-scaled residual-fluid composition `u = Z*[is] in (0, z[is]]`.
    #[allow(clippy::too_many_arguments)]
    fn solve_two_phase_fluid_solid(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        is: usize,
        q_non_s: f64,
        ln_fugs: f64,
        phase: Phase,
    ) -> Result<FluidSolidCandidate> {
        let u_hi = z[is];
        let u_lo = (0.5 * z[is]).max(1.0e-300);
        self.solve_two_phase_fluid_solid_in_u_bracket(
            t,
            p,
            z,
            is,
            q_non_s,
            ln_fugs,
            phase,
            u_lo,
            u_hi,
            0.5 * (u_lo + u_hi),
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn solve_two_phase_fluid_solid_in_u_bracket(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        is: usize,
        q_non_s: f64,
        ln_fugs: f64,
        phase: Phase,
        u_lo_init: f64,
        u_hi_init: f64,
        u_init: f64,
    ) -> Result<FluidSolidCandidate> {
        let nc = z.len();
        let inv_q = 1.0 / q_non_s;
        let eval = |u: f64| -> Result<FluidSolidEval> {
            let (beta_sol, beta_f, z_star) = residual_fluid_from_u(z, is, q_non_s, u)?;
            let fug = self.fluid().tp_fugacity(t, p, &z_star, phase, true)?;
            let f = fug.ln_phi[is] + u.ln() - ln_fugs;
            let dn = fug.dln_phi_dn.as_ref().unwrap();
            let mut df = 1.0 / u;
            for j in 0..nc {
                let dzj = if j == is { 1.0 } else { -z[j] * inv_q };
                df += dn[is * nc + j] * dzj;
            }
            Ok(FluidSolidEval {
                f,
                df,
                beta_sol,
                beta_f,
                z_star,
                volume: fug.volume,
                ln_phi: fug.ln_phi,
            })
        };

        let mut hi = u_hi_init.min(z[is]);
        let f_hi = eval(hi)?.f;
        if f_hi <= 0.0 {
            return Err(Error::NotConverged(
                "solid not stable against this fluid phase",
            ));
        }

        // Maintain strict bracket [lo, hi] with f(lo) < 0 < f(hi).
        let mut lo = u_lo_init.min(0.5 * hi).max(1.0e-300);
        let mut f_lo = eval(lo)?.f;
        while f_lo >= 0.0 && lo > 1.0e-300 {
            lo *= 1.0e-2;
            f_lo = eval(lo)?.f;
        }
        if f_lo >= 0.0 {
            return Err(Error::NotConverged(
                "failed to bracket residual-fluid solid composition",
            ));
        }

        let mut u = if u_init > lo && u_init < hi {
            u_init
        } else if hi / lo > 100.0 {
            (lo * hi).sqrt()
        } else {
            0.5 * (lo + hi)
        };
        for _ in 0..80 {
            let FluidSolidEval {
                f,
                df,
                beta_sol,
                beta_f,
                z_star,
                volume,
                ln_phi,
            } = eval(u)?;
            if f.abs() < 1.0e-11 {
                return Ok(FluidSolidCandidate {
                    u,
                    beta_sol,
                    beta_f,
                    z_star,
                    fugacity_residual: f.abs(),
                    volume,
                    ln_phi,
                });
            }
            if f < 0.0 {
                lo = u;
            } else {
                hi = u;
            }
            if (hi - lo) <= 4.0 * f64::EPSILON * hi.max(1.0e-300) {
                // Only accept bracket collapse when actual fugacity residual is certified.
                if f.abs() < 1.0e-10 {
                    return Ok(FluidSolidCandidate {
                        u,
                        beta_sol,
                        beta_f,
                        z_star,
                        fugacity_residual: f.abs(),
                        volume,
                        ln_phi,
                    });
                }
                return Err(Error::NotConverged(
                    "fluid-solid bracket collapsed without closing fugacity residual",
                ));
            }
            let mid = if hi / lo > 100.0 {
                (lo * hi).sqrt()
            } else {
                0.5 * (lo + hi)
            };
            let cand = if df.is_finite() && df.abs() > 1.0e-15 {
                u - f / df
            } else {
                mid
            };
            u = if cand > lo && cand < hi { cand } else { mid };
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

type VlsCandidate = (f64, Vec<PhaseComposition>, f64);
type ThreePhaseSeed = (f64, f64, Vec<f64>, Vec<f64>, usize);
type DestabilizingTrial = (Vec<f64>, Phase);

struct FluidSolidEval {
    f: f64,
    df: f64,
    beta_sol: f64,
    beta_f: f64,
    z_star: Vec<f64>,
    volume: f64,
    ln_phi: Vec<f64>,
}

struct FluidSolidCandidate {
    u: f64,
    beta_sol: f64,
    beta_f: f64,
    z_star: Vec<f64>,
    fugacity_residual: f64,
    volume: f64,
    ln_phi: Vec<f64>,
}

/// Map the well-scaled residual-fluid solid-component mole fraction `u = z*[is]`
/// in `(0, feed[is]]` directly to `(beta_sol, beta_f, z_star)` without subtracting
/// `beta_sol` from `1.0` or `feed[is]`.
fn residual_fluid_from_u(
    feed: &[f64],
    is: usize,
    q_non_s: f64,
    u: f64,
) -> Result<(f64, f64, Vec<f64>)> {
    if !u.is_finite() || u <= 0.0 || u >= 1.0 {
        return Err(Error::InvalidInput(
            "residual-fluid solid mole fraction must lie in (0, 1)",
        ));
    }
    if (u - feed[is]).abs() == 0.0 {
        return Ok((0.0, 1.0, feed.to_vec()));
    }
    let one_minus_u = 1.0 - u;
    let beta_f = q_non_s / one_minus_u;
    if !beta_f.is_finite() || beta_f <= 0.0 || beta_f > 1.0 + 1.0e-12 {
        return Err(Error::InvalidInput(
            "residual fluid fraction out of physical range",
        ));
    }
    let beta_f_clamped = beta_f.min(1.0);
    let beta_sol = (1.0 - beta_f_clamped).max(0.0);
    let scale = one_minus_u / q_non_s;
    let mut z_star = Vec::with_capacity(feed.len());
    for (j, &zj) in feed.iter().enumerate() {
        if j == is {
            z_star.push(u);
        } else {
            z_star.push(zj * scale);
        }
    }
    Ok((beta_sol, beta_f_clamped, z_star))
}

fn concrete_vls_phase(flash_phase: FlashPhase, t: f64, p: f64, volume: f64) -> VlsPhase {
    match flash_phase {
        FlashPhase::Vapor => VlsPhase::Vapor,
        FlashPhase::Liquid => VlsPhase::Liquid,
        FlashPhase::Single | FlashPhase::TwoPhase => {
            if p * volume / (R * t) > 0.5 {
                VlsPhase::Vapor
            } else {
                VlsPhase::Liquid
            }
        }
    }
}

fn dimensionless_gibbs_from_ln_phi(
    beta_f: f64,
    beta_sol: f64,
    z_star: &[f64],
    ln_phi: &[f64],
    ln_fugs: f64,
) -> f64 {
    let mut g_fluid = 0.0;
    for (&xi, &lp) in z_star.iter().zip(ln_phi) {
        if xi > 0.0 {
            g_fluid += xi * (xi.ln() + lp);
        }
    }
    beta_f * g_fluid + beta_sol * ln_fugs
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
