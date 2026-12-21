//! Residual and total TP ideal-mixture rule over pure NIST multiparameter models.
//!
//! Ported from `src/multiparameter_idealmix.f90` and `multiparameter_base.f90`.
//! Copyright thermotools and Contributors. Apache-2.0.

use crate::error::positive;
use crate::helmholtz::HelmholtzDerivatives;
use crate::ideal_eos::LOG_CUTOFF;
use crate::multiparameter::MeosReferenceState;
use crate::{Error, Multiparameter, Phase, R, Result};

/// Mixture assembled from the NIST pure-fluid multiparameter fits supported by
/// ThermoPack's `NIST_MEOS` allocator.
#[derive(Debug, Clone)]
pub struct MultiparameterIdealMixture {
    components: Vec<Multiparameter>,
}

/// Residual TP properties for one homogeneous ideal-mixture-rule state.
///
/// Composition coefficients are linear coefficients in `sum(x_i q_i)`;
/// they are not constrained mole-number derivatives. The source's fugacity
/// composition derivative matrix is identically zero for this mixing rule.
#[derive(Debug, Clone)]
pub struct MultiparameterIdealMixtureState {
    pub pressure: f64,
    pub temperature: f64,
    pub mole_fractions: Vec<f64>,
    pub component_volumes: Vec<f64>,
    pub component_compressibility_factors: Vec<f64>,
    pub compressibility_factor: f64,
    pub compressibility_factor_dt: f64,
    pub compressibility_factor_dp: f64,
    pub compressibility_factor_composition_coefficients: Vec<f64>,
    pub residual_enthalpy: f64,
    pub residual_enthalpy_dt: f64,
    pub residual_enthalpy_dp: f64,
    pub residual_enthalpy_composition_coefficients: Vec<f64>,
    pub residual_entropy: f64,
    pub residual_entropy_dt: f64,
    pub residual_entropy_dp: f64,
    pub residual_entropy_composition_coefficients: Vec<f64>,
    pub residual_gibbs_energy: f64,
    pub residual_gibbs_energy_dt: f64,
    pub residual_gibbs_energy_dp: f64,
    /// Source-compatible, buggy `calc_multiparameter_idealmix_Gres` dG/dP:
    /// this routine returns the weighted residual Gibbs sum.
    pub baseline_gibbs_dp: f64,
    pub residual_gibbs_composition_coefficients: Vec<f64>,
    pub ln_fugacity_coefficients: Vec<f64>,
    /// `exp(ln_fugacity_coefficients)` when every value is representable.
    pub fugacity_coefficients: Option<Vec<f64>>,
    pub ln_fugacity_coefficients_dt: Vec<f64>,
    pub ln_fugacity_coefficients_dp: Vec<f64>,
    pub ln_fugacity_coefficients_composition_derivatives: Vec<Vec<f64>>,
}

/// Total TP thermodynamic state for one homogeneous ideal-mixture-rule state
/// over pure NIST multiparameter models at arbitrary positive mole numbers `n`.
///
/// Extensive quantities (`volume`, `enthalpy`, `entropy`, `gibbs_energy`,
/// `internal_energy`, `helmholtz_energy`, `heat_capacity_p`, `heat_capacity_v`)
/// scale linearly with `total_moles` (`sum(n_i)`), and their `*_dn` vectors are
/// exact unconstrained partial-molar derivatives `(dQ / dn_i)_{T,P,n_{j!=i}}`.
/// Intensive quantities (`compressibility_factor`, `ln_fugacity_coefficients`)
/// are homogeneous of degree 0 in `n`, with `compressibility_factor_dn[i] = (Z_i - Z) / total_moles`
/// and `ln_fugacity_coefficients_dn[i][j] = 0`.
#[derive(Debug, Clone)]
pub struct MultiparameterIdealMixtureTotalState {
    pub temperature: f64,
    pub pressure: f64,
    pub phase_found: Phase,
    pub total_moles: f64,
    pub moles: Vec<f64>,
    pub mole_fractions: Vec<f64>,
    pub component_volumes: Vec<f64>,
    pub component_compressibility_factors: Vec<f64>,
    /// Extensive mixture volume `V = sum(n_i v_i)` `[m^3]`.
    pub volume: f64,
    pub volume_dt: f64,
    pub volume_dp: f64,
    /// Partial molar volumes `dV / dn_i = v_i` `[m^3/mol]`.
    pub volume_dn: Vec<f64>,
    /// Compressibility factor `Z = P V / (N R T)` `[-]`.
    pub compressibility_factor: f64,
    pub compressibility_factor_dt: f64,
    pub compressibility_factor_dp: f64,
    /// Unconstrained mole derivative `dZ / dn_i = (Z_i - Z) / N` `[1/mol]`.
    pub compressibility_factor_dn: Vec<f64>,
    /// Extensive total enthalpy `H = sum(n_i h_i)` `[J]`.
    pub enthalpy: f64,
    pub enthalpy_dt: f64,
    pub enthalpy_dp: f64,
    /// Partial molar enthalpies `dH / dn_i = h_i` `[J/mol]`.
    pub enthalpy_dn: Vec<f64>,
    /// Extensive residual enthalpy `H^res = sum(n_i h_i^res)` `[J]`.
    pub residual_enthalpy: f64,
    pub residual_enthalpy_dt: f64,
    pub residual_enthalpy_dp: f64,
    pub residual_enthalpy_dn: Vec<f64>,
    /// Extensive total entropy `S = sum(n_i s_i) - R sum(n_i ln(x_i))` `[J/K]`.
    pub entropy: f64,
    pub entropy_dt: f64,
    pub entropy_dp: f64,
    /// Partial molar entropies `dS / dn_i = s_i - R ln(max(x_i, 1e-100))` `[J/(mol K)]`.
    pub entropy_dn: Vec<f64>,
    /// Extensive residual entropy `S^res = sum(n_i s_i^res)` `[J/K]`.
    pub residual_entropy: f64,
    pub residual_entropy_dt: f64,
    pub residual_entropy_dp: f64,
    pub residual_entropy_dn: Vec<f64>,
    /// Extensive total Gibbs energy `G = H - T S` `[J]`.
    pub gibbs_energy: f64,
    pub gibbs_energy_dt: f64,
    pub gibbs_energy_dp: f64,
    /// Chemical potentials `mu_i = dG / dn_i = g_i + R T ln(max(x_i, 1e-100))` `[J/mol]`.
    pub chemical_potentials: Vec<f64>,
    /// Extensive residual Gibbs energy `G^res = sum(n_i g_i^res)` `[J]`.
    pub residual_gibbs_energy: f64,
    pub residual_gibbs_energy_dt: f64,
    pub residual_gibbs_energy_dp: f64,
    pub residual_gibbs_energy_dn: Vec<f64>,
    /// Extensive total internal energy `U = H - P V` `[J]`.
    pub internal_energy: f64,
    /// Extensive total Helmholtz energy `A = G - P V` `[J]`.
    pub helmholtz_energy: f64,
    /// Extensive isobaric heat capacity `Cp = (dH/dT)_{P,n}` `[J/K]`.
    pub heat_capacity_p: f64,
    /// Extensive isochoric heat capacity `Cv = Cp + T (dV/dT)_P^2 / (dV/dP)_T` `[J/K]`.
    pub heat_capacity_v: f64,
    /// Single-phase physical speed of sound `[m/s]`, when `Cp > 0`, `Cv > 0`, and `dV/dP < 0`.
    pub speed_of_sound: Option<f64>,
    /// Natural log of pure-component fugacity coefficients `ln(phi_i)` `[-]`.
    pub ln_fugacity_coefficients: Vec<f64>,
    pub ln_fugacity_coefficients_dt: Vec<f64>,
    pub ln_fugacity_coefficients_dp: Vec<f64>,
    /// Unconstrained mole derivatives `d(ln phi_i) / dn_j = 0` (row-major `nc * nc`).
    pub ln_fugacity_coefficients_dn: Vec<f64>,
    /// Unconstrained chemical-potential mole derivatives `d(mu_i) / dn_j` `[J/mol^2]`
    /// (row-major `nc * nc`, using `LOG_CUTOFF` for `n_i == 0`).
    pub chemical_potentials_dn: Vec<f64>,
}

#[derive(Debug, Clone, Copy)]
struct ComponentState {
    volume: f64,
    z: f64,
    z_t: f64,
    z_p: f64,
    h: f64,
    h_t: f64,
    h_p: f64,
    s: f64,
    s_t: f64,
    s_p: f64,
    g: f64,
    g_t: f64,
    g_p: f64,
    lnphi: f64,
    lnphi_t: f64,
    lnphi_p: f64,
}

impl MultiparameterIdealMixture {
    /// Construct from the exact NIST components supported by the source
    /// allocator: `C3`, `R134A`, `N-H2`, `O-H2`, and `P-H2`.
    pub fn new(components: &[&str]) -> Result<Self> {
        if components.is_empty() {
            return Err(Error::InvalidInput(
                "mixture requires at least one component",
            ));
        }
        let mut models = Vec::with_capacity(components.len());
        for name in components {
            let model = Multiparameter::new(name)?;
            if !matches!(
                model.record().ident,
                "C3" | "R134A" | "N-H2" | "O-H2" | "P-H2"
            ) {
                return Err(Error::Unsupported(
                    "NIST ideal mixture supports C3, R134A, N-H2, O-H2, and P-H2",
                ));
            }
            models.push(model);
        }
        Ok(Self { components: models })
    }

    /// Construct from the exact NIST components supported by the source
    /// allocator: `C3`, `R134A`, `N-H2`, `O-H2`, and `P-H2`, and apply a
    /// multiparameter enthalpy/entropy reference state to every constituent.
    pub fn with_reference_state(
        components: &[&str],
        ref_state: MeosReferenceState,
    ) -> Result<Self> {
        let mut mix = Self::new(components)?;
        mix.set_reference_state(ref_state)?;
        Ok(mix)
    }

    /// Apply a multiparameter reference state atomically to every constituent.
    pub fn set_reference_state(&mut self, ref_state: MeosReferenceState) -> Result<()> {
        let mut updated = self.components.clone();
        for comp in &mut updated {
            comp.set_reference_state(ref_state)?;
        }
        self.components = updated;
        Ok(())
    }

    /// Active reference state (from the first constituent; uniform across the mixture
    /// when configured via `with_reference_state` / `set_reference_state`).
    pub fn reference_state(&self) -> MeosReferenceState {
        self.components[0].reference_state()
    }

    pub fn component_count(&self) -> usize {
        self.components.len()
    }

    /// Pure NIST multiparameter constituent models.
    pub fn components(&self) -> &[Multiparameter] {
        &self.components
    }

    /// Mixture molar mass `[kg/mol]` for the supplied mole fractions (or mole numbers, normalized).
    pub fn molar_mass(&self, moles: &[f64]) -> Result<f64> {
        if moles.len() != self.components.len() || moles.iter().any(|x| !x.is_finite() || *x < 0.) {
            return Err(Error::InvalidInput(
                "finite nonnegative mole amounts matching components required",
            ));
        }
        let total: f64 = moles.iter().sum();
        positive(total, "total moles")?;
        Ok(self
            .components
            .iter()
            .zip(moles)
            .map(|(c, &n)| (n / total) * c.molar_mass())
            .sum())
    }

    /// Evaluate the residual TP ideal-mixture rule on a stable homogeneous
    /// liquid or vapor branch. Every constituent is evaluated at common T/P,
    /// including constituents with zero mole fraction, as in the source.
    pub fn residual_tp(
        &self,
        temperature: f64,
        pressure: f64,
        mole_fractions: &[f64],
        phase: Phase,
    ) -> Result<MultiparameterIdealMixtureState> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        if phase == Phase::MinimumGibbs {
            return Err(Error::InvalidInput(
                "ideal mixture requires liquid or vapor phase",
            ));
        }
        if mole_fractions.len() != self.components.len() {
            return Err(Error::InvalidInput(
                "mole-fraction length does not match components",
            ));
        }
        if mole_fractions.iter().any(|x| !x.is_finite() || *x < 0.) {
            return Err(Error::InvalidInput(
                "mole fractions must be finite and nonnegative",
            ));
        }
        let total: f64 = mole_fractions.iter().sum();
        if !total.is_finite() || (total - 1.).abs() > 1e-12 {
            return Err(Error::InvalidInput("mole fractions must sum to one"));
        }

        let mut states = Vec::with_capacity(self.components.len());
        for model in &self.components {
            let prep = model.prepare(temperature)?;
            let volume = prep.volume(pressure, phase)?;
            let residual = prep.residual_jet(volume)?;
            let pressure_value = R * temperature / volume * (1. + residual.d_delta);
            // The original MEOS routine forms PT from the supplied pressure,
            // rather than the EOS pressure reconstructed from the root.
            let pressure_t = pressure / temperature - R * residual.d_deltatau / volume;
            let pressure_v = -R * temperature / (volume * volume)
                * (1. + 2. * residual.d_delta + residual.d_deltadelta);
            let z = pressure * volume / (R * temperature);
            let closure_tolerance =
                2e-8 * pressure + 512. * f64::EPSILON * R * temperature / volume;
            if !volume.is_finite()
                || volume <= 0.
                || !pressure_v.is_finite()
                || pressure_v >= 0.
                || !pressure_value.is_finite()
                || (pressure_value - pressure).abs() > closure_tolerance
            {
                return Err(Error::NotConverged(
                    "multiparameter ideal-mixture component root is not stable and pressure-closing",
                ));
            }
            let v_t = -pressure_t / pressure_v;
            let v_p = 1. / pressure_v;
            // Match source's input-pressure derivative form for Z.
            let z_t = z * (v_t / volume - 1. / temperature);
            let z_p = z * (1. / pressure + v_p / volume);
            let h = R * temperature * residual.d_tau + pressure * volume - R * temperature;
            let h_t = temperature * v_t * pressure_t - R * (residual.d_tautau + 1.);
            let h_p = volume - temperature * v_t;
            let s = R
                * (residual.d_tau - residual.alpha + (pressure * volume / (R * temperature)).ln());
            let s_t = h_t / temperature;
            let s_p = -v_t + R / pressure;
            let g = R * temperature * (residual.alpha + z - 1. - z.ln());
            let g_t = -s;
            let g_p = volume - R * temperature / pressure;
            let lnphi = residual.alpha + residual.d_delta - z.ln();
            let lnphi_t = -h / (R * temperature * temperature);
            let lnphi_p = volume / (R * temperature) - 1. / pressure;
            let values = [
                z, z_t, z_p, h, h_t, h_p, s, s_t, s_p, g, g_t, g_p, lnphi, lnphi_t, lnphi_p,
            ];
            if values.iter().any(|v| !v.is_finite()) {
                return Err(Error::InvalidInput("non-finite ideal-mixture property"));
            }
            states.push(ComponentState {
                volume,
                z,
                z_t,
                z_p,
                h,
                h_t,
                h_p,
                s,
                s_t,
                s_p,
                g,
                g_t,
                g_p,
                lnphi,
                lnphi_t,
                lnphi_p,
            });
        }

        let weighted = |f: fn(&ComponentState) -> f64| -> f64 {
            states
                .iter()
                .zip(mole_fractions)
                .map(|(s, x)| x * f(s))
                .sum()
        };
        let component_volumes = states.iter().map(|s| s.volume).collect();
        let component_z: Vec<_> = states.iter().map(|s| s.z).collect();
        let lnphi: Vec<_> = states.iter().map(|s| s.lnphi).collect();
        let fugacity_coefficients = lnphi.iter().map(|v| v.exp()).collect::<Vec<_>>();
        let fugacity_coefficients = fugacity_coefficients
            .iter()
            .all(|v| v.is_finite())
            .then_some(fugacity_coefficients);
        let n = states.len();
        let output = MultiparameterIdealMixtureState {
            pressure,
            temperature,
            mole_fractions: mole_fractions.to_vec(),
            component_volumes,
            component_compressibility_factors: component_z.clone(),
            compressibility_factor: weighted(|s| s.z),
            compressibility_factor_dt: weighted(|s| s.z_t),
            compressibility_factor_dp: weighted(|s| s.z_p),
            compressibility_factor_composition_coefficients: component_z,
            residual_enthalpy: weighted(|s| s.h),
            residual_enthalpy_dt: weighted(|s| s.h_t),
            residual_enthalpy_dp: weighted(|s| s.h_p),
            residual_enthalpy_composition_coefficients: states.iter().map(|s| s.h).collect(),
            residual_entropy: weighted(|s| s.s),
            residual_entropy_dt: weighted(|s| s.s_t),
            residual_entropy_dp: weighted(|s| s.s_p),
            residual_entropy_composition_coefficients: states.iter().map(|s| s.s).collect(),
            residual_gibbs_energy: weighted(|s| s.g),
            residual_gibbs_energy_dt: weighted(|s| s.g_t),
            residual_gibbs_energy_dp: weighted(|s| s.g_p),
            baseline_gibbs_dp: weighted(|s| s.g),
            residual_gibbs_composition_coefficients: states.iter().map(|s| s.g).collect(),
            ln_fugacity_coefficients: lnphi,
            fugacity_coefficients,
            ln_fugacity_coefficients_dt: states.iter().map(|s| s.lnphi_t).collect(),
            ln_fugacity_coefficients_dp: states.iter().map(|s| s.lnphi_p).collect(),
            ln_fugacity_coefficients_composition_derivatives: vec![vec![0.; n]; n],
        };
        let scalars = [
            output.compressibility_factor,
            output.compressibility_factor_dt,
            output.compressibility_factor_dp,
            output.residual_enthalpy,
            output.residual_enthalpy_dt,
            output.residual_enthalpy_dp,
            output.residual_entropy,
            output.residual_entropy_dt,
            output.residual_entropy_dp,
            output.residual_gibbs_energy,
            output.residual_gibbs_energy_dt,
            output.residual_gibbs_energy_dp,
            output.baseline_gibbs_dp,
        ];
        let vectors_are_finite = output
            .component_volumes
            .iter()
            .chain(&output.component_compressibility_factors)
            .chain(&output.compressibility_factor_composition_coefficients)
            .chain(&output.residual_enthalpy_composition_coefficients)
            .chain(&output.residual_entropy_composition_coefficients)
            .chain(&output.residual_gibbs_composition_coefficients)
            .chain(&output.ln_fugacity_coefficients)
            .chain(&output.ln_fugacity_coefficients_dt)
            .chain(&output.ln_fugacity_coefficients_dp)
            .all(|v| v.is_finite());
        if scalars.iter().any(|v| !v.is_finite()) || !vectors_are_finite {
            return Err(Error::InvalidInput(
                "non-finite weighted ideal-mixture property",
            ));
        }
        Ok(output)
    }

    /// Evaluate the total TP ideal-mixture state (ideal + residual + ideal mixing
    /// entropy) with full unconstrained mole-number derivatives at arbitrary
    /// positive mole numbers `moles`.
    ///
    /// Supports `Phase::Liquid`, `Phase::Vapor`, and `Phase::MinimumGibbs`
    /// (which compares the residual Gibbs energies of the two branches).
    pub fn total_tp(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        phase: Phase,
    ) -> Result<MultiparameterIdealMixtureTotalState> {
        let total_moles = self.validate_moles(temperature, pressure, moles)?;
        let (decision, points) =
            self.select_component_points(temperature, pressure, moles, total_moles, phase)?;
        self.total_tp_phase(
            temperature,
            pressure,
            moles,
            total_moles,
            decision.phase,
            points.as_deref(),
        )
    }
}

/// Canonical minimum-Gibbs phase decision shared across `total_tp` and all
/// selective `ThermoModel` facade routes (`volume_tp_value`, `zfac`,
/// `specific_volume`, `thermo`, `enthalpy`, `entropy`, `gibbs`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct MinGibbsDecision {
    /// Physical phase branch selected (`Phase::Liquid` or `Phase::Vapor`).
    phase: Phase,
    /// True when liquid and vapor collapse to the same single root (`v_liq ≈ v_vap`).
    single_root: bool,
}

/// Shared dimensionless Gibbs comparison and tie rule:
/// - `g = sum_i (n_i / N) * ln_phi_i` is the exact dimensionless residual Gibbs energy
///   `G^res / (N R T)` (reference-state invariant and free of `H - T*S` cancellation).
/// - If both branches collapse to the same molar volume (`|v_l - v_v| <= 1e-12 * max`),
///   reports `single_root = true` (`PhaseFlag::Single`).
/// - Otherwise selects `Phase::Liquid` when `g_liq <= g_vap` and `Phase::Vapor` when
///   `g_vap < g_liq`, ensuring every direct and selective route chooses the exact same
///   branch even at a near-coexistence discontinuity.
#[inline]
fn choose_min_gibbs_decision(g_liq: f64, g_vap: f64, v_liq: f64, v_vap: f64) -> MinGibbsDecision {
    let single_root = (v_liq - v_vap).abs() <= 1e-12 * v_liq.max(v_vap);
    if single_root {
        MinGibbsDecision {
            phase: Phase::Vapor,
            single_root: true,
        }
    } else if g_liq <= g_vap {
        MinGibbsDecision {
            phase: Phase::Liquid,
            single_root: false,
        }
    } else {
        MinGibbsDecision {
            phase: Phase::Vapor,
            single_root: false,
        }
    }
}

#[derive(Clone, Copy)]
struct ComponentResidualPoint {
    rgas: f64,
    volume: f64,
    z: f64,
    p_t: f64,
    p_v: f64,
    res: crate::multiparameter::HelmholtzJet,
}

impl ComponentResidualPoint {
    fn g_res(&self, t: f64) -> f64 {
        self.rgas * t * (self.res.alpha + self.z - 1.0 - self.z.ln())
    }
    fn v_t(&self) -> f64 {
        -self.p_t / self.p_v
    }
    fn v_p(&self) -> f64 {
        1.0 / self.p_v
    }
    fn z_t(&self, t: f64) -> f64 {
        self.z * (self.v_t() / self.volume - 1.0 / t)
    }
    fn z_p(&self, p: f64) -> f64 {
        self.z * (1.0 / p + self.v_p() / self.volume)
    }
    fn h_res(&self, t: f64, p: f64) -> f64 {
        self.rgas * t * self.res.d_tau + p * self.volume - self.rgas * t
    }
    fn h_res_t(&self, t: f64) -> f64 {
        t * self.v_t() * self.p_t - self.rgas * (self.res.d_tautau + 1.0)
    }
    fn h_res_p(&self, t: f64) -> f64 {
        self.volume - t * self.v_t()
    }
    fn s_res(&self) -> f64 {
        self.rgas * (self.res.d_tau - self.res.alpha + self.z.ln())
    }
    fn s_res_t(&self, t: f64) -> f64 {
        self.h_res_t(t) / t
    }
    fn s_res_p(&self, p: f64) -> f64 {
        -self.v_t() + self.rgas / p
    }
    fn ln_phi(&self) -> f64 {
        self.res.alpha + self.res.d_delta - self.z.ln()
    }
}

type PreparedComponent<'a> = (
    ComponentResidualPoint,
    crate::multiparameter::PreparedMultiparameter<'a>,
);

fn eval_component_residual(
    model: &Multiparameter,
    temperature: f64,
    pressure: f64,
    phase: Phase,
) -> Result<PreparedComponent<'_>> {
    let rgas = model.gas_constant();
    let prep = model.prepare(temperature)?;
    let volume = prep.volume(pressure, phase)?;
    let res = prep.residual_jet(volume)?;
    let p_val = rgas * temperature / volume * (1.0 + res.d_delta);
    let p_t = pressure / temperature - rgas * res.d_deltatau / volume;
    let p_v =
        -rgas * temperature / (volume * volume) * (1.0 + 2.0 * res.d_delta + res.d_deltadelta);
    let z = pressure * volume / (rgas * temperature);
    let closure_tolerance = 2e-8 * pressure + 512.0 * f64::EPSILON * rgas * temperature / volume;
    if !volume.is_finite()
        || volume <= 0.0
        || !p_v.is_finite()
        || p_v >= 0.0
        || !p_val.is_finite()
        || (p_val - pressure).abs() > closure_tolerance
        || !z.is_finite()
        || z <= 0.0
    {
        return Err(Error::NotConverged(
            "multiparameter ideal-mixture component root is not stable and pressure-closing",
        ));
    }
    Ok((
        ComponentResidualPoint {
            rgas,
            volume,
            z,
            p_t,
            p_v,
            res,
        },
        prep,
    ))
}

impl MultiparameterIdealMixture {
    fn resolve_min_gibbs_decision<'a>(
        &'a self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        total_moles: f64,
        points: Option<&mut [Vec<PreparedComponent<'a>>; 2]>,
    ) -> Result<MinGibbsDecision> {
        let evaluate = |phase, mut points: Option<&mut Vec<_>>| -> Result<(f64, f64)> {
            let mut gibbs = 0.0;
            let mut volume = 0.0;
            for (model, &ni) in self.components.iter().zip(moles) {
                let (point, prepared) =
                    eval_component_residual(model, temperature, pressure, phase)?;
                let xi = ni / total_moles;
                gibbs += xi * point.ln_phi();
                volume += xi * point.volume;
                if let Some(states) = &mut points {
                    states.push((point, prepared));
                }
            }
            Ok((gibbs, volume))
        };
        let (liquid_points, vapor_points) = match points {
            Some([liquid, vapor]) => (Some(liquid), Some(vapor)),
            None => (None, None),
        };
        let liquid = evaluate(Phase::Liquid, liquid_points);
        let vapor = evaluate(Phase::Vapor, vapor_points);
        match (liquid, vapor) {
            (Ok((g_liq, v_liq)), Ok((g_vap, v_vap))) => {
                Ok(choose_min_gibbs_decision(g_liq, g_vap, v_liq, v_vap))
            }
            (Ok(_), Err(_)) => Ok(MinGibbsDecision {
                phase: Phase::Liquid,
                single_root: false,
            }),
            (Err(_), Ok(_)) => Ok(MinGibbsDecision {
                phase: Phase::Vapor,
                single_root: false,
            }),
            (Err(_), Err(_)) => Err(Error::NotConverged(
                "multiparameter ideal-mixture component root is not stable and pressure-closing",
            )),
        }
    }

    fn select_component_points(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        total_moles: f64,
        phase: Phase,
    ) -> Result<(MinGibbsDecision, Option<Vec<PreparedComponent<'_>>>)> {
        if phase != Phase::MinimumGibbs {
            return Ok((
                MinGibbsDecision {
                    phase,
                    single_root: false,
                },
                None,
            ));
        }
        let mut points = std::array::from_fn(|_| Vec::with_capacity(self.components.len()));
        let decision = self.resolve_min_gibbs_decision(
            temperature,
            pressure,
            moles,
            total_moles,
            Some(&mut points),
        )?;
        let [liquid, vapor] = points;
        let selected = if decision.phase == Phase::Liquid {
            liquid
        } else {
            vapor
        };
        Ok((decision, Some(selected)))
    }

    fn resolve_min_gibbs_phase(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        total_moles: f64,
    ) -> Result<Phase> {
        Ok(self
            .resolve_min_gibbs_decision(temperature, pressure, moles, total_moles, None)?
            .phase)
    }

    fn validate_moles(&self, temperature: f64, pressure: f64, moles: &[f64]) -> Result<f64> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        if moles.len() != self.components.len() {
            return Err(Error::InvalidInput(
                "mole-number length does not match components",
            ));
        }
        if moles.iter().any(|x| !x.is_finite() || *x < 0.0) {
            return Err(Error::InvalidInput(
                "mole numbers must be finite and nonnegative",
            ));
        }
        let total: f64 = moles.iter().sum();
        positive(total, "total moles")?;
        Ok(total)
    }

    /// Lightweight scalar molar volume `[m^3/mol]` (residual-only, zero heap allocations).
    pub(crate) fn molar_volume_tp(
        &self,
        temperature: f64,
        pressure: f64,
        mole_fractions: &[f64],
        phase: Phase,
    ) -> Result<f64> {
        let total = self.validate_moles(temperature, pressure, mole_fractions)?;
        if phase == Phase::MinimumGibbs {
            let mut v_liq = 0.0;
            let mut g_liq = 0.0;
            let mut liq_ok = true;
            for (model, &ni) in self.components.iter().zip(mole_fractions) {
                match eval_component_residual(model, temperature, pressure, Phase::Liquid) {
                    Ok((pt, _)) => {
                        let xi = ni / total;
                        v_liq += xi * pt.volume;
                        g_liq += xi * pt.ln_phi();
                    }
                    Err(_) => {
                        liq_ok = false;
                        break;
                    }
                }
            }
            let mut v_vap = 0.0;
            let mut g_vap = 0.0;
            let mut vap_ok = true;
            for (model, &ni) in self.components.iter().zip(mole_fractions) {
                match eval_component_residual(model, temperature, pressure, Phase::Vapor) {
                    Ok((pt, _)) => {
                        let xi = ni / total;
                        v_vap += xi * pt.volume;
                        g_vap += xi * pt.ln_phi();
                    }
                    Err(_) => {
                        vap_ok = false;
                        break;
                    }
                }
            }
            return match (liq_ok, vap_ok) {
                (true, true) => {
                    let dec = choose_min_gibbs_decision(g_liq, g_vap, v_liq, v_vap);
                    Ok(if dec.phase == Phase::Liquid {
                        v_liq
                    } else {
                        v_vap
                    })
                }
                (true, false) => Ok(v_liq),
                (false, true) => Ok(v_vap),
                (false, false) => Err(Error::NotConverged(
                    "multiparameter ideal-mixture component root is not stable and pressure-closing",
                )),
            };
        }
        let mut v_sum = 0.0;
        for (model, &ni) in self.components.iter().zip(mole_fractions) {
            let (pt, _) = eval_component_residual(model, temperature, pressure, phase)?;
            v_sum += ni * pt.volume;
        }
        Ok(v_sum / total)
    }

    /// Lightweight compressibility factor `Z` and `(T, P, n)` derivatives (residual-only).
    pub(crate) fn zfac_tp(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        phase: Phase,
    ) -> Result<(f64, f64, f64, Vec<f64>)> {
        let total = self.validate_moles(temperature, pressure, moles)?;
        let resolved = if phase == Phase::MinimumGibbs {
            self.resolve_min_gibbs_phase(temperature, pressure, moles, total)?
        } else {
            phase
        };
        let nc = self.components.len();
        let mut z_vals = Vec::with_capacity(nc);
        let mut z_mix = 0.0;
        let mut z_dt = 0.0;
        let mut z_dp = 0.0;
        for (model, &ni) in self.components.iter().zip(moles) {
            let (pt, _) = eval_component_residual(model, temperature, pressure, resolved)?;
            let xi = ni / total;
            z_vals.push(pt.z);
            z_mix += xi * pt.z;
            z_dt += xi * pt.z_t(temperature);
            z_dp += xi * pt.z_p(pressure);
        }
        for zi in &mut z_vals {
            *zi = (*zi - z_mix) / total;
        }
        if ![z_mix, z_dt, z_dp].iter().all(|v| v.is_finite())
            || z_vals.iter().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("non-finite ideal-mixture zfac"));
        }
        Ok((z_mix, z_dt, z_dp, z_vals))
    }

    /// Lightweight fugacity coefficients and `(T, P)` derivatives (residual-only).
    /// Also returns `single_root = true` when `phase == Phase::MinimumGibbs` and
    /// liquid/vapor collapse to the same root.
    #[allow(clippy::type_complexity)]
    pub(crate) fn fugacity_tp(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        phase: Phase,
    ) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, f64, Phase, bool)> {
        let total = self.validate_moles(temperature, pressure, moles)?;
        let (decision, points) =
            self.select_component_points(temperature, pressure, moles, total, phase)?;
        let nc = self.components.len();
        let mut ln_phi = Vec::with_capacity(nc);
        let mut dt = Vec::with_capacity(nc);
        let mut dp = Vec::with_capacity(nc);
        let mut v_sum = 0.0;
        for (i, (model, &ni)) in self.components.iter().zip(moles).enumerate() {
            let pt = if let Some(points) = &points {
                points[i].0
            } else {
                eval_component_residual(model, temperature, pressure, decision.phase)?.0
            };
            let h_r = pt.h_res(temperature, pressure);
            let lp = pt.ln_phi();
            let lp_t = -h_r / (pt.rgas * temperature * temperature);
            let lp_p = pt.volume / (pt.rgas * temperature) - 1.0 / pressure;
            if ![lp, lp_t, lp_p].iter().all(|v| v.is_finite()) {
                return Err(Error::InvalidInput("non-finite ideal-mixture fugacity"));
            }
            ln_phi.push(lp);
            dt.push(lp_t);
            dp.push(lp_p);
            v_sum += ni * pt.volume;
        }
        Ok((
            ln_phi,
            dt,
            dp,
            v_sum / total,
            decision.phase,
            decision.single_root,
        ))
    }

    /// Lightweight molar/extensive enthalpy and `(T, P, n)` derivatives.
    pub(crate) fn enthalpy_tp(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        phase: Phase,
        residual: bool,
    ) -> Result<(f64, f64, f64, Vec<f64>)> {
        let total = self.validate_moles(temperature, pressure, moles)?;
        let resolved = if phase == Phase::MinimumGibbs {
            self.resolve_min_gibbs_phase(temperature, pressure, moles, total)?
        } else {
            phase
        };
        let nc = self.components.len();
        let mut dn = Vec::with_capacity(nc);
        let mut val = 0.0;
        let mut dt = 0.0;
        let mut dp = 0.0;
        for (model, &ni) in self.components.iter().zip(moles) {
            let (pt, prep) = eval_component_residual(model, temperature, pressure, resolved)?;
            let mut h_i = pt.h_res(temperature, pressure);
            let mut ht_i = pt.h_res_t(temperature);
            let hp_i = pt.h_res_p(temperature);
            if !residual {
                let id = prep.ideal_jet(pt.volume)?;
                h_i += pt.rgas * temperature * (1.0 + id.d_tau);
                ht_i += pt.rgas * (1.0 - id.d_tautau);
            }
            val += ni * h_i;
            dt += ni * ht_i;
            dp += ni * hp_i;
            dn.push(h_i);
        }
        if ![val, dt, dp].iter().all(|v| v.is_finite()) || dn.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput("non-finite ideal-mixture enthalpy"));
        }
        Ok((val, dt, dp, dn))
    }

    /// Lightweight molar/extensive entropy and `(T, P, n)` derivatives.
    pub(crate) fn entropy_tp(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        phase: Phase,
        residual: bool,
    ) -> Result<(f64, f64, f64, Vec<f64>)> {
        let total = self.validate_moles(temperature, pressure, moles)?;
        let resolved = if phase == Phase::MinimumGibbs {
            self.resolve_min_gibbs_phase(temperature, pressure, moles, total)?
        } else {
            phase
        };
        let nc = self.components.len();
        let mut dn = Vec::with_capacity(nc);
        let mut val = 0.0;
        let mut dt = 0.0;
        let mut dp = 0.0;
        let ln_total = total.ln();
        for (model, &ni) in self.components.iter().zip(moles) {
            let (pt, prep) = eval_component_residual(model, temperature, pressure, resolved)?;
            let s_r = pt.s_res();
            let st_r = pt.s_res_t(temperature);
            if residual {
                val += ni * s_r;
                dt += ni * st_r;
                dp += ni * pt.s_res_p(pressure);
                dn.push(s_r);
            } else {
                let id = prep.ideal_jet(pt.volume)?;
                let cp_id = pt.rgas * (1.0 - id.d_tautau);
                let s_id = pt.rgas * (id.d_tau - id.alpha - pt.z.ln());
                let s_pure = s_id + s_r;
                let (ln_xi, mix_term) = if ni > 0.0 {
                    let l = ni.ln() - ln_total;
                    (l, -R * ni * l)
                } else {
                    (LOG_CUTOFF.ln(), 0.0)
                };
                val += ni * s_pure + mix_term;
                dt += ni * (cp_id / temperature + st_r);
                dp += -ni * pt.v_t();
                dn.push(s_pure - R * ln_xi);
            }
        }
        if ![val, dt, dp].iter().all(|v| v.is_finite()) || dn.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput("non-finite ideal-mixture entropy"));
        }
        Ok((val, dt, dp, dn))
    }

    /// Lightweight molar/extensive Gibbs energy and `(T, P, n)` derivatives.
    pub(crate) fn gibbs_tp(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        phase: Phase,
        residual: bool,
    ) -> Result<(f64, f64, f64, Vec<f64>)> {
        let total = self.validate_moles(temperature, pressure, moles)?;
        let resolved = if phase == Phase::MinimumGibbs {
            self.resolve_min_gibbs_phase(temperature, pressure, moles, total)?
        } else {
            phase
        };
        let nc = self.components.len();
        let mut dn = Vec::with_capacity(nc);
        let mut val = 0.0;
        let mut dt = 0.0;
        let mut dp = 0.0;
        let ln_total = total.ln();
        for (model, &ni) in self.components.iter().zip(moles) {
            let (pt, prep) = eval_component_residual(model, temperature, pressure, resolved)?;
            if residual {
                let g_r = pt.g_res(temperature);
                let s_r = pt.s_res();
                let gp_r = pt.volume - pt.rgas * temperature / pressure;
                val += ni * g_r;
                dt += -ni * s_r;
                dp += ni * gp_r;
                dn.push(g_r);
            } else {
                let id = prep.ideal_jet(pt.volume)?;
                let h_tot =
                    pt.rgas * temperature * (1.0 + id.d_tau) + pt.h_res(temperature, pressure);
                let s_pure = pt.rgas * (id.d_tau - id.alpha - pt.z.ln()) + pt.s_res();
                let g_pure = h_tot - temperature * s_pure;
                let (ln_xi, s_mix_i) = if ni > 0.0 {
                    let l = ni.ln() - ln_total;
                    (l, -R * ni * l)
                } else {
                    (LOG_CUTOFF.ln(), 0.0)
                };
                let s_i = ni * s_pure + s_mix_i;
                val += ni * h_tot - temperature * s_i;
                dt += -s_i;
                dp += ni * pt.volume;
                dn.push(g_pure + R * temperature * ln_xi);
            }
        }
        if ![val, dt, dp].iter().all(|v| v.is_finite()) || dn.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput("non-finite ideal-mixture Gibbs energy"));
        }
        Ok((val, dt, dp, dn))
    }

    fn total_tp_phase(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        total_moles: f64,
        phase: Phase,
        points: Option<&[PreparedComponent<'_>]>,
    ) -> Result<MultiparameterIdealMixtureTotalState> {
        let nc = self.components.len();
        let mole_fractions: Vec<f64> = moles.iter().map(|&n| n / total_moles).collect();
        let ln_total = total_moles.ln();

        let mut comp_v = Vec::with_capacity(nc);
        let mut comp_z = Vec::with_capacity(nc);
        let mut comp_h_res = Vec::with_capacity(nc);
        let mut comp_s_res = Vec::with_capacity(nc);
        let mut comp_g_res = Vec::with_capacity(nc);
        let mut comp_h_tot = Vec::with_capacity(nc);
        let mut entropy_dn = Vec::with_capacity(nc);
        let mut chemical_potentials = Vec::with_capacity(nc);
        let mut lnphi = Vec::with_capacity(nc);
        let mut lnphi_t = Vec::with_capacity(nc);
        let mut lnphi_p = Vec::with_capacity(nc);

        let mut volume = 0.0;
        let mut volume_dt = 0.0;
        let mut volume_dp = 0.0;
        let mut compressibility_factor = 0.0;
        let mut compressibility_factor_dt = 0.0;
        let mut compressibility_factor_dp = 0.0;
        let mut residual_enthalpy = 0.0;
        let mut residual_enthalpy_dt = 0.0;
        let mut residual_enthalpy_dp = 0.0;
        let mut residual_entropy = 0.0;
        let mut residual_entropy_dt = 0.0;
        let mut residual_entropy_dp = 0.0;
        let mut residual_gibbs_energy = 0.0;
        let mut residual_gibbs_energy_dt = 0.0;
        let mut residual_gibbs_energy_dp = 0.0;
        let mut enthalpy = 0.0;
        let mut enthalpy_dt = 0.0;
        let mut enthalpy_dp = 0.0;
        let mut entropy_pure_sum = 0.0;
        let mut s_mix = 0.0;
        let mut entropy_dt = 0.0;
        let mut entropy_dp = 0.0;
        let mut total_mass = 0.0;

        for (i, model) in self.components.iter().enumerate() {
            let ni = moles[i];
            let xi = mole_fractions[i];
            let evaluated;
            let (pt, prep) = if let Some(points) = points {
                &points[i]
            } else {
                evaluated = eval_component_residual(model, temperature, pressure, phase)?;
                &evaluated
            };
            let id = prep.ideal_jet(pt.volume)?;

            let v_t = pt.v_t();
            let v_p = pt.v_p();
            let z_t = pt.z_t(temperature);
            let z_p = pt.z_p(pressure);

            let h_r = pt.h_res(temperature, pressure);
            let ht_r = pt.h_res_t(temperature);
            let hp_r = pt.h_res_p(temperature);
            let s_r = pt.s_res();
            let st_r = pt.s_res_t(temperature);
            let sp_r = pt.s_res_p(pressure);
            let g_r = pt.g_res(temperature);
            let gt_r = -s_r;
            let gp_r = pt.volume - pt.rgas * temperature / pressure;

            let h_id = pt.rgas * temperature * (1.0 + id.d_tau);
            let cp_id = pt.rgas * (1.0 - id.d_tautau);
            let s_id = pt.rgas * (id.d_tau - id.alpha - pt.z.ln());

            let h_tot = h_id + h_r;
            let ht_tot = cp_id + ht_r;
            let hp_tot = hp_r;
            let s_pure = s_id + s_r;
            let st_tot = cp_id / temperature + st_r;
            let sp_tot = -v_t;
            let g_pure = h_tot - temperature * s_pure;

            let lp = pt.ln_phi();
            let lp_t = -h_r / (pt.rgas * temperature * temperature);
            let lp_p = pt.volume / (pt.rgas * temperature) - 1.0 / pressure;

            // Consistent trace/zero-mole convention: strictly positive mole numbers use exact
            // analytic logarithms (preserving G = sum n_i mu_i and exact Hessian d(mu_i)/dn_j
            // even below LOG_CUTOFF); exact zero mole numbers use LOG_CUTOFF regularization.
            let ln_xi = if ni > 0.0 {
                let l = ni.ln() - ln_total;
                s_mix -= R * ni * l;
                l
            } else {
                LOG_CUTOFF.ln()
            };

            volume += ni * pt.volume;
            volume_dt += ni * v_t;
            volume_dp += ni * v_p;
            compressibility_factor += xi * pt.z;
            compressibility_factor_dt += xi * z_t;
            compressibility_factor_dp += xi * z_p;
            residual_enthalpy += ni * h_r;
            residual_enthalpy_dt += ni * ht_r;
            residual_enthalpy_dp += ni * hp_r;
            residual_entropy += ni * s_r;
            residual_entropy_dt += ni * st_r;
            residual_entropy_dp += ni * sp_r;
            residual_gibbs_energy += ni * g_r;
            residual_gibbs_energy_dt += ni * gt_r;
            residual_gibbs_energy_dp += ni * gp_r;
            enthalpy += ni * h_tot;
            enthalpy_dt += ni * ht_tot;
            enthalpy_dp += ni * hp_tot;
            entropy_pure_sum += ni * s_pure;
            entropy_dt += ni * st_tot;
            entropy_dp += ni * sp_tot;
            total_mass += ni * model.molar_mass();

            comp_v.push(pt.volume);
            comp_z.push(pt.z);
            comp_h_res.push(h_r);
            comp_s_res.push(s_r);
            comp_g_res.push(g_r);
            comp_h_tot.push(h_tot);
            entropy_dn.push(s_pure - R * ln_xi);
            chemical_potentials.push(g_pure + R * temperature * ln_xi);
            lnphi.push(lp);
            lnphi_t.push(lp_t);
            lnphi_p.push(lp_p);
        }

        let compressibility_factor_dn: Vec<f64> = comp_z
            .iter()
            .map(|&zi| (zi - compressibility_factor) / total_moles)
            .collect();

        let entropy = entropy_pure_sum + s_mix;
        let gibbs_energy = enthalpy - temperature * entropy;
        let gibbs_energy_dt = -entropy;
        let gibbs_energy_dp = volume;

        let internal_energy = enthalpy - pressure * volume;
        let helmholtz_energy = gibbs_energy - pressure * volume;
        let heat_capacity_p = enthalpy_dt;
        let heat_capacity_v = if volume_dp < 0.0 && volume_dp.is_finite() {
            heat_capacity_p + temperature * volume_dt * volume_dt / volume_dp
        } else {
            f64::NAN
        };
        let speed_of_sound = if heat_capacity_p > 0.0
            && heat_capacity_v > 0.0
            && volume_dp < 0.0
            && total_mass > 0.0
        {
            let c2 =
                -volume * volume * heat_capacity_p / (total_mass * heat_capacity_v * volume_dp);
            (c2.is_finite() && c2 > 0.0).then_some(c2.sqrt())
        } else {
            None
        };

        let mut chemical_potentials_dn = vec![0.0; nc * nc];
        let rt = R * temperature;
        for i in 0..nc {
            let ni = if moles[i] > 0.0 {
                moles[i]
            } else {
                LOG_CUTOFF * total_moles
            };
            for j in 0..nc {
                let mut d = -rt / total_moles;
                if i == j {
                    d += rt / ni;
                }
                chemical_potentials_dn[i * nc + j] = d;
            }
        }

        let output = MultiparameterIdealMixtureTotalState {
            temperature,
            pressure,
            phase_found: phase,
            total_moles,
            moles: moles.to_vec(),
            mole_fractions,
            component_volumes: comp_v.clone(),
            component_compressibility_factors: comp_z,
            volume,
            volume_dt,
            volume_dp,
            volume_dn: comp_v,
            compressibility_factor,
            compressibility_factor_dt,
            compressibility_factor_dp,
            compressibility_factor_dn,
            enthalpy,
            enthalpy_dt,
            enthalpy_dp,
            enthalpy_dn: comp_h_tot,
            residual_enthalpy,
            residual_enthalpy_dt,
            residual_enthalpy_dp,
            residual_enthalpy_dn: comp_h_res,
            entropy,
            entropy_dt,
            entropy_dp,
            entropy_dn,
            residual_entropy,
            residual_entropy_dt,
            residual_entropy_dp,
            residual_entropy_dn: comp_s_res,
            gibbs_energy,
            gibbs_energy_dt,
            gibbs_energy_dp,
            chemical_potentials,
            residual_gibbs_energy,
            residual_gibbs_energy_dt,
            residual_gibbs_energy_dp,
            residual_gibbs_energy_dn: comp_g_res,
            internal_energy,
            helmholtz_energy,
            heat_capacity_p,
            heat_capacity_v,
            speed_of_sound,
            ln_fugacity_coefficients: lnphi,
            ln_fugacity_coefficients_dt: lnphi_t,
            ln_fugacity_coefficients_dp: lnphi_p,
            ln_fugacity_coefficients_dn: vec![0.0; nc * nc],
            chemical_potentials_dn,
        };
        let scalars = [
            output.volume,
            output.volume_dt,
            output.volume_dp,
            output.compressibility_factor,
            output.compressibility_factor_dt,
            output.compressibility_factor_dp,
            output.enthalpy,
            output.enthalpy_dt,
            output.enthalpy_dp,
            output.entropy,
            output.entropy_dt,
            output.entropy_dp,
            output.gibbs_energy,
            output.gibbs_energy_dt,
            output.gibbs_energy_dp,
            output.internal_energy,
            output.helmholtz_energy,
            output.heat_capacity_p,
            output.heat_capacity_v,
        ];
        if scalars.iter().any(|v| !v.is_finite())
            || output.entropy_dn.iter().any(|v| !v.is_finite())
            || output.chemical_potentials.iter().any(|v| !v.is_finite())
            || output.chemical_potentials_dn.iter().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput(
                "non-finite total ideal-mixture property",
            ));
        }
        Ok(output)
    }

    /// Extensive reduced ideal-gas Helmholtz energy `F^id(T, V, n) = sum_i n_i alpha_{0,i}(T, n_i / V)`
    /// using each constituent's own NIST multiparameter ideal-gas correlation and
    /// active reference state.
    ///
    /// Zero-mole entries contribute zero to `F, F_T, F_V, F_TT, F_TV, F_VV` and
    /// use [`LOG_CUTOFF`] for `F_n`, `F_Tn`, `F_Vn`, and `F_nn(i, i)` to match
    /// `ideal::Sideal_Vn`.
    pub fn ideal_helmholtz_tv(
        &self,
        temperature: f64,
        volume: f64,
        moles: &[f64],
    ) -> Result<HelmholtzDerivatives> {
        positive(temperature, "temperature")?;
        positive(volume, "volume")?;
        let nc = self.components.len();
        if moles.len() != nc || moles.iter().any(|&ni| !ni.is_finite() || ni < 0.0) {
            return Err(Error::InvalidInput(
                "finite nonnegative mole numbers matching components required",
            ));
        }
        positive(moles.iter().sum(), "total moles")?;
        let mut out = HelmholtzDerivatives::zeros(nc);
        for (i, comp) in self.components.iter().enumerate() {
            let prep = comp.prepare(temperature)?;
            if moles[i] > 0.0 {
                let h = prep.ideal_helmholtz(volume, moles[i])?;
                out.f += h.value;
                out.f_t += h.dt;
                out.f_v += h.dv;
                out.f_n[i] = h.dn;
                out.f_tt += h.dtt;
                out.f_tv += h.dtv;
                out.f_tn[i] = h.dtn;
                out.f_vv += h.dvv;
                out.f_vn[i] = h.dvn;
                out.f_nn[i * nc + i] = h.dnn;
            } else {
                // Zero-mole limit matching ideal_eos::sideal_vn LOG_CUTOFF convention.
                let h = prep.ideal_helmholtz(volume, LOG_CUTOFF)?;
                out.f_n[i] = h.dn;
                out.f_tn[i] = h.dtn;
                out.f_vn[i] = h.dvn;
                out.f_nn[i * nc + i] = h.dnn;
            }
        }
        if !out.all_finite() {
            return Err(Error::InvalidInput(
                "non-finite multiparameter ideal-mixture Helmholtz derivatives",
            ));
        }
        Ok(out)
    }
}
