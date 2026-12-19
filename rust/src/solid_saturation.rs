//! Solid-fluid equilibrium: single-component and multicomponent solid saturation
//! lines, three-phase vapor-liquid-solid (VLS) lines, triple points, critical
//! end points, and VLS phase envelopes.
//! Ported from `src/solid_saturation.f90`.
//! Copyright thermotools and Contributors. Apache-2.0.

use crate::Phase;
use crate::R;
use crate::cubic::Cubic;
use crate::envelope::{EnvelopeConstraint, EnvelopeOptions};
use crate::error::{Error, Result, positive};
use crate::flash::FlashPhase;
use crate::ideal::IdealGas;
use crate::numerics::solve_linear_in_place;
use crate::solideos::{FluidSolidModel, SolidEos};
use crate::vls::{PhaseComposition, VlsPhase};

pub use crate::solideos::solid_water_with_fluid_reference;

/// The solid models that can take part in a solid-fluid equilibrium.
pub trait SolidGibbs {
    /// The Gibbs energy of the solid and its temperature and pressure
    /// derivatives.
    fn gibbs_with_derivatives(&self, temperature: f64, pressure: f64) -> (f64, f64, f64);
}

/// Which variable of the saturation state is prescribed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SolidSaturationSpecification {
    /// The temperature is prescribed and the pressure is solved.
    FixedTemperature(f64),
    /// The pressure is prescribed and the temperature is solved.
    FixedPressure(f64),
}

/// A state where the solid and the fluid phase coexist.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolidSaturation {
    /// The temperature of the state in kelvin.
    pub temperature: f64,
    /// The pressure of the state in pascal.
    pub pressure: f64,
    /// The difference of the logarithms of the fugacities at the solution.
    pub residual: f64,
    /// The number of Newton iterations.
    pub iterations: usize,
}

/// The triple point temperature of the carbon dioxide model of the original.
pub const CO2_TRIPLE_TEMPERATURE: f64 = 216.592;
/// The nominal triple point pressure of the carbon dioxide model of the
/// original. The original refines it with a bubble pressure solve.
pub const CO2_TRIPLE_PRESSURE: f64 = 5.1795e5;

/// Builds the solid carbon dioxide model with the reference of the fluid.
///
/// The original `initDryIce` refines the triple point pressure with a bubble
/// pressure solve, takes the entropy and the enthalpy of the liquid at the
/// triple point and shifts the reference levels of the solid model.
pub fn solid_co2_with_fluid_reference(model: &Cubic) -> Result<crate::solid_co2::SolidCo2> {
    let saturation = model.saturation_pressure(CO2_TRIPLE_TEMPERATURE)?;
    let temperature = CO2_TRIPLE_TEMPERATURE;
    let pressure = saturation.pressure;
    let state = model.prepare(temperature, &[1.0])?;
    let volume = saturation.liquid_volume;
    let entropy = state.entropy(volume)?;
    let enthalpy = state.enthalpy(volume)?;
    let gibbs = enthalpy - temperature * entropy;
    let mut solid = crate::solid_co2::SolidCo2::new();
    solid.initialize(entropy, gibbs, temperature, pressure);
    Ok(solid)
}

/// Finds the state where solid carbon dioxide and the fluid coexist.
pub fn solid_co2_saturation(
    model: &Cubic,
    solid: &crate::solid_co2::SolidCo2,
    ideal: &IdealGas,
    specification: SolidSaturationSpecification,
    initial: (f64, f64),
    phase: Phase,
) -> Result<SolidSaturation> {
    solid_saturation(model, solid, ideal, specification, initial, phase)
}

/// Finds the state where solid water (ice Ih) and the fluid coexist.
pub fn solid_water_saturation(
    model: &Cubic,
    solid: &crate::solid_water::SolidWater,
    ideal: &IdealGas,
    specification: SolidSaturationSpecification,
    initial: (f64, f64),
    phase: Phase,
) -> Result<SolidSaturation> {
    solid_saturation(model, solid, ideal, specification, initial, phase)
}

/// The maximum number of Newton iterations.
const MAX_ITERATIONS: usize = 100;
/// The convergence threshold of the fugacity difference.
const TOLERANCE: f64 = 1e-9;
/// The relative step of the finite-difference derivative.
const DERIVATIVE_STEP: f64 = 1e-7;

impl SolidGibbs for crate::solid_co2::SolidCo2 {
    fn gibbs_with_derivatives(&self, temperature: f64, pressure: f64) -> (f64, f64, f64) {
        (
            self.gibbs(temperature, pressure),
            self.dg_dt(temperature, pressure),
            self.dg_dp(temperature, pressure),
        )
    }
}

impl SolidGibbs for crate::solid_water::SolidWater {
    fn gibbs_with_derivatives(&self, temperature: f64, pressure: f64) -> (f64, f64, f64) {
        match self.state(temperature, pressure) {
            Ok(state) => (state.gibbs.value, state.gibbs.dt, state.gibbs.dp),
            Err(_) => (f64::NAN, f64::NAN, f64::NAN),
        }
    }
}

/// The logarithm of the fugacity of the solid at a state.
///
/// The original limits the value to the range of minus five hundred to five
/// hundred and clears the derivatives when the limit applies.
fn solid_ln_fugacity<S: SolidGibbs>(
    solid: &S,
    ideal: &IdealGas,
    temperature: f64,
    pressure: f64,
) -> (f64, f64, f64) {
    let (gibbs, dgdt, dgdp) = solid.gibbs_with_derivatives(temperature, pressure);
    let (ideal_gibbs, ideal_dgdt, ideal_dgdp) = ideal_gibbs(ideal, temperature, pressure);
    let mut ln_fugacity = (gibbs - ideal_gibbs) / (R * temperature);
    let (mut dlnfugacity_dt, mut dlnfugacity_dp) = (
        (dgdt - ideal_dgdt) / (R * temperature) - ln_fugacity / temperature,
        (dgdp - ideal_dgdp) / (R * temperature),
    );
    if ln_fugacity < -500.0 {
        ln_fugacity = -500.0;
        dlnfugacity_dt = 0.0;
        dlnfugacity_dp = 0.0;
    } else if ln_fugacity > 500.0 {
        ln_fugacity = 500.0;
        dlnfugacity_dt = 0.0;
        dlnfugacity_dp = 0.0;
    }
    (ln_fugacity, dlnfugacity_dt, dlnfugacity_dp)
}

/// The Gibbs energy of the ideal gas and its derivatives.
fn ideal_gibbs(ideal: &IdealGas, temperature: f64, pressure: f64) -> (f64, f64, f64) {
    let properties = match ideal.properties(temperature, pressure) {
        Ok(properties) => properties,
        Err(_) => return (f64::NAN, f64::NAN, f64::NAN),
    };
    let gibbs = properties.enthalpy - temperature * properties.entropy;
    (gibbs, -properties.entropy, temperature * R / pressure)
}

/// The difference of the logarithms of the fugacities of the solid and the
/// fluid at a state.
fn residual<S: SolidGibbs>(
    model: &Cubic,
    solid: &S,
    ideal: &IdealGas,
    temperature: f64,
    pressure: f64,
    phase: Phase,
) -> Result<f64> {
    let (solid_fugacity, _, _) = solid_ln_fugacity(solid, ideal, temperature, pressure);
    let state = model.prepare(temperature, &[1.0])?;
    let volume = state.volume(pressure, phase)?;
    let mut coefficient = [0.0];
    state.ln_fugacity_into(volume, &mut coefficient)?;
    Ok(solid_fugacity - coefficient[0])
}

/// Finds the state where the solid and the fluid phase coexist.
///
/// The specification prescribes the temperature or the pressure, and the other
/// variable is solved. The initial guess is the pair of a temperature and a
/// pressure in kelvin and pascal.
pub fn solid_saturation<S: SolidGibbs>(
    model: &Cubic,
    solid: &S,
    ideal: &IdealGas,
    specification: SolidSaturationSpecification,
    initial: (f64, f64),
    phase: Phase,
) -> Result<SolidSaturation> {
    let (mut temperature, mut pressure) = initial;
    positive(
        temperature,
        "the solid saturation temperature must be positive",
    )?;
    positive(pressure, "the solid saturation pressure must be positive")?;
    for iteration in 1..=MAX_ITERATIONS {
        let value = residual(model, solid, ideal, temperature, pressure, phase)?;
        if value.abs() < TOLERANCE {
            return Ok(SolidSaturation {
                temperature,
                pressure,
                residual: value,
                iterations: iteration - 1,
            });
        }
        let step = match specification {
            SolidSaturationSpecification::FixedTemperature(_) => {
                let delta = DERIVATIVE_STEP * pressure.abs().max(1.0);
                let upper = residual(model, solid, ideal, temperature, pressure + delta, phase)?;
                let lower = residual(model, solid, ideal, temperature, pressure - delta, phase)?;
                (upper - lower) / (2.0 * delta)
            }
            SolidSaturationSpecification::FixedPressure(_) => {
                let delta = DERIVATIVE_STEP * temperature.abs().max(1.0);
                let upper = residual(model, solid, ideal, temperature + delta, pressure, phase)?;
                let lower = residual(model, solid, ideal, temperature - delta, pressure, phase)?;
                (upper - lower) / (2.0 * delta)
            }
        };
        if !step.is_finite() || step == 0.0 {
            return Err(Error::NotConverged(
                "the solid saturation derivative is not usable",
            ));
        }
        let correction = -value / step;
        match specification {
            SolidSaturationSpecification::FixedTemperature(fixed) => {
                temperature = fixed;
                pressure = (pressure * (correction / pressure).exp()).max(1.0);
            }
            SolidSaturationSpecification::FixedPressure(fixed) => {
                pressure = fixed;
                temperature = (temperature * (correction / temperature).exp()).max(1.0);
            }
        }
    }
    Err(Error::NotConverged(
        "the solid saturation iteration did not converge",
    ))
}

// ---------------------------------------------------------------------------
// Complete solid_saturation.f90 multicomponent, three-phase, triple-line,
// critical-end-point, and VLS envelope support.
// ---------------------------------------------------------------------------

/// Mode selector for the `(nc + 3)` three-phase solid-liquid-vapor Newton solver
/// (`TRIPLE`, `VARSOLID`, `VARFLUID`, `VARFLUID_DUMMY` in `src/solid_saturation.f90`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ThreePhaseMode {
    /// Triple point with `beta_sol = 0` and prescribed fluid vapor fraction `beta`.
    Triple,
    /// Fixed fluid vapor fraction `beta`, solving for `beta_sol` as variable `nc + 2`.
    VarSolid,
    /// Fixed solid fraction `beta_sol`, solving for fluid vapor fraction `beta` as variable `nc + 2`.
    VarFluid,
    /// Same as `VarFluid`, skipping solid evaluation in `sat_diff_newton_three_ph` (`VARFLUID_DUMMY`).
    VarFluidDummy,
}

/// Specification coordinate for the `(nc + 3)` three-phase VLS solver.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ThreePhaseSpec {
    /// Fix `ln(K[component]) = value`.
    LogK { component: usize, value: f64 },
    /// Fix `ln(T) = value`.
    LogT(f64),
    /// Fix `ln(P) = value`.
    LogP(f64),
    /// Fix the third-phase fraction variable (`beta_sol` in `VarSolid`, `beta` in `VarFluid`).
    Fraction(f64),
}

impl ThreePhaseSpec {
    /// Zero-based index into the `(nc + 3)` variable vector `[ln K_0..nc-1, ln T, ln P, frac]`.
    pub fn variable_index(self, nc: usize) -> Result<usize> {
        match self {
            Self::LogK { component, .. } => {
                if component >= nc {
                    return Err(Error::InvalidInput("LogK component index out of bounds"));
                }
                Ok(component)
            }
            Self::LogT(_) => Ok(nc),
            Self::LogP(_) => Ok(nc + 1),
            Self::Fraction(_) => Ok(nc + 2),
        }
    }

    /// Target value of the specification coordinate.
    pub fn value(self) -> f64 {
        match self {
            Self::LogK { value, .. }
            | Self::LogT(value)
            | Self::LogP(value)
            | Self::Fraction(value) => value,
        }
    }
}

/// Residual and derivatives of solid-fluid coexistence (`solid_saturation::satSolid`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolidFluidResidual {
    /// `f = ln phi^s - ln phi^fluid[is] - ln(Z*[is])`.
    pub f: f64,
    /// `df/dT` at fixed `(P, beta_sol)` (1/K).
    pub df_dt: f64,
    /// `df/dP` at fixed `(T, beta_sol)` (1/Pa).
    pub df_dp: f64,
    /// Exact analytical `df/d(beta_sol)` at fixed `(T, P)`.
    pub df_dbeta_sol: f64,
    /// Upstream Fortran `satSolid` `dfdbs`, which omits `/(1 - betaSol)` for `j != is`.
    pub baseline_df_dbeta_sol: f64,
}

/// Single-component solid-fluid equilibrium solution (`solidFluidEqSingleComp`).
#[derive(Debug, Clone)]
pub struct SolidFluidSingleCompResult {
    /// Coexistence temperature (K).
    pub temperature: f64,
    /// Coexistence pressure (Pa).
    pub pressure: f64,
    /// Pure-component vapor composition vector.
    pub vapor: Vec<f64>,
    /// Pure-component liquid composition vector.
    pub liquid: Vec<f64>,
    /// Clapeyron tangent slope `dT/dP = -(dlnphi_f/dP - dlnphi_s/dP)/(dlnphi_f/dT - dlnphi_s/dT)` (K/Pa).
    pub dt_dp: f64,
    /// Residual `ln phi_f - ln phi_s` at convergence.
    pub residual: f64,
    /// Number of Newton iterations.
    pub iterations: usize,
}

/// Extrapolated state and tangent along a solid-fluid line (`newton_extrapolate_solid`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolidExtrapolation {
    /// Extrapolated temperature (K).
    pub temperature: f64,
    /// Extrapolated pressure (Pa).
    pub pressure: f64,
    /// Sensitivities `[d(ln T)/ds, d(ln P)/ds]`.
    pub dx_ds: [f64; 2],
}

/// Three-phase VLS coexistence state (`solidPointOnEnvelopeThreePh`).
#[derive(Debug, Clone)]
pub struct ThreePhaseState {
    /// Vapor-liquid K-values `Y_i / X_i`.
    pub k: Vec<f64>,
    /// Temperature (K).
    pub temperature: f64,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Vapor fraction within the fluid subsystem (`beta = n_V / (n_V + n_L)`).
    pub beta: f64,
    /// Solid molar fraction in the overall mixture (`beta_sol = n_S / n_tot`).
    pub beta_sol: f64,
    /// Liquid phase composition `X`.
    pub x: Vec<f64>,
    /// Vapor phase composition `Y`.
    pub y: Vec<f64>,
    /// Pure solid composition `Z_sol`.
    pub z_solid: Vec<f64>,
    /// Solid-free fluid overall composition `Z*`.
    pub z_star: Vec<f64>,
    /// Maximum residual norm at the returned state.
    pub residual: f64,
}

/// Differentials along a three-phase line (`solid_saturation::tripleLineDiff`).
#[derive(Debug, Clone)]
pub struct TripleLineDifferentials {
    /// `d(beta)/d(ln P)` at constant solid fraction.
    pub dbeta_dlnp: f64,
    /// `d(ln T)/d(ln P)` along the three-phase line.
    pub dlnt_dlnp: f64,
    /// `d(n_gas)/d(ln P)` component vector at constant solid fraction.
    pub dng_dlnp: Vec<f64>,
    /// `d(beta)/d(beta_sol)` at constant pressure.
    pub db_dbs: f64,
    /// `d(n_gas)/d(beta_sol)` component vector at constant pressure.
    pub dng_dbs: Vec<f64>,
    /// `d(n_liq)/d(beta_sol)` component vector at constant pressure.
    pub dnl_dbs: Vec<f64>,
}

/// Endpoint where the gas-liquid saturation curve meets the VLS triple area
/// (`solid_saturation::tripleAreaEdge`).
#[derive(Debug, Clone)]
pub struct TripleAreaEdge {
    /// Triple-edge temperature (K).
    pub temperature: f64,
    /// Triple-edge pressure (Pa).
    pub pressure: f64,
    /// Vapor-liquid K-values at the triple edge.
    pub k: Vec<f64>,
    /// Gas fraction in the fluid subsystem (`1.0` for lower/dew edge, `0.0` or flash for upper edge).
    pub beta_gas: f64,
}

/// Point on the three-phase line at prescribed pressure (`threePhaseLineTemperature`).
#[derive(Debug, Clone)]
pub struct ThreePhaseLinePoint {
    /// Temperature (K).
    pub temperature: f64,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Vapor fraction in the fluid subsystem.
    pub beta: f64,
    /// Liquid phase composition.
    pub x: Vec<f64>,
    /// Vapor phase composition.
    pub y: Vec<f64>,
    /// Vapor-liquid K-values.
    pub k: Vec<f64>,
}

/// Critical end point (`V = L` in equilibrium with solid) terminating a VLS line
/// (`threePhaseCriticalPoint`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThreePhaseCriticalPoint {
    /// Critical temperature (K).
    pub temperature: f64,
    /// Critical pressure (Pa).
    pub pressure: f64,
    /// Critical fluid molar volume (m^3/mol).
    pub volume: f64,
    /// Coexisting solid molar fraction (-).
    pub beta_sol: f64,
}

/// A point on a VLS phase envelope with optional caloric/volumetric properties (`getESV`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolidEnvelopePoint {
    /// Temperature (K).
    pub temperature: f64,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Molar internal energy `e = h - P v` (J/mol) (when computed).
    pub internal_energy: Option<f64>,
    /// Molar entropy (J/(mol K)) (when computed).
    pub entropy: Option<f64>,
    /// Molar specific volume (m^3/mol) (when computed).
    pub volume: Option<f64>,
}

/// Single-component complete S-L-V phase envelope (`solidEnvelopePlotSingle`).
#[derive(Debug, Clone)]
pub struct SingleCompSolidEnvelope {
    /// Triple point `(T_tr (K), P_tr (Pa))`.
    pub triple_point: (f64, f64),
    /// Vapor-liquid saturation line `(T (K), P (Pa))` from triple point to critical point.
    pub saturation: Vec<(f64, f64)>,
    /// Solid-vapor sublimation line `(T (K), P (Pa))` from triple point downward.
    pub sublimation: Vec<(f64, f64)>,
    /// Solid-liquid melting/fusion line `(T (K), P (Pa))` from triple point upward.
    pub fusion: Vec<(f64, f64)>,
}

/// Complete VLS phase diagram output (`solidEnvelopePlot`).
#[derive(Debug, Clone)]
pub struct SolidEnvelope {
    /// Gas-liquid VLE curve (`Tgl`, `Pgl`).
    pub gl: Vec<SolidEnvelopePoint>,
    /// Gas-solid sublimation curve (`Tgs`, `Pgs`).
    pub gs: Vec<SolidEnvelopePoint>,
    /// Liquid-solid melting curve (`Tls`, `Pls`).
    pub ls: Vec<SolidEnvelopePoint>,
    /// Three-phase solid appearance curve (`Tgls1`, `Pgls1`).
    pub gls_solid_appearance: Vec<SolidEnvelopePoint>,
    /// Three-phase zero-liquid curve (`Tgls2`, `Pgls2`).
    pub gls_zero_liquid: Vec<SolidEnvelopePoint>,
    /// Three-phase vapor appearance curve (`Tgls3`, `Pgls3`).
    pub gls_vapor_appearance: Vec<SolidEnvelopePoint>,
    /// First triple point (dew / lower pressure edge).
    pub triple_1: SolidEnvelopePoint,
    /// Second triple point (bubble / upper pressure edge), if closed below `p_max`.
    pub triple_2: Option<SolidEnvelopePoint>,
    /// Vapor-liquid critical point, if located.
    pub crit_lv: Option<SolidEnvelopePoint>,
    /// Vapor-liquid-solid critical end point, if located.
    pub crit_vls: Option<SolidEnvelopePoint>,
}

/// Compute phase compositions `(X, Y, Z_solid, Z*)` in a three-phase VLS system
/// (`solid_saturation::getCompositionThreePh`).
#[allow(clippy::type_complexity)]
pub fn get_composition_three_ph(
    z: &[f64],
    k: &[f64],
    beta: f64,
    beta_sol: f64,
    solid_idx: usize,
) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    let nc = z.len();
    if nc == 0 || k.len() != nc || solid_idx >= nc {
        return Err(Error::InvalidInput(
            "get_composition_three_ph dimension or solid index mismatch",
        ));
    }
    if !beta.is_finite() || !beta_sol.is_finite() || beta_sol >= 1.0 {
        return Err(Error::InvalidInput("invalid phase fractions"));
    }
    let mut z_star = z.to_vec();
    z_star[solid_idx] = z[solid_idx] - beta_sol;
    if z_star[solid_idx] <= 0.0 {
        return Err(Error::InvalidInput(
            "getCompositionThreePh: negative component fraction (solid fraction too big)",
        ));
    }
    let inv = 1.0 / (1.0 - beta_sol);
    for v in &mut z_star {
        *v *= inv;
    }
    let mut x = vec![0.0; nc];
    let mut y = vec![0.0; nc];
    for i in 0..nc {
        let denom = 1.0 - beta + beta * k[i];
        if !denom.is_finite() || denom == 0.0 {
            return Err(Error::InvalidInput("singular Rachford-Rice denominator"));
        }
        x[i] = z_star[i] / denom;
        y[i] = k[i] * x[i];
    }
    let mut z_sol = vec![0.0; nc];
    z_sol[solid_idx] = 1.0;
    Ok((x, y, z_sol, z_star))
}

fn pack_xvar_three_ph(
    mode: ThreePhaseMode,
    k: &[f64],
    t: f64,
    p: f64,
    beta: f64,
    beta_sol: f64,
) -> Result<Vec<f64>> {
    positive(t, "temperature")?;
    positive(p, "pressure")?;
    let nc = k.len();
    let mut xvar = Vec::with_capacity(nc + 3);
    for &ki in k {
        positive(ki, "K-value")?;
        xvar.push(ki.ln());
    }
    xvar.push(t.ln());
    xvar.push(p.ln());
    let last = match mode {
        ThreePhaseMode::Triple => 0.0,
        ThreePhaseMode::VarSolid => beta_sol,
        ThreePhaseMode::VarFluid | ThreePhaseMode::VarFluidDummy => beta,
    };
    xvar.push(last);
    Ok(xvar)
}

fn unpack_xvar_three_ph(
    xvar: &[f64],
    mode: ThreePhaseMode,
    fixed_fraction: f64,
) -> (Vec<f64>, f64, f64, f64, f64) {
    let nc = xvar.len() - 3;
    let k: Vec<f64> = xvar[..nc].iter().map(|v| v.exp()).collect();
    let t = xvar[nc].exp();
    let p = xvar[nc + 1].exp();
    let (beta, beta_sol) = match mode {
        ThreePhaseMode::Triple => (fixed_fraction, 0.0),
        ThreePhaseMode::VarSolid => (fixed_fraction, xvar[nc + 2]),
        ThreePhaseMode::VarFluid | ThreePhaseMode::VarFluidDummy => (xvar[nc + 2], fixed_fraction),
    };
    (k, t, p, beta, beta_sol)
}

fn is_single_comp(z: &[f64]) -> bool {
    z.iter().filter(|&&v| v > 1.0e-12).count() == 1
}

/// Scalar Pegasus bracketing solver matching `nonlinear_solvers::bracketing_solver`
/// with `NS_PEGASUS`.
pub(crate) fn pegasus_bracket<F>(
    mut a: f64,
    mut b: f64,
    mut f: F,
    abs_tol: f64,
    max_iter: usize,
) -> Result<f64>
where
    F: FnMut(f64) -> Result<f64>,
{
    let mut fa = f(a)?;
    if fa.abs() <= abs_tol {
        return Ok(a);
    }
    let mut fb = f(b)?;
    if fb.abs() <= abs_tol {
        return Ok(b);
    }
    if fa * fb > 0.0 {
        return Err(Error::NotConverged(
            "bracketing solver requires opposite signs at endpoints",
        ));
    }
    for _ in 0..max_iter {
        if (b - a).abs() <= abs_tol * (1.0 + a.abs().max(b.abs())) {
            return Ok(0.5 * (a + b));
        }
        let denom = fb - fa;
        let mut c = if denom.abs() > f64::MIN_POSITIVE {
            b - fb * (b - a) / denom
        } else {
            0.5 * (a + b)
        };
        let margin = 1.0e-12 * (b - a).abs();
        if !c.is_finite() || c <= a.min(b) + margin || c >= a.max(b) - margin {
            c = 0.5 * (a + b);
        }
        let fc = f(c)?;
        if fc.abs() <= abs_tol {
            return Ok(c);
        }
        if fb * fc < 0.0 {
            a = b;
            fa = fb;
        } else {
            fa *= fb / (fb + fc);
        }
        b = c;
        fb = fc;
    }
    Err(Error::NotConverged(
        "Pegasus bracketing solver did not converge",
    ))
}

impl<M: FluidSolidModel> SolidEos<M> {
    /// Evaluate solid-fluid coexistence residual and analytic derivatives
    /// (`solid_saturation::satSolid`).
    pub fn sat_solid(
        &self,
        z: &[f64],
        z_solid: &[f64],
        temperature: f64,
        pressure: f64,
        beta_sol: f64,
        fluid_phase: Phase,
    ) -> Result<SolidFluidResidual> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.fluid().num_components();
        if z.len() != nc || z_solid.len() != nc {
            return Err(Error::InvalidInput("composition length mismatch"));
        }
        let is = self.dominant_component(z_solid)?;
        let mut z_star = z.to_vec();
        z_star[is] = z[is] - beta_sol;
        if z_star[is] <= 0.0 || beta_sol >= 1.0 {
            return Err(Error::InvalidInput(
                "satSolid: negative component fraction (solid fraction too big)",
            ));
        }
        let inv = 1.0 / (1.0 - beta_sol);
        for v in &mut z_star {
            *v *= inv;
        }
        let fug = self
            .fluid()
            .tp_fugacity(temperature, pressure, &z_star, fluid_phase, true)?;
        let sf = self.solid_gibbs_fugacity(temperature, pressure, is)?;

        let f = sf.ln_fugacity - fug.ln_phi[is] - z_star[is].ln();
        let df_dt = sf.dln_fugacity_dt - fug.dln_phi_dt.as_ref().unwrap()[is];
        let df_dp = sf.dln_fugacity_dp - fug.dln_phi_dp.as_ref().unwrap()[is];
        let lnfugn = fug.dln_phi_dn.as_ref().unwrap();

        let mut df_dbs = 0.0;
        let mut base_df_dbs = 0.0;
        let dz_is = (z_star[is] - 1.0) * inv;
        for j in 0..nc {
            let dz_exact = if j == is { dz_is } else { z_star[j] * inv };
            let dz_base = if j == is { dz_is } else { z_star[j] };
            df_dbs -= lnfugn[is * nc + j] * dz_exact;
            base_df_dbs -= lnfugn[is * nc + j] * dz_base;
        }
        df_dbs -= dz_is / z_star[is];
        base_df_dbs -= dz_is / z_star[is];

        Ok(SolidFluidResidual {
            f,
            df_dt,
            df_dp,
            df_dbeta_sol: df_dbs,
            baseline_df_dbeta_sol: base_df_dbs,
        })
    }

    /// Solve single-component solid-fluid equilibrium for temperature or pressure
    /// (`solid_saturation::solidFluidEqSingleComp`).
    ///
    /// Fixes upstream Fortran's `X(1) = log(p)` typo on `FixedTemperature` by
    /// properly initializing the scalar Newton unknown in both branches.
    pub fn solid_fluid_eq_single_comp(
        &self,
        z: &[f64],
        t_guess: f64,
        p_guess: f64,
        specification: SolidSaturationSpecification,
        phase: Phase,
    ) -> Result<SolidFluidSingleCompResult> {
        let nc = self.fluid().num_components();
        let is = self.dominant_component(z)?;
        let mut pure = vec![0.0; nc];
        pure[is] = 1.0;

        let (t_min_eos, t_max_eos) = self.temperature_bounds();
        let (p_min_eos, p_max_eos) = self.pressure_bounds();
        let (t_tr, p_tr) = self.triple_point(is).ok_or_else(|| {
            Error::UnsupportedDetail(format!(
                "no solid triple point available for {}",
                self.fluid().component_name(is)
            ))
        })?;
        let (t_min, t_max, p_min, p_max) = if phase == Phase::Vapor {
            (t_min_eos, t_tr, p_min_eos, p_tr)
        } else {
            (t_tr, t_max_eos, p_tr, p_max_eos)
        };

        let (fixed_is_p, fixed_val, mut x, x_min, x_max) = match specification {
            SolidSaturationSpecification::FixedPressure(p_spec) => {
                if p_spec > p_max * (1.0 + 1.0e-9) || p_spec < p_min * (1.0 - 1.0e-9) {
                    return Err(Error::InvalidInput(
                        "solidFluidEqSingleComp: pressure specification out of range",
                    ));
                }
                let t0 = if !t_guess.is_finite() || t_guess > t_max || t_guess < t_min {
                    if phase == Phase::Vapor {
                        0.95 * t_max
                    } else {
                        1.05 * t_min
                    }
                } else {
                    t_guess
                };
                // Allow slight margin around triple point for boundary evaluation.
                let lo = (t_min * 0.999999).max(t_min_eos);
                let hi = (t_max * 1.000001).min(t_max_eos);
                (true, p_spec, t0.ln(), lo.ln(), hi.ln())
            }
            SolidSaturationSpecification::FixedTemperature(t_spec) => {
                if t_spec > t_max * (1.0 + 1.0e-9) || t_spec < t_min * (1.0 - 1.0e-9) {
                    return Err(Error::InvalidInput(
                        "solidFluidEqSingleComp: temperature specification out of range",
                    ));
                }
                let p0 = if !p_guess.is_finite() || p_guess > p_max || p_guess < p_min {
                    if phase == Phase::Vapor {
                        0.95 * p_max
                    } else {
                        1.05 * p_min
                    }
                } else {
                    p_guess
                };
                let lo = (p_min * 0.999999).max(p_min_eos);
                let hi = (p_max * 1.000001).min(p_max_eos);
                (false, t_spec, p0.ln(), lo.ln(), hi.ln())
            }
        };

        for iter in 1..=200 {
            let (t, p) = if fixed_is_p {
                (x.exp(), fixed_val)
            } else {
                (fixed_val, x.exp())
            };
            let fl = self.fluid().tp_fugacity(t, p, &pure, phase, true)?;
            let sf = self.solid_gibbs_fugacity(t, p, is)?;
            let f = fl.ln_phi[is] - sf.ln_fugacity;
            let df_dt = fl.dln_phi_dt.as_ref().unwrap()[is] - sf.dln_fugacity_dt;
            let df_dp = fl.dln_phi_dp.as_ref().unwrap()[is] - sf.dln_fugacity_dp;
            let dt_dp = -df_dp / df_dt;
            if f.abs() < 1.0e-12 {
                return Ok(SolidFluidSingleCompResult {
                    temperature: t,
                    pressure: p,
                    vapor: pure.clone(),
                    liquid: pure,
                    dt_dp,
                    residual: f,
                    iterations: iter,
                });
            }
            let jac = if fixed_is_p { t * df_dt } else { p * df_dp };
            if !jac.is_finite() || jac.abs() < f64::MIN_POSITIVE {
                return Err(Error::NotConverged(
                    "singular Jacobian in solidFluidEqSingleComp",
                ));
            }
            let mut dx = (-f / jac).clamp(-0.5, 0.5);
            if x + dx < x_min {
                dx = 0.5 * (x_min - x);
            } else if x + dx > x_max {
                dx = 0.5 * (x_max - x);
            }
            // Backtracking line search
            let mut alpha = 1.0;
            let mut updated = false;
            for _ in 0..6 {
                let x_cand = (x + alpha * dx).clamp(x_min, x_max);
                let (tc, pc) = if fixed_is_p {
                    (x_cand.exp(), fixed_val)
                } else {
                    (fixed_val, x_cand.exp())
                };
                if let (Ok(fl_c), Ok(sf_c)) = (
                    self.fluid().tp_fugacity(tc, pc, &pure, phase, false),
                    self.solid_gibbs_fugacity(tc, pc, is),
                ) && (fl_c.ln_phi[is] - sf_c.ln_fugacity).abs() < f.abs()
                {
                    x = x_cand;
                    updated = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !updated {
                x = (x + 0.25 * dx).clamp(x_min, x_max);
            }
        }
        Err(Error::NotConverged(
            "solidFluidEqSingleComp did not converge",
        ))
    }

    /// Solve a multicomponent (or pure) point on the solid-fluid coexistence line
    /// at fixed temperature or fixed pressure (`solid_saturation::solidPointOnEnvelope`).
    #[allow(clippy::too_many_arguments)]
    pub fn solid_point_on_envelope(
        &self,
        z: &[f64],
        t_guess: f64,
        p_guess: f64,
        fluid_phase: Phase,
        beta_sol: f64,
        solid_idx: usize,
        specification: SolidSaturationSpecification,
    ) -> Result<SolidSaturation> {
        positive(t_guess, "temperature guess")?;
        positive(p_guess, "pressure guess")?;
        let nc = self.fluid().num_components();
        let mut z_solid = vec![0.0; nc];
        if solid_idx >= nc {
            return Err(Error::InvalidInput("solid component index out of bounds"));
        }
        z_solid[solid_idx] = 1.0;
        let (t_min, t_max) = self.temperature_bounds();
        let (p_min, p_max) = self.pressure_bounds();

        let (s_idx, ln_spec) = match specification {
            SolidSaturationSpecification::FixedTemperature(t) => {
                positive(t, "fixed temperature")?;
                (0usize, t.ln())
            }
            SolidSaturationSpecification::FixedPressure(p) => {
                positive(p, "fixed pressure")?;
                (1usize, p.ln())
            }
        };
        let mut x = [t_guess.ln(), p_guess.ln()];
        x[s_idx] = ln_spec;

        for iter in 1..=200 {
            let t = x[0].exp();
            let p = x[1].exp();
            let res = self.sat_solid(z, &z_solid, t, p, beta_sol, fluid_phase)?;
            let f0 = res.f;
            let f1 = x[s_idx] - ln_spec;
            let norm = f0.abs().max(f1.abs());
            if norm < 1.0e-10 {
                if t <= t_min || t >= t_max || p <= p_min || p >= p_max {
                    return Err(Error::NotConverged(
                        "solidPointOnEnvelope converged outside T/P bounds",
                    ));
                }
                return Ok(SolidSaturation {
                    temperature: t,
                    pressure: p,
                    residual: f0,
                    iterations: iter,
                });
            }
            let mut jac = [
                t * res.df_dt,
                p * res.df_dp,
                if s_idx == 0 { 1.0 } else { 0.0 },
                if s_idx == 1 { 1.0 } else { 0.0 },
            ];
            let mut dx = [-f0, -f1];
            solve_linear_in_place(&mut jac, &mut dx)?;
            let max_step = dx[0].abs().max(dx[1].abs());
            let mut scale = if max_step > 0.5 { 0.5 / max_step } else { 1.0 };
            let mut accepted = false;
            for _ in 0..8 {
                let xc = [x[0] + scale * dx[0], x[1] + scale * dx[1]];
                let tc = xc[0].exp();
                let pc = xc[1].exp();
                if tc > 0.0
                    && pc > 0.0
                    && let Ok(rc) = self.sat_solid(z, &z_solid, tc, pc, beta_sol, fluid_phase)
                {
                    let cn = rc.f.abs().max((xc[s_idx] - ln_spec).abs());
                    if cn < norm || scale < 1.0e-3 {
                        x = xc;
                        accepted = true;
                        break;
                    }
                }
                scale *= 0.5;
            }
            if !accepted {
                x = [x[0] + 0.1 * dx[0], x[1] + 0.1 * dx[1]];
            }
        }
        Err(Error::NotConverged("solidPointOnEnvelope did not converge"))
    }

    /// Compute sensitivities `[d(ln T)/ds, d(ln P)/ds]` and extrapolate along a
    /// solid-fluid line (`solid_saturation::newton_extrapolate_solid`).
    ///
    /// `spec_is_pressure = true` selects `s = ln P`, `false` selects `s = ln T`.
    #[allow(clippy::too_many_arguments)]
    pub fn newton_extrapolate_solid(
        &self,
        z: &[f64],
        temperature: f64,
        pressure: f64,
        beta_sol: f64,
        fluid_phase: Phase,
        solid_idx: usize,
        spec_is_pressure: bool,
        dln_s: f64,
    ) -> Result<SolidExtrapolation> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.fluid().num_components();
        let mut z_solid = vec![0.0; nc];
        if solid_idx >= nc {
            return Err(Error::InvalidInput("solid component index out of bounds"));
        }
        z_solid[solid_idx] = 1.0;
        let res = self.sat_solid(z, &z_solid, temperature, pressure, beta_sol, fluid_phase)?;
        let s_idx = usize::from(spec_is_pressure);
        let mut jac = [
            temperature * res.df_dt,
            pressure * res.df_dp,
            if s_idx == 0 { 1.0 } else { 0.0 },
            if s_idx == 1 { 1.0 } else { 0.0 },
        ];
        let mut dx_ds = [0.0, 1.0];
        solve_linear_in_place(&mut jac, &mut dx_ds)?;
        let ln_t = temperature.ln() + dx_ds[0] * dln_s;
        let ln_p = pressure.ln() + dx_ds[1] * dln_s;
        Ok(SolidExtrapolation {
            temperature: ln_t.exp(),
            pressure: ln_p.exp(),
            dx_ds,
        })
    }

    /// Residual vector `G` (length `nc + 3`) of the three-phase VLS Newton system
    /// (`solid_saturation::sat_fun_newton_threePh`).
    #[allow(clippy::too_many_arguments)]
    pub fn sat_fun_newton_three_ph(
        &self,
        z: &[f64],
        xvar: &[f64],
        fixed_fraction: f64,
        spec: ThreePhaseSpec,
        mode: ThreePhaseMode,
        solid_idx: usize,
    ) -> Result<Vec<f64>> {
        let nc = self.fluid().num_components();
        if z.len() != nc || xvar.len() != nc + 3 {
            return Err(Error::InvalidInput("three-phase vector dimension mismatch"));
        }
        let s = spec.variable_index(nc)?;
        let ln_s = spec.value();
        let (k, t, p, beta, beta_sol) = unpack_xvar_three_ph(xvar, mode, fixed_fraction);
        let (x, y, _z_sol, _z_star) = get_composition_three_ph(z, &k, beta, beta_sol, solid_idx)?;

        let fl = self.fluid().tp_fugacity(t, p, &x, Phase::Liquid, false)?;
        let fv = self.fluid().tp_fugacity(t, p, &y, Phase::Vapor, false)?;
        let sf = self.solid_gibbs_fugacity(t, p, solid_idx)?;

        let mut g = vec![0.0; nc + 3];
        for i in 0..nc {
            g[i] = if z[i] > 0.0 {
                xvar[i] + fv.ln_phi[i] - fl.ln_phi[i]
            } else {
                xvar[i]
            };
        }
        g[nc] = y.iter().zip(&x).map(|(yi, xi)| yi - xi).sum();
        g[nc + 1] = if mode == ThreePhaseMode::Triple {
            xvar[nc + 2]
        } else {
            xvar[s] - ln_s
        };
        g[nc + 2] = if beta > 0.5 {
            fv.ln_phi[solid_idx] + y[solid_idx].ln() - sf.ln_fugacity
        } else {
            fl.ln_phi[solid_idx] + x[solid_idx].ln() - sf.ln_fugacity
        };
        Ok(g)
    }

    /// Analytic `(nc + 3) x (nc + 3)` row-major Jacobian of the three-phase VLS
    /// Newton system (`solid_saturation::sat_diff_newton_threePh`).
    #[allow(clippy::too_many_arguments)]
    pub fn sat_diff_newton_three_ph(
        &self,
        z: &[f64],
        xvar: &[f64],
        fixed_fraction: f64,
        spec: ThreePhaseSpec,
        mode: ThreePhaseMode,
        solid_idx: usize,
    ) -> Result<Vec<f64>> {
        let nc = self.fluid().num_components();
        if z.len() != nc || xvar.len() != nc + 3 {
            return Err(Error::InvalidInput("three-phase vector dimension mismatch"));
        }
        let dim = nc + 3;
        let calc_solid = mode != ThreePhaseMode::VarFluidDummy;
        let eff_mode = if mode == ThreePhaseMode::VarFluidDummy {
            ThreePhaseMode::VarFluid
        } else {
            mode
        };
        let s = spec.variable_index(nc)?;
        let (k, t, p, beta, beta_sol) = unpack_xvar_three_ph(xvar, eff_mode, fixed_fraction);
        let (x, y, _z_sol, z_star) = get_composition_three_ph(z, &k, beta, beta_sol, solid_idx)?;

        let fl = self.fluid().tp_fugacity(t, p, &x, Phase::Liquid, true)?;
        let fv = self.fluid().tp_fugacity(t, p, &y, Phase::Vapor, true)?;
        let (lnfugst, lnfugsp) = if calc_solid {
            let sf = self.solid_gibbs_fugacity(t, p, solid_idx)?;
            (sf.dln_fugacity_dt, sf.dln_fugacity_dp)
        } else {
            (0.0, 0.0)
        };

        let lnfugtl = fl.dln_phi_dt.as_ref().unwrap();
        let lnfugpl = fl.dln_phi_dp.as_ref().unwrap();
        let lnfugnl = fl.dln_phi_dn.as_ref().unwrap();
        let lnfugtv = fv.dln_phi_dt.as_ref().unwrap();
        let lnfugpv = fv.dln_phi_dp.as_ref().unwrap();
        let lnfugnv = fv.dln_phi_dn.as_ref().unwrap();

        let mut jac = vec![0.0; dim * dim];
        for i in 0..nc {
            if z[i] > 0.0 {
                jac[i * dim + nc] = t * (lnfugtv[i] - lnfugtl[i]);
                jac[i * dim + nc + 1] = p * (lnfugpv[i] - lnfugpl[i]);
                for j in 0..nc {
                    if z[j] > 0.0 {
                        jac[i * dim + j] = ((1.0 - beta) * lnfugnv[i * nc + j]
                            + beta * lnfugnl[i * nc + j])
                            * x[j]
                            * y[j]
                            / z_star[j];
                    }
                }
            }
            jac[i * dim + i] += 1.0;
        }

        // Row nc: sum(Y - X)
        for i in 0..nc {
            if z[i] > 0.0 {
                jac[nc * dim + i] = x[i] * y[i] / z_star[i];
            }
        }

        // Row nc + 1: specification
        if eff_mode == ThreePhaseMode::Triple {
            jac[(nc + 1) * dim + nc + 2] = 1.0;
        } else {
            jac[(nc + 1) * dim + s] = 1.0;
        }

        // Row nc + 2: solid fugacity equality
        if beta > 0.5 {
            for j in 0..nc {
                if z[j] > 0.0 {
                    let mut val = lnfugnv[solid_idx * nc + j];
                    if j == solid_idx {
                        val += 1.0 / y[solid_idx];
                    }
                    jac[(nc + 2) * dim + j] = val * (1.0 - beta) * x[j] * y[j] / z_star[j];
                }
            }
            jac[(nc + 2) * dim + nc] = t * (lnfugtv[solid_idx] - lnfugst);
            jac[(nc + 2) * dim + nc + 1] = p * (lnfugpv[solid_idx] - lnfugsp);
        } else {
            for j in 0..nc {
                if z[j] > 0.0 {
                    let mut val = lnfugnl[solid_idx * nc + j];
                    if j == solid_idx {
                        val += 1.0 / x[solid_idx];
                    }
                    jac[(nc + 2) * dim + j] = -val * beta * x[j] * y[j] / z_star[j];
                }
            }
            jac[(nc + 2) * dim + nc] = t * (lnfugtl[solid_idx] - lnfugst);
            jac[(nc + 2) * dim + nc + 1] = p * (lnfugpl[solid_idx] - lnfugsp);
        }

        // Column nc + 2: derivative w.r.t. beta_sol (VarSolid) or beta (VarFluid)
        if eff_mode != ThreePhaseMode::Triple {
            let mut dx_db = vec![0.0; nc];
            let mut dy_db = vec![0.0; nc];
            match eff_mode {
                ThreePhaseMode::VarSolid => {
                    let inv = 1.0 / (1.0 - beta_sol);
                    for j in 0..nc {
                        dx_db[j] = x[j] * inv;
                        dy_db[j] = y[j] * inv;
                    }
                    dx_db[solid_idx] *= 1.0 - 1.0 / z_star[solid_idx];
                    dy_db[solid_idx] *= 1.0 - 1.0 / z_star[solid_idx];
                }
                ThreePhaseMode::VarFluid => {
                    for j in 0..nc {
                        if z[j] > 0.0 {
                            let c = -(y[j] - x[j]) / z_star[j];
                            dx_db[j] = x[j] * c;
                            dy_db[j] = y[j] * c;
                        }
                    }
                }
                ThreePhaseMode::Triple | ThreePhaseMode::VarFluidDummy => {}
            }
            for i in 0..nc {
                if z[i] > 0.0 {
                    let mut v = 0.0;
                    for j in 0..nc {
                        v += lnfugnv[i * nc + j] * dy_db[j] - lnfugnl[i * nc + j] * dx_db[j];
                    }
                    jac[i * dim + nc + 2] = v;
                }
            }
            jac[nc * dim + nc + 2] = dy_db.iter().zip(&dx_db).map(|(a, b)| a - b).sum();
            if beta > 0.5 {
                let mut v = dy_db[solid_idx] / y[solid_idx];
                for j in 0..nc {
                    v += lnfugnv[solid_idx * nc + j] * dy_db[j];
                }
                jac[(nc + 2) * dim + nc + 2] = v;
            } else {
                let mut v = dx_db[solid_idx] / x[solid_idx];
                for j in 0..nc {
                    v += lnfugnl[solid_idx * nc + j] * dx_db[j];
                }
                jac[(nc + 2) * dim + nc + 2] = v;
            }
        }
        Ok(jac)
    }

    /// Solve for a point on the three-phase VLS line or triple point
    /// (`solid_saturation::solidPointOnEnvelopeThreePh`).
    #[allow(clippy::too_many_arguments)]
    pub fn solid_point_on_envelope_three_ph(
        &self,
        z: &[f64],
        k_init: &[f64],
        t_init: f64,
        p_init: f64,
        beta_init: f64,
        beta_sol_init: f64,
        solid_idx: usize,
        spec: ThreePhaseSpec,
        mode: ThreePhaseMode,
    ) -> Result<(ThreePhaseState, usize)> {
        let nc = self.fluid().num_components();
        let dim = nc + 3;
        let (t_min, t_max) = self.temperature_bounds();
        let (p_min, p_max) = self.pressure_bounds();
        let fixed_fraction = match mode {
            ThreePhaseMode::Triple | ThreePhaseMode::VarSolid => beta_init,
            ThreePhaseMode::VarFluid | ThreePhaseMode::VarFluidDummy => beta_sol_init,
        };
        let mut xvar = pack_xvar_three_ph(mode, k_init, t_init, p_init, beta_init, beta_sol_init)?;
        let mut x_min = vec![-1.0e100; dim];
        let mut x_max = vec![1.0e100; dim];
        x_min[nc] = t_min.ln();
        x_max[nc] = t_max.ln();
        x_min[nc + 1] = p_min.ln();
        x_max[nc + 1] = p_max.ln();
        match mode {
            ThreePhaseMode::Triple => {
                x_min[nc + 2] = -100.0;
                x_max[nc + 2] = 100.0;
            }
            ThreePhaseMode::VarSolid => {
                x_min[nc + 2] = 0.0;
                x_max[nc + 2] = z[solid_idx] * 0.999999;
            }
            ThreePhaseMode::VarFluid | ThreePhaseMode::VarFluidDummy => {
                x_min[nc + 2] = -1.0;
                x_max[nc + 2] = 2.0;
            }
        }
        // Clamp initial point inside bounds.
        for i in 0..dim {
            xvar[i] = xvar[i].clamp(x_min[i], x_max[i]);
        }

        for iter in 1..=200 {
            let g =
                self.sat_fun_newton_three_ph(z, &xvar, fixed_fraction, spec, mode, solid_idx)?;
            let norm = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            if norm < 1.0e-10 {
                let (k, t, p, beta, beta_sol) = unpack_xvar_three_ph(&xvar, mode, fixed_fraction);
                if t <= t_min || t >= t_max || p <= p_min || p >= p_max {
                    return Err(Error::NotConverged(
                        "solidPointOnEnvelopeThreePh converged at T/P boundary",
                    ));
                }
                let (x, y, z_solid, z_star) =
                    get_composition_three_ph(z, &k, beta, beta_sol, solid_idx)?;
                return Ok((
                    ThreePhaseState {
                        k,
                        temperature: t,
                        pressure: p,
                        beta,
                        beta_sol,
                        x,
                        y,
                        z_solid,
                        z_star,
                        residual: norm,
                    },
                    iter,
                ));
            }
            let mut jac =
                self.sat_diff_newton_three_ph(z, &xvar, fixed_fraction, spec, mode, solid_idx)?;
            let mut dx: Vec<f64> = g.iter().map(|v| -v).collect();
            solve_linear_in_place(&mut jac, &mut dx)?;

            // Limit step to stay within bounds (like limit_dx).
            let mut scale: f64 = 1.0;
            for i in 0..dim {
                if i == nc || i == nc + 1 {
                    if dx[i].abs() > 0.5 {
                        scale = scale.min(0.5 / dx[i].abs());
                    }
                } else if i < nc && dx[i].abs() > 2.5 {
                    scale = scale.min(2.5 / dx[i].abs());
                }
                if xvar[i] + scale * dx[i] < x_min[i] && dx[i] < 0.0 {
                    scale = scale.min((x_min[i] - xvar[i]) / dx[i]);
                } else if xvar[i] + scale * dx[i] > x_max[i] && dx[i] > 0.0 {
                    scale = scale.min((x_max[i] - xvar[i]) / dx[i]);
                }
            }

            let mut alpha = scale;
            let mut accepted = false;
            for _ in 0..8 {
                let cand: Vec<f64> = xvar
                    .iter()
                    .zip(&dx)
                    .enumerate()
                    .map(|(i, (&xi, &dxi))| (xi + alpha * dxi).clamp(x_min[i], x_max[i]))
                    .collect();
                if let Ok(gc) =
                    self.sat_fun_newton_three_ph(z, &cand, fixed_fraction, spec, mode, solid_idx)
                {
                    let cn = gc.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                    if cn < norm || alpha < 1.0e-3 {
                        xvar = cand;
                        accepted = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !accepted {
                for i in 0..dim {
                    xvar[i] = (xvar[i] + 0.1 * scale * dx[i]).clamp(x_min[i], x_max[i]);
                }
            }
        }
        Err(Error::NotConverged(
            "solidPointOnEnvelopeThreePh did not converge",
        ))
    }

    /// Compute tangent sensitivities and extrapolate along a three-phase VLS line
    /// (`solid_saturation::newton_extrapolate_threePh`).
    ///
    /// Returns `(extrapolated_state, dx_ds, applied_dln_s)`.
    #[allow(clippy::too_many_arguments)]
    pub fn newton_extrapolate_three_ph(
        &self,
        z: &[f64],
        k: &[f64],
        temperature: f64,
        pressure: f64,
        beta: f64,
        beta_sol: f64,
        solid_idx: usize,
        spec: ThreePhaseSpec,
        mut dln_s: f64,
        mode: ThreePhaseMode,
        dln_s_max: Option<f64>,
    ) -> Result<(ThreePhaseState, Vec<f64>, f64)> {
        if mode == ThreePhaseMode::Triple {
            return Err(Error::InvalidInput(
                "newton_extrapolate_three_ph requires VarSolid or VarFluid mode",
            ));
        }
        let nc = self.fluid().num_components();
        let dim = nc + 3;
        let fixed_fraction = match mode {
            ThreePhaseMode::VarSolid => beta,
            ThreePhaseMode::VarFluid | ThreePhaseMode::VarFluidDummy => beta_sol,
            ThreePhaseMode::Triple => unreachable!(),
        };
        let mut xvar = pack_xvar_three_ph(mode, k, temperature, pressure, beta, beta_sol)?;
        let mut jac =
            self.sat_diff_newton_three_ph(z, &xvar, fixed_fraction, spec, mode, solid_idx)?;
        let mut dx_ds = vec![0.0; dim];
        dx_ds[nc + 1] = 1.0;
        solve_linear_in_place(&mut jac, &mut dx_ds)?;

        let mut dx: Vec<f64> = dx_ds.iter().map(|&v| v * dln_s).collect();
        if let Some(max_step) = dln_s_max {
            let imax = dx
                .iter()
                .enumerate()
                .max_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs()))
                .map(|(i, _)| i)
                .unwrap_or(0);
            if dx[imax].abs() > max_step && dx_ds[imax].abs() > 0.0 {
                dln_s = dln_s.signum() * max_step / dx_ds[imax].abs();
                for i in 0..dim {
                    dx[i] = dx_ds[i] * dln_s;
                }
            }
            if mode == ThreePhaseMode::VarSolid
                && dx[nc + 2] > 0.999999 * z[solid_idx] - xvar[nc + 2]
            {
                dx[nc + 2] = 0.0;
            }
        } else {
            if mode == ThreePhaseMode::VarSolid
                && dx[nc + 2] > 0.999999 * z[solid_idx] - xvar[nc + 2]
                && dx[nc + 2] > 1.0e-25
            {
                let scaling = (0.9999999 * z[solid_idx] - xvar[nc + 2]) / dx[nc + 2];
                for v in &mut dx {
                    *v *= scaling;
                }
            }
            if dx[nc + 2].abs() > 0.05 {
                let scaling = 0.05 / dx[nc + 2].abs();
                for v in &mut dx {
                    *v *= scaling;
                }
            }
        }

        for i in 0..dim {
            xvar[i] += dx[i];
        }
        let (k_new, t_new, p_new, beta_new, beta_sol_new) =
            unpack_xvar_three_ph(&xvar, mode, fixed_fraction);
        let (x, y, z_solid, z_star) =
            get_composition_three_ph(z, &k_new, beta_new, beta_sol_new, solid_idx)?;
        Ok((
            ThreePhaseState {
                k: k_new,
                temperature: t_new,
                pressure: p_new,
                beta: beta_new,
                beta_sol: beta_sol_new,
                x,
                y,
                z_solid,
                z_star,
                residual: 0.0,
            },
            dx_ds,
            dln_s,
        ))
    }

    /// Differentials along a three-phase line (`solid_saturation::tripleLineDiff`).
    pub fn triple_line_diff(
        &self,
        z: &[f64],
        k: &[f64],
        temperature: f64,
        pressure: f64,
        beta: f64,
        solid_idx: usize,
    ) -> Result<TripleLineDifferentials> {
        let nc = self.fluid().num_components();
        let (_, dx_ds, _) = self.newton_extrapolate_three_ph(
            z,
            k,
            temperature,
            pressure,
            beta,
            0.0,
            solid_idx,
            ThreePhaseSpec::LogP(pressure.ln()),
            0.0,
            ThreePhaseMode::VarFluid,
            None,
        )?;
        let dln_k_dlnp = &dx_ds[..nc];
        let dlnt_dlnp = dx_ds[nc];
        let dbeta_dlnp = dx_ds[nc + 2];

        let mut x = vec![0.0; nc];
        let mut y = vec![0.0; nc];
        let mut dng_dlnp = vec![0.0; nc];
        for i in 0..nc {
            let denom = 1.0 - beta + beta * k[i];
            x[i] = z[i] / denom;
            y[i] = k[i] * x[i];
            let dx_dbeta = -x[i] * (k[i] - 1.0) / denom;
            let dy_dlnk = -k[i] * y[i] * beta / denom + y[i];
            let dy_dbeta = k[i] * dx_dbeta;
            dng_dlnp[i] =
                dbeta_dlnp * y[i] + beta * dy_dlnk * dln_k_dlnp[i] + beta * dy_dbeta * dbeta_dlnp;
        }
        let db_dbs = (x[solid_idx] - 1.0) / (y[solid_idx] - x[solid_idx]);
        let dng_dbs: Vec<f64> = y.iter().map(|&yi| yi * db_dbs).collect();
        let dnl_dbs: Vec<f64> = x.iter().map(|&xi| xi * (-db_dbs - 1.0)).collect();
        Ok(TripleLineDifferentials {
            dbeta_dlnp,
            dlnt_dlnp,
            dng_dlnp,
            db_dbs,
            dng_dbs,
            dnl_dbs,
        })
    }

    /// Locate the point where the gas-liquid saturation curve meets the VLS triple
    /// line/area (`solid_saturation::tripleAreaEdge`).
    ///
    /// `lower = true` locates the lower-pressure (dew / `beta = 1`) endpoint;
    /// `lower = false` locates the upper-pressure (bubble / `beta = 0`) endpoint.
    pub fn triple_area_edge(
        &self,
        z: &[f64],
        solid_idx: usize,
        lower: bool,
    ) -> Result<TripleAreaEdge> {
        let nc = self.fluid().num_components();
        if z.len() != nc || solid_idx >= nc {
            return Err(Error::InvalidInput(
                "tripleAreaEdge input dimension mismatch",
            ));
        }
        let (t_tr0, p_tr0) = self.triple_point(solid_idx).ok_or_else(|| {
            Error::UnsupportedDetail(format!(
                "no solid triple point for {}",
                self.fluid().component_name(solid_idx)
            ))
        })?;
        if is_single_comp(z) {
            if z[solid_idx] < 0.5 {
                return Err(Error::InvalidInput(
                    "single-component feed does not match solid component",
                ));
            }
            return Ok(TripleAreaEdge {
                temperature: t_tr0,
                pressure: p_tr0,
                k: vec![1.0; nc],
                beta_gas: if lower { 1.0 } else { 0.0 },
            });
        }

        let (p_init, x_init, y_init, beta_gas) = if lower {
            let dew = self.fluid().dew_pressure(t_tr0, z)?;
            (dew.pressure, dew.liquid, dew.vapor, 1.0)
        } else {
            match self.fluid().bubble_pressure(t_tr0, z) {
                Ok(bub) => (bub.pressure, bub.liquid, bub.vapor, 0.0),
                Err(_) => {
                    let flash = self.fluid().two_phase_tp_flash(t_tr0, 200.0e5, z)?;
                    if flash.phase != FlashPhase::TwoPhase {
                        return Err(Error::NotConverged(
                            "tripleAreaEdge upper branch did not find two-phase seed",
                        ));
                    }
                    (200.0e5, flash.liquid, flash.vapor, flash.vapor_fraction)
                }
            }
        };

        let fv = self
            .fluid()
            .tp_fugacity(t_tr0, p_init, &y_init, Phase::Vapor, false)?;
        let fl = self
            .fluid()
            .tp_fugacity(t_tr0, p_init, &x_init, Phase::Liquid, false)?;
        let k_init: Vec<f64> = fl
            .ln_phi
            .iter()
            .zip(&fv.ln_phi)
            .map(|(l, v)| (l - v).exp())
            .collect();
        let (st, _) = self.solid_point_on_envelope_three_ph(
            z,
            &k_init,
            t_tr0,
            p_init,
            beta_gas,
            0.0,
            solid_idx,
            ThreePhaseSpec::LogT(0.0),
            ThreePhaseMode::Triple,
        )?;
        Ok(TripleAreaEdge {
            temperature: st.temperature,
            pressure: st.pressure,
            k: st.k,
            beta_gas,
        })
    }

    /// Solve for the temperature and fluid compositions along the three-phase VLS
    /// line at prescribed pressure `p_spec` (`solid_saturation::threePhaseLineTemperature`).
    pub fn three_phase_line_temperature(
        &self,
        p_spec: f64,
        z: &[f64],
        solid_idx: usize,
    ) -> Result<ThreePhaseLinePoint> {
        positive(p_spec, "pressure specification")?;
        let nc = self.fluid().num_components();
        if solid_idx >= nc {
            return Err(Error::InvalidInput("solid component index out of bounds"));
        }
        let edge_lo = self.triple_area_edge(z, solid_idx, true)?;
        if p_spec < edge_lo.pressure {
            return Err(Error::InvalidInput(
                "pressure is below lower triple-line edge",
            ));
        }
        let p_tr2 = self
            .triple_area_edge(z, solid_idx, false)
            .map(|e| e.pressure)
            .unwrap_or(1.0e8);
        if p_spec > p_tr2 {
            return Err(Error::InvalidInput(
                "pressure is above upper triple-line edge",
            ));
        }

        let ln_p_spec = p_spec.ln();
        let mut t = edge_lo.temperature;
        let mut p = edge_lo.pressure;
        let mut k = edge_lo.k;
        let mut beta = 1.0;
        let mut dln_s = ln_p_spec - p.ln();

        for _ in 0..200 {
            if dln_s.abs() <= 1.0e-13 {
                break;
            }
            let (ext, _, _) = self.newton_extrapolate_three_ph(
                z,
                &k,
                t,
                p,
                beta,
                0.0,
                solid_idx,
                ThreePhaseSpec::LogP(ln_p_spec),
                dln_s,
                ThreePhaseMode::VarFluid,
                Some(0.15),
            )?;
            let step_ln_p = if (ln_p_spec - ext.pressure.ln()).abs() < 1.0e-12
                || (dln_s > 0.0 && ext.pressure > p_spec)
                || (dln_s < 0.0 && ext.pressure < p_spec)
            {
                ln_p_spec
            } else {
                ext.pressure.ln()
            };
            let (st, _) = self.solid_point_on_envelope_three_ph(
                z,
                &ext.k,
                ext.temperature,
                step_ln_p.exp(),
                ext.beta,
                0.0,
                solid_idx,
                ThreePhaseSpec::LogP(step_ln_p),
                ThreePhaseMode::VarFluid,
            )?;
            t = st.temperature;
            p = st.pressure;
            k = st.k;
            beta = st.beta;
            dln_s = ln_p_spec - p.ln();
        }
        if (ln_p_spec - p.ln()).abs() > 1.0e-9 {
            return Err(Error::NotConverged(
                "threePhaseLineTemperature did not reach target pressure",
            ));
        }
        let mut x = vec![0.0; nc];
        let mut y = vec![0.0; nc];
        for i in 0..nc {
            x[i] = z[i] / (1.0 - beta + beta * k[i]);
            y[i] = k[i] * x[i];
        }
        Ok(ThreePhaseLinePoint {
            temperature: t,
            pressure: p,
            beta,
            x,
            y,
            k,
        })
    }

    /// Evaluate the critical end-point fugacity residual `ln phi^S - ln phi^crit[is] - ln(Z*[is])`
    /// as a function of `beta_sol` (`solid_saturation::criticalError`).
    fn critical_error(
        &self,
        z: &[f64],
        beta_sol: f64,
        solid_idx: usize,
    ) -> Result<(f64, f64, f64, f64)> {
        let mut z_star = z.to_vec();
        z_star[solid_idx] = z[solid_idx] - beta_sol;
        if z_star[solid_idx] <= 0.0 || beta_sol >= 1.0 {
            return Err(Error::InvalidInput("solid fraction out of range"));
        }
        let inv = 1.0 / (1.0 - beta_sol);
        for v in &mut z_star {
            *v *= inv;
        }
        let (t_crit, v_crit, p_crit) = self.fluid().mixture_critical_point(&z_star)?;
        let tvn = self.fluid().tvn_thermo(t_crit, v_crit, &z_star, false)?;
        let sf = self.solid_gibbs_fugacity(t_crit, p_crit, solid_idx)?;
        // tvn.ln_fugacity[is] = ln(f_is) = ln(phi_is * z_star[is] * P), so
        // ln(phi_is) + ln(z_star[is]) = ln_fugacity[is] - ln(P).
        let fun = sf.ln_fugacity - (tvn.ln_fugacity[solid_idx] - p_crit.ln());
        Ok((fun, t_crit, v_crit, p_crit))
    }

    /// Locate the critical end point (`V = L + S`) terminating a three-phase line
    /// (`solid_saturation::threePhaseCriticalPoint`).
    pub fn three_phase_critical_point(
        &self,
        z: &[f64],
        beta_sol_guess: f64,
        solid_idx: usize,
    ) -> Result<ThreePhaseCriticalPoint> {
        let nc = self.fluid().num_components();
        if z.len() != nc || solid_idx >= nc {
            return Err(Error::InvalidInput(
                "threePhaseCriticalPoint index out of bounds",
            ));
        }
        let beta_lo = (beta_sol_guess - 0.05).max(0.0);
        let (fun_lo, _, _, _) = self.critical_error(z, beta_lo, solid_idx)?;
        let n_beta = 25usize;
        let dbeta = (z[solid_idx] * (1.0 - 1.0e-7) - beta_sol_guess) / (n_beta - 1) as f64;
        let mut bracket_hi = None;
        for i in 0..n_beta {
            let b = beta_sol_guess + dbeta * i as f64;
            if b <= beta_lo || b >= z[solid_idx] {
                continue;
            }
            if let Ok((fun_hi, _, _, _)) = self.critical_error(z, b, solid_idx)
                && fun_lo * fun_hi <= 0.0
            {
                bracket_hi = Some(b);
                break;
            }
        }
        let beta_hi = bracket_hi.ok_or(Error::NotConverged(
            "unable to bracket three-phase critical point",
        ))?;
        let beta_sol = pegasus_bracket(
            beta_lo,
            beta_hi,
            |b| Ok(self.critical_error(z, b, solid_idx)?.0),
            1.0e-9,
            200,
        )?;
        let (_, t_crit, v_crit, p_crit) = self.critical_error(z, beta_sol, solid_idx)?;
        Ok(ThreePhaseCriticalPoint {
            temperature: t_crit,
            pressure: p_crit,
            volume: v_crit,
            beta_sol,
        })
    }

    /// Test whether a three-phase state is approaching a critical end point (`max |K - 1| < 5e-4`)
    /// and if so refine the critical end point (`solid_saturation::isCriticalThreePhase`).
    ///
    /// Fixes upstream Fortran's inverted `if (ierr /= 0)` check.
    pub fn is_critical_three_phase(
        &self,
        z: &[f64],
        k: &[f64],
        beta_sol: f64,
        solid_idx: usize,
    ) -> Option<ThreePhaseCriticalPoint> {
        let k1max = k.iter().map(|&ki| (ki - 1.0).abs()).fold(0.0_f64, f64::max);
        if k1max < 5.0e-4 {
            self.three_phase_critical_point(z, beta_sol, solid_idx).ok()
        } else {
            None
        }
    }

    /// Solve for the pressure and temperature on the zero-liquid three-phase line
    /// with fixed solid fraction `beta_sol_fix` (`solid_saturation::solveForZeroBeta`).
    ///
    /// Fixes upstream Fortran's uninitialized `param(2*nc+3) = betaSol` bug.
    #[allow(clippy::too_many_arguments)]
    pub fn solve_for_zero_beta(
        &self,
        z: &[f64],
        p0: f64,
        p1: f64,
        t_guess: f64,
        k_tr: &[f64],
        beta_sol_fix: f64,
        solid_idx: usize,
    ) -> Result<ThreePhaseState> {
        positive(p0, "p0")?;
        positive(p1, "p1")?;
        let p_sol = pegasus_bracket(
            p0,
            p1,
            |p_val| {
                let (st, _) = self.solid_point_on_envelope_three_ph(
                    z,
                    k_tr,
                    t_guess,
                    p_val,
                    1.0,
                    0.0,
                    solid_idx,
                    ThreePhaseSpec::LogP(p_val.ln()),
                    ThreePhaseMode::VarSolid,
                )?;
                Ok(beta_sol_fix - st.beta_sol)
            },
            1.0e-8,
            200,
        )?;
        let (st, _) = self.solid_point_on_envelope_three_ph(
            z,
            k_tr,
            t_guess,
            p_sol,
            1.0,
            beta_sol_fix,
            solid_idx,
            ThreePhaseSpec::LogP(p_sol.ln()),
            ThreePhaseMode::VarSolid,
        )?;
        Ok(st)
    }

    /// Evaluate `(e, s, v)` for a VLS envelope point (`solid_saturation::getESV`).
    #[allow(clippy::too_many_arguments)]
    pub fn get_esv(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        beta: f64,
        beta_sol: f64,
        solid_idx: usize,
        k: Option<&[f64]>,
    ) -> Result<(f64, f64, f64)> {
        let nc = self.fluid().num_components();
        let mut z_star = z.to_vec();
        z_star[solid_idx] = (z[solid_idx] - beta_sol).max(f64::EPSILON);
        let denom_s = (1.0 - beta_sol).max(f64::EPSILON);
        for v in &mut z_star {
            *v /= denom_s;
        }
        let mut x = vec![0.0; nc];
        let mut y = vec![0.0; nc];
        for i in 0..nc {
            let ki = k.map_or(1.0, |kv| kv[i]);
            let d = 1.0 - beta + beta * ki;
            x[i] = z_star[i] / d;
            y[i] = ki * x[i];
        }
        let mut z_solid = vec![0.0; nc];
        z_solid[solid_idx] = 1.0;
        let phases = vec![
            PhaseComposition {
                phase: VlsPhase::Vapor,
                fraction: beta * (1.0 - beta_sol),
                composition: y,
            },
            PhaseComposition {
                phase: VlsPhase::Liquid,
                fraction: (1.0 - beta) * (1.0 - beta_sol),
                composition: x,
            },
            PhaseComposition {
                phase: VlsPhase::Solid,
                fraction: beta_sol,
                composition: z_solid,
            },
        ];
        let s = self.mp_entropy(temperature, pressure, &phases)?;
        let h = self.mp_enthalpy(temperature, pressure, &phases)?;
        let v = self.mp_specific_volume(temperature, pressure, &phases)?;
        let e = h - pressure * v;
        Ok((e, s, v))
    }

    /// Trace the complete single-component solid-liquid-vapor phase diagram
    /// (`solid_saturation::solidEnvelopePlotSingle`).
    pub fn solid_envelope_plot_single(
        &self,
        z: &[f64],
        t_init: f64,
        p_init: f64,
        spec_is_pressure: bool,
        p_max: f64,
        n_points: usize,
    ) -> Result<SingleCompSolidEnvelope> {
        if n_points < 2 {
            return Err(Error::InvalidInput("at least two points required"));
        }
        let is = self.dominant_component(z)?;
        let (t_tr, p_tr) = self.triple_point(is).ok_or_else(|| {
            Error::UnsupportedDetail(format!(
                "no solid model initialized for {}",
                self.fluid().component_name(is)
            ))
        })?;
        let (t_crit, p_crit, _) = self.fluid().component_critical(is);

        // 1. Saturation curve from triple point to near critical point.
        let mut saturation = Vec::with_capacity(n_points);
        let t_top = t_crit * (1.0 - 1.0e-5);
        for i in 0..n_points {
            let frac = i as f64 / (n_points - 1) as f64;
            let t = t_tr + (t_top - t_tr) * frac;
            if let Ok(p) = self.fluid().pure_saturation_pressure(is, t) {
                saturation.push((t, p));
            }
        }

        // 2. Sublimation curve from triple point downward.
        let mut sublimation = Vec::with_capacity(n_points);
        let first_sub = self.solid_fluid_eq_single_comp(
            z,
            t_tr,
            p_tr,
            if spec_is_pressure {
                SolidSaturationSpecification::FixedPressure(p_tr)
            } else {
                SolidSaturationSpecification::FixedTemperature(t_tr)
            },
            Phase::Vapor,
        )?;
        let mut t_cur = first_sub.temperature;
        let mut p_cur = first_sub.pressure;
        let mut dt_dp = first_sub.dt_dp;
        sublimation.push((t_cur, p_cur));
        let dp_sub = (p_tr - p_init.min(0.95 * p_tr)) / (n_points + 1) as f64;
        let dt_sub = (t_tr - t_init.min(0.95 * t_tr)) / (n_points + 1) as f64;
        for _ in 1..n_points {
            let (t_next_guess, p_next_guess, spec) = if spec_is_pressure {
                let pn = (p_cur - dp_sub).max(self.pressure_bounds().0 * 1.01);
                let tn = (t_cur - dp_sub * dt_dp).max(self.temperature_bounds().0 * 1.01);
                (tn, pn, SolidSaturationSpecification::FixedPressure(pn))
            } else {
                let tn = (t_cur - dt_sub).max(self.temperature_bounds().0 * 1.01);
                let pn = (p_cur - dt_sub / dt_dp).max(self.pressure_bounds().0 * 1.01);
                (tn, pn, SolidSaturationSpecification::FixedTemperature(tn))
            };
            match self.solid_fluid_eq_single_comp(z, t_next_guess, p_next_guess, spec, Phase::Vapor)
            {
                Ok(sol) => {
                    t_cur = sol.temperature;
                    p_cur = sol.pressure;
                    dt_dp = sol.dt_dp;
                    sublimation.push((t_cur, p_cur));
                }
                Err(_) => break,
            }
        }

        // 3. Fusion/melting curve from triple point upward to max(p_max, p_crit).
        let mut fusion = Vec::with_capacity(n_points);
        let first_fus = self.solid_fluid_eq_single_comp(
            z,
            t_tr,
            p_tr,
            SolidSaturationSpecification::FixedPressure(p_tr),
            Phase::Liquid,
        )?;
        t_cur = first_fus.temperature;
        p_cur = first_fus.pressure;
        dt_dp = first_fus.dt_dp;
        fusion.push((t_cur, p_cur));
        let dp_fus = (p_max.max(p_crit) - p_tr) / (n_points + 1) as f64;
        for _ in 1..n_points {
            let pn = p_cur + dp_fus;
            let tn = t_cur + dp_fus * dt_dp;
            match self.solid_fluid_eq_single_comp(
                z,
                tn,
                pn,
                SolidSaturationSpecification::FixedPressure(pn),
                Phase::Liquid,
            ) {
                Ok(sol) => {
                    t_cur = sol.temperature;
                    p_cur = sol.pressure;
                    dt_dp = sol.dt_dp;
                    fusion.push((t_cur, p_cur));
                }
                Err(_) => break,
            }
        }

        Ok(SingleCompSolidEnvelope {
            triple_point: (t_tr, p_tr),
            saturation,
            sublimation,
            fusion,
        })
    }
}

impl SolidEos<Cubic> {
    /// Trace the complete vapor-liquid-solid phase envelope for a pure fluid or
    /// multicomponent cubic mixture (`solid_saturation::solidEnvelopePlot`).
    pub fn solid_envelope_plot(
        &self,
        z: &[f64],
        t_init: f64,
        p_init: f64,
        p_max: f64,
        calc_esv: bool,
        n_sol: usize,
    ) -> Result<SolidEnvelope> {
        if self.num_solids() != 1 {
            return Err(Error::InvalidInput(
                "solidEnvelopePlot requires exactly one initialized solid model",
            ));
        }
        let is = self.solid_components()[0];
        let nc = self.fluid().num_components();
        let n_sol = n_sol.max(5);

        let make_pt = |t: f64,
                       p: f64,
                       beta: f64,
                       beta_sol: f64,
                       k: Option<&[f64]>|
         -> Result<SolidEnvelopePoint> {
            if calc_esv {
                let (e, s, v) = self.get_esv(t, p, z, beta, beta_sol, is, k)?;
                Ok(SolidEnvelopePoint {
                    temperature: t,
                    pressure: p,
                    internal_energy: Some(e),
                    entropy: Some(s),
                    volume: Some(v),
                })
            } else {
                Ok(SolidEnvelopePoint {
                    temperature: t,
                    pressure: p,
                    internal_energy: None,
                    entropy: None,
                    volume: None,
                })
            }
        };

        if is_single_comp(z) {
            let single = self.solid_envelope_plot_single(z, t_init, p_init, true, p_max, n_sol)?;
            let mut gl = Vec::new();
            for &(t, p) in &single.saturation {
                gl.push(make_pt(t, p, 1.0, 0.0, None)?);
            }
            if calc_esv {
                for &(t, p) in single.saturation.iter().rev() {
                    gl.push(make_pt(t, p, 0.0, 0.0, None)?);
                }
            }
            let gs = single
                .sublimation
                .iter()
                .map(|&(t, p)| make_pt(t, p, 1.0, 0.0, None))
                .collect::<Result<Vec<_>>>()?;
            let ls = single
                .fusion
                .iter()
                .map(|&(t, p)| make_pt(t, p, 0.0, 0.0, None))
                .collect::<Result<Vec<_>>>()?;
            let triple_1 = make_pt(single.triple_point.0, single.triple_point.1, 1.0, 0.0, None)?;
            let crit_lv = single
                .saturation
                .last()
                .map(|&(t, p)| make_pt(t, p, 0.0, 0.0, None))
                .transpose()?;
            return Ok(SolidEnvelope {
                gl,
                gs,
                ls,
                gls_solid_appearance: Vec::new(),
                gls_zero_liquid: Vec::new(),
                gls_vapor_appearance: Vec::new(),
                triple_1,
                triple_2: None,
                crit_lv,
                crit_vls: None,
            });
        }

        // Multicomponent VLS phase envelope
        let edge1 = self.triple_area_edge(z, is, true)?;
        let t_tr = edge1.temperature;
        let p_tr = edge1.pressure;
        let k_tr = edge1.k.clone();

        // Map solid appearance line (beta from 1.0 down to 0.0).
        let mut gls_sa_states: Vec<(f64, f64, f64, Vec<f64>)> = Vec::with_capacity(n_sol);
        gls_sa_states.push((t_tr, p_tr, 1.0, k_tr.clone()));
        let mut t = t_tr;
        let mut p = p_tr;
        let mut k = k_tr.clone();
        let mut closing = true;
        let mut beta_min = 0.0;
        for i in 1..(n_sol - 1) {
            let beta = 1.0 - i as f64 / (n_sol - 1) as f64;
            match self.solid_point_on_envelope_three_ph(
                z,
                &k,
                t,
                p,
                beta,
                0.0,
                is,
                ThreePhaseSpec::Fraction(beta),
                ThreePhaseMode::VarFluid,
            ) {
                Ok((st, _)) => {
                    t = st.temperature;
                    p = st.pressure;
                    k = st.k;
                    if p > p_max {
                        closing = false;
                        if let Ok((st_cap, _)) = self.solid_point_on_envelope_three_ph(
                            z,
                            &k,
                            t,
                            p_max,
                            st.beta,
                            0.0,
                            is,
                            ThreePhaseSpec::LogP(p_max.ln()),
                            ThreePhaseMode::VarFluid,
                        ) {
                            beta_min = st_cap.beta;
                            gls_sa_states.push((
                                st_cap.temperature,
                                st_cap.pressure,
                                st_cap.beta,
                                st_cap.k,
                            ));
                        }
                        break;
                    }
                    gls_sa_states.push((t, p, st.beta, k.clone()));
                }
                Err(_) => {
                    closing = false;
                    break;
                }
            }
        }
        let _ = beta_min;

        let mut triple_2_state: Option<(f64, f64, Vec<f64>)> = None;
        if closing
            && let Ok((st2, _)) = self.solid_point_on_envelope_three_ph(
                z,
                &k,
                t,
                p,
                0.0,
                0.0,
                is,
                ThreePhaseSpec::Fraction(0.0),
                ThreePhaseMode::Triple,
            )
        {
            gls_sa_states.push((st2.temperature, st2.pressure, 0.0, st2.k.clone()));
            triple_2_state = Some((st2.temperature, st2.pressure, st2.k));
        }

        // Solid-gas sublimation line from triple_1 down to p_init.
        let mut gs = Vec::with_capacity(n_sol);
        let p0 = p_init.min(p_tr * 0.99);
        let mut t_sg = t_tr;
        let mut p_sg = p_tr;
        for i in 0..n_sol {
            let pn = p_tr - (p_tr - p0) * i as f64 / (n_sol - 1) as f64;
            let dln_s = pn.ln() - p_sg.ln();
            if i > 0
                && let Ok(ext) =
                    self.newton_extrapolate_solid(z, t_sg, p_sg, 0.0, Phase::Vapor, is, true, dln_s)
            {
                t_sg = ext.temperature;
            }
            match self.solid_point_on_envelope(
                z,
                t_sg,
                pn,
                Phase::Vapor,
                0.0,
                is,
                SolidSaturationSpecification::FixedPressure(pn),
            ) {
                Ok(sol) => {
                    t_sg = sol.temperature;
                    p_sg = sol.pressure;
                    gs.push(make_pt(t_sg, p_sg, 1.0, 0.0, None)?);
                }
                Err(_) => break,
            }
        }

        // Solid-liquid melting line from triple_2 up to p_max.
        let mut ls = Vec::new();
        let mut gls_va_states: Vec<(f64, f64, f64, Vec<f64>)> = Vec::new();
        let mut crit_vls_pt: Option<ThreePhaseCriticalPoint> = None;
        if let Some((t_tr2, p_tr2, ref k_tr2)) = triple_2_state {
            let mut t_sl = t_tr2;
            let mut p_sl = p_tr2;
            for i in 0..n_sol {
                let pn = p_tr2 + (p_max - p_tr2) * i as f64 / (n_sol - 1) as f64;
                let dln_s = pn.ln() - p_sl.ln();
                if i > 0
                    && let Ok(ext) = self.newton_extrapolate_solid(
                        z,
                        t_sl,
                        p_sl,
                        0.0,
                        Phase::Liquid,
                        is,
                        true,
                        dln_s,
                    )
                {
                    t_sl = ext.temperature;
                }
                match self.solid_point_on_envelope(
                    z,
                    t_sl,
                    pn,
                    Phase::Liquid,
                    0.0,
                    is,
                    SolidSaturationSpecification::FixedPressure(pn),
                ) {
                    Ok(sol) => {
                        t_sl = sol.temperature;
                        p_sl = sol.pressure;
                        ls.push(make_pt(t_sl, p_sl, 0.0, 0.0, None)?);
                    }
                    Err(_) => break,
                }
            }

            // Vapor appearance line (beta = 0, VARSOLID, starting at triple_2).
            gls_va_states.push((t_tr2, p_tr2, 0.0, k_tr2.clone()));
            let mut t_va = t_tr2;
            let mut p_va = p_tr2;
            let mut k_va = k_tr2.clone();
            let mut bs_va = 0.0;
            for i in 1..n_sol {
                let pn = p_tr2 + (p_max - p_tr2) * i as f64 / (n_sol - 1) as f64;
                let dln_s = pn.ln() - p_va.ln();
                if let Ok((ext, _, _)) = self.newton_extrapolate_three_ph(
                    z,
                    &k_va,
                    t_va,
                    p_va,
                    0.0,
                    bs_va,
                    is,
                    ThreePhaseSpec::LogP(pn.ln()),
                    dln_s,
                    ThreePhaseMode::VarSolid,
                    None,
                ) {
                    t_va = ext.temperature;
                    k_va = ext.k;
                    bs_va = ext.beta_sol;
                }
                match self.solid_point_on_envelope_three_ph(
                    z,
                    &k_va,
                    t_va,
                    pn,
                    0.0,
                    bs_va,
                    is,
                    ThreePhaseSpec::LogP(pn.ln()),
                    ThreePhaseMode::VarSolid,
                ) {
                    Ok((st, _)) => {
                        t_va = st.temperature;
                        p_va = st.pressure;
                        k_va = st.k;
                        bs_va = st.beta_sol;
                        if let Some(cp) = self.is_critical_three_phase(z, &k_va, bs_va, is) {
                            crit_vls_pt = Some(cp);
                            gls_va_states.push((
                                cp.temperature,
                                cp.pressure,
                                cp.beta_sol,
                                vec![1.0; nc],
                            ));
                            break;
                        }
                        gls_va_states.push((t_va, p_va, bs_va, k_va.clone()));
                    }
                    Err(_) => break,
                }
            }
        }

        // Zero-liquid line (`nc > 2` via VARSOLID, or `nc == 2` analytic formula).
        let mut gls_zero_liquid = Vec::new();
        if let Some((_, p_tr2, _)) = triple_2_state {
            if nc > 2 {
                let mut t_zl = t_tr;
                let mut p_zl = p_tr;
                let mut k_zl = k_tr.clone();
                let mut bs_zl = 0.0;
                gls_zero_liquid.push(make_pt(t_zl, p_zl, 1.0, 0.0, Some(&k_zl))?);
                for &(_, p_target, _, _) in gls_sa_states.iter().skip(1) {
                    let dln_s = p_target.ln() - p_zl.ln();
                    if let Ok((ext, _, _)) = self.newton_extrapolate_three_ph(
                        z,
                        &k_zl,
                        t_zl,
                        p_zl,
                        1.0,
                        bs_zl,
                        is,
                        ThreePhaseSpec::LogP(p_target.ln()),
                        dln_s,
                        ThreePhaseMode::VarSolid,
                        None,
                    ) {
                        t_zl = ext.temperature;
                        k_zl = ext.k;
                        bs_zl = ext.beta_sol;
                    }
                    match self.solid_point_on_envelope_three_ph(
                        z,
                        &k_zl,
                        t_zl,
                        p_target,
                        1.0,
                        bs_zl,
                        is,
                        ThreePhaseSpec::LogP(p_target.ln()),
                        ThreePhaseMode::VarSolid,
                    ) {
                        Ok((st, _)) => {
                            t_zl = st.temperature;
                            p_zl = st.pressure;
                            k_zl = st.k;
                            bs_zl = st.beta_sol;
                            gls_zero_liquid.push(make_pt(t_zl, p_zl, 1.0, bs_zl, Some(&k_zl))?);
                        }
                        Err(_) => break,
                    }
                }
                let _ = p_tr2;
            } else if calc_esv {
                for &(ti, pi, _, ref ki) in &gls_sa_states {
                    let bs = z[is] * (1.0 - ki[is]) / (1.0 - z[is] * ki[is]);
                    gls_zero_liquid.push(make_pt(ti, pi, 1.0, bs.max(0.0), Some(ki))?);
                }
                for &(ti, pi, bsi, ref ki) in &gls_va_states {
                    let bs = if (ki[is] - 1.0).abs() < 1.0e-12 {
                        bsi
                    } else {
                        z[is] * (1.0 - ki[is]) / (1.0 - z[is] * ki[is])
                    };
                    gls_zero_liquid.push(make_pt(ti, pi, 1.0, bs.max(0.0), Some(ki))?);
                }
            }
        }

        // Gas-liquid VLE envelope starting at triple_1.
        let mut gl = Vec::new();
        let env_opts = EnvelopeOptions {
            start: EnvelopeConstraint::Pressure(p_tr),
            maximum_pressure: p_max,
            ..Default::default()
        };
        if let Ok(curve) = self.fluid().phase_envelope(z, env_opts) {
            for pt in &curve.points {
                let beta_pt = if pt.kind == crate::SaturationKind::Dew {
                    1.0
                } else {
                    0.0
                };
                let k_pt: Vec<f64> = pt
                    .vapor
                    .iter()
                    .zip(&pt.liquid)
                    .map(|(&yv, &xl)| if xl > 0.0 { yv / xl } else { 1.0 })
                    .collect();
                gl.push(make_pt(
                    pt.temperature,
                    pt.pressure,
                    beta_pt,
                    0.0,
                    Some(&k_pt),
                )?);
            }
        }

        let gls_solid_appearance = gls_sa_states
            .iter()
            .map(|&(ti, pi, bi, ref ki)| make_pt(ti, pi, bi, 0.0, Some(ki)))
            .collect::<Result<Vec<_>>>()?;
        let gls_vapor_appearance = gls_va_states
            .iter()
            .map(|&(ti, pi, bsi, ref ki)| make_pt(ti, pi, 0.0, bsi, Some(ki)))
            .collect::<Result<Vec<_>>>()?;

        let triple_1 = make_pt(t_tr, p_tr, 1.0, 0.0, Some(&k_tr))?;
        let triple_2 = triple_2_state
            .as_ref()
            .map(|(t2, p2, k2)| make_pt(*t2, *p2, 0.0, 0.0, Some(k2)))
            .transpose()?;
        let crit_lv = self
            .fluid()
            .mixture_critical_point(z)
            .ok()
            .map(|(tc, _, pc)| make_pt(tc, pc, 0.0, 0.0, None))
            .transpose()?;
        let crit_vls = crit_vls_pt
            .map(|cp| make_pt(cp.temperature, cp.pressure, 0.0, cp.beta_sol, None))
            .transpose()?;

        Ok(SolidEnvelope {
            gl,
            gs,
            ls,
            gls_solid_appearance,
            gls_zero_liquid,
            gls_vapor_appearance,
            triple_1,
            triple_2,
            crit_lv,
            crit_vls,
        })
    }
}
