//! Pure MBWR TP, PH, PS, UV, and SV flashes and equilibrium TV properties.
//!
//! Reuses the qualified bounded pressure-branch solver, coexistence solver,
//! and total TV caloric layer on [`MbwrFluid`].
//! Copyright thermotools and Contributors. Apache-2.0.

use super::*;
use crate::caloric::{Mode, solve_scalar};
use crate::{
    CaloricFlashOptions, EquilibriumProperties, FlashPhase, FlashResult, Phase, PureCriticalPoint,
    Saturation, VolumeFlashOptions,
};

/// Pure MBWR equilibrium at specified temperature and molar volume. Volume
/// fixes vapor quality in coexistence; `heat_capacity_v` includes phase
/// redistribution along the isochore.
#[derive(Debug, Clone)]
pub struct MbwrEquilibriumTv {
    pub flash: FlashResult,
    pub properties: EquilibriumProperties,
    /// `(dU/dT)_V` in `J/(mol K)`. At a saturated endpoint this is the
    /// derivative from the coexistence side.
    pub heat_capacity_v: f64,
}

#[derive(Clone, Copy)]
enum IsochoricSpec {
    Energy,
    Entropy,
}

impl IsochoricSpec {
    fn value(self, state: &MbwrEquilibriumTv) -> f64 {
        match self {
            Self::Energy => state.properties.internal_energy,
            Self::Entropy => state.properties.entropy,
        }
    }
    fn scale(self, t: f64) -> f64 {
        match self {
            Self::Energy => R * t,
            Self::Entropy => R,
        }
    }
    fn slope(self, state: &MbwrEquilibriumTv) -> f64 {
        match self {
            Self::Energy => state.heat_capacity_v,
            Self::Entropy => state.heat_capacity_v / state.flash.temperature,
        }
    }
}

pub(super) fn homogeneous(t: f64, p: f64, v: f64, phase: FlashPhase) -> FlashResult {
    let vapor = phase == FlashPhase::Vapor;
    FlashResult {
        temperature: t,
        pressure: p,
        feed: vec![1.0],
        phase,
        liquid: vec![if vapor { 0.0 } else { 1.0 }],
        vapor: vec![if vapor { 1.0 } else { 0.0 }],
        vapor_fraction: if phase == FlashPhase::Single {
            -1.0
        } else if vapor {
            1.0
        } else {
            0.0
        },
        liquid_fraction: if phase == FlashPhase::Single {
            -1.0
        } else if vapor {
            0.0
        } else {
            1.0
        },
        liquid_volume: if vapor { None } else { Some(v) },
        vapor_volume: if vapor { Some(v) } else { None },
        iterations: 0,
        fugacity_residual: 0.0,
    }
}

pub(super) fn split(sat: Saturation, beta: f64) -> FlashResult {
    FlashResult {
        temperature: sat.temperature,
        pressure: sat.pressure,
        feed: vec![1.0],
        phase: FlashPhase::TwoPhase,
        liquid: vec![1.0],
        vapor: vec![1.0],
        vapor_fraction: beta,
        liquid_fraction: 1.0 - beta,
        liquid_volume: Some(sat.liquid_volume),
        vapor_volume: Some(sat.vapor_volume),
        iterations: 0,
        fugacity_residual: 0.0,
    }
}

fn eq_properties(v: f64, state: MbwrTvProperties) -> EquilibriumProperties {
    EquilibriumProperties {
        volume: v,
        enthalpy: state.enthalpy.value,
        entropy: state.entropy.value,
        internal_energy: state.internal_energy.value,
        heat_capacity: state.heat_capacity_p.filter(|cp| *cp > 0.0),
    }
}

/// Resolve the homogeneous molar volume used by public equilibrium readback
/// (`equilibrium_properties`, `equilibrium_response`, `equilibrium_speed_of_sound`).
/// Accepts a stored volume on `flash` only when it is finite, inside `[0, max_density]`,
/// mechanically stable, machine-pressure-closed, and on the same monotone isotherm
/// branch as the bounded equilibrium solver; otherwise falls back to `eq.volume`.
pub(super) fn validated_homogeneous_volume(
    mbwr: &Mbwr,
    eq: &crate::MbwrEquilibrium<'_>,
    flash: &FlashResult,
) -> Result<f64> {
    let phase = match flash.phase {
        FlashPhase::Liquid => Phase::Liquid,
        FlashPhase::Vapor => Phase::Vapor,
        FlashPhase::Single => Phase::MinimumGibbs,
        FlashPhase::TwoPhase => unreachable!(),
    };
    let v_eq = eq
        .volume(flash.pressure, phase)
        .or_else(|_| eq.volume(flash.pressure, Phase::MinimumGibbs))?;
    let stored = match flash.phase {
        FlashPhase::Liquid => flash.liquid_volume,
        FlashPhase::Vapor => flash.vapor_volume,
        FlashPhase::Single => flash.liquid_volume.or(flash.vapor_volume),
        FlashPhase::TwoPhase => unreachable!(),
    };
    if let Some(v_stored) = stored
        && v_stored.is_finite()
        && v_stored > 0.0
    {
        let rho = 1.0 / v_stored;
        let rho_eq = 1.0 / v_eq;
        if rho.is_finite()
            && rho <= eq.maximum_density()
            && let Ok(prep) = mbwr.prepare(flash.temperature)
            && let Ok(q) = prep.pressure_density(rho)
            && q.drho.is_finite()
            && q.drho > 0.0
        {
            let p_tol = 64.0 * f64::EPSILON * (flash.pressure.abs() + R * flash.temperature * rho);
            let lo = rho.min(rho_eq);
            let hi = rho.max(rho_eq);
            let same_branch = !eq.spinodal_densities().iter().any(|&s| s > lo && s < hi);
            if same_branch && (q.value - flash.pressure).abs() <= p_tol {
                return Ok(v_stored);
            }
        }
    }
    Ok(v_eq)
}

/// Conditioning-aware coexistence pressure acceptance bound for inverse PH/PS
/// flashes. A pressure mismatch `delta_P` perturbs phase split `beta` by roughly
/// `delta_P / ((rho_l - rho_v) * min((dP/drho)_l, (dP/drho)_v))`. Require
/// closure within both the standard relative pressure bound and 1% of that
/// endpoint conditioning scale so near-critical splits never accept noisy roots.
fn coexistence_pressure_tolerance(mbwr: &Mbwr, sat: Saturation, p: f64) -> Option<f64> {
    let prep = mbwr.prepare(sat.temperature).ok()?;
    let rho_l = 1.0 / sat.liquid_volume;
    let rho_v = 1.0 / sat.vapor_volume;
    if !(rho_l.is_finite() && rho_v.is_finite() && rho_l > rho_v) {
        return None;
    }
    let pl = prep.pressure_density(rho_l).ok()?;
    let pv = prep.pressure_density(rho_v).ok()?;
    if !(pl.drho.is_finite() && pl.drho > 0.0 && pv.drho.is_finite() && pv.drho > 0.0) {
        return None;
    }
    let dp_cond = (rho_l - rho_v) * pl.drho.min(pv.drho);
    if !dp_cond.is_finite() || dp_cond <= 0.0 {
        return None;
    }
    Some((2e-11 * p + 64.0 * f64::EPSILON * p).min(1e-2 * dp_cond))
}

enum SaturationResolution {
    Resolved(Saturation),
    UnresolvedNearCritical { highest: Saturation },
}

impl MbwrFluid {
    /// Physical pure-fluid critical point (refined analytically from the EOS,
    /// falling back to the stored MBWR critical table when present).
    pub(super) fn resolved_critical_point(&self) -> Result<PureCriticalPoint> {
        self.mbwr()
            .critical_point()
            .or_else(|e| self.mbwr().source_critical_point().ok_or(e))
    }

    /// Default bounded search maximum density `[mol/m^3]` (`4.5 * rho_c`).
    pub fn default_maximum_density(&self) -> Result<f64> {
        let crit = self.resolved_critical_point()?;
        let max_rho = 4.5 / crit.volume;
        positive(max_rho, "MBWR default maximum density")?;
        Ok(max_rho)
    }

    fn coexistence_pressure_accepted(&self, sat: Saturation, p: f64) -> bool {
        coexistence_pressure_tolerance(self.mbwr(), sat, p)
            .is_some_and(|tol| (sat.pressure - p).abs() <= tol)
    }

    /// Polish a converged saturation state with safeguarded Clapeyron-Newton
    /// steps and a local ULP neighborhood check to drive `|P_sat(T) - p|` down
    /// to machine precision without losing closure.
    fn polish_saturation(&self, p: f64, mut sat: Saturation, max_density: f64) -> Saturation {
        for _ in 0..20 {
            let err = (sat.pressure - p).abs();
            if err <= 4.0 * f64::EPSILON * p || !sat.dpdt.is_finite() || sat.dpdt == 0.0 {
                break;
            }
            let dt = (p - sat.pressure) / sat.dpdt;
            let mut improved = false;
            for &scale in &[1.0, 0.5, 0.25] {
                let t_next = sat.temperature + scale * dt;
                if !t_next.is_finite() || t_next <= 0.0 || t_next == sat.temperature {
                    continue;
                }
                if let Ok(cand) = self.saturation_pressure(t_next, max_density)
                    && (cand.pressure - p).abs() < err
                {
                    sat = cand;
                    improved = true;
                    break;
                }
            }
            if !improved {
                break;
            }
        }
        // Near the critical point (compact phase volume gap), check the immediate
        // adjacent representable temperatures (±4 ULPs) when pressure error is
        // nonzero inside the f64 roundoff band so ULP jitter does not trap polishing.
        let near_critical = (sat.vapor_volume - sat.liquid_volume) < 0.25 * sat.vapor_volume;
        if near_critical
            && (sat.pressure - p).abs() > 0.0
            && (sat.pressure - p).abs() <= 128.0 * f64::EPSILON * p
        {
            let base_t = sat.temperature;
            let mut best = sat;
            let mut best_err = (sat.pressure - p).abs();
            'ulp: for dir in [-1_i32, 1_i32] {
                let mut t_cur = base_t;
                for _ in 0..4 {
                    t_cur = if dir < 0 {
                        t_cur.next_down()
                    } else {
                        t_cur.next_up()
                    };
                    if !t_cur.is_finite() || t_cur <= 0.0 {
                        break;
                    }
                    if let Ok(cand) = self.saturation_pressure(t_cur, max_density) {
                        let e = (cand.pressure - p).abs();
                        if e < best_err {
                            best = cand;
                            best_err = e;
                            if best_err == 0.0 {
                                break 'ulp;
                            }
                        }
                    }
                }
            }
            sat = best;
        }
        sat
    }

    /// Resilient bracketed inverse saturation solver that tolerates isolated failed
    /// coexistence evaluations inside `(lo, hi)` while requiring conditioning-aware
    /// pressure closure down to machine pressure precision.
    fn solve_saturation_resilient(
        &self,
        p: f64,
        mut lo_sat: Saturation,
        mut hi_sat: Saturation,
        max_density: f64,
    ) -> Option<Saturation> {
        let mut lo = lo_sat.temperature;
        let mut hi = hi_sat.temperature;
        let tight_accept = |sat: Saturation| -> Option<Saturation> {
            if (sat.pressure - p).abs() > 1e-6 * p {
                return None;
            }
            let polished = self.polish_saturation(p, sat, max_density);
            let tol = coexistence_pressure_tolerance(self.mbwr(), polished, p)?;
            let err = (polished.pressure - p).abs();
            let near_critical =
                (polished.vapor_volume - polished.liquid_volume) < 0.25 * polished.vapor_volume;
            let target_tol = if near_critical {
                tol.min(16.0 * f64::EPSILON * p)
            } else {
                tol
            };
            (err <= target_tol).then_some(polished)
        };
        for _ in 0..64 {
            if let Some(s) = tight_accept(lo_sat) {
                return Some(s);
            }
            if let Some(s) = tight_accept(hi_sat) {
                return Some(s);
            }
            if hi - lo <= 8.0 * f64::EPSILON * hi.max(1.0) {
                break;
            }
            // Prefer secant / Clapeyron interpolation, falling back to non-midpoint interior
            // probes if an isolated temperature fails coexistence evaluation.
            let mut candidates = [f64::NAN; 11];
            let mut count = 0usize;
            if hi_sat.pressure > lo_sat.pressure {
                let t_sec =
                    lo + (hi - lo) * (p - lo_sat.pressure) / (hi_sat.pressure - lo_sat.pressure);
                if t_sec > lo && t_sec < hi {
                    candidates[count] = t_sec;
                    count += 1;
                }
            }
            if lo_sat.dpdt.is_finite() && lo_sat.dpdt > 0.0 {
                let t_cl = lo + (p - lo_sat.pressure) / lo_sat.dpdt;
                if t_cl > lo && t_cl < hi {
                    candidates[count] = t_cl;
                    count += 1;
                }
            }
            for &frac in &[
                0.5,
                0.381_966_011_250_105_1,
                0.618_033_988_749_894_9,
                1.0 / 3.0,
                2.0 / 3.0,
                0.25,
                0.75,
                0.2,
                0.8,
            ] {
                let t_f = lo + frac * (hi - lo);
                if t_f > lo && t_f < hi && count < candidates.len() {
                    candidates[count] = t_f;
                    count += 1;
                }
            }
            let mut advanced = false;
            for &t_try in &candidates[..count] {
                if let Ok(sat) = self.saturation_pressure(t_try, max_density) {
                    if let Some(s) = tight_accept(sat) {
                        return Some(s);
                    }
                    if sat.pressure < p {
                        lo = t_try;
                        lo_sat = sat;
                    } else {
                        hi = t_try;
                        hi_sat = sat;
                    }
                    advanced = true;
                    break;
                }
            }
            if !advanced {
                break;
            }
        }
        let best = if (lo_sat.pressure - p).abs() <= (hi_sat.pressure - p).abs() {
            self.polish_saturation(p, lo_sat, max_density)
        } else {
            self.polish_saturation(p, hi_sat, max_density)
        };
        self.coexistence_pressure_accepted(best, p).then_some(best)
    }

    /// Probe `t_est` and a small symmetric stencil around it so an isolated
    /// failed coexistence solve at `t_est` does not abort near-critical bracketing.
    fn probe_near_temperature(
        &self,
        t_est: f64,
        t_min: f64,
        t_max: f64,
        max_density: f64,
    ) -> Option<Saturation> {
        if t_est > t_min
            && t_est < t_max
            && let Ok(sat) = self.saturation_pressure(t_est, max_density)
        {
            return Some(sat);
        }
        let local_span = (t_est - t_min)
            .min(t_max - t_est)
            .max(16.0 * f64::EPSILON * t_est);
        for &delta in &[
            1e-4, -1e-4, 1e-3, -1e-3, 1e-2, -1e-2, 5e-2, -5e-2, 0.15, -0.15,
        ] {
            let cand = t_est + delta * local_span;
            if cand > t_min
                && cand < t_max
                && let Ok(sat) = self.saturation_pressure(cand, max_density)
            {
                return Some(sat);
            }
        }
        None
    }

    /// Resolve the saturation state at subcritical pressure `p`, bracketing as
    /// closely to the critical point as coexistence resolves (without stopping
    /// on isolated failed coexistence solves) and returning the highest
    /// resolvable coexistence state if `p` falls inside an unresolved
    /// near-critical pressure band `(P_sat(T_highest), P_c)`.
    fn resolve_saturation_for_caloric(
        &self,
        p: f64,
        crit: PureCriticalPoint,
        max_density: f64,
    ) -> Result<SaturationResolution> {
        if p >= crit.pressure {
            return Err(Error::InvalidInput(
                "pressure at or above MBWR critical pressure",
            ));
        }
        let t_lo_floor = self
            .mbwr()
            .source_triple_point()
            .map(|(t_tr, _)| t_tr * 0.95)
            .unwrap_or(0.35 * crit.temperature)
            .max(1.0);
        let t_scan_hi = crit.temperature * (1.0 - 1e-6);

        let accept_direct = |sat: Saturation| -> Option<Saturation> {
            // Only attempt direct polishing from an already close saturation point;
            // far-away ladder probes stay in the bracketed solver so they cannot stop
            // early on a coarse residual.
            if (sat.pressure - p).abs() > 1e-4 * p {
                return None;
            }
            let polished = self.polish_saturation(p, sat, max_density);
            let tol = coexistence_pressure_tolerance(self.mbwr(), polished, p)?;
            let near_critical =
                (polished.vapor_volume - polished.liquid_volume) < 0.25 * polished.vapor_volume;
            let target_tol = if near_critical {
                tol.min(16.0 * f64::EPSILON * p)
            } else {
                tol
            };
            ((polished.pressure - p).abs() <= target_tol).then_some(polished)
        };

        // Find a valid lower bracket endpoint where saturation_pressure resolves and P_sat <= p.
        let mut lo_sat: Option<Saturation> = None;
        for step in 0..24 {
            let frac = step as f64 / 24.0;
            let candidate = t_lo_floor + frac * (t_scan_hi - t_lo_floor);
            if let Ok(sat) = self.saturation_pressure(candidate, max_density) {
                if let Some(done) = accept_direct(sat) {
                    return Ok(SaturationResolution::Resolved(done));
                }
                if sat.pressure <= p {
                    lo_sat = Some(sat);
                    break;
                }
                let mut probe = candidate;
                for _ in 0..20 {
                    probe *= 0.85;
                    if probe < 1.0 {
                        break;
                    }
                    if let Ok(s_low) = self.saturation_pressure(probe, max_density) {
                        if let Some(done) = accept_direct(s_low) {
                            return Ok(SaturationResolution::Resolved(done));
                        }
                        if s_low.pressure <= p {
                            lo_sat = Some(s_low);
                            break;
                        }
                    }
                }
                break;
            }
        }
        let mut highest = lo_sat.ok_or(Error::NotConverged(
            "unable to bracket MBWR saturation temperature from below",
        ))?;
        let mut t_lo = highest.temperature;

        // Walk coarse-to-fine toward Tc without aborting on an isolated failed
        // coexistence solve (numerical coexistence availability near Tc is not
        // strictly monotone in T).
        let mut hi_sat: Option<Saturation> = None;
        for &eps in &[
            1e-2, 5e-3, 1e-3, 5e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7, 3e-8, 1e-8, 3e-9,
            1e-9, 3e-10, 1e-10, 3e-11, 1e-11,
        ] {
            let candidate = crit.temperature * (1.0 - eps);
            if candidate <= t_lo {
                continue;
            }
            if let Ok(sat) = self.saturation_pressure(candidate, max_density) {
                if let Some(done) = accept_direct(sat) {
                    return Ok(SaturationResolution::Resolved(done));
                }
                if sat.pressure >= p {
                    hi_sat = Some(sat);
                    break;
                }
                highest = sat;
                t_lo = sat.temperature;
            }
        }

        // If the ladder did not find an upper bracket yet, probe the remaining
        // near-critical gap (highest.temperature, crit.temperature) via resilient
        // Clapeyron extrapolation and interior probes before declaring unresolved.
        let run_clapeyron = |highest: &mut Saturation,
                             t_lo: &mut f64,
                             hi_sat: &mut Option<Saturation>|
         -> Option<Saturation> {
            for _ in 0..8 {
                if !highest.dpdt.is_finite() || highest.dpdt <= 0.0 {
                    break;
                }
                let t_est = highest.temperature + (p - highest.pressure) / highest.dpdt;
                if !(t_est > highest.temperature && t_est < crit.temperature) {
                    break;
                }
                if let Some(sat) = self.probe_near_temperature(
                    t_est,
                    highest.temperature,
                    crit.temperature,
                    max_density,
                ) {
                    if let Some(done) = accept_direct(sat) {
                        return Some(done);
                    }
                    if sat.pressure >= p {
                        *hi_sat = Some(sat);
                        break;
                    }
                    if sat.temperature > highest.temperature {
                        *highest = sat;
                        *t_lo = sat.temperature;
                    } else {
                        break;
                    }
                } else {
                    break;
                }
            }
            None
        };

        if hi_sat.is_none()
            && let Some(done) = run_clapeyron(&mut highest, &mut t_lo, &mut hi_sat)
        {
            return Ok(SaturationResolution::Resolved(done));
        }
        if hi_sat.is_none() {
            let span = crit.temperature - highest.temperature;
            for &frac in &[
                0.5,
                1.0 / 3.0,
                2.0 / 3.0,
                0.25,
                0.75,
                0.2,
                0.4,
                0.6,
                0.8,
                0.125,
                0.875,
                0.0625,
                0.9375,
            ] {
                let candidate = highest.temperature + frac * span;
                if candidate <= t_lo || candidate >= crit.temperature {
                    continue;
                }
                if let Ok(sat) = self.saturation_pressure(candidate, max_density) {
                    if let Some(done) = accept_direct(sat) {
                        return Ok(SaturationResolution::Resolved(done));
                    }
                    if sat.pressure >= p {
                        hi_sat = Some(sat);
                        break;
                    }
                    highest = sat;
                    t_lo = sat.temperature;
                    if let Some(done) = run_clapeyron(&mut highest, &mut t_lo, &mut hi_sat) {
                        return Ok(SaturationResolution::Resolved(done));
                    }
                    if hi_sat.is_some() {
                        break;
                    }
                }
            }
        }

        if let Some(upper) = hi_sat {
            if let Ok(sat) = self.saturation_temperature(p, t_lo, upper.temperature, max_density) {
                let polished = self.polish_saturation(p, sat, max_density);
                if let Some(tol) = coexistence_pressure_tolerance(self.mbwr(), polished, p) {
                    let near_critical = (polished.vapor_volume - polished.liquid_volume)
                        < 0.25 * polished.vapor_volume;
                    let target_tol = if near_critical {
                        tol.min(16.0 * f64::EPSILON * p)
                    } else {
                        tol
                    };
                    if (polished.pressure - p).abs() <= target_tol {
                        return Ok(SaturationResolution::Resolved(polished));
                    }
                }
            }
            if let Some(sat) = self.solve_saturation_resilient(p, highest, upper, max_density) {
                Ok(SaturationResolution::Resolved(sat))
            } else {
                Ok(SaturationResolution::UnresolvedNearCritical { highest })
            }
        } else {
            Ok(SaturationResolution::UnresolvedNearCritical { highest })
        }
    }

    /// Minimum-Gibbs homogeneous pure-fluid state using `default_maximum_density`.
    /// TP alone does not determine vapor quality at coexistence; use
    /// [`MbwrFluid::saturated_flash`] to specify quality.
    pub fn tp_flash(&self, t: f64, p: f64) -> Result<FlashResult> {
        let max_density = self.default_maximum_density()?;
        self.tp_flash_with_max_density(t, p, max_density)
    }

    /// Minimum-Gibbs homogeneous pure-fluid state within `[0, max_density]`.
    pub fn tp_flash_with_max_density(
        &self,
        t: f64,
        p: f64,
        max_density: f64,
    ) -> Result<FlashResult> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        positive(max_density, "maximum density")?;
        let eq = self.mbwr().prepare_equilibrium(t, max_density)?;
        let densities = eq.densities(p)?;
        let v = eq.volume(p, Phase::MinimumGibbs)?;
        let v_vapor = 1.0 / densities[0];
        let phase = if densities.len() == 1 {
            FlashPhase::Single
        } else if (v - v_vapor).abs() <= 1e-12 * v.max(v_vapor) {
            FlashPhase::Vapor
        } else {
            FlashPhase::Liquid
        };
        Ok(homogeneous(t, p, v, phase))
    }

    /// Pure coexistence state at specified temperature and molar vapor fraction
    /// in `[0, 1]`, including saturated endpoints.
    pub fn saturated_flash(&self, t: f64, vapor_fraction: f64) -> Result<FlashResult> {
        let max_density = self.default_maximum_density()?;
        self.saturated_flash_with_max_density(t, vapor_fraction, max_density)
    }

    /// Pure coexistence state within `[0, max_density]`.
    pub fn saturated_flash_with_max_density(
        &self,
        t: f64,
        vapor_fraction: f64,
        max_density: f64,
    ) -> Result<FlashResult> {
        if !vapor_fraction.is_finite() || !(0.0..=1.0).contains(&vapor_fraction) {
            return Err(Error::InvalidInput("physical vapor fraction required"));
        }
        Ok(split(
            self.saturation_pressure(t, max_density)?,
            vapor_fraction,
        ))
    }

    /// Molar `V/H/S/U` and equilibrium isobaric heat capacity (`None` for two-phase
    /// pure coexistence). Recomputes phase volumes from this model.
    pub fn equilibrium_properties(&self, flash: &FlashResult) -> Result<EquilibriumProperties> {
        let max_density = self.default_maximum_density()?;
        self.equilibrium_properties_with_max_density(flash, max_density)
    }

    /// Molar `V/H/S/U` and equilibrium `Cp` using an explicit upper density bound.
    pub fn equilibrium_properties_with_max_density(
        &self,
        flash: &FlashResult,
        max_density: f64,
    ) -> Result<EquilibriumProperties> {
        validate_pure_flash(flash)?;
        positive(max_density, "maximum density")?;
        let t = flash.temperature;
        let p = flash.pressure;
        let prepared = self.prepare(t)?;
        let eq = self.mbwr().prepare_equilibrium(t, max_density)?;
        if flash.phase != FlashPhase::TwoPhase {
            let v = validated_homogeneous_volume(self.mbwr(), &eq, flash)?;
            return Ok(eq_properties(v, prepared.caloric_tv(v, 1.0)?));
        }
        let sat = eq.saturation_pressure()?;
        if (p - sat.pressure).abs() > 1e-8 * p {
            return Err(Error::InvalidInput(
                "pure MBWR split is off the coexistence curve",
            ));
        }
        let beta = flash.vapor_fraction;
        let l = prepared.caloric_tv(sat.liquid_volume, 1.0)?;
        let v = prepared.caloric_tv(sat.vapor_volume, 1.0)?;
        let weighted = |a: f64, b: f64| (1.0 - beta) * a + beta * b;
        Ok(EquilibriumProperties {
            volume: weighted(sat.liquid_volume, sat.vapor_volume),
            enthalpy: weighted(l.enthalpy.value, v.enthalpy.value),
            entropy: weighted(l.entropy.value, v.entropy.value),
            internal_energy: weighted(l.internal_energy.value, v.internal_energy.value),
            heat_capacity: None,
        })
    }

    /// Pure MBWR PH flash recovering temperature and phase amounts from pressure
    /// `[Pa]` and molar enthalpy `[J/mol]`.
    pub fn ph_flash(&self, p: f64, enthalpy: f64) -> Result<FlashResult> {
        self.ph_flash_with_options(p, enthalpy, CaloricFlashOptions::default())
    }

    /// Pure MBWR PS flash recovering temperature and phase amounts from pressure
    /// `[Pa]` and molar entropy `[J/(mol K)]`.
    pub fn ps_flash(&self, p: f64, entropy: f64) -> Result<FlashResult> {
        self.ps_flash_with_options(p, entropy, CaloricFlashOptions::default())
    }

    /// Pure MBWR PH flash with explicit solver options.
    pub fn ph_flash_with_options(
        &self,
        p: f64,
        enthalpy: f64,
        options: CaloricFlashOptions,
    ) -> Result<FlashResult> {
        self.caloric_flash(p, enthalpy, Mode::Enthalpy, options)
    }

    /// Pure MBWR PS flash with explicit solver options.
    pub fn ps_flash_with_options(
        &self,
        p: f64,
        entropy: f64,
        options: CaloricFlashOptions,
    ) -> Result<FlashResult> {
        self.caloric_flash(p, entropy, Mode::Entropy, options)
    }

    /// Coupled local 2D `(ln T, ln rho)` Newton correction for homogeneous MBWR
    /// PH/PS states near the critical point where isobaric `Cp` becomes too steep
    /// for a temperature-only bracket to close `options.scaled_tolerance`.
    #[allow(clippy::too_many_arguments)]
    fn coupled_caloric(
        &self,
        p_spec: f64,
        target: f64,
        mode: Mode,
        options: CaloricFlashOptions,
        branch: FlashPhase,
        max_density: f64,
        mut t: f64,
        mut rho: f64,
    ) -> Result<FlashResult> {
        let cal_scale = |temp: f64| match mode {
            Mode::Enthalpy => R * temp,
            Mode::Entropy => R,
        };
        let eval_jac = |temp: f64, dens: f64| -> Result<(f64, f64, f64, f64, f64, f64, f64)> {
            let v = 1.0 / dens;
            let st = self.caloric_tv(temp, v, 1.0)?;
            let p_val = st.pressure.value;
            let p_ln_t = temp * st.pressure.dt;
            let p_ln_rho = -v * st.pressure.dv;
            let (q, q_ln_t, q_ln_rho) = match mode {
                Mode::Enthalpy => (
                    st.enthalpy.value,
                    temp * st.enthalpy.dt,
                    -v * st.enthalpy.dv,
                ),
                Mode::Entropy => (st.entropy.value, temp * st.entropy.dt, -v * st.entropy.dv),
            };
            Ok((
                p_val,
                p_ln_t,
                p_ln_rho,
                q,
                q_ln_t,
                q_ln_rho,
                -st.pressure.dv,
            ))
        };
        let norm = |p: f64, q: f64, temp: f64, dens: f64| -> f64 {
            ((p - p_spec) / (p_spec.abs() + R * temp * dens))
                .abs()
                .max((q - target).abs() / cal_scale(temp))
        };
        for iteration in 1..=40.min(options.max_iterations) {
            if !t.is_finite()
                || t < options.minimum_temperature
                || t > options.maximum_temperature
                || !rho.is_finite()
                || rho <= 0.0
                || rho > max_density
            {
                return Err(Error::NotConverged(
                    "coupled MBWR caloric trial outside bounds",
                ));
            }
            let (p_val, p_ln_t, p_ln_rho, q, q_ln_t, q_ln_rho, mech) = eval_jac(t, rho)?;
            let p_scale = p_spec.abs() + R * t * rho;
            let p_err = (p_val - p_spec).abs();
            let p_tol = 32.0 * f64::EPSILON * p_scale;
            let q_err = (q - target).abs() / cal_scale(t);
            if p_err <= p_tol && q_err <= options.scaled_tolerance && mech > 0.0 {
                let mut fl = homogeneous(t, p_spec, 1.0 / rho, branch);
                fl.liquid = vec![1.0];
                fl.vapor = vec![1.0];
                fl.iterations = iteration;
                let props = self.equilibrium_properties_with_max_density(&fl, max_density)?;
                let pub_val = match mode {
                    Mode::Enthalpy => props.enthalpy,
                    Mode::Entropy => props.entropy,
                };
                if (pub_val - target).abs() <= options.scaled_tolerance * cal_scale(t) {
                    return Ok(fl);
                }
            }
            if !(p_val.is_finite() && p_val > 0.0 && mech.is_finite() && mech > 0.0) {
                return Err(Error::NotConverged(
                    "coupled MBWR caloric state is not mechanically stable",
                ));
            }
            let a = p_ln_t / p_spec;
            let b = p_ln_rho / p_spec;
            let c = q_ln_t / cal_scale(t);
            let d = q_ln_rho / cal_scale(t);
            let det = a * d - b * c;
            let det_scale = (a * d).abs() + (b * c).abs();
            if !det.is_finite()
                || det.abs() <= 64.0 * f64::EPSILON * det_scale.max(f64::MIN_POSITIVE)
            {
                return Err(Error::NotConverged(
                    "singular coupled MBWR caloric Jacobian",
                ));
            }
            let rp = (p_val - p_spec) / p_spec;
            let rc = (q - target) / cal_scale(t);
            let d_ln_t = ((-rp * d + b * rc) / det).clamp(-0.25, 0.25);
            let d_ln_rho = ((c * rp - a * rc) / det).clamp(-0.5, 0.5);
            let cur_norm = norm(p_val, q, t, rho);
            let mut frac = 1.0;
            let mut accepted = None;
            for _ in 0..28 {
                let nt = t * (frac * d_ln_t).exp();
                let nrho = rho * (frac * d_ln_rho).exp();
                if nt >= options.minimum_temperature
                    && nt <= options.maximum_temperature
                    && nrho > 0.0
                    && nrho <= max_density
                    && let Ok((np, _, _, nq, _, _, nmech)) = eval_jac(nt, nrho)
                    && np > 0.0
                    && nmech > 0.0
                    && norm(np, nq, nt, nrho) < cur_norm
                {
                    accepted = Some((nt, nrho));
                    break;
                }
                frac *= 0.5;
            }
            (t, rho) = accepted.ok_or(Error::NotConverged("coupled MBWR caloric backtracking"))?;
        }
        Err(Error::NotConverged("coupled MBWR caloric flash"))
    }

    fn caloric_flash(
        &self,
        p: f64,
        target: f64,
        mode: Mode,
        mut options: CaloricFlashOptions,
    ) -> Result<FlashResult> {
        positive(p, "pressure")?;
        positive(options.minimum_temperature, "minimum temperature")?;
        positive(options.maximum_temperature, "maximum temperature")?;
        positive(options.scaled_tolerance, "caloric residual tolerance")?;
        if !target.is_finite()
            || options.minimum_temperature >= options.maximum_temperature
            || options.max_iterations == 0
            || options
                .temperature_guess
                .is_some_and(|t| !t.is_finite() || t <= 0.0)
        {
            return Err(Error::InvalidInput(
                "finite caloric specification and valid temperature bounds required",
            ));
        }
        let max_density = self.default_maximum_density()?;
        let value = |state: &MbwrTvProperties| match mode {
            Mode::Enthalpy => state.enthalpy.value,
            Mode::Entropy => state.entropy.value,
        };
        let c = self.resolved_critical_point()?;
        let mut phase = FlashPhase::Single;
        if p < c.pressure {
            match self.resolve_saturation_for_caloric(p, c, max_density)? {
                SaturationResolution::Resolved(sat) => {
                    let prep_sat = self.prepare(sat.temperature)?;
                    let l_state = prep_sat.caloric_tv(sat.liquid_volume, 1.0)?;
                    let v_state = prep_sat.caloric_tv(sat.vapor_volume, 1.0)?;
                    let l = value(&l_state);
                    let v = value(&v_state);
                    if v <= l {
                        return Err(Error::NotConverged(
                            "positive MBWR latent caloric difference required",
                        ));
                    }
                    // Certify every returned coexistence state (including any saturated
                    // endpoint snap at beta = 0 or beta = 1) against the caller's exact
                    // caloric residual tolerance `options.scaled_tolerance * cal_scale`
                    // so neighboring homogeneous states are never reclassified off-target.
                    let cal_scale = match mode {
                        Mode::Enthalpy => R * sat.temperature,
                        Mode::Entropy => R,
                    };
                    let check_bounds =
                        |cand: Saturation, lc: f64, vc: f64| -> Result<Option<FlashResult>> {
                            if vc <= lc {
                                return Ok(None);
                            }
                            let c_scale = match mode {
                                Mode::Enthalpy => R * cand.temperature,
                                Mode::Entropy => R,
                            };
                            let c_tol = options.scaled_tolerance * c_scale;
                            if target >= lc - c_tol && target <= vc + c_tol {
                                if cand.temperature < options.minimum_temperature
                                    || cand.temperature > options.maximum_temperature
                                {
                                    return Err(Error::InvalidInput(
                                        "caloric specification outside temperature bounds",
                                    ));
                                }
                                let beta = ((target - lc) / (vc - lc)).clamp(0.0, 1.0);
                                let returned_val = (1.0 - beta) * lc + beta * vc;
                                if (returned_val - target).abs() <= c_tol {
                                    return Ok(Some(split(cand, beta)));
                                }
                            }
                            Ok(None)
                        };
                    if let Some(coex) = check_bounds(sat, l, v)? {
                        return Ok(coex);
                    }
                    // If `target` sits just outside `[l, v]`, walk every consecutive
                    // representable temperature inside the tight coexistence pressure
                    // roundoff window (plus a local secant refinement when the window
                    // spans more than 16 ULPs) before classifying as homogeneous, so
                    // exact saturated endpoints retain TwoPhase identity across platforms
                    // while still certifying exact caller caloric closure.
                    let near_edge_band = 1e-3 * (v - l).max(cal_scale);
                    if (target < l && l - target <= near_edge_band)
                        || (target > v && target - v <= near_edge_band)
                    {
                        let p_tight = coexistence_pressure_tolerance(self.mbwr(), sat, p)
                            .unwrap_or(0.0)
                            .min(64.0 * f64::EPSILON * p);
                        let dt_span = if sat.dpdt.is_finite() && sat.dpdt > 0.0 && p_tight > 0.0 {
                            (p_tight / sat.dpdt).max(8.0 * f64::EPSILON * sat.temperature)
                        } else {
                            0.0
                        };
                        if dt_span > 0.0 {
                            let mut best_coex: Option<(f64, FlashResult)> = None;
                            let try_candidate = |t_try: f64,
                                                 best_coex: &mut Option<(f64, FlashResult)>|
                             -> Result<()> {
                                if !(t_try > 0.0 && t_try < c.temperature) {
                                    return Ok(());
                                }
                                if let Ok(cand) = self.saturation_pressure(t_try, max_density) {
                                    let dp = (cand.pressure - p).abs();
                                    if dp <= p_tight {
                                        let prep_c = self.prepare(cand.temperature)?;
                                        let lc =
                                            value(&prep_c.caloric_tv(cand.liquid_volume, 1.0)?);
                                        let vc = value(&prep_c.caloric_tv(cand.vapor_volume, 1.0)?);
                                        if let Some(coex) = check_bounds(cand, lc, vc)?
                                            && best_coex
                                                .as_ref()
                                                .is_none_or(|(best_dp, _)| dp < *best_dp)
                                        {
                                            *best_coex = Some((dp, coex));
                                        }
                                    }
                                }
                                Ok(())
                            };
                            for dir in [-1_i32, 1_i32] {
                                let mut t_cur = sat.temperature;
                                for _ in 0..24 {
                                    t_cur = if dir < 0 {
                                        t_cur.next_down()
                                    } else {
                                        t_cur.next_up()
                                    };
                                    if (t_cur - sat.temperature).abs() > dt_span {
                                        break;
                                    }
                                    try_candidate(t_cur, &mut best_coex)?;
                                }
                            }
                            if best_coex.is_none() {
                                for &frac in
                                    &[0.1, -0.1, 0.25, -0.25, 0.5, -0.5, 0.75, -0.75, 1.0, -1.0]
                                {
                                    try_candidate(
                                        sat.temperature + frac * dt_span,
                                        &mut best_coex,
                                    )?;
                                }
                            }
                            if let Some((_, coex)) = best_coex {
                                return Ok(coex);
                            }
                        }
                    }
                    if target < l {
                        phase = FlashPhase::Liquid;
                        options.maximum_temperature =
                            options.maximum_temperature.min(sat.temperature);
                    } else {
                        phase = FlashPhase::Vapor;
                        options.minimum_temperature =
                            options.minimum_temperature.max(sat.temperature);
                    }
                }
                SaturationResolution::UnresolvedNearCritical { highest } => {
                    // Pressure lies inside the tiny near-critical band where coexistence
                    // cannot be resolved. Allow certified homogeneous targets strictly
                    // outside the unresolved interval [highest.temperature, c.temperature].
                    let t_low = highest.temperature;
                    let t_high = c.temperature;
                    let v_low = self
                        .mbwr()
                        .prepare_equilibrium(t_low, max_density)?
                        .volume(p, Phase::MinimumGibbs)?;
                    let val_low = value(&self.caloric_tv(t_low, v_low, 1.0)?);
                    let v_high = self
                        .mbwr()
                        .prepare_equilibrium(t_high, max_density)?
                        .volume(p, Phase::MinimumGibbs)?;
                    let val_high = value(&self.caloric_tv(t_high, v_high, 1.0)?);
                    if target < val_low {
                        phase = FlashPhase::Liquid;
                        options.maximum_temperature = options.maximum_temperature.min(t_low);
                    } else if target > val_high {
                        phase = FlashPhase::Single;
                        options.minimum_temperature = options.minimum_temperature.max(t_high);
                    } else {
                        return Err(Error::NotConverged(
                            "unable to resolve near-critical MBWR saturation interval",
                        ));
                    }
                }
            }
        }
        if options.minimum_temperature >= options.maximum_temperature {
            return Err(Error::InvalidInput(
                "caloric specification outside temperature bounds",
            ));
        }
        let initial = options
            .temperature_guess
            .unwrap_or(c.temperature)
            .clamp(options.minimum_temperature, options.maximum_temperature);
        let req_phase = match phase {
            FlashPhase::Liquid => Phase::Liquid,
            FlashPhase::Vapor => Phase::Vapor,
            _ => Phase::MinimumGibbs,
        };
        let best_seed = std::cell::Cell::new((f64::INFINITY, initial, f64::NAN));
        let evaluate = |t: f64| -> Result<(FlashResult, EquilibriumProperties)> {
            let eq = self.mbwr().prepare_equilibrium(t, max_density)?;
            let v = eq
                .volume(p, req_phase)
                .or_else(|_| eq.volume(p, Phase::MinimumGibbs))?;
            let state = self.caloric_tv(t, v, 1.0)?;
            let val = value(&state);
            let err = (val - target).abs();
            if err.is_finite() && err < best_seed.get().0 {
                best_seed.set((err, t, v));
            }
            Ok((homogeneous(t, p, v, phase), eq_properties(v, state)))
        };
        let mut result = match solve_scalar(target, mode, initial, options, &evaluate) {
            Ok(mut fl) => {
                fl.liquid = vec![1.0];
                fl.vapor = vec![1.0];
                let props = self.equilibrium_properties_with_max_density(&fl, max_density)?;
                let pub_val = match mode {
                    Mode::Enthalpy => props.enthalpy,
                    Mode::Entropy => props.entropy,
                };
                let pub_scale = match mode {
                    Mode::Enthalpy => R * fl.temperature,
                    Mode::Entropy => R,
                };
                if (pub_val - target).abs() <= options.scaled_tolerance * pub_scale {
                    fl
                } else {
                    self.coupled_caloric(
                        p,
                        target,
                        mode,
                        options,
                        phase,
                        max_density,
                        fl.temperature,
                        1.0 / props.volume,
                    )?
                }
            }
            Err(Error::NotConverged(_)) => {
                let (_, seed_t, seed_v) = best_seed.get();
                if seed_t.is_finite() && seed_v.is_finite() && seed_v > 0.0 {
                    self.coupled_caloric(
                        p,
                        target,
                        mode,
                        options,
                        phase,
                        max_density,
                        seed_t,
                        1.0 / seed_v,
                    )?
                } else {
                    return Err(Error::NotConverged("MBWR caloric temperature solve"));
                }
            }
            Err(e) => return Err(e),
        };
        result.liquid = vec![1.0];
        result.vapor = vec![1.0];
        Ok(result)
    }

    /// Fluid equilibrium at positive temperature `[K]` and molar volume `[m^3/mol]`.
    pub fn equilibrium_tv(&self, t: f64, volume: f64) -> Result<MbwrEquilibriumTv> {
        positive(volume, "molar volume")?;
        let base_max = self.default_maximum_density()?;
        let max_density = base_max.max(1.25 / volume);
        self.equilibrium_tv_with_max_density(t, volume, max_density)
    }

    /// Fluid equilibrium at `(T, v)` with an explicit upper density bound.
    pub fn equilibrium_tv_with_max_density(
        &self,
        t: f64,
        volume: f64,
        max_density: f64,
    ) -> Result<MbwrEquilibriumTv> {
        positive(t, "temperature")?;
        positive(volume, "molar volume")?;
        positive(max_density, "maximum density")?;
        if 1.0 / volume > max_density {
            return Err(Error::InvalidInput(
                "MBWR equilibrium density exceeds maximum density bound",
            ));
        }
        let prepared = self.prepare(t)?;
        let critical = self.resolved_critical_point()?;
        let eq = if t < critical.temperature {
            Some(self.mbwr().prepare_equilibrium(t, max_density)?)
        } else {
            None
        };
        if let Some(eq) = &eq
            && let Ok(sat) = eq.saturation_pressure()
            && volume >= sat.liquid_volume
            && volume <= sat.vapor_volume
        {
            let beta = (volume - sat.liquid_volume) / (sat.vapor_volume - sat.liquid_volume);
            let liquid = prepared.caloric_tv(sat.liquid_volume, 1.0)?;
            let vapor = prepared.caloric_tv(sat.vapor_volume, 1.0)?;
            let weight = |l: f64, v: f64| (1.0 - beta) * l + beta * v;
            let u = weight(liquid.internal_energy.value, vapor.internal_energy.value);
            let entropy = weight(liquid.entropy.value, vapor.entropy.value);
            let response = |state: &MbwrTvProperties| {
                let dpt = state.pressure.dt - sat.dpdt;
                state.heat_capacity_v - t * (dpt * dpt) / state.pressure.dv
            };
            let cv = weight(response(&liquid), response(&vapor));
            positive(cv, "positive finite MBWR equilibrium Cv")?;
            let properties = EquilibriumProperties {
                volume,
                enthalpy: u + sat.pressure * volume,
                entropy,
                internal_energy: u,
                heat_capacity: None,
            };
            if !properties.enthalpy.is_finite() || !entropy.is_finite() || !u.is_finite() {
                return Err(Error::InvalidInput(
                    "non-finite MBWR coexistence properties",
                ));
            }
            return Ok(MbwrEquilibriumTv {
                flash: split(sat, beta),
                properties,
                heat_capacity_v: cv,
            });
        }
        let state = prepared.caloric_tv(volume, 1.0)?;
        positive(state.pressure.value, "positive MBWR equilibrium pressure")?;
        positive(state.heat_capacity_v, "positive finite MBWR equilibrium Cv")?;
        let stiffness_roundoff = 32.0 * f64::EPSILON * R * t / (volume * volume);
        if state.pressure.dv > stiffness_roundoff {
            return Err(Error::NoPhysicalRoot);
        }
        if let Some(eq) = eq {
            let v = eq.volume(state.pressure.value, Phase::MinimumGibbs)?;
            if (v - volume).abs() > 1e-7 * volume {
                return Err(Error::NotConverged(
                    "MBWR TV state is not the minimum-Gibbs branch",
                ));
            }
        }
        Ok(MbwrEquilibriumTv {
            flash: homogeneous(t, state.pressure.value, volume, FlashPhase::Single),
            properties: eq_properties(volume, state),
            heat_capacity_v: state.heat_capacity_v,
        })
    }

    /// Recover pure MBWR equilibrium from molar internal energy `U` `[J/mol]`
    /// and molar volume `V` `[m^3/mol]`.
    pub fn uv_flash(&self, energy: f64, volume: f64) -> Result<FlashResult> {
        self.uv_flash_with_options(energy, volume, VolumeFlashOptions::default())
    }

    /// Recover pure MBWR equilibrium from molar entropy `S` `[J/(mol K)]`
    /// and molar volume `V` `[m^3/mol]`.
    pub fn sv_flash(&self, entropy: f64, volume: f64) -> Result<FlashResult> {
        self.sv_flash_with_options(entropy, volume, VolumeFlashOptions::default())
    }

    /// Recover pure MBWR UV equilibrium with explicit options.
    pub fn uv_flash_with_options(
        &self,
        energy: f64,
        volume: f64,
        options: VolumeFlashOptions,
    ) -> Result<FlashResult> {
        self.volume_flash(energy, volume, IsochoricSpec::Energy, options)
    }

    /// Recover pure MBWR SV equilibrium with explicit options.
    pub fn sv_flash_with_options(
        &self,
        entropy: f64,
        volume: f64,
        options: VolumeFlashOptions,
    ) -> Result<FlashResult> {
        self.volume_flash(entropy, volume, IsochoricSpec::Entropy, options)
    }

    fn volume_flash(
        &self,
        target: f64,
        volume: f64,
        spec: IsochoricSpec,
        options: VolumeFlashOptions,
    ) -> Result<FlashResult> {
        positive(volume, "molar volume")?;
        positive(options.minimum_temperature, "minimum temperature")?;
        positive(options.maximum_temperature, "maximum temperature")?;
        positive(options.minimum_pressure, "minimum pressure")?;
        positive(options.maximum_pressure, "maximum pressure")?;
        positive(options.scaled_tolerance, "volume flash tolerance")?;
        if !target.is_finite()
            || options.minimum_temperature >= options.maximum_temperature
            || options.minimum_pressure >= options.maximum_pressure
            || options.max_iterations == 0
            || options
                .temperature_guess
                .is_some_and(|v| !v.is_finite() || v <= 0.0)
            || options
                .pressure_guess
                .is_some_and(|v| !v.is_finite() || v <= 0.0)
        {
            return Err(Error::InvalidInput(
                "finite volume specification and valid flash bounds/guesses required",
            ));
        }
        let max_density = self.default_maximum_density()?.max(1.25 / volume);
        let critical = self.resolved_critical_point()?;
        let initial = options
            .temperature_guess
            .unwrap_or(critical.temperature)
            .clamp(options.minimum_temperature, options.maximum_temperature);
        let mut state = self
            .equilibrium_tv_with_max_density(initial, volume, max_density)
            .or_else(|_| {
                self.equilibrium_tv_with_max_density(
                    critical
                        .temperature
                        .clamp(options.minimum_temperature, options.maximum_temperature),
                    volume,
                    max_density,
                )
            })
            .or_else(|_| {
                self.equilibrium_tv_with_max_density(
                    options.maximum_temperature,
                    volume,
                    max_density,
                )
            })?;
        let mut error = spec.value(&state) - target;
        let mut low = state.flash.temperature;
        let mut high = low;
        let direction = if error > 0.0 { -1.0 } else { 1.0 };
        let mut step = 0.1 * low;
        let mut bracketed = false;
        let accept = |mut state: MbwrEquilibriumTv, iterations: usize| -> Result<FlashResult> {
            if state.flash.pressure < options.minimum_pressure
                || state.flash.pressure > options.maximum_pressure
            {
                return Err(Error::InvalidInput(
                    "MBWR volume-flash pressure outside bounds",
                ));
            }
            state.flash.iterations = iterations;
            Ok(state.flash)
        };
        for _ in 0..40 {
            if error.abs() <= options.scaled_tolerance * spec.scale(state.flash.temperature) {
                return accept(state, 0);
            }
            let bounded_step = step.min(1.25 * (error / spec.slope(&state)).abs());
            let bounded_step = if direction < 0.0 {
                bounded_step.min(0.3 * state.flash.temperature)
            } else {
                bounded_step
            };
            let next = (state.flash.temperature + direction * bounded_step)
                .clamp(options.minimum_temperature, options.maximum_temperature);
            if next == state.flash.temperature {
                return Err(Error::InvalidInput(
                    "MBWR caloric specification outside temperature bounds",
                ));
            }
            let new = self.volume_trial(next, state.flash.temperature, volume, max_density)?;
            let new_error = spec.value(&new) - target;
            if new_error.signum() != error.signum() {
                low = state.flash.temperature.min(new.flash.temperature);
                high = state.flash.temperature.max(new.flash.temperature);
                state = new;
                error = new_error;
                bracketed = true;
                break;
            }
            step = (new.flash.temperature - state.flash.temperature).abs() * 2.0;
            state = new;
            error = new_error;
        }
        if !bracketed {
            return Err(Error::NotConverged("MBWR volume-flash temperature bracket"));
        }
        for i in 0..options.max_iterations {
            if error.abs() <= options.scaled_tolerance * spec.scale(state.flash.temperature) {
                return accept(state, i + 1);
            }
            if error < 0.0 {
                low = state.flash.temperature;
            } else {
                high = state.flash.temperature;
            }
            if high - low <= 8.0 * f64::EPSILON * state.flash.temperature {
                return Err(Error::NotConverged(
                    "MBWR volume-flash bracket has no closing root",
                ));
            }
            let newton = state.flash.temperature - error / spec.slope(&state);
            let next = if newton > low && newton < high {
                newton
            } else {
                low + (high - low) * 0.5
            };
            let anchor = if error < 0.0 { high } else { low };
            state = self.volume_trial(next, anchor, volume, max_density)?;
            error = spec.value(&state) - target;
        }
        Err(Error::NotConverged("MBWR volume-flash temperature solve"))
    }

    fn volume_trial(
        &self,
        mut t: f64,
        anchor: f64,
        volume: f64,
        max_density: f64,
    ) -> Result<MbwrEquilibriumTv> {
        let mut error = Error::NotConverged("MBWR volume-flash trial");
        for _ in 0..16 {
            match self.equilibrium_tv_with_max_density(t, volume, max_density) {
                Ok(state) => return Ok(state),
                Err(e) => error = e,
            }
            t = (t + anchor) * 0.5;
            if t == anchor {
                break;
            }
        }
        Err(error)
    }
}

pub(super) fn validate_pure_flash(f: &FlashResult) -> Result<()> {
    positive(f.temperature, "temperature")?;
    positive(f.pressure, "pressure")?;
    if f.feed.len() != 1 || f.feed[0] != 1.0 || f.liquid.len() != 1 || f.vapor.len() != 1 {
        return Err(Error::InvalidInput("pure normalized flash required"));
    }
    if f.phase == FlashPhase::TwoPhase {
        if f.liquid[0] != 1.0 || f.vapor[0] != 1.0 {
            return Err(Error::InvalidInput("pure normalized flash required"));
        }
        let b = f.vapor_fraction;
        if !b.is_finite()
            || !(0.0..=1.0).contains(&b)
            || !f.liquid_fraction.is_finite()
            || (f.liquid_fraction + b - 1.0).abs() > 1e-12
        {
            return Err(Error::InvalidInput(
                "physical pure two-phase amounts required",
            ));
        }
    }
    Ok(())
}
