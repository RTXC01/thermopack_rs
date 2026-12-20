//! Native equilibrium response and acoustic properties for pure MBWR fluids.
//! Copyright thermotools and Contributors. Apache-2.0.

use super::mbwr_flash::validate_pure_flash;
use super::*;
use crate::caloric::EquilibriumResponse;
use crate::{FlashPhase, FlashResult, Phase, Saturation};

impl MbwrFluid {
    /// Equilibrium TP response `(Cp, dV/dT, dV/dP)` for homogeneous MBWR states.
    /// A pure two-phase TP state is constrained to saturation and returns `None`
    /// after validating coexistence pressure closure.
    pub fn equilibrium_response(&self, flash: &FlashResult) -> Result<Option<EquilibriumResponse>> {
        let max_density = self.default_maximum_density()?;
        self.equilibrium_response_with_max_density(flash, max_density)
    }

    /// Equilibrium TP response with an explicit upper density bound.
    pub fn equilibrium_response_with_max_density(
        &self,
        flash: &FlashResult,
        max_density: f64,
    ) -> Result<Option<EquilibriumResponse>> {
        validate_pure_flash(flash)?;
        positive(max_density, "maximum density")?;
        let eq = self
            .mbwr()
            .prepare_equilibrium(flash.temperature, max_density)?;
        if flash.phase == FlashPhase::TwoPhase {
            let sat = eq.saturation_pressure()?;
            validate_coexistence(sat, flash)?;
            return Ok(None);
        }
        let v = homogeneous_volume(&eq, flash)?;
        let st = self.prepare(flash.temperature)?.caloric_tv(v, 1.0)?;
        let Some(cp) = st.heat_capacity_p else {
            return Ok(None);
        };
        if st.pressure.dv == 0.0 || !st.pressure.dv.is_finite() {
            return Ok(None);
        }
        let result = EquilibriumResponse {
            heat_capacity: cp,
            volume_dt: -st.pressure.dt / st.pressure.dv,
            volume_dp: 1.0 / st.pressure.dv,
        };
        Ok((cp > 0.0
            && [result.heat_capacity, result.volume_dt, result.volume_dp]
                .iter()
                .all(|x| x.is_finite()))
        .then_some(result))
    }

    /// Equilibrium speed of sound `[m/s]`, including quality redistribution
    /// along an isentrope on pure coexistence.
    pub fn equilibrium_speed_of_sound(&self, flash: &FlashResult) -> Result<f64> {
        let max_density = self.default_maximum_density()?;
        self.equilibrium_speed_of_sound_with_max_density(flash, max_density)
    }

    /// Equilibrium speed of sound with an explicit upper density bound.
    pub fn equilibrium_speed_of_sound_with_max_density(
        &self,
        flash: &FlashResult,
        max_density: f64,
    ) -> Result<f64> {
        validate_pure_flash(flash)?;
        positive(max_density, "maximum density")?;
        let t = flash.temperature;
        let mass = self.molar_mass();
        positive(mass, "molar mass")?;
        let prep = self.prepare(t)?;
        let eq = self.mbwr().prepare_equilibrium(t, max_density)?;
        if flash.phase != FlashPhase::TwoPhase {
            let v = homogeneous_volume(&eq, flash)?;
            return prep
                .caloric_tv(v, 1.0)?
                .speed_of_sound
                .ok_or(Error::NoPhysicalRoot);
        }
        let sat = eq.saturation_pressure()?;
        validate_coexistence(sat, flash)?;
        coexistence_sound(&prep, sat, flash.vapor_fraction, mass)
    }

    /// Compatibility with Fortran's public `speed_of_sound` / `sound_velocity_2ph`
    /// TP wrapper for MBWR fluids (using source density iteration and the 3x3 SV
    /// matrix solve on coexistence).
    pub fn baseline_equilibrium_speed_of_sound(&self, flash: &FlashResult) -> Result<f64> {
        validate_pure_flash(flash)?;
        let t = flash.temperature;
        let p = flash.pressure;
        let mass = self.molar_mass();
        positive(mass, "molar mass")?;
        let params = self.mbwr().source_density_parameters()?;
        let dens_prep = self.mbwr().prepare_baseline_density(t, params)?;
        let prep = self.prepare(t)?;
        if flash.phase != FlashPhase::TwoPhase {
            let seed = match flash.phase {
                FlashPhase::Vapor => Phase::Vapor,
                FlashPhase::Liquid | FlashPhase::Single => Phase::Liquid,
                FlashPhase::TwoPhase => unreachable!(),
            };
            let iter = dens_prep.density(p, seed)?;
            let v = 1.0 / iter.density;
            return baseline_homogeneous_sound(&prep, p, v, mass);
        }
        let max_density = self.default_maximum_density()?;
        let sat = self.saturation_pressure(t, max_density)?;
        validate_coexistence(sat, flash)?;
        let vl = 1.0 / dens_prep.density(p, Phase::Liquid)?.density;
        let vv = 1.0 / dens_prep.density(p, Phase::Vapor)?.density;
        let l = baseline_phase(&prep, p, vl)?;
        let v = baseline_phase(&prep, p, vv)?;
        let beta = flash.vapor_fraction;
        let mix = |a: f64, b: f64| (1.0 - beta) * a + beta * b;
        let mut matrix = [
            0.0,
            t * (v.phi_dt - l.phi_dt),
            p * (v.phi_dp - l.phi_dp),
            0.0,
            -t * mix(l.entropy_dt, v.entropy_dt) / R,
            p * mix(l.volume_dt, v.volume_dt) / R,
            0.0,
            0.0,
            p * p * mix(l.volume_dp, v.volume_dp) / (R * t),
        ];
        let mut rhs = [0.0, 0.0, p / (R * t)];
        let mut pivots = [0; 3];
        let mut work = [0.0; 3];
        let solved = crate::numerics::solve_symmetric_in_place(
            &mut matrix,
            &mut rhs,
            &mut pivots,
            &mut work,
        );
        if matches!(solved, Ok(true)) && rhs[2].is_finite() && rhs[2] < 0.0 {
            let volume = mix(l.volume, v.volume);
            let c2 = -p * rhs[2] * volume * volume / mass;
            if c2.is_finite() && c2 > 0.0 {
                return Ok(c2.sqrt());
            }
        }
        baseline_homogeneous_sound(&prep, p, vl, mass)
    }
}

struct BaselinePhase {
    volume: f64,
    volume_dt: f64,
    volume_dp: f64,
    entropy_dt: f64,
    entropy_dp: f64,
    phi_dt: f64,
    phi_dp: f64,
}

fn baseline_phase(prep: &PreparedMbwrFluid<'_>, p: f64, v: f64) -> Result<BaselinePhase> {
    let st = prep.baseline_caloric_tp_at_volume(p, v, 1.0)?;
    let z = st.compressibility;
    let z_deriv = z.derivatives.ok_or(Error::NoPhysicalRoot)?;
    let s_deriv = st.entropy.derivatives.ok_or(Error::NoPhysicalRoot)?;
    let phi_deriv = st
        .ln_fugacity_coefficient
        .derivatives
        .ok_or(Error::NoPhysicalRoot)?;
    let t = prep.temperature;
    let rt = R * t;
    let volume = z.value * rt / p;
    let volume_dt = z_deriv.dt * rt / p + z.value * R / p;
    let volume_dp = z_deriv.dp * rt / p - z.value * rt / (p * p);
    let out = BaselinePhase {
        volume,
        volume_dt,
        volume_dp,
        entropy_dt: s_deriv.dt,
        entropy_dp: s_deriv.dp,
        phi_dt: phi_deriv.dt,
        phi_dp: phi_deriv.dp,
    };
    if [
        out.volume,
        out.volume_dt,
        out.volume_dp,
        out.entropy_dt,
        out.entropy_dp,
        out.phi_dt,
        out.phi_dp,
    ]
    .iter()
    .all(|x| x.is_finite())
    {
        Ok(out)
    } else {
        Err(Error::NoPhysicalRoot)
    }
}

fn baseline_homogeneous_sound(
    prep: &PreparedMbwrFluid<'_>,
    p: f64,
    v: f64,
    mass: f64,
) -> Result<f64> {
    let q = baseline_phase(prep, p, v)?;
    let dtdp = -q.entropy_dp / q.entropy_dt;
    let vp = q.volume_dp + q.volume_dt * dtdp;
    if vp < 0.0 && vp.is_finite() {
        Ok((-q.volume * q.volume / (mass * vp)).sqrt())
    } else {
        Ok(0.0)
    }
}

fn coexistence_sound(
    prep: &PreparedMbwrFluid<'_>,
    sat: Saturation,
    beta: f64,
    mass: f64,
) -> Result<f64> {
    let cv_l = phase_equilibrium_cv(prep, sat.dpdt, sat.liquid_volume)?;
    let cv_v = phase_equilibrium_cv(prep, sat.dpdt, sat.vapor_volume)?;
    let cv = (1.0 - beta) * cv_l + beta * cv_v;
    let volume = (1.0 - beta) * sat.liquid_volume + beta * sat.vapor_volume;
    let c2 = volume * volume * prep.temperature * (sat.dpdt * sat.dpdt) / (mass * cv);
    if c2.is_finite() && c2 > 0.0 {
        Ok(c2.sqrt())
    } else {
        Err(Error::NoPhysicalRoot)
    }
}

fn phase_equilibrium_cv(prep: &PreparedMbwrFluid<'_>, slope: f64, volume: f64) -> Result<f64> {
    let st = prep.caloric_tv(volume, 1.0)?;
    if st.pressure.dv >= 0.0 || !st.pressure.dv.is_finite() {
        return Err(Error::NoPhysicalRoot);
    }
    let dpt = st.pressure.dt - slope;
    let cv = st.heat_capacity_v - prep.temperature * (dpt * dpt) / st.pressure.dv;
    if cv.is_finite() && cv > 0.0 {
        Ok(cv)
    } else {
        Err(Error::NoPhysicalRoot)
    }
}

fn homogeneous_volume(eq: &crate::MbwrEquilibrium<'_>, flash: &FlashResult) -> Result<f64> {
    let phase = match flash.phase {
        FlashPhase::Liquid => Phase::Liquid,
        FlashPhase::Vapor => Phase::Vapor,
        FlashPhase::Single => Phase::MinimumGibbs,
        FlashPhase::TwoPhase => unreachable!(),
    };
    eq.volume(flash.pressure, phase)
        .or_else(|_| eq.volume(flash.pressure, Phase::MinimumGibbs))
}

fn validate_coexistence(sat: Saturation, flash: &FlashResult) -> Result<()> {
    if (flash.pressure - sat.pressure).abs() > 1e-8 * sat.pressure.max(flash.pressure) {
        return Err(Error::InvalidInput(
            "pure MBWR split is off the coexistence curve",
        ));
    }
    Ok(())
}
