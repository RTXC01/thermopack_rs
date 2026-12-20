//! Native equilibrium response and acoustic properties for pure PeTS argon.
use super::*;
use crate::caloric::EquilibriumResponse;
use crate::{FlashPhase, FlashResult, Phase, Saturation};

impl Pets {
    /// Equilibrium TP response, including phase-stability validation.
    /// A pure two-phase TP state is constrained to saturation and returns `None`.
    pub fn equilibrium_response(&self, flash: &FlashResult) -> Result<Option<EquilibriumResponse>> {
        validate_flash(flash)?;
        let eq = self.prepare_equilibrium(flash.temperature)?;
        if flash.phase == FlashPhase::TwoPhase {
            validate_coexistence(eq.saturation_pressure()?, flash)?;
            return Ok(None);
        }
        let v = homogeneous_volume(&eq, flash)?;
        let prep = eq.prepared();
        let state = prep.caloric_tv(v, 1.0)?;
        let p = state.pressure;
        let Some(cp) = state.heat_capacity_p else {
            return Ok(None);
        };
        if p.dv == 0.0 || !p.dv.is_finite() {
            return Ok(None);
        }
        let result = EquilibriumResponse {
            heat_capacity: cp,
            volume_dt: -p.dt / p.dv,
            volume_dp: 1.0 / p.dv,
        };
        Ok((cp > 0.0
            && [result.heat_capacity, result.volume_dt, result.volume_dp]
                .iter()
                .all(|x| x.is_finite()))
        .then_some(result))
    }

    /// Equilibrium sound speed, including quality redistribution on coexistence.
    pub fn equilibrium_speed_of_sound(&self, flash: &FlashResult) -> Result<f64> {
        validate_flash(flash)?;
        let mass = self.molar_mass();
        positive(mass, "molar mass")?;
        let eq = self.prepare_equilibrium(flash.temperature)?;
        let prep = eq.prepared();
        if flash.phase != FlashPhase::TwoPhase {
            let v = homogeneous_volume(&eq, flash)?;
            return prep.speed_of_sound_tv(v, 1.0);
        }
        let sat = eq.saturation_pressure()?;
        validate_coexistence(sat, flash)?;
        coexistence_sound(&prep, sat, flash.vapor_fraction, mass)
    }

    /// Compatibility with the source TP sound wrapper (`sound_velocity_2ph` /
    /// `speed_of_sound`).
    pub fn baseline_equilibrium_speed_of_sound(&self, flash: &FlashResult) -> Result<f64> {
        validate_flash(flash)?;
        let mass = self.molar_mass();
        positive(mass, "molar mass")?;
        let eq = self.prepare_equilibrium(flash.temperature)?;
        let prep = eq.prepared();
        if flash.phase != FlashPhase::TwoPhase {
            let v = homogeneous_volume(&eq, flash)?;
            return prep.baseline_speed_of_sound_tv(v, 1.0);
        }
        let sat = eq.saturation_pressure()?;
        validate_coexistence(sat, flash)?;
        let vl = prep
            .baseline_volume_iteration(flash.pressure, Phase::Liquid)?
            .volume;
        let vv = prep
            .baseline_volume_iteration(flash.pressure, Phase::Vapor)?
            .volume;
        let l = baseline_phase(&prep, flash.pressure, vl)?;
        let v = baseline_phase(&prep, flash.pressure, vv)?;
        let beta = flash.vapor_fraction;
        let mix = |a: f64, b: f64| (1.0 - beta) * a + beta * b;
        let t = flash.temperature;
        let p = flash.pressure;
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
        prep.baseline_speed_of_sound_tv(vl, 1.0)
    }
}

struct BaselinePhase {
    volume: f64,
    volume_dt: f64,
    volume_dp: f64,
    entropy_dt: f64,
    phi_dt: f64,
    phi_dp: f64,
}

fn baseline_phase(prep: &PreparedPets<'_>, p: f64, v: f64) -> Result<BaselinePhase> {
    let f = prep.residual_helmholtz(v, 1.0)?;
    let pr = prep.pressure_from(f, v, 1.0)?;
    if !pr.dv.is_finite() || pr.dv == 0.0 {
        return Err(Error::NoPhysicalRoot);
    }
    let t = prep.t;
    let dv_dt = -pr.dt / pr.dv;
    let dv_dp = 1.0 / pr.dv;
    let ideal = prep.model.ideal.properties(t, p)?;
    // s(T, P) = s_id(T, P) - R*(f + t*f_t) + R*ln(Z)
    // ds/dT|_P = cp_id/T - R*(2*f_t + t*f_tt) + R*(1/T + dv_dt/v) - R*(f_v + t*f_tv)*dv_dt
    // Exact relation from (dS/dT)_P = Cp / T = (Cv - T*(dP/dT)^2/(dP/dV)) / T:
    let cv = (ideal.enthalpy_dt - R) - R * (2.0 * t * f.dt + t * t * f.dtt);
    let cp = cv - t * (pr.dt * pr.dt) / pr.dv;
    let entropy_dt = cp / t;
    // ln(phi) = f_n - ln(Z), Z = P*V/(R*T)
    // d(ln phi)/dT|_P = f_tn + f_vn*dv_dt - (dv_dt/v - 1/t)
    // d(ln phi)/dP|_T = f_vn*dv_dp - (dv_dp/v + 1/p) = (v/(R*T) - 1/p)
    let phi_dt = f.dtn + f.dvn * dv_dt - dv_dt / v + 1.0 / t;
    let phi_dp = v / (R * t) - 1.0 / p;
    let out = BaselinePhase {
        volume: v,
        volume_dt: dv_dt,
        volume_dp: dv_dp,
        entropy_dt,
        phi_dt,
        phi_dp,
    };
    if [
        out.volume,
        out.volume_dt,
        out.volume_dp,
        out.entropy_dt,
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

fn coexistence_sound(
    prep: &PreparedPets<'_>,
    sat: Saturation,
    beta: f64,
    mass: f64,
) -> Result<f64> {
    let cv_l = phase_equilibrium_cv(prep, sat.dpdt, sat.liquid_volume)?;
    let cv_v = phase_equilibrium_cv(prep, sat.dpdt, sat.vapor_volume)?;
    let cv = (1.0 - beta) * cv_l + beta * cv_v;
    let volume = (1.0 - beta) * sat.liquid_volume + beta * sat.vapor_volume;
    let c2 = volume * volume * prep.t * (sat.dpdt * sat.dpdt) / (mass * cv);
    if c2.is_finite() && c2 > 0.0 {
        Ok(c2.sqrt())
    } else {
        Err(Error::NoPhysicalRoot)
    }
}

fn phase_equilibrium_cv(prep: &PreparedPets<'_>, slope: f64, volume: f64) -> Result<f64> {
    let st = prep.caloric_tv(volume, 1.0)?;
    if st.pressure.dv >= 0.0 || !st.pressure.dv.is_finite() {
        return Err(Error::NoPhysicalRoot);
    }
    let dpt = st.pressure.dt - slope;
    let cv = st.heat_capacity_v - prep.t * (dpt * dpt) / st.pressure.dv;
    if cv.is_finite() && cv > 0.0 {
        Ok(cv)
    } else {
        Err(Error::NoPhysicalRoot)
    }
}

fn homogeneous_volume(eq: &PetsEquilibrium<'_>, flash: &FlashResult) -> Result<f64> {
    let phase = match flash.phase {
        FlashPhase::Liquid => Phase::Liquid,
        FlashPhase::Vapor => Phase::Vapor,
        FlashPhase::Single => Phase::MinimumGibbs,
        FlashPhase::TwoPhase => unreachable!(),
    };
    eq.volume(flash.pressure, phase)
        .or_else(|_| eq.volume(flash.pressure, Phase::MinimumGibbs))
}

fn validate_flash(flash: &FlashResult) -> Result<()> {
    if flash.feed != [1.0] {
        return Err(Error::InvalidInput("PeTS requires pure normalized feed"));
    }
    positive(flash.temperature, "temperature")?;
    positive(flash.pressure, "pressure")?;
    Ok(())
}

fn validate_coexistence(sat: Saturation, flash: &FlashResult) -> Result<()> {
    if !flash.vapor_fraction.is_finite()
        || !flash.liquid_fraction.is_finite()
        || !(0.0..=1.0).contains(&flash.vapor_fraction)
        || (flash.vapor_fraction + flash.liquid_fraction - 1.0).abs() > 1e-9
    {
        return Err(Error::InvalidInput("invalid two-phase fractions"));
    }
    if (flash.pressure - sat.pressure).abs() > 1e-6 * sat.pressure.max(1.0) {
        return Err(Error::InvalidInput(
            "two-phase flash is not on the PeTS coexistence curve",
        ));
    }
    Ok(())
}
