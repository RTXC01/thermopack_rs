//! Generic single-phase, two-phase, TV, and fluid-solid speed of sound.
//!
//! Ported from `src/speed_of_sound.f90` generically over [`ThermoModel`] and
//! [`SolidEos`].
//! Copyright thermotools and Contributors. Apache-2.0.

use crate::eosdata::{PhaseFlag, PropertyContribution};
use crate::error::positive;
use crate::ideal_eos::normalize_composition;
use crate::numerics::solve_symmetric_in_place;
use crate::solideos::{FluidSolidModel, SolidEos};
use crate::state_functions::StateSpec;
use crate::thermo_model::{ThermoEos, ThermoModel, TwoPhaseState};
use crate::{Error, Phase, R, Result};

impl ThermoModel {
    /// Single-phase speed of sound [m/s] from `(T, P, z, phase)`
    /// (`speed_of_sound::singlePhaseSpeedOfSound`).
    ///
    /// Returns `0.0` when isentropic `(dv / dP)_S >= 0`, matching Fortran.
    pub fn single_phase_speed_of_sound(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        phase: Phase,
    ) -> Result<f64> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        if let ThermoEos::Ideal(m) = self.eos()
            && self.apparent().is_none()
        {
            return m.speed_of_sound(t, z);
        }
        let s = self.entropy(t, p, z, phase, false)?;
        let v = self.specific_volume(t, p, z, phase)?;
        let dt_dp = -s.dp / s.dt;
        let dv_dp_s = v.dp + v.dt * dt_dp;
        if dv_dp_s < 0.0 && dv_dp_s.is_finite() {
            let mw_kg = self.molar_mass_per_apparent_mol_kg(z)?;
            positive(mw_kg, "molar mass")?;
            let c2 = -(v.value * v.value) / (mw_kg * dv_dp_s);
            if c2.is_finite() && c2 > 0.0 {
                return Ok(c2.sqrt());
            }
        }
        Ok(0.0)
    }

    /// Two-phase equilibrium speed of sound [m/s] (`speed_of_sound::twoPhaseSpeedOfSound`).
    ///
    /// Uses the symmetric SV Michelsen state matrix with phase redistribution.
    /// Falls back to single-phase liquid speed of sound when the SV solve fails
    /// or yields nonnegative `(dP / dV)_S`, matching Fortran `speed_of_sound.f90:95-107`.
    pub fn two_phase_speed_of_sound(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        let rgas = self.gas_constant();

        // Fortran twoPhaseSpeedOfSound passes beta(1)=betaV, beta(2)=betaL, X(1,:)=Y, X(2,:)=X
        // into getStateFuncMatrix(t, p, Z, beta(2), beta(1), X(1,:), X(2,:), 'SV', ...).
        // The swapped phase order is algebraically identical to (betaV, betaL, X, Y) up to
        // sign of the first nc rows/columns, which preserves the (nc+2, nc+2) response.
        let mut sys = self.get_state_func_matrix(state, StateSpec::Sv, [0.0, 0.0], false)?;
        let dim = sys.dim;
        let v = rgas * t * sys.rhs[nc + 1] / p;
        sys.rhs.fill(0.0);
        sys.rhs[nc + 1] = p / (rgas * t);

        let mut pivots = vec![0isize; dim];
        let mut work = vec![0.0; dim];
        let solved =
            solve_symmetric_in_place(&mut sys.matrix, &mut sys.rhs, &mut pivots, &mut work)
                .unwrap_or(false);
        let dp_dv = if solved && sys.rhs[nc + 1].is_finite() {
            p * sys.rhs[nc + 1]
        } else {
            1.0
        };

        if dp_dv < 0.0 {
            let mw_kg = self.molar_mass_per_apparent_mol_kg(state.feed)?;
            positive(mw_kg, "molar mass")?;
            let c2 = -dp_dv * v * v / mw_kg;
            if c2.is_finite() && c2 > 0.0 {
                return Ok(c2.sqrt());
            }
        }
        self.single_phase_speed_of_sound(t, p, state.feed, Phase::Liquid)
    }

    /// Unified single- or two-phase fluid speed of sound [m/s]
    /// (`speed_of_sound::sound_velocity_2ph`).
    pub fn sound_velocity_2ph(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        if state.phase == PhaseFlag::TwoPhase {
            self.two_phase_speed_of_sound(state)
        } else {
            let ph = state.phase.to_fluid_phase()?;
            self.single_phase_speed_of_sound(state.temperature, state.pressure, state.feed, ph)
        }
    }

    /// Single-phase speed of sound [m/s] from extensive `(T [K], V [m^3], n [mol])`
    /// (`speed_of_sound::speed_of_sound_TV`).
    pub fn speed_of_sound_tv(&self, t: f64, v: f64, n: &[f64]) -> Result<f64> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let x = normalize_composition(n, self.num_components())?;
        let total: f64 = n.iter().sum();
        positive(total, "total moles")?;

        if let ThermoEos::Ideal(m) = self.eos()
            && self.apparent().is_none()
        {
            return m.speed_of_sound(t, &x);
        }
        let p_tv = self.pressure_tv_without_d2p_dv2(t, v, n, PropertyContribution::Overall)?;
        let s_tv = self.entropy_tv(t, v, n, PropertyContribution::Overall)?;
        let dt_dv = -s_tv.dv / s_tv.dt;
        let dp_dv_s = p_tv.dp_dv + p_tv.dp_dt * dt_dv;
        if dp_dv_s < 0.0 && dp_dv_s.is_finite() {
            let rho = total / v;
            let mw_kg = self.molar_mass_per_apparent_mol_kg(&x)?;
            positive(mw_kg, "molar mass")?;
            let dp_drho = -v * dp_dv_s / (rho * mw_kg);
            if dp_drho.is_finite() && dp_drho > 0.0 {
                return Ok(dp_drho.sqrt());
            }
        }
        Ok(0.0)
    }
}

impl<M: FluidSolidModel> SolidEos<M> {
    /// Physical fluid-solid equilibrium speed of sound [m/s]
    /// (`speed_of_sound::solidSpeedOfSound` with the fluid `dvdt` term fixed).
    ///
    /// Fixes the upstream `src/speed_of_sound.f90:177` defect where
    /// `dVdt = betaF*dvsdt + (1.0-betaF)*dvsdt` used `dvsdt` in place of fluid `dvdt`.
    /// See [`SolidEos::baseline_solid_speed_of_sound`] for the exact legacy formula.
    #[allow(clippy::too_many_arguments)]
    pub fn solid_speed_of_sound(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        beta_f: f64,
        x_f: &[f64],
        x_s: &[f64],
        fluid_phase: Phase,
    ) -> Result<f64> {
        self.solid_speed_of_sound_impl(t, p, z, beta_f, x_f, x_s, fluid_phase, false)
    }

    /// Source-compatible fluid-solid equilibrium speed of sound [m/s] preserving
    /// the upstream `src/speed_of_sound.f90:177` `dVdt = dvsdt` expression.
    #[allow(clippy::too_many_arguments)]
    pub fn baseline_solid_speed_of_sound(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        beta_f: f64,
        x_f: &[f64],
        x_s: &[f64],
        fluid_phase: Phase,
    ) -> Result<f64> {
        self.solid_speed_of_sound_impl(t, p, z, beta_f, x_f, x_s, fluid_phase, true)
    }

    #[allow(clippy::too_many_arguments)]
    fn solid_speed_of_sound_impl(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        beta_f: f64,
        x_f: &[f64],
        x_s: &[f64],
        fluid_phase: Phase,
        baseline: bool,
    ) -> Result<f64> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let nc = self.fluid().num_components();
        if z.len() != nc || x_f.len() != nc || x_s.len() != nc {
            return Err(Error::InvalidInput(
                "compositions must match fluid model component count",
            ));
        }
        if !beta_f.is_finite() || beta_f <= 0.0 || beta_f > 1.0 {
            return Err(Error::InvalidInput(
                "fluid phase fraction must be in (0, 1]",
            ));
        }
        let js = x_s
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| a.total_cmp(b))
            .map(|(i, _)| i)
            .ok_or(Error::InvalidInput("non-empty solid composition required"))?;
        if !x_f[js].is_finite() || x_f[js] <= 0.0 {
            return Err(Error::InvalidInput(
                "positive solid-forming fluid mole fraction required",
            ));
        }

        let sfug = self.solid_thermo(t, p, x_s)?;
        let s_sol = self.solid_entropy(t, p, x_s)?;
        let v_sol = self.solid_specific_volume(t, p, x_s)?;

        let ffug = self.fluid().tp_fugacity(t, p, x_f, fluid_phase, true)?;
        let s_fl = self.fluid().tp_entropy(t, p, x_f, fluid_phase, true)?;
        let v_fl = self.fluid().tp_volume(t, p, x_f, fluid_phase, true)?;

        let dlnphi_dt = ffug
            .dln_phi_dt
            .as_deref()
            .ok_or(Error::InvalidInput("missing fluid dlnphi_dt"))?;
        let dlnphi_dp = ffug
            .dln_phi_dp
            .as_deref()
            .ok_or(Error::InvalidInput("missing fluid dlnphi_dp"))?;
        let dlnphi_dn = ffug
            .dln_phi_dn
            .as_deref()
            .ok_or(Error::InvalidInput("missing fluid dlnphi_dn"))?;
        let s_fl_dt = s_fl
            .dt
            .ok_or(Error::InvalidInput("missing fluid entropy dT"))?;
        let v_fl_dt = v_fl
            .dt
            .ok_or(Error::InvalidInput("missing fluid volume dT"))?;
        let v_fl_dp = v_fl
            .dp
            .ok_or(Error::InvalidInput("missing fluid volume dP"))?;

        let mut m = [0.0; 9];
        m[0] = 1.0 / (x_f[js] * beta_f) - 1.0 / beta_f + dlnphi_dn[js * nc + js] / beta_f;
        let m12 = t * (dlnphi_dt[js] - sfug.dln_fugacity_dt);
        let m13 = p * (dlnphi_dp[js] - sfug.dln_fugacity_dp);
        m[1] = m12;
        m[3] = m12;
        m[2] = m13;
        m[6] = m13;

        let ds_dt = t * (beta_f * s_fl_dt + (1.0 - beta_f) * s_sol.dt);
        m[4] = -ds_dt / R;

        let v_mix = beta_f * v_fl.value + (1.0 - beta_f) * v_sol.value;
        let dv_dp = beta_f * v_fl_dp + (1.0 - beta_f) * v_sol.dp;
        let dv_dt = if baseline {
            beta_f * v_sol.dt + (1.0 - beta_f) * v_sol.dt
        } else {
            beta_f * v_fl_dt + (1.0 - beta_f) * v_sol.dt
        };
        m[8] = p * p * dv_dp / (R * t);
        let m23 = p * dv_dt / R;
        m[5] = m23;
        m[7] = m23;

        let mut rhs = [0.0, 0.0, p / (R * t)];
        let mut pivots = [0isize; 3];
        let mut work = [0.0; 3];
        let ok = solve_symmetric_in_place(&mut m, &mut rhs, &mut pivots, &mut work)?;
        if !ok || !rhs[2].is_finite() {
            return Err(Error::NotConverged("solid speed-of-sound linear solve"));
        }

        let z_sum: f64 = z.iter().sum();
        positive(z_sum, "feed sum")?;
        let mw_g: f64 = z
            .iter()
            .enumerate()
            .map(|(i, &zi)| (zi / z_sum) * self.fluid().component_molar_mass(i))
            .sum();
        positive(mw_g, "molar mass")?;
        let dp_dv = p * rhs[2];
        let c2 = -1000.0 * dp_dv * v_mix * v_mix / mw_g;
        if !c2.is_finite() || c2 < 0.0 {
            return Err(Error::NotConverged(
                "non-positive squared solid sound speed",
            ));
        }
        Ok(c2.sqrt())
    }
}
