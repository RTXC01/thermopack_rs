//! Generic Michelsen state-function Jacobians and two-phase thermodynamic response derivatives.
//!
//! Ported from `src/state_functions.f90` generically over [`ThermoModel`].
//! Copyright thermotools and Contributors. Apache-2.0.

use crate::eosdata::PhaseFlag;
use crate::error::positive;
use crate::numerics::{solve_linear_in_place, solve_symmetric_in_place};
use crate::thermo_model::{ThermoModel, TwoPhaseState};
use crate::{Error, Phase, PropertyContribution, Result};

const ALMOST_ZERO: f64 = 1.0e-100;
const SMALL: f64 = 1.0e-30;

/// Two-variable flash specification for Michelsen state matrices (`state_functions.f90`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum StateSpec {
    /// Fixed temperature and pressure (`TP` / `PT`), dimension `nc`.
    Tp,
    /// Fixed entropy and pressure (`SP` / `PS`), dimension `nc + 1`.
    Ps,
    /// Fixed enthalpy and pressure (`HP` / `PH`), dimension `nc + 1`.
    Ph,
    /// Fixed internal energy and volume (`UV`), dimension `nc + 2`.
    Uv,
    /// Fixed temperature and volume (`TV` / `VT`), dimension `nc + 1`.
    Tv,
    /// Fixed pressure and volume (`PV` / `VP`, non-symmetric), dimension `nc + 1`.
    Pv,
    /// Fixed entropy and volume (`SV`), dimension `nc + 2`.
    Sv,
    /// Fixed temperature and enthalpy (`TH` / `HT`, non-symmetric), dimension `nc + 1`.
    Th,
}

impl StateSpec {
    /// Parse a 2-character Fortran specification string (case-insensitive).
    pub fn from_code(spec: &str) -> Result<Self> {
        match spec.trim().to_ascii_uppercase().as_str() {
            "TP" | "PT" => Ok(Self::Tp),
            "SP" | "PS" => Ok(Self::Ps),
            "HP" | "PH" => Ok(Self::Ph),
            "UV" => Ok(Self::Uv),
            "TV" | "VT" => Ok(Self::Tv),
            "PV" | "VP" => Ok(Self::Pv),
            "SV" => Ok(Self::Sv),
            "TH" | "HT" => Ok(Self::Th),
            _ => Err(Error::InvalidInput("unknown state-function specification")),
        }
    }

    /// Dimension of the linear system for `nc` components.
    #[inline]
    pub const fn dim(self, nc: usize) -> usize {
        match self {
            Self::Tp => nc,
            Self::Ps | Self::Ph | Self::Tv | Self::Pv | Self::Th => nc + 1,
            Self::Uv | Self::Sv => nc + 2,
        }
    }
}

/// Assembled Michelsen state-function Jacobian and right-hand-side vector.
#[derive(Debug, Clone, PartialEq)]
pub struct StateFuncMatrix {
    /// Square matrix dimension `dim`.
    pub dim: usize,
    /// Row-major `dim * dim` Jacobian matrix `M`.
    pub matrix: Vec<f64>,
    /// Right-hand-side vector `RHS` of length `dim`.
    pub rhs: Vec<f64>,
}

/// Phase-split derivatives with respect to `T` and `P` (`state_functions::dnvdX`).
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseSplitDerivatives {
    /// `(d beta_V / dT)_P` [1/K].
    pub dbeta_dt: f64,
    /// `(d beta_V / dP)_T` [1/Pa].
    pub dbeta_dp: f64,
    /// `(d n_V,i / dT)_P` [mol/K].
    pub dn_dt: Vec<f64>,
    /// `(d n_V,i / dP)_T` [mol/Pa].
    pub dn_dp: Vec<f64>,
}

/// Single- or two-phase `(S, V)` derivatives (`state_functions::getSVDerivativesTwoPhase`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SvDerivatives {
    /// `(dS / dP)_V` [J / (mol K Pa)].
    pub ds_dp_v: f64,
    /// `(dS / dT)_V` [J / (mol K^2)].
    pub ds_dt_v: f64,
    /// `(dV / dP)_S` [m^3 / (mol Pa)].
    pub dv_dp_s: f64,
    /// `(dV / dT)_S` [m^3 / (mol K)].
    pub dv_dt_s: f64,
}

/// Single- or two-phase `(U, V)` derivatives (`state_functions::getUVDerivativesTwoPhase`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UvDerivatives {
    /// `(dU / dP)_V` [J / (mol Pa)].
    pub du_dp_v: f64,
    /// `(dU / dT)_V` [J / (mol K)] (= equilibrium `Cv`).
    pub du_dt_v: f64,
    /// `(dV / dP)_U` [m^3 / (mol Pa)].
    pub dv_dp_u: f64,
    /// `(dV / dT)_U` [m^3 / (mol K)].
    pub dv_dt_u: f64,
}

impl ThermoModel {
    /// Assemble the Michelsen state-function Jacobian `M` and residual vector `RHS`
    /// (`state_functions::getStateFuncMatrix`).
    pub fn get_state_func_matrix(
        &self,
        state: &TwoPhaseState<'_>,
        spec: StateSpec,
        vspec: [f64; 2],
        simple_matrix: bool,
    ) -> Result<StateFuncMatrix> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        validate_two_phase_slices(state, nc)?;
        let rgas = self.gas_constant();
        let dim = spec.dim(nc);
        let mut m = vec![0.0; dim * dim];
        let mut rhs = vec![0.0; dim];

        let [phase_x, phase_y] = state.two_phase_roots();
        let fug_l = self.thermo(t, p, state.x, phase_x)?;
        let fug_v = self.thermo(t, p, state.y, phase_y)?;

        match spec {
            StateSpec::Tp => {}
            StateSpec::Ps => {
                let sl = self.entropy(t, p, state.x, phase_x, false)?;
                let sv = self.entropy(t, p, state.y, phase_y, false)?;
                let smix = state.beta_v * sv.value + state.beta_l * sl.value;
                let cpmix = t * (state.beta_v * sv.dt + state.beta_l * sl.dt);
                rhs[nc] = (vspec[0] - smix) / rgas;
                m[nc * dim + nc] = -cpmix / rgas;
                for i in 0..nc {
                    let v = t * (fug_v.dlnphi_dt[i] - fug_l.dlnphi_dt[i]);
                    m[i * dim + nc] = v;
                    m[nc * dim + i] = v;
                }
            }
            StateSpec::Ph => {
                let hl = self.enthalpy(t, p, state.x, phase_x, false)?;
                let hv = self.enthalpy(t, p, state.y, phase_y, false)?;
                let hmix = state.beta_v * hv.value + state.beta_l * hl.value;
                let cpmix = state.beta_v * hv.dt + state.beta_l * hl.dt;
                rhs[nc] = (vspec[0] - hmix) / (rgas * t);
                m[nc * dim + nc] = -cpmix / rgas;
                for i in 0..nc {
                    let v = t * (fug_v.dlnphi_dt[i] - fug_l.dlnphi_dt[i]);
                    m[i * dim + nc] = v;
                    m[nc * dim + i] = v;
                }
            }
            StateSpec::Uv => {
                let hl = self.enthalpy(t, p, state.x, phase_x, false)?;
                let hv = self.enthalpy(t, p, state.y, phase_y, false)?;
                let hmix = state.beta_v * hv.value + state.beta_l * hl.value;
                let cpmix = state.beta_v * hv.dt + state.beta_l * hl.dt;
                rhs[nc] = (vspec[0] + p * vspec[1] - hmix) / (rgas * t);
                m[nc * dim + nc] = -cpmix / rgas;
                for i in 0..nc {
                    let v = t * (fug_v.dlnphi_dt[i] - fug_l.dlnphi_dt[i]);
                    m[i * dim + nc] = v;
                    m[nc * dim + i] = v;
                }

                let vl = self.specific_volume(t, p, state.x, phase_x)?;
                let vv = self.specific_volume(t, p, state.y, phase_y)?;
                let vmix = state.beta_v * vv.value + state.beta_l * vl.value;
                let dv_dp = state.beta_v * vv.dp + state.beta_l * vl.dp;
                let dv_dt = state.beta_v * vv.dt + state.beta_l * vl.dt;
                rhs[nc + 1] = p * (vmix - vspec[1]) / (rgas * t);
                m[(nc + 1) * dim + (nc + 1)] = p * p * dv_dp / (rgas * t);
                m[nc * dim + (nc + 1)] = p * dv_dt / rgas;
                m[(nc + 1) * dim + nc] = p * dv_dt / rgas;
                for i in 0..nc {
                    let v = p * (fug_v.dlnphi_dp[i] - fug_l.dlnphi_dp[i]);
                    m[i * dim + (nc + 1)] = v;
                    m[(nc + 1) * dim + i] = v;
                }
            }
            StateSpec::Tv => {
                let vl = self.specific_volume(t, p, state.x, phase_x)?;
                let vv = self.specific_volume(t, p, state.y, phase_y)?;
                let vmix = state.beta_v * vv.value + state.beta_l * vl.value;
                let dv_dp = state.beta_v * vv.dp + state.beta_l * vl.dp;
                rhs[nc] = p * (vmix - vspec[0]) / (rgas * t);
                m[nc * dim + nc] = p * p * dv_dp / (rgas * t);
                for i in 0..nc {
                    let v = p * (fug_v.dlnphi_dp[i] - fug_l.dlnphi_dp[i]);
                    m[i * dim + nc] = v;
                    m[nc * dim + i] = v;
                }
            }
            StateSpec::Pv => {
                // Non-symmetric, matching state_functions.f90:123-135.
                let vl = self.specific_volume(t, p, state.x, phase_x)?;
                let vv = self.specific_volume(t, p, state.y, phase_y)?;
                let vmix = state.beta_v * vv.value + state.beta_l * vl.value;
                let dv_dt = state.beta_v * vv.dt + state.beta_l * vl.dt;
                rhs[nc] = p * (vmix - vspec[0]) / (rgas * t);
                m[nc * dim + nc] = p * dv_dt / rgas;
                for i in 0..nc {
                    m[i * dim + nc] = t * (fug_v.dlnphi_dt[i] - fug_l.dlnphi_dt[i]);
                    m[nc * dim + i] = p * (fug_v.dlnphi_dp[i] - fug_l.dlnphi_dp[i]);
                }
            }
            StateSpec::Sv => {
                let sl = self.entropy(t, p, state.x, phase_x, false)?;
                let sv = self.entropy(t, p, state.y, phase_y, false)?;
                let smix = state.beta_v * sv.value + state.beta_l * sl.value;
                let cpmix = t * (state.beta_v * sv.dt + state.beta_l * sl.dt);
                rhs[nc] = (vspec[0] - smix) / rgas;
                m[nc * dim + nc] = -cpmix / rgas;
                for i in 0..nc {
                    let v = t * (fug_v.dlnphi_dt[i] - fug_l.dlnphi_dt[i]);
                    m[i * dim + nc] = v;
                    m[nc * dim + i] = v;
                }

                let vl = self.specific_volume(t, p, state.x, phase_x)?;
                let vv = self.specific_volume(t, p, state.y, phase_y)?;
                let vmix = state.beta_v * vv.value + state.beta_l * vl.value;
                let dv_dp = state.beta_v * vv.dp + state.beta_l * vl.dp;
                let dv_dt = state.beta_v * vv.dt + state.beta_l * vl.dt;
                rhs[nc + 1] = p * (vmix - vspec[1]) / (rgas * t);
                m[(nc + 1) * dim + (nc + 1)] = p * p * dv_dp / (rgas * t);
                m[nc * dim + (nc + 1)] = p * dv_dt / rgas;
                m[(nc + 1) * dim + nc] = p * dv_dt / rgas;
                for i in 0..nc {
                    let v = p * (fug_v.dlnphi_dp[i] - fug_l.dlnphi_dp[i]);
                    m[i * dim + (nc + 1)] = v;
                    m[(nc + 1) * dim + i] = v;
                }
            }
            StateSpec::Th => {
                // Non-symmetric, matching state_functions.f90:162-173.
                let hl = self.enthalpy(t, p, state.x, phase_x, false)?;
                let hv = self.enthalpy(t, p, state.y, phase_y, false)?;
                let hmix = state.beta_v * hv.value + state.beta_l * hl.value;
                let dh_dp = state.beta_v * hv.dp + state.beta_l * hl.dp;
                rhs[nc] = (vspec[0] - hmix) / (rgas * t);
                m[nc * dim + nc] = -p * dh_dp / (rgas * t);
                for i in 0..nc {
                    m[i * dim + nc] = p * (fug_v.dlnphi_dp[i] - fug_l.dlnphi_dp[i]);
                    m[nc * dim + i] = t * (fug_v.dlnphi_dt[i] - fug_l.dlnphi_dt[i]);
                }
            }
        }

        if simple_matrix {
            for i in 0..nc {
                m[i * dim + i] = 1.0;
                if state.feed[i] > 0.0 {
                    rhs[i] = state.y[i].ln() - state.x[i].ln() + fug_v.ln_phi[i] - fug_l.ln_phi[i];
                } else {
                    rhs[i] = 0.0;
                }
            }
            return Ok(StateFuncMatrix {
                dim,
                matrix: m,
                rhs,
            });
        }

        let bprod = state.beta_v * state.beta_l;
        if bprod >= ALMOST_ZERO {
            let inv_bp = 1.0 / bprod;
            for i in 0..nc {
                for j in 0..nc {
                    m[i * dim + j] = inv_bp
                        * (-1.0
                            + state.beta_v * fug_l.dlnphi_dn[i * nc + j]
                            + state.beta_l * fug_v.dlnphi_dn[i * nc + j]);
                }
            }
        }

        for i in 0..nc {
            if state.feed[i] > 0.0 {
                rhs[i] = state.y[i].ln() - state.x[i].ln() + fug_v.ln_phi[i] - fug_l.ln_phi[i];
                let denom = state.x[i] * state.y[i] * bprod;
                if denom > ALMOST_ZERO {
                    m[i * dim + i] += state.feed[i] / denom;
                }
            } else {
                rhs[i] = 0.0;
                for k in 0..dim {
                    m[k * dim + i] = 0.0;
                    m[i * dim + k] = 0.0;
                }
                m[i * dim + i] = 1.0;
            }
        }

        Ok(StateFuncMatrix {
            dim,
            matrix: m,
            rhs,
        })
    }

    /// Residual vector `RHS` for Michelsen state functions (`state_functions::getStateFunc`).
    pub fn get_state_func(
        &self,
        state: &TwoPhaseState<'_>,
        spec: StateSpec,
        vspec: [f64; 2],
    ) -> Result<Vec<f64>> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        validate_two_phase_slices(state, nc)?;
        let rgas = self.gas_constant();
        let dim = spec.dim(nc);
        let mut rhs = vec![0.0; dim];

        let [phase_x, phase_y] = state.two_phase_roots();
        match spec {
            StateSpec::Tp => {}
            StateSpec::Ps => {
                let sl = self.entropy(t, p, state.x, phase_x, false)?.value;
                let sv = self.entropy(t, p, state.y, phase_y, false)?.value;
                rhs[nc] = (vspec[0] - (state.beta_v * sv + state.beta_l * sl)) / rgas;
            }
            StateSpec::Ph | StateSpec::Th => {
                let hl = self.enthalpy(t, p, state.x, phase_x, false)?.value;
                let hv = self.enthalpy(t, p, state.y, phase_y, false)?.value;
                rhs[nc] = (vspec[0] - (state.beta_v * hv + state.beta_l * hl)) / (rgas * t);
            }
            StateSpec::Uv => {
                let hl = self.enthalpy(t, p, state.x, phase_x, false)?.value;
                let hv = self.enthalpy(t, p, state.y, phase_y, false)?.value;
                rhs[nc] = (vspec[0] + p * vspec[1] - (state.beta_v * hv + state.beta_l * hl))
                    / (rgas * t);
                let vl = self.volume_tp_value(t, p, state.x, phase_x)?;
                let vv = self.volume_tp_value(t, p, state.y, phase_y)?;
                rhs[nc + 1] = p * (state.beta_v * vv + state.beta_l * vl - vspec[1]) / (rgas * t);
            }
            StateSpec::Tv | StateSpec::Pv => {
                let vl = self.volume_tp_value(t, p, state.x, phase_x)?;
                let vv = self.volume_tp_value(t, p, state.y, phase_y)?;
                rhs[nc] = p * (state.beta_v * vv + state.beta_l * vl - vspec[0]) / (rgas * t);
            }
            StateSpec::Sv => {
                let sl = self.entropy(t, p, state.x, phase_x, false)?.value;
                let sv = self.entropy(t, p, state.y, phase_y, false)?.value;
                rhs[nc] = (vspec[0] - (state.beta_v * sv + state.beta_l * sl)) / rgas;
                let vl = self.volume_tp_value(t, p, state.x, phase_x)?;
                let vv = self.volume_tp_value(t, p, state.y, phase_y)?;
                rhs[nc + 1] = p * (state.beta_v * vv + state.beta_l * vl - vspec[1]) / (rgas * t);
            }
        }

        let fug_l = self.thermo(t, p, state.x, phase_x)?;
        let fug_v = self.thermo(t, p, state.y, phase_y)?;
        for i in 0..nc {
            if state.feed[i] > 0.0 {
                rhs[i] = state.y[i].ln() - state.x[i].ln() + fug_v.ln_phi[i] - fug_l.ln_phi[i];
            } else {
                rhs[i] = 0.0;
            }
        }
        Ok(rhs)
    }

    /// Two-phase constant-pressure heat capacity `(dH / dT)_P` [J/(mol K)]
    /// (`state_functions::dhdt_twoPhase`).
    pub fn dhdt_two_phase(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        let rgas = self.gas_constant();
        let mut sys = self.get_state_func_matrix(state, StateSpec::Ph, [0.0, 0.0], false)?;
        let dim = sys.dim;
        sys.rhs.fill(0.0);
        sys.rhs[nc] = -1.0 / (rgas * t);
        let mut pivots = vec![0isize; dim];
        let mut work = vec![0.0; dim];
        let ok = solve_symmetric_in_place(&mut sys.matrix, &mut sys.rhs, &mut pivots, &mut work)
            .unwrap_or(false);
        let dt_dh = t * sys.rhs[nc];
        if !ok || !dt_dh.is_finite() || dt_dh <= SMALL {
            let phase = self
                .thermo(t, p, state.feed, Phase::MinimumGibbs)?
                .phase_found
                .to_fluid_phase()?;
            Ok(self.enthalpy(t, p, state.feed, phase, false)?.dt)
        } else {
            Ok(1.0 / dt_dh)
        }
    }

    /// Two-phase isothermal enthalpy pressure derivative `(dH / dP)_T` [J/(mol Pa)]
    /// (`state_functions::dhdp_twoPhase`).
    pub fn dhdp_two_phase(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        let rgas = self.gas_constant();
        let mut sys = self.get_state_func_matrix(state, StateSpec::Th, [0.0, 0.0], false)?;
        sys.rhs.fill(0.0);
        sys.rhs[nc] = -1.0 / (rgas * t);
        let ok = solve_linear_in_place(&mut sys.matrix, &mut sys.rhs).is_ok();
        if !ok || !sys.rhs[nc].is_finite() || sys.rhs[nc].abs() <= f64::EPSILON {
            let phase = self
                .thermo(t, p, state.feed, Phase::MinimumGibbs)?
                .phase_found
                .to_fluid_phase()?;
            Ok(self.enthalpy(t, p, state.feed, phase, false)?.dp)
        } else {
            Ok(1.0 / (p * sys.rhs[nc]))
        }
    }

    /// Two-phase isobaric volume temperature derivative `(dV / dT)_P` [m^3/(mol K)]
    /// (`state_functions::dvdt_twoPhase`).
    pub fn dvdt_two_phase(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        let rgas = self.gas_constant();
        let mut sys = self.get_state_func_matrix(state, StateSpec::Pv, [0.0, 0.0], false)?;
        sys.rhs.fill(0.0);
        sys.rhs[nc] = p / (rgas * t);
        let ok = solve_linear_in_place(&mut sys.matrix, &mut sys.rhs).is_ok();
        if !ok || !sys.rhs[nc].is_finite() || sys.rhs[nc].abs() <= f64::EPSILON {
            let phase = self
                .thermo(t, p, state.feed, Phase::MinimumGibbs)?
                .phase_found
                .to_fluid_phase()?;
            Ok(self.specific_volume(t, p, state.feed, phase)?.dt)
        } else {
            Ok(1.0 / (t * sys.rhs[nc]))
        }
    }

    /// Two-phase isothermal volume pressure derivative `(dV / dP)_T` [m^3/(mol Pa)]
    /// (`state_functions::dvdp_twoPhase`).
    pub fn dvdp_two_phase(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        let rgas = self.gas_constant();
        let mut sys = self.get_state_func_matrix(state, StateSpec::Tv, [0.0, 0.0], false)?;
        let dim = sys.dim;
        sys.rhs.fill(0.0);
        sys.rhs[nc] = p / (rgas * t);
        let mut pivots = vec![0isize; dim];
        let mut work = vec![0.0; dim];
        let ok = solve_symmetric_in_place(&mut sys.matrix, &mut sys.rhs, &mut pivots, &mut work)
            .unwrap_or(false);
        if !ok || !sys.rhs[nc].is_finite() || sys.rhs[nc].abs() <= f64::EPSILON {
            let phase = self
                .thermo(t, p, state.feed, Phase::MinimumGibbs)?
                .phase_found
                .to_fluid_phase()?;
            Ok(self.specific_volume(t, p, state.feed, phase)?.dp)
        } else {
            Ok(1.0 / (p * sys.rhs[nc]))
        }
    }

    /// Phase-split derivatives `d(beta_V)/dT`, `d(beta_V)/dP`, `d(n_V)/dT`, `d(n_V)/dP`
    /// (`state_functions::dnvdX`).
    pub fn dnv_dx(&self, state: &TwoPhaseState<'_>) -> Result<PhaseSplitDerivatives> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        let sys = self.get_state_func_matrix(state, StateSpec::Tp, [0.0, 0.0], false)?;
        let [phase_x, phase_y] = state.two_phase_roots();
        let fug_l = self.thermo(t, p, state.x, phase_x)?;
        let fug_v = self.thermo(t, p, state.y, phase_y)?;

        let mut rhs_t = vec![0.0; nc];
        let mut rhs_p = vec![0.0; nc];
        for (i, &feed) in state.feed.iter().enumerate() {
            if feed > 0.0 {
                rhs_t[i] = fug_l.dlnphi_dt[i] - fug_v.dlnphi_dt[i];
                rhs_p[i] = fug_l.dlnphi_dp[i] - fug_v.dlnphi_dp[i];
            }
        }
        let mut mat_t = sys.matrix.clone();
        let mut mat_p = sys.matrix;
        let mut piv_t = vec![0isize; nc];
        let mut piv_p = vec![0isize; nc];
        let mut work = vec![0.0; nc];

        let ok_t = solve_symmetric_in_place(&mut mat_t, &mut rhs_t, &mut piv_t, &mut work)
            .unwrap_or(false)
            && rhs_t.iter().all(|v| v.is_finite());
        let ok_p = solve_symmetric_in_place(&mut mat_p, &mut rhs_p, &mut piv_p, &mut work)
            .unwrap_or(false)
            && rhs_p.iter().all(|v| v.is_finite());
        if !ok_t {
            rhs_t.fill(0.0);
        }
        if !ok_p {
            rhs_p.fill(0.0);
        }
        Ok(PhaseSplitDerivatives {
            dbeta_dt: rhs_t.iter().sum(),
            dbeta_dp: rhs_p.iter().sum(),
            dn_dt: rhs_t,
            dn_dp: rhs_p,
        })
    }

    /// Single- or two-phase `(S, V)` thermodynamic derivatives
    /// (`state_functions::getSVDerivativesTwoPhase`).
    pub fn sv_derivatives_two_phase(&self, state: &TwoPhaseState<'_>) -> Result<SvDerivatives> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        let rgas = self.gas_constant();

        if state.phase == PhaseFlag::TwoPhase {
            let sys = self.get_state_func_matrix(state, StateSpec::Sv, [0.0, 0.0], false)?;
            let dim = sys.dim;

            let mut mat1 = sys.matrix.clone();
            let mut rhs1 = vec![0.0; dim];
            rhs1[nc] = -1.0 / rgas;
            solve_linear_in_place(&mut mat1, &mut rhs1)?;
            let ds_dt_v = 1.0 / (t * rhs1[nc]);
            let ds_dp_v = 1.0 / (p * rhs1[nc + 1]);

            let mut mat2 = sys.matrix;
            let mut rhs2 = vec![0.0; dim];
            rhs2[nc + 1] = p / (rgas * t);
            solve_linear_in_place(&mut mat2, &mut rhs2)?;
            let dv_dt_s = 1.0 / (t * rhs2[nc]);
            let dv_dp_s = 1.0 / (p * rhs2[nc + 1]);

            Ok(SvDerivatives {
                ds_dp_v,
                ds_dt_v,
                dv_dp_s,
                dv_dt_s,
            })
        } else {
            let ph = if state.phase == PhaseFlag::Vapor {
                Phase::Vapor
            } else {
                Phase::Liquid
            };
            let s = self.entropy(t, p, state.feed, ph, false)?;
            let v = self.specific_volume(t, p, state.feed, ph)?;
            Ok(SvDerivatives {
                ds_dp_v: s.dp - s.dt * v.dp / v.dt,
                ds_dt_v: s.dt - s.dp * v.dt / v.dp,
                dv_dp_s: v.dp - v.dt * s.dp / s.dt,
                dv_dt_s: v.dt - v.dp * s.dt / s.dp,
            })
        }
    }

    /// Single- or two-phase `(U, V)` thermodynamic derivatives
    /// (`state_functions::getUVDerivativesTwoPhase`).
    ///
    /// Unlike Fortran, which aborts on `dvdp_u`/`dvdt_u`, this computes all four
    /// derivatives analytically.
    pub fn uv_derivatives_two_phase(&self, state: &TwoPhaseState<'_>) -> Result<UvDerivatives> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        let rgas = self.gas_constant();

        if state.phase == PhaseFlag::TwoPhase {
            let sys = self.get_state_func_matrix(state, StateSpec::Uv, [0.0, 0.0], false)?;
            let dim = sys.dim;

            let mut mat1 = sys.matrix.clone();
            let mut rhs1 = vec![0.0; dim];
            rhs1[nc] = -1.0 / (rgas * t);
            solve_linear_in_place(&mut mat1, &mut rhs1)?;
            let du_dt_v = 1.0 / (t * rhs1[nc]);
            let du_dp_v = 1.0 / (p * rhs1[nc + 1]);

            let mut mat2 = sys.matrix;
            let mut rhs2 = vec![0.0; dim];
            rhs2[nc + 1] = p / (rgas * t);
            solve_linear_in_place(&mut mat2, &mut rhs2)?;
            let dv_dt_u = 1.0 / (t * rhs2[nc]);
            let dv_dp_u = 1.0 / (p * rhs2[nc + 1]);

            Ok(UvDerivatives {
                du_dp_v,
                du_dt_v,
                dv_dp_u,
                dv_dt_u,
            })
        } else {
            let ph = if state.phase == PhaseFlag::Vapor {
                Phase::Vapor
            } else {
                Phase::Liquid
            };
            let v = self.specific_volume(t, p, state.feed, ph)?;
            let (du_dt_v, du_dv_t, dp_dv_t, dp_dt_v) = if self.eos().supports_tv_helmholtz() {
                let x = crate::ideal_eos::normalize_composition(state.feed, nc)?;
                let u_tv =
                    self.internal_energy_tv(t, v.value, &x, PropertyContribution::Overall)?;
                let p_tv = self.pressure_tv(t, v.value, &x, PropertyContribution::Overall)?;
                (u_tv.dt, u_tv.dv, p_tv.dp_dv, p_tv.dp_dt)
            } else {
                let h = self.enthalpy(t, p, state.feed, ph, false)?;
                let cv = h.dt + t * v.dt * v.dt / v.dp;
                let dp_dv_t = 1.0 / v.dp;
                let dp_dt_v = -v.dt / v.dp;
                let du_dv_t = t * dp_dt_v - p;
                (cv, du_dv_t, dp_dv_t, dp_dt_v)
            };
            let dv_dt_u = -du_dt_v / du_dv_t;
            let dp_dv_u = dp_dv_t - dp_dt_v * du_dv_t / du_dt_v;
            let du_dp_v = du_dt_v / dp_dt_v;
            let dv_dp_u = 1.0 / dp_dv_u;
            Ok(UvDerivatives {
                du_dp_v,
                du_dt_v,
                dv_dp_u,
                dv_dt_u,
            })
        }
    }

    /// Single- or two-phase Joule-Thomson coefficient `(dT / dP)_H` [K/Pa]
    /// (`state_functions::getJouleThompsonCoeff`).
    pub fn joule_thomson_coeff(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        let rgas = self.gas_constant();
        let mut lphase = state.phase;

        if state.phase == PhaseFlag::TwoPhase {
            let mut sys = self.get_state_func_matrix(state, StateSpec::Ph, [0.0, 0.0], false)?;
            let dim = sys.dim;
            let [phase_x, phase_y] = state.two_phase_roots();
            let hl = self.enthalpy(t, p, state.x, phase_x, false)?;
            let hv = self.enthalpy(t, p, state.y, phase_y, false)?;
            let fug_l = self.thermo(t, p, state.x, phase_x)?;
            let fug_v = self.thermo(t, p, state.y, phase_y)?;
            for i in 0..nc {
                sys.rhs[i] = -(fug_v.dlnphi_dp[i] - fug_l.dlnphi_dp[i]);
            }
            sys.rhs[nc] = (state.beta_v * hv.dp + state.beta_l * hl.dp) / (rgas * t);
            let mut pivots = vec![0isize; dim];
            let mut work = vec![0.0; dim];
            let ok =
                solve_symmetric_in_place(&mut sys.matrix, &mut sys.rhs, &mut pivots, &mut work)
                    .unwrap_or(false);
            if ok && sys.rhs[nc].is_finite() {
                return Ok(t * sys.rhs[nc]);
            }
            lphase = self
                .thermo(t, p, state.feed, Phase::MinimumGibbs)?
                .phase_found;
        }
        let ph = lphase.to_fluid_phase()?;
        let h = self.enthalpy(t, p, state.feed, ph, false)?;
        Ok(-h.dp / h.dt)
    }

    /// Single- or two-phase isochoric thermal pressure coefficient `(dP / dT)_V` [Pa/K]
    /// (`state_functions::dpdt_twoPhase`).
    pub fn dpdt_two_phase(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        let nc = self.num_components();
        let t = state.temperature;
        let p = state.pressure;
        let rgas = self.gas_constant();
        let mut lphase = state.phase;

        if state.phase == PhaseFlag::TwoPhase {
            let mut sys = self.get_state_func_matrix(state, StateSpec::Tv, [0.0, 0.0], false)?;
            let dim = sys.dim;
            let [phase_x, phase_y] = state.two_phase_roots();
            let fug_l = self.thermo(t, p, state.x, phase_x)?;
            let fug_v = self.thermo(t, p, state.y, phase_y)?;
            let vl = self.specific_volume(t, p, state.x, phase_x)?;
            let vv = self.specific_volume(t, p, state.y, phase_y)?;
            let dv_dt = state.beta_v * vv.dt + state.beta_l * vl.dt;
            for i in 0..nc {
                sys.rhs[i] = -(fug_v.dlnphi_dt[i] - fug_l.dlnphi_dt[i]);
            }
            sys.rhs[nc] = -dv_dt * p / (rgas * t);
            let mut pivots = vec![0isize; dim];
            let mut work = vec![0.0; dim];
            let ok =
                solve_symmetric_in_place(&mut sys.matrix, &mut sys.rhs, &mut pivots, &mut work)
                    .unwrap_or(false);
            if ok && sys.rhs[nc].is_finite() {
                return Ok(p * sys.rhs[nc]);
            }
            lphase = self
                .thermo(t, p, state.feed, Phase::MinimumGibbs)?
                .phase_found;
        }
        let ph = lphase.to_fluid_phase()?;
        let v = self.specific_volume(t, p, state.feed, ph)?;
        Ok(-v.dt / v.dp)
    }
}

fn validate_two_phase_slices(state: &TwoPhaseState<'_>, nc: usize) -> Result<()> {
    if state.feed.len() != nc || state.x.len() != nc || state.y.len() != nc {
        return Err(Error::InvalidInput(
            "two-phase state compositions must match model component count",
        ));
    }
    if !state.beta_v.is_finite() || !state.beta_l.is_finite() {
        return Err(Error::InvalidInput("finite phase fractions required"));
    }
    Ok(())
}
