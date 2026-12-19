//! Solid equations of state interface and fluid-reference coupling.
//! Ported from `src/solideos.f90`, coupling `SolidCo2` (`src/co2_gibbs.f90`) and
//! `SolidWater` (`src/h2o_gibbs.f90`) to fluid equations of state (`Cubic` and `Cpa`).
//! Copyright thermotools and Contributors. Apache-2.0.

use crate::R;
use crate::cpa::{Cpa, PreparedCpa};
use crate::cubic::{Cubic, Phase};
use crate::error::{Error, Result, positive};
use crate::flash::FlashResult;
use crate::ideal::IdealGas;
use crate::mixture_saturation::MixtureSaturation;
use crate::numerics::solve_linear_in_place;
use crate::solid_co2::SolidCo2;
use crate::solid_water::SolidWater;
use crate::vls::VlsPhase;

/// Nominal CO2 triple point temperature (K) used by `solideos::initDryIce`.
pub const CO2_TRIPLE_TEMPERATURE: f64 = 216.592;
/// Nominal CO2 triple point pressure (Pa) used by `solideos::initDryIce`.
pub const CO2_TRIPLE_PRESSURE: f64 = 5.1795e5;
/// H2O melting reference temperature (K) used by `solideos::initIce` (`T0_H2O`).
pub const H2O_REFERENCE_TEMPERATURE: f64 = SolidWater::REFERENCE_TEMPERATURE;
/// H2O melting reference pressure (Pa) used by `solideos::initIce` (`P0_H2O`).
pub const H2O_REFERENCE_PRESSURE: f64 = SolidWater::REFERENCE_PRESSURE;
/// H2O triple point temperature (K).
pub const H2O_TRIPLE_TEMPERATURE: f64 = 273.16;
/// H2O triple point pressure (Pa).
pub const H2O_TRIPLE_PRESSURE: f64 = 611.657;

/// Default ThermoPack temperature lower bound (K) (`tpTmin`).
pub const DEFAULT_T_MIN: f64 = 80.0;
/// Default ThermoPack temperature upper bound (K) (`tpTmax`).
pub const DEFAULT_T_MAX: f64 = 999.0;
/// Default ThermoPack pressure lower bound (Pa) (`tpPmin`).
pub const DEFAULT_P_MIN: f64 = 10.0;
/// Default ThermoPack pressure upper bound (Pa) (`tpPmax`).
pub const DEFAULT_P_MAX: f64 = 1.0e8;

/// Cutoff for `ln(n_i)` in `Sideal_Vn` (`src/ideal.f90:logCutOff`).
const LOG_CUTOFF: f64 = 1.0e-100;
/// Fugacity logarithm clamp in `solideos::solidGibbs_fug`.
const LNFUG_LIMIT: f64 = 500.0;

/// Fluid fugacity coefficient evaluation at `(T, P, z)`.
#[derive(Debug, Clone)]
pub struct TpFugacity {
    /// Logarithm of component fugacity coefficients `ln(phi_i)` (-).
    pub ln_phi: Vec<f64>,
    /// Temperature derivative `d(ln phi_i)/dT` at fixed `(P, n)` (1/K).
    pub dln_phi_dt: Option<Vec<f64>>,
    /// Pressure derivative `d(ln phi_i)/dP` at fixed `(T, n)` (1/Pa).
    pub dln_phi_dp: Option<Vec<f64>>,
    /// Mole-number derivative `d(ln phi_i)/dn_j` at fixed `(T, P)` (row-major `nc x nc`, `sum(n) = 1`).
    pub dln_phi_dn: Option<Vec<f64>>,
    /// Molar volume of the resolved phase (m^3/mol).
    pub volume: f64,
    /// Resolved fluid phase (`Liquid` or `Vapor`).
    pub resolved_phase: Phase,
}

/// Scalar thermodynamic property at `(T, P, z)` with optional first derivatives.
#[derive(Debug, Clone)]
pub struct TpProperty {
    /// Molar property value (`m^3/mol`, `J/mol`, or `J/(mol K)`).
    pub value: f64,
    /// Derivative with respect to temperature at fixed `(P, n)`.
    pub dt: Option<f64>,
    /// Derivative with respect to pressure at fixed `(T, n)`.
    pub dp: Option<f64>,
    /// Partial molar derivatives `d(N * prop)/dn_i` at fixed `(T, P)`.
    pub dn: Option<Vec<f64>>,
}

/// Fluid thermodynamic properties in `(T, V, n)` coordinates matching
/// `eostv::thermo_tv`, `eostv::thermo_tvp`, and `eostv::pressure`.
#[derive(Debug, Clone)]
pub struct TvnThermo {
    /// Pressure (Pa).
    pub pressure: f64,
    /// `dP/dT` at fixed `(V, n)` (Pa/K).
    pub dp_dt: f64,
    /// `dP/dV` at fixed `(T, n)` (Pa/m^3).
    pub dp_dv: f64,
    /// `dP/dn_i` at fixed `(T, V)` (Pa/mol).
    pub dp_dn: Vec<f64>,
    /// Logarithm of component fugacity `ln(f_i)` [ln(Pa)] from `thermo_tv`.
    pub ln_fugacity: Vec<f64>,
    /// `d(ln f_i)/dT` at fixed `(V, n)` (1/K).
    pub dln_fugacity_dt: Vec<f64>,
    /// `d(ln f_i)/dV` at fixed `(T, n)` (1/m^3).
    pub dln_fugacity_dv: Vec<f64>,
    /// `d(ln f_i)/dn_j` at fixed `(T, V)` (row-major `nc x nc`) (1/mol).
    pub dln_fugacity_dn: Vec<f64>,
    /// Logarithm of fugacity coefficient `ln(phi_i) = F_n[i] - ln(Z)` from `thermo_tvp`.
    pub ln_phi_tvp: Vec<f64>,
    /// Unfloored fugacity prefactor `a_i = (R * T / V) * exp(F_n[i])` (Pa/mol) such that
    /// `f_i = n_i * a_i` smoothly down to `n_i = 0`.
    pub fugacity_prefactor: Vec<f64>,
    /// Residual Helmholtz mole Hessian `F_nn[i, j]` (row-major `nc x nc`, 1/mol^2) without
    /// the ideal `1 / n_i` singularity.
    pub f_nn: Vec<f64>,
}

/// Fluid equation-of-state interface required by solid, VLS, and hydrate models.
pub trait FluidSolidModel {
    /// Number of components in the fluid model.
    fn num_components(&self) -> usize;

    /// Component identifier at zero-based `index`.
    fn component_name(&self, index: usize) -> &str;

    /// Component molar mass (g/mol) at zero-based `index`.
    fn component_molar_mass(&self, index: usize) -> f64;

    /// Component critical parameters `(Tc (K), Pc (Pa), acentric (-))`.
    fn component_critical(&self, index: usize) -> (f64, f64, f64);

    /// Component database triple temperature (K).
    fn component_triple_temperature(&self, index: usize) -> f64;

    /// Zero-based component index matching `name` (case-insensitive, including aliases).
    fn component_index(&self, name: &str) -> Option<usize>;

    /// Ideal-gas model for component `index`.
    fn ideal_gas(&self, index: usize) -> Result<&IdealGas>;

    /// Model temperature bounds `(t_min, t_max)` (K).
    fn temperature_bounds(&self) -> (f64, f64);

    /// Pure-component vapor-liquid saturation pressure (Pa) at `temperature` (K).
    fn pure_saturation_pressure(&self, comp_index: usize, temperature: f64) -> Result<f64>;

    /// Fluid fugacity coefficients and optional `(T, P, n)` derivatives at `(T, P, z)`.
    fn tp_fugacity(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpFugacity>;

    /// Fluid molar volume (m^3/mol) and optional `(T, P, n)` derivatives.
    fn tp_volume(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty>;

    /// Fluid molar enthalpy (J/mol) and optional `(T, P, n)` derivatives.
    fn tp_enthalpy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty>;

    /// Fluid molar entropy (J/(mol K)) and optional `(T, P, n)` derivatives.
    fn tp_entropy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty>;

    /// Fluid `(T, V, n)` pressure, `ln(f_i)`, and derivatives matching `eostv::thermo_tv`.
    fn tvn_thermo(
        &self,
        temperature: f64,
        volume: f64,
        moles: &[f64],
        need_derivs: bool,
    ) -> Result<TvnThermo>;

    /// Lower physical molar volume bound (`b + c`) (m^3/mol) at `(T, z)`.
    fn min_covolume(&self, temperature: f64, z: &[f64]) -> Result<f64>;

    /// Bubble pressure at `temperature` (K) for liquid composition `z`.
    fn bubble_pressure(&self, temperature: f64, z: &[f64]) -> Result<MixtureSaturation>;

    /// Dew pressure at `temperature` (K) for vapor composition `z`.
    fn dew_pressure(&self, temperature: f64, z: &[f64]) -> Result<MixtureSaturation>;

    /// Two-phase vapor-liquid TP flash at `(temperature, pressure, z)`.
    fn two_phase_tp_flash(&self, temperature: f64, pressure: f64, z: &[f64])
    -> Result<FlashResult>;

    /// Test whether a homogeneous fluid of composition `z` is thermodynamically
    /// stable against splitting into multiple fluid phases at `(temperature, pressure)`.
    fn fluid_stability(&self, temperature: f64, pressure: f64, z: &[f64]) -> Result<bool>;

    /// Local mixture critical point `(Tc (K), vc (m^3/mol), Pc (Pa))` for composition `z`.
    fn mixture_critical_point(&self, z: &[f64]) -> Result<(f64, f64, f64)>;
}

impl<T: FluidSolidModel + ?Sized> FluidSolidModel for &T {
    fn num_components(&self) -> usize {
        (*self).num_components()
    }
    fn component_name(&self, index: usize) -> &str {
        (*self).component_name(index)
    }
    fn component_molar_mass(&self, index: usize) -> f64 {
        (*self).component_molar_mass(index)
    }
    fn component_critical(&self, index: usize) -> (f64, f64, f64) {
        (*self).component_critical(index)
    }
    fn component_triple_temperature(&self, index: usize) -> f64 {
        (*self).component_triple_temperature(index)
    }
    fn component_index(&self, name: &str) -> Option<usize> {
        (*self).component_index(name)
    }
    fn ideal_gas(&self, index: usize) -> Result<&IdealGas> {
        (*self).ideal_gas(index)
    }
    fn temperature_bounds(&self) -> (f64, f64) {
        (*self).temperature_bounds()
    }
    fn pure_saturation_pressure(&self, comp_index: usize, temperature: f64) -> Result<f64> {
        (*self).pure_saturation_pressure(comp_index, temperature)
    }
    fn tp_fugacity(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpFugacity> {
        (*self).tp_fugacity(temperature, pressure, z, phase, need_derivs)
    }
    fn tp_volume(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty> {
        (*self).tp_volume(temperature, pressure, z, phase, need_derivs)
    }
    fn tp_enthalpy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty> {
        (*self).tp_enthalpy(temperature, pressure, z, phase, need_derivs)
    }
    fn tp_entropy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty> {
        (*self).tp_entropy(temperature, pressure, z, phase, need_derivs)
    }
    fn tvn_thermo(
        &self,
        temperature: f64,
        volume: f64,
        moles: &[f64],
        need_derivs: bool,
    ) -> Result<TvnThermo> {
        (*self).tvn_thermo(temperature, volume, moles, need_derivs)
    }
    fn min_covolume(&self, temperature: f64, z: &[f64]) -> Result<f64> {
        (*self).min_covolume(temperature, z)
    }
    fn bubble_pressure(&self, temperature: f64, z: &[f64]) -> Result<MixtureSaturation> {
        (*self).bubble_pressure(temperature, z)
    }
    fn dew_pressure(&self, temperature: f64, z: &[f64]) -> Result<MixtureSaturation> {
        (*self).dew_pressure(temperature, z)
    }
    fn two_phase_tp_flash(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
    ) -> Result<FlashResult> {
        (*self).two_phase_tp_flash(temperature, pressure, z)
    }
    fn fluid_stability(&self, temperature: f64, pressure: f64, z: &[f64]) -> Result<bool> {
        (*self).fluid_stability(temperature, pressure, z)
    }
    fn mixture_critical_point(&self, z: &[f64]) -> Result<(f64, f64, f64)> {
        (*self).mixture_critical_point(z)
    }
}

fn component_matches(comp: &crate::Component, name: &str) -> bool {
    let trimmed = name.trim();
    comp.ident.eq_ignore_ascii_case(trimmed)
        || comp.name.eq_ignore_ascii_case(trimmed)
        || comp
            .aliases
            .iter()
            .any(|alias| alias.eq_ignore_ascii_case(trimmed))
}

fn normalize_z(z: &[f64], nc: usize) -> Result<(Vec<f64>, f64)> {
    if z.len() != nc || z.iter().any(|&v| !v.is_finite() || v < 0.0) {
        return Err(Error::InvalidInput(
            "finite non-negative composition matching component count required",
        ));
    }
    let total: f64 = z.iter().copied().sum();
    positive(total, "total composition")?;
    Ok((z.iter().map(|&v| v / total).collect(), total))
}

#[allow(clippy::too_many_arguments)]
fn build_tvn_thermo(
    t: f64,
    v: f64,
    moles: &[f64],
    f_v: f64,
    f_n: &[f64],
    f_tv: f64,
    f_vv: f64,
    f_tn: &[f64],
    f_vn: &[f64],
    f_nn: &[f64],
) -> Result<TvnThermo> {
    let nc = moles.len();
    let sum_n: f64 = moles.iter().copied().sum();
    positive(sum_n, "total moles")?;
    let rt = R * t;
    let pressure = -rt * f_v + sum_n * rt / v;
    let dp_dt = pressure / t - rt * f_tv;
    let dp_dv = -rt * (f_vv + sum_n / (v * v));
    let mut dp_dn = Vec::with_capacity(nc);
    for &fvni in f_vn {
        dp_dn.push(rt * (-fvni + 1.0 / v));
    }

    let sv = (v / rt).ln();
    let mut ln_fugacity = Vec::with_capacity(nc);
    let mut dln_fugacity_dt = Vec::with_capacity(nc);
    let mut dln_fugacity_dv = Vec::with_capacity(nc);
    let mut dln_fugacity_dn = vec![0.0; nc * nc];
    for i in 0..nc {
        let log_ni = if moles[i].abs() < LOG_CUTOFF {
            LOG_CUTOFF.ln()
        } else {
            moles[i].ln()
        };
        ln_fugacity.push(f_n[i] + log_ni - sv);
        dln_fugacity_dt.push(f_tn[i] + 1.0 / t);
        dln_fugacity_dv.push(f_vn[i] - 1.0 / v);
        for j in 0..nc {
            let mut val = f_nn[i * nc + j];
            if i == j && moles[i] > 0.0 {
                val += 1.0 / moles[i];
            }
            dln_fugacity_dn[i * nc + j] = val;
        }
    }

    let z_fac = v * pressure / (sum_n * rt);
    let ln_phi_tvp = if z_fac > 0.0 && z_fac.is_finite() {
        let ln_z = z_fac.ln();
        f_n.iter().map(|&fni| fni - ln_z).collect()
    } else {
        vec![f64::NAN; nc]
    };

    let fugacity_prefactor: Vec<f64> = f_n.iter().map(|&fni| (fni - sv).exp()).collect();

    Ok(TvnThermo {
        pressure,
        dp_dt,
        dp_dv,
        dp_dn,
        ln_fugacity,
        dln_fugacity_dt,
        dln_fugacity_dv,
        dln_fugacity_dn,
        ln_phi_tvp,
        fugacity_prefactor,
        f_nn: f_nn.to_vec(),
    })
}

fn resolve_cubic_phase(
    state: &crate::PreparedState<'_>,
    temperature: f64,
    pressure: f64,
    phase: Phase,
) -> Result<(f64, Phase)> {
    let (roots, count) = state.volumes(pressure)?;
    let v = state.volume(pressure, phase)?;
    let resolved = match phase {
        Phase::Liquid => Phase::Liquid,
        Phase::Vapor => Phase::Vapor,
        Phase::MinimumGibbs => {
            if count > 1 {
                if (v - roots[0]).abs() <= (v - roots[count - 1]).abs() {
                    Phase::Liquid
                } else {
                    Phase::Vapor
                }
            } else {
                let z_fac = pressure * v / (R * temperature);
                if z_fac > 0.5 {
                    Phase::Vapor
                } else {
                    Phase::Liquid
                }
            }
        }
    };
    Ok((v, resolved))
}

impl FluidSolidModel for Cubic {
    fn num_components(&self) -> usize {
        self.components().len()
    }

    fn component_name(&self, index: usize) -> &str {
        self.components()[index].ident
    }

    fn component_molar_mass(&self, index: usize) -> f64 {
        self.components()[index].molar_mass
    }

    fn component_critical(&self, index: usize) -> (f64, f64, f64) {
        let c = self.components()[index];
        (
            c.critical_temperature,
            c.critical_pressure,
            c.acentric_factor,
        )
    }

    fn component_triple_temperature(&self, index: usize) -> f64 {
        self.components()[index].source_triple_temperature()
    }

    fn component_index(&self, name: &str) -> Option<usize> {
        self.components()
            .iter()
            .position(|c| component_matches(c, name))
    }

    fn ideal_gas(&self, index: usize) -> Result<&IdealGas> {
        self.ideal_gas(index)
    }

    fn temperature_bounds(&self) -> (f64, f64) {
        self.temperature_bounds()
    }

    fn pure_saturation_pressure(&self, comp_index: usize, temperature: f64) -> Result<f64> {
        let nc = self.components().len();
        if comp_index >= nc {
            return Err(Error::InvalidInput("component index out of bounds"));
        }
        if nc == 1 {
            return Ok(self.saturation_pressure(temperature)?.pressure);
        }
        let mut z = vec![0.0; nc];
        z[comp_index] = 1.0;
        Ok(self.bubble_pressure(temperature, &z)?.pressure)
    }

    fn tp_fugacity(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpFugacity> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.components().len();
        let (x, n_tot) = normalize_z(z, nc)?;
        let state = self.prepare(temperature, &x)?;
        let (volume, resolved_phase) = resolve_cubic_phase(&state, temperature, pressure, phase)?;
        let mut ln_phi = vec![0.0; nc];
        state.ln_fugacity_tp_into(pressure, volume, &mut ln_phi)?;
        if need_derivs {
            let mut dt = vec![0.0; nc];
            let mut dp = vec![0.0; nc];
            let mut dn = vec![0.0; nc * nc];
            state.fugacity_derivatives_into(volume, &mut dt, &mut dp, &mut dn)?;
            if (n_tot - 1.0).abs() > 1.0e-15 {
                let inv_n = 1.0 / n_tot;
                for v in &mut dn {
                    *v *= inv_n;
                }
            }
            Ok(TpFugacity {
                ln_phi,
                dln_phi_dt: Some(dt),
                dln_phi_dp: Some(dp),
                dln_phi_dn: Some(dn),
                volume,
                resolved_phase,
            })
        } else {
            Ok(TpFugacity {
                ln_phi,
                dln_phi_dt: None,
                dln_phi_dp: None,
                dln_phi_dn: None,
                volume,
                resolved_phase,
            })
        }
    }

    fn tp_volume(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.components().len();
        let (x, _) = normalize_z(z, nc)?;
        let state = self.prepare(temperature, &x)?;
        let v = state.volume(pressure, phase)?;
        if !need_derivs {
            return Ok(TpProperty {
                value: v,
                dt: None,
                dp: None,
                dn: None,
            });
        }
        let (_, p_unit) = state.residual_helmholtz_and_pressure_tv_unit(v, true)?;
        if !p_unit.p_v.is_finite() || p_unit.p_v == 0.0 {
            return Err(Error::InvalidInput("singular pressure volume derivative"));
        }
        let v_t = -p_unit.p_t / p_unit.p_v;
        let v_p = 1.0 / p_unit.p_v;
        let v_n = p_unit.p_n.iter().map(|&pni| -pni / p_unit.p_v).collect();
        Ok(TpProperty {
            value: v,
            dt: Some(v_t),
            dp: Some(v_p),
            dn: Some(v_n),
        })
    }

    fn tp_enthalpy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.components().len();
        let (x, _) = normalize_z(z, nc)?;
        let state = self.prepare(temperature, &x)?;
        let v = state.volume(pressure, phase)?;
        if !need_derivs {
            let h = state.enthalpy(v)?;
            return Ok(TpProperty {
                value: h,
                dt: None,
                dp: None,
                dn: None,
            });
        }
        let (h_res_jet, p_unit) = state.residual_helmholtz_and_pressure_tv_unit(v, true)?;
        let t = temperature;
        let p_eval = p_unit.p;
        let p_v = p_unit.p_v;
        let p_t = p_unit.p_t;
        if !p_v.is_finite() || p_v == 0.0 {
            return Err(Error::InvalidInput("singular pressure volume derivative"));
        }
        let v_t = -p_t / p_v;
        let v_n: Vec<f64> = p_unit.p_n.iter().map(|&pni| -pni / p_v).collect();
        let h_res = -R * t * t * h_res_jet.f_t + p_eval * v - R * t;
        let cv_res = -R * (2.0 * t * h_res_jet.f_t + t * t * h_res_jet.f_tt);
        let cp_res = cv_res - t * p_t * p_t / p_v - R;
        let mut h_id = 0.0;
        let mut cp_id = 0.0;
        let mut h_dn = Vec::with_capacity(nc);
        for i in 0..nc {
            let id = self.ideal_gas(i)?.properties(t, p_eval)?;
            h_id += x[i] * id.enthalpy;
            cp_id += x[i] * id.cp;
            let h_res_dni = -R * t * t * h_res_jet.f_tn[i] + t * p_t * v_n[i] - R * t;
            h_dn.push(id.enthalpy + h_res_dni);
        }
        Ok(TpProperty {
            value: h_id + h_res,
            dt: Some(cp_id + cp_res),
            dp: Some(v - t * v_t),
            dn: Some(h_dn),
        })
    }

    fn tp_entropy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.components().len();
        let (x, _) = normalize_z(z, nc)?;
        let state = self.prepare(temperature, &x)?;
        let v = state.volume(pressure, phase)?;
        if !need_derivs {
            let s = state.entropy(v)?;
            return Ok(TpProperty {
                value: s,
                dt: None,
                dp: None,
                dn: None,
            });
        }
        let (h_res_jet, p_unit) = state.residual_helmholtz_and_pressure_tv_unit(v, true)?;
        let t = temperature;
        let p_eval = p_unit.p;
        let p_v = p_unit.p_v;
        let p_t = p_unit.p_t;
        if !p_v.is_finite() || p_v == 0.0 {
            return Err(Error::InvalidInput("singular pressure volume derivative"));
        }
        let v_t = -p_t / p_v;
        let v_n: Vec<f64> = p_unit.p_n.iter().map(|&pni| -pni / p_v).collect();
        let z_fac = p_eval * v / (R * t);
        positive(z_fac, "compressibility factor")?;
        let ln_z = z_fac.ln();
        let cv_res = -R * (2.0 * t * h_res_jet.f_t + t * t * h_res_jet.f_tt);
        let cp_res = cv_res - t * p_t * p_t / p_v - R;
        let s_res = -R * (h_res_jet.f + t * h_res_jet.f_t - ln_z);
        let mut s_id = 0.0;
        let mut cp_id = 0.0;
        let mut s_dn = Vec::with_capacity(nc);
        for i in 0..nc {
            let id = self.ideal_gas(i)?.properties(t, p_eval)?;
            cp_id += x[i] * id.cp;
            if x[i] > 0.0 {
                s_id += x[i] * (id.entropy - R * x[i].ln());
            }
            let s_id_i = id.entropy - R * x[i].max(LOG_CUTOFF).ln();
            let s_res_dni =
                -R * (h_res_jet.f_n[i] + t * h_res_jet.f_tn[i] - ln_z) + p_t * v_n[i] - R;
            s_dn.push(s_id_i + s_res_dni);
        }
        Ok(TpProperty {
            value: s_id + s_res,
            dt: Some((cp_id + cp_res) / t),
            dp: Some(-v_t),
            dn: Some(s_dn),
        })
    }

    fn tvn_thermo(
        &self,
        temperature: f64,
        volume: f64,
        moles: &[f64],
        _need_derivs: bool,
    ) -> Result<TvnThermo> {
        let h = self.residual_helmholtz_tv(temperature, volume, moles)?;
        build_tvn_thermo(
            temperature,
            volume,
            moles,
            h.f_v,
            &h.f_n,
            h.f_tv,
            h.f_vv,
            &h.f_tn,
            &h.f_vn,
            &h.f_nn,
        )
    }

    fn min_covolume(&self, temperature: f64, z: &[f64]) -> Result<f64> {
        let state = self.prepare(temperature, z)?;
        let mut b = 0.0;
        for (i, &zi) in z.iter().enumerate() {
            let mut ei = vec![0.0; z.len()];
            ei[i] = 1.0;
            let pure = self.prepare(temperature, &ei)?;
            let mut bi = pure.covolume();
            if self.volume_translation_enabled() {
                bi += self.volume_translation(i)?.evaluate(temperature)?.value;
            }
            b += zi * bi;
        }
        let _ = state;
        Ok(b.max(1.0e-7))
    }

    fn bubble_pressure(&self, temperature: f64, z: &[f64]) -> Result<MixtureSaturation> {
        Cubic::bubble_pressure(self, temperature, z)
    }

    fn dew_pressure(&self, temperature: f64, z: &[f64]) -> Result<MixtureSaturation> {
        Cubic::dew_pressure(self, temperature, z)
    }

    fn two_phase_tp_flash(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
    ) -> Result<FlashResult> {
        Cubic::tp_flash(self, temperature, pressure, z)
    }

    fn fluid_stability(&self, temperature: f64, pressure: f64, z: &[f64]) -> Result<bool> {
        Ok(Cubic::stability(self, temperature, pressure, z)?.stable)
    }

    fn mixture_critical_point(&self, z: &[f64]) -> Result<(f64, f64, f64)> {
        let cp = crate::mixture_critical::mixture_critical_point(self, z)?;
        Ok((cp.temperature, cp.volume, cp.pressure))
    }
}

fn cpa_pure_saturation_pressure(cpa: &Cpa, comp_index: usize, temperature: f64) -> Result<f64> {
    positive(temperature, "temperature")?;
    let nc = cpa.num_components();
    if comp_index >= nc {
        return Err(Error::InvalidInput("component index out of bounds"));
    }
    if nc == 1 {
        let prep = cpa.prepare(temperature, &[1.0])?;
        return Ok(prep.saturation_pressure(temperature)?.pressure);
    }
    let mut z = vec![0.0; nc];
    z[comp_index] = 1.0;
    let prep = PreparedCpa::new(cpa, temperature, &z)?;
    let comp = cpa.cubic().components()[comp_index];
    let tc = comp.critical_temperature;
    let pc = comp.critical_pressure;
    let w = comp.acentric_factor;
    let wilson_p = (pc * 10.0_f64.powf(-(7.0 / 3.0) * (1.0 + w) * (tc / temperature - 1.0)))
        .clamp(1.0, 0.95 * pc);
    let mut p = if wilson_p.is_finite() && wilson_p > 0.0 {
        wilson_p
    } else {
        101_325.0
    };
    for _ in 0..100 {
        let vl = prep.volume(p, Phase::Liquid)?;
        let vv = prep.volume(p, Phase::Vapor)?;
        if (vl - vv).abs() < 1.0e-6 * vl {
            return Err(Error::NotConverged(
                "CPA pure saturation roots converged to identical state",
            ));
        }
        let z_l = p * vl / (R * temperature);
        let z_v = p * vv / (R * temperature);
        let phi_l = prep.fugacity_coefficients(1.0 / vl, z_l)?[comp_index];
        let phi_v = prep.fugacity_coefficients(1.0 / vv, z_v)?[comp_index];
        let delta_phi = phi_l - phi_v;
        if delta_phi.abs() < 1.0e-10 {
            return Ok(p);
        }
        let d_delta_dlnp = p * (vl - vv) / (R * temperature);
        if !d_delta_dlnp.is_finite() || d_delta_dlnp.abs() < 1.0e-15 {
            return Err(Error::NotConverged(
                "CPA pure saturation derivative singular",
            ));
        }
        let d_ln_p = (-delta_phi / d_delta_dlnp).clamp(-2.0, 2.0);
        p = (p * d_ln_p.exp()).clamp(1.0e-6, 0.999 * pc);
    }
    Err(Error::NotConverged(
        "CPA pure saturation pressure did not converge",
    ))
}

impl FluidSolidModel for Cpa {
    fn num_components(&self) -> usize {
        self.num_components()
    }

    fn component_name(&self, index: usize) -> &str {
        self.cubic().components()[index].ident
    }

    fn component_molar_mass(&self, index: usize) -> f64 {
        self.cubic().components()[index].molar_mass
    }

    fn component_critical(&self, index: usize) -> (f64, f64, f64) {
        let c = self.cubic().components()[index];
        (
            c.critical_temperature,
            c.critical_pressure,
            c.acentric_factor,
        )
    }

    fn component_triple_temperature(&self, index: usize) -> f64 {
        self.cubic().components()[index].source_triple_temperature()
    }

    fn component_index(&self, name: &str) -> Option<usize> {
        self.cubic()
            .components()
            .iter()
            .position(|c| component_matches(c, name))
    }

    fn ideal_gas(&self, index: usize) -> Result<&IdealGas> {
        self.cubic().ideal_gas(index)
    }

    fn temperature_bounds(&self) -> (f64, f64) {
        self.cubic().temperature_bounds()
    }

    fn pure_saturation_pressure(&self, comp_index: usize, temperature: f64) -> Result<f64> {
        cpa_pure_saturation_pressure(self, comp_index, temperature)
    }

    fn tp_fugacity(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpFugacity> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.num_components();
        let (x, n_tot) = normalize_z(z, nc)?;
        let st = self.state_tp(temperature, pressure, &x, phase)?;
        let resolved_phase = match phase {
            Phase::Liquid => Phase::Liquid,
            Phase::Vapor => Phase::Vapor,
            Phase::MinimumGibbs => {
                let prep = self.prepare(temperature, &x)?;
                let vl = prep.volume(pressure, Phase::Liquid).ok();
                let vv = prep.volume(pressure, Phase::Vapor).ok();
                match (vl, vv) {
                    (Some(a), Some(b)) if (b - a).abs() > 1.0e-9 * b.max(a) => {
                        if (st.volume - b).abs() < (st.volume - a).abs() {
                            Phase::Vapor
                        } else {
                            Phase::Liquid
                        }
                    }
                    _ => {
                        let z_fac = pressure * st.volume / (R * temperature);
                        if z_fac > 0.5 {
                            Phase::Vapor
                        } else {
                            Phase::Liquid
                        }
                    }
                }
            }
        };
        if need_derivs {
            let mut dn = st.ln_fugacity.dn;
            if (n_tot - 1.0).abs() > 1.0e-15 {
                let inv_n = 1.0 / n_tot;
                for v in &mut dn {
                    *v *= inv_n;
                }
            }
            Ok(TpFugacity {
                ln_phi: st.ln_fugacity.ln_phi,
                dln_phi_dt: Some(st.ln_fugacity.dt),
                dln_phi_dp: Some(st.ln_fugacity.dp),
                dln_phi_dn: Some(dn),
                volume: st.volume,
                resolved_phase,
            })
        } else {
            Ok(TpFugacity {
                ln_phi: st.ln_fugacity.ln_phi,
                dln_phi_dt: None,
                dln_phi_dp: None,
                dln_phi_dn: None,
                volume: st.volume,
                resolved_phase,
            })
        }
    }

    fn tp_volume(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty> {
        let nc = self.num_components();
        let (x, _) = normalize_z(z, nc)?;
        if !need_derivs {
            let v = self.volume_tp(temperature, pressure, &x, phase)?;
            return Ok(TpProperty {
                value: v,
                dt: None,
                dp: None,
                dn: None,
            });
        }
        let st = self.state_tp(temperature, pressure, &x, phase)?;
        Ok(TpProperty {
            value: st.specific_volume.value,
            dt: Some(st.specific_volume.dt),
            dp: Some(st.specific_volume.dp),
            dn: Some(st.specific_volume.dn),
        })
    }

    fn tp_enthalpy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty> {
        let nc = self.num_components();
        let (x, _) = normalize_z(z, nc)?;
        let st = self.state_tp(temperature, pressure, &x, phase)?;
        if !need_derivs {
            return Ok(TpProperty {
                value: st.enthalpy.value,
                dt: None,
                dp: None,
                dn: None,
            });
        }
        Ok(TpProperty {
            value: st.enthalpy.value,
            dt: Some(st.enthalpy.dt),
            dp: Some(st.enthalpy.dp),
            dn: Some(st.enthalpy.dn),
        })
    }

    fn tp_entropy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<TpProperty> {
        let nc = self.num_components();
        let (x, _) = normalize_z(z, nc)?;
        let st = self.state_tp(temperature, pressure, &x, phase)?;
        if !need_derivs {
            return Ok(TpProperty {
                value: st.entropy.value,
                dt: None,
                dp: None,
                dn: None,
            });
        }
        Ok(TpProperty {
            value: st.entropy.value,
            dt: Some(st.entropy.dt),
            dp: Some(st.entropy.dp),
            dn: Some(st.entropy.dn),
        })
    }

    fn tvn_thermo(
        &self,
        temperature: f64,
        volume: f64,
        moles: &[f64],
        _need_derivs: bool,
    ) -> Result<TvnThermo> {
        let h = self.residual_helmholtz_tv(temperature, volume, moles)?;
        build_tvn_thermo(
            temperature,
            volume,
            moles,
            h.f_v,
            &h.f_n,
            h.f_tv,
            h.f_vv,
            &h.f_tn,
            &h.f_vn,
            &h.f_nn,
        )
    }

    fn min_covolume(&self, temperature: f64, z: &[f64]) -> Result<f64> {
        self.cubic().min_covolume(temperature, z)
    }

    fn bubble_pressure(&self, temperature: f64, z: &[f64]) -> Result<MixtureSaturation> {
        let nc = self.num_components();
        let (x, _) = normalize_z(z, nc)?;
        let active: Vec<usize> = x
            .iter()
            .enumerate()
            .filter(|&(_, &v)| v > 1.0e-15)
            .map(|(i, _)| i)
            .collect();
        if active.len() == 1 {
            let p = cpa_pure_saturation_pressure(self, active[0], temperature)?;
            let vl = self.volume_tp(temperature, p, &x, Phase::Liquid)?;
            let vv = self.volume_tp(temperature, p, &x, Phase::Vapor)?;
            return Ok(MixtureSaturation {
                kind: crate::SaturationKind::Bubble,
                temperature,
                pressure: p,
                liquid: x.clone(),
                vapor: x,
                liquid_volume: vl,
                vapor_volume: vv,
                dpdt: f64::NAN,
                iterations: 1,
                fugacity_residual: 0.0,
            });
        }
        Err(Error::Unsupported(
            "CPA mixture bubble pressure is not yet implemented",
        ))
    }

    fn dew_pressure(&self, temperature: f64, z: &[f64]) -> Result<MixtureSaturation> {
        let nc = self.num_components();
        let (x, _) = normalize_z(z, nc)?;
        let active: Vec<usize> = x
            .iter()
            .enumerate()
            .filter(|&(_, &v)| v > 1.0e-15)
            .map(|(i, _)| i)
            .collect();
        if active.len() == 1 {
            let p = cpa_pure_saturation_pressure(self, active[0], temperature)?;
            let vl = self.volume_tp(temperature, p, &x, Phase::Liquid)?;
            let vv = self.volume_tp(temperature, p, &x, Phase::Vapor)?;
            return Ok(MixtureSaturation {
                kind: crate::SaturationKind::Dew,
                temperature,
                pressure: p,
                liquid: x.clone(),
                vapor: x,
                liquid_volume: vl,
                vapor_volume: vv,
                dpdt: f64::NAN,
                iterations: 1,
                fugacity_residual: 0.0,
            });
        }
        Err(Error::Unsupported(
            "CPA mixture dew pressure is not yet implemented",
        ))
    }

    fn two_phase_tp_flash(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
    ) -> Result<FlashResult> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.num_components();
        let (x, _) = normalize_z(z, nc)?;
        let active_count = x.iter().filter(|&&v| v > 1.0e-15).count();
        if active_count > 1 {
            return Err(Error::Unsupported(
                "CPA mixture VLE stability and phase-split flashes are not yet implemented",
            ));
        }
        // Single-component CPA feed: resolve homogeneous phase directly under CPA
        // via minimum-Gibbs root selection (never delegating to the non-associating cubic).
        let fug = self.tp_fugacity(temperature, pressure, &x, Phase::MinimumGibbs, false)?;
        let (phase, vapor_fraction, liquid_fraction, liquid_volume, vapor_volume) =
            match fug.resolved_phase {
                Phase::Vapor => (crate::FlashPhase::Vapor, 1.0, 0.0, None, Some(fug.volume)),
                Phase::Liquid | Phase::MinimumGibbs => {
                    (crate::FlashPhase::Liquid, 0.0, 1.0, Some(fug.volume), None)
                }
            };
        Ok(FlashResult {
            temperature,
            pressure,
            feed: x.clone(),
            phase,
            liquid: x.clone(),
            vapor: x,
            vapor_fraction,
            liquid_fraction,
            liquid_volume,
            vapor_volume,
            fugacity_residual: 0.0,
            iterations: 0,
        })
    }

    fn fluid_stability(&self, temperature: f64, pressure: f64, z: &[f64]) -> Result<bool> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.num_components();
        let (x, _) = normalize_z(z, nc)?;
        let active_count = x.iter().filter(|&&v| v > 1.0e-15).count();
        if active_count > 1 {
            return Err(Error::Unsupported(
                "CPA mixture VLE stability analysis is not yet implemented",
            ));
        }
        Ok(true)
    }

    fn mixture_critical_point(&self, z: &[f64]) -> Result<(f64, f64, f64)> {
        let nc = self.num_components();
        let (x, _) = normalize_z(z, nc)?;
        let active_count = x.iter().filter(|&&v| v > 1.0e-15).count();
        if active_count > 1 {
            return Err(Error::Unsupported(
                "CPA mixture critical point is not yet implemented",
            ));
        }
        Err(Error::Unsupported(
            "CPA critical point is not yet implemented",
        ))
    }
}

/// Logarithm of solid fugacity coefficient and its `(T, P)` derivatives.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolidFugacity {
    /// `ln(phi^s) = (g^s - g^id) / (R T)`, clamped to `[-500, 500]`.
    pub ln_fugacity: f64,
    /// `d(ln phi^s)/dT` (1/K) (zero when clamped).
    pub dln_fugacity_dt: f64,
    /// `d(ln phi^s)/dP` (1/Pa) (zero when clamped).
    pub dln_fugacity_dp: f64,
    /// Whether `ln_fugacity` hit the `[-500, 500]` source limit.
    pub limited: bool,
}

/// Scalar solid property and its `(T, P)` derivatives.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolidProperty {
    /// Property value (`m^3/mol`, `J/mol`, or `J/(mol K)`).
    pub value: f64,
    /// Temperature derivative at constant pressure.
    pub dt: f64,
    /// Pressure derivative at constant temperature.
    pub dp: f64,
}

#[derive(Debug, Clone, Copy)]
struct Co2State {
    comp_index: usize,
    model: SolidCo2,
    t_triple: f64,
    p_triple: f64,
}

#[derive(Debug, Clone, Copy)]
struct H2oState {
    comp_index: usize,
    model: SolidWater,
    t_triple: f64,
    p_triple: f64,
}

/// Couples a fluid equation of state with initialized pure solid Gibbs models
/// (`CO2` dry ice and/or `H2O` ice Ih), replacing the global module state of
/// `src/solideos.f90`.
#[derive(Debug, Clone)]
pub struct SolidEos<M> {
    fluid: M,
    co2: Option<Co2State>,
    h2o: Option<H2oState>,
    solid_comp: Vec<usize>,
    t_min: f64,
    t_max: f64,
    p_min: f64,
    p_max: f64,
}

impl<M: FluidSolidModel> SolidEos<M> {
    /// Create a new solid-fluid container around `fluid` with no solids initialized.
    pub fn new(fluid: M) -> Self {
        let (t_min, t_max) = fluid.temperature_bounds();
        Self {
            fluid,
            co2: None,
            h2o: None,
            solid_comp: Vec::new(),
            t_min,
            t_max,
            p_min: DEFAULT_P_MIN,
            p_max: DEFAULT_P_MAX,
        }
    }

    /// Create a container and immediately initialize `solid_component` (`"CO2"` or `"H2O"`).
    pub fn with_solid(fluid: M, solid_component: &str) -> Result<Self> {
        let mut eos = Self::new(fluid);
        eos.solid_init(solid_component)?;
        Ok(eos)
    }

    /// Borrow the underlying fluid equation of state.
    pub fn fluid(&self) -> &M {
        &self.fluid
    }

    /// Mutably borrow the underlying fluid equation of state.
    pub fn fluid_mut(&mut self) -> &mut M {
        &mut self.fluid
    }

    /// Consume the wrapper and return the underlying fluid equation of state.
    pub fn into_fluid(self) -> M {
        self.fluid
    }

    /// Active temperature bounds `(t_min, t_max)` (K).
    pub fn temperature_bounds(&self) -> (f64, f64) {
        (self.t_min, self.t_max)
    }

    /// Set temperature bounds `(t_min, t_max)` (K) used by solid saturation solvers.
    pub fn set_temperature_bounds(&mut self, t_min: f64, t_max: f64) -> Result<()> {
        positive(t_min, "minimum temperature")?;
        positive(t_max, "maximum temperature")?;
        if t_min >= t_max {
            return Err(Error::InvalidInput(
                "minimum temperature must be smaller than maximum temperature",
            ));
        }
        self.t_min = t_min;
        self.t_max = t_max;
        Ok(())
    }

    /// Active pressure bounds `(p_min, p_max)` (Pa).
    pub fn pressure_bounds(&self) -> (f64, f64) {
        (self.p_min, self.p_max)
    }

    /// Set pressure bounds `(p_min, p_max)` (Pa) used by solid saturation solvers.
    pub fn set_pressure_bounds(&mut self, p_min: f64, p_max: f64) -> Result<()> {
        positive(p_min, "minimum pressure")?;
        positive(p_max, "maximum pressure")?;
        if p_min >= p_max {
            return Err(Error::InvalidInput(
                "minimum pressure must be smaller than maximum pressure",
            ));
        }
        self.p_min = p_min;
        self.p_max = p_max;
        Ok(())
    }

    /// Number of solids registered for multiphase checks (`nSolid`).
    pub fn num_solids(&self) -> usize {
        self.solid_comp.len()
    }

    /// Component indices registered for solid formation (`solidComp`).
    pub fn solid_components(&self) -> &[usize] {
        &self.solid_comp
    }

    /// Clear registered solids (`solideos::clear_solids`).
    pub fn clear_solids(&mut self) {
        self.solid_comp.clear();
    }

    /// Access the coupled solid CO2 model if initialized.
    pub fn solid_co2(&self) -> Option<&SolidCo2> {
        self.co2.as_ref().map(|s| &s.model)
    }

    /// Access the coupled solid H2O (ice Ih) model if initialized.
    pub fn solid_water(&self) -> Option<&SolidWater> {
        self.h2o.as_ref().map(|s| &s.model)
    }

    /// Component index of initialized solid CO2 (`CO2GIBBSMODEL`, zero-based).
    pub fn co2_component_index(&self) -> Option<usize> {
        self.co2.map(|s| s.comp_index)
    }

    /// Component index of initialized solid H2O (`H2OGIBBSMODEL`, zero-based).
    pub fn h2o_component_index(&self) -> Option<usize> {
        self.h2o.map(|s| s.comp_index)
    }

    /// Triple point `(T_tr (K), P_tr (Pa))` stored for `comp_index`.
    pub fn triple_point(&self, comp_index: usize) -> Option<(f64, f64)> {
        if let Some(s) = self.co2
            && s.comp_index == comp_index
        {
            return Some((s.t_triple, s.p_triple));
        }
        if let Some(s) = self.h2o
            && s.comp_index == comp_index
        {
            return Some((s.t_triple, s.p_triple));
        }
        None
    }

    fn add_solid(&mut self, comp_index: usize) {
        if !self.solid_comp.contains(&comp_index) {
            self.solid_comp.push(comp_index);
        }
    }

    /// Initialize solid model for `comp` (`"CO2"` or `"H2O"`) and register it in
    /// `solid_components` (`solideos::solid_init`).
    pub fn solid_init(&mut self, comp: &str) -> Result<usize> {
        let trimmed = comp.trim();
        if trimmed.eq_ignore_ascii_case("CO2") {
            let (idx, _, _) = self.init_dry_ice()?;
            self.add_solid(idx);
            Ok(idx)
        } else if trimmed.eq_ignore_ascii_case("H2O") {
            let idx = self.init_ice()?;
            self.add_solid(idx);
            Ok(idx)
        } else {
            Err(Error::UnsupportedDetail(format!(
                "solideos::solid_init - no solid model initialized for {trimmed}"
            )))
        }
    }

    /// Initialize the ice Ih (`h2o_gibbs`) model coupled to the fluid EOS liquid
    /// reference at `T0_H2O = 273.152519 K`, `P0_H2O = 101325 Pa` (`solideos::initIce`).
    ///
    /// Like Fortran `initIce`, this initializes the ice model without adding it
    /// to `solid_components`. Use [`Self::solid_init`] to also register it.
    pub fn init_ice(&mut self) -> Result<usize> {
        let idx = self
            .fluid
            .component_index("H2O")
            .ok_or_else(|| Error::UnknownComponent("H2O not present in fluid model".to_string()))?;
        let nc = self.fluid.num_components();
        let mut x = vec![0.0; nc];
        x[idx] = 1.0;
        let sl = self
            .fluid
            .tp_entropy(
                H2O_REFERENCE_TEMPERATURE,
                H2O_REFERENCE_PRESSURE,
                &x,
                Phase::Liquid,
                false,
            )?
            .value;
        let hl = self
            .fluid
            .tp_enthalpy(
                H2O_REFERENCE_TEMPERATURE,
                H2O_REFERENCE_PRESSURE,
                &x,
                Phase::Liquid,
                false,
            )?
            .value;
        let gl = hl - H2O_REFERENCE_TEMPERATURE * sl;
        let mut ice = SolidWater::new();
        ice.initialize(sl, gl)?;
        let (t_triple, p_triple) = match self
            .fluid
            .pure_saturation_pressure(idx, H2O_TRIPLE_TEMPERATURE)
        {
            Ok(p_sat) => (H2O_TRIPLE_TEMPERATURE, p_sat),
            Err(_) => (H2O_TRIPLE_TEMPERATURE, H2O_TRIPLE_PRESSURE),
        };
        self.h2o = Some(H2oState {
            comp_index: idx,
            model: ice,
            t_triple,
            p_triple,
        });
        // Refine exact coupled triple point if convergent; keep initial estimate otherwise.
        if let Ok((t_tr, p_tr)) = self.calc_single_comp_triple_point(idx, t_triple, p_triple)
            && let Some(state) = self.h2o.as_mut()
        {
            state.t_triple = t_tr;
            state.p_triple = p_tr;
        }
        Ok(idx)
    }

    /// Initialize the dry ice (`co2_gibbs`) model coupled to the fluid EOS at the
    /// CO2 triple point (`solideos::initDryIce`), returning `(comp_index, t_triple, p_triple)`.
    ///
    /// Like Fortran `initDryIce`, this initializes the dry ice model without
    /// adding it to `solid_components`. Use [`Self::solid_init`] to also register it.
    pub fn init_dry_ice(&mut self) -> Result<(usize, f64, f64)> {
        let idx = self
            .fluid
            .component_index("CO2")
            .ok_or_else(|| Error::UnknownComponent("CO2 not present in fluid model".to_string()))?;
        let nc = self.fluid.num_components();
        let mut x = vec![0.0; nc];
        x[idx] = 1.0;
        let t_init = CO2_TRIPLE_TEMPERATURE;
        let p_init = self.fluid.pure_saturation_pressure(idx, t_init)?;
        let sl_tr = self
            .fluid
            .tp_entropy(t_init, p_init, &x, Phase::Liquid, false)?
            .value;
        let hl_tr = self
            .fluid
            .tp_enthalpy(t_init, p_init, &x, Phase::Liquid, false)?
            .value;
        let gl_tr = hl_tr - t_init * sl_tr;
        let mut solid = SolidCo2::new();
        solid.initialize(sl_tr, gl_tr, t_init, p_init);
        self.co2 = Some(Co2State {
            comp_index: idx,
            model: solid,
            t_triple: t_init,
            p_triple: p_init,
        });
        let (t_tr, p_tr) = self
            .calc_single_comp_triple_point(idx, t_init, p_init)
            .unwrap_or((t_init, p_init));
        if let Some(state) = self.co2.as_mut() {
            state.t_triple = t_tr;
            state.p_triple = p_tr;
        }
        Ok((idx, t_tr, p_tr))
    }

    /// Dominant component index matching Fortran `maxloc(z)`.
    pub(crate) fn dominant_component(&self, z: &[f64]) -> Result<usize> {
        let nc = self.fluid.num_components();
        if z.len() != nc || z.is_empty() || z.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput(
                "finite composition matching component count required",
            ));
        }
        let mut best_i = 0;
        let mut best_val = z[0];
        for (i, &val) in z.iter().enumerate().skip(1) {
            if val > best_val {
                best_val = val;
                best_i = i;
            }
        }
        Ok(best_i)
    }

    /// Solid fugacity coefficient and derivatives for component `comp_index`
    /// (`solideos::solidGibbs_fug`).
    pub fn solid_gibbs_fugacity(
        &self,
        temperature: f64,
        pressure: f64,
        comp_index: usize,
    ) -> Result<SolidFugacity> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let ideal = self.fluid.ideal_gas(comp_index)?;
        let id = ideal.properties(temperature, pressure)?;
        let g_id = id.enthalpy - temperature * id.entropy;
        let dg_id_dt = -id.entropy;
        let dg_id_dp = temperature * R / pressure;

        let (g, dg_dt, dg_dp) = if let Some(co2) = self.co2
            && co2.comp_index == comp_index
        {
            (
                co2.model.gibbs(temperature, pressure),
                co2.model.dg_dt(temperature, pressure),
                co2.model.dg_dp(temperature, pressure),
            )
        } else if let Some(h2o) = self.h2o
            && h2o.comp_index == comp_index
        {
            let jet = h2o.model.prepare(temperature)?.gibbs(pressure)?;
            (jet.value, jet.dt, jet.dp)
        } else {
            return Err(Error::UnsupportedDetail(format!(
                "solideos::solidGibbs_fug - no solid model initialized for {}",
                self.fluid.component_name(comp_index)
            )));
        };

        let mut ln_fug = (g - g_id) / (R * temperature);
        let mut limited = false;
        if ln_fug < -LNFUG_LIMIT {
            ln_fug = -LNFUG_LIMIT;
            limited = true;
        } else if ln_fug > LNFUG_LIMIT {
            ln_fug = LNFUG_LIMIT;
            limited = true;
        }
        let (dln_fug_dt, dln_fug_dp) = if limited {
            (0.0, 0.0)
        } else {
            (
                (dg_dt - dg_id_dt) / (R * temperature) - ln_fug / temperature,
                (dg_dp - dg_id_dp) / (R * temperature),
            )
        };
        Ok(SolidFugacity {
            ln_fugacity: ln_fug,
            dln_fugacity_dt: dln_fug_dt,
            dln_fugacity_dp: dln_fug_dp,
            limited,
        })
    }

    /// Solid fugacity coefficient and derivatives given composition `z`
    /// (`solideos::solid_thermo`, selecting component via `maxloc(z)`).
    pub fn solid_thermo(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
    ) -> Result<SolidFugacity> {
        let idx = self.dominant_component(z)?;
        self.solid_gibbs_fugacity(temperature, pressure, idx)
    }

    /// Solid molar enthalpy (J/mol) and physical `(T, P)` derivatives
    /// (`solideos::solid_enthalpy`).
    ///
    /// Note: for `H2O`, `dt` returns the physical heat capacity `Cp = -T * d^2G/dT^2`
    /// (J/(mol K)), matching `dH/dT`. Use [`Self::solid_enthalpy_baseline`] if
    /// reproducing upstream Fortran's extra molar-mass factor in `sh2o_heat_capacity`.
    pub fn solid_enthalpy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
    ) -> Result<SolidProperty> {
        self.solid_enthalpy_impl(temperature, pressure, z, false)
    }

    /// Solid molar enthalpy matching upstream `solideos::solid_enthalpy`, including
    /// the extra molar-mass factor in Fortran `sh2o_heat_capacity` for `H2O`.
    pub fn solid_enthalpy_baseline(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
    ) -> Result<SolidProperty> {
        self.solid_enthalpy_impl(temperature, pressure, z, true)
    }

    fn solid_enthalpy_impl(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        baseline_cp: bool,
    ) -> Result<SolidProperty> {
        positive(temperature, "temperature")?;
        if !pressure.is_finite() {
            return Err(Error::InvalidInput("finite pressure required"));
        }
        let idx = self.dominant_component(z)?;
        if let Some(co2) = self.co2
            && co2.comp_index == idx
        {
            let h = co2.model.enthalpy(temperature, pressure);
            let dhdt = co2.model.heat_capacity(temperature, pressure);
            let dhdp = co2.model.dg_dp(temperature, pressure)
                - temperature * co2.model.d2g_dtdp(temperature, pressure);
            Ok(SolidProperty {
                value: h,
                dt: dhdt,
                dp: dhdp,
            })
        } else if let Some(h2o) = self.h2o
            && h2o.comp_index == idx
        {
            let st = h2o.model.state(temperature, pressure)?;
            let dhdt = if baseline_cp {
                st.baseline_heat_capacity_p
            } else {
                st.heat_capacity_p
            };
            let dhdp = st.gibbs.dp - temperature * st.gibbs.dtp;
            Ok(SolidProperty {
                value: st.enthalpy,
                dt: dhdt,
                dp: dhdp,
            })
        } else {
            Err(Error::UnsupportedDetail(format!(
                "solideos::solid_enthalpy - no solid model initialized for {}",
                self.fluid.component_name(idx)
            )))
        }
    }

    /// Solid molar entropy (J/(mol K)) and `(T, P)` derivatives (`solideos::solid_entropy`).
    pub fn solid_entropy(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
    ) -> Result<SolidProperty> {
        positive(temperature, "temperature")?;
        if !pressure.is_finite() {
            return Err(Error::InvalidInput("finite pressure required"));
        }
        let idx = self.dominant_component(z)?;
        if let Some(co2) = self.co2
            && co2.comp_index == idx
        {
            Ok(SolidProperty {
                value: co2.model.entropy(temperature, pressure),
                dt: -co2.model.d2g_dt2(temperature, pressure),
                dp: -co2.model.d2g_dtdp(temperature, pressure),
            })
        } else if let Some(h2o) = self.h2o
            && h2o.comp_index == idx
        {
            let st = h2o.model.state(temperature, pressure)?;
            Ok(SolidProperty {
                value: st.entropy,
                dt: -st.gibbs.dtt,
                dp: -st.gibbs.dtp,
            })
        } else {
            Err(Error::UnsupportedDetail(format!(
                "solideos::solid_entropy - no solid model initialized for {}",
                self.fluid.component_name(idx)
            )))
        }
    }

    /// Solid molar specific volume (m^3/mol) and `(T, P)` derivatives
    /// (`solideos::solid_specificVolume`).
    pub fn solid_specific_volume(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
    ) -> Result<SolidProperty> {
        positive(temperature, "temperature")?;
        if !pressure.is_finite() {
            return Err(Error::InvalidInput("finite pressure required"));
        }
        let idx = self.dominant_component(z)?;
        if let Some(co2) = self.co2
            && co2.comp_index == idx
        {
            Ok(SolidProperty {
                value: co2.model.dg_dp(temperature, pressure),
                dt: co2.model.d2g_dtdp(temperature, pressure),
                dp: co2.model.d2g_dp2(temperature, pressure),
            })
        } else if let Some(h2o) = self.h2o
            && h2o.comp_index == idx
        {
            let st = h2o.model.state(temperature, pressure)?;
            Ok(SolidProperty {
                value: st.volume,
                dt: st.gibbs.dtp,
                dp: st.gibbs.dpp,
            })
        } else {
            Err(Error::UnsupportedDetail(format!(
                "solideos::solid_specificVolume - no solid model initialized for {}",
                self.fluid.component_name(idx)
            )))
        }
    }

    /// Solid phase fraction estimate from existing fluid phase fractions and
    /// inverse fugacity coefficients (`solideos::solidFraction`).
    ///
    /// Positive values indicate that the pure solid phase of `comp_index` is stable.
    pub fn solid_fraction(
        comp_index: usize,
        z: &[f64],
        beta: &[f64],
        inv_fugacities: &[Vec<f64>],
        fugs: f64,
    ) -> Result<f64> {
        if comp_index >= z.len() || beta.len() != inv_fugacities.len() {
            return Err(Error::InvalidInput("solid_fraction dimension mismatch"));
        }
        let mut solid_beta = z[comp_index];
        for (i, &bi) in beta.iter().enumerate() {
            if inv_fugacities[i].len() != z.len() {
                return Err(Error::InvalidInput(
                    "inverse fugacity row length must match component count",
                ));
            }
            solid_beta -= bi * fugs * inv_fugacities[i][comp_index];
        }
        Ok(solid_beta)
    }

    /// Evaluate solid fugacity and solid stability indicator (`solideos::solidForming`).
    ///
    /// Returns `(solid_beta, ln_fugs)`. If `solid_beta > 0.0`, the solid phase is stable.
    pub fn solid_forming(
        &self,
        temperature: f64,
        pressure: f64,
        comp_index: usize,
        z: &[f64],
        beta: &[f64],
        inv_fugacities: &[Vec<f64>],
    ) -> Result<(f64, f64)> {
        let sf = self.solid_gibbs_fugacity(temperature, pressure, comp_index)?;
        let fugs = sf.ln_fugacity.exp();
        let solid_beta = Self::solid_fraction(comp_index, z, beta, inv_fugacities, fugs)?;
        Ok((solid_beta, sf.ln_fugacity))
    }

    /// Test whether the first registered solid (`solid_components()[0]`) is stable
    /// with respect to the existing fluid phases (`solideos::isFormingSolid`).
    ///
    /// Returns `(is_forming, beta_sol)`.
    pub fn is_forming_solid(
        &self,
        temperature: f64,
        pressure: f64,
        z: &[f64],
        beta: &[f64],
        compositions: &[Vec<f64>],
        phases: &[VlsPhase],
    ) -> Result<(bool, f64)> {
        let is = *self.solid_comp.first().ok_or(Error::InvalidInput(
            "no solid component registered in SolidEos",
        ))?;
        let nd = beta.len();
        if nd == 0 || compositions.len() != nd || phases.len() != nd {
            return Err(Error::InvalidInput(
                "phase arrays must have matching length",
            ));
        }
        let mut inv_fugacities = Vec::with_capacity(nd);
        for i in 0..nd {
            let comp_i: &[f64] = if nd == 1 { z } else { &compositions[i] };
            let fluid_phase = match phases[i] {
                VlsPhase::Single | VlsPhase::MinimumGibbs => Phase::MinimumGibbs,
                VlsPhase::Liquid => Phase::Liquid,
                VlsPhase::Vapor => Phase::Vapor,
                VlsPhase::Solid => {
                    return Err(Error::InvalidInput(
                        "is_forming_solid expects fluid phases only",
                    ));
                }
            };
            let fug = self
                .fluid
                .tp_fugacity(temperature, pressure, comp_i, fluid_phase, false)?;
            inv_fugacities.push(fug.ln_phi.iter().map(|&lp| (-lp).exp()).collect());
        }
        let (beta_sol, _) =
            self.solid_forming(temperature, pressure, is, z, beta, &inv_fugacities)?;
        Ok((beta_sol > 0.0, beta_sol))
    }

    /// Locate the single-component solid-liquid-vapor triple point `(T_tr, P_tr)`
    /// by solving `ln phi^V(T, P) = ln phi^S(T, P)` and `ln phi^L(T, P) = ln phi^S(T, P)`
    /// (`solideos::calc_single_comp_triple_point`).
    pub fn calc_single_comp_triple_point(
        &self,
        comp_index: usize,
        t_guess: f64,
        p_guess: f64,
    ) -> Result<(f64, f64)> {
        positive(t_guess, "triple temperature guess")?;
        positive(p_guess, "triple pressure guess")?;
        let nc = self.fluid.num_components();
        if comp_index >= nc {
            return Err(Error::InvalidInput("component index out of bounds"));
        }
        let mut z = vec![0.0; nc];
        z[comp_index] = 1.0;

        let x_min = [self.t_min.ln(), self.p_min.ln()];
        let x_max = [self.t_max.ln(), self.p_max.ln()];
        let mut x = [
            t_guess.ln().clamp(x_min[0], x_max[0]),
            p_guess.ln().clamp(x_min[1], x_max[1]),
        ];

        for _ in 0..200 {
            let t = x[0].exp();
            let p = x[1].exp();
            let fv = self.fluid.tp_fugacity(t, p, &z, Phase::Vapor, true)?;
            let fl = self.fluid.tp_fugacity(t, p, &z, Phase::Liquid, true)?;
            let fs = self.solid_gibbs_fugacity(t, p, comp_index)?;

            let r0 = fv.ln_phi[comp_index] - fs.ln_fugacity;
            let r1 = fl.ln_phi[comp_index] - fs.ln_fugacity;
            let norm = r0.abs().max(r1.abs());
            if norm < 1.0e-12 {
                return Ok((t, p));
            }

            let fv_t = fv.dln_phi_dt.as_ref().unwrap()[comp_index];
            let fv_p = fv.dln_phi_dp.as_ref().unwrap()[comp_index];
            let fl_t = fl.dln_phi_dt.as_ref().unwrap()[comp_index];
            let fl_p = fl.dln_phi_dp.as_ref().unwrap()[comp_index];

            let mut jac = [
                t * (fv_t - fs.dln_fugacity_dt),
                p * (fv_p - fs.dln_fugacity_dp),
                t * (fl_t - fs.dln_fugacity_dt),
                p * (fl_p - fs.dln_fugacity_dp),
            ];
            let mut rhs = [-r0, -r1];
            solve_linear_in_place(&mut jac, &mut rhs)?;

            let mut scale: f64 = 1.0;
            for k in 0..2 {
                if rhs[k].abs() > 0.5 {
                    scale = scale.min(0.5 / rhs[k].abs());
                }
                if x[k] + scale * rhs[k] < x_min[k] && rhs[k] < 0.0 {
                    scale = scale.min((x_min[k] - x[k]) / rhs[k]);
                } else if x[k] + scale * rhs[k] > x_max[k] && rhs[k] > 0.0 {
                    scale = scale.min((x_max[k] - x[k]) / rhs[k]);
                }
            }

            let mut accepted = false;
            let mut alpha = scale;
            for _ in 0..8 {
                let cand = [x[0] + alpha * rhs[0], x[1] + alpha * rhs[1]];
                let tc = cand[0].exp();
                let pc = cand[1].exp();
                if let (Ok(fv_c), Ok(fl_c), Ok(fs_c)) = (
                    self.fluid.tp_fugacity(tc, pc, &z, Phase::Vapor, false),
                    self.fluid.tp_fugacity(tc, pc, &z, Phase::Liquid, false),
                    self.solid_gibbs_fugacity(tc, pc, comp_index),
                ) {
                    let cn = (fv_c.ln_phi[comp_index] - fs_c.ln_fugacity)
                        .abs()
                        .max((fl_c.ln_phi[comp_index] - fs_c.ln_fugacity).abs());
                    if cn < norm || alpha < 1.0e-2 {
                        x = cand;
                        accepted = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !accepted {
                x = [x[0] + 0.25 * scale * rhs[0], x[1] + 0.25 * scale * rhs[1]];
            }
        }
        Err(Error::NotConverged(
            "single-component triple point Newton solver did not converge",
        ))
    }
}

/// Build an ice Ih (`SolidWater`) model coupled to the liquid reference of `model`
/// at `T0_H2O = 273.152519 K` and `P0_H2O = 101325 Pa` (`solideos::initIce`).
pub fn solid_water_with_fluid_reference<M: FluidSolidModel>(model: &M) -> Result<SolidWater> {
    let mut solid_eos = SolidEos::new(model);
    solid_eos.init_ice()?;
    solid_eos
        .solid_water()
        .copied()
        .ok_or(Error::InvalidInput("failed to initialize solid water"))
}
