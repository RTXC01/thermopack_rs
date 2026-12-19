//! Structure-I (sI) clathrate gas hydrate thermodynamics (van der Waals–Platteeuw
//! model with McKoy–Sinanoglu Kihara cell potentials and Holder reference states).
//! Ported from `src/hydrate.f90`.
//! Copyright thermotools and Contributors. Apache-2.0.

use std::f64::consts::PI;

use crate::R;
use crate::cubic::Phase;
use crate::error::{Error, Result, positive};
use crate::quadrature_data::{KRONROD_61_NODES, KRONROD_61_WEIGHTS};
use crate::solid_saturation::pegasus_bracket;
use crate::solideos::{FluidSolidModel, SolidEos};
use crate::vls::VlsPhase;

/// Boltzmann constant (J/K) matching `thermopack_constants::kB_const`.
pub const K_BOLTZMANN: f64 = 1.380649e-23;

/// Number of cavity types in structure-I (sI) hydrate (small and large).
pub const N_CAVITIES: usize = 2;
/// Small cavity index (`SMALL_CAVITY` = 1 in Fortran, 0 in Rust).
pub const SMALL_CAVITY: usize = 0;
/// Large cavity index (`LARGE_CAVITY` = 2 in Fortran, 1 in Rust).
pub const LARGE_CAVITY: usize = 1;

/// Number of cavities of each type per water molecule (`v_cav`).
pub const V_CAV: [f64; N_CAVITIES] = [1.0 / 23.0, 3.0 / 23.0];
/// Coordination number of each sI cavity (Avalonitis 1994).
pub const Z_CAV: [f64; N_CAVITIES] = [20.0, 24.0];
/// Average cavity radius (Å) of each sI cavity (Avalonitis 1994).
pub const R_CAV: [f64; N_CAVITIES] = [3.95, 4.33];

/// Water triple point temperature (K) (`hydrate::Ttriple`).
pub const T_TRIPLE: f64 = 273.16;

/// Kihara potential parameters for a guest molecule in sI hydrate cavities.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KiharaRecord {
    /// Component identifier (`"CO2"`, `"C1"`).
    pub component: &'static str,
    /// Segment diameter `sigma` (Å).
    pub sigma: f64,
    /// Well depth `epsilon / k_B` (K).
    pub eps_depth_div_k: f64,
    /// Hard-core radius `alpha` (Å).
    pub alpha: f64,
    /// Parameter-set reference string (`"AVALONITIS"`, `"KALORAZI/DEFAULT"`, `"SLOAN"`, `"JAGER"`).
    pub reference: &'static str,
}

/// Active Kihara parameters for a single component in a hydrate model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KiharaParams {
    /// Segment diameter `sigma` (Å).
    pub sigma: f64,
    /// Well depth `epsilon / k_B` (K).
    pub eps_depth_div_k: f64,
    /// Hard-core radius `alpha` (Å).
    pub alpha: f64,
}

/// Complete compiled Kihara parameter table from `src/hydrate.f90`.
pub const KIHARA_DATABASE: [KiharaRecord; 7] = [
    // Avalonitis (1994): 10.1016/0009-2509(94)85087-9
    KiharaRecord {
        component: "CO2",
        sigma: 2.349,
        eps_depth_div_k: 420.3,
        alpha: 0.7530,
        reference: "AVALONITIS",
    },
    KiharaRecord {
        component: "C1",
        sigma: 3.067,
        eps_depth_div_k: 199.5,
        alpha: 0.295,
        reference: "AVALONITIS",
    },
    // Kalorazi (1995), PhD thesis, Heriot-Watt University
    KiharaRecord {
        component: "CO2",
        sigma: 2.9040,
        eps_depth_div_k: 171.97,
        alpha: 0.7530,
        reference: "KALORAZI/DEFAULT",
    },
    KiharaRecord {
        component: "C1",
        sigma: 3.2512,
        eps_depth_div_k: 153.69,
        alpha: 0.2950,
        reference: "KALORAZI/DEFAULT",
    },
    // Sloan & Koh (2008), Clathrate Hydrates of Natural Gases, 3rd ed.
    KiharaRecord {
        component: "CO2",
        sigma: 2.97638,
        eps_depth_div_k: 175.405,
        alpha: 0.6805,
        reference: "SLOAN",
    },
    KiharaRecord {
        component: "C1",
        sigma: 3.14393,
        eps_depth_div_k: 155.593,
        alpha: 0.3834,
        reference: "SLOAN",
    },
    // Jager et al. (2013): 10.1016/j.fluid.2012.10.017
    KiharaRecord {
        component: "CO2",
        sigma: 2.9463252,
        eps_depth_div_k: 175.405,
        alpha: 0.6805,
        reference: "JAGER",
    },
];

/// Input parameter bundle for Kihara cell-potential functions (`param(1:6)` in `hydrate.f90`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KiharaCellParam {
    /// Cavity coordination number `z` (-).
    pub z_cav: f64,
    /// Cavity radius `R` (Å).
    pub r_cav: f64,
    /// Hard-core radius `alpha` (Å).
    pub alpha: f64,
    /// Segment diameter `sigma` (Å).
    pub sigma: f64,
    /// Well depth `epsilon / k_B` (K).
    pub eps_over_k: f64,
    /// Temperature `T` (K).
    pub temperature: f64,
}

/// Output of `fugacity_water_in_hydrate_tvn` (`hydrate::fugacity_water_in_hydrate_TVn`).
#[derive(Debug, Clone)]
pub struct HydrateFugacityTvn {
    /// Fugacity of water in hydrate `f_w^H` (Pa).
    pub fugacity: f64,
    /// `df_w^H / dT` at fixed `(V, n)` (Pa/K).
    pub df_dt: f64,
    /// `df_w^H / dV` at fixed `(T, n)` (Pa/m^3).
    pub df_dv: f64,
    /// `df_w^H / dn_i` at fixed `(T, V)` (Pa/mol).
    pub df_dn: Vec<f64>,
}

/// Output of Poynting water-ice fugacity evaluation (`hydrate::poynting_water_ice`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WaterFugacityResult {
    /// Pure water fugacity `f_w` (Pa).
    pub fugacity: f64,
    /// Exact analytical `df_w / dT` at fixed `P` (Pa/K).
    pub df_dt: f64,
    /// `df_w / dP` at fixed `T` (-).
    pub df_dp: f64,
    /// Upstream Fortran `poynting_water_ice` `fug_w_T` (omits `vi_T` and `P_sat_T` inside `exp_pdiff_T`).
    pub baseline_df_dt: f64,
    /// Stable water reference phase (`VlsPhase::Liquid` or `VlsPhase::Solid`).
    pub phase: VlsPhase,
}

/// Precomputed 61-point Gauss-Kronrod nodes and weights on `[-1, 1]` matching
/// `quadrature::Quadrature::Kronrod61` without heap allocation.
const fn build_kronrod_61() -> ([f64; 61], [f64; 61]) {
    let mut x = [0.0; 61];
    let mut w = [0.0; 61];
    x[30] = KRONROD_61_NODES[30];
    w[30] = KRONROD_61_WEIGHTS[30];
    let mut i = 0;
    while i < 30 {
        x[i] = -KRONROD_61_NODES[i];
        x[31 + i] = KRONROD_61_NODES[29 - i];
        w[i] = KRONROD_61_WEIGHTS[i];
        w[31 + i] = KRONROD_61_WEIGHTS[29 - i];
        i += 1;
    }
    (x, w)
}

const K61: ([f64; 61], [f64; 61]) = build_kronrod_61();

/// Look up Kihara potential parameters for `component` and `param_ref`.
///
/// Matches `/`-separated tokens in `KiharaRecord::reference` case-insensitively
/// (preferring the earliest token position as in ThermoPack `string_match_val`),
/// falling back to `"DEFAULT"` (`"KALORAZI/DEFAULT"`).
pub fn lookup_kihara_params(component: &str, param_ref: &str) -> Option<KiharaParams> {
    let target = param_ref.trim();
    let mut best_match: Option<(usize, KiharaParams)> = None;
    let mut default_match: Option<KiharaParams> = None;

    for rec in &KIHARA_DATABASE {
        if !rec.component.eq_ignore_ascii_case(component.trim()) {
            continue;
        }
        let params = KiharaParams {
            sigma: rec.sigma,
            eps_depth_div_k: rec.eps_depth_div_k,
            alpha: rec.alpha,
        };
        if let Some(pos) = token_match_position(target, rec.reference)
            && best_match.is_none_or(|(best_pos, _)| pos < best_pos)
        {
            best_match = Some((pos, params));
        }
        if default_match.is_none() && token_match_position("DEFAULT", rec.reference).is_some() {
            default_match = Some(params);
        }
    }
    best_match.map(|(_, p)| p).or(default_match)
}

/// Match `query` against `/`-separated reference string (returns 0-based byte offset).
fn token_match_position(query: &str, ref_str: &str) -> Option<usize> {
    if query.is_empty() {
        return None;
    }
    let q_upper = query.to_ascii_uppercase();
    let r_upper = ref_str.to_ascii_uppercase();
    let mut offset = 0usize;
    for token in r_upper.split('/') {
        if token.trim() == q_upper {
            return Some(offset);
        }
        offset += token.len() + 1;
    }
    None
}

#[inline]
fn kihara_delta(n: i32, r: f64, r_large: f64, alpha: f64) -> f64 {
    let a = 1.0 - r / r_large - alpha / r_large;
    let b = 1.0 + r / r_large - alpha / r_large;
    (a.powi(-n) - b.powi(-n)) / f64::from(n)
}

#[inline]
fn kihara_delta_r(n: i32, r: f64, r_large: f64, alpha: f64) -> f64 {
    let a = 1.0 - r / r_large - alpha / r_large;
    let b = 1.0 + r / r_large - alpha / r_large;
    (a.powi(-n - 1) + b.powi(-n - 1)) / r_large
}

/// Kihara cell potential divided by `k_B T` and its radial derivative
/// `(w / kT, d(w / kT)/dr)` (`hydrate::kihara_w_over_kT`, McKoy & Sinanoglu 1963).
#[inline]
pub fn kihara_w_over_kt(r: f64, p: &KiharaCellParam) -> (f64, f64) {
    let sr = p.sigma / r;
    let sr_r = -p.sigma / (r * r);
    let s_r = p.sigma / p.r_cav;
    let s_r5 = s_r.powi(5);
    let s_r11 = s_r5 * s_r5 * s_r;
    let a_r = p.alpha / p.r_cav;

    let d10 = kihara_delta(10, r, p.r_cav, p.alpha);
    let d11 = kihara_delta(11, r, p.r_cav, p.alpha);
    let d4 = kihara_delta(4, r, p.r_cav, p.alpha);
    let d5 = kihara_delta(5, r, p.r_cav, p.alpha);

    let t11 = d10 + a_r * d11;
    let t5 = d4 + a_r * d5;

    let prefac = 2.0 * p.z_cav * p.eps_over_k / p.temperature;
    let w = prefac * (sr * s_r11 * t11 - sr * s_r5 * t5);

    let d10_r = kihara_delta_r(10, r, p.r_cav, p.alpha);
    let d11_r = kihara_delta_r(11, r, p.r_cav, p.alpha);
    let d4_r = kihara_delta_r(4, r, p.r_cav, p.alpha);
    let d5_r = kihara_delta_r(5, r, p.r_cav, p.alpha);

    let w_r = prefac
        * (sr_r * s_r11 * t11 - sr_r * s_r5 * t5 + sr * s_r11 * (d10_r + a_r * d11_r)
            - sr * s_r5 * (d4_r + a_r * d5_r));
    (w, w_r)
}

/// Kihara integrand `exp(-w(r)/kT) * r^2` with its `T` and `r` derivatives
/// `(fun, fun_T, fun_r)` (`hydrate::kihara_integrand_diff`).
#[inline]
pub fn kihara_integrand_diff(r: f64, p: &KiharaCellParam) -> (f64, f64, f64) {
    let (w, w_r) = kihara_w_over_kt(r, p);
    let e = (-w).exp();
    let fun = e * r * r;
    let fun_t = fun * w / p.temperature;
    let fun_r = e * r * (2.0 - w_r * r);
    (fun, fun_t, fun_r)
}

/// Solve for the upper integration radius `r0` (Å) where `exp(-w(r0)/kT) * r0^2 = almost_zero`
/// (`f64::MIN_POSITIVE`) and its temperature derivative `dr0/dT` (Å/K)
/// (`hydrate::calc_zero_kihara_integrand`).
pub fn calc_zero_kihara_integrand(p: &KiharaCellParam) -> Result<(f64, f64)> {
    positive(p.temperature, "temperature")?;
    let r_min = 0.1_f64;
    let r_max = p.r_cav - 2.0 * p.alpha;
    if r_max <= r_min {
        return Err(Error::InvalidInput("invalid Kihara cavity radius bounds"));
    }
    let ln_almost_zero = f64::MIN_POSITIVE.ln();
    let mut r = 1.0_f64.clamp(r_min, r_max);

    for _ in 0..50 {
        let (w, w_r) = kihara_w_over_kt(r, p);
        let f = -w + 2.0 * r.ln() - ln_almost_zero;
        let df_dr = -w_r + 2.0 / r;
        if f.abs() < 1.0e-10 {
            let df_dt = w / p.temperature;
            let r0_t = -df_dt / df_dr;
            return Ok((r, r0_t));
        }
        if !df_dr.is_finite() || df_dr.abs() < f64::MIN_POSITIVE {
            return Err(Error::NotConverged(
                "singular derivative in calc_zero_kihara_integrand",
            ));
        }
        let mut dr = -f / df_dr;
        // Keep step within [r_min, r_max] with damping if needed.
        if r + dr <= r_min {
            dr = 0.5 * (r_min - r);
        } else if r + dr >= r_max {
            dr = 0.5 * (r_max - r);
        }
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..8 {
            let rc = (r + alpha * dr).clamp(r_min, r_max);
            let (wc, _) = kihara_w_over_kt(rc, p);
            let fc = -wc + 2.0 * rc.ln() - ln_almost_zero;
            if fc.is_finite() && (fc.abs() < f.abs() || alpha < 1.0e-2) {
                r = rc;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            r = (r + 0.25 * dr).clamp(r_min, r_max);
        }
    }
    Err(Error::NotConverged(
        "calc_zero_kihara_integrand did not converge",
    ))
}

/// Integrate `exp(-w(r)/kT) * r^2` and its temperature derivative on `[0, r0(T)]`
/// using the 61-point Gauss-Kronrod rule without heap allocations.
fn integrate_kihara_k61(p: &KiharaCellParam, r0: f64, r0_t: f64) -> (f64, f64) {
    let half = 0.5 * r0;
    let half_t = 0.5 * r0_t;
    let mut integral = 0.0;
    let mut integral_t = 0.0;
    let (nodes, weights) = &K61;
    for i in 0..61 {
        let r = half * nodes[i] + half;
        let r_t = (nodes[i] + 1.0) * half_t;
        let (fun, fun_t, fun_r) = kihara_integrand_diff(r, p);
        let pref = half * weights[i];
        let pref_t = half_t * weights[i];
        integral += pref * fun;
        integral_t += pref * fun_t + pref_t * fun + pref * fun_r * r_t;
    }
    (integral, integral_t)
}

/// Owned sI hydrate model coupled to a fluid equation of state (`SolidEos<M>`).
/// Replaces the module globals of `src/hydrate.f90`.
#[derive(Debug, Clone)]
pub struct HydrateModel<M> {
    solid_eos: SolidEos<M>,
    water_idx: usize,
    p_triple: f64,
    kihara: Vec<Option<KiharaParams>>,
    use_solid_ice_eos: bool,
    use_baseline_poynting_dt: bool,
}

impl<M: FluidSolidModel> HydrateModel<M> {
    /// Initialize a structure-I hydrate model (`hydrate::init_hydrate_model`).
    ///
    /// * `fluid`: fluid equation of state containing `"H2O"` and guest components.
    /// * `param_ref`: Kihara parameter reference (`"DEFAULT"`, `"KALORAZI"`, `"AVALONITIS"`, `"SLOAN"`, `"JAGER"`).
    /// * `use_solid_ice_eos`: when `true`, couples `SolidWater` (`h2o_gibbs`) via `solid_init("H2O")`;
    ///   when `false`, uses the Wagner (1994) Poynting ice correlation (`poynting_water_ice`).
    pub fn new(fluid: M, param_ref: &str, use_solid_ice_eos: bool) -> Result<Self> {
        let water_idx = fluid
            .component_index("H2O")
            .ok_or_else(|| Error::UnknownComponent("H2O not found among components".to_string()))?;
        let p_triple = fluid.pure_saturation_pressure(water_idx, T_TRIPLE)?;
        let nc = fluid.num_components();
        let mut kihara = Vec::with_capacity(nc);
        for j in 0..nc {
            let name = fluid.component_name(j);
            kihara.push(lookup_kihara_params(name, param_ref));
        }
        let mut solid_eos = SolidEos::new(fluid);
        if use_solid_ice_eos {
            solid_eos.solid_init("H2O")?;
        }
        Ok(Self {
            solid_eos,
            water_idx,
            p_triple,
            kihara,
            use_solid_ice_eos,
            use_baseline_poynting_dt: false,
        })
    }

    /// Borrow the underlying fluid equation of state.
    pub fn fluid(&self) -> &M {
        self.solid_eos.fluid()
    }

    /// Borrow the coupled [`SolidEos`] container.
    pub fn solid_eos(&self) -> &SolidEos<M> {
        &self.solid_eos
    }

    /// Zero-based index of water (`"H2O"`) in the fluid model (`hydrate::water_idx`).
    pub fn water_index(&self) -> usize {
        self.water_idx
    }

    /// Coupled pure-water triple-point pressure (Pa) (`hydrate::Ptriple`).
    pub fn p_triple(&self) -> f64 {
        self.p_triple
    }

    /// Whether the coupled `h2o_gibbs` ice Ih EOS is active (`use_solid_ice_eos`).
    pub fn uses_solid_ice_eos(&self) -> bool {
        self.use_solid_ice_eos
    }

    /// Access the active Kihara parameters for each component.
    pub fn kihara_params(&self) -> &[Option<KiharaParams>] {
        &self.kihara
    }

    /// Override Kihara parameters for component `index`.
    pub fn set_kihara_params(&mut self, index: usize, params: Option<KiharaParams>) -> Result<()> {
        if index >= self.kihara.len() {
            return Err(Error::InvalidInput("component index out of bounds"));
        }
        if let Some(p) = params {
            positive(p.sigma, "Kihara sigma")?;
            positive(p.eps_depth_div_k, "Kihara eps_depth_div_k")?;
            if !p.alpha.is_finite() || p.alpha < 0.0 {
                return Err(Error::InvalidInput(
                    "non-negative finite Kihara alpha required",
                ));
            }
        }
        self.kihara[index] = params;
        Ok(())
    }

    /// Toggle whether `poynting_water_ice` uses upstream Fortran's approximate
    /// temperature derivative (dropping `vi_T` and `P_sat_T` inside `exp_pdiff_T`).
    pub fn set_baseline_poynting_dt(&mut self, baseline: bool) {
        self.use_baseline_poynting_dt = baseline;
    }

    /// Calculate Langmuir constants `C[j][i]` (1/Pa) and temperature derivatives
    /// `C_T[j][i]` (1/(Pa K)) via 61-point Gauss-Kronrod integration of the Kihara
    /// cell potential (`hydrate::get_langmuir_constants_kihara`).
    #[allow(clippy::type_complexity)]
    pub fn langmuir_constants_kihara(
        &self,
        temperature: f64,
    ) -> Result<(Vec<[f64; N_CAVITIES]>, Vec<[f64; N_CAVITIES]>)> {
        positive(temperature, "temperature")?;
        let nc = self.fluid().num_components();
        let mut c = vec![[0.0; N_CAVITIES]; nc];
        let mut c_t = vec![[0.0; N_CAVITIES]; nc];
        let factor = 4.0 * PI * 1.0e-30 / K_BOLTZMANN;

        for j in 0..nc {
            let Some(kp) = self.kihara[j] else {
                continue;
            };
            for i in 0..N_CAVITIES {
                let param = KiharaCellParam {
                    z_cav: Z_CAV[i],
                    r_cav: R_CAV[i],
                    alpha: kp.alpha,
                    sigma: kp.sigma,
                    eps_over_k: kp.eps_depth_div_k,
                    temperature,
                };
                let (r0, r0_t) = calc_zero_kihara_integrand(&param)?;
                let (integral, i_t) = integrate_kihara_k61(&param, r0, r0_t);
                c[j][i] = factor * integral / temperature;
                c_t[j][i] = factor * (-integral / (temperature * temperature) + i_t / temperature);
            }
        }
        Ok((c, c_t))
    }

    /// Fluid component fugacities `f_i = phi_i * P` (Pa) and `(T, P)` derivatives
    /// (`hydrate::fugacity`).
    ///
    /// Note: matches Fortran `hydrate::fugacity`, which returns `exp(lnphi + ln P)`
    /// (without multiplying by `x_i`; for pure water `x(water_idx) = 1` this is exact,
    /// while for multicomponent TPx inputs callers supply fluid fugacities as in Fortran).
    #[allow(clippy::type_complexity)]
    pub fn fluid_fugacity(
        &self,
        temperature: f64,
        pressure: f64,
        x: &[f64],
        phase: Phase,
        need_derivs: bool,
    ) -> Result<(Vec<f64>, Option<Vec<f64>>, Option<Vec<f64>>)> {
        let tf = self
            .fluid()
            .tp_fugacity(temperature, pressure, x, phase, need_derivs)?;
        let ln_p = pressure.ln();
        let fug: Vec<f64> = tf.ln_phi.iter().map(|&lp| (lp + ln_p).exp()).collect();
        if need_derivs {
            let dt = tf.dln_phi_dt.as_ref().unwrap();
            let dp = tf.dln_phi_dp.as_ref().unwrap();
            let fug_t = fug.iter().zip(dt).map(|(&f, &d)| f * d).collect();
            let fug_p = fug
                .iter()
                .zip(dp)
                .map(|(&f, &d)| f * (d + 1.0 / pressure))
                .collect();
            Ok((fug, Some(fug_t), Some(fug_p)))
        } else {
            Ok((fug, None, None))
        }
    }

    /// Poynting-corrected ice fugacity using Wagner (1994) sublimation pressure
    /// (`hydrate::poynting_water_ice`).
    pub fn poynting_water_ice(
        &self,
        temperature: f64,
        pressure: f64,
    ) -> Result<WaterFugacityResult> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        const A1: f64 = -13.9281690;
        const A2: f64 = 34.7078238;

        let t0 = T_TRIPLE;
        let p0 = self.p_triple;
        let t_s = temperature / t0;
        let p_sat = p0 * (A1 * (1.0 - t_s.powf(-1.5)) + A2 * (1.0 - t_s.powf(-1.25))).exp();
        let p_sat_t = p_sat * (1.5 * A1 * t_s.powf(-2.5) + 1.25 * A2 * t_s.powf(-2.25)) / t0;
        let vi_t = 2.2364e-9;
        let vi = 19.629e-6 + vi_t * (temperature - t0);

        let (coeff, c_t) = if temperature < 223.15 {
            (1.0, 0.0)
        } else {
            let mut x = vec![0.0; self.fluid().num_components()];
            x[self.water_idx] = 1.0;
            let (fug, fug_t, fug_p) =
                self.fluid_fugacity(temperature, p_sat, &x, Phase::Vapor, true)?;
            let fw = fug[self.water_idx];
            let coeff = fw / p_sat;
            let dfw_dt_total = fug_t.as_ref().unwrap()[self.water_idx]
                + fug_p.as_ref().unwrap()[self.water_idx] * p_sat_t;
            let c_t = dfw_dt_total / p_sat - p_sat_t * coeff / p_sat;
            (coeff, c_t)
        };

        let exp_arg = vi * (pressure - p_sat) / (R * temperature);
        let exp_pdiff = exp_arg.exp();
        let fug_w = coeff * p_sat * exp_pdiff;

        // Exact derivative of exp(vi(T) * (P - P_sat(T)) / (R * T))
        let d_arg_dt = (vi_t * (pressure - p_sat) - vi * p_sat_t) / (R * temperature)
            - vi * (pressure - p_sat) / (R * temperature * temperature);
        let exp_pdiff_t_exact = exp_pdiff * d_arg_dt;
        let fug_w_t_exact = c_t * p_sat * exp_pdiff
            + coeff * p_sat_t * exp_pdiff
            + coeff * p_sat * exp_pdiff_t_exact;

        // Upstream Fortran drops vi_T and P_sat_T inside exp_pdiff_T.
        let exp_pdiff_t_base =
            -exp_pdiff * (vi * (pressure - p_sat) / (R * temperature * temperature));
        let fug_w_t_base = c_t * p_sat * exp_pdiff
            + coeff * p_sat_t * exp_pdiff
            + coeff * p_sat * exp_pdiff_t_base;

        let exp_pdiff_p = exp_pdiff * (vi / (R * temperature));
        let fug_w_p = coeff * p_sat * exp_pdiff_p;

        Ok(WaterFugacityResult {
            fugacity: fug_w,
            df_dt: if self.use_baseline_poynting_dt {
                fug_w_t_base
            } else {
                fug_w_t_exact
            },
            df_dp: fug_w_p,
            baseline_df_dt: fug_w_t_base,
            phase: VlsPhase::Solid,
        })
    }

    /// Solid water (ice) fugacity (Pa) and `(T, P)` derivatives
    /// (`hydrate::solid_fugacity_water`).
    pub fn solid_fugacity_water(
        &self,
        temperature: f64,
        pressure: f64,
    ) -> Result<WaterFugacityResult> {
        if self.use_solid_ice_eos {
            let sf = self
                .solid_eos
                .solid_gibbs_fugacity(temperature, pressure, self.water_idx)?;
            let fug_w = sf.ln_fugacity.exp() * pressure;
            let fug_w_t = fug_w * sf.dln_fugacity_dt;
            let fug_w_p = fug_w * (sf.dln_fugacity_dp + 1.0 / pressure);
            Ok(WaterFugacityResult {
                fugacity: fug_w,
                df_dt: fug_w_t,
                df_dp: fug_w_p,
                baseline_df_dt: fug_w_t,
                phase: VlsPhase::Solid,
            })
        } else {
            self.poynting_water_ice(temperature, pressure)
        }
    }

    /// Pure water fugacity selecting the minimum-fugacity phase between liquid
    /// water and solid ice (`hydrate::fug_pure_water`).
    pub fn fug_pure_water(&self, temperature: f64, pressure: f64) -> Result<WaterFugacityResult> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let mut best: Option<WaterFugacityResult> = None;

        if temperature > T_TRIPLE - 10.0 {
            let mut x = vec![0.0; self.fluid().num_components()];
            x[self.water_idx] = 1.0;
            let (fug, fug_t, fug_p) =
                self.fluid_fugacity(temperature, pressure, &x, Phase::Liquid, true)?;
            let fw = fug[self.water_idx];
            let fwt = fug_t.as_ref().unwrap()[self.water_idx];
            let fwp = fug_p.as_ref().unwrap()[self.water_idx];
            best = Some(WaterFugacityResult {
                fugacity: fw,
                df_dt: fwt,
                df_dp: fwp,
                baseline_df_dt: fwt,
                phase: VlsPhase::Liquid,
            });
        }
        if temperature < T_TRIPLE + 10.0 {
            let solid = self.solid_fugacity_water(temperature, pressure)?;
            let take_solid = best.is_none_or(|b| solid.fugacity < b.fugacity);
            if take_solid {
                best = Some(solid);
            }
        }
        best.ok_or(Error::InvalidInput(
            "unable to evaluate pure water fugacity",
        ))
    }

    /// Melting temperature (K) of pure water at `pressure` (Pa)
    /// (`hydrate::pure_water_melting_temperature`).
    ///
    /// Solves `ln(f_w^L(T, P)) - ln(f_w^S(T, P)) = 0` on `[T_TRIPLE - 50, T_TRIPLE + 5]`,
    /// properly reporting convergence errors (fixing upstream Fortran's unassigned `ierr`).
    pub fn pure_water_melting_temperature(&self, pressure: f64) -> Result<f64> {
        positive(pressure, "pressure")?;
        let mut x = vec![0.0; self.fluid().num_components()];
        x[self.water_idx] = 1.0;
        pegasus_bracket(
            T_TRIPLE - 50.0,
            T_TRIPLE + 5.0,
            |t| {
                let (fug_l, _, _) = self.fluid_fugacity(t, pressure, &x, Phase::Liquid, false)?;
                let fug_s = self.solid_fugacity_water(t, pressure)?;
                Ok(fug_l[self.water_idx].ln() - fug_s.fugacity.ln())
            },
            1.0e-8,
            1000,
        )
    }

    /// Empty hydrate fugacity factor `exp(Delta mu_w^{beta-alpha} / RT)` and its
    /// `(T, P)` derivatives (Holder 1980, `hydrate::fugacity_empty_hydrate`).
    pub fn fugacity_empty_hydrate(
        &self,
        temperature: f64,
        pressure: f64,
    ) -> Result<(f64, f64, f64)> {
        positive(temperature, "temperature")?;
        let t0 = T_TRIPLE;
        let p0 = self.p_triple;
        let dmu0 = 1297.0;
        let (dh0, dv, c1, c2) = if temperature < t0 {
            (1389.0, 3.0e-6, 0.565, 0.002)
        } else {
            (-4620.5, 4.601e-6, -37.32, 0.179)
        };

        let t = temperature;
        let t_term = -dh0 / t + (c1 - c2 * t0) * t.ln() + 0.5 * c2 * t + c1 * t0 / t
            - 0.5 * c2 * (t0 * t0) / t;
        let t0_term = -dh0 / t0 + (c1 - c2 * t0) * t0.ln() + c1;
        let int_dh_rt2 = (t_term - t0_term) / R;
        let dh_rt2 = (dh0 / (t * t) + (c1 - c2 * t0) / t + 0.5 * c2 - c1 * t0 / (t * t)
            + 0.5 * c2 * (t0 * t0) / (t * t))
            / R;

        let dmu_over_rt = dmu0 / (R * t0) - int_dh_rt2 + (dv / (R * t)) * (pressure - p0);
        let fug_wb = dmu_over_rt.exp();
        let fug_wb_t = fug_wb * (-dh_rt2 - (dv / (R * t * t)) * (pressure - p0));
        let fug_wb_p = fug_wb * dv / (R * t);
        Ok((fug_wb, fug_wb_t, fug_wb_p))
    }

    /// Chemical potential difference between empty and filled hydrate `Delta mu_{wbh} / RT`
    /// with optional `(T, V, n)` derivatives (`hydrate::delta_mu_wbh_over_RT`).
    fn delta_mu_wbh_over_rt(
        &self,
        temperature: f64,
        fug: &[f64],
        fug_t: Option<&[f64]>,
        fug_v: Option<&[f64]>,
        fug_n: Option<&[f64]>,
    ) -> Result<(f64, f64, f64, Vec<f64>)> {
        let nc = self.fluid().num_components();
        let (c, c_t) = self.langmuir_constants_kihara(temperature)?;

        let mut denom = [1.0; N_CAVITIES];
        let mut denom_t = [0.0; N_CAVITIES];
        let mut denom_v = [0.0; N_CAVITIES];
        let mut denom_n = vec![0.0; N_CAVITIES * nc];
        let want_d = fug_t.is_some();

        for i in 0..N_CAVITIES {
            for j in 0..nc {
                denom[i] += c[j][i] * fug[j];
                if want_d {
                    let ft = fug_t.unwrap();
                    let fv = fug_v.unwrap();
                    let fn_mat = fug_n.unwrap();
                    denom_t[i] += c_t[j][i] * fug[j] + c[j][i] * ft[j];
                    denom_v[i] += c[j][i] * fv[j];
                    for k in 0..nc {
                        denom_n[i * nc + k] += c[j][i] * fn_mat[j * nc + k];
                    }
                }
            }
        }

        let mut sum_theta = [0.0; N_CAVITIES];
        let mut sum_theta_t = [0.0; N_CAVITIES];
        let mut sum_theta_v = [0.0; N_CAVITIES];
        let mut sum_theta_n = vec![0.0; N_CAVITIES * nc];

        for j in 0..nc {
            if j == self.water_idx {
                continue;
            }
            for i in 0..N_CAVITIES {
                let th = c[j][i] * fug[j] / denom[i];
                sum_theta[i] += th;
                if want_d {
                    let ft = fug_t.unwrap();
                    let fv = fug_v.unwrap();
                    let fn_mat = fug_n.unwrap();
                    let th_t = (c_t[j][i] * fug[j] + c[j][i] * ft[j]) / denom[i]
                        - th * denom_t[i] / denom[i];
                    let th_v = c[j][i] * fv[j] / denom[i] - th * denom_v[i] / denom[i];
                    sum_theta_t[i] += th_t;
                    sum_theta_v[i] += th_v;
                    for k in 0..nc {
                        let th_nk = c[j][i] * fn_mat[j * nc + k] / denom[i]
                            - th * denom_n[i * nc + k] / denom[i];
                        sum_theta_n[i * nc + k] += th_nk;
                    }
                }
            }
        }

        let mut dmu = 0.0;
        let mut dmu_t = 0.0;
        let mut dmu_v = 0.0;
        let mut dmu_n = vec![0.0; nc];
        for i in 0..N_CAVITIES {
            let one_minus = 1.0 - sum_theta[i];
            if one_minus <= 0.0 {
                return Err(Error::InvalidInput(
                    "cavity occupancy reached or exceeded 1",
                ));
            }
            dmu -= V_CAV[i] * one_minus.ln();
            if want_d {
                dmu_t += V_CAV[i] * sum_theta_t[i] / one_minus;
                dmu_v += V_CAV[i] * sum_theta_v[i] / one_minus;
                for k in 0..nc {
                    dmu_n[k] += V_CAV[i] * sum_theta_n[i * nc + k] / one_minus;
                }
            }
        }
        Ok((dmu, dmu_t, dmu_v, dmu_n))
    }

    /// Fugacity of water in sI hydrate (Pa) evaluated from fluid `(T, P, x, phase)`
    /// using physical component fugacities `f_i = x_i * phi_i * P`.
    ///
    /// Consistent with [`Self::fugacity_water_in_hydrate_tvn`] evaluated at the
    /// same equilibrium molar volume `v(T, P, x)`. For upstream Fortran's
    /// `hydrate::fugacity_water_in_hydrate_TPx` (which omits the `x_i` factor in
    /// `hydrate::fugacity`), see [`Self::baseline_fugacity_water_in_hydrate_tpx`].
    pub fn fugacity_water_in_hydrate_tpx(
        &self,
        temperature: f64,
        pressure: f64,
        x_fluid: &[f64],
        phase_fluid: Phase,
    ) -> Result<f64> {
        let (phi_p, _, _) =
            self.fluid_fugacity(temperature, pressure, x_fluid, phase_fluid, false)?;
        let fug: Vec<f64> = phi_p
            .iter()
            .zip(x_fluid)
            .map(|(&fp, &xi)| fp * xi)
            .collect();
        self.fugacity_water_in_hydrate_from_fugacities(temperature, pressure, &fug)
    }

    /// Upstream-compatible `hydrate::fugacity_water_in_hydrate_TPx` (Pa), which
    /// passes `phi_i * P` (without multiplying by `x_fluid[i]`) to the Langmuir
    /// cavity occupancy sum.
    pub fn baseline_fugacity_water_in_hydrate_tpx(
        &self,
        temperature: f64,
        pressure: f64,
        x_fluid: &[f64],
        phase_fluid: Phase,
    ) -> Result<f64> {
        let (fug, _, _) =
            self.fluid_fugacity(temperature, pressure, x_fluid, phase_fluid, false)?;
        self.fugacity_water_in_hydrate_from_fugacities(temperature, pressure, &fug)
    }

    /// Fugacity of water in sI hydrate (Pa) given component fugacities `fug` (Pa)
    /// (`hydrate::fugacity_water_in_hydrate`).
    pub fn fugacity_water_in_hydrate_from_fugacities(
        &self,
        temperature: f64,
        pressure: f64,
        fug: &[f64],
    ) -> Result<f64> {
        if fug.len() != self.fluid().num_components() {
            return Err(Error::InvalidInput("fugacity vector length mismatch"));
        }
        let water = self.fug_pure_water(temperature, pressure)?;
        let (fug_wb, _, _) = self.fugacity_empty_hydrate(temperature, pressure)?;
        let (dmu, _, _, _) = self.delta_mu_wbh_over_rt(temperature, fug, None, None, None)?;
        Ok(water.fugacity * fug_wb * (-dmu).exp())
    }

    /// Fugacity of water in sI hydrate (Pa) and analytical `(T, V, n)` derivatives
    /// (`hydrate::fugacity_water_in_hydrate_TVn`).
    pub fn fugacity_water_in_hydrate_tvn(
        &self,
        temperature: f64,
        volume: f64,
        n_fluid: &[f64],
    ) -> Result<HydrateFugacityTvn> {
        positive(temperature, "temperature")?;
        positive(volume, "volume")?;
        let nc = self.fluid().num_components();
        if n_fluid.len() != nc {
            return Err(Error::InvalidInput("mole vector length mismatch"));
        }

        let tvn = self
            .fluid()
            .tvn_thermo(temperature, volume, n_fluid, true)?;
        let p = tvn.pressure;
        if p < 0.0 {
            return Ok(HydrateFugacityTvn {
                fugacity: 1000.0,
                df_dt: 0.0,
                df_dv: 0.0,
                df_dn: vec![0.0; nc],
            });
        }

        // Differentiate f_i = n_i * a_i directly using the unfloored prefactor
        // a_i = (R * T / V) * exp(F_n[i]) and raw F_nn before any log floor so
        // the limiting guest mole derivative df_i / dn_i = a_i is exact at n_i = 0.
        let fug: Vec<f64> = n_fluid
            .iter()
            .zip(&tvn.fugacity_prefactor)
            .map(|(&ni, &ai)| ni * ai)
            .collect();
        let fug_t: Vec<f64> = fug
            .iter()
            .zip(&tvn.dln_fugacity_dt)
            .map(|(&f, &d)| f * d)
            .collect();
        let fug_v: Vec<f64> = fug
            .iter()
            .zip(&tvn.dln_fugacity_dv)
            .map(|(&f, &d)| f * d)
            .collect();
        let mut fug_n = vec![0.0; nc * nc];
        for i in 0..nc {
            for j in 0..nc {
                let mut df_ij = fug[i] * tvn.f_nn[i * nc + j];
                if i == j {
                    df_ij += tvn.fugacity_prefactor[i];
                }
                fug_n[i * nc + j] = df_ij;
            }
        }

        let water = self.fug_pure_water(temperature, p)?;
        let fug_w = water.fugacity;
        let fug_w_t = water.df_dt + water.df_dp * tvn.dp_dt;
        let fug_w_v = water.df_dp * tvn.dp_dv;
        let fug_w_n: Vec<f64> = tvn.dp_dn.iter().map(|&pn| water.df_dp * pn).collect();

        let (fug_wb, fug_wb_t_p, fug_wb_p) = self.fugacity_empty_hydrate(temperature, p)?;
        let fug_wb_t = fug_wb_t_p + fug_wb_p * tvn.dp_dt;
        let fug_wb_v = fug_wb_p * tvn.dp_dv;
        let fug_wb_n: Vec<f64> = tvn.dp_dn.iter().map(|&pn| fug_wb_p * pn).collect();

        let (dmu, dmu_t, dmu_v, dmu_n) =
            self.delta_mu_wbh_over_rt(temperature, &fug, Some(&fug_t), Some(&fug_v), Some(&fug_n))?;
        let exp_dmu = (-dmu).exp();
        let exp_dmu_t = -exp_dmu * dmu_t;
        let exp_dmu_v = -exp_dmu * dmu_v;
        let exp_dmu_n: Vec<f64> = dmu_n.iter().map(|&dn| -exp_dmu * dn).collect();

        let fug_wh = fug_w * fug_wb * exp_dmu;
        let df_dt =
            fug_w_t * fug_wb * exp_dmu + fug_w * fug_wb_t * exp_dmu + fug_w * fug_wb * exp_dmu_t;
        let df_dv =
            fug_w_v * fug_wb * exp_dmu + fug_w * fug_wb_v * exp_dmu + fug_w * fug_wb * exp_dmu_v;
        let mut df_dn = Vec::with_capacity(nc);
        for k in 0..nc {
            df_dn.push(
                fug_w_n[k] * fug_wb * exp_dmu
                    + fug_w * fug_wb_n[k] * exp_dmu
                    + fug_w * fug_wb * exp_dmu_n[k],
            );
        }

        Ok(HydrateFugacityTvn {
            fugacity: fug_wh,
            df_dt,
            df_dv,
            df_dn,
        })
    }
}
