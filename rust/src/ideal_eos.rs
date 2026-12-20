//! Ideal-gas mixture equation of state (`IDEAL`) and shared TVN ideal Helmholtz kernels.
//!
//! Ported from `src/ideal.f90` (`ideal_eos`, `Fideal_mix_SI`, `Sideal_Pn`,
//! `Sideal_Vn`, `Hideal_mix`, `TP_Sideal_mix`) and `src/eoslibinit.f90` (`init_ideal_eos`).
//! Copyright thermotools and Contributors. Apache-2.0.

use std::borrow::Cow;

use crate::component::{component, ideal_component};
use crate::eosdata::PropertyContribution;
use crate::error::positive;
use crate::helmholtz::HelmholtzDerivatives;
use crate::{Component, Error, IdealGas, IdealProperties, Phase, R, Result};

/// Log cut-off value matching `ideal.f90::logCutOff`.
pub const LOG_CUTOFF: f64 = 1.0e-100;

/// Ideal-gas TVN entropy/volume contribution matching `ideal::Sideal_Vn`.
#[derive(Debug, Clone)]
pub(crate) struct SidealVn {
    pub s: f64,
    pub ds_dt: f64,
    pub ds_dv: f64,
    pub ds_dn: Vec<f64>,
    pub d2s_dndt: f64,
    pub d2s_dndv: f64,
    pub d2s_dn2: Vec<f64>,
    pub d2s_dv2: f64,
    pub d2s_dt2: f64,
}

/// Evaluate `ideal::Sideal_Vn` for mole numbers `n` (mol), temperature `t` (K),
/// and total volume `v` (m^3) using gas constant `rgas`.
pub(crate) fn sideal_vn(t: f64, v: f64, n: &[f64], rgas: f64) -> Result<SidealVn> {
    positive(t, "temperature")?;
    positive(v, "volume")?;
    if n.is_empty() || n.iter().any(|&ni| !ni.is_finite() || ni < 0.0) {
        return Err(Error::InvalidInput(
            "non-empty finite non-negative mole numbers required",
        ));
    }
    let nc = n.len();
    let sumn: f64 = n.iter().sum();
    positive(sumn, "total moles")?;
    let sv = (v / (rgas * t)).ln();
    let mut sn = 0.0;
    let mut ds_dn = Vec::with_capacity(nc);
    let mut d2s_dn2 = Vec::with_capacity(nc);
    for &ni in n {
        let log_ni = if ni.abs() < LOG_CUTOFF {
            LOG_CUTOFF.ln()
        } else {
            ni.ln()
        };
        sn -= ni * log_ni;
        ds_dn.push(rgas * (sv - 1.0 - log_ni));
        d2s_dn2.push(if ni > 0.0 { -rgas / ni } else { 0.0 });
    }
    Ok(SidealVn {
        s: rgas * (sumn * sv + sn),
        ds_dt: -sumn * rgas / t,
        ds_dv: sumn * rgas / v,
        ds_dn,
        d2s_dndt: -rgas / t,
        d2s_dndv: rgas / v,
        d2s_dn2,
        d2s_dv2: -sumn * rgas / (v * v),
        d2s_dt2: sumn * rgas / (t * t),
    })
}

/// Evaluate 10-block reduced ideal Helmholtz energy `F^id = A^id / (R T)` `[mol]`
/// matching `ideal::Fideal_mix_SI`.
///
/// When `baseline_cp` is `false` (physical mode), `IdealProperties::enthalpy_dt`
/// is used for `F_TT` so `dH/dT` matches actual enthalpy differentiation (including
/// type-10 H2). When `baseline_cp` is `true`, `IdealProperties::cp` is used.
pub(crate) fn ideal_helmholtz_tvn(
    ideals: &[IdealGas],
    t: f64,
    v: f64,
    n: &[f64],
    baseline_cp: bool,
) -> Result<HelmholtzDerivatives> {
    positive(t, "temperature")?;
    positive(v, "volume")?;
    let nc = ideals.len();
    if n.len() != nc || nc == 0 || n.iter().any(|&ni| !ni.is_finite() || ni < 0.0) {
        return Err(Error::InvalidInput(
            "finite non-negative mole numbers matching the model required",
        ));
    }
    let sumn: f64 = n.iter().sum();
    positive(sumn, "total moles")?;

    let vn = sideal_vn(t, v, n, R)?;
    let mut h_mix = 0.0;
    let mut h_t = 0.0;
    let mut h_n = Vec::with_capacity(nc);
    let mut s_total = vn.s;
    let mut s_n = vn.ds_dn;
    for (i, ideal) in ideals.iter().enumerate() {
        // Evaluating at P = 1 Pa gives ln(P) = 0, so entropy equals Sideal_T(i, T).
        let props: IdealProperties = ideal.properties(t, 1.0)?;
        let cp_i = if baseline_cp {
            props.cp
        } else {
            props.enthalpy_dt
        };
        h_mix += n[i] * props.enthalpy;
        h_t += n[i] * cp_i;
        h_n.push(props.enthalpy);
        s_total += n[i] * props.entropy;
        s_n[i] += props.entropy;
    }

    let inv_rt = 1.0 / (R * t);
    let inv_rt2 = inv_rt / t;
    let inv_r = 1.0 / R;

    let f = h_mix * inv_rt - s_total * inv_r - sumn;
    let f_t = -h_mix * inv_rt2 - vn.ds_dt * inv_r;
    let f_tt = (2.0 * h_mix / t - h_t) * inv_rt2 - vn.d2s_dt2 * inv_r;
    let f_v = -vn.ds_dv * inv_r;
    let f_vv = -vn.d2s_dv2 * inv_r;
    let f_tv = 0.0;
    let mut f_n = Vec::with_capacity(nc);
    let mut f_tn = Vec::with_capacity(nc);
    let f_vn = vec![-vn.d2s_dndv * inv_r; nc];
    let mut f_nn = vec![0.0; nc * nc];
    for i in 0..nc {
        f_n.push(h_n[i] * inv_rt - s_n[i] * inv_r - 1.0);
        f_tn.push(-h_n[i] * inv_rt2 - vn.d2s_dndt * inv_r);
        f_nn[i * nc + i] = -vn.d2s_dn2[i] * inv_r;
    }

    let out = HelmholtzDerivatives {
        f,
        f_t,
        f_v,
        f_n,
        f_tt,
        f_tv,
        f_tn,
        f_vv,
        f_vn,
        f_nn,
    };
    if !out.all_finite() {
        return Err(Error::InvalidInput(
            "non-finite ideal Helmholtz derivatives",
        ));
    }
    Ok(out)
}

/// Evaluate `ideal::Hideal_mix` returning `(H, dH/dT, dH/dP=0, dH/dn)`.
pub(crate) fn ideal_enthalpy_mix(
    ideals: &[IdealGas],
    t: f64,
    n: &[f64],
    baseline_cp: bool,
) -> Result<(f64, f64, f64, Vec<f64>)> {
    positive(t, "temperature")?;
    let nc = ideals.len();
    if n.len() != nc || nc == 0 || n.iter().any(|&ni| !ni.is_finite() || ni < 0.0) {
        return Err(Error::InvalidInput(
            "finite non-negative mole numbers matching the model required",
        ));
    }
    let mut h = 0.0;
    let mut dh_dt = 0.0;
    let mut dh_dn = Vec::with_capacity(nc);
    for (i, ideal) in ideals.iter().enumerate() {
        let props = ideal.properties(t, 1.0)?;
        let cp_i = if baseline_cp {
            props.cp
        } else {
            props.enthalpy_dt
        };
        h += n[i] * props.enthalpy;
        dh_dt += n[i] * cp_i;
        dh_dn.push(props.enthalpy);
    }
    Ok((h, dh_dt, 0.0, dh_dn))
}

/// Evaluate `ideal::TP_Sideal_mix` returning `(S, dS/dT, dS/dP, dS/dn)`.
pub(crate) fn ideal_entropy_tp_mix(
    ideals: &[IdealGas],
    t: f64,
    p: f64,
    n: &[f64],
    baseline_cp: bool,
) -> Result<(f64, f64, f64, Vec<f64>)> {
    positive(t, "temperature")?;
    positive(p, "pressure")?;
    let nc = ideals.len();
    if n.len() != nc || nc == 0 || n.iter().any(|&ni| !ni.is_finite() || ni < 0.0) {
        return Err(Error::InvalidInput(
            "finite non-negative mole numbers matching the model required",
        ));
    }
    let sumn: f64 = n.iter().sum();
    positive(sumn, "total moles")?;
    let log_p = p.ln();
    let mut s = -sumn * R * log_p;
    let mut cp_mix = 0.0;
    let mut ds_dn = Vec::with_capacity(nc);
    for (i, ideal) in ideals.iter().enumerate() {
        let zi = n[i] / sumn;
        let log_zi = if zi.abs() < LOG_CUTOFF {
            LOG_CUTOFF.ln()
        } else {
            zi.ln()
        };
        let props = ideal.properties(t, 1.0)?;
        let cp_i = if baseline_cp {
            props.cp
        } else {
            props.enthalpy_dt
        };
        s += n[i] * (props.entropy - R * log_zi);
        cp_mix += n[i] * cp_i;
        ds_dn.push(props.entropy - R * (log_zi + log_p));
    }
    let ds_dt = cp_mix / t;
    let ds_dp = -sumn * R / p;
    Ok((s, ds_dt, ds_dp, ds_dn))
}

/// Complete TP state returned by [`IdealEos::state_tp`].
#[derive(Debug, Clone)]
pub struct IdealTpState {
    pub temperature: f64,
    pub pressure: f64,
    pub z: f64,
    pub volume: f64,
    pub dv_dt: f64,
    pub dv_dp: f64,
    pub dv_dn: Vec<f64>,
    pub enthalpy: f64,
    pub dh_dt: f64,
    pub dh_dp: f64,
    pub dh_dn: Vec<f64>,
    pub entropy: f64,
    pub ds_dt: f64,
    pub ds_dp: f64,
    pub ds_dn: Vec<f64>,
    pub gibbs: f64,
    pub dg_dt: f64,
    pub dg_dp: f64,
    pub dg_dn: Vec<f64>,
    pub cp: f64,
    pub cv: f64,
    pub speed_of_sound: f64,
}

/// Ideal-gas mixture equation of state (`IDEAL`, `eos_ideal = 10`).
///
/// Residual Helmholtz energy and all residual derivatives are identically zero;
/// compressibility factor is `Z = 1`, fugacity coefficients are `phi_i = 1`
/// (`ln phi_i = 0`), and all caloric and acoustic quantities follow the exact
/// ideal-gas limit with ThermoPack's component Cp correlations and reference states.
#[derive(Debug, Clone)]
pub struct IdealEos {
    components: Vec<Component>,
    ideals: Vec<IdealGas>,
}

impl IdealEos {
    /// Construct an ideal-gas EOS for the named components using default database records.
    pub fn new(names: &[&str]) -> Result<Self> {
        if names.is_empty() {
            return Err(Error::InvalidInput("at least one component required"));
        }
        let mut components = Vec::with_capacity(names.len());
        let mut ideals = Vec::with_capacity(names.len());
        for &name in names {
            let comp = ideal_component(component(name)?);
            ideals.push(IdealGas::new(&comp)?);
            components.push(comp);
        }
        Ok(Self { components, ideals })
    }

    /// Construct an ideal-gas EOS with an explicit parameter reference label.
    ///
    /// Preserves the fork's `init_ideal_eos` / `init_component_data_from_db` behavior:
    /// known component identifiers load their compiled Cp correlations and reference
    /// energies.
    pub fn with_reference(names: &[&str], _parameter_reference: &str) -> Result<Self> {
        Self::new(names)
    }

    /// Construct from explicit `Component` records.
    pub fn from_components(components: Vec<Component>) -> Result<Self> {
        if components.is_empty() {
            return Err(Error::InvalidInput("at least one component required"));
        }
        let mut ideals = Vec::with_capacity(components.len());
        for comp in &components {
            ideals.push(IdealGas::new(comp)?);
        }
        Ok(Self { components, ideals })
    }

    /// Component metadata slice.
    #[inline]
    pub fn components(&self) -> &[Component] {
        &self.components
    }

    /// Number of components.
    #[inline]
    pub fn num_components(&self) -> usize {
        self.components.len()
    }

    /// Ideal-gas correlation and reference state for component `index`.
    pub fn ideal_gas(&self, index: usize) -> Result<&IdealGas> {
        self.ideals
            .get(index)
            .ok_or(Error::InvalidInput("component index out of bounds"))
    }

    /// Mutable ideal-gas correlation and reference state for component `index`.
    pub fn ideal_gas_mut(&mut self, index: usize) -> Result<&mut IdealGas> {
        self.ideals
            .get_mut(index)
            .ok_or(Error::InvalidInput("component index out of bounds"))
    }

    /// Residual reduced Helmholtz energy `F^res = 0` and all zero derivatives.
    pub fn residual_helmholtz_tv(&self, t: f64, v: f64, n: &[f64]) -> Result<HelmholtzDerivatives> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let nc = self.components.len();
        if n.len() != nc || n.iter().any(|&ni| !ni.is_finite() || ni < 0.0) {
            return Err(Error::InvalidInput(
                "finite non-negative mole numbers matching the model required",
            ));
        }
        positive(n.iter().sum(), "total moles")?;
        Ok(HelmholtzDerivatives::zeros(nc))
    }

    /// Ideal reduced Helmholtz energy `F^id = A^id / (R T)` and all 10 derivative blocks.
    pub fn ideal_helmholtz_tv(&self, t: f64, v: f64, n: &[f64]) -> Result<HelmholtzDerivatives> {
        ideal_helmholtz_tvn(&self.ideals, t, v, n, false)
    }

    /// Ideal pressure `P = (sum n) R T / V` and derivatives for `contribution`.
    pub fn pressure_tv(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<(f64, f64, f64, f64, Vec<f64>)> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let nc = self.components.len();
        if n.len() != nc || n.iter().any(|&ni| !ni.is_finite() || ni < 0.0) {
            return Err(Error::InvalidInput(
                "finite non-negative mole numbers matching the model required",
            ));
        }
        let sumn: f64 = n.iter().sum();
        positive(sumn, "total moles")?;
        if !contribution.includes_ideal() {
            return Ok((0.0, 0.0, 0.0, 0.0, vec![0.0; nc]));
        }
        let p = sumn * R * t / v;
        let dp_dt = sumn * R / v;
        let dp_dv = -p / v;
        let d2p_dv2 = 2.0 * p / (v * v);
        let dp_dn = vec![R * t / v; nc];
        Ok((p, dp_dt, dp_dv, d2p_dv2, dp_dn))
    }

    /// Ideal molar volume `v = R T / P` [m^3/mol] (independent of phase).
    pub fn specific_volume(&self, t: f64, p: f64, z: &[f64], _phase: Phase) -> Result<f64> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let _x = normalize_composition(z, self.components.len())?;
        Ok(R * t / p)
    }

    /// Molar mass [g/mol] for composition `z`.
    pub fn mole_weight(&self, z: &[f64]) -> Result<f64> {
        let x = normalize_composition(z, self.components.len())?;
        Ok(x.iter()
            .zip(&self.components)
            .map(|(xi, c)| xi * c.molar_mass)
            .sum())
    }

    /// Ideal-gas heat capacities `(Cp, Cv)` [J/(mol K)] at `(T, z)`.
    pub fn heat_capacities(&self, t: f64, z: &[f64]) -> Result<(f64, f64)> {
        let x = normalize_composition(z, self.components.len())?;
        let (_, cp, _, _) = ideal_enthalpy_mix(&self.ideals, t, &x, false)?;
        let cv = cp - R;
        Ok((cp, cv))
    }

    /// Exact ideal-gas speed of sound `sqrt(gamma * R * T / M)` [m/s].
    pub fn speed_of_sound(&self, t: f64, z: &[f64]) -> Result<f64> {
        let x = normalize_composition(z, self.components.len())?;
        let (cp, cv) = self.heat_capacities(t, &x)?;
        if !cp.is_finite() || !cv.is_finite() || cp <= 0.0 || cv <= 0.0 {
            return Err(Error::InvalidInput(
                "positive ideal-gas heat capacities required for speed of sound",
            ));
        }
        let mw_g = self.mole_weight(&x)?;
        positive(mw_g, "molar mass")?;
        Ok((1000.0 * (cp / cv) * R * t / mw_g).sqrt())
    }

    /// Full TP ideal-gas state with analytical `(T, P, n)` derivatives.
    pub fn state_tp(&self, t: f64, p: f64, z: &[f64]) -> Result<IdealTpState> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let x = normalize_composition(z, self.components.len())?;
        let v = R * t / p;
        let dv_dt = R / p;
        let dv_dp = -v / p;
        let dv_dn = vec![v; self.components.len()];

        let (enthalpy, dh_dt, dh_dp, dh_dn) = ideal_enthalpy_mix(&self.ideals, t, &x, false)?;
        let (entropy, ds_dt, ds_dp, ds_dn) = ideal_entropy_tp_mix(&self.ideals, t, p, &x, false)?;
        let gibbs = enthalpy - t * entropy;
        let dg_dt = -entropy;
        let dg_dp = v;
        let dg_dn: Vec<f64> = dh_dn
            .iter()
            .zip(&ds_dn)
            .map(|(hi, si)| hi - t * si)
            .collect();
        let cp = dh_dt;
        let cv = cp - R;
        let speed_of_sound = self.speed_of_sound(t, &x)?;

        Ok(IdealTpState {
            temperature: t,
            pressure: p,
            z: 1.0,
            volume: v,
            dv_dt,
            dv_dp,
            dv_dn,
            enthalpy,
            dh_dt,
            dh_dp,
            dh_dn,
            entropy,
            ds_dt,
            ds_dp,
            ds_dn,
            gibbs,
            dg_dt,
            dg_dp,
            dg_dn,
            cp,
            cv,
            speed_of_sound,
        })
    }
}

pub(crate) fn normalize_composition(z: &[f64], expected_nc: usize) -> Result<Cow<'_, [f64]>> {
    if z.len() != expected_nc || z.iter().any(|&zi| !zi.is_finite() || zi < 0.0) {
        return Err(Error::InvalidInput(
            "finite non-negative composition matching the model required",
        ));
    }
    let sum: f64 = z.iter().sum();
    positive(sum, "composition sum")?;
    if sum == 1.0 {
        Ok(Cow::Borrowed(z))
    } else {
        Ok(Cow::Owned(z.iter().map(|&zi| zi / sum).collect()))
    }
}
