//! Thermodynamic consistency diagnostics matching `src/consistency.f90`.
//!
//! Verifies Gibbs, pressure, temperature, Gibbs-Duhem, symmetry, and central
//! finite-difference derivative identities generically over [`ThermoModel`].
//! Copyright thermotools and Contributors. Apache-2.0.

use crate::error::positive;
use crate::thermo_model::ThermoModel;
use crate::{Error, Phase, Result};

const STEP_DN: f64 = 1.0e-5;
const STEP_DP: f64 = 1.0e-5;
const STEP_DT: f64 = 1.0e-5;

/// Output residuals of [`ThermoModel::consistency`] matching `consistency.f90`.
#[derive(Debug, Clone, PartialEq)]
pub struct ConsistencyReport {
    /// Gibbs identity residual: `sum(n * ln_phi) - sum(n) * G_res / (R T)`.
    pub gibbs_identity: f64,
    /// Pressure identity residual: `sum(n * dlnphi/dP) - (Z - 1) * sum(n) / P`.
    pub pressure_identity: f64,
    /// Temperature identity residual: `sum(n * dlnphi/dT) + sum(n) * H_res / (R T^2)`.
    pub temperature_identity: f64,
    /// Gibbs-Duhem residuals: `gd[i] = sum_j n_j * dlnphi_j / dn_i`.
    pub gibbs_duhem: Vec<f64>,
    /// Central-difference vs analytic `ln_phi` residual (`lnfug_num - lnfug`).
    pub numerical_fugacity: Vec<f64>,
    /// Upper-triangle symmetry residuals `dlnphi_i/dn_j - dlnphi_j/dn_i` (`i < j`).
    pub composition_symmetry: Vec<f64>,
    /// Scaled pressure-derivative FD residuals `(dlnphi/dP - fd) * P`.
    pub numerical_dp: Vec<f64>,
    /// Scaled temperature-derivative FD residuals `(dlnphi/dT - fd) * T`.
    pub numerical_dt: Vec<f64>,
    /// Composition-derivative FD residuals (row-major `nc * nc`):
    /// `sum(n) * (lnfug(n+dn_i) - lnfug(n-dn_i))/(2 n_i dn) - lnfugx(i, :)`.
    pub numerical_dn: Vec<f64>,
}

impl ConsistencyReport {
    /// Maximum absolute value across exact algebraic identities (`gi`, `phiP`, `phiT`, `gd`, `phisym`).
    pub fn max_identity_residual(&self) -> f64 {
        let mut max_v = self
            .gibbs_identity
            .abs()
            .max(self.pressure_identity.abs())
            .max(self.temperature_identity.abs());
        for &v in self.gibbs_duhem.iter().chain(&self.composition_symmetry) {
            max_v = max_v.max(v.abs());
        }
        max_v
    }

    /// Maximum absolute value across numerical finite-difference residuals (`phi`, `phinumP`, `phinumT`, `phinumX`).
    pub fn max_numerical_residual(&self) -> f64 {
        let mut max_v = 0.0_f64;
        for &v in self
            .numerical_fugacity
            .iter()
            .chain(&self.numerical_dp)
            .chain(&self.numerical_dt)
            .chain(&self.numerical_dn)
        {
            max_v = max_v.max(v.abs());
        }
        max_v
    }

    /// Whether all algebraic identities and finite-difference checks fall within the given tolerances.
    pub fn is_consistent(&self, identity_tol: f64, fd_tol: f64) -> bool {
        self.max_identity_residual().is_finite()
            && self.max_numerical_residual().is_finite()
            && self.max_identity_residual() <= identity_tol
            && self.max_numerical_residual() <= fd_tol
    }
}

impl ThermoModel {
    /// Run the complete ThermoPack thermodynamic consistency suite (`consistency.f90`).
    ///
    /// Requires strictly positive component mole numbers `n[i] > 0` because
    /// `consistency.f90` perturbs each species multiplicatively by `n[i] * 1e-5`.
    pub fn consistency(
        &self,
        t: f64,
        p: f64,
        n: &[f64],
        phase: Phase,
    ) -> Result<ConsistencyReport> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let nc = self.num_components();
        if n.len() != nc || n.iter().any(|&ni| !ni.is_finite() || ni <= 0.0) {
            return Err(Error::InvalidInput(
                "strictly positive finite mole numbers matching the model required for consistency",
            ));
        }
        let sumn: f64 = n.iter().sum();
        let rgas = self.gas_constant();

        let fug = self.thermo(t, p, n, phase)?;
        let z = self.zfac(t, p, n, phase)?.value;
        let hr = self.enthalpy(t, p, n, phase, true)?.value;
        let gr = self.residual_gibbs(t, p, n, phase)?.value;

        let gibbs_identity =
            n.iter().zip(&fug.ln_phi).map(|(ni, f)| ni * f).sum::<f64>() - sumn * gr / (rgas * t);

        let pressure_identity = n
            .iter()
            .zip(&fug.dlnphi_dp)
            .map(|(ni, fp)| ni * fp)
            .sum::<f64>()
            - (z - 1.0) * sumn / p;

        let temperature_identity = n
            .iter()
            .zip(&fug.dlnphi_dt)
            .map(|(ni, ft)| ni * ft)
            .sum::<f64>()
            + sumn * hr / (rgas * t * t);

        let mut gibbs_duhem = Vec::with_capacity(nc);
        for i in 0..nc {
            let sum_gd: f64 = (0..nc).map(|j| n[j] * fug.dlnphi_dn[j * nc + i]).sum();
            gibbs_duhem.push(sum_gd);
        }

        let mut numerical_fugacity = vec![0.0; nc];
        let mut numerical_dn = vec![0.0; nc * nc];
        let mut nl = n.to_vec();
        for i in 0..nc {
            let delta = n[i] * STEP_DN;
            nl[i] = n[i] + delta;
            let plus = self.thermo(t, p, &nl, phase)?.ln_phi;
            let gr_plus: f64 = nl.iter().zip(&plus).map(|(a, b)| a * b).sum();

            nl[i] = n[i] - delta;
            let minus = self.thermo(t, p, &nl, phase)?.ln_phi;
            let gr_minus: f64 = nl.iter().zip(&minus).map(|(a, b)| a * b).sum();
            nl[i] = n[i];

            let lnfug_num_i = (gr_plus - gr_minus) / (2.0 * delta);
            numerical_fugacity[i] = lnfug_num_i - fug.ln_phi[i];
            for j in 0..nc {
                let fd_ij = sumn * (plus[j] - minus[j]) / (2.0 * delta);
                numerical_dn[i * nc + j] = fd_ij - fug.dlnphi_dn[i * nc + j];
            }
        }

        let mut composition_symmetry = Vec::with_capacity((nc * nc.saturating_sub(1)) / 2);
        for i in 0..nc {
            for j in (i + 1)..nc {
                composition_symmetry.push(fug.dlnphi_dn[i * nc + j] - fug.dlnphi_dn[j * nc + i]);
            }
        }

        let dp_step = p * STEP_DP;
        let plus_p = self.thermo(t, p + dp_step, n, phase)?.ln_phi;
        let minus_p = self.thermo(t, p - dp_step, n, phase)?.ln_phi;
        let numerical_dp: Vec<f64> = (0..nc)
            .map(|i| {
                let fd = (plus_p[i] - minus_p[i]) / (2.0 * dp_step);
                (fug.dlnphi_dp[i] - fd) * p
            })
            .collect();

        let dt_step = t * STEP_DT;
        let plus_t = self.thermo(t + dt_step, p, n, phase)?.ln_phi;
        let minus_t = self.thermo(t - dt_step, p, n, phase)?.ln_phi;
        let numerical_dt: Vec<f64> = (0..nc)
            .map(|i| {
                let fd = (plus_t[i] - minus_t[i]) / (2.0 * dt_step);
                (fug.dlnphi_dt[i] - fd) * t
            })
            .collect();

        Ok(ConsistencyReport {
            gibbs_identity,
            pressure_identity,
            temperature_identity,
            gibbs_duhem,
            numerical_fugacity,
            composition_symmetry,
            numerical_dp,
            numerical_dt,
            numerical_dn,
        })
    }
}
