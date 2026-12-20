//! Thermodynamic utility helpers matching `src/thermo_utils.f90`.
//!
//! Copyright thermotools and Contributors. Apache-2.0.

use crate::eosdata::{LiquidType, PhaseDiscriminationMethod, PhaseFlag, PropertyContribution};
use crate::error::positive;
use crate::thermo_model::ThermoModel;
use crate::{Error, Phase, Result};

/// Wilson K-values and analytical temperature/pressure derivatives (`thermo_utils::wilsonK`).
#[derive(Debug, Clone, PartialEq)]
pub struct WilsonK {
    /// K-values `K_i = (Pc_i / P) * exp(5.373 * (1 + omega_i) * (1 - Tc_i / T) + offset_i)`.
    pub k: Vec<f64>,
    /// `dK_i / dT` [1/K].
    pub dk_dt: Vec<f64>,
    /// `dK_i / dP` [1/Pa].
    pub dk_dp: Vec<f64>,
}

/// Phase-vector decomposition returned by [`phase_to_phase_vec`].
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseDecomposition {
    /// Number of active phases (`1` or `2`).
    pub num_phases: usize,
    /// Per-phase identifiers.
    pub phases: Vec<PhaseFlag>,
    /// Per-phase molar fractions.
    pub betas: Vec<f64>,
    /// Per-phase compositions (present when both `x` and `y` are supplied for two-phase states).
    pub compositions: Vec<Vec<f64>>,
}

impl ThermoModel {
    /// Estimate single phase (`Liquid` or `Vapor`) at `(T, P, z)` (`thermo_utils::guessPhase`).
    pub fn guess_phase(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        t_comp: Option<f64>,
        p_comp: Option<f64>,
        vb_ratio: Option<f64>,
    ) -> Result<Phase> {
        let fug = self.thermo(t, p, z, Phase::MinimumGibbs)?;
        if fug.phase_found == PhaseFlag::Liquid {
            return Ok(Phase::Liquid);
        }
        if fug.phase_found == PhaseFlag::Vapor {
            return Ok(Phase::Vapor);
        }

        let rgas = self.gas_constant();
        let method = self.liq_vap_discr_method();
        let (zpc, vpc) = if method != PhaseDiscriminationMethod::VolumeCovolumeRatio {
            if let (Some(tc), Some(pc)) = (t_comp, p_comp) {
                let zc = self.zfac(tc, pc, z, Phase::Vapor)?.value;
                (zc, zc * rgas * tc / pc)
            } else {
                let pseudo = self.pseudo_safe(z)?;
                (pseudo.compressibility, pseudo.volume)
            }
        } else {
            (0.0, 0.0)
        };

        match method {
            PhaseDiscriminationMethod::PseudoCritZfac => {
                let zf = self.zfac(t, p, z, Phase::Vapor)?.value;
                Ok(if zf > zpc {
                    Phase::Vapor
                } else {
                    Phase::Liquid
                })
            }
            PhaseDiscriminationMethod::PseudoCritMolarVolume => {
                let v = self.volume_tp_value(t, p, z, Phase::Vapor)?;
                Ok(if v > vpc { Phase::Vapor } else { Phase::Liquid })
            }
            PhaseDiscriminationMethod::VolumeCovolumeRatio => {
                let v = self.volume_tp_value(t, p, z, Phase::Liquid)?;
                let vbr = vb_ratio.unwrap_or(1.75);
                let b = self.linear_covolume_mix(z)?;
                Ok(if v / b < vbr {
                    Phase::Liquid
                } else {
                    Phase::Vapor
                })
            }
        }
    }

    /// Estimate single phase (`Liquid` or `Vapor`) at `(T, v [m^3/mol], z)`
    /// (`thermo_utils::guessPhaseTV`).
    pub fn guess_phase_tv(
        &self,
        t: f64,
        v: f64,
        z: &[f64],
        t_comp: Option<f64>,
        v_comp: Option<f64>,
        vb_ratio: Option<f64>,
    ) -> Result<Phase> {
        positive(t, "temperature")?;
        positive(v, "molar volume")?;
        let rgas = self.gas_constant();
        let method = self.liq_vap_discr_method();

        let (zpc, vpc) = if method != PhaseDiscriminationMethod::VolumeCovolumeRatio {
            if let (Some(tc), Some(vc)) = (t_comp, v_comp) {
                let p = self
                    .pressure_tv(tc, vc, z, PropertyContribution::Overall)?
                    .pressure;
                (vc * p / (rgas * tc), vc)
            } else {
                let pseudo = self.pseudo_safe(z)?;
                (pseudo.compressibility, pseudo.volume)
            }
        } else {
            (0.0, 0.0)
        };

        match method {
            PhaseDiscriminationMethod::PseudoCritZfac => {
                let p = self
                    .pressure_tv(t, v, z, PropertyContribution::Overall)?
                    .pressure;
                let zf = v * p / (rgas * t);
                Ok(if zf > zpc {
                    Phase::Vapor
                } else {
                    Phase::Liquid
                })
            }
            PhaseDiscriminationMethod::PseudoCritMolarVolume => {
                Ok(if v > vpc { Phase::Vapor } else { Phase::Liquid })
            }
            PhaseDiscriminationMethod::VolumeCovolumeRatio => {
                let vbr = vb_ratio.unwrap_or(1.75);
                let b = self.linear_covolume_mix(z)?;
                Ok(if v / b < vbr {
                    Phase::Liquid
                } else {
                    Phase::Vapor
                })
            }
        }
    }

    /// Whether component `index` is water (`H2O`) or water-soluble (`MEG`)
    /// (`thermo_utils::isWaterComponent`).
    pub fn is_water_component(&self, index: usize) -> Result<bool> {
        let comp = self
            .components()
            .get(index)
            .ok_or(Error::InvalidInput("component index out of bounds"))?;
        Ok(comp.ident.eq_ignore_ascii_case("H2O") || comp.ident.eq_ignore_ascii_case("MEG"))
    }

    /// Total mole fraction of water / water-soluble components (`thermo_utils::waterComponentFraction`).
    pub fn water_component_fraction(&self, z: &[f64]) -> Result<f64> {
        if z.len() != self.components().len() {
            return Err(Error::InvalidInput(
                "composition length must match model component count",
            ));
        }
        let mut total = 0.0;
        for (i, &zi) in z.iter().enumerate() {
            if self.is_water_component(i)? {
                total += zi;
            }
        }
        Ok(total)
    }

    /// Liquid polarity log-fugacity offset vector for Wilson K-values (`thermo_utils::calcLnPhiOffset`).
    pub fn calc_ln_phi_offset(&self, liq_type: LiquidType) -> Vec<f64> {
        let nc = self.components().len();
        let mut offset = vec![0.0; nc];
        if liq_type == LiquidType::Standard {
            return offset;
        }
        for (i, slot) in offset.iter_mut().enumerate() {
            let is_water = self.is_water_component(i).unwrap_or(false);
            match liq_type {
                LiquidType::Water if !is_water => *slot = 10.0,
                LiquidType::NonWater if is_water => *slot = 10.0,
                _ => {}
            }
        }
        offset
    }

    /// Wilson K-values and `(T, P)` derivatives (`thermo_utils::wilsonK`).
    pub fn wilson_k(&self, t: f64, p: f64, liq_type: Option<LiquidType>) -> Result<WilsonK> {
        let offset = liq_type.map(|lt| self.calc_ln_phi_offset(lt));
        self.wilson_k_with_offset(t, p, offset.as_deref())
    }

    /// Wilson K-values with an explicit per-component `lnPhi_offset` (`thermo_utils::wilsonKdiff`).
    pub fn wilson_k_with_offset(
        &self,
        t: f64,
        p: f64,
        ln_phi_offset: Option<&[f64]>,
    ) -> Result<WilsonK> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let nc = self.components().len();
        if let Some(off) = ln_phi_offset
            && off.len() != nc
        {
            return Err(Error::InvalidInput(
                "ln_phi_offset length must match model component count",
            ));
        }
        let mut k = Vec::with_capacity(nc);
        let mut dk_dt = Vec::with_capacity(nc);
        let mut dk_dp = Vec::with_capacity(nc);
        for i in 0..nc {
            let crit = self.critical_param(i)?;
            let off = ln_phi_offset.map_or(0.0, |o| o[i]);
            let ki = (crit.pc / p) * (5.373 * (1.0 + crit.acf) * (1.0 - crit.tc / t) + off).exp();
            k.push(ki);
            dk_dp.push(-ki / p);
            dk_dt.push(if ki > 0.0 {
                5.373 * (1.0 + crit.acf) * crit.tc / (t * t) * ki
            } else {
                0.0
            });
        }
        Ok(WilsonK { k, dk_dt, dk_dp })
    }

    /// Single-component Wilson K-value (`thermo_utils::wilsonKi`).
    pub fn wilson_ki(&self, index: usize, t: f64, p: f64, ln_phi_offset: f64) -> Result<f64> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let crit = self.critical_param(index)?;
        Ok((crit.pc / p) * (5.373 * (1.0 + crit.acf) * (1.0 - crit.tc / t) + ln_phi_offset).exp())
    }
}

/// Count solid phases in a phase slice (`thermo_utils::get_n_solids`).
pub fn get_n_solids(phases: &[PhaseFlag]) -> usize {
    phases.iter().filter(|&&p| p == PhaseFlag::Solid).count()
}

/// Whether the composition represents a pure single component (`thermo_utils::isSingleComp`).
pub fn is_single_comp(z: &[f64]) -> bool {
    if z.is_empty() {
        return false;
    }
    if z.len() == 1 {
        return true;
    }
    let Some(imax) = max_comp(z) else {
        return false;
    };
    let sum: f64 = z.iter().sum();
    z[imax] == sum
}

/// Whether the composition has exactly two active components (`thermo_utils::isTwoComp`).
pub fn is_two_comp(z: &[f64]) -> bool {
    if z.len() < 2 {
        return false;
    }
    if z.len() == 2 {
        return true;
    }
    let Some(i1) = max_comp(z) else {
        return false;
    };
    let sum: f64 = z.iter().sum();
    if z[i1] == sum {
        return false;
    }
    let mut copy = z.to_vec();
    copy[i1] = 0.0;
    if let Some(i2) = max_comp(&copy) {
        copy[i2] = 0.0;
    }
    copy.iter().sum::<f64>() == 0.0
}

/// Index of the component with the largest fraction (`thermo_utils::maxComp`, 0-based).
pub fn max_comp(z: &[f64]) -> Option<usize> {
    z.iter()
        .enumerate()
        .max_by(|(_, a), (_, b)| a.total_cmp(b))
        .map(|(i, _)| i)
}

/// Decompose an overall phase flag into per-phase identifiers and fractions
/// (`thermo_utils::phaseToPhaseVec`).
pub fn phase_to_phase_vec(
    phase: PhaseFlag,
    beta_g: Option<f64>,
    beta_ls: Option<f64>,
    x: Option<&[f64]>,
    y: Option<&[f64]>,
) -> Result<PhaseDecomposition> {
    let (num_phases, phases) = match phase {
        PhaseFlag::TwoPhase => (2, vec![PhaseFlag::Vapor, PhaseFlag::Liquid]),
        PhaseFlag::VaporSolid => (2, vec![PhaseFlag::Vapor, PhaseFlag::Solid]),
        other => (1, vec![other]),
    };
    let betas = if num_phases == 2 {
        let bg = beta_g.unwrap_or(0.0);
        if !bg.is_finite() || bg < 0.0 {
            return Err(Error::InvalidInput("phase_to_phase_vec: negative beta_g"));
        }
        let bls = beta_ls.unwrap_or(1.0 - bg);
        vec![bg, bls]
    } else {
        vec![1.0]
    };
    let compositions = match (x, y) {
        (Some(x), Some(y)) => vec![y.to_vec(), x.to_vec()],
        _ => Vec::new(),
    };
    Ok(PhaseDecomposition {
        num_phases,
        phases,
        betas,
        compositions,
    })
}

/// Whether the phase is marked as `FAKEPH` (`thermo_utils::phase_is_fake` always returns `false` in upstream).
#[inline]
pub const fn phase_is_fake(_t: f64, _p: f64, _z: &[f64], _phase: PhaseFlag) -> bool {
    false
}
