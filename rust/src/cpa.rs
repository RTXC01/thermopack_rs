//! Native Rust implementation of CPA (Cubic-Plus-Association).
//!
//! Combines cubic equations of state (SRK, PR) and their mixing rules (`VdW`,
//! `HuronVidal1`, `HuronVidal2`, `WongSandler`, `HvWongSandler`) with the
//! shared Wertheim first-order thermodynamic perturbation theory association
//! engine (`crate::association`).
//!
//! # References
//! - Kontogeorgis et al. (1996, 1999, 2006, 2010): The Cubic-Plus-Association (CPA) Equation of State.
//! - Wertheim (1984, 1986): Fluids with Highly Directional Attractive Forces.
//! - Michelsen & Hendriks (2001): Physical Properties from Association Models.

use crate::alpha::AlphaCorrelation;
use crate::association::{
    self, AssocCombRule, AssocRdfFirst, AssocRdfSecond, AssocRdfValue, AssociationHelmholtz,
    AssociationParams, AssociationRdfProvider, DeltaCombRule,
};
use crate::component::component;
use crate::cpa_data::{
    AssocScheme, lookup_cpa_binary, lookup_cpa_binary_for_eos, lookup_cpa_pure,
    lookup_cpa_pure_for_eos,
};
use crate::cubic::{Cubic, CubicHelmholtz, CubicKind, Phase, PreparedState};
use crate::error::{Error, Result, positive};
use crate::excess_gibbs::MixingRule;
use crate::ideal::IdealGas;
use crate::rdf::RdfDerivatives;
use crate::tuning::{HvPairParams, VolumeShiftParams, WsPairParams};
use crate::wong_sandler::WongSandlerData;

/// Gas constant R [J / (mol * K)] matching ThermoPack Fortran exact constant.
pub const RGAS: f64 = crate::R;

/// Underlying cubic equation of state type for CPA.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CpaCubicKind {
    /// CPA-SRK (Soave-Redlich-Kwong reference, u=1, w=0).
    Srk,
    /// CPA-PR (Peng-Robinson reference, u=2, w=-1).
    Pr,
}

impl CpaCubicKind {
    /// Corresponding [`CubicKind`].
    #[inline]
    pub fn cubic_kind(self) -> CubicKind {
        match self {
            Self::Srk => CubicKind::SoaveRedlichKwong,
            Self::Pr => CubicKind::PengRobinson,
        }
    }

    /// ThermoPack CPA EOS identifier (`"CPA-SRK"` or `"CPA-PR"`).
    #[inline]
    pub fn eos_name(self) -> &'static str {
        match self {
            Self::Srk => "CPA-SRK",
            Self::Pr => "CPA-PR",
        }
    }
}

/// Configuration options for [`Cpa::with_cpa_options`].
#[derive(Debug, Clone, Copy)]
pub struct CpaOptions<'a> {
    /// Underlying cubic reference equation (`Srk` or `Pr`).
    pub cubic_kind: CpaCubicKind,
    /// Cubic mixing rule (`VdW`, `HuronVidal1`, `HuronVidal2`, `WongSandler`, `HvWongSandler`).
    pub mixing_rule: MixingRule,
    /// Alpha correlation for non-associating components (defaults to `Classic`).
    pub alpha: Option<AlphaCorrelation>,
    /// Optional parameter reference string (e.g. `"DEFAULT"`, `"SINTEF"`, `"2B-SINTEF"`).
    pub parameter_reference: Option<&'a str>,
    /// Override simplified (`true`) vs original Carnahan-Starling (`false`) hard-sphere RDF.
    /// When `None`, follows the CPA pure-component database convention.
    pub simplified_rdf: Option<bool>,
    /// Combining rule for cross-association strength `Delta` (`Standard` or `Elliot`).
    pub delta_comb_rule: DeltaCombRule,
    /// Enable Peneloux volume translation using `parameter_reference` (`"DEFAULT"` if `None`).
    pub volume_translation: bool,
    /// Optional initial Wong-Sandler binary interaction parameters.
    pub wong_sandler: Option<&'a WongSandlerData>,
}

impl Default for CpaOptions<'_> {
    fn default() -> Self {
        Self {
            cubic_kind: CpaCubicKind::Srk,
            mixing_rule: MixingRule::VdW,
            alpha: None,
            parameter_reference: None,
            simplified_rdf: None,
            delta_comb_rule: DeltaCombRule::Standard,
            volume_translation: false,
            wong_sandler: None,
        }
    }
}

/// Single associating site descriptor.
#[derive(Debug, Clone, Copy)]
pub struct AssocSite {
    /// Component index owning this site.
    pub comp_idx: usize,
    /// Local site index within the component (1-based: 1, 2, 3, 4).
    pub site_idx: usize,
    /// Polarity: -1 = negative/lone-pair, +1 = positive/proton, 0 = bipolar.
    pub polarity: i8,
}

/// Component model parameters for CPA.
#[derive(Debug, Clone)]
pub struct CpaComponent {
    /// Component name.
    pub name: String,
    /// Energy parameter a0 [Pa * m^6 / mol^2].
    pub a0: f64,
    /// Covolume parameter b [m^3 / mol].
    pub b: f64,
    /// Critical temperature Tc (K), used in Soave alpha.
    pub tc: f64,
    /// Classic alpha correlation parameter c1.
    pub c1: f64,
    /// Association energy epsilon [J / mol].
    pub eps: f64,
    /// Association volume beta [-].
    pub beta: f64,
    /// Association scheme.
    pub scheme: AssocScheme,
    /// Whether simplified hard-sphere RDF is used.
    pub simplified_rdf: bool,
    /// Molar mass [g / mol].
    pub molar_mass: f64,
}

/// Thermodynamic jet for pressure and its derivatives.
#[derive(Debug, Clone, Copy)]
pub struct CpaPressureJet {
    /// Pressure P (Pa).
    pub pressure: f64,
    /// Compressibility factor Z = P / (rho * R * T).
    pub compressibility: f64,
    /// Dimensionless residual Helmholtz energy per mole a_res = A_res / (R * T).
    pub residual_helmholtz: f64,
    /// Derivative dP/drho [Pa * m^3 / mol].
    pub dp_drho: f64,
    /// Derivative dP/dV [Pa * mol / m^3].
    pub dp_dv: f64,
    /// Derivative dP/dT [Pa / K].
    pub dp_dt: f64,
}

/// Full thermodynamic state properties at specified (T, rho).
#[derive(Debug, Clone)]
pub struct CpaState {
    /// Pressure P (Pa).
    pub pressure: f64,
    /// Compressibility factor Z [-].
    pub compressibility: f64,
    /// Dimensionless residual Helmholtz energy per mole.
    pub residual_helmholtz: f64,
    /// Residual internal energy U_res [J / mol].
    pub u_residual: f64,
    /// Residual enthalpy H_res [J / mol].
    pub h_residual: f64,
    /// Residual entropy S_res [J / (mol * K)].
    pub s_residual: f64,
    /// Residual Helmholtz energy A_res [J / mol].
    pub a_residual: f64,
    /// Residual Gibbs energy G_res [J / mol].
    pub g_residual: f64,
    /// Total enthalpy H_total = H_ideal + H_res [J / mol].
    pub h_total: f64,
    /// Total entropy S_total = S_ideal + S_res [J / (mol * K)].
    pub s_total: f64,
    /// Residual isochoric heat capacity Cv_res [J / (mol * K)].
    pub cv_residual: f64,
    /// Total isochoric heat capacity Cv_total [J / (mol * K)].
    pub cv_total: f64,
    /// Total isobaric heat capacity Cp_total [J / (mol * K)].
    pub cp_total: f64,
    /// Speed of sound [m / s].
    pub sound_speed: f64,
    /// Natural logarithm of fugacity coefficients ln(phi_i).
    pub ln_phi: Vec<f64>,
}

/// Complete 10-block reduced residual Helmholtz energy `F = A^res / (R T)` and
/// all first and second `(T, V, n)` derivatives for CPA, plus non-bonded site
/// fractions `X_k`.
#[derive(Debug, Clone)]
pub struct CpaHelmholtz {
    /// Dimensionless reduced residual Helmholtz energy `F = A^res / (R T)`.
    pub f: f64,
    /// `dF / dT` [1/K].
    pub f_t: f64,
    /// `dF / dV` [1/m^3].
    pub f_v: f64,
    /// `dF / dn_i` [1/mol].
    pub f_n: Vec<f64>,
    /// `d^2F / dT^2` [1/K^2].
    pub f_tt: f64,
    /// `d^2F / (dT dV)` [1/(K m^3)].
    pub f_tv: f64,
    /// `d^2F / (dT dn_i)` [1/(K mol)].
    pub f_tn: Vec<f64>,
    /// `d^2F / dV^2` [1/m^6].
    pub f_vv: f64,
    /// `d^2F / (dV dn_i)` [1/(m^3 mol)].
    pub f_vn: Vec<f64>,
    /// `d^2F / (dn_i dn_j)` [1/mol^2], row-major `nc * nc`.
    pub f_nn: Vec<f64>,
    /// Non-bonded site fractions `X_k` (length `num_sites`).
    pub x_k: Vec<f64>,
}

/// Scalar thermodynamic quantity and its analytical `(T, P, n)` derivatives.
///
/// The mole-derivative convention of `dn` depends on the quantity in [`CpaTpState`]:
/// - For molar properties (`specific_volume`, `residual_enthalpy`, `enthalpy`,
///   `residual_entropy`, `entropy`, `residual_gibbs`), `value` is molar (`[X/mol]`)
///   and `dn[i]` is the **partial molar** derivative `d(N * M) / dn_i` at constant
///   `(T, P, n_{j != i})`, matching ThermoPack Fortran `specificVolume`, `enthalpy`,
///   `entropy`, and `gibbs`.
/// - For `compressibility_factor`, `value` is dimensionless `Z` and `dn[i]` is the
///   raw mole derivative `dZ / dn_i` at the supplied total moles `N = sum(moles)`
///   (homogeneous of degree `-1` in `n`), matching ThermoPack Fortran `zfac`.
#[derive(Debug, Clone)]
pub struct CpaDerivatives {
    /// Property value (molar `[X/mol]` or dimensionless `Z`).
    pub value: f64,
    /// Temperature derivative at constant `(P, n)`.
    pub dt: f64,
    /// Pressure derivative at constant `(T, n)`.
    pub dp: f64,
    /// Composition derivative vector at constant `(T, P)`: partial molar
    /// `d(N * M)/dn_i` for `specific_volume`, `H`, `S`, `G`, and raw mole
    /// derivative `dZ/dn_i` (at total moles `N`) for `compressibility_factor`.
    pub dn: Vec<f64>,
}

/// Fugacity coefficients `ln(phi_i)` and their analytical `(T, P, n)` derivatives.
#[derive(Debug, Clone)]
pub struct CpaFugacityDerivatives {
    /// Natural logarithms of component fugacity coefficients `ln(phi_i)`.
    pub ln_phi: Vec<f64>,
    /// Temperature derivatives `d(ln phi_i) / dT` at constant `(P, n)` (`[1/K]`).
    pub dt: Vec<f64>,
    /// Pressure derivatives `d(ln phi_i) / dP` at constant `(T, n)` (`[1/Pa]`).
    pub dp: Vec<f64>,
    /// Row-major `nc * nc` matrix of raw mole-number derivatives
    /// `d(ln phi_i) / dn_j` at constant `(T, P)` and supplied total moles
    /// `N = sum(moles)` (`[1/mol]`, homogeneous of degree `-1` in `n`), matching
    /// ThermoPack Fortran `thermo`.
    pub dn: Vec<f64>,
}

/// Complete TP thermodynamic state with analytical `(T, P, n)` derivatives.
///
/// Mole-derivative conventions match ThermoPack Fortran and `SaftVrMieTpState`:
/// - `specific_volume.dn`, `residual_enthalpy.dn`, `enthalpy.dn`,
///   `residual_entropy.dn`, `entropy.dn`, and `residual_gibbs.dn` are **partial
///   molar** derivatives `d(N * M) / dn_i` (scale-invariant in `N`), not
///   derivatives of the molar quantity `M`.
/// - `compressibility_factor.dn` and `ln_fugacity.dn` are raw mole-number
///   derivatives `dZ / dn_i` and `d(ln phi_i) / dn_j` evaluated at the supplied
///   total moles `N = sum(moles)` (scaling as `1 / N`).
#[derive(Debug, Clone)]
pub struct CpaTpState {
    pub volume: f64,
    pub compressibility_factor: CpaDerivatives,
    pub specific_volume: CpaDerivatives,
    pub residual_enthalpy: CpaDerivatives,
    pub enthalpy: CpaDerivatives,
    pub residual_entropy: CpaDerivatives,
    pub entropy: CpaDerivatives,
    pub residual_gibbs: CpaDerivatives,
    pub ln_fugacity: CpaFugacityDerivatives,
    pub cp: f64,
    pub cv: f64,
    pub speed_of_sound: f64,
}

/// Saturation state for pure fluids.
#[derive(Debug, Clone, Copy)]
pub struct CpaSaturation {
    /// Saturation temperature T (K).
    pub temperature: f64,
    /// Saturation pressure P_sat (Pa).
    pub pressure: f64,
    /// Liquid molar volume [m^3 / mol].
    pub liquid_volume: f64,
    /// Vapor molar volume [m^3 / mol].
    pub vapor_volume: f64,
}

/// CPA Equation of State model.
#[derive(Debug, Clone)]
pub struct Cpa {
    pub cubic_kind: CpaCubicKind,
    pub components: Vec<CpaComponent>,
    pub kij_a: Vec<f64>,
    pub kij_eps: Vec<f64>,
    pub kij_beta: Vec<f64>,
    pub eps_comb_arithmetic: Vec<bool>,
    pub beta_comb_arithmetic: Vec<bool>,
    pub sites: Vec<AssocSite>,
    pub ideal: Vec<IdealGas>,
    pub simplified_rdf: bool,
    cubic: Cubic,
    assoc: AssociationParams,
    delta_comb_rule: DeltaCombRule,
}

impl Cpa {
    /// Create a new CPA-SRK model with van der Waals mixing and default parameters.
    pub fn new(component_names: &[&str]) -> Result<Self> {
        Self::with_options(component_names, CpaCubicKind::Srk, None)
    }

    /// Create a new CPA model with specified cubic reference and parameter reference.
    ///
    /// Preserves the legacy EOS-agnostic binary parameter lookup and arithmetic
    /// default energy combining rule for backwards compatibility (including
    /// `CPA-PR` lookups falling back to the first matching binary record). Use
    /// [`Cpa::with_cpa_options`] for ThermoPack EOS-specific (`"CPA-SRK"` vs
    /// `"CPA-PR"`) parameter and combining-rule selection.
    pub fn with_options(
        component_names: &[&str],
        cubic_kind: CpaCubicKind,
        preferred_ref: Option<&str>,
    ) -> Result<Self> {
        Self::build(
            component_names,
            CpaOptions {
                cubic_kind,
                parameter_reference: preferred_ref,
                ..Default::default()
            },
            false,
        )
    }

    /// Create a new CPA model with full cubic mixing, RDF, alpha, volume
    /// translation, and association options using EOS-specific (`"CPA-SRK"` /
    /// `"CPA-PR"`) parameter and combining-rule selection.
    pub fn with_cpa_options(component_names: &[&str], options: CpaOptions<'_>) -> Result<Self> {
        Self::build(component_names, options, true)
    }

    fn build(
        component_names: &[&str],
        options: CpaOptions<'_>,
        eos_specific_lookup: bool,
    ) -> Result<Self> {
        if component_names.is_empty() {
            return Err(Error::InvalidInput("at least one component required"));
        }
        if !matches!(
            options.mixing_rule,
            MixingRule::VdW
                | MixingRule::HuronVidal1
                | MixingRule::HuronVidal2
                | MixingRule::WongSandler
                | MixingRule::HvWongSandler
        ) {
            return Err(Error::Unsupported(
                "selected mixing rule is not supported for CPA",
            ));
        }

        let nc = component_names.len();
        let eos_name = options.cubic_kind.eos_name();
        let param_ref = options.parameter_reference.unwrap_or("DEFAULT");
        let base_alpha = options.alpha.unwrap_or(AlphaCorrelation::Classic);

        let mut cubic = Cubic::new_cpa_base(
            options.cubic_kind.cubic_kind(),
            component_names,
            options.mixing_rule,
            base_alpha,
            param_ref,
            options.wong_sandler,
        )?;
        if options.volume_translation {
            cubic.enable_volume_translation(param_ref)?;
        }

        let mut components = Vec::with_capacity(nc);
        let mut ideal = Vec::with_capacity(nc);
        let mut has_self_assoc = false;
        let mut db_simplified_count = 0usize;
        let mut db_all_simplified = true;

        for (i, &name) in component_names.iter().enumerate() {
            let comp_info = component(name)?;
            let id_gas = IdealGas::new(comp_info)?;
            ideal.push(id_gas);

            // Follow Fortran `saft_interface.f90` + `cpa_parameters.f90`:
            // components absent from CPA pure DB default to `no_assoc` and standard cubic.
            // For `CPA-PR`, fallback to EOS-agnostic lookup when no `CPA-PR` pure rows exist.
            let rec = if eos_specific_lookup {
                lookup_cpa_pure_for_eos(eos_name, name, options.parameter_reference)
                    .or_else(|| lookup_cpa_pure(name, options.parameter_reference))
            } else {
                lookup_cpa_pure(name, options.parameter_reference)
            };

            let (scheme, simplified_flag, a0, b, c1, eps, beta) = if let Some(rec) = rec {
                db_simplified_count += 1;
                if !rec.simplified_rdf {
                    db_all_simplified = false;
                }
                if rec.scheme != AssocScheme::NoAssoc && rec.scheme != AssocScheme::Scheme1ea {
                    has_self_assoc = true;
                }
                if rec.scheme == AssocScheme::NoAssoc {
                    let a0 = cubic.pure_a0()[i];
                    let b = cubic.pure_bi()[i];
                    let c1 = cubic.alpha(i)?.parameters[0];
                    (rec.scheme, rec.simplified_rdf, a0, b, c1, 0.0, 0.0)
                } else {
                    let a0 = rec.a0 * 1.0e-6;
                    let b = rec.b * 1.0e-3;
                    let c1 = rec.c1;
                    cubic.set_pure_ab_override(i, a0, b)?;
                    cubic.set_alpha(i, AlphaCorrelation::ClassicFit, &[c1])?;
                    (rec.scheme, rec.simplified_rdf, a0, b, c1, rec.eps, rec.beta)
                }
            } else {
                let a0 = cubic.pure_a0()[i];
                let b = cubic.pure_bi()[i];
                let c1 = cubic.alpha(i)?.parameters[0];
                (AssocScheme::NoAssoc, true, a0, b, c1, 0.0, 0.0)
            };

            components.push(CpaComponent {
                name: comp_info.ident.to_string(),
                a0,
                b,
                tc: comp_info.critical_temperature,
                c1,
                eps,
                beta,
                scheme,
                simplified_rdf: simplified_flag,
                molar_mass: comp_info.molar_mass,
            });
        }

        if !has_self_assoc {
            return Err(Error::InvalidInput(
                "at least one CPA component must self-associate",
            ));
        }

        let simplified_rdf = options
            .simplified_rdf
            .unwrap_or(db_simplified_count == 0 || db_all_simplified);

        // Default combining rules:
        // - EOS-specific (`cpa_parameters.f90:245-250`): CPA-SRK `(AriComb, GeoComb)`, CPA-PR `(GeoComb, GeoComb)`.
        // - Legacy `with_options`: `(AriComb, GeoComb)` and EOS-agnostic `lookup_cpa_binary`.
        let default_eps_ari = if eos_specific_lookup {
            options.cubic_kind == CpaCubicKind::Srk
        } else {
            true
        };
        let mut kij_a = vec![0.0; nc * nc];
        let mut kij_eps = vec![0.0; nc * nc];
        let mut kij_beta = vec![0.0; nc * nc];
        let mut eps_comb_arithmetic = vec![default_eps_ari; nc * nc];
        let mut beta_comb_arithmetic = vec![false; nc * nc];

        for i in 0..nc {
            for j in (i + 1)..nc {
                let ij = i * nc + j;
                let ji = j * nc + i;
                let b_rec = if eos_specific_lookup {
                    lookup_cpa_binary_for_eos(eos_name, &components[i].name, &components[j].name)
                } else {
                    lookup_cpa_binary(&components[i].name, &components[j].name)
                };
                if let Some(b_rec) = b_rec {
                    kij_a[ij] = b_rec.kij_a;
                    kij_a[ji] = b_rec.kij_a;
                    kij_eps[ij] = b_rec.kij_eps;
                    kij_eps[ji] = b_rec.kij_eps;
                    kij_beta[ij] = b_rec.kij_beta;
                    kij_beta[ji] = b_rec.kij_beta;
                    eps_comb_arithmetic[ij] = b_rec.eps_comb_arithmetic;
                    eps_comb_arithmetic[ji] = b_rec.eps_comb_arithmetic;
                    beta_comb_arithmetic[ij] = b_rec.beta_comb_arithmetic;
                    beta_comb_arithmetic[ji] = b_rec.beta_comb_arithmetic;
                    if options.mixing_rule != MixingRule::HvWongSandler {
                        cubic.set_kij(i, j, b_rec.kij_a)?;
                    }
                }
            }
        }

        let sites = build_sites(&components);
        let assoc = build_cpa_assoc(
            &components,
            &eps_comb_arithmetic,
            &beta_comb_arithmetic,
            &kij_eps,
            &kij_beta,
            options.delta_comb_rule,
        )?;

        Ok(Self {
            cubic_kind: options.cubic_kind,
            components,
            kij_a,
            kij_eps,
            kij_beta,
            eps_comb_arithmetic,
            beta_comb_arithmetic,
            sites,
            ideal,
            simplified_rdf,
            cubic,
            assoc,
            delta_comb_rule: options.delta_comb_rule,
        })
    }

    /// Number of components.
    #[inline]
    pub fn num_components(&self) -> usize {
        self.components.len()
    }

    /// Total number of active association sites across all components.
    #[inline]
    pub fn num_sites(&self) -> usize {
        self.sites.len()
    }

    /// Underlying cubic equation of state.
    #[inline]
    pub fn cubic(&self) -> &Cubic {
        &self.cubic
    }

    /// Underlying cubic family (`SRK` or `PR`).
    #[inline]
    pub fn cubic_kind(&self) -> CpaCubicKind {
        match self.cubic.kind() {
            CubicKind::PengRobinson => CpaCubicKind::Pr,
            _ => CpaCubicKind::Srk,
        }
    }

    /// Ideal-gas heat capacity and reference state for component `index`.
    pub fn ideal_gas(&self, index: usize) -> Result<&crate::ideal::IdealGas> {
        self.cubic.ideal_gas(index)
    }

    /// Mutable ideal-gas heat capacity and reference state for component `index`.
    pub fn ideal_gas_mut(&mut self, index: usize) -> Result<&mut crate::ideal::IdealGas> {
        self.cubic.ideal_gas_mut(index)
    }

    /// Active cubic mixing rule.
    #[inline]
    pub fn mixing_rule(&self) -> MixingRule {
        self.cubic.mixing_rule
    }

    /// Active Wertheim association parameter structure.
    #[inline]
    pub fn association_params(&self) -> &AssociationParams {
        &self.assoc
    }

    /// Active `Delta` cross-association combining rule.
    #[inline]
    pub fn delta_comb_rule(&self) -> DeltaCombRule {
        self.delta_comb_rule
    }

    /// Switch between simplified (`true`) and original Carnahan-Starling (`false`)
    /// hard-sphere contact RDF.
    pub fn set_simplified_rdf(&mut self, simplified: bool) {
        self.simplified_rdf = simplified;
    }

    /// Set the cross-association `Delta` combining rule (`Standard` or `Elliot`)
    /// atomically: on error, the active rule and association parameters remain unchanged.
    pub fn set_delta_comb_rule(&mut self, rule: DeltaCombRule) -> Result<()> {
        let assoc = build_cpa_assoc(
            &self.components,
            &self.eps_comb_arithmetic,
            &self.beta_comb_arithmetic,
            &self.kij_eps,
            &self.kij_beta,
            rule,
        )?;
        self.delta_comb_rule = rule;
        self.assoc = assoc;
        Ok(())
    }

    /// Get binary interaction parameter `kij` for pair `(i, j)`.
    #[inline]
    pub fn get_kij(&self, i: usize, j: usize) -> f64 {
        self.kij_a[i * self.num_components() + j]
    }

    /// Set symmetric binary interaction parameter `kij` for pair `(i, j)`.
    pub fn set_kij(&mut self, i: usize, j: usize, val: f64) {
        let nc = self.num_components();
        self.kij_a[i * nc + j] = val;
        self.kij_a[j * nc + i] = val;
        let _ = self.cubic.set_kij(i, j, val);
    }

    /// Checked symmetric `kij` setter returning an error on invalid indices or non-finite values.
    pub fn try_set_kij(&mut self, i: usize, j: usize, val: f64) -> Result<()> {
        self.cubic.set_kij(i, j, val)?;
        let nc = self.num_components();
        self.kij_a[i * nc + j] = val;
        self.kij_a[j * nc + i] = val;
        Ok(())
    }

    /// Set a single `(i, j)` entry of `kij` without modifying `(j, i)` (`thermopack_setkij`).
    pub fn set_kij_entry(&mut self, i: usize, j: usize, val: f64) -> Result<()> {
        self.cubic.set_kij_entry(i, j, val)?;
        let nc = self.num_components();
        self.kij_a[i * nc + j] = val;
        Ok(())
    }

    /// Get binary covolume interaction parameter `lij` for pair `(i, j)`.
    pub fn lij(&self, i: usize, j: usize) -> Result<f64> {
        self.cubic.lij(i, j)
    }

    /// Set symmetric binary covolume interaction parameter `lij` for pair `(i, j)`.
    pub fn set_lij(&mut self, i: usize, j: usize, val: f64) -> Result<()> {
        self.cubic.set_lij(i, j, val)
    }

    /// Set binary association interaction parameters `(kij_eps, kij_beta)` for pair `(i, j)`
    /// atomically: on error, the stored matrices and association parameters remain unchanged.
    pub fn set_kij_eps_beta(
        &mut self,
        i: usize,
        j: usize,
        kij_eps: f64,
        kij_beta: f64,
    ) -> Result<()> {
        let nc = self.num_components();
        if i >= nc || j >= nc || i == j {
            return Err(Error::InvalidInput("distinct component indices required"));
        }
        if !kij_eps.is_finite() || !kij_beta.is_finite() {
            return Err(Error::InvalidInput(
                "finite association interaction parameters required",
            ));
        }
        let mut cand_kij_eps = self.kij_eps.clone();
        let mut cand_kij_beta = self.kij_beta.clone();
        cand_kij_eps[i * nc + j] = kij_eps;
        cand_kij_eps[j * nc + i] = kij_eps;
        cand_kij_beta[i * nc + j] = kij_beta;
        cand_kij_beta[j * nc + i] = kij_beta;
        let assoc = build_cpa_assoc(
            &self.components,
            &self.eps_comb_arithmetic,
            &self.beta_comb_arithmetic,
            &cand_kij_eps,
            &cand_kij_beta,
            self.delta_comb_rule,
        )?;
        self.kij_eps = cand_kij_eps;
        self.kij_beta = cand_kij_beta;
        self.assoc = assoc;
        Ok(())
    }

    /// Set binary association combining rules (`arithmetic = true` / `geometric = false`)
    /// for `(eps, beta)` of pair `(i, j)` atomically: on error, the stored rules
    /// and association parameters remain unchanged.
    pub fn set_assoc_comb_rules(
        &mut self,
        i: usize,
        j: usize,
        eps_arithmetic: bool,
        beta_arithmetic: bool,
    ) -> Result<()> {
        let nc = self.num_components();
        if i >= nc || j >= nc || i == j {
            return Err(Error::InvalidInput("distinct component indices required"));
        }
        let mut cand_eps_ari = self.eps_comb_arithmetic.clone();
        let mut cand_beta_ari = self.beta_comb_arithmetic.clone();
        cand_eps_ari[i * nc + j] = eps_arithmetic;
        cand_eps_ari[j * nc + i] = eps_arithmetic;
        cand_beta_ari[i * nc + j] = beta_arithmetic;
        cand_beta_ari[j * nc + i] = beta_arithmetic;
        let assoc = build_cpa_assoc(
            &self.components,
            &cand_eps_ari,
            &cand_beta_ari,
            &self.kij_eps,
            &self.kij_beta,
            self.delta_comb_rule,
        )?;
        self.eps_comb_arithmetic = cand_eps_ari;
        self.beta_comb_arithmetic = cand_beta_ari;
        self.assoc = assoc;
        Ok(())
    }

    /// Retrieve Huron-Vidal binary parameters for pair `(i, j)` (`thermopack_getHVparam`).
    pub fn hv_param(&self, i: usize, j: usize) -> Result<HvPairParams> {
        self.cubic.hv_param(i, j)
    }

    /// Tune Huron-Vidal binary parameters for pair `(i, j)` (`thermopack_setHVparam`).
    pub fn set_hv_param(&mut self, i: usize, j: usize, params: HvPairParams) -> Result<()> {
        self.cubic.set_hv_param(i, j, params)
    }

    /// Retrieve constant Wong-Sandler binary parameters for pair `(i, j)` (`thermopack_getWSparam`).
    pub fn ws_param(&self, i: usize, j: usize) -> Result<WsPairParams> {
        self.cubic.ws_param(i, j)
    }

    /// Tune constant Wong-Sandler binary parameters for pair `(i, j)` (`thermopack_setWSparam`).
    pub fn set_ws_param(&mut self, i: usize, j: usize, params: WsPairParams) -> Result<()> {
        self.cubic.set_ws_param(i, j, params)
    }

    /// Retrieve alpha parameters `[c1, c2, c3]` of component `i`.
    pub fn twu_param(&self, i: usize) -> Result<[f64; 3]> {
        self.cubic.twu_param(i)
    }

    /// Tune Twu alpha parameters for component `i`.
    pub fn set_twu_param(&mut self, i: usize, c1: f64, c2: f64, c3: f64) -> Result<()> {
        self.cubic.set_twu_param(i, c1, c2, c3)
    }

    /// Retrieve Mathias-Copeman alpha parameters `[c1, c2, c3]` of component `i`.
    pub fn mc_param(&self, i: usize) -> Result<[f64; 3]> {
        self.cubic.mc_param(i)
    }

    /// Tune Mathias-Copeman alpha parameters for component `i`.
    pub fn set_mc_param(&mut self, i: usize, c1: f64, c2: f64, c3: f64) -> Result<()> {
        self.cubic.set_mc_param(i, c1, c2, c3)
    }

    /// Set alpha correlation by name for component `i`.
    pub fn set_alpha_corr(&mut self, i: usize, name: &str, params: &[f64]) -> Result<()> {
        self.cubic.set_alpha_corr(i, name, params)
    }

    /// Set beta correlation by name for component `i`.
    pub fn set_beta_corr(&mut self, i: usize, name: &str, params: &[f64]) -> Result<()> {
        self.cubic.set_beta_corr(i, name, params)
    }

    /// Whether volume translation is currently enabled on the underlying cubic EOS.
    #[inline]
    pub fn volume_translation_enabled(&self) -> bool {
        self.cubic.volume_translation_enabled()
    }

    /// Enable or disable volume translation on the underlying cubic EOS.
    pub fn set_volume_translation_enabled(&mut self, enabled: bool) {
        self.cubic.set_volume_translation_enabled(enabled);
    }

    /// Load database Peneloux volume translation parameters for `reference` and
    /// enable volume translation on the underlying cubic EOS.
    pub fn enable_volume_translation(&mut self, reference: &str) -> Result<()> {
        self.cubic.enable_volume_translation(reference)
    }

    /// Retrieve volume shift parameters for component `i`.
    pub fn volume_shift_parameters(&self, i: usize) -> Result<VolumeShiftParams> {
        self.cubic.volume_shift_parameters(i)
    }

    /// Set volume shift parameters for component `i` without altering the
    /// enabled flag; call [`Cpa::set_volume_translation_enabled`] to activate.
    pub fn set_volume_shift_parameters(
        &mut self,
        i: usize,
        params: VolumeShiftParams,
    ) -> Result<()> {
        self.cubic.set_volume_shift_parameters(i, params)
    }

    /// Prepare thermodynamic state at specified temperature and mole fractions.
    pub fn prepare(&self, temperature: f64, mole_fractions: &[f64]) -> Result<PreparedCpa<'_>> {
        PreparedCpa::new(self, temperature, mole_fractions)
    }

    /// Evaluate only the cubic (non-associating) 10-block reduced residual
    /// Helmholtz energy `F^cubic(T, V, n)` and derivatives.
    pub fn nonassoc_residual_helmholtz_tv(
        &self,
        temperature: f64,
        volume: f64,
        moles: &[f64],
    ) -> Result<CubicHelmholtz> {
        self.cubic.residual_helmholtz_tv(temperature, volume, moles)
    }

    /// Evaluate only the Wertheim TPT1 association 10-block reduced residual
    /// Helmholtz energy `F^assoc(T, V, n)` and derivatives.
    ///
    /// When volume translation is enabled, evaluates the association kernel at
    /// the EOS volume `V_eos = V + C(T, n)` and applies the exact chain-rule
    /// derivatives of `F^assoc(T, V + C(T, n), n)` so `F^cubic + F^assoc` equals
    /// `residual_helmholtz_tv`.
    pub fn assoc_residual_helmholtz_tv(
        &self,
        temperature: f64,
        volume: f64,
        moles: &[f64],
    ) -> Result<AssociationHelmholtz> {
        let (total, v_unit, composition) =
            validate_tvn(self.num_components(), temperature, volume, moles)?;
        if !self.assoc.has_sites() {
            let nc = self.num_components();
            return Ok(AssociationHelmholtz {
                f: 0.0,
                f_t: 0.0,
                f_v: 0.0,
                f_n: vec![0.0; nc],
                f_tt: 0.0,
                f_tv: 0.0,
                f_tn: vec![0.0; nc],
                f_vv: 0.0,
                f_vn: vec![0.0; nc],
                f_nn: vec![0.0; nc * nc],
                x_k: Vec::new(),
            });
        }
        let prepared = PreparedCpa::new(self, temperature, &composition)?;
        let mut h = prepared.assoc_helmholtz_unit(v_unit)?;
        if total != 1.0 {
            let inv_n = 1.0 / total;
            h.f *= total;
            h.f_t *= total;
            h.f_tt *= total;
            h.f_vv *= inv_n;
            for v in &mut h.f_vn {
                *v *= inv_n;
            }
            for v in &mut h.f_nn {
                *v *= inv_n;
            }
        }
        Ok(h)
    }

    /// Evaluate the complete CPA 10-block reduced residual Helmholtz energy
    /// `F(T, V, n) = F^cubic + F^assoc` and all first/second `(T, V, n)`
    /// derivatives in unit-mole coordinates with exact Euler scaling.
    pub fn residual_helmholtz_tv(
        &self,
        temperature: f64,
        volume: f64,
        moles: &[f64],
    ) -> Result<CpaHelmholtz> {
        let (total, v_unit, composition) =
            validate_tvn(self.num_components(), temperature, volume, moles)?;
        let prepared = PreparedCpa::new(self, temperature, &composition)?;
        let mut h = prepared.residual_helmholtz_tv_unit(v_unit)?;
        if total != 1.0 {
            let inv_n = 1.0 / total;
            h.f *= total;
            h.f_t *= total;
            h.f_tt *= total;
            h.f_vv *= inv_n;
            for v in &mut h.f_vn {
                *v *= inv_n;
            }
            for v in &mut h.f_nn {
                *v *= inv_n;
            }
        }
        let all_finite = [h.f, h.f_t, h.f_v, h.f_tt, h.f_tv, h.f_vv]
            .iter()
            .all(|v| v.is_finite())
            && h.f_n.iter().all(|v| v.is_finite())
            && h.f_tn.iter().all(|v| v.is_finite())
            && h.f_vn.iter().all(|v| v.is_finite())
            && h.f_nn.iter().all(|v| v.is_finite())
            && h.x_k.iter().all(|v| v.is_finite());
        if !all_finite {
            return Err(Error::InvalidInput(
                "non-finite CPA residual Helmholtz derivative",
            ));
        }
        Ok(h)
    }

    /// Analytic third volume derivative `F_VVV = d^3(A_res/(R*T))/dV^3` [mol/m^9],
    /// combining cubic and association contributions.
    pub fn fres_vvv(&self, temperature: f64, volume: f64, moles: &[f64]) -> Result<f64> {
        let (total, v_unit, composition) =
            validate_tvn(self.num_components(), temperature, volume, moles)?;
        let cubic_state = self.cubic.prepare(temperature, &composition)?;
        let d2p_dv2_unit = cubic_state.pressure_second_derivative(v_unit)?;
        let ideal_d2p_unit = 2.0 * RGAS * temperature / (v_unit * v_unit * v_unit);
        let cubic_vvv_u = (ideal_d2p_unit - d2p_dv2_unit) / (RGAS * temperature);
        let assoc_vvv_u = if self.assoc.has_sites() {
            let rdf = CpaRdfProvider::new(self, v_unit, &composition)?;
            association::assoc_fres_vvv(&self.assoc, &rdf, temperature, v_unit, &composition)?
        } else {
            0.0
        };
        let f_vvv = (cubic_vvv_u + assoc_vvv_u) / (total * total);
        if !f_vvv.is_finite() {
            return Err(Error::InvalidInput("non-finite CPA F_VVV"));
        }
        Ok(f_vvv)
    }

    /// Solve for non-bonded site fractions `X_k` at `(T, V, n)`.
    pub fn solve_assoc_x_k(
        &self,
        temperature: f64,
        volume: f64,
        moles: &[f64],
    ) -> Result<Vec<f64>> {
        let (_, v_unit, composition) =
            validate_tvn(self.num_components(), temperature, volume, moles)?;
        if !self.assoc.has_sites() {
            return Ok(Vec::new());
        }
        let prepared = PreparedCpa::new(self, temperature, &composition)?;
        prepared.solve_site_fractions(1.0 / v_unit)
    }

    /// Solve for molar volume [m^3/mol] at `(T, P, n)` for the requested `phase`.
    pub fn volume_tp(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        phase: Phase,
    ) -> Result<f64> {
        let prepared = self.prepare(temperature, moles)?;
        prepared.volume(pressure, phase)
    }

    /// Evaluate the complete TP thermodynamic state with exact analytical
    /// `(T, P, n)` derivatives at `(T, P, n)` for the requested `phase`.
    pub fn state_tp(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        phase: Phase,
    ) -> Result<CpaTpState> {
        positive(temperature, "temperature")?;
        positive(pressure, "pressure")?;
        let nc = self.num_components();
        if moles.len() != nc || moles.iter().any(|&v| !v.is_finite() || v < 0.0) {
            return Err(Error::InvalidInput(
                "finite non-negative mole numbers matching the model required",
            ));
        }
        let total: f64 = moles.iter().copied().sum();
        positive(total, "total moles")?;
        let x: Vec<f64> = moles.iter().map(|&v| v / total).collect();
        let prepared = PreparedCpa::new(self, temperature, &x)?;
        let v_molar = prepared.volume(pressure, phase)?;
        let v_total = v_molar * total;
        if !v_total.is_finite() || v_total <= 0.0 {
            return Err(Error::InvalidInput(
                "total volume overflowed or underflowed",
            ));
        }

        let (h, p_eval, p_v, p_t, p_n) =
            prepared.residual_helmholtz_and_pressure_unit(v_molar, true)?;
        let t = temperature;
        let v = v_molar;
        let inv_n = 1.0 / total;

        if !p_v.is_finite() || p_v == 0.0 {
            return Err(Error::InvalidInput("singular pressure volume derivative"));
        }

        let v_t = -p_t / p_v;
        let v_p = 1.0 / p_v;
        let v_n_partial: Vec<f64> = p_n.iter().map(|&pni| -pni / p_v).collect();

        let z = p_eval * v / (RGAS * t);
        positive(z, "compressibility factor")?;
        let ln_z = z.ln();
        let z_t = (p_eval / (RGAS * t)) * (v_t - v / t);
        let z_p = (v + p_eval * v_p) / (RGAS * t);
        let z_dn: Vec<f64> = v_n_partial
            .iter()
            .map(|&vni| (p_eval / (RGAS * t)) * (vni - v) * inv_n)
            .collect();

        let h_res = -RGAS * t * t * h.f_t + p_eval * v - RGAS * t;
        let cv_res = -RGAS * (2.0 * t * h.f_t + t * t * h.f_tt);
        let cp_res = cv_res - t * p_t * p_t / p_v - RGAS;
        let h_res_t = cp_res;
        let h_res_p = v - t * v_t;
        let mut h_res_dn = Vec::with_capacity(nc);
        for i in 0..nc {
            h_res_dn.push(-RGAS * t * t * h.f_tn[i] + t * p_t * v_n_partial[i] - RGAS * t);
        }

        let s_res = -RGAS * (h.f + t * h.f_t - ln_z);
        let s_res_t = cp_res / t;
        let s_res_p = -v_t + RGAS / p_eval;
        let mut s_res_dn = Vec::with_capacity(nc);
        for i in 0..nc {
            s_res_dn.push(-RGAS * (h.f_n[i] + t * h.f_tn[i] - ln_z) + p_t * v_n_partial[i] - RGAS);
        }

        let g_res = h_res - t * s_res;
        let g_res_t = -s_res;
        let g_res_p = v - RGAS * t / p_eval;
        let g_res_dn: Vec<f64> = h.f_n.iter().map(|&fni| RGAS * t * (fni - ln_z)).collect();

        let mut h_id = 0.0;
        let mut cp_id = 0.0;
        let mut s_id = 0.0;
        let mut h_id_comp = Vec::with_capacity(nc);
        let mut s_id_comp = Vec::with_capacity(nc);
        for i in 0..nc {
            let id = self.ideal[i].properties(t, p_eval)?;
            h_id += x[i] * id.enthalpy;
            cp_id += x[i] * id.cp;
            if x[i] > 0.0 {
                s_id += x[i] * (id.entropy - RGAS * x[i].ln());
            }
            h_id_comp.push(id.enthalpy);
            s_id_comp.push(id.entropy - RGAS * x[i].max(1.0e-100).ln());
        }
        let mut h_tot_dn = Vec::with_capacity(nc);
        let mut s_tot_dn = Vec::with_capacity(nc);
        for i in 0..nc {
            h_tot_dn.push(h_res_dn[i] + h_id_comp[i]);
            s_tot_dn.push(s_res_dn[i] + s_id_comp[i]);
        }

        let mut ln_phi = Vec::with_capacity(nc);
        let mut dlnphi_dt = Vec::with_capacity(nc);
        let mut dlnphi_dp = Vec::with_capacity(nc);
        let mut dlnphi_dn = vec![0.0; nc * nc];
        for i in 0..nc {
            ln_phi.push(h.f_n[i] - ln_z);
            dlnphi_dt.push(h.f_tn[i] + 1.0 / t - v_n_partial[i] * p_t / (RGAS * t));
            dlnphi_dp.push(v_n_partial[i] / (RGAS * t) - 1.0 / p_eval);
            for j in 0..nc {
                let d_unit = h.f_nn[i * nc + j] + 1.0 + p_n[i] * p_n[j] / (RGAS * t * p_v);
                dlnphi_dn[i * nc + j] = d_unit * inv_n;
            }
        }

        let cv = cp_id - RGAS + cv_res;
        let cp = cp_id + cp_res;
        let dp_drho = -p_v * v * v;
        let mw_kg = prepared.molar_mass_mix * 1.0e-3;
        let sound_speed = if dp_drho > 0.0 && cp > 0.0 && cv > 0.0 && mw_kg > 0.0 {
            ((cp / cv) * dp_drho / mw_kg).sqrt()
        } else {
            0.0
        };

        let all_finite = [v, z, z_t, z_p, h_res, s_res, g_res, cp, cv, sound_speed]
            .iter()
            .all(|q| q.is_finite())
            && ln_phi.iter().all(|q| q.is_finite())
            && dlnphi_dt.iter().all(|q| q.is_finite())
            && dlnphi_dp.iter().all(|q| q.is_finite())
            && dlnphi_dn.iter().all(|q| q.is_finite());
        if !all_finite {
            return Err(Error::InvalidInput("non-finite CPA TP thermodynamic state"));
        }

        Ok(CpaTpState {
            volume: v,
            compressibility_factor: CpaDerivatives {
                value: z,
                dt: z_t,
                dp: z_p,
                dn: z_dn,
            },
            specific_volume: CpaDerivatives {
                value: v,
                dt: v_t,
                dp: v_p,
                dn: v_n_partial,
            },
            residual_enthalpy: CpaDerivatives {
                value: h_res,
                dt: h_res_t,
                dp: h_res_p,
                dn: h_res_dn,
            },
            enthalpy: CpaDerivatives {
                value: h_id + h_res,
                dt: cp,
                dp: h_res_p,
                dn: h_tot_dn,
            },
            residual_entropy: CpaDerivatives {
                value: s_res,
                dt: s_res_t,
                dp: s_res_p,
                dn: s_res_dn,
            },
            entropy: CpaDerivatives {
                value: s_id + s_res,
                dt: cp / t,
                dp: -v_t,
                dn: s_tot_dn,
            },
            residual_gibbs: CpaDerivatives {
                value: g_res,
                dt: g_res_t,
                dp: g_res_p,
                dn: g_res_dn,
            },
            ln_fugacity: CpaFugacityDerivatives {
                ln_phi,
                dt: dlnphi_dt,
                dp: dlnphi_dp,
                dn: dlnphi_dn,
            },
            cp,
            cv,
            speed_of_sound: sound_speed,
        })
    }

    /// Evaluate fugacity coefficients and their analytical `(T, P, n)` derivatives.
    pub fn ln_fugacity_derivatives_tp(
        &self,
        temperature: f64,
        pressure: f64,
        moles: &[f64],
        phase: Phase,
    ) -> Result<CpaFugacityDerivatives> {
        Ok(self
            .state_tp(temperature, pressure, moles, phase)?
            .ln_fugacity)
    }
}

fn validate_tvn(
    nc: usize,
    temperature: f64,
    volume: f64,
    moles: &[f64],
) -> Result<(f64, f64, Vec<f64>)> {
    positive(temperature, "temperature")?;
    positive(volume, "volume")?;
    if moles.len() != nc {
        return Err(Error::InvalidInput(
            "the number of moles must match the components of the model",
        ));
    }
    if moles.iter().any(|&v| !v.is_finite() || v < 0.0) {
        return Err(Error::InvalidInput(
            "mole numbers must be finite and non-negative",
        ));
    }
    let total: f64 = moles.iter().copied().sum();
    if !total.is_finite() || total <= 0.0 {
        return Err(Error::InvalidInput(
            "the number of moles must be strictly positive",
        ));
    }
    let v_unit = volume / total;
    if !v_unit.is_finite() || v_unit <= 0.0 {
        return Err(Error::InvalidInput(
            "molar volume must be finite and strictly positive",
        ));
    }
    let composition = moles.iter().map(|&v| v / total).collect();
    Ok((total, v_unit, composition))
}

fn build_sites(components: &[CpaComponent]) -> Vec<AssocSite> {
    let mut sites = Vec::new();
    for (i, comp) in components.iter().enumerate() {
        let n_sites = comp.scheme.num_sites();
        for s in 1..=n_sites {
            let pol = site_polarity(s, comp.scheme);
            sites.push(AssocSite {
                comp_idx: i,
                site_idx: s,
                polarity: pol,
            });
        }
    }
    sites
}

fn build_cpa_assoc(
    components: &[CpaComponent],
    eps_comb_arithmetic: &[bool],
    beta_comb_arithmetic: &[bool],
    kij_eps: &[f64],
    kij_beta: &[f64],
    delta_comb_rule: DeltaCombRule,
) -> Result<AssociationParams> {
    let schemes: Vec<AssocScheme> = components.iter().map(|c| c.scheme).collect();
    let eps: Vec<f64> = components.iter().map(|c| c.eps).collect();
    let beta: Vec<f64> = components.iter().map(|c| c.beta).collect();
    let eps_rules: Vec<AssocCombRule> = eps_comb_arithmetic
        .iter()
        .map(|&ari| {
            if ari {
                AssocCombRule::AriComb
            } else {
                AssocCombRule::GeoComb
            }
        })
        .collect();
    let beta_rules: Vec<AssocCombRule> = beta_comb_arithmetic
        .iter()
        .map(|&ari| {
            if ari {
                AssocCombRule::AriComb
            } else {
                AssocCombRule::GeoComb
            }
        })
        .collect();
    AssociationParams::for_cpa(
        &schemes,
        &eps,
        &beta,
        &eps_rules,
        &beta_rules,
        kij_eps,
        kij_beta,
        delta_comb_rule,
    )
}

/// Evaluates site polarity according to ThermoPack `AssocSchemeUtils::polarity`.
fn site_polarity(site: usize, scheme: AssocScheme) -> i8 {
    match scheme {
        AssocScheme::Scheme1 => -1,
        AssocScheme::Scheme2B => {
            if site == 1 {
                -1
            } else {
                1
            }
        }
        AssocScheme::Scheme2C => {
            if site == 1 {
                0
            } else {
                -1
            }
        }
        AssocScheme::Scheme3B => {
            if site <= 2 {
                1
            } else {
                -1
            }
        }
        AssocScheme::Scheme4B => {
            if site <= 3 {
                1
            } else {
                -1
            }
        }
        AssocScheme::Scheme4C => {
            if site <= 2 {
                -1
            } else {
                1
            }
        }
        AssocScheme::Scheme1ea => 1,
        _ => 0,
    }
}

/// Hard-sphere contact RDF provider for CPA wired to pure component covolumes
/// (`saft_rdf.f90:93-100` and `saft_globals.f90:51`).
struct CpaRdfProvider<'a> {
    model: &'a Cpa,
    v_unit: f64,
    b_assoc_mix: f64,
    eta: f64,
}

impl<'a> CpaRdfProvider<'a> {
    fn new(model: &'a Cpa, v_unit: f64, composition: &[f64]) -> Result<Self> {
        let mut b_assoc_mix = 0.0;
        for (comp, &xi) in model.components.iter().zip(composition.iter()) {
            b_assoc_mix += xi * comp.b;
        }
        let eta = 0.25 * b_assoc_mix / v_unit;
        if model.simplified_rdf {
            if !eta.is_finite() || 1.0 - 1.9 * eta <= 0.0 {
                return Err(Error::InvalidInput(
                    "density exceeds simplified CPA RDF packing limit",
                ));
            }
        } else if !eta.is_finite() || 1.0 - eta <= 0.0 {
            return Err(Error::InvalidInput(
                "density exceeds original CPA RDF packing limit",
            ));
        }
        Ok(Self {
            model,
            v_unit,
            b_assoc_mix,
            eta,
        })
    }

    #[inline]
    fn covol(&self, i: usize, j: usize) -> f64 {
        0.5 * (self.model.components[i].b + self.model.components[j].b)
    }

    #[inline]
    fn g_and_eta_derivs(&self) -> (f64, f64, f64) {
        let eta = self.eta;
        if self.model.simplified_rdf {
            let d1 = 1.0 / (1.0 - 1.9 * eta);
            let d2 = d1 * d1;
            (d1, 1.9 * d2, 2.0 * 1.9 * 1.9 * d2 * d1)
        } else {
            let d1 = 1.0 / (1.0 - eta);
            let d2 = d1 * d1;
            let d3 = d2 * d1;
            let d4 = d2 * d2;
            (
                (1.0 - 0.5 * eta) * d3,
                (2.5 - eta) * d4,
                (9.0 - 3.0 * eta) * d4 * d1,
            )
        }
    }
}

impl AssociationRdfProvider for CpaRdfProvider<'_> {
    fn pair_dependent(&self) -> bool {
        false
    }

    fn rdf_value(&self, i: usize, j: usize) -> Result<AssocRdfValue> {
        let (g, _, _) = self.g_and_eta_derivs();
        Ok(AssocRdfValue {
            g,
            covol: self.covol(i, j),
        })
    }

    fn rdf_first(&self, i: usize, j: usize) -> Result<AssocRdfFirst> {
        let nc = self.model.num_components();
        let (g, g_eta, _) = self.g_and_eta_derivs();
        let inv_v = 1.0 / self.v_unit;
        let eta_v = -0.25 * self.b_assoc_mix * inv_v * inv_v;
        let g_v = g_eta * eta_v;
        let mut g_n = Vec::with_capacity(nc);
        for comp in &self.model.components {
            g_n.push(g_eta * (0.25 * comp.b * inv_v));
        }
        Ok(AssocRdfFirst {
            g,
            g_t: 0.0,
            g_v,
            g_n,
            covol: self.covol(i, j),
            covol_t: 0.0,
        })
    }

    fn rdf_second(&self, i: usize, j: usize) -> Result<AssocRdfSecond> {
        let nc = self.model.num_components();
        let (g, g_eta, g_eta2) = self.g_and_eta_derivs();
        let inv_v = 1.0 / self.v_unit;
        let inv_v2 = inv_v * inv_v;
        let inv_v3 = inv_v2 * inv_v;
        let eta_v = -0.25 * self.b_assoc_mix * inv_v2;
        let eta_vv = 0.5 * self.b_assoc_mix * inv_v3;

        let mut eta_n = Vec::with_capacity(nc);
        let mut moles = Vec::with_capacity(nc);
        let mut volume_moles = Vec::with_capacity(nc);
        for comp in &self.model.components {
            let en = 0.25 * comp.b * inv_v;
            let evn = -0.25 * comp.b * inv_v2;
            eta_n.push(en);
            moles.push(g_eta * en);
            volume_moles.push(g_eta2 * eta_v * en + g_eta * evn);
        }
        let mut moles_second = vec![0.0; nc * nc];
        for r in 0..nc {
            for c in 0..nc {
                moles_second[r * nc + c] = g_eta2 * eta_n[r] * eta_n[c];
            }
        }
        Ok(AssocRdfSecond {
            rdf: RdfDerivatives {
                g,
                temperature: 0.0,
                volume: g_eta * eta_v,
                moles,
                temperature_second: 0.0,
                temperature_volume: 0.0,
                temperature_moles: vec![0.0; nc],
                volume_second: g_eta2 * eta_v * eta_v + g_eta * eta_vv,
                volume_moles,
                moles_second,
            },
            covol: self.covol(i, j),
            covol_t: 0.0,
            covol_tt: 0.0,
        })
    }

    fn rdf_volume_third(
        &self,
        i: usize,
        j: usize,
    ) -> Result<crate::association::AssocRdfVolumeThird> {
        let eta = self.eta;
        let (g, g_eta, g_eta2, g_eta3) = if self.model.simplified_rdf {
            let d1 = 1.0 / (1.0 - 1.9 * eta);
            let d2 = d1 * d1;
            let d3 = d2 * d1;
            let d4 = d2 * d2;
            (
                d1,
                1.9 * d2,
                2.0 * 1.9 * 1.9 * d3,
                6.0 * 1.9 * 1.9 * 1.9 * d4,
            )
        } else {
            let d1 = 1.0 / (1.0 - eta);
            let d2 = d1 * d1;
            let d3 = d2 * d1;
            let d4 = d2 * d2;
            let d5 = d4 * d1;
            let d6 = d3 * d3;
            (
                (1.0 - 0.5 * eta) * d3,
                (2.5 - eta) * d4,
                (9.0 - 3.0 * eta) * d5,
                (42.0 - 12.0 * eta) * d6,
            )
        };
        let inv_v = 1.0 / self.v_unit;
        let inv_v2 = inv_v * inv_v;
        let inv_v3 = inv_v2 * inv_v;
        let eta_v = -eta * inv_v;
        let eta_vv = 2.0 * eta * inv_v2;
        let eta_vvv = -6.0 * eta * inv_v3;
        let g_v = g_eta * eta_v;
        let g_vv = g_eta2 * eta_v * eta_v + g_eta * eta_vv;
        let g_vvv =
            g_eta3 * eta_v * eta_v * eta_v + 3.0 * g_eta2 * eta_v * eta_vv + g_eta * eta_vvv;
        Ok(crate::association::AssocRdfVolumeThird {
            covol: self.covol(i, j),
            g,
            g_v,
            g_vv,
            g_vvv,
        })
    }
}

/// Prepared CPA state for fast analytical evaluations at fixed T and composition.
pub struct PreparedCpa<'a> {
    pub model: &'a Cpa,
    pub temperature: f64,
    pub mole_fractions: Vec<f64>,
    /// Pure component alpha parameters alpha_i(T)
    pub alpha_i: Vec<f64>,
    /// Pure component temperature-dependent energy parameters a_i(T) [Pa * m^6 / mol^2]
    pub a_i: Vec<f64>,
    /// Mixture covolume b_mix [m^3 / mol]
    pub b_mix: f64,
    /// Mixture energy parameter a_mix(T) [Pa * m^6 / mol^2]
    pub a_mix: f64,
    /// Temperature derivative da_mix/dT
    pub da_mix_dt: f64,
    /// Second temperature derivative d2a_mix/dT2
    pub d2a_mix_dt2: f64,
    /// Molar mass of mixture [g / mol]
    pub molar_mass_mix: f64,
    /// Precomputed site interaction matrix: whether site k interacts with site l
    pub interacts: Vec<bool>,
    /// Association energy matrix eps_kl [J / mol]
    pub eps_kl: Vec<f64>,
    /// Association volume matrix beta_kl [-]
    pub beta_kl: Vec<f64>,
    /// Cross-covolume matrix covol_kl [m^3 / mol]
    pub covol_kl: Vec<f64>,
    /// Boltzmann factor matrix exp(eps_kl / (R * T)) - 1.0
    pub boltzmann_factor: Vec<f64>,
    /// Prepared underlying cubic state (VdW / HV1 / HV2 / WS / HVWS).
    cubic_state: PreparedState<'a>,
    /// Pure-component linear covolume average used in the association RDF.
    b_assoc_mix: f64,
}

impl<'a> PreparedCpa<'a> {
    /// Create and prepare a CPA state at temperature T (K) and mole fractions x.
    pub fn new(model: &'a Cpa, temperature: f64, mole_fractions: &[f64]) -> Result<Self> {
        positive(temperature, "temperature")?;
        let nc = model.num_components();
        if mole_fractions.len() != nc || mole_fractions.iter().any(|&v| !v.is_finite() || v < 0.0) {
            return Err(Error::InvalidInput(
                "finite non-negative mole fractions matching number of components required",
            ));
        }

        let sum_x: f64 = mole_fractions.iter().copied().sum();
        if sum_x <= 0.0 || !sum_x.is_finite() {
            return Err(Error::InvalidInput(
                "mole fractions sum must be strictly positive",
            ));
        }
        let x: Vec<f64> = mole_fractions.iter().map(|&xi| xi / sum_x).collect();

        let cubic_state = model.cubic.prepare(temperature, &x)?;
        let (a_mix, da_mix_dt, d2a_mix_dt2) = cubic_state.mixture_a_derivatives();
        let b_mix = cubic_state.eos_covolume();

        let mut alpha_i = Vec::with_capacity(nc);
        let mut a_i = Vec::with_capacity(nc);
        let mut b_assoc_mix = 0.0;
        let mut molar_mass_mix = 0.0;
        for (i, comp) in model.components.iter().enumerate() {
            let alpha_val = model.cubic.alpha(i)?.evaluate(temperature, comp.tc)?.value;
            alpha_i.push(alpha_val);
            a_i.push(model.cubic.pure_a0()[i] * alpha_val);
            b_assoc_mix += x[i] * comp.b;
            molar_mass_mix += x[i] * comp.molar_mass;
        }

        let ns = model.assoc.num_sites;
        let mut interacts = vec![false; ns * ns];
        let mut covol_kl = vec![0.0; ns * ns];
        let mut boltzmann_factor = vec![0.0; ns * ns];
        for k in 0..ns {
            let ic = model.assoc.site_to_comp[k];
            for l in 0..ns {
                let jc = model.assoc.site_to_comp[l];
                let idx = k * ns + l;
                if model.assoc.beta_kl[idx] > 0.0 {
                    interacts[idx] = true;
                    covol_kl[idx] = 0.5 * (model.components[ic].b + model.components[jc].b);
                    let arg = model.assoc.eps_kl[idx] / (RGAS * temperature);
                    boltzmann_factor[idx] = arg.exp_m1();
                }
            }
        }

        Ok(Self {
            model,
            temperature,
            mole_fractions: x,
            alpha_i,
            a_i,
            b_mix,
            a_mix,
            da_mix_dt,
            d2a_mix_dt2,
            molar_mass_mix,
            interacts,
            eps_kl: model.assoc.eps_kl.clone(),
            beta_kl: model.assoc.beta_kl.clone(),
            covol_kl,
            boltzmann_factor,
            cubic_state,
            b_assoc_mix,
        })
    }

    #[inline]
    fn eos_min_molar_volume(&self) -> f64 {
        let cubic_covol = self.cubic_state.eos_covolume();
        let rdf_min = if self.model.simplified_rdf {
            0.475 * self.b_assoc_mix
        } else {
            0.25 * self.b_assoc_mix
        };
        cubic_covol.max(rdf_min)
    }

    #[inline]
    fn eos_molar_volume(&self, v_unit: f64) -> Result<f64> {
        let v_eos = v_unit + self.cubic_state.volume_shift_c();
        positive(v_eos, "EOS molar volume")?;
        Ok(v_eos)
    }

    /// Hard-sphere contact radial distribution function `g(eta)` and its
    /// first and second derivatives with respect to `eta = 0.25 * b_assoc * rho`.
    #[inline]
    pub fn g_rdf(&self, rho: f64) -> (f64, f64, f64) {
        let eta = 0.25 * self.b_assoc_mix * rho;
        if self.model.simplified_rdf {
            let den = 1.0 - 1.9 * eta;
            let d1 = 1.0 / den;
            let d2 = d1 * d1;
            (d1, 1.9 * d2, 2.0 * 1.9 * 1.9 * (d2 * d1))
        } else {
            let om_eta = 1.0 - eta;
            let d1 = 1.0 / om_eta;
            let d2 = d1 * d1;
            let d3 = d2 * d1;
            let d4 = d2 * d2;
            (
                (1.0 - 0.5 * eta) * d3,
                (2.5 - eta) * d4,
                (9.0 - 3.0 * eta) * crate::numerics::ipow(d1, 5),
            )
        }
    }

    /// Solve for non-bonded site fractions `X_k` at density `rho` [mol / m^3].
    pub fn solve_site_fractions(&self, rho: f64) -> Result<Vec<f64>> {
        positive(rho, "density")?;
        if !self.model.assoc.has_sites() {
            return Ok(Vec::new());
        }
        let v_eos = self.eos_molar_volume(1.0 / rho)?;
        let rdf_provider = CpaRdfProvider::new(self.model, v_eos, &self.mole_fractions)?;
        association::solve_for_x_k(
            &self.model.assoc,
            &rdf_provider,
            self.temperature,
            v_eos,
            &self.mole_fractions,
            None,
        )
    }

    fn assoc_helmholtz_unit(&self, v_unit: f64) -> Result<AssociationHelmholtz> {
        let (assoc, _) = self.assoc_helmholtz_unit_with_unshifted_vn(v_unit, false)?;
        Ok(assoc)
    }

    fn assoc_helmholtz_unit_with_unshifted_vn(
        &self,
        v_unit: f64,
        return_unshifted_vn: bool,
    ) -> Result<(AssociationHelmholtz, Vec<f64>)> {
        let v_eos = self.eos_molar_volume(v_unit)?;
        let rdf_provider = CpaRdfProvider::new(self.model, v_eos, &self.mole_fractions)?;
        let mut assoc = association::assoc_helmholtz_all(
            &self.model.assoc,
            &rdf_provider,
            self.temperature,
            v_eos,
            &self.mole_fractions,
        )?;
        let gvn_unshifted = if return_unshifted_vn {
            assoc.f_vn.clone()
        } else {
            Vec::new()
        };
        // Apply Peneloux chain rule for F^assoc(T, V + C(T, n), n) when volume
        // translation is enabled (matching `src/single_phase.f90:TV_CalcFres` +
        // `src/volume_shift.f90:vshift_F_terms`; the ideal `N ln(V/(V+C))` piece
        // is already included in `cubic_state.residual_helmholtz_tv_unit`).
        if let Some(tr) = self.cubic_state.translation() {
            let nc = self.model.num_components();
            let (ct, ctt) = (tr.ct, tr.ctt);
            let (gv, gtv, gvv) = (assoc.f_v, assoc.f_tv, assoc.f_vv);
            let gvn = if return_unshifted_vn {
                &gvn_unshifted
            } else {
                &assoc.f_vn.clone()
            };
            for i in 0..nc {
                let ci = tr.components[i].value;
                let cit = tr.components[i].dt;
                for j in 0..nc {
                    let cj = tr.components[j].value;
                    assoc.f_nn[i * nc + j] += gvn[i] * cj + gvn[j] * ci + gvv * ci * cj;
                }
                assoc.f_n[i] += gv * ci;
                assoc.f_vn[i] += gvv * ci;
                assoc.f_tn[i] += gtv * ci + gvn[i] * ct + gvv * ci * ct + gv * cit;
            }
            if ct != 0.0 || ctt != 0.0 {
                assoc.f_tt += 2.0 * gtv * ct + gvv * ct * ct + gv * ctt;
                assoc.f_tv += gvv * ct;
                assoc.f_t += gv * ct;
            }
        }
        Ok((assoc, gvn_unshifted))
    }

    /// Evaluate the 10-block reduced residual Helmholtz energy on a unit-mole
    /// basis (`N = 1`, molar volume `v_unit [m^3/mol]`).
    pub fn residual_helmholtz_tv_unit(&self, v_unit: f64) -> Result<CpaHelmholtz> {
        let cubic = self.cubic_state.residual_helmholtz_tv_unit(v_unit)?;
        if !self.model.assoc.has_sites() {
            return Ok(CpaHelmholtz {
                f: cubic.f,
                f_t: cubic.f_t,
                f_v: cubic.f_v,
                f_n: cubic.f_n,
                f_tt: cubic.f_tt,
                f_tv: cubic.f_tv,
                f_tn: cubic.f_tn,
                f_vv: cubic.f_vv,
                f_vn: cubic.f_vn,
                f_nn: cubic.f_nn,
                x_k: Vec::new(),
            });
        }
        let assoc = self.assoc_helmholtz_unit(v_unit)?;
        let nc = self.model.num_components();
        let mut f_n = cubic.f_n;
        let mut f_tn = cubic.f_tn;
        let mut f_vn = cubic.f_vn;
        let mut f_nn = cubic.f_nn;
        for i in 0..nc {
            f_n[i] += assoc.f_n[i];
            f_tn[i] += assoc.f_tn[i];
            f_vn[i] += assoc.f_vn[i];
        }
        for k in 0..(nc * nc) {
            f_nn[k] += assoc.f_nn[k];
        }
        Ok(CpaHelmholtz {
            f: cubic.f + assoc.f,
            f_t: cubic.f_t + assoc.f_t,
            f_v: cubic.f_v + assoc.f_v,
            f_n,
            f_tt: cubic.f_tt + assoc.f_tt,
            f_tv: cubic.f_tv + assoc.f_tv,
            f_tn,
            f_vv: cubic.f_vv + assoc.f_vv,
            f_vn,
            f_nn,
            x_k: assoc.x_k,
        })
    }

    /// Evaluate the 10-block reduced residual Helmholtz energy together with
    /// cancellation-free EOS-coordinate pressure derivatives `(P, P_V, P_T, P_n)`
    /// on a unit-mole basis (`N = 1`, molar volume `v_unit [m^3/mol]`).
    fn residual_helmholtz_and_pressure_unit(
        &self,
        v_unit: f64,
        need_p_n: bool,
    ) -> Result<(CpaHelmholtz, f64, f64, f64, Vec<f64>)> {
        let (cubic, mut cp) = self
            .cubic_state
            .residual_helmholtz_and_pressure_tv_unit(v_unit, need_p_n)?;
        if !self.model.assoc.has_sites() {
            return Ok((
                CpaHelmholtz {
                    f: cubic.f,
                    f_t: cubic.f_t,
                    f_v: cubic.f_v,
                    f_n: cubic.f_n,
                    f_tt: cubic.f_tt,
                    f_tv: cubic.f_tv,
                    f_tn: cubic.f_tn,
                    f_vv: cubic.f_vv,
                    f_vn: cubic.f_vn,
                    f_nn: cubic.f_nn,
                    x_k: Vec::new(),
                },
                cp.p,
                cp.p_v,
                cp.p_t,
                cp.p_n,
            ));
        }
        let rt = RGAS * self.temperature;
        let (assoc, gvn_unshifted) =
            self.assoc_helmholtz_unit_with_unshifted_vn(v_unit, need_p_n)?;
        let nc = self.model.num_components();
        let mut f_n = cubic.f_n;
        let mut f_tn = cubic.f_tn;
        let mut f_vn = cubic.f_vn;
        let mut f_nn = cubic.f_nn;
        for i in 0..nc {
            f_n[i] += assoc.f_n[i];
            f_tn[i] += assoc.f_tn[i];
            f_vn[i] += assoc.f_vn[i];
        }
        for k in 0..(nc * nc) {
            f_nn[k] += assoc.f_nn[k];
        }
        let p_v_assoc = -rt * assoc.f_vv;
        cp.p -= rt * assoc.f_v;
        cp.p_v += p_v_assoc;
        cp.p_t -= RGAS * assoc.f_v + rt * assoc.f_tv;
        if need_p_n {
            // Separate the association pressure's extensive scaling term
            // (-p_v_assoc * v_unit) from composition and translation deviations
            // using Euler's theorem (sum_k x_k g_vn[k] = -v_eos * g_vv) on the
            // unshifted EOS derivative g_vn, avoiding c - c cancellation when
            // v_unit ~ ulp(c).
            let gvn_avg: f64 = self
                .mole_fractions
                .iter()
                .zip(gvn_unshifted.iter())
                .map(|(&xi, &gvni)| xi * gvni)
                .sum();
            let tr = self.cubic_state.translation();
            let c_mix = tr.map_or(0.0, |t| t.c);
            for (i, dst) in cp.p_n.iter_mut().enumerate() {
                let ci = tr.map_or(0.0, |t| t.components[i].value);
                *dst += -p_v_assoc * v_unit + p_v_assoc * (ci - c_mix)
                    - rt * (gvn_unshifted[i] - gvn_avg);
            }
        }
        Ok((
            CpaHelmholtz {
                f: cubic.f + assoc.f,
                f_t: cubic.f_t + assoc.f_t,
                f_v: cubic.f_v + assoc.f_v,
                f_n,
                f_tt: cubic.f_tt + assoc.f_tt,
                f_tv: cubic.f_tv + assoc.f_tv,
                f_tn,
                f_vv: cubic.f_vv + assoc.f_vv,
                f_vn,
                f_nn,
                x_k: assoc.x_k,
            },
            cp.p,
            cp.p_v,
            cp.p_t,
            cp.p_n,
        ))
    }

    /// Residual Helmholtz energy terms `(a_cubic, a_assoc, a_res)` at molar
    /// density `rho` [mol / m^3].
    pub fn helmholtz_terms(&self, rho: f64) -> Result<(f64, f64, f64)> {
        positive(rho, "density")?;
        let v_unit = 1.0 / rho;
        let cubic = self.cubic_state.residual_helmholtz_tv_unit(v_unit)?;
        let a_assoc = if self.model.assoc.has_sites() {
            let v_eos = self.eos_molar_volume(v_unit)?;
            let rdf_provider = CpaRdfProvider::new(self.model, v_eos, &self.mole_fractions)?;
            let (f_assoc, _) = association::assoc_helmholtz_value(
                &self.model.assoc,
                &rdf_provider,
                self.temperature,
                v_eos,
                &self.mole_fractions,
            )?;
            f_assoc
        } else {
            0.0
        };
        Ok((cubic.f, a_assoc, cubic.f + a_assoc))
    }

    /// Exact analytical pressure and derivatives at molar volume `v_unit` [m^3 / mol].
    fn pressure_and_derivatives_unit(&self, v_unit: f64) -> Result<CpaPressureJet> {
        positive(v_unit, "molar volume")?;
        let t = self.temperature;
        let rt = RGAS * t;

        let (mut f, mut p, mut dp_dv, mut dp_dt) =
            self.cubic_state.cubic_pressure_and_helmholtz_unit(v_unit)?;

        if self.model.assoc.has_sites() {
            let v_eos = self.eos_molar_volume(v_unit)?;
            let rdf_provider = CpaRdfProvider::new(self.model, v_eos, &self.mole_fractions)?;
            let assoc = association::assoc_helmholtz_pressure_jet(
                &self.model.assoc,
                &rdf_provider,
                t,
                v_eos,
                &self.mole_fractions,
            )?;
            let ct = self.cubic_state.translation().map_or(0.0, |tr| tr.ct);
            f += assoc.f;
            p -= rt * assoc.f_v;
            dp_dv -= rt * assoc.f_vv;
            dp_dt -= RGAS * assoc.f_v + rt * (assoc.f_tv + assoc.f_vv * ct);
        }

        let z = p * v_unit / rt;
        let dp_drho = -dp_dv * (v_unit * v_unit);

        Ok(CpaPressureJet {
            pressure: p,
            compressibility: z,
            residual_helmholtz: f,
            dp_drho,
            dp_dv,
            dp_dt,
        })
    }

    /// Exact analytical pressure and derivatives at density `rho` [mol / m^3].
    pub fn pressure_and_derivatives(&self, rho: f64) -> Result<CpaPressureJet> {
        positive(rho, "density")?;
        self.pressure_and_derivatives_unit(1.0 / rho)
    }

    /// Exact analytical fugacity coefficients `ln(phi_i)` at density `rho` [mol / m^3].
    pub fn fugacity_coefficients(&self, rho: f64, z: f64) -> Result<Vec<f64>> {
        positive(rho, "density")?;
        positive(z, "compressibility factor")?;
        let v_unit = 1.0 / rho;
        let cubic = self.cubic_state.residual_helmholtz_tv_unit(v_unit)?;
        let mut f_n = cubic.f_n;
        if self.model.assoc.has_sites() {
            let v_eos = self.eos_molar_volume(v_unit)?;
            let rdf_provider = CpaRdfProvider::new(self.model, v_eos, &self.mole_fractions)?;
            let assoc = association::assoc_helmholtz_first(
                &self.model.assoc,
                &rdf_provider,
                self.temperature,
                v_eos,
                &self.mole_fractions,
            )?;
            if let Some(tr) = self.cubic_state.translation() {
                for (i, dst) in f_n.iter_mut().enumerate() {
                    *dst += assoc.f_n[i] + assoc.f_v * tr.components[i].value;
                }
            } else {
                for (dst, src) in f_n.iter_mut().zip(assoc.f_n.iter()) {
                    *dst += *src;
                }
            }
        }
        let ln_z = z.ln();
        Ok(f_n.into_iter().map(|fni| fni - ln_z).collect())
    }

    /// Complete analytical thermodynamic state properties at density `rho` [mol / m^3].
    pub fn state(&self, rho: f64) -> Result<CpaState> {
        positive(rho, "density")?;
        let v_unit = 1.0 / rho;
        let t = self.temperature;
        let rt = RGAS * t;
        let (h, p, dp_dv, dp_dt, _) = self.residual_helmholtz_and_pressure_unit(v_unit, false)?;
        let z = p / (rho * rt);
        let dp_drho = -dp_dv / (rho * rho);

        let u_res = -RGAS * t * t * h.f_t;
        let h_res = u_res + rt * (z - 1.0);
        let ln_z = if z > 0.0 { z.ln() } else { f64::NAN };
        let s_res = -RGAS * (t * h.f_t + h.f) + RGAS * ln_z;
        let a_res_energy = rt * h.f;
        let g_res = h_res - t * s_res;
        let cv_res = -RGAS * (2.0 * t * h.f_t + t * t * h.f_tt);

        let mut cp_id = 0.0;
        let mut h_id = 0.0;
        let mut s_id_tv = 0.0;
        let p_ref = 100_000.0;
        for i in 0..self.model.components.len() {
            let id_props = self.model.ideal[i].properties(t, p_ref)?;
            let xi = self.mole_fractions[i];
            cp_id += xi * id_props.cp;
            h_id += xi * id_props.enthalpy;
            let mix_term = if xi > 0.0 { xi * xi.ln() } else { 0.0 };
            s_id_tv += xi * id_props.entropy - RGAS * mix_term;
        }
        s_id_tv -= RGAS * (rho * rt / p_ref).ln();
        // Total entropy: S_total = S_ideal(T, V) + S_res_TV = S_ideal(T, P) + S_res_TP
        let s_total = s_id_tv - RGAS * (t * h.f_t + h.f);

        let cv_total = cp_id - RGAS + cv_res;
        let cp_total = cv_total - t * (dp_dt * dp_dt) / dp_dv;
        let gamma = cp_total / cv_total;
        let mw_kg = self.molar_mass_mix * 1.0e-3;
        let sound_speed = if dp_drho > 0.0 && gamma > 0.0 && mw_kg > 0.0 {
            (gamma * dp_drho / mw_kg).sqrt()
        } else {
            0.0
        };

        let ln_phi = h.f_n.iter().map(|&fni| fni - ln_z).collect();

        Ok(CpaState {
            pressure: p,
            compressibility: z,
            residual_helmholtz: h.f,
            u_residual: u_res,
            h_residual: h_res,
            s_residual: s_res,
            a_residual: a_res_energy,
            g_residual: g_res,
            h_total: h_id + h_res,
            s_total,
            cv_residual: cv_res,
            cv_total,
            cp_total,
            sound_speed,
            ln_phi,
        })
    }

    /// Single-phase volume root for a specified pressure and phase.
    ///
    /// Considers only physically positive (`V > 0`, `V + C > V_eos_min`),
    /// positive-pressure (`P > 0`), pressure-closing, mechanically stable
    /// (`dP/dV < 0`) roots. When only one valid stable root exists at
    /// `(T, P, x)` (for example, subcooled liquid water at 280 K and 500 kPa),
    /// that sole root is returned for `Phase::Liquid`, `Phase::Vapor`, and
    /// `Phase::MinimumGibbs`.
    pub fn volume(&self, pressure_target: f64, phase: Phase) -> Result<f64> {
        positive(pressure_target, "pressure target")?;
        let eos_min = self.eos_min_molar_volume();
        let c_shift = self.cubic_state.volume_shift_c();
        let physical_boundary_active = c_shift >= eos_min;
        let v_eos_pole = eos_min.max(c_shift);
        let v_pole = (eos_min - c_shift).max(0.0);
        // At the physical boundary, the next EOS volume above the shift
        // is both positive in physical volume and strictly above the EOS pole.
        let v_min = if physical_boundary_active {
            c_shift.next_up() - c_shift
        } else {
            (eos_min * (1.0 + 1.0e-12) - c_shift).max(4.0 * f64::EPSILON * v_eos_pole.max(1.0e-30))
        };

        // Shared validation rule applied on every volume exit: positive domain,
        // positive evaluated pressure, mechanical stability, conditioning-aware
        // relative pressure closure (never exceeding 1e-6 relative error), and
        // an interior-root check whenever the physical V > 0 boundary is active
        // so clipped boundary iterates for roots outside V > 0 are rejected.
        let is_valid_root = |v: f64, jet: &CpaPressureJet| -> bool {
            let v_eos = v + c_shift;
            if !v.is_finite()
                || v <= 0.0
                || !v_eos.is_finite()
                || v_eos <= eos_min
                || !jet.pressure.is_finite()
                || jet.pressure <= 0.0
                || !jet.dp_dv.is_finite()
                || jet.dp_dv >= 0.0
            {
                return false;
            }
            if physical_boundary_active {
                if v <= v_min * (1.0 + 1.0e-12) && jet.pressure < pressure_target {
                    return false;
                }
                let v_pred = v - (jet.pressure - pressure_target) / jet.dp_dv;
                if !v_pred.is_finite() || v_pred <= 0.0 || (v_pred + c_shift) <= c_shift {
                    return false;
                }
            }
            let v_scale = v.abs().max(v_eos.abs());
            let cond_floor = 64.0 * f64::EPSILON * (jet.dp_dv.abs() * v_scale).max(pressure_target);
            let accept_tol = (1.0e-7 * pressure_target)
                .max(cond_floor)
                .min(1.0e-6 * pressure_target);
            (jet.pressure - pressure_target).abs() <= accept_tol
        };

        let solve_from = |mut v: f64, is_liquid: bool| -> Result<f64> {
            let tight_tol = 1.0e-12 * pressure_target;
            let mut jet = self.pressure_and_derivatives_unit(v)?;
            let mut spinodal_bounces = 0usize;
            for _ in 0..80 {
                let diff = jet.pressure - pressure_target;
                if diff.abs() <= tight_tol && is_valid_root(v, &jet) {
                    return Ok(v);
                }
                if !jet.dp_dv.is_finite() || jet.dp_dv == 0.0 {
                    break;
                }
                if physical_boundary_active
                    && is_liquid
                    && v <= v_min * (1.0 + 1.0e-12)
                    && jet.dp_dv < 0.0
                    && diff < 0.0
                {
                    break;
                }
                let dv = -diff / jet.dp_dv;
                let v_eos = v + c_shift;
                let v_scale = v.abs().max(v_eos.abs());
                let step_floor = if physical_boundary_active {
                    0.25 * (v_eos.next_up() - v_eos)
                } else {
                    4.0 * f64::EPSILON * v_scale
                };
                if dv.abs() <= step_floor {
                    break;
                }
                let mut step = if is_liquid {
                    dv.clamp(-0.5 * (v - v_pole).max(v), 0.5 * v_scale)
                } else {
                    dv.clamp(-0.5 * v, 0.8 * v)
                };
                if v + step <= v_min {
                    step = if physical_boundary_active && v <= 2.0 * v_min {
                        v_min - v
                    } else {
                        0.5 * (v_min - v)
                    };
                }
                let cand = (v + step).max(v_min);
                if cand == v {
                    break;
                }
                let cand_jet = self.pressure_and_derivatives_unit(cand)?;
                if (cand_jet.pressure - pressure_target).abs() > diff.abs()
                    && (jet.dp_dv > 0.0 || cand_jet.dp_dv > 0.0)
                {
                    spinodal_bounces += 1;
                    let max_bounces = if is_liquid { 6 } else { 4 };
                    if spinodal_bounces >= max_bounces {
                        break;
                    }
                    // Push out of spinodal region towards the requested branch
                    v = if is_liquid {
                        (v_min + 0.5 * (v - v_min)).max(v_min)
                    } else {
                        (v * 1.5).max(v_min)
                    };
                    jet = self.pressure_and_derivatives_unit(v)?;
                } else {
                    v = cand;
                    jet = cand_jet;
                }
            }
            if is_valid_root(v, &jet) {
                Ok(v)
            } else {
                Err(Error::NotConverged("CPA volume root"))
            }
        };

        let v_eos_lo = if physical_boundary_active {
            c_shift.next_up()
        } else {
            (eos_min * (1.0 + 1.0e-12)).max(c_shift + v_min)
        };
        let v_eos_hi = ((RGAS * self.temperature / pressure_target).max(v_eos_lo * 100.0)) * 4.0;

        // Bracket in EOS volume coordinates `v_eos` respecting both `v_eos > eos_min`
        // and `v = v_eos - c_shift >= v_min > 0`, then refine with safeguarded
        // Newton-bisection in physical volume `v`.
        let bracket_root_range = |eos_start: f64,
                                  eos_end: f64,
                                  prefer_liquid: bool|
         -> Option<f64> {
            if !(eos_start.is_finite() && eos_end.is_finite() && eos_end > eos_start) {
                return None;
            }
            let ln_lo = eos_start.ln();
            let ln_hi = eos_end.ln();
            let steps = 32usize;
            let eval_eos = |v_eos: f64| -> Option<(f64, CpaPressureJet)> {
                let v = (v_eos - c_shift).max(v_min);
                let jet = self.pressure_and_derivatives_unit(v).ok()?;
                Some((v, jet))
            };

            let mut bracket: Option<(f64, CpaPressureJet, f64, CpaPressureJet)> = None;
            if prefer_liquid {
                let (mut prev_v, mut prev_jet) = eval_eos(eos_start)?;
                let mut prev_f = prev_jet.pressure - pressure_target;
                for k in 1..=steps {
                    let frac = k as f64 / steps as f64;
                    let cur_eos = (ln_lo + frac * (ln_hi - ln_lo)).exp();
                    let Some((cur_v, cur_jet)) = eval_eos(cur_eos) else {
                        continue;
                    };
                    let cur_f = cur_jet.pressure - pressure_target;
                    if prev_f.is_finite() && cur_f.is_finite() && prev_f >= 0.0 && cur_f <= 0.0 {
                        bracket = Some((prev_v, prev_jet, cur_v, cur_jet));
                        break;
                    }
                    prev_v = cur_v;
                    prev_jet = cur_jet;
                    prev_f = cur_f;
                }
            } else {
                // Scan downward from high volume so a vapor root (or the absence
                // of one) is found without unnecessary extra work.
                let (mut hi_v, mut hi_jet) = eval_eos(eos_end)?;
                let mut hi_f = hi_jet.pressure - pressure_target;
                for k in (0..steps).rev() {
                    let lo_eos = if k == 0 {
                        // A log/exp round trip can skip a representable endpoint.
                        eos_start
                    } else {
                        let frac = k as f64 / steps as f64;
                        (ln_lo + frac * (ln_hi - ln_lo)).exp()
                    };
                    let Some((lo_v, lo_jet)) = eval_eos(lo_eos) else {
                        continue;
                    };
                    let lo_f = lo_jet.pressure - pressure_target;
                    if lo_f.is_finite() && hi_f.is_finite() && lo_f >= 0.0 && hi_f <= 0.0 {
                        bracket = Some((lo_v, lo_jet, hi_v, hi_jet));
                        break;
                    }
                    hi_v = lo_v;
                    hi_jet = lo_jet;
                    hi_f = lo_f;
                }
            }

            let (mut a, mut jet_a, mut b, mut jet_b) = bracket?;
            let tight_tol = 1.0e-12 * pressure_target;
            if (jet_a.pressure - pressure_target).abs() <= tight_tol && is_valid_root(a, &jet_a) {
                return Some(a);
            }
            if (jet_b.pressure - pressure_target).abs() <= tight_tol && is_valid_root(b, &jet_b) {
                return Some(b);
            }

            let (mut cur_v, mut cur_jet) = if (jet_a.pressure - pressure_target).abs()
                <= (jet_b.pressure - pressure_target).abs()
            {
                (a, jet_a)
            } else {
                (b, jet_b)
            };

            for _ in 0..80 {
                let f = cur_jet.pressure - pressure_target;
                if f.abs() <= tight_tol && is_valid_root(cur_v, &cur_jet) {
                    return Some(cur_v);
                }
                let v_eos = cur_v + c_shift;
                let v_scale = cur_v.abs().max(v_eos.abs());
                let bracket_floor = if physical_boundary_active {
                    0.5 * (v_eos.next_up() - v_eos)
                } else {
                    4.0 * f64::EPSILON * v_scale
                };
                if (b - a) <= bracket_floor {
                    break;
                }
                let mut next = if cur_jet.dp_dv.is_finite() && cur_jet.dp_dv < 0.0 {
                    let cand = cur_v - f / cur_jet.dp_dv;
                    if cand.is_finite() && cand > a && cand < b {
                        cand
                    } else if a > 0.0 && b / a > 16.0 {
                        (a * b).sqrt()
                    } else {
                        0.5 * (a + b)
                    }
                } else if a > 0.0 && b / a > 16.0 {
                    (a * b).sqrt()
                } else {
                    0.5 * (a + b)
                };
                if next <= a || next >= b {
                    next = 0.5 * (a + b);
                }
                if next <= a || next >= b {
                    break;
                }
                let jet = self.pressure_and_derivatives_unit(next).ok()?;
                let fn_val = jet.pressure - pressure_target;
                if fn_val > 0.0 {
                    a = next;
                    jet_a = jet;
                } else {
                    b = next;
                    jet_b = jet;
                }
                cur_v = next;
                cur_jet = jet;
            }
            if is_valid_root(cur_v, &cur_jet) {
                return Some(cur_v);
            }
            if is_valid_root(a, &jet_a) {
                return Some(a);
            }
            if is_valid_root(b, &jet_b) {
                return Some(b);
            }
            None
        };

        let v_liq_0 = if eos_min * 1.12 > c_shift {
            (eos_min * 1.12 - c_shift).max(v_min * 1.01)
        } else if let Ok(jet_lo) = self.pressure_and_derivatives_unit(v_min)
            && jet_lo.dp_dv < 0.0
        {
            if jet_lo.pressure > pressure_target {
                let step = -(jet_lo.pressure - pressure_target) / jet_lo.dp_dv;
                if step.is_finite() && step > 0.0 {
                    (v_min + step).min((v_eos_hi - c_shift).max(v_min * 2.0))
                } else {
                    (1.0e-6 * v_eos_pole).max(v_min * 10.0)
                }
            } else {
                v_min
            }
        } else {
            (1.0e-6 * v_eos_pole).max(v_min * 10.0)
        };
        let v_vap_0 = (RGAS * self.temperature / pressure_target - c_shift).max(v_min * 2.0);
        let find_liquid = || {
            solve_from(v_liq_0, true)
                .ok()
                .or_else(|| bracket_root_range(v_eos_lo, v_eos_hi, true))
        };
        let find_vapor = || {
            solve_from(v_vap_0, false)
                .ok()
                .or_else(|| bracket_root_range(v_eos_lo, v_eos_hi, false))
        };

        let canonicalize = |v: f64| -> f64 {
            if physical_boundary_active && v < c_shift {
                let v_canon = (v + c_shift) - c_shift;
                if v_canon > 0.0 && (v_canon + c_shift) > eos_min {
                    return v_canon;
                }
            }
            v
        };

        match phase {
            Phase::Vapor => find_vapor()
                .or_else(find_liquid)
                .map(canonicalize)
                .ok_or(Error::NotConverged("CPA volume root")),
            Phase::Liquid => find_liquid()
                .or_else(find_vapor)
                .map(canonicalize)
                .ok_or(Error::NotConverged("CPA volume root")),
            Phase::MinimumGibbs => {
                let liq_direct = solve_from(v_liq_0, true).ok();
                let vap_direct = solve_from(v_vap_0, false).ok();
                let (liq, vap) = match (liq_direct, vap_direct) {
                    (Some(vl), Some(vv)) => (Some(vl), Some(vv)),
                    (Some(vl), None) => {
                        let vv = bracket_root_range((vl + c_shift) * 1.05, v_eos_hi, false);
                        (Some(vl), vv)
                    }
                    (None, Some(vv)) => {
                        let vl = bracket_root_range(v_eos_lo, (vv + c_shift) * 0.95, true);
                        (vl, Some(vv))
                    }
                    (None, None) => (
                        bracket_root_range(v_eos_lo, v_eos_hi, true),
                        bracket_root_range(v_eos_lo, v_eos_hi, false),
                    ),
                };
                match (liq, vap) {
                    (Some(vl), Some(vv)) => {
                        if (vl - vv).abs() <= 1.0e-7 * vl.max(vv) {
                            return Ok(canonicalize(vl));
                        }
                        let st_l = self.state(1.0 / vl)?;
                        let st_v = self.state(1.0 / vv)?;
                        if st_l.g_residual <= st_v.g_residual {
                            Ok(canonicalize(vl))
                        } else {
                            Ok(canonicalize(vv))
                        }
                    }
                    (Some(v), None) | (None, Some(v)) => Ok(canonicalize(v)),
                    (None, None) => Err(Error::NotConverged("CPA volume root")),
                }
            }
        }
    }

    /// Pure fluid saturation pressure and coexistence volumes at temperature T (K).
    ///
    /// If `temperature` differs from the temperature at which `self` was
    /// prepared, evaluates a fresh prepared state at `temperature` so the
    /// returned coexistence state always corresponds to `temperature`.
    pub fn saturation_pressure(&self, temperature: f64) -> Result<CpaSaturation> {
        positive(temperature, "temperature")?;
        if self.model.num_components() != 1 {
            return Err(Error::InvalidInput(
                "saturation calculation requires pure fluid",
            ));
        }
        if (temperature - self.temperature).abs() > 1.0e-12 * self.temperature.max(1.0) {
            let target = PreparedCpa::new(self.model, temperature, &self.mole_fractions)?;
            return target.saturation_pressure(temperature);
        }

        let comp = self.model.cubic.components()[0];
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

        for _ in 0..80 {
            let vl = self.volume(p, Phase::Liquid)?;
            let vv = self.volume(p, Phase::Vapor)?;

            if (vl - vv).abs() < 1.0e-6 * vl {
                return Err(Error::NotConverged(
                    "liquid and vapor roots converged to identical state",
                ));
            }

            let jet_l = self.pressure_and_derivatives(1.0 / vl)?;
            let jet_v = self.pressure_and_derivatives(1.0 / vv)?;

            let phi_l = self.fugacity_coefficients(1.0 / vl, jet_l.compressibility)?[0];
            let phi_v = self.fugacity_coefficients(1.0 / vv, jet_v.compressibility)?[0];

            let delta_phi = phi_l - phi_v;
            if delta_phi.abs() < 1.0e-10 {
                return Ok(CpaSaturation {
                    temperature,
                    pressure: p,
                    liquid_volume: vl,
                    vapor_volume: vv,
                });
            }

            let d_delta_dp = (vl - vv) / (RGAS * temperature);
            let mut dp = -delta_phi / d_delta_dp;
            dp = dp.clamp(-0.3 * p, 0.5 * p);
            p += dp;
            if p <= 1.0e-2 {
                p = 1.0e-2;
            }
        }

        Err(Error::NotConverged(
            "saturation pressure failed to converge",
        ))
    }
}
