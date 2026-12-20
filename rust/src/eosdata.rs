//! Equation-of-state identifiers, descriptors, and ThermoPack engine constants.
//!
//! Ported from `src/eosdata.f90` and `src/thermopack_constants.f90`.
//! Copyright thermotools and Contributors. Apache-2.0.

use crate::{Error, FlashPhase, Phase, Result};

/// Top-level equation-of-state family index matching `eosdata.f90`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum EosFamily {
    /// Cubic equations of state (`eosCubic = 1`).
    Cubic = 1,
    /// Lee-Kesler corresponding states (`eosLK = 2`).
    LeeKesler = 2,
    /// Extended corresponding states principle (`eosCSP = 3`).
    ExtCsp = 3,
    /// Cubic Plus Association (`eosCPA = 4`).
    Cpa = 4,
    /// Perturbed-Chain SAFT family (`eosPC_SAFT = 5`).
    PcSaft = 5,
    /// Single-component multiparameter equations of state (`eos_single = 6`).
    SingleComponent = 6,
    /// Perturbation theory models (`eosPT = 7`).
    PerturbationTheory = 7,
    /// PeTS equation of state (`eosPeTS = 8`).
    Pets = 8,
    /// Ideal mixture of NIST multiparameter EOS (`meosNist_mix = 9`).
    MultiparameterIdealMixture = 9,
    /// Ideal-gas mixture EOS (`eos_ideal = 10`).
    Ideal = 10,
}

impl EosFamily {
    /// Source integer family code (`eos_idx`).
    #[inline]
    pub const fn code(self) -> i32 {
        self as i32
    }

    /// Whether this family is classified as a SAFT-type EOS by `eosdata::isSAFTEOS`.
    #[inline]
    pub const fn is_saft(self) -> bool {
        matches!(
            self,
            Self::Cpa | Self::PcSaft | Self::PerturbationTheory | Self::Pets
        )
    }
}

/// Specific equation-of-state sub-index matching all 28 entries of `eosdata::eos_label_db`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum EosId {
    /// Soave-Redlich-Kwong (`cbSRK = 11`).
    Srk = 11,
    /// Peng-Robinson (`cbPR = 12`).
    Pr = 12,
    /// van der Waals (`cbVdW = 13`).
    Vdw = 13,
    /// Schmidt-Wensel (`cbSW = 14`).
    Sw = 14,
    /// Patel-Teja (`cbPT = 15`).
    Pt = 15,
    /// Lee-Kesler (`eosLK = 2`).
    Lk = 2,
    /// Extended CSP with SRK shape factor (`cspSRK = 31`).
    CspSrk = 31,
    /// Extended CSP with PR shape factor (`cspPR = 32`).
    CspPr = 32,
    /// CPA-SRK (`cpaSRK = 41`).
    CpaSrk = 41,
    /// CPA-PR (`cpaPR = 42`).
    CpaPr = 42,
    /// Simplified PC-SAFT (`eosSPC_SAFT = 51`).
    SpcSaft = 51,
    /// Original PC-SAFT (`eosOPC_SAFT = 52`).
    PcSaft = 52,
    /// Polar PC-SAFT (`eosPCP_SAFT = 53`).
    PcpSaft = 53,
    /// Simplified polar PC-SAFT (`eosSPCP_SAFT = 54`).
    SpcpSaft = 54,
    /// Bender / MBWR-19 (`meosMbwr19 = 611`).
    Mbwr19 = 611,
    /// Younglove-Ely / MBWR-32 (`meosMbwr32 = 612`).
    Mbwr32 = 612,
    /// NIST multiparameter EOS (`meosNist = 62`).
    NistMeos = 62,
    /// Full Lennard-Jones multiparameter EOS (`meosLJ = 63`).
    LjMeos = 63,
    /// Truncated-shifted Lennard-Jones multiparameter EOS (`meosLJTS = 64`).
    LjtsMeos = 64,
    /// SAFT-VR Mie (`eosSAFT_VR_MIE = 71`).
    SaftVrMie = 71,
    /// LJS Barker-Henderson (`eosLJS_BH = 721`).
    LjsBh = 721,
    /// LJS Weeks-Chandler-Andersen (`eosLJS_WCA = 722`).
    LjsWca = 722,
    /// LJS van Westen UV (`eosLJS_UV = 723`).
    LjsUv = 723,
    /// LJS van Westen UF (`eosLJS_UF = 724`).
    LjsUf = 724,
    /// LJ van Westen UF (`eosLJ_UF = 731`).
    LjUf = 731,
    /// PeTS equation of state (`eosPeTS = 8`).
    Pets = 8,
    /// Ideal mixture of NIST multiparameter EOS (`meosNist_mix = 9`).
    NistMeosMix = 9,
    /// Ideal-gas mixture EOS (`eos_ideal = 10`).
    Ideal = 10,
}

impl EosId {
    /// Source integer sub-index (`eos_subidx`).
    #[inline]
    pub const fn code(self) -> i32 {
        self as i32
    }

    /// Descriptor metadata from `EOS_DESCRIPTORS`.
    pub fn descriptor(self) -> &'static EosDescriptor {
        EOS_DESCRIPTORS
            .iter()
            .find(|d| d.id == self)
            .expect("every EosId has an entry in EOS_DESCRIPTORS")
    }

    /// Parent EOS family (`eos_idx`).
    #[inline]
    pub fn family(self) -> EosFamily {
        self.descriptor().family
    }

    /// Canonical short label matching `eosdata::eos_label_db%short_label`.
    #[inline]
    pub fn short_label(self) -> &'static str {
        self.descriptor().short_label
    }

    /// Descriptive label matching `eosdata::eos_label_db%label`.
    #[inline]
    pub fn label(self) -> &'static str {
        self.descriptor().label
    }

    /// Whether ThermoPack allocates a cubic SRK fallback EOS for initial guesses.
    #[inline]
    pub fn need_alternative_eos(self) -> bool {
        self.descriptor().need_alternative_eos
    }

    /// Matches `eosdata::isSRKEOS`.
    #[inline]
    pub const fn is_srk(self) -> bool {
        matches!(self, Self::Srk | Self::CspSrk | Self::CpaSrk)
    }

    /// Matches `eosdata::isPREOS`.
    #[inline]
    pub const fn is_pr(self) -> bool {
        matches!(self, Self::Pr | Self::CspPr | Self::CpaPr)
    }

    /// Matches `eosdata::isSAFTEOS`.
    #[inline]
    pub fn is_saft(self) -> bool {
        self.family().is_saft()
    }
}

/// Static EOS descriptor row mirroring `eosdata::eos_label_mapping`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EosDescriptor {
    pub family: EosFamily,
    pub id: EosId,
    pub short_label: &'static str,
    pub label: &'static str,
    pub need_alternative_eos: bool,
}

/// All 28 equation-of-state descriptors from `eosdata::eos_label_db`.
pub const EOS_DESCRIPTORS: &[EosDescriptor] = &[
    EosDescriptor {
        family: EosFamily::Cubic,
        id: EosId::Srk,
        short_label: "SRK",
        label: "Soave Redlich Kwong",
        need_alternative_eos: false,
    },
    EosDescriptor {
        family: EosFamily::Cubic,
        id: EosId::Pr,
        short_label: "PR",
        label: "Peng-Robinson",
        need_alternative_eos: false,
    },
    EosDescriptor {
        family: EosFamily::Cubic,
        id: EosId::Vdw,
        short_label: "VDW",
        label: "van der Waals",
        need_alternative_eos: false,
    },
    EosDescriptor {
        family: EosFamily::Cubic,
        id: EosId::Sw,
        short_label: "SW",
        label: "Schmidt-Wensel",
        need_alternative_eos: false,
    },
    EosDescriptor {
        family: EosFamily::Cubic,
        id: EosId::Pt,
        short_label: "PT",
        label: "Patel-Teja",
        need_alternative_eos: false,
    },
    EosDescriptor {
        family: EosFamily::LeeKesler,
        id: EosId::Lk,
        short_label: "LK",
        label: "Lee-Kesler",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::ExtCsp,
        id: EosId::CspSrk,
        short_label: "CSP-SRK",
        label: "Corrensponding state priciple with SRK scaling",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::ExtCsp,
        id: EosId::CspPr,
        short_label: "CSP-PR",
        label: "Corrensponding state priciple with PR scaling",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::Cpa,
        id: EosId::CpaSrk,
        short_label: "CPA-SRK",
        label: "Cubic Pluss Association Soave Redlich Kwong",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::Cpa,
        id: EosId::CpaPr,
        short_label: "CPA-PR",
        label: "Cubic Pluss Association Peng Robinson",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::PcSaft,
        id: EosId::SpcSaft,
        short_label: "sPC-SAFT",
        label: "Simplified Perturbed Chain SAFT",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::PcSaft,
        id: EosId::PcSaft,
        short_label: "PC-SAFT",
        label: "Perturbed Chain SAFT",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::PcSaft,
        id: EosId::SpcpSaft,
        short_label: "sPCP-SAFT",
        label: "Simplified Perturbed Chain Polar SAFT",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::PcSaft,
        id: EosId::PcpSaft,
        short_label: "PCP-SAFT",
        label: "Perturbed Chain Polar SAFT",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::SingleComponent,
        id: EosId::Mbwr19,
        short_label: "MBWR19",
        label: "Modified Benedict-Webb-Rubin. Bender 1970.",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::SingleComponent,
        id: EosId::Mbwr32,
        short_label: "MBWR32",
        label: "Modified Benedict-Webb-Rubin. Younglove and Ely 1987",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::SingleComponent,
        id: EosId::NistMeos,
        short_label: "NIST_MEOS",
        label: "Multiparameter EoS on NIST-like form",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::SingleComponent,
        id: EosId::LjMeos,
        short_label: "LJ_MEOS",
        label: "Multiparameter EoS for LJ",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::SingleComponent,
        id: EosId::LjtsMeos,
        short_label: "LJTS_MEOS",
        label: "Multiparameter EoS for LJTS",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::PerturbationTheory,
        id: EosId::SaftVrMie,
        short_label: "SAFT-VR-MIE",
        label: "SAFT for variable range Mie potentials",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::PerturbationTheory,
        id: EosId::LjsBh,
        short_label: "LJS-BH",
        label: "LJs equation of state using BH perturbation theory",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::PerturbationTheory,
        id: EosId::LjsWca,
        short_label: "LJS-WCA",
        label: "LJs equation of state using WCA perturbation theory",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::PerturbationTheory,
        id: EosId::LjsUv,
        short_label: "LJS-UV",
        label: "LJs equation of state using UV perturbation theory",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::PerturbationTheory,
        id: EosId::LjsUf,
        short_label: "LJS-UF",
        label: "LJs equation of state using UF perturbation theory",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::PerturbationTheory,
        id: EosId::LjUf,
        short_label: "LJ-UF",
        label: "LJ equation of state using UF perturbation theory",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::Pets,
        id: EosId::Pets,
        short_label: "PETS",
        label: "PeTS equation of state for LJTS at 2.5*sigma",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::MultiparameterIdealMixture,
        id: EosId::NistMeosMix,
        short_label: "NIST_MEOS_MIX",
        label: "Ideal mixture of NIST multiparameter EOS",
        need_alternative_eos: true,
    },
    EosDescriptor {
        family: EosFamily::Ideal,
        id: EosId::Ideal,
        short_label: "IDEAL",
        label: "Ideal mixture EOS",
        need_alternative_eos: false,
    },
];

/// Case-insensitive lookup matching `eosdata::get_eos_db_idx` / `get_eos_index`.
pub fn lookup_eos_descriptor(short_label: &str) -> Option<&'static EosDescriptor> {
    let trimmed = short_label.trim();
    EOS_DESCRIPTORS
        .iter()
        .find(|d| d.short_label.eq_ignore_ascii_case(trimmed))
}

/// Lookup an EOS descriptor by source integer sub-index (`eosdata::get_eos_short_label_from_subidx`).
pub fn eos_descriptor_from_sub_id(sub_id: i32) -> Option<&'static EosDescriptor> {
    EOS_DESCRIPTORS.iter().find(|d| d.id.code() == sub_id)
}

/// Matches `eosdata::isSRKEOS`.
#[inline]
pub const fn is_srk_eos(sub_id: i32) -> bool {
    sub_id == EosId::Srk.code() || sub_id == EosId::CspSrk.code() || sub_id == EosId::CpaSrk.code()
}

/// Matches `eosdata::isPREOS`.
#[inline]
pub const fn is_pr_eos(sub_id: i32) -> bool {
    sub_id == EosId::Pr.code() || sub_id == EosId::CspPr.code() || sub_id == EosId::CpaPr.code()
}

/// Matches `eosdata::isSAFTEOS`.
#[inline]
pub const fn is_saft_eos(eos_idx: i32) -> bool {
    eos_idx == EosFamily::Cpa.code()
        || eos_idx == EosFamily::PcSaft.code()
        || eos_idx == EosFamily::PerturbationTheory.code()
        || eos_idx == EosFamily::Pets.code()
}

/// Contribution selector matching `PROP_OVERALL`, `PROP_RESIDUAL`, `PROP_IDEAL` in `thermopack_constants.f90`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum PropertyContribution {
    /// Combined ideal + residual contribution (`PROP_OVERALL = 0`).
    #[default]
    Overall = 0,
    /// Residual contribution only (`PROP_RESIDUAL = 1`).
    Residual = 1,
    /// Ideal-gas contribution only (`PROP_IDEAL = 2`).
    Ideal = 2,
}

impl PropertyContribution {
    /// Source integer code.
    #[inline]
    pub const fn code(self) -> i32 {
        self as i32
    }

    /// Whether the residual part is included.
    #[inline]
    pub const fn includes_residual(self) -> bool {
        !matches!(self, Self::Ideal)
    }

    /// Whether the ideal-gas part is included.
    #[inline]
    pub const fn includes_ideal(self) -> bool {
        !matches!(self, Self::Residual)
    }
}

/// Undefined single-phase liquid/vapor discrimination rule (`thermopack_constants.f90`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum PhaseDiscriminationMethod {
    /// Compare compressibility factor against pseudocritical `Zpc` (`PSEUDO_CRIT_ZFAC = 1`).
    PseudoCritZfac = 1,
    /// Compare molar volume against pseudocritical `vpc` (`PSEUDO_CRIT_MOLAR_VOLUME = 2`, default).
    #[default]
    PseudoCritMolarVolume = 2,
    /// Compare molar volume to linear covolume ratio `v / b < vb_ratio` (`VOLUME_COVOLUME_RATIO = 3`).
    VolumeCovolumeRatio = 3,
}

impl PhaseDiscriminationMethod {
    /// Source integer code.
    #[inline]
    pub const fn code(self) -> i32 {
        self as i32
    }

    /// Convert a source integer code into a typed discrimination method.
    pub fn from_code(code: i32) -> Result<Self> {
        match code {
            1 => Ok(Self::PseudoCritZfac),
            2 => Ok(Self::PseudoCritMolarVolume),
            3 => Ok(Self::VolumeCovolumeRatio),
            _ => Err(Error::InvalidInput(
                "unknown liquid/vapor discrimination method",
            )),
        }
    }
}

/// Liquid-phase polarity selector for Wilson K-value offsets (`thermopack_constants.f90`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum LiquidType {
    /// Non-water hydrocarbon liquid (`NONWATER = -1`).
    NonWater = -1,
    /// Aqueous liquid (`WATER = -2`).
    Water = -2,
    /// Standard liquid without polarity offset (`STDLIQ = -3`).
    #[default]
    Standard = -3,
}

impl LiquidType {
    /// Source integer code.
    #[inline]
    pub const fn code(self) -> i32 {
        self as i32
    }
}

/// Full ThermoPack phase flag matching `thermopack_constants.f90`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum PhaseFlag {
    /// Two-phase fluid (`TWOPH = 0`).
    TwoPhase = 0,
    /// Liquid phase (`LIQPH = 1`).
    Liquid = 1,
    /// Vapor phase (`VAPPH = 2`).
    Vapor = 2,
    /// Minimum-Gibbs root selection (`MINGIBBSPH = 3`).
    MinimumGibbs = 3,
    /// Single supercritical/indistinguishable fluid phase (`SINGLEPH = 4`).
    Single = 4,
    /// Solid phase (`SOLIDPH = 5`).
    Solid = 5,
    /// Fake/unphysical phase flag (`FAKEPH = 6`).
    Fake = 6,
    /// Vapor-solid two-phase (`VAPSOLPH = 7`).
    VaporSolid = 7,
}

impl PhaseFlag {
    /// Source integer code.
    #[inline]
    pub const fn code(self) -> i32 {
        self as i32
    }

    /// Convert a source integer code into a typed `PhaseFlag`.
    pub fn from_code(code: i32) -> Result<Self> {
        match code {
            0 => Ok(Self::TwoPhase),
            1 => Ok(Self::Liquid),
            2 => Ok(Self::Vapor),
            3 => Ok(Self::MinimumGibbs),
            4 => Ok(Self::Single),
            5 => Ok(Self::Solid),
            6 => Ok(Self::Fake),
            7 => Ok(Self::VaporSolid),
            _ => Err(Error::InvalidInput("unknown ThermoPack phase flag")),
        }
    }

    /// Canonical name matching `thermopack_constants::phaseIntToName`.
    pub const fn name(self) -> &'static str {
        match self {
            Self::TwoPhase => "TWOPH",
            Self::Liquid => "LIQPH",
            Self::Vapor => "VAPPH",
            Self::MinimumGibbs => "MINGIBBSPH",
            Self::Single => "SINGLEPH",
            Self::Solid => "SOLIDPH",
            Self::Fake => "FAKEPH",
            Self::VaporSolid => "VAPSOLPH",
        }
    }

    /// Convert a single-phase fluid flag into `Phase` (`SINGLEPH` maps to `Phase::Liquid`, matching `eos.f90`).
    pub fn to_fluid_phase(self) -> Result<Phase> {
        match self {
            Self::Liquid | Self::Single => Ok(Phase::Liquid),
            Self::Vapor => Ok(Phase::Vapor),
            Self::MinimumGibbs => Ok(Phase::MinimumGibbs),
            _ => Err(Error::InvalidInput(
                "phase flag does not represent a single fluid phase",
            )),
        }
    }
}

impl From<Phase> for PhaseFlag {
    fn from(phase: Phase) -> Self {
        match phase {
            Phase::Liquid => Self::Liquid,
            Phase::Vapor => Self::Vapor,
            Phase::MinimumGibbs => Self::MinimumGibbs,
        }
    }
}

impl From<FlashPhase> for PhaseFlag {
    fn from(phase: FlashPhase) -> Self {
        match phase {
            FlashPhase::TwoPhase => Self::TwoPhase,
            FlashPhase::Liquid => Self::Liquid,
            FlashPhase::Vapor => Self::Vapor,
            FlashPhase::Single => Self::Single,
        }
    }
}
