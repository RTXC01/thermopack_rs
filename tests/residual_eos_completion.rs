//! PR 8 residual-EOS family completion qualification tests:
//! - Live exact-source Fortran differential parity replay (`tests/fixtures/residual_eos_completion.csv`).
//! - Three-parameter cubics (`SW`, `PT`) independent FD, Euler, pseudo-component & error checks.
//! - Non-`DEFAULT` multiparameter reference states (`IIR`, `NBP`, `ASHRAE`, `IDGAS`, `TRIPLE_POINT`).
//! - `MultiparameterIdealMixture` total calorics, full mole derivatives, TV `Fideal`, and TV `Fres` boundary.
//! - MBWR flashes (`TP`, `PH`, `PS`, `UV`, `SV`), response, sound, `find_extremum`, `stable_density`,
//!   and exhaustive 65-record legacy metadata audit.
//! - PeTS inherited SAFT hooks (`dispersion_tvn`, `hard_sphere_tvn`, `alpha_vdw`, `de_broglie_wavelength`,
//!   capped `pair_potential`), response, sound, and higher density/volume derivatives.
//! - Analytic `F_VVV` (`fres_vvv_tv` and `pressure_tv().d2p_dv2`) across all 13 TV-capable EOS families
//!   and fail-closed `Error::Unsupported` boundaries (`LJ-UV`, `LeeKesler`, `NIST_MEOS_MIX`).

use std::collections::HashSet;
use std::path::PathBuf;
use thermopack_rs::{
    Cubic, CubicInitOptions, CubicKind, Error, FlashPhase, Mbwr, MbwrFluid, MbwrKind,
    MbwrMetadataStatus, MeosReferenceState, Multiparameter, MultiparameterIdealMixture,
    PETS_ALPHA_VDW, Pets, Phase, PropertyContribution, R, ThermoInitOptions, ThermoModel,
    lookup_eos_descriptor, mbwr_records,
};

#[derive(Debug, Clone)]
struct FixtureRow {
    case_id: String,
    category: String,
    values: Vec<f64>,
}

const EXPECTED_CATEGORIES: &[(&str, &str)] = &[
    ("EOSDATA", "EOSDATA"),
    ("CUBIC3_TP", "CUBIC3_TP"),
    ("CUBIC3_TV", "CUBIC3_TV"),
    ("PETS_SAFT_HOOKS", "PETS_SAFT_HOOKS"),
    ("MBWR_COMPLETION", "MBWR_COMPLETION"),
    ("MEOS_MIX_COMPLETION", "MEOS_MIX_COMPLETION"),
];

const EXPECTED_FIXTURE_CASE_COUNT: usize = 32;

fn parse_fixture_str(raw: &str, expected_count: Option<usize>) -> Result<Vec<FixtureRow>, String> {
    let mut lines = raw.lines();
    let header = lines.next().ok_or("empty fixture")?;
    if header.trim() != "case_id;category;tag;values" {
        return Err(format!("unexpected header: {header:?}"));
    }
    let mut seen = HashSet::new();
    let mut rows = Vec::new();
    for (idx, line) in lines.enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let parts: Vec<&str> = trimmed.split(';').collect();
        if parts.len() != 4 {
            return Err(format!(
                "line {}: expected 4 columns, got {}",
                idx + 2,
                parts.len()
            ));
        }
        let (case_id, category, tag, vals_str) = (parts[0], parts[1], parts[2], parts[3]);
        if !seen.insert(case_id.to_owned()) {
            return Err(format!("duplicate case_id: {case_id}"));
        }
        let expected_tag = EXPECTED_CATEGORIES
            .iter()
            .find(|(c, _)| *c == category)
            .map(|(_, t)| *t)
            .ok_or_else(|| format!("unknown category: {category}"))?;
        if tag != expected_tag {
            return Err(format!("{case_id}: tag mismatch ({tag} != {expected_tag})"));
        }
        let mut values = Vec::new();
        for tok in vals_str.split(',') {
            let v: f64 = tok
                .trim()
                .parse()
                .map_err(|_| format!("{case_id}: unparseable float {tok:?}"))?;
            if !v.is_finite() {
                return Err(format!("{case_id}: non-finite value {tok:?}"));
            }
            values.push(v);
        }
        if values.is_empty() {
            return Err(format!("{case_id}: empty values"));
        }
        rows.push(FixtureRow {
            case_id: case_id.to_owned(),
            category: category.to_owned(),
            values,
        });
    }
    if let Some(exp) = expected_count
        && rows.len() != exp
    {
        return Err(format!("expected {exp} rows, got {}", rows.len()));
    }
    Ok(rows)
}

fn load_fixture() -> Vec<FixtureRow> {
    let path = std::env::var_os("RESIDUAL_EOS_COMPLETION_FIXTURE")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/residual_eos_completion.csv")
        });
    let raw = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("failed to read fixture {}: {e}", path.display()));
    parse_fixture_str(&raw, Some(EXPECTED_FIXTURE_CASE_COUNT))
        .unwrap_or_else(|e| panic!("fixture validation failed: {e}"))
}

fn assert_close(ctx: &str, actual: f64, expected: f64, rtol: f64, atol: f64) {
    assert!(
        actual.is_finite() && expected.is_finite(),
        "{ctx}: non-finite actual={actual:?} expected={expected:?}"
    );
    let diff = (actual - expected).abs();
    let tol = atol.max(rtol * expected.abs().max(actual.abs()));
    assert!(
        diff <= tol,
        "{ctx}: actual={actual:.16e} expected={expected:.16e} diff={diff:.3e} tol={tol:.3e}"
    );
}

fn parse_phase(code: i32) -> Phase {
    match code {
        1 => Phase::Liquid,
        2 => Phase::Vapor,
        3 => Phase::MinimumGibbs,
        other => panic!("unexpected phase code {other}"),
    }
}

fn parse_csv_f64(s: &str) -> Vec<f64> {
    s.split(',').map(|x| x.parse::<f64>().unwrap()).collect()
}

#[test]
fn fixture_manifest_rejects_corrupted_inputs() {
    assert!(parse_fixture_str("", None).is_err());
    assert!(parse_fixture_str("wrong;header;here;now\n", None).is_err());
    assert!(
        parse_fixture_str(
            "case_id;category;tag;values\nc1;UNKNOWN;EOSDATA;1,2\n",
            None
        )
        .is_err()
    );
    assert!(
        parse_fixture_str("case_id;category;tag;values\nc1;EOSDATA;BADTAG;1,2\n", None).is_err()
    );
    assert!(
        parse_fixture_str(
            "case_id;category;tag;values\nc1;EOSDATA;EOSDATA;1,NaN\n",
            None
        )
        .is_err()
    );
    assert!(
        parse_fixture_str(
            "case_id;category;tag;values\nc1;EOSDATA;EOSDATA;1\nc1;EOSDATA;EOSDATA;1\n",
            None
        )
        .is_err()
    );
    assert!(
        parse_fixture_str(
            "case_id;category;tag;values\nc1;EOSDATA;EOSDATA;1\n",
            Some(2)
        )
        .is_err()
    );
}

#[test]
fn exact_source_residual_eos_completion() {
    let rows = load_fixture();
    for row in &rows {
        let toks: Vec<&str> = row.case_id.split('|').collect();
        match row.category.as_str() {
            "EOSDATA" => {
                let label = toks[1];
                let desc = lookup_eos_descriptor(label).expect("descriptor must exist");
                assert_eq!(desc.family.code(), row.values[0] as i32, "{label} eos_idx");
                assert_eq!(desc.id.code(), row.values[1] as i32, "{label} eos_subidx");
                assert_eq!(
                    thermopack_rs::is_srk_eos(desc.id.code()),
                    row.values[2] != 0.0,
                    "{label} is_srk"
                );
                assert_eq!(
                    thermopack_rs::is_pr_eos(desc.id.code()),
                    row.values[3] != 0.0,
                    "{label} is_pr"
                );
                assert_eq!(
                    thermopack_rs::is_saft_eos(desc.family.code()),
                    row.values[4] != 0.0,
                    "{label} is_saft"
                );
            }
            "CUBIC3_TP" => {
                // cubic3_tp|submode|eos|comps|alpha|phase|t|p|z
                let (submode, eos, comps, alpha) = (toks[1], toks[2], toks[3], toks[4]);
                let phase = parse_phase(toks[5].parse().unwrap());
                let t: f64 = toks[6].parse().unwrap();
                let p: f64 = toks[7].parse().unwrap();
                let z = parse_csv_f64(toks[8]);
                let nc = z.len();

                let model = match submode {
                    "thermo" => {
                        let mut opts = ThermoInitOptions::new(eos, comps);
                        opts.mixing = "VDW";
                        opts.alpha = alpha;
                        ThermoModel::init_thermo(opts).unwrap()
                    }
                    "pseudo" => {
                        let tcs = [190.564, 580.0];
                        let pcs = [4.5992e6, 2.4e6];
                        let acfs = [0.01142, 0.38];
                        let mws = [16.043, 128.0];
                        ThermoModel::init_cubic_pseudo(comps, eos, &tcs, &pcs, &acfs, Some(&mws))
                            .unwrap()
                    }
                    _ => {
                        let opts = CubicInitOptions {
                            mixing: "VDW",
                            alpha,
                            ..CubicInitOptions::default()
                        };
                        ThermoModel::init_cubic(comps, eos, opts).unwrap()
                    }
                };

                let vol = model.specific_volume(t, p, &z, phase).unwrap();
                let zf = model.zfac(t, p, &z, phase).unwrap();
                let th = model.thermo(t, p, &z, phase).unwrap();
                let h = model.enthalpy(t, p, &z, phase, false).unwrap();
                let hr = model.enthalpy(t, p, &z, phase, true).unwrap();
                let s = model.entropy(t, p, &z, phase, false).unwrap();
                let sr = model.entropy(t, p, &z, phase, true).unwrap();
                let gr = model.residual_gibbs(t, p, &z, phase).unwrap();
                let pc = model.pseudo(&z).unwrap();
                let sos = model.single_phase_speed_of_sound(t, p, &z, phase).unwrap();

                let r = &row.values;
                let id = &row.case_id;
                assert_close(&format!("{id} v"), vol.value, r[0], 1e-11, 1e-15);
                assert_close(&format!("{id} dvdt"), vol.dt, r[1], 1e-10, 1e-14);
                assert_close(&format!("{id} dvdp"), vol.dp, r[2], 1e-10, 1e-18);
                assert_close(&format!("{id} z"), zf.value, r[3], 1e-11, 1e-14);
                assert_close(&format!("{id} dzdt"), zf.dt, r[4], 1e-10, 1e-14);
                assert_close(&format!("{id} dzdp"), zf.dp, r[5], 1e-10, 1e-18);
                assert_close(&format!("{id} h"), h.value, r[6], 1e-11, 1e-8);
                assert_close(&format!("{id} dhdt"), h.dt, r[7], 1e-10, 1e-9);
                assert_close(&format!("{id} dhdp"), h.dp, r[8], 1e-10, 1e-13);
                assert_close(&format!("{id} hr"), hr.value, r[9], 1e-11, 1e-8);
                assert_close(&format!("{id} dhrdt"), hr.dt, r[10], 1e-10, 1e-9);
                assert_close(&format!("{id} dhrdp"), hr.dp, r[11], 1e-10, 1e-13);
                assert_close(&format!("{id} s"), s.value, r[12], 1e-11, 1e-10);
                assert_close(&format!("{id} dsdt"), s.dt, r[13], 1e-10, 1e-11);
                assert_close(&format!("{id} dsdp"), s.dp, r[14], 1e-10, 1e-15);
                assert_close(&format!("{id} sr"), sr.value, r[15], 1e-11, 1e-10);
                assert_close(&format!("{id} dsrdt"), sr.dt, r[16], 1e-10, 1e-11);
                assert_close(&format!("{id} dsrdp"), sr.dp, r[17], 1e-10, 1e-15);
                assert_close(&format!("{id} gr"), gr.value, r[18], 1e-11, 1e-8);
                assert_close(&format!("{id} dgrdt"), gr.dt, r[19], 1e-10, 1e-9);
                assert_close(&format!("{id} dgrdp"), gr.dp, r[20], 1e-10, 1e-13);
                // Note: Fortran src/cubic.f90:1094-1098 has a placeholder ("! for now") that
                // uses component 1's (omegaA, omegaB, zcrit) for PT mixtures instead of the
                // mixture's (m1, m2) critical point. Compare against Fortran for SW and pure PT,
                // and verify exact (dP/dV)==0, (d^2P/dV^2)==0 for multi-component PT.
                if eos == "SW" || nc == 1 {
                    assert_close(&format!("{id} tpc"), pc.temperature, r[21], 1e-11, 1e-11);
                    assert_close(&format!("{id} ppc"), pc.pressure, r[22], 1e-11, 1e-7);
                    assert_close(
                        &format!("{id} zpc"),
                        pc.compressibility,
                        r[23],
                        1e-11,
                        1e-13,
                    );
                    assert_close(&format!("{id} vpc"), pc.volume, r[24], 1e-11, 1e-14);
                } else {
                    let p_pc = model
                        .pressure_tv(pc.temperature, pc.volume, &z, PropertyContribution::Overall)
                        .unwrap();
                    assert_close(
                        &format!("{id} PT pc P"),
                        p_pc.pressure,
                        pc.pressure,
                        1e-11,
                        1e-4,
                    );
                    assert_close(&format!("{id} PT pc dP/dV==0"), p_pc.dp_dv, 0.0, 1e-9, 1e-2);
                    assert_close(
                        &format!("{id} PT pc d2P/dV2==0"),
                        p_pc.d2p_dv2.unwrap(),
                        0.0,
                        1e-7,
                        1e4,
                    );
                }
                assert_close(&format!("{id} sos"), sos, r[25], 1e-10, 1e-9);

                let mut off = 26;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} ln_phi[{i}]"),
                        th.ln_phi[i],
                        r[off + i],
                        1e-11,
                        1e-13,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} dlnphi_dt[{i}]"),
                        th.dlnphi_dt[i],
                        r[off + i],
                        1e-10,
                        1e-13,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} dlnphi_dp[{i}]"),
                        th.dlnphi_dp[i],
                        r[off + i],
                        1e-10,
                        1e-16,
                    );
                }
                off += nc;
                for i in 0..nc {
                    for j in 0..nc {
                        assert_close(
                            &format!("{id} dlnphi_dn[{i},{j}]"),
                            th.dlnphi_dn[i * nc + j],
                            r[off + i * nc + j],
                            1e-10,
                            1e-12,
                        );
                    }
                }
                off += nc * nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} dv_dn[{i}]"),
                        vol.dn[i],
                        r[off + i],
                        1e-10,
                        1e-14,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} dh_dn[{i}]"),
                        h.dn[i],
                        r[off + i],
                        1e-10,
                        1e-8,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} ds_dn[{i}]"),
                        s.dn[i],
                        r[off + i],
                        1e-10,
                        1e-10,
                    );
                }
            }
            "CUBIC3_TV" => {
                // cubic3_tv|eos|comps|alpha|t|v|n
                let (eos, comps, alpha) = (toks[1], toks[2], toks[3]);
                let t: f64 = toks[4].parse().unwrap();
                let v: f64 = toks[5].parse().unwrap();
                let n = parse_csv_f64(toks[6]);
                let nc = n.len();
                let opts = CubicInitOptions {
                    mixing: "VDW",
                    alpha,
                    ..CubicInitOptions::default()
                };
                let model = ThermoModel::init_cubic(comps, eos, opts).unwrap();
                let f = model.fres_tv(t, v, &n).unwrap();
                let p = model
                    .pressure_tv(t, v, &n, PropertyContribution::Overall)
                    .unwrap();
                let u = model
                    .internal_energy_tv(t, v, &n, PropertyContribution::Overall)
                    .unwrap();
                let a = model
                    .free_energy_tv(t, v, &n, PropertyContribution::Overall)
                    .unwrap();
                let s = model
                    .entropy_tv(t, v, &n, PropertyContribution::Overall)
                    .unwrap();
                let h = model
                    .enthalpy_tv(t, v, &n, PropertyContribution::Overall)
                    .unwrap();
                let (b_vir, c_vir) = model.virial_coefficients(t, &n).unwrap();
                let sos_tv = model.speed_of_sound_tv(t, v, &n).unwrap();

                let r = &row.values;
                let id = &row.case_id;
                assert_close(&format!("{id} F"), f.f, r[0], 1e-11, 1e-13);
                assert_close(&format!("{id} F_T"), f.f_t, r[1], 1e-11, 1e-13);
                assert_close(&format!("{id} F_V"), f.f_v, r[2], 1e-11, 1e-11);
                assert_close(&format!("{id} F_TT"), f.f_tt, r[3], 1e-10, 1e-13);
                assert_close(&format!("{id} F_TV"), f.f_tv, r[4], 1e-10, 1e-11);
                assert_close(&format!("{id} F_VV"), f.f_vv, r[5], 1e-10, 1e-9);
                assert_close(&format!("{id} P"), p.pressure, r[6], 1e-11, 1e-6);
                assert_close(&format!("{id} dP/dV"), p.dp_dv, r[7], 1e-10, 1e-5);
                assert_close(&format!("{id} dP/dT"), p.dp_dt, r[8], 1e-10, 1e-7);
                assert_close(
                    &format!("{id} d2P/dV2"),
                    p.d2p_dv2.expect("cubic d2p_dv2"),
                    r[9],
                    1e-10,
                    1e-3,
                );
                assert_close(&format!("{id} U"), u.value, r[10], 1e-11, 1e-8);
                assert_close(&format!("{id} A"), a.value, r[11], 1e-11, 1e-8);
                assert_close(&format!("{id} S"), s.value, r[12], 1e-11, 1e-10);
                assert_close(&format!("{id} H"), h.value, r[13], 1e-11, 1e-8);
                // Fortran eostv::virial_coefficients evaluates F_V and F_VV at finite V=1e7,
                // losing ~5 digits in B_vir (1/V - 1/(V-b)) and suffering catastrophic
                // cancellation in C_vir (matching tests/thermo_model_engine.rs:1221-1245).
                assert_close(&format!("{id} B_vir"), b_vir, r[14], 1e-4, 1e-8);
                let _ = r[15];
                assert!(c_vir.is_finite());
                assert_close(&format!("{id} sos_tv"), sos_tv, r[16], 1e-10, 1e-9);

                let mut off = 17;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} F_n[{i}]"),
                        f.f_n[i],
                        r[off + i],
                        1e-11,
                        1e-13,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} F_Tn[{i}]"),
                        f.f_tn[i],
                        r[off + i],
                        1e-10,
                        1e-13,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} F_Vn[{i}]"),
                        f.f_vn[i],
                        r[off + i],
                        1e-10,
                        1e-10,
                    );
                }
                off += nc;
                for i in 0..nc {
                    for j in 0..nc {
                        assert_close(
                            &format!("{id} F_nn[{i},{j}]"),
                            f.f_nn[i * nc + j],
                            r[off + i * nc + j],
                            1e-10,
                            1e-12,
                        );
                    }
                }
            }
            "PETS_SAFT_HOOKS" => {
                // pets_hooks|kind|t|v|p|beta_v|moles
                let t: f64 = toks[2].parse().unwrap();
                let v: f64 = toks[3].parse().unwrap();
                let p_in: f64 = toks[4].parse().unwrap();
                let beta_v: f64 = toks[5].parse().unwrap();
                let moles: f64 = toks[6].parse().unwrap();

                let pets = Pets::new().unwrap();
                let disp = pets.dispersion_tvn(t, v, moles).unwrap();
                let hs = pets.hard_sphere_tvn(t, v, moles).unwrap();
                let alpha_vdw = Pets::alpha_vdw();
                let lambda = pets.de_broglie_wavelength(t).unwrap();
                let (tc_est, vc_est) = pets.estimated_critical_parameters();

                let r = &row.values;
                let id = &row.case_id;
                let disp_arr = [
                    disp.value, disp.dt, disp.dv, disp.dn, disp.dtt, disp.dtv, disp.dvv, disp.dtn,
                    disp.dvn, disp.dnn,
                ];
                let hs_arr = [
                    hs.value, hs.dt, hs.dv, hs.dn, hs.dtt, hs.dtv, hs.dvv, hs.dtn, hs.dvn, hs.dnn,
                ];
                for (k, &val) in disp_arr.iter().enumerate() {
                    assert_close(&format!("{id} disp[{k}]"), val, r[k], 1e-12, 1e-13);
                }
                for (k, &val) in hs_arr.iter().enumerate() {
                    assert_close(&format!("{id} hs[{k}]"), val, r[10 + k], 1e-12, 1e-13);
                }
                assert_close(&format!("{id} alpha_vdw"), alpha_vdw, r[20], 1e-14, 1e-15);
                assert_close(&format!("{id} de_broglie"), lambda, r[21], 1e-13, 1e-24);
                assert_close(&format!("{id} tc_est"), tc_est, r[22], 1e-13, 1e-13);
                assert_close(&format!("{id} vc_est"), vc_est, r[23], 1e-13, 1e-18);

                let p_ref = r[24];
                let sos_ref = r[25];
                let flash = if beta_v < 0.0 {
                    assert_close(&format!("{id} p_in"), p_in, p_ref, 1e-14, 1e-14);
                    pets.tp_flash(t, p_ref).unwrap()
                } else {
                    let fl = pets.saturated_flash(t, beta_v).unwrap();
                    assert_close(&format!("{id} psat"), fl.pressure, p_ref, 1e-7, 1e-4);
                    fl
                };
                let sos_base = pets.baseline_equilibrium_speed_of_sound(&flash).unwrap();
                let sos_phys = pets.equilibrium_speed_of_sound(&flash).unwrap();
                assert_close(&format!("{id} sos_base"), sos_base, sos_ref, 1e-5, 1e-4);
                assert_close(&format!("{id} sos_phys"), sos_phys, sos_ref, 1e-5, 1e-4);

                let (sigma, _) = pets.parameters();
                let r_arr = [
                    0.50 * sigma,
                    0.90 * sigma,
                    1.15 * sigma,
                    2.00 * sigma,
                    2.60 * sigma,
                ];
                let mut pot_def = [0.0; 5];
                let mut force_def = [0.0; 5];
                pets.pair_potential_into(&r_arr, None, &mut pot_def, Some(&mut force_def))
                    .unwrap();
                let mut pot_cap = [0.0; 5];
                let mut force_cap = [0.0; 5];
                pets.pair_potential_into(&r_arr, Some(10.0), &mut pot_cap, Some(&mut force_cap))
                    .unwrap();
                for k in 0..5 {
                    assert_close(
                        &format!("{id} pot_def[{k}]"),
                        pot_def[k],
                        r[26 + k],
                        1e-12,
                        1e-12,
                    );
                    assert_close(
                        &format!("{id} force_def[{k}]"),
                        force_def[k],
                        r[31 + k],
                        1e-12,
                        1e-6,
                    );
                    assert_close(
                        &format!("{id} pot_cap[{k}]"),
                        pot_cap[k],
                        r[36 + k],
                        1e-12,
                        1e-12,
                    );
                    assert_close(
                        &format!("{id} force_cap[{k}]"),
                        force_cap[k],
                        r[41 + k],
                        1e-12,
                        1e-6,
                    );
                }
            }
            "MBWR_COMPLETION" => {
                // mbwr_comp|eos|comp|t|p|beta_v
                let kind = match toks[1] {
                    "MBWR19" => MbwrKind::Bender19,
                    "MBWR32" => MbwrKind::Mbwr32,
                    other => panic!("unexpected MBWR kind {other}"),
                };
                let comp = toks[2];
                let t: f64 = toks[3].parse().unwrap();
                let beta_v: f64 = toks[5].parse().unwrap();
                let p_ref = row.values[0];
                let rho_stab_mol_l_ref = row.values[1];
                let sos_ref = row.values[2];
                let id = &row.case_id;

                let fluid = MbwrFluid::new(kind, comp).unwrap();
                let crit = fluid.mbwr().source_density_parameters().unwrap();
                let stab_base = fluid
                    .mbwr()
                    .baseline_stable_density(t, p_ref, crit)
                    .unwrap();
                // Fortran MBWR_stableDensity returns mol/L; Rust returns mol/m^3.
                assert_close(
                    &format!("{id} baseline_stable_density"),
                    stab_base.density,
                    rho_stab_mol_l_ref * 1000.0,
                    1e-9,
                    1e-7,
                );

                let flash = if beta_v < 0.0 {
                    fluid.tp_flash(t, p_ref).unwrap()
                } else {
                    let fl = fluid.saturated_flash(t, beta_v).unwrap();
                    assert_close(&format!("{id} psat"), fl.pressure, p_ref, 1e-6, 1e-2);
                    fl
                };
                let sos_base = fluid.baseline_equilibrium_speed_of_sound(&flash).unwrap();
                assert_close(&format!("{id} sos_base"), sos_base, sos_ref, 2e-5, 1e-3);
            }
            "MEOS_MIX_COMPLETION" => {
                // meos_mix|comps|phase|t|p|v|z
                let comps = toks[1];
                let phase = parse_phase(toks[2].parse().unwrap());
                let t: f64 = toks[3].parse().unwrap();
                let p: f64 = toks[4].parse().unwrap();
                let v: f64 = toks[5].parse().unwrap();
                let z = parse_csv_f64(toks[6]);
                let nc = z.len();

                let model =
                    ThermoModel::init_multiparameter(comps, "NIST_MEOS_MIX", "DEFAULT").unwrap();
                let comp_vec: Vec<&str> = comps.split(',').collect();
                let direct_mix = MultiparameterIdealMixture::new(&comp_vec).unwrap();
                let res_tp = direct_mix.residual_tp(t, p, &z, phase).unwrap();
                let vol = model.specific_volume(t, p, &z, phase).unwrap();
                let zf = model.zfac(t, p, &z, phase).unwrap();
                let th = model.thermo(t, p, &z, phase).unwrap();
                let hr = model.enthalpy(t, p, &z, phase, true).unwrap();
                let sr = model.entropy(t, p, &z, phase, true).unwrap();
                let gr = model.residual_gibbs(t, p, &z, phase).unwrap();
                let fid = model.fideal_ne_tv(t, v, &z).unwrap();

                let r = &row.values;
                let id = &row.case_id;
                assert_close(&format!("{id} z"), zf.value, r[0], 1e-10, 1e-13);
                assert_close(&format!("{id} dzdt"), zf.dt, r[1], 1e-9, 1e-13);
                assert_close(&format!("{id} dzdp"), zf.dp, r[2], 1e-9, 1e-17);
                assert_close(&format!("{id} hr"), hr.value, r[3], 1e-10, 1e-7);
                assert_close(&format!("{id} dhrdt"), hr.dt, r[4], 1e-9, 1e-8);
                assert_close(&format!("{id} dhrdp"), hr.dp, r[5], 1e-9, 1e-12);
                assert_close(&format!("{id} sr"), sr.value, r[6], 1e-10, 1e-9);
                assert_close(&format!("{id} dsrdt"), sr.dt, r[7], 1e-9, 1e-10);
                assert_close(&format!("{id} dsrdp"), sr.dp, r[8], 1e-9, 1e-14);
                assert_close(&format!("{id} gr"), gr.value, r[9], 1e-10, 1e-7);
                assert_close(&format!("{id} dgrdt"), gr.dt, r[10], 1e-9, 1e-8);
                // Pinned Fortran src/multiparameter_idealmix.f90:369 returns weighted G_res in dGdp;
                // verify exact baseline parity on baseline_gibbs_dp and physical v - RT/P on gr.dp.
                assert_close(
                    &format!("{id} baseline_dgrdp"),
                    res_tp.baseline_gibbs_dp,
                    r[11],
                    1e-10,
                    1e-7,
                );
                assert_close(
                    &format!("{id} physical dgrdp"),
                    gr.dp,
                    vol.value - R * t / p,
                    1e-10,
                    1e-12,
                );
                assert_close(&format!("{id} F_id"), fid.f, r[12], 1e-11, 1e-12);
                assert_close(&format!("{id} F_id_T"), fid.f_t, r[13], 1e-11, 1e-12);
                assert_close(&format!("{id} F_id_V"), fid.f_v, r[14], 1e-11, 1e-11);
                assert_close(&format!("{id} F_id_TT"), fid.f_tt, r[15], 1e-10, 1e-12);
                assert_close(&format!("{id} F_id_TV"), fid.f_tv, r[16], 1e-12, 1e-14);
                assert_close(&format!("{id} F_id_VV"), fid.f_vv, r[17], 1e-11, 1e-9);
                let mut off = 18;
                for i in 0..nc {
                    // calc_multiparameter_idealmix_fugacity outputs phi_i = exp(ln_phi_i).
                    assert_close(
                        &format!("{id} phi[{i}]"),
                        th.ln_phi[i].exp(),
                        r[off + i],
                        1e-10,
                        1e-12,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} F_id_n[{i}]"),
                        fid.f_n[i],
                        r[off + i],
                        1e-11,
                        1e-12,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} F_id_Tn[{i}]"),
                        fid.f_tn[i],
                        r[off + i],
                        1e-10,
                        1e-12,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{id} F_id_Vn[{i}]"),
                        fid.f_vn[i],
                        r[off + i],
                        1e-11,
                        1e-11,
                    );
                }
                off += nc;
                for i in 0..nc {
                    for j in 0..nc {
                        assert_close(
                            &format!("{id} F_id_nn[{i},{j}]"),
                            fid.f_nn[i * nc + j],
                            r[off + i * nc + j],
                            1e-11,
                            1e-12,
                        );
                    }
                }
            }
            other => panic!("unexpected category {other}"),
        }
    }
}

#[test]
fn sw_pt_three_parameter_cubics_independent_verification() {
    for kind in [CubicKind::SchmidtWenzel, CubicKind::PatelTeja] {
        let mut model = Cubic::new(kind, &["C1", "CO2", "NC4"]).unwrap();
        let t = 310.0;
        let v = 6.5e-4;
        let n = [1.2, 0.8, 0.5];
        let h = model.residual_helmholtz_tv(t, v, &n).unwrap();

        // Centered FD for F_T, F_V, F_TT, F_TV, F_VV, F_n, F_Tn, F_Vn, F_nn
        let dt = 1e-4 * t;
        let hp = model.residual_helmholtz_tv(t + dt, v, &n).unwrap();
        let hm = model.residual_helmholtz_tv(t - dt, v, &n).unwrap();
        assert_close("SW/PT F_T", h.f_t, (hp.f - hm.f) / (2.0 * dt), 1e-7, 1e-10);
        assert_close(
            "SW/PT F_TT",
            h.f_tt,
            (hp.f_t - hm.f_t) / (2.0 * dt),
            1e-7,
            1e-10,
        );
        assert_close(
            "SW/PT F_TV",
            h.f_tv,
            (hp.f_v - hm.f_v) / (2.0 * dt),
            1e-7,
            1e-9,
        );

        let dv = 1e-5 * v;
        let vp = model.residual_helmholtz_tv(t, v + dv, &n).unwrap();
        let vm = model.residual_helmholtz_tv(t, v - dv, &n).unwrap();
        assert_close("SW/PT F_V", h.f_v, (vp.f - vm.f) / (2.0 * dv), 1e-7, 1e-9);
        assert_close(
            "SW/PT F_VV",
            h.f_vv,
            (vp.f_v - vm.f_v) / (2.0 * dv),
            1e-7,
            1e-7,
        );

        let nc = n.len();
        for i in 0..nc {
            let dn = 1e-6 * n[i];
            let mut np = n;
            let mut nm = n;
            np[i] += dn;
            nm[i] -= dn;
            let fnp = model.residual_helmholtz_tv(t, v, &np).unwrap();
            let fnm = model.residual_helmholtz_tv(t, v, &nm).unwrap();
            assert_close(
                "SW/PT F_n",
                h.f_n[i],
                (fnp.f - fnm.f) / (2.0 * dn),
                1e-7,
                1e-10,
            );
            assert_close(
                "SW/PT F_Tn",
                h.f_tn[i],
                (fnp.f_t - fnm.f_t) / (2.0 * dn),
                1e-7,
                1e-10,
            );
            assert_close(
                "SW/PT F_Vn",
                h.f_vn[i],
                (fnp.f_v - fnm.f_v) / (2.0 * dn),
                1e-7,
                1e-8,
            );
            for j in 0..nc {
                assert_close(
                    "SW/PT F_nn",
                    h.f_nn[i * nc + j],
                    (fnp.f_n[j] - fnm.f_n[j]) / (2.0 * dn),
                    1e-7,
                    1e-10,
                );
            }
        }

        // Euler homogeneity: F(T, k*V, k*n) == k * F(T, V, n)
        let k = 2.3;
        let nk = [n[0] * k, n[1] * k, n[2] * k];
        let hk = model.residual_helmholtz_tv(t, v * k, &nk).unwrap();
        assert_close("SW/PT Euler F", hk.f, k * h.f, 1e-12, 1e-12);
        assert_close("SW/PT Euler F_V", hk.f_v, h.f_v, 1e-12, 1e-12);
        assert_close("SW/PT Euler F_VV", hk.f_vv, h.f_vv / k, 1e-12, 1e-10);

        // Zero-mole species stability
        let h_zero = model.residual_helmholtz_tv(t, v, &[0.7, 0.0, 0.3]).unwrap();
        assert!(h_zero.f.is_finite() && h_zero.f_n.iter().all(|x| x.is_finite()));

        // Redefine critical parameters updates Omega_a, Omega_b, Omega_c, Zc cleanly
        let v_before = model
            .prepare(300.0, &[0.5, 0.3, 0.2])
            .unwrap()
            .volume(5e6, Phase::Vapor)
            .unwrap();
        model
            .redefine_critical_parameters(0, 195.0, 4.7e6, 0.025)
            .unwrap();
        let v_after = model
            .prepare(300.0, &[0.5, 0.3, 0.2])
            .unwrap()
            .volume(5e6, Phase::Vapor)
            .unwrap();
        assert!((v_after - v_before).abs() > 1e-6 * v_before);

        // Pure saturation pressure works on SW and PT
        let pure = Cubic::new(kind, &["C3"]).unwrap();
        let sat = pure.saturation_pressure(300.0).unwrap();
        assert!(sat.pressure > 5e5 && sat.pressure < 2e6);
        assert!(sat.liquid_volume < sat.vapor_volume);

        // Pseudo-critical point is invariant under component permutation (fixes Fortran
        // src/cubic.f90:1094-1098 PT placeholder that copied component 1's omegaA/B/Zc).
        let m_ab = Cubic::new(kind, &["C1", "CO2"]).unwrap();
        let m_ba = Cubic::new(kind, &["CO2", "C1"]).unwrap();
        let pc_ab = m_ab.pseudo_critical(&[0.6, 0.4]).unwrap();
        let pc_ba = m_ba.pseudo_critical(&[0.4, 0.6]).unwrap();
        assert_close(
            "SW/PT pseudo Tpc sym",
            pc_ab.temperature,
            pc_ba.temperature,
            1e-11,
            1e-10,
        );
        assert_close(
            "SW/PT pseudo Ppc sym",
            pc_ab.pressure,
            pc_ba.pressure,
            1e-11,
            1e-5,
        );
        assert_close(
            "SW/PT pseudo Zpc sym",
            pc_ab.compressibility,
            pc_ba.compressibility,
            1e-11,
            1e-12,
        );
        assert_close(
            "SW/PT pseudo Vpc sym",
            pc_ab.volume,
            pc_ba.volume,
            1e-11,
            1e-14,
        );

        // Non-VdW excess Gibbs mixing and variable beta rejected with Error::Unsupported
        let opts = CubicInitOptions {
            mixing: "HV",
            ..CubicInitOptions::default()
        };
        let eos_name = match kind {
            CubicKind::SchmidtWenzel => "SW",
            CubicKind::PatelTeja => "PT",
            _ => unreachable!(),
        };
        assert!(matches!(
            ThermoModel::init_cubic("C1,CO2", eos_name, opts),
            Err(Error::Unsupported(_)) | Err(Error::UnsupportedDetail(_))
        ));
    }
}

#[test]
fn meos_reference_states_independent_verification() {
    let fluids = ["C3", "R134A"];
    let all_refs = [
        MeosReferenceState::Default,
        MeosReferenceState::Iir,
        MeosReferenceState::Nbp,
        MeosReferenceState::Ashrae,
        MeosReferenceState::Idgas,
        MeosReferenceState::TriplePoint,
    ];

    for fluid in fluids {
        let base = Multiparameter::new(fluid).unwrap();
        let base_st = base.prepare(330.0).unwrap().state(4e-3).unwrap();
        let base_sat = base.saturation_pressure(300.0).unwrap();
        let m = base.molar_mass(); // kg/mol

        for &rs in &all_refs {
            let model = Multiparameter::with_reference_state(fluid, rs).unwrap();
            assert_eq!(model.reference_state(), rs);
            let st = model.prepare(330.0).unwrap().state(4e-3).unwrap();
            let sat = model.saturation_pressure(300.0).unwrap();

            // Invariants independent of reference state
            assert_close(
                "MEOS ref P invariant",
                st.pressure.value,
                base_st.pressure.value,
                1e-13,
                1e-9,
            );
            assert_close(
                "MEOS ref Cp invariant",
                st.heat_capacity_p,
                base_st.heat_capacity_p,
                1e-12,
                1e-12,
            );
            assert_close(
                "MEOS ref Cv invariant",
                st.heat_capacity_v,
                base_st.heat_capacity_v,
                1e-12,
                1e-12,
            );
            assert_close(
                "MEOS ref c invariant",
                st.speed_of_sound.unwrap(),
                base_st.speed_of_sound.unwrap(),
                1e-12,
                1e-12,
            );
            assert_close(
                "MEOS ref Psat invariant",
                sat.pressure,
                base_sat.pressure,
                1e-12,
                1e-8,
            );

            // Verify target enthalpy and entropy at the reference state itself
            match rs {
                MeosReferenceState::Default => {
                    assert_eq!(model.reference_shift(), (0.0, 0.0));
                }
                MeosReferenceState::Iir => {
                    let s273 = model.saturation_pressure(273.15).unwrap();
                    let ref_st = model
                        .prepare(273.15)
                        .unwrap()
                        .state(s273.liquid_volume)
                        .unwrap();
                    assert_close(
                        "IIR h=200 kJ/kg",
                        ref_st.enthalpy / m,
                        200_000.0,
                        1e-10,
                        1e-6,
                    );
                    assert_close(
                        "IIR s=1 kJ/(kg K)",
                        ref_st.entropy / m,
                        1_000.0,
                        1e-10,
                        1e-8,
                    );
                }
                MeosReferenceState::Nbp => {
                    let snbp = model.saturation_temperature(101_325.0).unwrap();
                    let ref_st = model
                        .prepare(snbp.temperature)
                        .unwrap()
                        .state(snbp.liquid_volume)
                        .unwrap();
                    assert_close("NBP h=0", ref_st.enthalpy, 0.0, 1e-10, 1e-6);
                    assert_close("NBP s=0", ref_st.entropy, 0.0, 1e-10, 1e-8);
                }
                MeosReferenceState::Ashrae => {
                    let s233 = model.saturation_pressure(233.15).unwrap();
                    let ref_st = model
                        .prepare(233.15)
                        .unwrap()
                        .state(s233.liquid_volume)
                        .unwrap();
                    assert_close("ASHRAE h=0", ref_st.enthalpy, 0.0, 1e-10, 1e-6);
                    assert_close("ASHRAE s=0", ref_st.entropy, 0.0, 1e-10, 1e-8);
                }
                MeosReferenceState::Idgas => {
                    let prep = model.prepare(298.15).unwrap();
                    let v_id = R * 298.15 / 101_325.0;
                    let id = prep.ideal_jet(v_id).unwrap();
                    let h_id = R * 298.15 * (1.0 + id.d_tau);
                    let s_id = R * (id.d_tau - id.alpha);
                    assert_close("IDGAS h_id=0", h_id, 0.0, 1e-10, 1e-8);
                    assert_close("IDGAS s_id=0", s_id, 0.0, 1e-10, 1e-10);
                }
                MeosReferenceState::TriplePoint => {
                    let t_tr = model.record().t_triple;
                    let prep = model.prepare(t_tr).unwrap();
                    let v_liq = match model.saturation_pressure(t_tr) {
                        Ok(sat) => sat.liquid_volume,
                        Err(_) => prep.volume(model.record().p_triple, Phase::Liquid).unwrap(),
                    };
                    let ref_st = prep.state(v_liq).unwrap();
                    assert_close("TRIPLE_POINT h=0", ref_st.enthalpy, 0.0, 1e-10, 1e-6);
                    assert_close("TRIPLE_POINT s=0", ref_st.entropy, 0.0, 1e-10, 1e-8);
                }
            }
        }
    }

    // Hydrogen supports NBP, IDGAS, TRIPLE_POINT; supercritical IIR/ASHRAE fails atomically!
    let mut h2 = Multiparameter::with_reference_state("N-H2", MeosReferenceState::Nbp).unwrap();
    let saved_shift = h2.reference_shift();
    assert!(h2.set_reference_state(MeosReferenceState::Iir).is_err());
    assert_eq!(h2.reference_state(), MeosReferenceState::Nbp);
    assert_eq!(h2.reference_shift(), saved_shift);
    assert!(Multiparameter::with_reference_state("O-H2", MeosReferenceState::TriplePoint).is_ok());
    assert!(Multiparameter::with_reference_state("P-H2", MeosReferenceState::Idgas).is_ok());

    // Reduced dimensionless LJTS rejects physical reference states
    let mut ljts_red = Multiparameter::reduced_lennard_jones_truncated_shifted();
    assert!(matches!(
        ljts_red.set_reference_state(MeosReferenceState::Idgas),
        Err(Error::Unsupported(_))
    ));

    // MBWR rejects non-DEFAULT reference state via ThermoModel::init_multiparameter
    assert!(matches!(
        ThermoModel::init_multiparameter("C1", "MBWR32", "IIR"),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn multiparameter_ideal_mixture_total_calorics_and_mole_derivatives() {
    let mix =
        MultiparameterIdealMixture::with_reference_state(&["C3", "R134A"], MeosReferenceState::Iir)
            .unwrap();
    let t = 330.0;
    let p = 5.0e5;
    let n = [1.4, 0.9];
    let st = mix.total_tp(t, p, &n, Phase::Vapor).unwrap();

    // Extensive thermodynamic identities
    assert_close(
        "mix H = U + PV",
        st.enthalpy,
        st.internal_energy + p * st.volume,
        1e-12,
        1e-8,
    );
    assert_close(
        "mix G = H - TS",
        st.gibbs_energy,
        st.enthalpy - t * st.entropy,
        1e-12,
        1e-8,
    );
    assert_close(
        "mix A = U - TS",
        st.helmholtz_energy,
        st.internal_energy - t * st.entropy,
        1e-12,
        1e-8,
    );
    assert_close(
        "mix G = sum n_i mu_i",
        st.gibbs_energy,
        n[0] * st.chemical_potentials[0] + n[1] * st.chemical_potentials[1],
        1e-12,
        1e-8,
    );
    assert_close(
        "mix Cp = dH/dT",
        st.heat_capacity_p,
        st.enthalpy_dt,
        1e-12,
        1e-10,
    );
    assert!(st.heat_capacity_v > 0.0 && st.heat_capacity_p > st.heat_capacity_v);
    let c_mix = st.speed_of_sound.unwrap();
    assert!(c_mix > 100.0 && c_mix < 500.0);

    // Centered FD verification of T, P, and unconstrained mole derivatives
    let dt = 1e-4 * t;
    let st_tp = mix.total_tp(t + dt, p, &n, Phase::Vapor).unwrap();
    let st_tm = mix.total_tp(t - dt, p, &n, Phase::Vapor).unwrap();
    assert_close(
        "mix dV/dT",
        st.volume_dt,
        (st_tp.volume - st_tm.volume) / (2.0 * dt),
        1e-7,
        1e-12,
    );
    assert_close(
        "mix dZ/dT",
        st.compressibility_factor_dt,
        (st_tp.compressibility_factor - st_tm.compressibility_factor) / (2.0 * dt),
        1e-7,
        1e-12,
    );
    assert_close(
        "mix dH/dT",
        st.enthalpy_dt,
        (st_tp.enthalpy - st_tm.enthalpy) / (2.0 * dt),
        1e-7,
        1e-8,
    );
    assert_close(
        "mix dS/dT",
        st.entropy_dt,
        (st_tp.entropy - st_tm.entropy) / (2.0 * dt),
        1e-7,
        1e-10,
    );
    assert_close(
        "mix dG/dT = -S",
        st.gibbs_energy_dt,
        -st.entropy,
        1e-12,
        1e-10,
    );
    assert_close(
        "mix dG/dT FD",
        st.gibbs_energy_dt,
        (st_tp.gibbs_energy - st_tm.gibbs_energy) / (2.0 * dt),
        1e-7,
        1e-9,
    );

    let dp = 1e-5 * p;
    let st_pp = mix.total_tp(t, p + dp, &n, Phase::Vapor).unwrap();
    let st_pm = mix.total_tp(t, p - dp, &n, Phase::Vapor).unwrap();
    assert_close(
        "mix dV/dP",
        st.volume_dp,
        (st_pp.volume - st_pm.volume) / (2.0 * dp),
        1e-7,
        1e-16,
    );
    assert_close(
        "mix dZ/dP",
        st.compressibility_factor_dp,
        (st_pp.compressibility_factor - st_pm.compressibility_factor) / (2.0 * dp),
        1e-7,
        1e-16,
    );
    assert_close(
        "mix dH/dP",
        st.enthalpy_dp,
        (st_pp.enthalpy - st_pm.enthalpy) / (2.0 * dp),
        1e-7,
        1e-12,
    );
    assert_close(
        "mix dS/dP",
        st.entropy_dp,
        (st_pp.entropy - st_pm.entropy) / (2.0 * dp),
        1e-7,
        1e-14,
    );
    assert_close("mix dG/dP = V", st.gibbs_energy_dp, st.volume, 1e-12, 1e-14);

    for i in 0..2 {
        let dn = 1e-6 * n[i];
        let mut np = n;
        let mut nm = n;
        np[i] += dn;
        nm[i] -= dn;
        let sp = mix.total_tp(t, p, &np, Phase::Vapor).unwrap();
        let sm = mix.total_tp(t, p, &nm, Phase::Vapor).unwrap();
        assert_close(
            "mix dV/dn",
            st.volume_dn[i],
            (sp.volume - sm.volume) / (2.0 * dn),
            1e-7,
            1e-12,
        );
        assert_close(
            "mix dZ/dn",
            st.compressibility_factor_dn[i],
            (sp.compressibility_factor - sm.compressibility_factor) / (2.0 * dn),
            1e-7,
            1e-12,
        );
        assert_close(
            "mix dH/dn",
            st.enthalpy_dn[i],
            (sp.enthalpy - sm.enthalpy) / (2.0 * dn),
            1e-7,
            1e-8,
        );
        assert_close(
            "mix dS/dn",
            st.entropy_dn[i],
            (sp.entropy - sm.entropy) / (2.0 * dn),
            1e-7,
            1e-10,
        );
        assert_close(
            "mix dG/dn FD",
            st.chemical_potentials[i],
            (sp.gibbs_energy - sm.gibbs_energy) / (2.0 * dn),
            1e-7,
            1e-8,
        );
        for j in 0..2 {
            assert_close(
                "mix d(mu_i)/dn_j",
                st.chemical_potentials_dn[i * 2 + j],
                (sp.chemical_potentials[j] - sm.chemical_potentials[j]) / (2.0 * dn),
                1e-7,
                1e-8,
            );
        }
    }

    // Gibbs-Duhem: sum_i n_i * d(mu_i)/dn_j == 0
    for j in 0..2 {
        let gd = n[0] * st.chemical_potentials_dn[j] + n[1] * st.chemical_potentials_dn[2 + j];
        assert_close("mix Gibbs-Duhem", gd, 0.0, 1e-12, 1e-9);
    }
    // Euler homogeneity of intensive Z: sum_i n_i * dZ/dn_i == 0
    assert_close(
        "mix Euler Z",
        n[0] * st.compressibility_factor_dn[0] + n[1] * st.compressibility_factor_dn[1],
        0.0,
        1e-12,
        1e-12,
    );

    // Extensive scaling across n = 0.3, 1.0, 2.7
    let n_unit = [n[0] / (n[0] + n[1]), n[1] / (n[0] + n[1])];
    let st_unit = mix.total_tp(t, p, &n_unit, Phase::Vapor).unwrap();
    for scale in [0.3, 1.0, 2.7] {
        let ns = [n_unit[0] * scale, n_unit[1] * scale];
        let sts = mix.total_tp(t, p, &ns, Phase::Vapor).unwrap();
        assert_close("scale V", sts.volume, scale * st_unit.volume, 1e-12, 1e-14);
        assert_close(
            "scale H",
            sts.enthalpy,
            scale * st_unit.enthalpy,
            1e-12,
            1e-9,
        );
        assert_close(
            "scale S",
            sts.entropy,
            scale * st_unit.entropy,
            1e-12,
            1e-10,
        );
        assert_close(
            "scale Z",
            sts.compressibility_factor,
            st_unit.compressibility_factor,
            1e-12,
            1e-13,
        );
        assert_close(
            "scale c",
            sts.speed_of_sound.unwrap(),
            st_unit.speed_of_sound.unwrap(),
            1e-12,
            1e-10,
        );
    }

    // ThermoModel specific_volume.dn[i] == v_i regression check!
    let tm = ThermoModel::init_multiparameter("C3,R134A", "NIST_MEOS_MIX", "IIR").unwrap();
    let v_tm = tm.specific_volume(t, p, &n_unit, Phase::Vapor).unwrap();
    let v_c3 = Multiparameter::new("C3")
        .unwrap()
        .prepare(t)
        .unwrap()
        .volume(p, Phase::Vapor)
        .unwrap();
    let v_r134a = Multiparameter::new("R134A")
        .unwrap()
        .prepare(t)
        .unwrap()
        .volume(p, Phase::Vapor)
        .unwrap();
    assert_close(
        "ThermoModel mix dv_dn[0] == v_C3",
        v_tm.dn[0],
        v_c3,
        1e-11,
        1e-14,
    );
    assert_close(
        "ThermoModel mix dv_dn[1] == v_R134A",
        v_tm.dn[1],
        v_r134a,
        1e-11,
        1e-14,
    );

    // Zero-mole handling & MinimumGibbs
    let st_zero = mix
        .total_tp(t, p, &[1.0, 0.0], Phase::MinimumGibbs)
        .unwrap();
    assert!(st_zero.enthalpy.is_finite() && st_zero.entropy.is_finite());

    // TV ideal Helmholtz FD check
    let v_tv = 4.0e-3;
    let fid = mix.ideal_helmholtz_tv(t, v_tv, &n).unwrap();
    let fid_tp = mix.ideal_helmholtz_tv(t + dt, v_tv, &n).unwrap();
    let fid_tm = mix.ideal_helmholtz_tv(t - dt, v_tv, &n).unwrap();
    assert_close(
        "mix Fid_T",
        fid.f_t,
        (fid_tp.f - fid_tm.f) / (2.0 * dt),
        1e-7,
        1e-10,
    );
    assert_close(
        "mix Fid_TT",
        fid.f_tt,
        (fid_tp.f_t - fid_tm.f_t) / (2.0 * dt),
        1e-7,
        1e-10,
    );
    let dv = 1e-5 * v_tv;
    let fid_vp = mix.ideal_helmholtz_tv(t, v_tv + dv, &n).unwrap();
    let fid_vm = mix.ideal_helmholtz_tv(t, v_tv - dv, &n).unwrap();
    assert_close(
        "mix Fid_V",
        fid.f_v,
        (fid_vp.f - fid_vm.f) / (2.0 * dv),
        1e-7,
        1e-10,
    );
    assert_close(
        "mix Fid_VV",
        fid.f_vv,
        (fid_vp.f_v - fid_vm.f_v) / (2.0 * dv),
        1e-7,
        1e-8,
    );
    for i in 0..2 {
        let dn = 1e-6 * n[i];
        let mut np = n;
        let mut nm = n;
        np[i] += dn;
        nm[i] -= dn;
        let fp = mix.ideal_helmholtz_tv(t, v_tv, &np).unwrap();
        let fm = mix.ideal_helmholtz_tv(t, v_tv, &nm).unwrap();
        assert_close(
            "mix Fid_n",
            fid.f_n[i],
            (fp.f - fm.f) / (2.0 * dn),
            1e-7,
            1e-10,
        );
        assert_close(
            "mix Fid_Tn",
            fid.f_tn[i],
            (fp.f_t - fm.f_t) / (2.0 * dn),
            1e-7,
            1e-10,
        );
        assert_close(
            "mix Fid_Vn",
            fid.f_vn[i],
            (fp.f_v - fm.f_v) / (2.0 * dn),
            1e-7,
            1e-10,
        );
        for j in 0..2 {
            assert_close(
                "mix Fid_nn",
                fid.f_nn[i * 2 + j],
                (fp.f_n[j] - fm.f_n[j]) / (2.0 * dn),
                1e-7,
                1e-10,
            );
        }
    }
}

#[test]
fn mbwr_completion_flashes_response_sound_density_and_legacy_metadata() {
    for (kind, fluid_name, t_hom, p_hom, t_sat) in [
        (MbwrKind::Mbwr32, "C1", 250.0, 3.0e6, 150.0),
        (MbwrKind::Bender19, "C1", 250.0, 3.0e6, 150.0),
        (MbwrKind::Mbwr32, "N2", 200.0, 2.0e6, 100.0),
    ] {
        let fluid = MbwrFluid::new(kind, fluid_name).unwrap();

        // Homogeneous TP -> PH, PS, UV, SV round-trips + equilibrium response FD + sound FD
        let fl_hom = fluid.tp_flash(t_hom, p_hom).unwrap();
        let prop_hom = fluid.equilibrium_properties(&fl_hom).unwrap();
        let ph = fluid.ph_flash(p_hom, prop_hom.enthalpy).unwrap();
        let ps = fluid.ps_flash(p_hom, prop_hom.entropy).unwrap();
        let uv = fluid
            .uv_flash(prop_hom.internal_energy, prop_hom.volume)
            .unwrap();
        let sv = fluid.sv_flash(prop_hom.entropy, prop_hom.volume).unwrap();
        assert_close("MBWR hom PH T", ph.temperature, t_hom, 1e-8, 1e-7);
        assert_close("MBWR hom PS T", ps.temperature, t_hom, 1e-8, 1e-7);
        assert_close("MBWR hom UV T", uv.temperature, t_hom, 1e-8, 1e-7);
        assert_close("MBWR hom SV T", sv.temperature, t_hom, 1e-8, 1e-7);

        let resp = fluid
            .equilibrium_response(&fl_hom)
            .unwrap()
            .expect("homogeneous response");
        let dt = 1e-3;
        let dp = 1e-4 * p_hom;
        let p_tp = fluid
            .equilibrium_properties(&fluid.tp_flash(t_hom + dt, p_hom).unwrap())
            .unwrap();
        let p_tm = fluid
            .equilibrium_properties(&fluid.tp_flash(t_hom - dt, p_hom).unwrap())
            .unwrap();
        let p_pp = fluid
            .equilibrium_properties(&fluid.tp_flash(t_hom, p_hom + dp).unwrap())
            .unwrap();
        let p_pm = fluid
            .equilibrium_properties(&fluid.tp_flash(t_hom, p_hom - dp).unwrap())
            .unwrap();
        assert_close(
            "MBWR hom Cp FD",
            resp.heat_capacity,
            (p_tp.enthalpy - p_tm.enthalpy) / (2.0 * dt),
            1e-5,
            1e-6,
        );
        assert_close(
            "MBWR hom dV/dT FD",
            resp.volume_dt,
            (p_tp.volume - p_tm.volume) / (2.0 * dt),
            1e-5,
            1e-11,
        );
        assert_close(
            "MBWR hom dV/dP FD",
            resp.volume_dp,
            (p_pp.volume - p_pm.volume) / (2.0 * dp),
            1e-5,
            1e-15,
        );

        let c_hom = fluid.equilibrium_speed_of_sound(&fl_hom).unwrap();
        let ps_p = fluid
            .equilibrium_properties(&fluid.ps_flash(p_hom + dp, prop_hom.entropy).unwrap())
            .unwrap();
        let ps_m = fluid
            .equilibrium_properties(&fluid.ps_flash(p_hom - dp, prop_hom.entropy).unwrap())
            .unwrap();
        let dv_dp_s = (ps_p.volume - ps_m.volume) / (2.0 * dp);
        let c_fd = (-prop_hom.volume * prop_hom.volume / (fluid.molar_mass() * dv_dp_s)).sqrt();
        assert_close("MBWR hom sound isentropic FD", c_hom, c_fd, 1e-5, 1e-4);

        // Two-phase coexistence PH, PS, UV, SV round-trips + None response + 2-phase isentropic sound FD
        let fl_2p = fluid.saturated_flash(t_sat, 0.42).unwrap();
        assert_eq!(fl_2p.phase, FlashPhase::TwoPhase);
        assert!(fluid.equilibrium_response(&fl_2p).unwrap().is_none());
        let prop_2p = fluid.equilibrium_properties(&fl_2p).unwrap();
        let ph_2p = fluid.ph_flash(fl_2p.pressure, prop_2p.enthalpy).unwrap();
        let ps_2p = fluid.ps_flash(fl_2p.pressure, prop_2p.entropy).unwrap();
        let uv_2p = fluid
            .uv_flash(prop_2p.internal_energy, prop_2p.volume)
            .unwrap();
        let sv_2p = fluid.sv_flash(prop_2p.entropy, prop_2p.volume).unwrap();
        assert_close("MBWR 2ph PH beta", ph_2p.vapor_fraction, 0.42, 1e-7, 1e-8);
        assert_close("MBWR 2ph PS beta", ps_2p.vapor_fraction, 0.42, 1e-7, 1e-8);
        assert_close("MBWR 2ph UV T", uv_2p.temperature, t_sat, 1e-7, 1e-6);
        assert_close("MBWR 2ph SV T", sv_2p.temperature, t_sat, 1e-7, 1e-6);

        let c_2p = fluid.equilibrium_speed_of_sound(&fl_2p).unwrap();
        let dp_2p = 1e-4 * fl_2p.pressure;
        let sp2 = fluid
            .equilibrium_properties(
                &fluid
                    .ps_flash(fl_2p.pressure + dp_2p, prop_2p.entropy)
                    .unwrap(),
            )
            .unwrap();
        let sm2 = fluid
            .equilibrium_properties(
                &fluid
                    .ps_flash(fl_2p.pressure - dp_2p, prop_2p.entropy)
                    .unwrap(),
            )
            .unwrap();
        let dv_dp_s2 = (sp2.volume - sm2.volume) / (2.0 * dp_2p);
        let c_2p_fd = (-prop_2p.volume * prop_2p.volume / (fluid.molar_mass() * dv_dp_s2)).sqrt();
        assert_close("MBWR 2ph sound isentropic FD", c_2p, c_2p_fd, 1e-4, 1e-3);
    }

    // Physical stable_density vs source factor-1000 unit-bug baseline_stable_density on C1 at 150 K, 1.0 MPa
    // (Psat(150 K) ~ 1.041 MPa, so P = 1.0 MPa is vapor physically!)
    let c1 = Mbwr::new(MbwrKind::Mbwr32, "C1").unwrap();
    let crit_c1 = c1.source_density_parameters().unwrap();
    let phys_stab = c1.stable_density(150.0, 1.0e6, crit_c1).unwrap();
    let base_stab = c1.baseline_stable_density(150.0, 1.0e6, crit_c1).unwrap();
    assert_eq!(phys_stab.phase, Phase::Vapor);
    assert!(phys_stab.density < 2_000.0);
    // Source unit bug corrupts Gres by ~R*T*ln(1000) and selects the liquid root instead!
    assert_eq!(base_stab.phase, Phase::Liquid);
    assert!(base_stab.density > 20_000.0);

    // find_extremum & density_meta_extrem: verify exact spinodal dP/drho == 0.
    // At T=150 K vapor spinodal is positive; at T=180 K (near Tc=190.56 K) BOTH vapor and
    // liquid spinodal pressures are positive (P_spin_liq ~ 2.4 MPa > p_in = 1.0 MPa).
    let prep_c1 = c1.prepare(150.0).unwrap();
    let prep_d = c1.prepare_baseline_density(150.0, crit_c1).unwrap();
    let ext_v = prep_d.find_extremum(2.0e6, Phase::Vapor, 1.0e-3).unwrap();
    assert!(ext_v.found);
    assert!(prep_c1.pressure_density(ext_v.density).unwrap().drho.abs() < 1e-3);
    let meta = c1
        .density_meta_extrem(150.0, 2.0e6, Phase::Vapor, crit_c1)
        .unwrap();
    assert_close(
        "MBWR meta_extrem spinodal",
        meta.density,
        ext_v.density,
        1e-6,
        1e-3,
    );

    // At T=185 K (Tc=190.56 K) liquid spinodal pressure is well above 1.0 MPa.
    let prep_185 = c1.prepare(185.0).unwrap();
    let prep_d185 = c1.prepare_baseline_density(185.0, crit_c1).unwrap();
    let ext_l = prep_d185
        .find_extremum(1.0e6, Phase::Liquid, 18_000.0)
        .unwrap();
    assert!(ext_l.found);
    assert!(ext_l.density > 10_000.0);
    assert!(
        prep_185.pressure_density(ext_l.density).unwrap().drho.abs() < 1e-2,
        "ext_l={ext_l:?}, drho={}",
        prep_185.pressure_density(ext_l.density).unwrap().drho
    );

    // Exhaustive audit of all 65 database records' legacy metadata status
    let mut counts = [0usize; 6];
    for rec in mbwr_records() {
        let m = Mbwr::from_record(rec.source_name).unwrap();
        match m.metadata_status() {
            MbwrMetadataStatus::DefaultCriticalTable => counts[0] += 1,
            MbwrMetadataStatus::DefaultCoarseGrid => counts[1] += 1,
            MbwrMetadataStatus::ComponentDataOnly => counts[2] += 1,
            MbwrMetadataStatus::StoredCriticalOnly => {
                assert_eq!(rec.identifier, "F2");
                assert!(m.physical_density_parameters(None).is_err());
                let dp = m.physical_density_parameters(Some(0.054)).unwrap();
                assert!(dp.critical_temperature > 100.0 && dp.critical_density > 1000.0);
                counts[3] += 1;
            }
            MbwrMetadataStatus::CoefficientsOnly => {
                assert!(m.physical_density_parameters(None).is_err());
                assert!(m.source_component_initialization().is_none());
                counts[4] += 1;
            }
            MbwrMetadataStatus::Custom => counts[5] += 1,
        }
    }
    assert_eq!(counts, [18, 14, 16, 1, 16, 0]);
    assert_eq!(counts.iter().sum::<usize>(), 65);
}

#[test]
fn pets_response_and_sound_reject_inconsistent_pure_splits() {
    let pets = Pets::new().unwrap();
    let endpoint = pets.saturated_flash(115.0, 0.0).unwrap();
    assert!(pets.equilibrium_response(&endpoint).unwrap().is_none());
    assert!(pets.equilibrium_speed_of_sound(&endpoint).unwrap() > 0.0);
    assert!(pets.baseline_equilibrium_speed_of_sound(&endpoint).unwrap() > 0.0);

    let mut invalid_composition = endpoint.clone();
    invalid_composition.liquid.clear();
    invalid_composition.vapor[0] = 0.0;
    let mut invalid_amount = endpoint.clone();
    invalid_amount.liquid_fraction -= 5.0e-10;
    let mut off_curve = endpoint;
    off_curve.pressure *= 1.0 + 5.0e-7;
    for flash in [invalid_composition, invalid_amount, off_curve] {
        assert!(matches!(
            pets.equilibrium_properties(&flash),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            pets.equilibrium_response(&flash),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            pets.equilibrium_speed_of_sound(&flash),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            pets.baseline_equilibrium_speed_of_sound(&flash),
            Err(Error::InvalidInput(_))
        ));
    }
}

#[test]
fn pets_completion_saft_hooks_response_sound_and_higher_derivatives() {
    let pets = Pets::new().unwrap();
    assert_eq!(Pets::alpha_vdw(), PETS_ALPHA_VDW);
    assert_close(
        "PeTS alpha_vdw",
        Pets::alpha_vdw(),
        0.73463521003968,
        1e-15,
        1e-15,
    );

    // de Broglie scaling lambda(4T) = 0.5 * lambda(T)
    let l1 = pets.de_broglie_wavelength(100.0).unwrap();
    let l4 = pets.de_broglie_wavelength(400.0).unwrap();
    assert_close("PeTS de Broglie scaling", l4, 0.5 * l1, 1e-14, 1e-24);

    // Capped vs uncapped pair potential
    let (sigma, eps_k) = pets.parameters();
    let (u_uncap, f_uncap) = pets.potential(0.5 * sigma).unwrap();
    let (u_cap, f_cap) = pets.pair_potential(0.5 * sigma).unwrap();
    assert!(u_uncap > 500.0 * eps_k);
    assert_close("PeTS capped potential", u_cap, 500.0 * eps_k, 1e-14, 1e-12);
    assert_close(
        "PeTS force unchanged by pot cap",
        f_cap,
        f_uncap,
        1e-14,
        1e-6,
    );
    let (u_custom, _) = pets.pair_potential_with_cap(0.5 * sigma, 25.0).unwrap();
    assert_close("PeTS custom cap", u_custom, 25.0 * eps_k, 1e-14, 1e-12);

    // dispersion_tvn & hard_sphere_tvn FD + exact additivity to extensive F_res
    let t = 160.0;
    let v = 3.5e-4;
    let n = 1.7;
    let disp = pets.dispersion_tvn(t, v, n).unwrap();
    let hs = pets.hard_sphere_tvn(t, v, n).unwrap();
    let fres = pets.residual_helmholtz(t, v, n).unwrap();
    assert_close(
        "PeTS n*(hs+disp)==F",
        n * (hs.value + disp.value),
        fres.value,
        1e-13,
        1e-13,
    );
    assert_close(
        "PeTS n*(hs_V+disp_V)==F_V",
        n * (hs.dv + disp.dv),
        fres.dv,
        1e-12,
        1e-10,
    );
    assert_close(
        "PeTS n*(hs_VV+disp_VV)==F_VV",
        n * (hs.dvv + disp.dvv),
        fres.dvv,
        1e-12,
        1e-8,
    );
    assert_close(
        "PeTS product rule F_n",
        (hs.value + disp.value) + n * (hs.dn + disp.dn),
        fres.dn,
        1e-12,
        1e-12,
    );

    let dt = 1e-4 * t;
    let dv = 1e-5 * v;
    let dn = 1e-5 * n;
    for (label, eval) in [
        (
            "disp",
            Pets::dispersion_tvn
                as fn(&Pets, f64, f64, f64) -> thermopack_rs::Result<thermopack_rs::PureHelmholtz>,
        ),
        (
            "hs",
            Pets::hard_sphere_tvn
                as fn(&Pets, f64, f64, f64) -> thermopack_rs::Result<thermopack_rs::PureHelmholtz>,
        ),
    ] {
        let base = eval(&pets, t, v, n).unwrap();
        let tp = eval(&pets, t + dt, v, n).unwrap();
        let tm = eval(&pets, t - dt, v, n).unwrap();
        let vp = eval(&pets, t, v + dv, n).unwrap();
        let vm = eval(&pets, t, v - dv, n).unwrap();
        let np = eval(&pets, t, v, n + dn).unwrap();
        let nm = eval(&pets, t, v, n - dn).unwrap();
        assert_close(
            &format!("PeTS {label} dT"),
            base.dt,
            (tp.value - tm.value) / (2.0 * dt),
            1e-7,
            1e-10,
        );
        assert_close(
            &format!("PeTS {label} dV"),
            base.dv,
            (vp.value - vm.value) / (2.0 * dv),
            1e-7,
            1e-9,
        );
        assert_close(
            &format!("PeTS {label} dn"),
            base.dn,
            (np.value - nm.value) / (2.0 * dn),
            1e-7,
            1e-10,
        );
        assert_close(
            &format!("PeTS {label} dTT"),
            base.dtt,
            (tp.dt - tm.dt) / (2.0 * dt),
            1e-7,
            1e-10,
        );
        assert_close(
            &format!("PeTS {label} dTV"),
            base.dtv,
            (tp.dv - tm.dv) / (2.0 * dt),
            1e-7,
            1e-8,
        );
        assert_close(
            &format!("PeTS {label} dTn"),
            base.dtn,
            (tp.dn - tm.dn) / (2.0 * dt),
            1e-7,
            1e-10,
        );
        assert_close(
            &format!("PeTS {label} dVV"),
            base.dvv,
            (vp.dv - vm.dv) / (2.0 * dv),
            1e-7,
            1e-6,
        );
        assert_close(
            &format!("PeTS {label} dVn"),
            base.dvn,
            (vp.dn - vm.dn) / (2.0 * dv),
            1e-7,
            1e-8,
        );
        assert_close(
            &format!("PeTS {label} dnn"),
            base.dnn,
            (np.dn - nm.dn) / (2.0 * dn),
            1e-7,
            1e-10,
        );
    }

    // Third density derivative and F_VVV FD checks
    let prep = pets.prepare(t).unwrap();
    let rho = n / v;
    let drho = 1e-5 * rho;
    let a_rrr = prep.residual_density_third(rho).unwrap();
    let a_rrr_fd = (prep.residual_density(rho + drho).unwrap().drhorho
        - prep.residual_density(rho - drho).unwrap().drhorho)
        / (2.0 * drho);
    assert_close("PeTS a_rrr FD", a_rrr, a_rrr_fd, 1e-6, 1e-15);

    let f_vvv = prep.fres_vvv(v, n).unwrap();
    let f_vvv_fd = (prep.residual_helmholtz(v + dv, n).unwrap().dvv
        - prep.residual_helmholtz(v - dv, n).unwrap().dvv)
        / (2.0 * dv);
    assert_close("PeTS F_VVV FD", f_vvv, f_vvv_fd, 1e-6, 1e-4);

    // Homogeneous equilibrium response FD & homogeneous + 2-phase isentropic sound FD
    let fl_hom = pets.tp_flash(200.0, 2.0e6).unwrap();
    let resp = pets
        .equilibrium_response(&fl_hom)
        .unwrap()
        .expect("PeTS homogeneous response");
    let p_h = fl_hom.pressure;
    let dp = 1e-4 * p_h;
    let h_tp = pets
        .equilibrium_properties(&pets.tp_flash(200.0 + 1e-3, p_h).unwrap())
        .unwrap();
    let h_tm = pets
        .equilibrium_properties(&pets.tp_flash(200.0 - 1e-3, p_h).unwrap())
        .unwrap();
    let h_pp = pets
        .equilibrium_properties(&pets.tp_flash(200.0, p_h + dp).unwrap())
        .unwrap();
    let h_pm = pets
        .equilibrium_properties(&pets.tp_flash(200.0, p_h - dp).unwrap())
        .unwrap();
    assert_close(
        "PeTS hom Cp FD",
        resp.heat_capacity,
        (h_tp.enthalpy - h_tm.enthalpy) / 2e-3,
        1e-5,
        1e-6,
    );
    assert_close(
        "PeTS hom dV/dT FD",
        resp.volume_dt,
        (h_tp.volume - h_tm.volume) / 2e-3,
        1e-5,
        1e-11,
    );
    assert_close(
        "PeTS hom dV/dP FD",
        resp.volume_dp,
        (h_pp.volume - h_pm.volume) / (2.0 * dp),
        1e-5,
        1e-15,
    );

    let fl_2p = pets.saturated_flash(110.0, 0.35).unwrap();
    assert!(pets.equilibrium_response(&fl_2p).unwrap().is_none());
    let prop_2p = pets.equilibrium_properties(&fl_2p).unwrap();
    let c_2p = pets.equilibrium_speed_of_sound(&fl_2p).unwrap();
    let dp2 = 1e-4 * fl_2p.pressure;
    let sp2 = pets
        .equilibrium_properties(
            &pets
                .ps_flash(fl_2p.pressure + dp2, prop_2p.entropy)
                .unwrap(),
        )
        .unwrap();
    let sm2 = pets
        .equilibrium_properties(
            &pets
                .ps_flash(fl_2p.pressure - dp2, prop_2p.entropy)
                .unwrap(),
        )
        .unwrap();
    let dv_dp_s = (sp2.volume - sm2.volume) / (2.0 * dp2);
    let c_2p_fd = (-prop_2p.volume * prop_2p.volume / (pets.molar_mass() * dv_dp_s)).sqrt();
    assert_close("PeTS 2ph sound isentropic FD", c_2p, c_2p_fd, 1e-4, 1e-3);
}

#[test]
fn all_non_cubic_fres_vvv_and_lj_uv_boundary() {
    let cases: Vec<(&str, ThermoModel, f64, f64, Vec<f64>)> = vec![
        (
            "Cubic-PR",
            ThermoModel::init_cubic("C1,CO2", "PR", CubicInitOptions::default()).unwrap(),
            310.0,
            7.5e-4,
            vec![1.3, 0.7],
        ),
        (
            "Cubic-SW",
            ThermoModel::init_cubic("C1,CO2", "SW", CubicInitOptions::default()).unwrap(),
            310.0,
            7.5e-4,
            vec![1.3, 0.7],
        ),
        (
            "Cubic-PT",
            ThermoModel::init_cubic("C1,CO2", "PT", CubicInitOptions::default()).unwrap(),
            310.0,
            7.5e-4,
            vec![1.3, 0.7],
        ),
        (
            "Ideal",
            ThermoModel::init_ideal("C1,N2", None).unwrap(),
            300.0,
            2.0e-3,
            vec![1.1, 0.9],
        ),
        (
            "CPA-SRK-assoc",
            ThermoModel::init_cpa("H2O,C1", Some("SRK"), None, None, None).unwrap(),
            340.0,
            9.0e-4,
            vec![0.8, 1.2],
        ),
        (
            "CPA-PR-assoc",
            ThermoModel::init_cpa("H2O,CO2", Some("PR"), None, None, None).unwrap(),
            350.0,
            8.0e-4,
            vec![0.7, 1.1],
        ),
        (
            "PC-SAFT",
            ThermoModel::init_pcsaft("C1,NC6", None, false, false).unwrap(),
            330.0,
            9.5e-4,
            vec![0.9, 1.1],
        ),
        (
            "sPC-SAFT-assoc",
            ThermoModel::init_pcsaft("H2O,CO2", None, true, false).unwrap(),
            360.0,
            8.5e-4,
            vec![0.6, 0.9],
        ),
        (
            "PCP-SAFT-polar-assoc",
            ThermoModel::init_pcsaft("CO2,H2O", None, false, true).unwrap(),
            360.0,
            9.0e-4,
            vec![0.7, 0.8],
        ),
        (
            "SAFT-VR-Mie",
            ThermoModel::init_saftvrmie("C1,CO2", None).unwrap(),
            320.0,
            7.0e-4,
            vec![1.1, 0.7],
        ),
        (
            "SAFT-VR-Mie-assoc",
            ThermoModel::init_saftvrmie("H2O,C1", None).unwrap(),
            370.0,
            9.0e-4,
            vec![0.8, 0.9],
        ),
        (
            "SAFT-VRQ-Mie-quantum",
            ThermoModel::init_quantum_saftvrmie("H2,NE", Some(1), None, None).unwrap(),
            120.0,
            6.5e-4,
            vec![0.8, 0.6],
        ),
        (
            "ExtCSP-NIST_MEOS",
            ThermoModel::init_extcsp(
                "C1,C3",
                "SRK",
                "VDW",
                "Classic",
                "NIST_MEOS",
                "C3",
                None,
                None,
            )
            .unwrap(),
            330.0,
            1.1e-3,
            vec![1.2, 0.6],
        ),
        (
            "ExtCSP-MBWR32",
            ThermoModel::init_extcsp("C1,N2", "SRK", "VDW", "Classic", "MBWR32", "C1", None, None)
                .unwrap(),
            260.0,
            9.0e-4,
            vec![1.0, 0.5],
        ),
        (
            "ExtCSP-Cubic",
            ThermoModel::init_extcsp("C1,C3", "SRK", "VDW", "Classic", "SRK", "C3", None, None)
                .unwrap(),
            330.0,
            1.1e-3,
            vec![1.2, 0.6],
        ),
        (
            "Multiparameter-NIST_MEOS",
            ThermoModel::init_multiparameter("C3", "NIST_MEOS", "IIR").unwrap(),
            330.0,
            4.0e-3,
            vec![1.4],
        ),
        (
            "Multiparameter-LJ_MEOS",
            ThermoModel::init_multiparameter("AR", "LJ_MEOS", "DEFAULT").unwrap(),
            220.0,
            1.5e-3,
            vec![1.2],
        ),
        (
            "Multiparameter-LJTS_MEOS",
            ThermoModel::init_multiparameter("AR", "LJTS_MEOS", "DEFAULT").unwrap(),
            220.0,
            1.5e-3,
            vec![1.2],
        ),
        (
            "Multiparameter-LJTS-reduced",
            ThermoModel::from_eos(Multiparameter::reduced_lennard_jones_truncated_shifted())
                .unwrap(),
            1.5,
            8.0,
            vec![1.3],
        ),
        (
            "MBWR32",
            ThermoModel::init_multiparameter("C1", "MBWR32", "DEFAULT").unwrap(),
            250.0,
            8.5e-4,
            vec![1.3],
        ),
        (
            "MBWR19",
            ThermoModel::init_multiparameter("C3", "MBWR19", "DEFAULT").unwrap(),
            340.0,
            3.5e-3,
            vec![1.2],
        ),
        (
            "PeTS",
            ThermoModel::init_pets(None).unwrap(),
            200.0,
            1.5e-3,
            vec![1.4],
        ),
        (
            "LJS-BH",
            ThermoModel::init_ljs(Some("BH"), None).unwrap(),
            220.0,
            1.5e-3,
            vec![1.3],
        ),
        (
            "LJS-WCA",
            ThermoModel::init_ljs(Some("WCA"), None).unwrap(),
            220.0,
            1.5e-3,
            vec![1.3],
        ),
        (
            "LJS-UV",
            ThermoModel::init_ljs(Some("UV"), None).unwrap(),
            220.0,
            1.5e-3,
            vec![1.3],
        ),
        (
            "LJS-UF",
            ThermoModel::init_ljs(Some("UF"), None).unwrap(),
            220.0,
            1.5e-3,
            vec![1.3],
        ),
        (
            "LJ-UF",
            ThermoModel::init_lj(Some("UF"), None).unwrap(),
            220.0,
            1.5e-3,
            vec![1.3],
        ),
    ];

    for (label, model, t, v, n) in cases {
        let f_vvv = model.fres_vvv_tv(t, v, &n).unwrap();
        let dv = 1e-5 * v;
        let fp = model.fres_tv(t, v + dv, &n).unwrap();
        let fm = model.fres_tv(t, v - dv, &n).unwrap();
        let f_vvv_fd = (fp.f_vv - fm.f_vv) / (2.0 * dv);
        assert_close(&format!("{label} F_VVV FD"), f_vvv, f_vvv_fd, 5e-5, 1e-4);

        let p_ov = model
            .pressure_tv(t, v, &n, PropertyContribution::Overall)
            .unwrap();
        let p_res = model
            .pressure_tv(t, v, &n, PropertyContribution::Residual)
            .unwrap();
        let pp = model
            .pressure_tv(t, v + dv, &n, PropertyContribution::Overall)
            .unwrap();
        let pm = model
            .pressure_tv(t, v - dv, &n, PropertyContribution::Overall)
            .unwrap();
        let d2p_fd = (pp.dp_dv - pm.dp_dv) / (2.0 * dv);
        assert_close(
            &format!("{label} d2P/dV2 overall FD"),
            p_ov.d2p_dv2.expect("TV EOS must populate d2p_dv2"),
            d2p_fd,
            5e-5,
            1e-2,
        );
        let rgas = model.gas_constant();
        assert_close(
            &format!("{label} d2P/dV2 residual"),
            p_res
                .d2p_dv2
                .expect("TV EOS must populate residual d2p_dv2"),
            -rgas * t * f_vvv,
            1e-12,
            1e-6,
        );
    }

    // Fail-closed Error::Unsupported boundaries preserved for TP-only EOS and LJ-UV!
    let lk = ThermoModel::init_lee_kesler("C1,C3", None).unwrap();
    assert!(matches!(
        lk.fres_vvv_tv(340.0, 1.0e-3, &[0.7, 0.3]),
        Err(Error::Unsupported(_))
    ));
    let mix = ThermoModel::init_multiparameter("C3,R134A", "NIST_MEOS_MIX", "DEFAULT").unwrap();
    assert!(matches!(
        mix.fres_vvv_tv(330.0, 4.0e-3, &[0.5, 0.5]),
        Err(Error::Unsupported(_))
    ));
    assert!(matches!(
        ThermoModel::init_lj(Some("UV"), None),
        Err(Error::Unsupported(_)) | Err(Error::UnsupportedDetail(_))
    ));
    assert!(matches!(
        ThermoModel::init_lj(None, None),
        Err(Error::Unsupported(_)) | Err(Error::UnsupportedDetail(_))
    ));
}

#[test]
fn mbwr_stable_density_rejects_unstable_roots_and_recovers_bounded_physical_root() {
    // PRRT_kwDOVJkJcc7GvXuj: C3 at 407 K, 100 MPa and N2 at 139 K, 100 MPa must never
    // return mechanically unstable legacy roots; they must recover stable, pressure-closing
    // bounded physical roots while keeping baseline_stable_density intact.
    let c3 = Mbwr::new(MbwrKind::Mbwr32, "C3").unwrap();
    let crit_c3 = c3.source_density_parameters().unwrap();
    let c3_stab = c3.stable_density(407.0, 1.0e8, crit_c3).unwrap();
    assert!(c3_stab.density > 0.0 && c3_stab.density.is_finite());
    assert!(c3_stab.pressure_converged);
    assert!(c3_stab.mechanically_stable);
    assert!(c3_stab.pressure_density_derivative > 0.0);
    assert_close(
        "C3 407K 100MPa stable density",
        c3_stab.density,
        12_232.492_3,
        1e-4,
        1.0,
    );
    let c3_eq = c3
        .prepare_equilibrium(407.0, 4.5 * crit_c3.critical_density)
        .unwrap();
    let c3_v_ref = c3_eq.volume(1.0e8, Phase::MinimumGibbs).unwrap();
    assert_close(
        "C3 matches bounded TP",
        c3_stab.density,
        1.0 / c3_v_ref,
        1e-9,
        1e-6,
    );
    assert_eq!(
        c3_stab.path,
        thermopack_rs::MbwrDensityPath::BoundedPhysicalFallback
    );

    let n2 = Mbwr::new(MbwrKind::Mbwr32, "N2").unwrap();
    let crit_n2 = n2.source_density_parameters().unwrap();
    let n2_stab = n2.stable_density(139.0, 1.0e8, crit_n2).unwrap();
    assert!(n2_stab.density > 0.0 && n2_stab.density.is_finite());
    assert!(n2_stab.pressure_converged);
    assert!(n2_stab.mechanically_stable);
    assert!(n2_stab.pressure_density_derivative > 0.0);
    assert!(
        n2_stab.density < 50_000.0,
        "must not return spurious 120k mol/m3 root: {n2_stab:?}"
    );
    let n2_eq = n2
        .prepare_equilibrium(139.0, 4.5 * crit_n2.critical_density)
        .unwrap();
    let n2_v_ref = n2_eq.volume(1.0e8, Phase::MinimumGibbs).unwrap();
    assert_close(
        "N2 matches bounded TP",
        n2_stab.density,
        1.0 / n2_v_ref,
        1e-9,
        1e-6,
    );

    // Baseline path remains preserved for exact source parity on C1 at 150 K, 1 MPa.
    let c1 = Mbwr::new(MbwrKind::Mbwr32, "C1").unwrap();
    let crit_c1 = c1.source_density_parameters().unwrap();
    let c1_base = c1.baseline_stable_density(150.0, 1.0e6, crit_c1).unwrap();
    let c1_phys = c1.stable_density(150.0, 1.0e6, crit_c1).unwrap();
    assert_eq!(c1_base.phase, Phase::Liquid);
    assert_eq!(c1_phys.phase, Phase::Vapor);
    assert!(c1_phys.mechanically_stable && c1_phys.pressure_converged);
}

#[test]
fn mbwr_find_extremum_and_meta_extrem_certify_residual_and_curvature() {
    // PRRT_kwDOVJkJcc7GvXul: stalled pressure-cap backtracking must NOT report found=true.
    let c1 = Mbwr::new(MbwrKind::Mbwr32, "C1").unwrap();
    let crit = c1.source_density_parameters().unwrap();
    let prep_150 = c1.prepare_baseline_density(150.0, crit).unwrap();
    let capped = prep_150.find_extremum(1.0e6, Phase::Vapor, 1.0e-3).unwrap();
    assert!(
        !capped.found,
        "pressure-cap stalled point (dP/drho={}) must not be certified as spinodal: {capped:?}",
        capped.pressure_density_derivative
    );
    assert!(capped.pressure_density_derivative > 100.0);

    // True vapor spinodal at 150 K, p_in = 2.0 MPa (> P_spin_vap) IS certified with d^2P/drho^2 < 0.
    let ext_v = prep_150.find_extremum(2.0e6, Phase::Vapor, 1.0e-3).unwrap();
    assert!(ext_v.found);
    let warm_capped = prep_150
        .find_extremum(1.0e6, Phase::Vapor, ext_v.density)
        .unwrap();
    assert!(!warm_capped.found, "{warm_capped:?}");
    let warm_valid = prep_150
        .find_extremum(2.0e6, Phase::Vapor, ext_v.density)
        .unwrap();
    assert!(warm_valid.found);
    assert_close(
        "warm vapor spinodal",
        warm_valid.density,
        ext_v.density,
        1e-12,
        1e-8,
    );
    let qv = c1
        .prepare(150.0)
        .unwrap()
        .pressure_density(ext_v.density)
        .unwrap();
    assert!(qv.drho.abs() < 1e-3);
    assert!(qv.drhorho < 0.0, "vapor spinodal must be concave: {qv:?}");
    let meta_v = prep_150.density_meta_extrem(2.0e6, Phase::Vapor).unwrap();
    assert_eq!(meta_v.path, thermopack_rs::MbwrDensityPath::MetaExtremum);
    assert_close("meta_v density", meta_v.density, ext_v.density, 1e-9, 1e-6);

    // True liquid spinodal at 185 K, p_in = 1.0 MPa (< P_spin_liq) IS certified with d^2P/drho^2 > 0.
    let prep_185 = c1.prepare_baseline_density(185.0, crit).unwrap();
    let ext_l = prep_185
        .find_extremum(1.0e6, Phase::Liquid, 18_000.0)
        .unwrap();
    assert!(ext_l.found);
    let ql = c1
        .prepare(185.0)
        .unwrap()
        .pressure_density(ext_l.density)
        .unwrap();
    assert!(ql.drho.abs() < 1e-2);
    assert!(ql.drhorho > 0.0, "liquid spinodal must be convex: {ql:?}");

    // Liquid negative-pressure seed where P < 0 and dP/drho > 0 must NOT falsely report found=true.
    let neg_p_liq = prep_150
        .find_extremum(1.0e5, Phase::Liquid, 18_500.0)
        .unwrap();
    if neg_p_liq.found {
        let q = c1
            .prepare(150.0)
            .unwrap()
            .pressure_density(neg_p_liq.density)
            .unwrap();
        assert!(
            q.drho.abs() < 1e-2 && q.drhorho > 0.0,
            "any found=true must certify spinodal: {q:?}"
        );
    }
    // Supercritical T > Tc has no spinodal; find_extremum must return found=false and
    // density_meta_extrem must NOT publish MetaExtremum.
    let prep_super = c1.prepare_baseline_density(250.0, crit).unwrap();
    let sup_v = prep_super
        .find_extremum(5.0e6, Phase::Vapor, 1.0e-3)
        .unwrap();
    assert!(!sup_v.found);
    let sup_meta = prep_super.density_meta_extrem(5.0e6, Phase::Vapor).unwrap();
    assert_ne!(sup_meta.path, thermopack_rs::MbwrDensityPath::MetaExtremum);
}

#[test]
fn mbwr_near_critical_and_saturated_endpoint_ph_ps_roundtrips() {
    let fluid = MbwrFluid::new(MbwrKind::Mbwr32, "C1").unwrap();

    // PRRT_kwDOVJkJcc7GvXum repro A: near-critical forward-reachable saturated state.
    let t_nc = 190.5535317666352;
    let sat_nc = fluid.saturated_flash(t_nc, 0.5).unwrap();
    let props_nc = fluid.equilibrium_properties(&sat_nc).unwrap();
    let ph_nc = fluid.ph_flash(sat_nc.pressure, props_nc.enthalpy).unwrap();
    let ps_nc = fluid.ps_flash(sat_nc.pressure, props_nc.entropy).unwrap();
    assert_eq!(ph_nc.phase, FlashPhase::TwoPhase);
    assert_eq!(ps_nc.phase, FlashPhase::TwoPhase);
    assert_close("near-crit PH T", ph_nc.temperature, t_nc, 1e-7, 1e-5);
    assert_close("near-crit PS T", ps_nc.temperature, t_nc, 1e-7, 1e-5);
    assert_close("near-crit PH beta", ph_nc.vapor_fraction, 0.5, 1e-4, 1e-4);
    assert_close("near-crit PS beta", ps_nc.vapor_fraction, 0.5, 1e-4, 1e-4);
    let ph_nc_props = fluid.equilibrium_properties(&ph_nc).unwrap();
    let ps_nc_props = fluid.equilibrium_properties(&ps_nc).unwrap();
    assert_close(
        "near-crit PH H closure",
        ph_nc_props.enthalpy,
        props_nc.enthalpy,
        1e-6,
        1e-3,
    );
    assert_close(
        "near-crit PS S closure",
        ps_nc_props.entropy,
        props_nc.entropy,
        1e-6,
        1e-5,
    );

    // PRRT_kwDOVJkJcc7GvXum repro B: homogeneous state at subcritical P very close to Pc.
    let p_near_pc = 4_598_869.970_439_455_5;
    let hom_nc = fluid.tp_flash(250.0, p_near_pc).unwrap();
    let hom_props = fluid.equilibrium_properties(&hom_nc).unwrap();
    let ph_hom = fluid.ph_flash(p_near_pc, hom_props.enthalpy).unwrap();
    let ps_hom = fluid.ps_flash(p_near_pc, hom_props.entropy).unwrap();
    assert_close("near-Pc hom PH T", ph_hom.temperature, 250.0, 1e-7, 1e-5);
    assert_close("near-Pc hom PS T", ps_hom.temperature, 250.0, 1e-7, 1e-5);
    assert_ne!(ph_hom.phase, FlashPhase::TwoPhase);
    assert_ne!(ps_hom.phase, FlashPhase::TwoPhase);
    let ph_hom_props = fluid.equilibrium_properties(&ph_hom).unwrap();
    let ps_hom_props = fluid.equilibrium_properties(&ps_hom).unwrap();
    assert_close(
        "near-Pc hom PH H",
        ph_hom_props.enthalpy,
        hom_props.enthalpy,
        1e-8,
        1e-5,
    );
    assert_close(
        "near-Pc hom PS S",
        ps_hom_props.entropy,
        hom_props.entropy,
        1e-8,
        1e-7,
    );

    // PRRT_kwDOVJkJcc7GvXuq: both saturated endpoints (beta=0.0 and beta=1.0) must remain
    // TwoPhase with equilibrium_response == None and matching two-phase speed of sound!
    for &beta in &[0.0, 1.0] {
        let fl = fluid.saturated_flash(150.0, beta).unwrap();
        let props = fluid.equilibrium_properties(&fl).unwrap();
        let c_ref = fluid.equilibrium_speed_of_sound(&fl).unwrap();
        assert!(fluid.equilibrium_response(&fl).unwrap().is_none());

        let ph = fluid.ph_flash(fl.pressure, props.enthalpy).unwrap();
        assert_eq!(
            ph.phase,
            FlashPhase::TwoPhase,
            "PH endpoint beta={beta} must stay TwoPhase"
        );
        assert!(fluid.equilibrium_response(&ph).unwrap().is_none());
        assert_close(
            &format!("PH endpoint beta={beta} q"),
            ph.vapor_fraction,
            beta,
            1e-7,
            1e-7,
        );
        assert_close(
            &format!("PH endpoint beta={beta} sound"),
            fluid.equilibrium_speed_of_sound(&ph).unwrap(),
            c_ref,
            1e-5,
            1e-4,
        );

        let ps = fluid.ps_flash(fl.pressure, props.entropy).unwrap();
        assert_eq!(
            ps.phase,
            FlashPhase::TwoPhase,
            "PS endpoint beta={beta} must stay TwoPhase"
        );
        assert!(fluid.equilibrium_response(&ps).unwrap().is_none());
        assert_close(
            &format!("PS endpoint beta={beta} q"),
            ps.vapor_fraction,
            beta,
            1e-7,
            1e-7,
        );
        assert_close(
            &format!("PS endpoint beta={beta} sound"),
            fluid.equilibrium_speed_of_sound(&ps).unwrap(),
            c_ref,
            1e-5,
            1e-4,
        );
    }
}

#[test]
fn meos_ideal_mixture_trace_moles_and_selective_facade_equivalence() {
    // PRRT_kwDOVJkJcc7GvXur: representable positive trace moles below LOG_CUTOFF (1e-100)
    // must use exact analytic logarithmic identities in BOTH TV ideal_helmholtz_tv and TP total_tp.
    let mix = MultiparameterIdealMixture::new(&["C3", "R134A"]).unwrap();
    let t = 330.0;
    let v = 0.006;
    let n_tv = [1.4, 1.0e-160];
    let fid = mix.ideal_helmholtz_tv(t, v, &n_tv).unwrap();
    assert!(
        fid.all_finite(),
        "trace n=1e-160 TV ideal Helmholtz must be finite"
    );
    assert_close("trace F_nn[1,1]", fid.f_nn[3], 1.0e160, 1e-13, 1.0);
    assert_close("trace F_Vn[1]", fid.f_vn[1], -1.0 / v, 1e-13, 1e-12);
    assert_close("trace F_V", fid.f_v, -(n_tv[0] + n_tv[1]) / v, 1e-13, 1e-12);
    assert_close(
        "trace F_VV",
        fid.f_vv,
        (n_tv[0] + n_tv[1]) / (v * v),
        1e-13,
        1e-10,
    );
    // Exact Euler identity: n . F_n = F + sum(n) (for ideal gas: sum n_i (a0_i + 1) = F + N)
    let n_dot_fn = n_tv[0] * fid.f_n[0] + n_tv[1] * fid.f_n[1];
    assert_close(
        "trace TV Euler",
        n_dot_fn,
        fid.f + n_tv[0] + n_tv[1],
        1e-13,
        1e-12,
    );

    // Pure Multiparameter::ideal_helmholtz also handles trace moles without 1/rho^2 overflow.
    let c3 = Multiparameter::new("C3").unwrap();
    let pure_fid = c3.prepare(t).unwrap().ideal_helmholtz(v, 1.0e-160).unwrap();
    assert_close("pure trace F_nn", pure_fid.dnn, 1.0e160, 1e-13, 1.0);
    assert_close("pure trace F_Vn", pure_fid.dvn, -1.0 / v, 1e-13, 1e-12);

    // Strictly positive trace below LOG_CUTOFF in TP total_tp: exact mixing & exact Hessian!
    let p = 5.0e5;
    let n_tp = [1.4, 1.0e-120];
    let st_trace = mix.total_tp(t, p, &n_tp, Phase::Vapor).unwrap();
    let total_n = n_tp[0] + n_tp[1];
    let expected_dmu2_dn2 = R * t * (1.0 / n_tp[1] - 1.0 / total_n);
    assert_close(
        "trace TP dmu2/dn2",
        st_trace.chemical_potentials_dn[3],
        expected_dmu2_dn2,
        1e-12,
        1.0,
    );
    // Exact Euler summability G = sum n_i * mu_i even at n_2 = 1e-120!
    let euler_g =
        n_tp[0] * st_trace.chemical_potentials[0] + n_tp[1] * st_trace.chemical_potentials[1];
    assert_close(
        "trace TP Euler G",
        euler_g,
        st_trace.gibbs_energy,
        1e-13,
        1e-10,
    );

    // Documented zero-mole convention preserved identically when n_i == 0.0!
    let n_zero = [1.4, 0.0];
    let st_zero = mix.total_tp(t, p, &n_zero, Phase::Vapor).unwrap();
    let expected_zero_dmu2 = R * t * (1.0 / (1.0e-100 * 1.4) - 1.0 / 1.4);
    assert_close(
        "zero-mole TP dmu2/dn2",
        st_zero.chemical_potentials_dn[3],
        expected_zero_dmu2,
        1e-12,
        1.0,
    );
    let fid_zero = mix.ideal_helmholtz_tv(t, v, &n_zero).unwrap();
    assert_close("zero-mole TV F_nn", fid_zero.f_nn[3], 1.0e100, 1e-12, 1.0);

    // Selective ThermoModel facade routes must match MultiparameterIdealMixture::total_tp
    // across Vapor, Liquid, and MinimumGibbs!
    let tm = ThermoModel::init_multiparameter("C3,R134A", "NIST_MEOS_MIX", "IIR").unwrap();
    let mix_iir =
        MultiparameterIdealMixture::with_reference_state(&["C3", "R134A"], MeosReferenceState::Iir)
            .unwrap();
    let z = [0.6, 0.4];
    for phase in [Phase::Vapor, Phase::Liquid, Phase::MinimumGibbs] {
        let st = mix_iir.total_tp(320.0, 8.0e5, &z, phase).unwrap();
        let vol_scalar = tm.volume_tp_value(320.0, 8.0e5, &z, phase).unwrap();
        assert_close(
            "facade volume_tp_value",
            vol_scalar,
            st.volume,
            1e-14,
            1e-16,
        );

        let zf = tm.zfac(320.0, 8.0e5, &z, phase).unwrap();
        assert_close(
            "facade z",
            zf.value,
            st.compressibility_factor,
            1e-14,
            1e-15,
        );
        assert_close(
            "facade dzdt",
            zf.dt,
            st.compressibility_factor_dt,
            1e-14,
            1e-15,
        );
        assert_close(
            "facade dzdp",
            zf.dp,
            st.compressibility_factor_dp,
            1e-14,
            1e-18,
        );
        for i in 0..2 {
            assert_close(
                "facade dzdn",
                zf.dn[i],
                st.compressibility_factor_dn[i],
                1e-14,
                1e-15,
            );
        }

        let th = tm.thermo(320.0, 8.0e5, &z, phase).unwrap();
        assert_close("facade thermo v", th.volume, st.volume, 1e-14, 1e-16);
        for i in 0..2 {
            assert_close(
                "facade ln_phi",
                th.ln_phi[i],
                st.ln_fugacity_coefficients[i],
                1e-14,
                1e-15,
            );
            assert_close(
                "facade dlnphi_dt",
                th.dlnphi_dt[i],
                st.ln_fugacity_coefficients_dt[i],
                1e-14,
                1e-15,
            );
            assert_close(
                "facade dlnphi_dp",
                th.dlnphi_dp[i],
                st.ln_fugacity_coefficients_dp[i],
                1e-14,
                1e-18,
            );
        }

        let h_tot = tm.enthalpy(320.0, 8.0e5, &z, phase, false).unwrap();
        let h_res = tm.enthalpy(320.0, 8.0e5, &z, phase, true).unwrap();
        let s_tot = tm.entropy(320.0, 8.0e5, &z, phase, false).unwrap();
        let s_res = tm.entropy(320.0, 8.0e5, &z, phase, true).unwrap();
        let g_tot = tm.gibbs(320.0, 8.0e5, &z, phase, false).unwrap();
        let g_res = tm.residual_gibbs(320.0, 8.0e5, &z, phase).unwrap();
        assert_close("facade H tot", h_tot.value, st.enthalpy, 1e-13, 1e-9);
        assert_close(
            "facade H res",
            h_res.value,
            st.residual_enthalpy,
            1e-13,
            1e-9,
        );
        assert_close("facade S tot", s_tot.value, st.entropy, 1e-13, 1e-11);
        assert_close(
            "facade S res",
            s_res.value,
            st.residual_entropy,
            1e-13,
            1e-11,
        );
        assert_close("facade G tot", g_tot.value, st.gibbs_energy, 1e-13, 1e-9);
        assert_close(
            "facade G res",
            g_res.value,
            st.residual_gibbs_energy,
            1e-13,
            1e-9,
        );
        for i in 0..2 {
            assert_close("facade H_dn", h_tot.dn[i], st.enthalpy_dn[i], 1e-13, 1e-9);
            assert_close("facade S_dn", s_tot.dn[i], st.entropy_dn[i], 1e-13, 1e-11);
            assert_close(
                "facade mu",
                g_tot.dn[i],
                st.chemical_potentials[i],
                1e-13,
                1e-9,
            );
        }
    }
}

#[test]
fn mbwr_caloric_endpoint_closure_and_nonmonotone_near_critical_probes() {
    let fluid = MbwrFluid::new(MbwrKind::Mbwr32, "C1").unwrap();
    let default_tol = thermopack_rs::CaloricFlashOptions::default().scaled_tolerance;

    // PRRT_kwDOVJkJcc7GxeQ3 + PRRT_kwDOVJkJcc7Gxxgb: homogeneous states just outside BOTH
    // near-critical endpoints (-1e-8 K, -1e-9 K, +1e-8 K, +1e-9 K) must NOT be snapped into
    // TwoPhase; they must recover homogeneous phase, response, sound, and public
    // `equilibrium_properties(&fl)` readback must close H/S within the exact caller tolerance!
    let t_nc = 190.553_531_766_635_2;
    let p_nc = fluid.saturated_flash(t_nc, 0.5).unwrap().pressure;
    for (label, dt_off, expected_phase) in [
        ("near-crit liquid -1e-8 K", -1.0e-8, FlashPhase::Liquid),
        ("near-crit liquid -1e-9 K", -1.0e-9, FlashPhase::Liquid),
        ("near-crit liquid -1e-10 K", -1.0e-10, FlashPhase::Liquid),
        ("near-crit vapor +1e-8 K", 1.0e-8, FlashPhase::Vapor),
        ("near-crit vapor +1e-9 K", 1.0e-9, FlashPhase::Vapor),
        ("near-crit vapor +1e-10 K", 1.0e-10, FlashPhase::Vapor),
    ] {
        let fl_fwd = fluid.tp_flash(t_nc + dt_off, p_nc).unwrap();
        assert_eq!(fl_fwd.phase, expected_phase, "{label} forward phase");
        let props_fwd = fluid.equilibrium_properties(&fl_fwd).unwrap();
        let resp_fwd = fluid
            .equilibrium_response(&fl_fwd)
            .unwrap()
            .expect("homogeneous forward response");
        let c_fwd = fluid.equilibrium_speed_of_sound(&fl_fwd).unwrap();

        let ph = fluid.ph_flash(p_nc, props_fwd.enthalpy).unwrap();
        assert_eq!(
            ph.phase, expected_phase,
            "{label} PH must remain homogeneous"
        );
        let ph_v = if expected_phase == FlashPhase::Liquid {
            ph.liquid_volume.expect("liquid volume")
        } else {
            ph.vapor_volume.expect("vapor volume")
        };
        let ph_tv = fluid.caloric_tv(ph.temperature, ph_v, 1.0).unwrap();
        assert!(
            (ph_tv.enthalpy.value - props_fwd.enthalpy).abs() <= default_tol * R * ph.temperature,
            "{label} PH TV residual exceeded tolerance: diff={}",
            (ph_tv.enthalpy.value - props_fwd.enthalpy).abs()
        );
        let ph_props = fluid.equilibrium_properties(&ph).unwrap();
        assert!(
            (ph_props.enthalpy - props_fwd.enthalpy).abs() <= default_tol * R * ph.temperature,
            "{label} PH public equilibrium_properties exceeded caller tolerance: diff={}, tol={}",
            (ph_props.enthalpy - props_fwd.enthalpy).abs(),
            default_tol * R * ph.temperature
        );
        assert_close(
            &format!("{label} PH public volume"),
            ph_props.volume,
            ph_v,
            1e-14,
            1e-16,
        );
        let ph_resp = fluid
            .equilibrium_response(&ph)
            .unwrap()
            .expect("homogeneous PH response");
        assert_close(
            &format!("{label} PH Cp"),
            ph_resp.heat_capacity,
            resp_fwd.heat_capacity,
            2e-4,
            1.0,
        );
        assert_close(
            &format!("{label} PH sound"),
            fluid.equilibrium_speed_of_sound(&ph).unwrap(),
            c_fwd,
            1e-4,
            1e-2,
        );

        let ps = fluid.ps_flash(p_nc, props_fwd.entropy).unwrap();
        assert_eq!(
            ps.phase, expected_phase,
            "{label} PS must remain homogeneous"
        );
        let ps_v = if expected_phase == FlashPhase::Liquid {
            ps.liquid_volume.expect("liquid volume")
        } else {
            ps.vapor_volume.expect("vapor volume")
        };
        let ps_tv = fluid.caloric_tv(ps.temperature, ps_v, 1.0).unwrap();
        assert!(
            (ps_tv.entropy.value - props_fwd.entropy).abs() <= default_tol * R,
            "{label} PS TV residual exceeded tolerance: diff={}",
            (ps_tv.entropy.value - props_fwd.entropy).abs()
        );
        let ps_props = fluid.equilibrium_properties(&ps).unwrap();
        assert!(
            (ps_props.entropy - props_fwd.entropy).abs() <= default_tol * R,
            "{label} PS public equilibrium_properties exceeded caller tolerance: diff={}, tol={}",
            (ps_props.entropy - props_fwd.entropy).abs(),
            default_tol * R
        );
        assert_close(
            &format!("{label} PS public volume"),
            ps_props.volume,
            ps_v,
            1e-14,
            1e-16,
        );
        let ps_resp = fluid
            .equilibrium_response(&ps)
            .unwrap()
            .expect("homogeneous PS response");
        assert_close(
            &format!("{label} PS Cp"),
            ps_resp.heat_capacity,
            resp_fwd.heat_capacity,
            2e-4,
            1.0,
        );
        assert_close(
            &format!("{label} PS sound"),
            fluid.equilibrium_speed_of_sound(&ps).unwrap(),
            c_fwd,
            1e-4,
            1e-2,
        );
    }

    // Explicit tighter caller tolerance (1e-11) must also close on public equilibrium_properties readback.
    let tight_opts = thermopack_rs::CaloricFlashOptions {
        scaled_tolerance: 1.0e-11,
        ..thermopack_rs::CaloricFlashOptions::default()
    };
    let fl_tight_fwd = fluid.tp_flash(t_nc - 1.0e-9, p_nc).unwrap();
    let props_tight_fwd = fluid.equilibrium_properties(&fl_tight_fwd).unwrap();
    let ph_tight = fluid
        .ph_flash_with_options(p_nc, props_tight_fwd.enthalpy, tight_opts)
        .unwrap();
    let ps_tight = fluid
        .ps_flash_with_options(p_nc, props_tight_fwd.entropy, tight_opts)
        .unwrap();
    assert_eq!(ph_tight.phase, FlashPhase::Liquid);
    assert_eq!(ps_tight.phase, FlashPhase::Liquid);
    assert!(
        (fluid.equilibrium_properties(&ph_tight).unwrap().enthalpy - props_tight_fwd.enthalpy)
            .abs()
            <= tight_opts.scaled_tolerance * R * ph_tight.temperature
    );
    assert!(
        (fluid.equilibrium_properties(&ps_tight).unwrap().entropy - props_tight_fwd.entropy).abs()
            <= tight_opts.scaled_tolerance * R
    );

    // Tampered stored volume on a homogeneous FlashResult must be rejected and recomputed.
    let mut tampered = fluid.tp_flash(150.0, 2.0e6).unwrap();
    let expected_v = tampered.liquid_volume.unwrap();
    tampered.liquid_volume = Some(expected_v * 1.5);
    let tampered_props = fluid.equilibrium_properties(&tampered).unwrap();
    assert_close(
        "tampered volume recomputed",
        tampered_props.volume,
        expected_v,
        1e-12,
        1e-12,
    );

    // PRRT_kwDOVJkJcc7Gxxgd: BOTH exact near-critical saturated endpoints (beta = 0.0 and 1.0)
    // must round-trip through PH and PS as TwoPhase with exact caller caloric closure,
    // equilibrium_response == None, and matching two-phase equilibrium sound speed.
    for &beta in &[0.0_f64, 1.0] {
        let sat_ep = fluid.saturated_flash(t_nc, beta).unwrap();
        let props_ep = fluid.equilibrium_properties(&sat_ep).unwrap();
        let c_ep = fluid.equilibrium_speed_of_sound(&sat_ep).unwrap();
        assert!(fluid.equilibrium_response(&sat_ep).unwrap().is_none());

        let ph_ep = fluid.ph_flash(sat_ep.pressure, props_ep.enthalpy).unwrap();
        assert_eq!(
            ph_ep.phase,
            FlashPhase::TwoPhase,
            "near-crit PH endpoint beta={beta} must remain TwoPhase"
        );
        assert!(fluid.equilibrium_response(&ph_ep).unwrap().is_none());
        assert_close(
            &format!("near-crit PH endpoint beta={beta} q"),
            ph_ep.vapor_fraction,
            beta,
            1e-4,
            1e-4,
        );
        let ph_ep_props = fluid.equilibrium_properties(&ph_ep).unwrap();
        assert!(
            (ph_ep_props.enthalpy - props_ep.enthalpy).abs() <= default_tol * R * ph_ep.temperature,
            "near-crit PH endpoint beta={beta} H residual diff={}",
            (ph_ep_props.enthalpy - props_ep.enthalpy).abs()
        );
        assert_close(
            &format!("near-crit PH endpoint beta={beta} sound"),
            fluid.equilibrium_speed_of_sound(&ph_ep).unwrap(),
            c_ep,
            1e-3,
            0.2,
        );

        let ps_ep = fluid.ps_flash(sat_ep.pressure, props_ep.entropy).unwrap();
        assert_eq!(
            ps_ep.phase,
            FlashPhase::TwoPhase,
            "near-crit PS endpoint beta={beta} must remain TwoPhase"
        );
        assert!(fluid.equilibrium_response(&ps_ep).unwrap().is_none());
        assert_close(
            &format!("near-crit PS endpoint beta={beta} q"),
            ps_ep.vapor_fraction,
            beta,
            1e-4,
            1e-4,
        );
        let ps_ep_props = fluid.equilibrium_properties(&ps_ep).unwrap();
        assert!(
            (ps_ep_props.entropy - props_ep.entropy).abs() <= default_tol * R,
            "near-crit PS endpoint beta={beta} S residual diff={}",
            (ps_ep_props.entropy - props_ep.entropy).abs()
        );
        assert_close(
            &format!("near-crit PS endpoint beta={beta} sound"),
            fluid.equilibrium_speed_of_sound(&ps_ep).unwrap(),
            c_ep,
            1e-3,
            0.2,
        );
    }

    // Both sides of both ordinary endpoints at 150 K (saturated endpoints stay TwoPhase with
    // exact caloric closure; neighboring subcooled liquid & superheated vapor stay homogeneous).
    let p_150 = fluid.saturated_flash(150.0, 0.0).unwrap().pressure;
    for (label, dt_off, expected_phase) in [
        ("150K subcooled liquid", -1.0e-5, FlashPhase::Liquid),
        ("150K superheated vapor", 1.0e-5, FlashPhase::Vapor),
    ] {
        let fl_fwd = fluid.tp_flash(150.0 + dt_off, p_150).unwrap();
        let props_fwd = fluid.equilibrium_properties(&fl_fwd).unwrap();
        let c_fwd = fluid.equilibrium_speed_of_sound(&fl_fwd).unwrap();
        let ph = fluid.ph_flash(p_150, props_fwd.enthalpy).unwrap();
        let ps = fluid.ps_flash(p_150, props_fwd.entropy).unwrap();
        assert_eq!(ph.phase, expected_phase, "{label} PH phase");
        assert_eq!(ps.phase, expected_phase, "{label} PS phase");
        assert!(fluid.equilibrium_response(&ph).unwrap().is_some());
        assert!(fluid.equilibrium_response(&ps).unwrap().is_some());
        assert_close(
            &format!("{label} PH sound"),
            fluid.equilibrium_speed_of_sound(&ph).unwrap(),
            c_fwd,
            1e-5,
            1e-3,
        );
        assert_close(
            &format!("{label} PS sound"),
            fluid.equilibrium_speed_of_sound(&ps).unwrap(),
            c_fwd,
            1e-5,
            1e-3,
        );
    }

    // PRRT_kwDOVJkJcc7GxeQ4 + PRRT_kwDOVJkJcc7Gxxgg: forward-reachable ultra-near-critical
    // coexistence states (including 5e-10, 3e-10, 2e-10 and non-ladder intermediates) must
    // resolve cleanly with accurate split, exact public caloric closure, and consistent sound.
    let crit = fluid.mbwr().critical_point().unwrap();
    for &eps in &[7.0e-10_f64, 5.0e-10, 3.0e-10, 2.5e-10, 2.0e-10] {
        let t_sub = crit.temperature * (1.0 - eps);
        let sat_sub = fluid.saturated_flash(t_sub, 0.5).unwrap();
        let props_sub = fluid.equilibrium_properties(&sat_sub).unwrap();
        let c_sub = fluid.equilibrium_speed_of_sound(&sat_sub).unwrap();
        assert!(fluid.equilibrium_response(&sat_sub).unwrap().is_none());

        let ph_sub = fluid
            .ph_flash(sat_sub.pressure, props_sub.enthalpy)
            .unwrap();
        let ps_sub = fluid.ps_flash(sat_sub.pressure, props_sub.entropy).unwrap();
        assert_eq!(ph_sub.phase, FlashPhase::TwoPhase, "eps={eps:.1e} PH phase");
        assert_eq!(ps_sub.phase, FlashPhase::TwoPhase, "eps={eps:.1e} PS phase");
        assert!(fluid.equilibrium_response(&ph_sub).unwrap().is_none());
        assert!(fluid.equilibrium_response(&ps_sub).unwrap().is_none());

        let ph_sub_props = fluid.equilibrium_properties(&ph_sub).unwrap();
        let ps_sub_props = fluid.equilibrium_properties(&ps_sub).unwrap();
        assert!(
            (ph_sub_props.enthalpy - props_sub.enthalpy).abs()
                <= default_tol * R * ph_sub.temperature,
            "eps={eps:.1e} PH public closure diff={}",
            (ph_sub_props.enthalpy - props_sub.enthalpy).abs()
        );
        assert!(
            (ps_sub_props.entropy - props_sub.entropy).abs() <= default_tol * R,
            "eps={eps:.1e} PS public closure diff={}",
            (ps_sub_props.entropy - props_sub.entropy).abs()
        );
        assert_close(
            &format!("eps={eps:.1e} PH T"),
            ph_sub.temperature,
            t_sub,
            1e-9,
            1e-8,
        );
        assert_close(
            &format!("eps={eps:.1e} PS T"),
            ps_sub.temperature,
            t_sub,
            1e-9,
            1e-8,
        );
        assert_close(
            &format!("eps={eps:.1e} PH beta"),
            ph_sub.vapor_fraction,
            0.5,
            5e-3,
            5e-3,
        );
        assert_close(
            &format!("eps={eps:.1e} PS beta"),
            ps_sub.vapor_fraction,
            0.5,
            5e-3,
            5e-3,
        );
        assert_close(
            &format!("eps={eps:.1e} PH sound"),
            fluid.equilibrium_speed_of_sound(&ph_sub).unwrap(),
            c_sub,
            2e-2,
            2.0,
        );
        assert_close(
            &format!("eps={eps:.1e} PS sound"),
            fluid.equilibrium_speed_of_sound(&ps_sub).unwrap(),
            c_sub,
            2e-2,
            2.0,
        );
    }

    // Genuinely unresolved near-critical target inside the unresolvable band fails closed.
    let p_unresolved = crit.pressure * (1.0 - 1.0e-14);
    let h_crit = fluid
        .caloric_tv(crit.temperature, crit.volume, 1.0)
        .unwrap()
        .enthalpy
        .value;
    assert!(
        fluid.ph_flash(p_unresolved, h_crit).is_err(),
        "unresolved near-critical latent target must fail closed"
    );
}

#[test]
fn meos_ideal_mixture_canonical_min_gibbs_decision_near_coexistence() {
    // PRRT_kwDOVJkJcc7GxeQ6: at a near-coexistence discontinuity, direct total_tp and EVERY
    // selective ThermoModel facade route (including thermo phase reporting) must select the
    // exact same branch and full payload, independent of ideal-gas reference state.
    let z = [0.6, 0.4];
    let t = 320.0;
    let p_coex = 1_434_400.025_315_989;

    let mix_iir =
        MultiparameterIdealMixture::with_reference_state(&["C3", "R134A"], MeosReferenceState::Iir)
            .unwrap();
    let tm_iir = ThermoModel::init_multiparameter("C3,R134A", "NIST_MEOS_MIX", "IIR").unwrap();
    let mix_def = MultiparameterIdealMixture::new(&["C3", "R134A"]).unwrap();
    let tm_def = ThermoModel::init_multiparameter("C3,R134A", "NIST_MEOS_MIX", "DEFAULT").unwrap();

    let st_iir = mix_iir
        .total_tp(t, p_coex, &z, Phase::MinimumGibbs)
        .unwrap();
    let st_def = mix_def
        .total_tp(t, p_coex, &z, Phase::MinimumGibbs)
        .unwrap();
    // Reference-state invariance of canonical dimensionless residual Gibbs decision:
    assert_eq!(st_iir.phase_found, st_def.phase_found);
    assert_close(
        "coex IIR vs DEFAULT vol",
        st_iir.volume,
        st_def.volume,
        1e-14,
        1e-16,
    );

    for (label, st, tm) in [("IIR", &st_iir, &tm_iir), ("DEFAULT", &st_def, &tm_def)] {
        let vol_scalar = tm
            .volume_tp_value(t, p_coex, &z, Phase::MinimumGibbs)
            .unwrap();
        let vol = tm
            .specific_volume(t, p_coex, &z, Phase::MinimumGibbs)
            .unwrap();
        let zf = tm.zfac(t, p_coex, &z, Phase::MinimumGibbs).unwrap();
        let th = tm.thermo(t, p_coex, &z, Phase::MinimumGibbs).unwrap();
        let h_tot = tm
            .enthalpy(t, p_coex, &z, Phase::MinimumGibbs, false)
            .unwrap();
        let h_res = tm
            .enthalpy(t, p_coex, &z, Phase::MinimumGibbs, true)
            .unwrap();
        let s_tot = tm
            .entropy(t, p_coex, &z, Phase::MinimumGibbs, false)
            .unwrap();
        let s_res = tm
            .entropy(t, p_coex, &z, Phase::MinimumGibbs, true)
            .unwrap();
        let g_tot = tm.gibbs(t, p_coex, &z, Phase::MinimumGibbs, false).unwrap();
        let g_res = tm
            .residual_gibbs(t, p_coex, &z, Phase::MinimumGibbs)
            .unwrap();

        assert_close(
            &format!("{label} volume_tp_value"),
            vol_scalar,
            st.volume,
            1e-14,
            1e-16,
        );
        assert_close(
            &format!("{label} specific_volume"),
            vol.value,
            st.volume,
            1e-14,
            1e-16,
        );
        assert_close(
            &format!("{label} specific_volume.dt"),
            vol.dt,
            st.volume_dt,
            1e-13,
            1e-15,
        );
        assert_close(
            &format!("{label} specific_volume.dp"),
            vol.dp,
            st.volume_dp,
            1e-13,
            1e-18,
        );
        assert_close(
            &format!("{label} zfac"),
            zf.value,
            st.compressibility_factor,
            1e-14,
            1e-15,
        );
        assert_close(
            &format!("{label} thermo.volume"),
            th.volume,
            st.volume,
            1e-14,
            1e-16,
        );
        assert_eq!(
            th.phase_found,
            thermopack_rs::eosdata::PhaseFlag::from(st.phase_found),
            "{label} thermo phase_found must match distinct-volume branch decision"
        );
        assert_close(
            &format!("{label} gibbs.dp == volume"),
            g_tot.dp,
            st.volume,
            1e-14,
            1e-16,
        );
        assert_close(
            &format!("{label} H_tot"),
            h_tot.value,
            st.enthalpy,
            1e-13,
            1e-9,
        );
        assert_close(
            &format!("{label} H_res"),
            h_res.value,
            st.residual_enthalpy,
            1e-13,
            1e-9,
        );
        assert_close(
            &format!("{label} S_tot"),
            s_tot.value,
            st.entropy,
            1e-13,
            1e-11,
        );
        assert_close(
            &format!("{label} S_res"),
            s_res.value,
            st.residual_entropy,
            1e-13,
            1e-11,
        );
        assert_close(
            &format!("{label} G_tot"),
            g_tot.value,
            st.gibbs_energy,
            1e-13,
            1e-9,
        );
        assert_close(
            &format!("{label} G_res"),
            g_res.value,
            st.residual_gibbs_energy,
            1e-13,
            1e-9,
        );
        for i in 0..2 {
            assert_close(
                &format!("{label} ln_phi[{i}]"),
                th.ln_phi[i],
                st.ln_fugacity_coefficients[i],
                1e-14,
                1e-15,
            );
            assert_close(
                &format!("{label} vol.dn[{i}]"),
                vol.dn[i],
                st.volume_dn[i],
                1e-13,
                1e-15,
            );
            assert_close(
                &format!("{label} mu[{i}]"),
                g_tot.dn[i],
                st.chemical_potentials[i],
                1e-13,
                1e-9,
            );
        }
    }

    // Supercritical single-root state reports PhaseFlag::Single in thermo(MinimumGibbs).
    let th_sup = tm_def
        .thermo(420.0, 5.0e6, &z, Phase::MinimumGibbs)
        .unwrap();
    assert_eq!(
        th_sup.phase_found,
        thermopack_rs::eosdata::PhaseFlag::Single
    );
}

#[test]
fn mbwr_near_critical_endpoint_conditioning_and_multifluid_roundtrips() {
    let default_tol = thermopack_rs::CaloricFlashOptions::default().scaled_tolerance;
    let c1 = MbwrFluid::new(MbwrKind::Mbwr32, "C1").unwrap();
    let crit = c1.mbwr().critical_point().unwrap();

    // Exact near-critical saturated endpoints across the full conditioning range
    // (including Round 4 reproductions at 2e-6, 1e-6, 1e-7, 6e-10, 1.8e-10, 1.6e-10
    // and ULP neighbors around 190.5535317666352 K) must remain TwoPhase with
    // exact public caloric closure, response == None, and consistent sound speed.
    let named = 190.553_531_766_635_2_f64;
    let mut c1_temps: Vec<(&'static str, f64)> = (-4_i64..=4)
        .map(|k| {
            (
                "named-ulp",
                f64::from_bits(named.to_bits().wrapping_add_signed(k)),
            )
        })
        .collect();
    for &(label, eps) in &[
        ("2e-6", 2.0e-6_f64),
        ("1e-6", 1.0e-6),
        ("1e-7", 1.0e-7),
        ("6e-10", 6.0e-10),
        ("5e-10", 5.0e-10),
        ("3e-10", 3.0e-10),
        ("2e-10", 2.0e-10),
        ("1.8e-10", 1.8e-10),
        ("1.6e-10", 1.6e-10),
    ] {
        c1_temps.push((label, crit.temperature * (1.0 - eps)));
    }
    for (label, t) in c1_temps {
        for &q in &[0.0_f64, 1.0] {
            let sat = c1.saturated_flash(t, q).unwrap();
            let props = c1.equilibrium_properties(&sat).unwrap();
            let c_fwd = c1.equilibrium_speed_of_sound(&sat).unwrap();
            assert!(c1.equilibrium_response(&sat).unwrap().is_none());

            let ph = c1.ph_flash(sat.pressure, props.enthalpy).unwrap();
            assert_eq!(ph.phase, FlashPhase::TwoPhase, "C1 {label} q={q} PH phase");
            assert!(c1.equilibrium_response(&ph).unwrap().is_none());
            assert_close(
                &format!("C1 {label} q={q} PH beta"),
                ph.vapor_fraction,
                q,
                2e-2,
                2e-2,
            );
            let ph_props = c1.equilibrium_properties(&ph).unwrap();
            assert!(
                (ph_props.enthalpy - props.enthalpy).abs() <= default_tol * R * ph.temperature,
                "C1 {label} q={q} PH public H closure diff={}",
                (ph_props.enthalpy - props.enthalpy).abs()
            );
            assert_close(
                &format!("C1 {label} q={q} PH sound"),
                c1.equilibrium_speed_of_sound(&ph).unwrap(),
                c_fwd,
                2e-2,
                2.0,
            );

            let ps = c1.ps_flash(sat.pressure, props.entropy).unwrap();
            assert_eq!(ps.phase, FlashPhase::TwoPhase, "C1 {label} q={q} PS phase");
            assert!(c1.equilibrium_response(&ps).unwrap().is_none());
            assert_close(
                &format!("C1 {label} q={q} PS beta"),
                ps.vapor_fraction,
                q,
                2e-2,
                2e-2,
            );
            let ps_props = c1.equilibrium_properties(&ps).unwrap();
            assert!(
                (ps_props.entropy - props.entropy).abs() <= default_tol * R,
                "C1 {label} q={q} PS public S closure diff={}",
                (ps_props.entropy - props.entropy).abs()
            );
            assert_close(
                &format!("C1 {label} q={q} PS sound"),
                c1.equilibrium_speed_of_sound(&ps).unwrap(),
                c_fwd,
                2e-2,
                2.0,
            );
        }
    }

    // Neighboring genuinely homogeneous states just outside Tc*(1 - 2e-6) must stay homogeneous.
    let t_2e6 = crit.temperature * (1.0 - 2.0e-6);
    let p_2e6 = c1.saturated_flash(t_2e6, 0.5).unwrap().pressure;
    for (label, dt, expected_phase) in [
        ("2e-6 subcooled liquid", -1.0e-8, FlashPhase::Liquid),
        ("2e-6 superheated vapor", 1.0e-8, FlashPhase::Vapor),
    ] {
        let fl = c1.tp_flash(t_2e6 + dt, p_2e6).unwrap();
        let props = c1.equilibrium_properties(&fl).unwrap();
        let c_fwd = c1.equilibrium_speed_of_sound(&fl).unwrap();
        let ph = c1.ph_flash(p_2e6, props.enthalpy).unwrap();
        let ps = c1.ps_flash(p_2e6, props.entropy).unwrap();
        assert_eq!(ph.phase, expected_phase, "{label} PH phase");
        assert_eq!(ps.phase, expected_phase, "{label} PS phase");
        assert!(c1.equilibrium_response(&ph).unwrap().is_some());
        assert!(c1.equilibrium_response(&ps).unwrap().is_some());
        assert!(
            (c1.equilibrium_properties(&ph).unwrap().enthalpy - props.enthalpy).abs()
                <= default_tol * R * ph.temperature
        );
        assert!(
            (c1.equilibrium_properties(&ps).unwrap().entropy - props.entropy).abs()
                <= default_tol * R
        );
        assert_close(
            &format!("{label} PH sound"),
            c1.equilibrium_speed_of_sound(&ph).unwrap(),
            c_fwd,
            1e-4,
            1e-2,
        );
        assert_close(
            &format!("{label} PS sound"),
            c1.equilibrium_speed_of_sound(&ps).unwrap(),
            c_fwd,
            1e-4,
            1e-2,
        );
    }

    // Noise-dominated ultra-near-critical loops (loop_width <= 128 * EPSILON * P) must fail closed
    // rather than accepting an unconditioned coexistence split.
    let max_rho = c1.default_maximum_density().unwrap();
    for &eps in &[7.0e-11_f64, 4.0e-11] {
        assert!(
            c1.saturation_pressure(crit.temperature * (1.0 - eps), max_rho)
                .is_err(),
            "eps={eps:.1e} must fail closed when spinodal loop is at f64 pressure roundoff"
        );
    }

    // Cross-fluid verification on MBWR32 N2 and C3 (ordinary + near-critical endpoints & splits).
    for name in ["N2", "C3"] {
        let fluid = MbwrFluid::new(MbwrKind::Mbwr32, name).unwrap();
        let cf = fluid.mbwr().critical_point().unwrap();
        for &eps in &[0.15_f64, 2.0e-6, 5.0e-7, 2.0e-10] {
            let t = cf.temperature * (1.0 - eps);
            for &q in &[0.0_f64, 0.5, 1.0] {
                let sat = fluid.saturated_flash(t, q).unwrap();
                let props = fluid.equilibrium_properties(&sat).unwrap();
                let c_fwd = fluid.equilibrium_speed_of_sound(&sat).unwrap();

                let ph = fluid.ph_flash(sat.pressure, props.enthalpy).unwrap();
                let ps = fluid.ps_flash(sat.pressure, props.entropy).unwrap();
                assert_eq!(ph.phase, FlashPhase::TwoPhase, "{name} eps={eps} q={q} PH");
                assert_eq!(ps.phase, FlashPhase::TwoPhase, "{name} eps={eps} q={q} PS");
                assert!(fluid.equilibrium_response(&ph).unwrap().is_none());
                assert!(fluid.equilibrium_response(&ps).unwrap().is_none());
                assert_close(
                    &format!("{name} eps={eps} q={q} PH beta"),
                    ph.vapor_fraction,
                    q,
                    2e-2,
                    2e-2,
                );
                assert_close(
                    &format!("{name} eps={eps} q={q} PS beta"),
                    ps.vapor_fraction,
                    q,
                    2e-2,
                    2e-2,
                );
                assert!(
                    (fluid.equilibrium_properties(&ph).unwrap().enthalpy - props.enthalpy).abs()
                        <= default_tol * R * ph.temperature
                );
                assert!(
                    (fluid.equilibrium_properties(&ps).unwrap().entropy - props.entropy).abs()
                        <= default_tol * R
                );
                assert_close(
                    &format!("{name} eps={eps} q={q} PH sound"),
                    fluid.equilibrium_speed_of_sound(&ph).unwrap(),
                    c_fwd,
                    2e-2,
                    2.0,
                );
                assert_close(
                    &format!("{name} eps={eps} q={q} PS sound"),
                    fluid.equilibrium_speed_of_sound(&ps).unwrap(),
                    c_fwd,
                    2e-2,
                    2.0,
                );
            }
        }
    }
}
