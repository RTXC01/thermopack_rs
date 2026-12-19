//! Comprehensive qualification for CPA second derivatives & mixing,
//! UMR/VTPR/HV-WS cubic mixing, apparent_composition, tuning, and complexmodelinit.
//!
//! Includes:
//! 1. Exact-source Fortran fixture / live parity (`exact_source_cpa_cubic_tuning`).
//! 2. Independent central finite-difference verification of all 10 TVN Helmholtz
//!    blocks and all TP `(T, P, n)` derivatives across CPA (`VdW`, `HV1`, `HV2`,
//!    `WS`, `HVWS`, original/simplified RDF, `Elliot`, `CPA-PR`), `UMR`, `VTPR`,
//!    `init_vtpr`, `init_umr`, `HVWongSandler`, and power-mean `b_exponent`.
//! 3. Thermodynamic identities (Maxwell symmetry, Gibbs-Duhem, Euler scaling
//!    invariance from `1e-140` to `1e12` mol, and exact infinite-dilution trace limits).
//! 4. Apparent-composition mathematical consistency (including multi-salt absent-ion
//!    stability fixing Fortran's `0 * ln(0) = NaN` defect) and tuning round trips.

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use thermopack_rs::wong_sandler::{Fraction, WongSandlerData, fidel_alpha};
use thermopack_rs::{
    AlphaCorrelation, ApparentComposition, Cpa, CpaCubicKind, CpaOptions, Cubic, CubicHelmholtz,
    CubicKind, CubicOptions, DeltaCombRule, Error, ExtCsp, ExtCspOptions, HvPairParams, MixingRule,
    Phase, R, TranslationKind, VolumeShiftParams, WsPairParams, init_umr, init_vtpr,
};

fn assert_close(label: &str, actual: f64, expected: f64, atol: f64, rtol: f64) {
    assert!(
        actual.is_finite() && expected.is_finite(),
        "{label}: non-finite actual={actual:?} expected={expected:?}"
    );
    let diff = (actual - expected).abs();
    let tol = atol + rtol * expected.abs().max(actual.abs());
    assert!(
        diff <= tol,
        "{label}: actual={actual:.16e}, expected={expected:.16e}, diff={diff:.3e}, tol={tol:.3e}"
    );
}

fn parse_f64_list(s: &str) -> Vec<f64> {
    s.split(',')
        .map(|v| v.trim().parse::<f64>().expect("valid f64"))
        .collect()
}

fn parse_cubic_kind(s: &str) -> CubicKind {
    match s {
        "SRK" => CubicKind::SoaveRedlichKwong,
        "PR" => CubicKind::PengRobinson,
        "RK" => CubicKind::RedlichKwong,
        "VDW" => CubicKind::VanDerWaals,
        other => panic!("unknown cubic kind {other}"),
    }
}

fn parse_cpa_kind(s: &str) -> CpaCubicKind {
    match s {
        "SRK" => CpaCubicKind::Srk,
        "PR" => CpaCubicKind::Pr,
        other => panic!("unknown CPA kind {other}"),
    }
}

fn flatten_cubic_tvn(h: &CubicHelmholtz) -> Vec<f64> {
    let mut out = vec![h.f, h.f_t, h.f_v];
    out.extend_from_slice(&h.f_n);
    out.push(h.f_tt);
    out.push(h.f_tv);
    out.extend_from_slice(&h.f_tn);
    out.push(h.f_vv);
    out.extend_from_slice(&h.f_vn);
    out.extend_from_slice(&h.f_nn);
    out
}

fn flatten_cpa_tp(st: &thermopack_rs::CpaTpState) -> Vec<f64> {
    let mut out = vec![
        st.volume,
        st.compressibility_factor.value,
        st.compressibility_factor.dt,
        st.compressibility_factor.dp,
    ];
    out.extend_from_slice(&st.compressibility_factor.dn);
    out.push(st.residual_enthalpy.value);
    out.push(st.residual_enthalpy.dt);
    out.push(st.residual_enthalpy.dp);
    out.extend_from_slice(&st.residual_enthalpy.dn);
    out.push(st.enthalpy.value);
    out.push(st.enthalpy.dt);
    out.push(st.enthalpy.dp);
    out.extend_from_slice(&st.enthalpy.dn);
    out.push(st.residual_entropy.value);
    out.push(st.residual_entropy.dt);
    out.push(st.residual_entropy.dp);
    out.extend_from_slice(&st.residual_entropy.dn);
    out.push(st.entropy.value);
    out.push(st.entropy.dt);
    out.push(st.entropy.dp);
    out.extend_from_slice(&st.entropy.dn);
    out.extend_from_slice(&st.ln_fugacity.ln_phi);
    out.extend_from_slice(&st.ln_fugacity.dt);
    out.extend_from_slice(&st.ln_fugacity.dp);
    out.extend_from_slice(&st.ln_fugacity.dn);
    out.push(st.speed_of_sound);
    out
}

fn evaluate_cubic_tp_flat(model: &Cubic, t: f64, p: f64, moles: &[f64], phase: Phase) -> Vec<f64> {
    let nc = moles.len();
    let total: f64 = moles.iter().sum();
    let x: Vec<f64> = moles.iter().map(|&v| v / total).collect();
    let state = model.prepare(t, &x).unwrap();
    let v = state.volume(p, phase).unwrap();
    let h = state.residual_helmholtz_tv_unit(v).unwrap();
    let inv_n = 1.0 / total;
    let p_eval = R * t / v - R * t * h.f_v;
    let p_v = -R * t / (v * v) - R * t * h.f_vv;
    let p_t = p_eval / t - R * t * h.f_tv;
    let p_n: Vec<f64> = h.f_vn.iter().map(|&fvn| R * t / v - R * t * fvn).collect();

    let v_t = -p_t / p_v;
    let v_p = 1.0 / p_v;
    let v_n: Vec<f64> = p_n.iter().map(|&pni| -pni / p_v).collect();
    let z = p_eval * v / (R * t);
    let ln_z = z.ln();
    let z_t = (p_eval / (R * t)) * (v_t - v / t);
    let z_p = (v + p_eval * v_p) / (R * t);
    let z_dn: Vec<f64> = v_n
        .iter()
        .map(|&vni| (p_eval / (R * t)) * (vni - v) * inv_n)
        .collect();

    let h_res = -R * t * t * h.f_t + p_eval * v - R * t;
    let cv_res = -R * (2.0 * t * h.f_t + t * t * h.f_tt);
    let cp_res = cv_res - t * p_t * p_t / p_v - R;
    let h_res_p = v - t * v_t;
    let h_res_dn: Vec<f64> = (0..nc)
        .map(|i| -R * t * t * h.f_tn[i] + t * p_t * v_n[i] - R * t)
        .collect();

    let s_res = -R * (h.f + t * h.f_t - ln_z);
    let s_res_t = cp_res / t;
    let s_res_p = -v_t + R / p_eval;
    let s_res_dn: Vec<f64> = (0..nc)
        .map(|i| -R * (h.f_n[i] + t * h.f_tn[i] - ln_z) + p_t * v_n[i] - R)
        .collect();

    let mut h_id = 0.0;
    let mut cp_id = 0.0;
    let mut s_id = 0.0;
    let mut h_tot_dn = Vec::with_capacity(nc);
    let mut s_tot_dn = Vec::with_capacity(nc);
    for i in 0..nc {
        let id = model.ideal_gas(i).unwrap().properties(t, p_eval).unwrap();
        h_id += x[i] * id.enthalpy;
        cp_id += x[i] * id.cp;
        if x[i] > 0.0 {
            s_id += x[i] * (id.entropy - R * x[i].ln());
        }
        h_tot_dn.push(h_res_dn[i] + id.enthalpy);
        s_tot_dn.push(s_res_dn[i] + id.entropy - R * x[i].max(1.0e-100).ln());
    }

    let mut ln_phi = Vec::with_capacity(nc);
    let mut dlnphi_dt = Vec::with_capacity(nc);
    let mut dlnphi_dp = Vec::with_capacity(nc);
    let mut dlnphi_dn = vec![0.0; nc * nc];
    for i in 0..nc {
        ln_phi.push(h.f_n[i] - ln_z);
        dlnphi_dt.push(h.f_tn[i] + 1.0 / t - v_n[i] * p_t / (R * t));
        dlnphi_dp.push(v_n[i] / (R * t) - 1.0 / p_eval);
        for j in 0..nc {
            dlnphi_dn[i * nc + j] =
                (h.f_nn[i * nc + j] + 1.0 + p_n[i] * p_n[j] / (R * t * p_v)) * inv_n;
        }
    }
    let cv = cp_id - R + cv_res;
    let cp = cp_id + cp_res;
    let dp_drho = -p_v * v * v;
    let mw_kg: f64 = x
        .iter()
        .zip(model.components())
        .map(|(&xi, c)| xi * c.molar_mass * 1.0e-3)
        .sum();
    let sos = ((cp / cv) * dp_drho / mw_kg).sqrt();

    let mut out = vec![v, z, z_t, z_p];
    out.extend_from_slice(&z_dn);
    out.push(h_res);
    out.push(cp_res);
    out.push(h_res_p);
    out.extend_from_slice(&h_res_dn);
    out.push(h_id + h_res);
    out.push(cp);
    out.push(h_res_p);
    out.extend_from_slice(&h_tot_dn);
    out.push(s_res);
    out.push(s_res_t);
    out.push(s_res_p);
    out.extend_from_slice(&s_res_dn);
    out.push(s_id + s_res);
    out.push(cp / t);
    out.push(-v_t);
    out.extend_from_slice(&s_tot_dn);
    out.extend_from_slice(&ln_phi);
    out.extend_from_slice(&dlnphi_dt);
    out.extend_from_slice(&dlnphi_dp);
    out.extend_from_slice(&dlnphi_dn);
    out.push(sos);
    out
}

fn build_cpa_case(comps: &[&str], eos: &str, mix: &str, pref: &str, variant: &str) -> Cpa {
    let mut opts = CpaOptions {
        cubic_kind: parse_cpa_kind(eos),
        mixing_rule: MixingRule::from_name(mix).unwrap(),
        parameter_reference: Some(pref),
        simplified_rdf: if variant == "orig_rdf" {
            Some(false)
        } else {
            None
        },
        delta_comb_rule: if variant == "elliot" {
            DeltaCombRule::Elliot
        } else {
            DeltaCombRule::Standard
        },
        ..Default::default()
    };
    let ws_data;
    if variant == "ws_tuned" {
        let mut d = WongSandlerData::new(comps.len());
        d.set_alphaij(0, 1, 0.3).unwrap();
        d.set_alphaij(1, 0, 0.3).unwrap();
        d.set_kij(0, 1, Fraction::constant(0.08)).unwrap();
        d.set_kij(1, 0, Fraction::constant(0.08)).unwrap();
        d.set_tauij(0, 1, Fraction::constant(0.22)).unwrap();
        d.set_tauij(1, 0, Fraction::constant(-0.14)).unwrap();
        ws_data = d;
        opts.wong_sandler = Some(&ws_data);
    }
    let mut model = Cpa::with_cpa_options(comps, opts).unwrap();
    if variant == "hv1_tuned" {
        model
            .set_hv_param(
                0,
                1,
                HvPairParams {
                    alpha_ij: 0.25,
                    alpha_ji: 0.25,
                    a_ge_ij: 180.0,
                    a_ge_ji: -90.0,
                    b_ge_ij: 0.12,
                    b_ge_ji: -0.08,
                    c_ge_ij: 0.0,
                    c_ge_ji: 0.0,
                },
            )
            .unwrap();
    } else if variant == "hv2_tuned" {
        model
            .set_hv_param(
                0,
                1,
                HvPairParams {
                    alpha_ij: 0.25,
                    alpha_ji: 0.30,
                    a_ge_ij: 180.0,
                    a_ge_ji: -90.0,
                    b_ge_ij: 0.12,
                    b_ge_ji: -0.08,
                    c_ge_ij: 4.0e-4,
                    c_ge_ji: -3.0e-4,
                },
            )
            .unwrap();
    }
    model
}

fn build_cubic_case(comps: &[&str], eos: &str, mix: &str, pref: &str, variant: &str) -> Cubic {
    if variant == "init_vtpr" {
        // Fortran cbCalcBmix ignores lowcase_bij; compare against VTPR with b_exponent = 1.0
        let mut m = init_vtpr(comps).unwrap();
        m.set_b_exponent(1.0).unwrap();
        return m;
    }
    let mut m = Cubic::with_options(
        parse_cubic_kind(eos),
        comps,
        CubicOptions {
            mixing_rule: MixingRule::from_name(mix).unwrap(),
            parameter_reference: pref,
            ..Default::default()
        },
    )
    .unwrap();
    if variant == "hv_ws_tuned" {
        if comps.len() == 2 {
            m.set_hv_param(
                0,
                1,
                HvPairParams {
                    alpha_ij: 0.28,
                    alpha_ji: 0.32,
                    a_ge_ij: 220.0,
                    a_ge_ji: -110.0,
                    b_ge_ij: 0.15,
                    b_ge_ji: -0.10,
                    c_ge_ij: 3.0e-4,
                    c_ge_ji: -2.0e-4,
                },
            )
            .unwrap();
            m.set_kij(0, 1, 0.06).unwrap();
            m.set_lij(0, 1, 0.02).unwrap();
        } else {
            m.set_hv_param(
                0,
                1,
                HvPairParams {
                    alpha_ij: 0.20,
                    alpha_ji: 0.25,
                    a_ge_ij: 160.0,
                    a_ge_ji: -80.0,
                    b_ge_ij: 0.10,
                    b_ge_ji: -0.05,
                    c_ge_ij: 2.0e-4,
                    c_ge_ji: -1.5e-4,
                },
            )
            .unwrap();
            m.set_kij(0, 1, 0.04).unwrap();
            m.set_lij(0, 1, 0.015).unwrap();
        }
    }
    m
}

fn eval_apparent_case(case_name: &str) -> Vec<f64> {
    let (app, t, p, n, fe_n, fe_tn, fe_vn, fe_nn, lnf_r, dt_r, dp_r, dn_r) = match case_name {
        "h2o_nacl" => {
            let mut app = ApparentComposition::with_ncsym(2, 3, 1).unwrap();
            app.set_v_stoich(1, 1, 1.0).unwrap();
            app.set_v_stoich(1, 2, 1.0).unwrap();
            (
                app,
                310.0,
                1.0e5,
                vec![0.92, 0.08],
                vec![-0.4, -1.2, -1.5],
                vec![0.002, -0.005, 0.004],
                vec![-120.0, -310.0, -290.0],
                vec![0.8, 0.2, -0.1, 0.2, 1.5, 0.4, -0.1, 0.4, 1.7],
                vec![-0.25, -0.60, -0.70],
                vec![1.2e-3, -2.3e-3, -1.8e-3],
                vec![3.1e-8, -4.2e-8, 5.0e-8],
                vec![0.4, -0.1, 0.05, -0.1, 0.9, 0.25, 0.05, 0.25, 1.1],
            )
        }
        "h2o_nacl_cacl2" => {
            let mut app = ApparentComposition::with_ncsym(3, 4, 1).unwrap();
            app.set_v_stoich(1, 1, 1.0).unwrap();
            app.set_v_stoich(1, 2, 1.0).unwrap();
            app.set_v_stoich(2, 3, 1.0).unwrap();
            app.set_v_stoich(2, 2, 2.0).unwrap();
            (
                app,
                320.0,
                2.5e5,
                vec![0.85, 0.10, 0.05],
                vec![-0.3, -1.1, -1.4, -2.2],
                vec![0.001, -0.004, 0.003, -0.006],
                vec![-100.0, -280.0, -250.0, -410.0],
                vec![
                    0.7, 0.1, -0.05, 0.02, //
                    0.1, 1.4, 0.3, 0.15, //
                    -0.05, 0.3, 1.6, 0.25, //
                    0.02, 0.15, 0.25, 2.1,
                ],
                vec![-0.20, -0.55, -0.65, -1.10],
                vec![1.0e-3, -2.0e-3, -1.5e-3, -3.2e-3],
                vec![2.5e-8, -3.5e-8, 4.0e-8, -6.0e-8],
                vec![
                    0.35, -0.08, 0.04, -0.02, //
                    -0.08, 0.85, 0.20, 0.10, //
                    0.04, 0.20, 1.05, 0.18, //
                    -0.02, 0.10, 0.18, 1.40,
                ],
            )
        }
        "identity" => (
            ApparentComposition::new(2, 2).unwrap(),
            300.0,
            1.0e5,
            vec![0.4, 0.6],
            vec![-0.5, -0.8],
            vec![0.001, -0.002],
            vec![-90.0, -110.0],
            vec![0.6, 0.1, 0.1, 0.9],
            vec![-0.15, -0.22],
            vec![1.1e-3, -0.9e-3],
            vec![2.0e-8, -1.5e-8],
            vec![0.3, -0.05, -0.05, 0.5],
        ),
        other => panic!("unknown apparent case {other}"),
    };
    let ne = app.apparent_to_real_mole_numbers(&n).unwrap();
    let diffs = app
        .real_to_apparent_differentials(Some(&fe_n), Some(&fe_tn), Some(&fe_vn), Some(&fe_nn))
        .unwrap();
    let fug = app
        .tp_lnfug_apparent(&n, &ne, p, &lnf_r, Some(&dt_r), Some(&dp_r), Some(&dn_r))
        .unwrap();
    let sumn: f64 = n.iter().sum();
    let x: Vec<f64> = n.iter().map(|&v| v / sumn).collect();
    let mut mod_lnf = fug.ln_fugacity.clone();
    let sumne = app.mod_fugacity(t, p, &x, &mut mod_lnf).unwrap();

    let mut out = Vec::new();
    out.extend_from_slice(&ne);
    out.extend_from_slice(diffs.f_n.as_ref().unwrap());
    out.extend_from_slice(diffs.f_tn.as_ref().unwrap());
    out.extend_from_slice(diffs.f_vn.as_ref().unwrap());
    out.extend_from_slice(diffs.f_nn.as_ref().unwrap());
    out.extend_from_slice(&fug.ln_fugacity);
    out.extend_from_slice(fug.dt.as_ref().unwrap());
    out.extend_from_slice(fug.dp.as_ref().unwrap());
    out.extend_from_slice(fug.dn.as_ref().unwrap());
    out.extend_from_slice(&mod_lnf);
    out.push(sumne);
    out
}

fn eval_tuning_case(cid: &str) -> Vec<f64> {
    let parts: Vec<&str> = cid.split('|').collect();
    let kind = parts[1];
    let comps: Vec<&str> = parts[2].split(',').collect();
    let eos = parse_cubic_kind(parts[3]);
    let mut out = Vec::new();
    match kind {
        "hv2" => {
            let mut m = Cubic::with_options(
                eos,
                &comps,
                CubicOptions {
                    mixing_rule: MixingRule::HuronVidal2,
                    ..Default::default()
                },
            )
            .unwrap();
            let p = HvPairParams {
                alpha_ij: 0.22,
                alpha_ji: 0.27,
                a_ge_ij: 310.0,
                a_ge_ji: -140.0,
                b_ge_ij: 0.20,
                b_ge_ji: -0.15,
                c_ge_ij: 5.0e-4,
                c_ge_ji: -4.0e-4,
            };
            m.set_hv_param(0, 1, p).unwrap();
            let g = m.hv_param(0, 1).unwrap();
            out.extend([
                g.alpha_ij, g.alpha_ji, g.a_ge_ij, g.a_ge_ji, g.b_ge_ij, g.b_ge_ji, g.c_ge_ij,
                g.c_ge_ji,
            ]);
            out.extend(flatten_cubic_tvn(
                &m.residual_helmholtz_tv(320.0, 2.2e-4, &[0.4, 0.6]).unwrap(),
            ));
        }
        "ws" => {
            let mut m = Cubic::with_options(
                eos,
                &comps,
                CubicOptions {
                    mixing_rule: MixingRule::WongSandler,
                    ..Default::default()
                },
            )
            .unwrap();
            let p = WsPairParams {
                alpha_ij: 0.30,
                alpha_ji: 0.35,
                k_ij: 0.11,
                k_ji: 0.11,
                tau_ij: 0.25,
                tau_ji: -0.18,
            };
            m.set_ws_param(0, 1, p).unwrap();
            let g = m.ws_param(0, 1).unwrap();
            out.extend([g.alpha_ij, g.alpha_ji, g.k_ij, g.k_ji, g.tau_ij, g.tau_ji]);
            out.extend(flatten_cubic_tvn(
                &m.residual_helmholtz_tv(320.0, 2.2e-4, &[0.4, 0.6]).unwrap(),
            ));
        }
        "twu_mc_beta" => {
            let mut m = Cubic::new(eos, &comps).unwrap();
            m.set_twu_param(0, 0.21, 0.88, 1.95).unwrap();
            m.set_mc_param(1, 0.72, 0.18, -0.09).unwrap();
            m.set_beta_corr(1, "QUANTUM", &[3.0696, 12.682]).unwrap();
            out.extend(m.twu_param(0).unwrap());
            out.extend(m.mc_param(1).unwrap());
            out.extend(flatten_cubic_tvn(
                &m.residual_helmholtz_tv(180.0, 1.8e-4, &[0.5, 0.5]).unwrap(),
            ));
        }
        "alpha_name" => {
            let mut m = Cubic::new(eos, &comps).unwrap();
            m.set_alpha_corr(0, "SW", &[0.42]).unwrap();
            m.set_alpha_corr(1, "PR78", &[0.61]).unwrap();
            out.extend([0.42, 0.61]);
            out.extend(flatten_cubic_tvn(
                &m.residual_helmholtz_tv(280.0, 2.4e-4, &[0.45, 0.55])
                    .unwrap(),
            ));
        }
        "kij_lij" => {
            let mut m = Cubic::new(eos, &comps).unwrap();
            m.set_kij(0, 1, 0.12).unwrap();
            m.set_kij_entry(1, 0, 0.05).unwrap();
            m.set_lij(0, 1, 0.03).unwrap();
            out.extend([
                m.kij(0, 1).unwrap(),
                m.kij(1, 0).unwrap(),
                m.lij(0, 1).unwrap(),
                m.lij(1, 0).unwrap(),
            ]);
            out.extend(flatten_cubic_tvn(
                &m.residual_helmholtz_tv(300.0, 2.0e-4, &[0.4, 0.6]).unwrap(),
            ));
        }
        "vshift_quad" => {
            let mut m = Cubic::new(eos, &comps).unwrap();
            m.set_volume_shift_parameters(
                0,
                VolumeShiftParams {
                    coefficients: [1.2e-6, -2.5e-9, 1.5e-12, 0.0, 0.0, 0.0],
                    ci_type: TranslationKind::Quadratic,
                },
            )
            .unwrap();
            m.set_volume_translation_enabled(true);
            let g = m.volume_shift_parameters(0).unwrap();
            out.extend(g.coefficients);
            out.push(g.ci_type as u8 as f64);
            out.extend(flatten_cubic_tvn(
                &m.residual_helmholtz_tv(310.0, 2.1e-4, &[0.4, 0.6]).unwrap(),
            ));
        }
        "unifac_get" => {
            let m = Cubic::with_options(
                eos,
                &comps,
                CubicOptions {
                    mixing_rule: MixingRule::Unifac,
                    ..Default::default()
                },
            )
            .unwrap();
            let (a, b, c) = m.unifac_group_interaction(1, 57).unwrap();
            out.extend([a, b, c]);
            out.extend(flatten_cubic_tvn(
                &m.residual_helmholtz_tv(310.0, 2.0e-4, &[0.4, 0.6]).unwrap(),
            ));
        }
        other => panic!("unknown tuning case {other}"),
    }
    out
}

const EXPECTED_CASES: [(&str, &str, &str); 57] = [
    (
        "cpa_tvn|H2O|SRK|VDW|DEFAULT|default|320|2.2e-5|1.0",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O|SRK|VDW|DEFAULT|default|450|2.5e-3|1.4",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O|SRK|VDW|DEFAULT|orig_rdf|350|2.5e-5|1.1",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O|SRK|VDW|SINTEF|default|360|3.0e-5|1.0",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|MEOH|SRK|VDW|DEFAULT|default|330|4.5e-5|1.2",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|ETOH|SRK|VDW|DEFAULT|default|360|7.5e-5|1.0",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|NH3|SRK|VDW|3B-SINTEF|default|310|3.5e-5|1.0",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|NH3|SRK|VDW|4B-SINTEF|default|310|3.5e-5|1.0",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O,CO2|SRK|VDW|DEFAULT|default|350|1.2e-4|0.7,0.5",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|CO2,H2O|SRK|VDW|DEFAULT|default|350|1.2e-4|0.5,0.7",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O,ETOH|SRK|VDW|DEFAULT|default|360|6.0e-5|0.4,0.6",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O,MEOH|SRK|VDW|DEFAULT|default|340|4.0e-5|0.55,0.65",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O,MEOH|SRK|VDW|DEFAULT|elliot|340|4.0e-5|0.55,0.65",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O,C1|SRK|VDW|DEFAULT|default|380|2.0e-4|0.6,0.4",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O,C3|SRK|VDW|DEFAULT|default|370|1.5e-4|0.5,0.5",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O,MEOH,C1|SRK|VDW|DEFAULT|default|390|2.5e-4|0.8,0.5,0.3",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O,MEOH|SRK|HV1|DEFAULT|hv1_tuned|350|4.2e-5|0.5,0.5",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O,MEOH|SRK|HV2|DEFAULT|hv2_tuned|350|4.2e-5|0.5,0.5",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tvn|H2O,CO2|SRK|WS|DEFAULT|ws_tuned|380|1.8e-4|0.6,0.4",
        "CPA_TVN",
        "TVN",
    ),
    (
        "cpa_tp|H2O|SRK|VDW|DEFAULT|default|1|320|1.0e6|1.0",
        "CPA_TP",
        "TP",
    ),
    (
        "cpa_tp|H2O|SRK|VDW|DEFAULT|default|2|450|2.0e5|1.0",
        "CPA_TP",
        "TP",
    ),
    (
        "cpa_tp|MEOH|SRK|VDW|DEFAULT|default|1|310|2.0e6|1.0",
        "CPA_TP",
        "TP",
    ),
    (
        "cpa_tp|NH3|SRK|VDW|3B-SINTEF|default|2|360|1.0e6|1.0",
        "CPA_TP",
        "TP",
    ),
    (
        "cpa_tp|H2O,CO2|SRK|VDW|DEFAULT|default|2|420|4.0e6|0.4,0.6",
        "CPA_TP",
        "TP",
    ),
    (
        "cpa_tp|H2O,ETOH|SRK|VDW|DEFAULT|default|1|330|1.5e6|0.55,0.45",
        "CPA_TP",
        "TP",
    ),
    (
        "cpa_tp|H2O,ETOH|SRK|VDW|DEFAULT|orig_rdf|1|330|1.5e6|0.55,0.45",
        "CPA_TP",
        "TP",
    ),
    (
        "cpa_tp|H2O,C1|SRK|VDW|DEFAULT|default|2|400|3.0e6|0.3,0.7",
        "CPA_TP",
        "TP",
    ),
    (
        "cpa_tp|H2O,MEOH,C1|SRK|VDW|DEFAULT|default|2|430|2.0e6|0.4,0.3,0.3",
        "CPA_TP",
        "TP",
    ),
    (
        "cpa_tp|H2O,CO2|SRK|WS|DEFAULT|ws_tuned|2|420|3.0e6|0.45,0.55",
        "CPA_TP",
        "TP",
    ),
    (
        "cubic_tvn|C1,C3|PR|UMR|DEFAULT|default|310|2.0e-4|0.4,0.6",
        "CUBIC_TVN",
        "TVN",
    ),
    (
        "cubic_tvn|C1,C3,NC4|PR|UMR|DEFAULT|default|340|3.2e-4|0.5,0.4,0.3",
        "CUBIC_TVN",
        "TVN",
    ),
    (
        "cubic_tvn|C1,C3|PR|VTPR|DEFAULT|default|310|2.0e-4|0.4,0.6",
        "CUBIC_TVN",
        "TVN",
    ),
    (
        "cubic_tvn|C1,C3,NC4|SRK|VTPR|DEFAULT|default|340|3.2e-4|0.5,0.4,0.3",
        "CUBIC_TVN",
        "TVN",
    ),
    (
        "cubic_tvn|C1,C3|PR|VTPR|DEFAULT|init_vtpr|310|2.0e-4|0.4,0.6",
        "CUBIC_TVN",
        "TVN",
    ),
    (
        "cubic_tvn|CO2,C1|PR|HVWONGSANDLER|DEFAULT|default|320|2.5e-4|0.45,0.55",
        "CUBIC_TVN",
        "TVN",
    ),
    (
        "cubic_tvn|CO2,C1|PR|HVWONGSANDLER|DEFAULT|hv_ws_tuned|320|2.5e-4|0.45,0.55",
        "CUBIC_TVN",
        "TVN",
    ),
    (
        "cubic_tvn|CO2,C1,C3|SRK|HVWONGSANDLER|DEFAULT|hv_ws_tuned|350|3.5e-4|0.4,0.5,0.3",
        "CUBIC_TVN",
        "TVN",
    ),
    (
        "cubic_tp|C1,C3|PR|UMR|DEFAULT|default|2|330|3.0e6|0.4,0.6",
        "CUBIC_TP",
        "TP",
    ),
    (
        "cubic_tp|C1,C3|PR|VTPR|DEFAULT|default|1|260|5.0e6|0.4,0.6",
        "CUBIC_TP",
        "TP",
    ),
    (
        "cubic_tp|C1,C3|PR|VTPR|DEFAULT|init_vtpr|2|330|3.0e6|0.4,0.6",
        "CUBIC_TP",
        "TP",
    ),
    (
        "cubic_tp|CO2,C1|PR|HVWONGSANDLER|DEFAULT|hv_ws_tuned|2|330|4.0e6|0.45,0.55",
        "CUBIC_TP",
        "TP",
    ),
    ("fidel|0.5|0.3", "FIDEL", "FIDEL"),
    ("fidel|0.0|0.0", "FIDEL", "FIDEL"),
    ("fidel|-0.4|0.9", "FIDEL", "FIDEL"),
    ("fidel|1.2|-0.2", "FIDEL", "FIDEL"),
    (
        "bmix|C1,C3|init_vtpr|1.3333333333333333|0.4,0.6",
        "BMIX",
        "BMIX",
    ),
    ("bmix|C1,C3,NC4|umr_exp|2.0|0.3,0.4,0.3", "BMIX", "BMIX"),
    ("apparent|h2o_nacl", "APPARENT", "APPARENT"),
    ("apparent|h2o_nacl_cacl2", "APPARENT", "APPARENT"),
    ("apparent|identity", "APPARENT", "APPARENT"),
    ("tuning|hv2|CO2,C1|PR", "TUNING", "TUNING"),
    ("tuning|ws|CO2,C1|PR", "TUNING", "TUNING"),
    ("tuning|twu_mc_beta|CO2,H2|PR", "TUNING", "TUNING"),
    ("tuning|alpha_name|CO2,C1|PR", "TUNING", "TUNING"),
    ("tuning|kij_lij|CO2,C1|PR", "TUNING", "TUNING"),
    ("tuning|vshift_quad|CO2,C1|PR", "TUNING", "TUNING"),
    ("tuning|unifac_get|C1,C3|PR", "TUNING", "TUNING"),
];

fn verify_fixture_content(content: &str, evaluate_numerics: bool) -> Result<usize, String> {
    let expected_map: HashMap<&str, (&str, &str)> = EXPECTED_CASES
        .iter()
        .map(|&(cid, cat, tag)| (cid, (cat, tag)))
        .collect();
    if expected_map.len() != EXPECTED_CASES.len() {
        return Err("duplicate entry in EXPECTED_CASES".into());
    }

    let mut rows = content.lines();
    let header = rows
        .next()
        .ok_or_else(|| "missing csv header".to_string())?;
    if header != "case_id;category;tag;values" {
        return Err(format!("unexpected csv header: {header}"));
    }

    let mut seen: HashSet<String> = HashSet::new();
    let mut count = 0usize;
    for line in rows {
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split(';').collect();
        if cols.len() != 4 {
            return Err(format!("malformed row: {line}"));
        }
        let (cid, category, tag, val_str) = (cols[0], cols[1], cols[2], cols[3]);
        if !seen.insert(cid.to_string()) {
            return Err(format!("duplicate case_id in fixture: {cid}"));
        }
        let &(expected_cat, expected_tag) = expected_map
            .get(cid)
            .ok_or_else(|| format!("unexpected case_id in fixture: {cid}"))?;
        if category != expected_cat {
            return Err(format!(
                "{cid}: expected category {expected_cat}, got {category}"
            ));
        }
        if tag != expected_tag {
            return Err(format!("{cid}: expected tag {expected_tag}, got {tag}"));
        }

        if evaluate_numerics {
            let expected = parse_f64_list(val_str);
            let parts: Vec<&str> = cid.split('|').collect();

            let (actual, atol, rtol) = match category {
                "CPA_TVN" => {
                    let comps: Vec<&str> = parts[1].split(',').collect();
                    let t: f64 = parts[6].parse().unwrap();
                    let v: f64 = parts[7].parse().unwrap();
                    let moles = parse_f64_list(parts[8]);
                    let model = build_cpa_case(&comps, parts[2], parts[3], parts[4], parts[5]);
                    let h = model.residual_helmholtz_tv(t, v, &moles).unwrap();
                    let mut flat = vec![h.f, h.f_t, h.f_v];
                    flat.extend_from_slice(&h.f_n);
                    flat.push(h.f_tt);
                    flat.push(h.f_tv);
                    flat.extend_from_slice(&h.f_tn);
                    flat.push(h.f_vv);
                    flat.extend_from_slice(&h.f_vn);
                    flat.extend_from_slice(&h.f_nn);
                    flat.extend_from_slice(&h.x_k);
                    (flat, 1.0e-11, 1.0e-10)
                }
                "CPA_TP" => {
                    let comps: Vec<&str> = parts[1].split(',').collect();
                    let phase = if parts[6] == "1" {
                        Phase::Liquid
                    } else {
                        Phase::Vapor
                    };
                    let t: f64 = parts[7].parse().unwrap();
                    let p: f64 = parts[8].parse().unwrap();
                    let moles = parse_f64_list(parts[9]);
                    let model = build_cpa_case(&comps, parts[2], parts[3], parts[4], parts[5]);
                    let st = model.state_tp(t, p, &moles, phase).unwrap();
                    (flatten_cpa_tp(&st), 1.0e-9, 1.0e-8)
                }
                "CUBIC_TVN" => {
                    let comps: Vec<&str> = parts[1].split(',').collect();
                    let t: f64 = parts[6].parse().unwrap();
                    let v: f64 = parts[7].parse().unwrap();
                    let moles = parse_f64_list(parts[8]);
                    let model = build_cubic_case(&comps, parts[2], parts[3], parts[4], parts[5]);
                    let h = model.residual_helmholtz_tv(t, v, &moles).unwrap();
                    (flatten_cubic_tvn(&h), 1.0e-11, 1.0e-10)
                }
                "CUBIC_TP" => {
                    let comps: Vec<&str> = parts[1].split(',').collect();
                    let phase = if parts[6] == "1" {
                        Phase::Liquid
                    } else {
                        Phase::Vapor
                    };
                    let t: f64 = parts[7].parse().unwrap();
                    let p: f64 = parts[8].parse().unwrap();
                    let moles = parse_f64_list(parts[9]);
                    let model = build_cubic_case(&comps, parts[2], parts[3], parts[4], parts[5]);
                    (
                        evaluate_cubic_tp_flat(&model, t, p, &moles, phase),
                        1.0e-9,
                        1.0e-8,
                    )
                }
                "FIDEL" => {
                    let tau12: f64 = parts[1].parse().unwrap();
                    let tau21: f64 = parts[2].parse().unwrap();
                    (vec![fidel_alpha(tau12, tau21).unwrap()], 1.0e-14, 1.0e-12)
                }
                "BMIX" => {
                    let comps: Vec<&str> = parts[1].split(',').collect();
                    let b_exp: f64 = parts[3].parse().unwrap();
                    let moles = parse_f64_list(parts[4]);
                    let model = if parts[2] == "init_vtpr" {
                        init_vtpr(&comps).unwrap()
                    } else {
                        let mut m = Cubic::new(CubicKind::PengRobinson, &comps).unwrap();
                        m.set_b_exponent(b_exp).unwrap();
                        m
                    };
                    let mut out = vec![model.calc_bmix_cubic(&moles).unwrap()];
                    for i in 0..comps.len() {
                        for j in 0..comps.len() {
                            out.push(model.lowcase_bij(i, j).unwrap());
                        }
                    }
                    (out, 1.0e-15, 1.0e-12)
                }
                "APPARENT" => (eval_apparent_case(parts[1]), 1.0e-13, 1.0e-12),
                "TUNING" => (eval_tuning_case(cid), 1.0e-11, 1.0e-10),
                other => return Err(format!("unknown category {other}")),
            };

            if actual.len() != expected.len() {
                return Err(format!(
                    "{cid}: length mismatch actual={} expected={}",
                    actual.len(),
                    expected.len()
                ));
            }
            for (idx, (&a, &e)) in actual.iter().zip(expected.iter()).enumerate() {
                assert_close(&format!("{cid}[{idx}]"), a, e, atol, rtol);
            }
        }
        count += 1;
    }

    if seen.len() != EXPECTED_CASES.len() {
        let missing: Vec<&str> = EXPECTED_CASES
            .iter()
            .map(|&(cid, _, _)| cid)
            .filter(|&cid| !seen.contains(cid))
            .collect();
        return Err(format!(
            "missing {} expected fixture cases: {:?}",
            missing.len(),
            missing
        ));
    }
    Ok(count)
}

#[test]
fn exact_source_cpa_cubic_tuning() {
    let content = match env::var("CPA_CUBIC_TUNING_FIXTURE") {
        Ok(path) => fs::read_to_string(path).expect("read live fixture"),
        Err(_) => include_str!("fixtures/cpa_cubic_tuning.csv").to_string(),
    };
    let count = verify_fixture_content(&content, true).expect("fixture parity verification");
    assert_eq!(count, EXPECTED_CASES.len());
}

#[test]
fn fixture_validator_rejects_duplicate_missing_and_wrong_tag_rows() {
    let raw = include_str!("fixtures/cpa_cubic_tuning.csv");
    let lines: Vec<&str> = raw.lines().collect();
    assert_eq!(lines.len(), EXPECTED_CASES.len() + 1);

    // 1. Replacing row 2 with a duplicate of row 1 must be rejected.
    let mut dup_lines = lines.clone();
    dup_lines[2] = dup_lines[1];
    assert!(
        verify_fixture_content(&dup_lines.join("\n"), false).is_err(),
        "duplicate row must be rejected"
    );

    // 2. Dropping a row must be rejected.
    let missing_lines = &lines[..lines.len() - 1];
    assert!(
        verify_fixture_content(&missing_lines.join("\n"), false).is_err(),
        "missing row must be rejected"
    );

    // 3. Changing a row's tag (TVN -> TP) must be rejected.
    let mut bad_tag_lines: Vec<String> = lines.iter().map(|&s| s.to_string()).collect();
    bad_tag_lines[1] = bad_tag_lines[1].replacen(";TVN;", ";TP;", 1);
    assert!(
        verify_fixture_content(&bad_tag_lines.join("\n"), false).is_err(),
        "wrong tag must be rejected"
    );

    // 4. Changing a row's category must be rejected.
    let mut bad_cat_lines: Vec<String> = lines.iter().map(|&s| s.to_string()).collect();
    bad_cat_lines[1] = bad_cat_lines[1].replacen(";CPA_TVN;", ";CUBIC_TVN;", 1);
    assert!(
        verify_fixture_content(&bad_cat_lines.join("\n"), false).is_err(),
        "wrong category must be rejected"
    );
}

#[test]
fn independent_fd_all_cpa_mixing_and_derivatives() {
    let configs: Vec<(&str, Cpa, f64, f64, Vec<f64>)> = vec![
        (
            "CPA-SRK VdW H2O+MEOH+C1",
            Cpa::new(&["H2O", "MEOH", "C1"]).unwrap(),
            370.0,
            1.8e-4,
            vec![0.7, 0.5, 0.3],
        ),
        (
            "CPA-SRK orig_rdf H2O+ETOH",
            Cpa::with_cpa_options(
                &["H2O", "ETOH"],
                CpaOptions {
                    simplified_rdf: Some(false),
                    ..Default::default()
                },
            )
            .unwrap(),
            350.0,
            5.5e-5,
            vec![0.6, 0.8],
        ),
        (
            "CPA-SRK Elliot H2O+MEOH",
            Cpa::with_cpa_options(
                &["H2O", "MEOH"],
                CpaOptions {
                    delta_comb_rule: DeltaCombRule::Elliot,
                    ..Default::default()
                },
            )
            .unwrap(),
            345.0,
            4.5e-5,
            vec![0.55, 0.65],
        ),
        (
            "CPA-SRK HV2 H2O+MEOH",
            build_cpa_case(&["H2O", "MEOH"], "SRK", "HV2", "DEFAULT", "hv2_tuned"),
            355.0,
            4.6e-5,
            vec![0.5, 0.7],
        ),
        (
            "CPA-SRK WS H2O+CO2",
            build_cpa_case(&["H2O", "CO2"], "SRK", "WS", "DEFAULT", "ws_tuned"),
            385.0,
            1.7e-4,
            vec![0.6, 0.4],
        ),
        (
            "CPA-PR HVWS H2O+CO2",
            {
                let mut m = Cpa::with_cpa_options(
                    &["H2O", "CO2"],
                    CpaOptions {
                        cubic_kind: CpaCubicKind::Pr,
                        mixing_rule: MixingRule::HvWongSandler,
                        ..Default::default()
                    },
                )
                .unwrap();
                m.set_hv_param(
                    0,
                    1,
                    HvPairParams {
                        alpha_ij: 0.25,
                        alpha_ji: 0.30,
                        a_ge_ij: 210.0,
                        a_ge_ji: -95.0,
                        b_ge_ij: 0.10,
                        b_ge_ji: -0.05,
                        c_ge_ij: 2.0e-4,
                        c_ge_ji: -1.0e-4,
                    },
                )
                .unwrap();
                m.try_set_kij(0, 1, 0.05).unwrap();
                m.set_lij(0, 1, 0.02).unwrap();
                m
            },
            390.0,
            1.9e-4,
            vec![0.55, 0.45],
        ),
    ];

    for (label, model, t, v, n) in configs {
        let nc = n.len();
        let h = model.residual_helmholtz_tv(t, v, &n).unwrap();
        let dt = t * 1.0e-5;
        let dv = v * 1.0e-5;
        let hp_t = model.residual_helmholtz_tv(t + dt, v, &n).unwrap();
        let hm_t = model.residual_helmholtz_tv(t - dt, v, &n).unwrap();
        let hp_v = model.residual_helmholtz_tv(t, v + dv, &n).unwrap();
        let hm_v = model.residual_helmholtz_tv(t, v - dv, &n).unwrap();

        assert_close(
            &format!("{label} F_T"),
            h.f_t,
            (hp_t.f - hm_t.f) / (2.0 * dt),
            1e-8,
            1e-6,
        );
        assert_close(
            &format!("{label} F_TT"),
            h.f_tt,
            (hp_t.f_t - hm_t.f_t) / (2.0 * dt),
            1e-8,
            1e-6,
        );
        assert_close(
            &format!("{label} F_V"),
            h.f_v,
            (hp_v.f - hm_v.f) / (2.0 * dv),
            1e-6,
            1e-6,
        );
        assert_close(
            &format!("{label} F_VV"),
            h.f_vv,
            (hp_v.f_v - hm_v.f_v) / (2.0 * dv),
            1e-4,
            1e-6,
        );
        assert_close(
            &format!("{label} F_TV"),
            h.f_tv,
            (hp_t.f_v - hm_t.f_v) / (2.0 * dt),
            1e-6,
            1e-6,
        );

        for i in 0..nc {
            let dn = n[i] * 1.0e-5;
            let mut np = n.clone();
            let mut nm = n.clone();
            np[i] += dn;
            nm[i] -= dn;
            let hp = model.residual_helmholtz_tv(t, v, &np).unwrap();
            let hm = model.residual_helmholtz_tv(t, v, &nm).unwrap();
            assert_close(
                &format!("{label} F_n[{i}]"),
                h.f_n[i],
                (hp.f - hm.f) / (2.0 * dn),
                1e-8,
                1e-6,
            );
            assert_close(
                &format!("{label} F_Tn[{i}]"),
                h.f_tn[i],
                (hp.f_t - hm.f_t) / (2.0 * dn),
                1e-8,
                1e-6,
            );
            assert_close(
                &format!("{label} F_Vn[{i}]"),
                h.f_vn[i],
                (hp.f_v - hm.f_v) / (2.0 * dn),
                1e-6,
                1e-6,
            );
            for j in 0..nc {
                assert_close(
                    &format!("{label} F_nn[{i},{j}]"),
                    h.f_nn[i * nc + j],
                    (hp.f_n[j] - hm.f_n[j]) / (2.0 * dn),
                    1e-7,
                    1e-6,
                );
                assert_close(
                    &format!("{label} symmetry F_nn[{i},{j}]"),
                    h.f_nn[i * nc + j],
                    h.f_nn[j * nc + i],
                    1e-12,
                    1e-12,
                );
            }
        }

        // Verify Euler homogeneity: F = sum_i n_i F_n[i] + V F_V
        let euler: f64 = n
            .iter()
            .zip(&h.f_n)
            .map(|(&ni, &fni)| ni * fni)
            .sum::<f64>()
            + v * h.f_v;
        assert_close(&format!("{label} Euler"), h.f, euler, 1e-11, 1e-11);
    }
}

#[test]
fn cpa_scaling_invariance_and_zero_mole_infinite_dilution() {
    let model = Cpa::new(&["H2O", "MEOH", "C1"]).unwrap();
    let t = 360.0;
    let v0 = 1.5e-4;
    let n0 = [0.5, 0.3, 0.2];
    let base = model.residual_helmholtz_tv(t, v0, &n0).unwrap();

    for scale in [1.0e-140, 1.0e-40, 1.0e-6, 1.0e6, 1.0e12] {
        let ns: Vec<f64> = n0.iter().map(|&x| x * scale).collect();
        let hs = model.residual_helmholtz_tv(t, v0 * scale, &ns).unwrap();
        assert_close(
            &format!("scale={scale:e} F/s"),
            hs.f / scale,
            base.f,
            1e-12,
            1e-11,
        );
        assert_close(
            &format!("scale={scale:e} F_V"),
            hs.f_v,
            base.f_v,
            1e-10,
            1e-11,
        );
        assert_close(
            &format!("scale={scale:e} F_n[0]"),
            hs.f_n[0],
            base.f_n[0],
            1e-12,
            1e-11,
        );
        assert_close(
            &format!("scale={scale:e} X_k[0]"),
            hs.x_k[0],
            base.x_k[0],
            1e-13,
            1e-12,
        );
    }

    // Zero-mole infinite-dilution cross-association check: n_MEOH = 0
    // Analytic F_n[MEOH] must match forward finite difference (F(1, eps) - F(1, 0)) / eps.
    let bin = Cpa::new(&["H2O", "MEOH"]).unwrap();
    let v = 2.0e-5;
    let h0 = bin.residual_helmholtz_tv(340.0, v, &[1.0, 0.0]).unwrap();
    let eps = 1.0e-7;
    let hp = bin.residual_helmholtz_tv(340.0, v, &[1.0, eps]).unwrap();
    let fd = (hp.f - h0.f) / eps;
    // MEOH sites at index 4, 5 must be physically < 1.0 (bonded to water!), not Fortran's buggy 1.0.
    assert!(
        h0.x_k[4] < 0.5 && h0.x_k[5] < 0.5,
        "infinite dilution X_k={:?}",
        h0.x_k
    );
    assert_close("zero-mole CPA F_n[MEOH]", h0.f_n[1], fd, 1e-5, 1e-5);
}

#[test]
fn complex_models_vtpr_umr_and_b_exponent_fd_consistency() {
    let vtpr = init_vtpr(&["C1", "C3", "NC4"]).unwrap();
    assert_close(
        "VTPR b_exponent",
        vtpr.b_exponent(),
        4.0 / 3.0,
        1e-15,
        1e-15,
    );
    assert!(vtpr.volume_translation_enabled());

    let umr = init_umr(&["C1", "C3", "H2O"]).unwrap();
    assert_close("UMR b_exponent", umr.b_exponent(), 2.0, 1e-15, 1e-15);
    assert_eq!(
        umr.alpha(0).unwrap().correlation,
        AlphaCorrelation::ClassicFit
    );
    assert!(umr.volume_translation_enabled());

    let umr_mc =
        thermopack_rs::init_umr_with_refs(&["C1", "C3", "H2O"], "DEFAULT", "Chapoy2005").unwrap();
    assert_eq!(
        umr_mc.alpha(2).unwrap().correlation,
        AlphaCorrelation::MathiasCopeman
    );

    // Verify full 10-block Helmholtz FD for both physical VTPR (s=4/3) and UMR (s=2)
    // AND quantum-beta + b_exponent=2.0 combination!
    let mut q_pow = Cubic::quantum(&["H2", "HE"]).unwrap();
    q_pow.set_b_exponent(2.0).unwrap();
    q_pow.set_lij(0, 1, 0.04).unwrap();

    for (label, model, t, v, n) in [
        ("VTPR s=4/3", &vtpr, 330.0, 3.0e-4, vec![0.4, 0.35, 0.25]),
        ("UMR s=2.0", &umr, 380.0, 4.0e-4, vec![0.4, 0.35, 0.25]),
        ("Quantum b_exp=2", &q_pow, 60.0, 2.0e-4, vec![0.6, 0.4]),
    ] {
        let nc = n.len();
        let h = model.residual_helmholtz_tv(t, v, &n).unwrap();
        let dt = t * 1.0e-5;
        let dv = v * 1.0e-5;
        let hp_t = model.residual_helmholtz_tv(t + dt, v, &n).unwrap();
        let hm_t = model.residual_helmholtz_tv(t - dt, v, &n).unwrap();
        let hp_v = model.residual_helmholtz_tv(t, v + dv, &n).unwrap();
        let hm_v = model.residual_helmholtz_tv(t, v - dv, &n).unwrap();
        assert_close(
            &format!("{label} F_T"),
            h.f_t,
            (hp_t.f - hm_t.f) / (2.0 * dt),
            1e-8,
            1e-6,
        );
        assert_close(
            &format!("{label} F_TT"),
            h.f_tt,
            (hp_t.f_t - hm_t.f_t) / (2.0 * dt),
            1e-8,
            1e-6,
        );
        assert_close(
            &format!("{label} F_V"),
            h.f_v,
            (hp_v.f - hm_v.f) / (2.0 * dv),
            1e-6,
            1e-6,
        );
        assert_close(
            &format!("{label} F_VV"),
            h.f_vv,
            (hp_v.f_v - hm_v.f_v) / (2.0 * dv),
            1e-4,
            1e-6,
        );
        assert_close(
            &format!("{label} F_TV"),
            h.f_tv,
            (hp_t.f_v - hm_t.f_v) / (2.0 * dt),
            1e-6,
            1e-6,
        );
        for i in 0..nc {
            let dn = n[i] * 1.0e-5;
            let mut np = n.clone();
            let mut nm = n.clone();
            np[i] += dn;
            nm[i] -= dn;
            let hp = model.residual_helmholtz_tv(t, v, &np).unwrap();
            let hm = model.residual_helmholtz_tv(t, v, &nm).unwrap();
            assert_close(
                &format!("{label} F_n[{i}]"),
                h.f_n[i],
                (hp.f - hm.f) / (2.0 * dn),
                1e-8,
                1e-6,
            );
            assert_close(
                &format!("{label} F_Tn[{i}]"),
                h.f_tn[i],
                (hp.f_t - hm.f_t) / (2.0 * dn),
                1e-8,
                1e-6,
            );
            assert_close(
                &format!("{label} F_Vn[{i}]"),
                h.f_vn[i],
                (hp.f_v - hm.f_v) / (2.0 * dn),
                1e-6,
                1e-6,
            );
            for j in 0..nc {
                assert_close(
                    &format!("{label} F_nn[{i},{j}]"),
                    h.f_nn[i * nc + j],
                    (hp.f_n[j] - hm.f_n[j]) / (2.0 * dn),
                    1e-7,
                    1e-6,
                );
            }
        }
        // Check fugacity_derivatives_into consistency with TP state at the same root
        let prep = model.prepare(t, &n).unwrap();
        let p = 2.0e6;
        let v_root = prep.volume(p, Phase::Vapor).unwrap();
        let (mut d_t, mut d_p, mut d_n) = (vec![0.0; nc], vec![0.0; nc], vec![0.0; nc * nc]);
        prep.fugacity_derivatives_into(v_root, &mut d_t, &mut d_p, &mut d_n)
            .unwrap();
        let tp = evaluate_cubic_tp_flat(model, t, p, &n, Phase::Vapor);
        let off_dt = 16 + 6 * nc;
        for i in 0..nc {
            assert_close(
                &format!("{label} dlnphi_dt[{i}]"),
                d_t[i],
                tp[off_dt + i],
                1e-9,
                1e-8,
            );
            assert_close(
                &format!("{label} dlnphi_dp[{i}]"),
                d_p[i],
                tp[off_dt + nc + i],
                1e-11,
                1e-8,
            );
            for j in 0..nc {
                assert_close(
                    &format!("{label} dlnphi_dn[{i},{j}]"),
                    d_n[i * nc + j],
                    tp[off_dt + 2 * nc + i * nc + j],
                    1e-9,
                    1e-8,
                );
            }
        }
    }
}

#[test]
fn apparent_composition_fixes_absent_salt_nan_and_matches_fd() {
    // Multi-salt H2O + NaCl + CaCl2 with n_CaCl2 = 0 -> Fortran produced NaN for NaCl!
    let mut app = ApparentComposition::with_ncsym(3, 5, 1).unwrap();
    app.set_v_stoich(1, 1, 1.0).unwrap();
    app.set_v_stoich(1, 2, 1.0).unwrap();
    app.set_v_stoich(2, 3, 1.0).unwrap();
    app.set_v_stoich(2, 2, 2.0).unwrap();

    let n = [0.9, 0.1, 0.0];
    let ne = app.apparent_to_real_mole_numbers(&n).unwrap();
    assert_eq!(ne, vec![0.9, 0.1, 0.1, 0.0, 0.0]);
    let lnf_r = [-0.2, -0.5, -0.6, -0.8, 0.0];
    let res = app
        .tp_lnfug_apparent(&n, &ne, 1.0e5, &lnf_r, None, None, None)
        .unwrap();
    assert!(
        res.ln_fugacity.iter().all(|v| v.is_finite()),
        "{:?}",
        res.ln_fugacity
    );
    assert_eq!(res.ln_fugacity[2], 0.0);

    // Independent FD check of apparent dlnfug/dn on H2O + NaCl + CaCl2 using a real Cubic EOS
    let eos = Cubic::new(
        CubicKind::SoaveRedlichKwong,
        &["H2O", "C1", "C2", "C3", "NC4"],
    )
    .unwrap();
    let t = 350.0;
    let p = 2.0e6;
    let n_base = [0.80, 0.12, 0.08];
    let eval = |nv: &[f64]| {
        let nev = app.apparent_to_real_mole_numbers(nv).unwrap();
        let sumne: f64 = nev.iter().sum();
        let xe: Vec<f64> = nev.iter().map(|&v| v / sumne).collect();
        let st = eos.prepare(t, &xe).unwrap();
        let v = st.volume(p, Phase::Vapor).unwrap();
        let mut lnf = vec![0.0; 5];
        let mut dt = vec![0.0; 5];
        let mut dp = vec![0.0; 5];
        let mut dn = vec![0.0; 25];
        st.ln_fugacity_tp_into(p, v, &mut lnf).unwrap();
        st.fugacity_derivatives_into(v, &mut dt, &mut dp, &mut dn)
            .unwrap();
        for d in &mut dn {
            *d /= sumne;
        }
        app.tp_lnfug_apparent(nv, &nev, p, &lnf, Some(&dt), Some(&dp), Some(&dn))
            .unwrap()
    };
    let base = eval(&n_base);
    let dn_anal = base.dn.as_ref().unwrap();
    for j in 0..3 {
        let eps = 1.0e-6;
        let mut np = n_base;
        let mut nm = n_base;
        np[j] += eps;
        nm[j] -= eps;
        let rp = eval(&np);
        let rm = eval(&nm);
        for i in 0..3 {
            let fd = (rp.ln_fugacity[i] - rm.ln_fugacity[i]) / (2.0 * eps);
            assert_close(
                &format!("apparent dlnfug[{i},{j}]"),
                dn_anal[i * 3 + j],
                fd,
                1e-6,
                1e-6,
            );
        }
    }
}

#[test]
fn unifac_group_interaction_setter_and_critical_redefinition() {
    let mut m = Cubic::with_options(
        CubicKind::PengRobinson,
        &["C1", "C3"],
        CubicOptions {
            mixing_rule: MixingRule::Unifac,
            ..Default::default()
        },
    )
    .unwrap();
    let before = m.residual_helmholtz_tv(310.0, 2.0e-4, &[0.4, 0.6]).unwrap();
    let (a0, b0, c0) = m.unifac_group_interaction(1, 57).unwrap();
    m.set_unifac_group_interaction(1, 57, a0 + 25.0, b0 + 0.05, c0)
        .unwrap();
    let (a1, b1, c1) = m.unifac_group_interaction(1, 57).unwrap();
    assert_close("unifac a1", a1, a0 + 25.0, 1e-14, 1e-14);
    assert_close("unifac b1", b1, b0 + 0.05, 1e-14, 1e-14);
    assert_close("unifac c1", c1, c0, 1e-14, 1e-14);
    let after = m.residual_helmholtz_tv(310.0, 2.0e-4, &[0.4, 0.6]).unwrap();
    assert!((after.f - before.f).abs() > 1e-6);

    // Critical parameter redefinition
    let mut c = Cubic::new(CubicKind::PengRobinson, &["C1", "C3"]).unwrap();
    let tc_new = 195.0;
    let pc_new = 4.7e6;
    let acf_new = 0.02;
    c.redefine_critical_parameters(0, tc_new, pc_new, acf_new)
        .unwrap();
    assert_eq!(c.components()[0].critical_temperature, tc_new);
    assert_eq!(c.components()[0].critical_pressure, pc_new);
    assert_eq!(c.components()[0].acentric_factor, acf_new);
}

#[test]
fn cpa_one_root_phase_selection_and_prepared_saturation_mismatch() {
    let h2o = Cpa::new(&["H2O"]).unwrap();
    // Subcooled liquid H2O at 280 K, 500 kPa: sole closing, mechanically stable root.
    let prep_280 = h2o.prepare(280.0, &[1.0]).unwrap();
    let expected_v = 1.770341186661e-5;
    for phase in [Phase::Liquid, Phase::Vapor, Phase::MinimumGibbs] {
        let v = prep_280.volume(5.0e5, phase).unwrap();
        assert_close(
            &format!("H2O 280K 500kPa {phase:?}"),
            v,
            expected_v,
            1e-13,
            1e-9,
        );
        let jet = prep_280.pressure_and_derivatives(1.0 / v).unwrap();
        assert!(jet.dp_dv < 0.0, "root must be mechanically stable");
        assert_close("pressure closure", jet.pressure, 5.0e5, 1e-2, 1e-7);
    }

    // Prepared saturation temperature mismatch: prepared at 373.15 K, queried at 500 K.
    let prep_373 = h2o.prepare(373.15, &[1.0]).unwrap();
    let prep_500 = h2o.prepare(500.0, &[1.0]).unwrap();
    let sat_373 = prep_373.saturation_pressure(373.15).unwrap();
    let sat_from_373_at_500 = prep_373.saturation_pressure(500.0).unwrap();
    let sat_500 = prep_500.saturation_pressure(500.0).unwrap();
    assert!(sat_373.pressure < 1.2e5 && sat_500.pressure > 2.0e6);
    assert_close(
        "sat 500K P",
        sat_from_373_at_500.pressure,
        sat_500.pressure,
        1e-3,
        1e-10,
    );
    assert_close(
        "sat 500K vl",
        sat_from_373_at_500.liquid_volume,
        sat_500.liquid_volume,
        1e-14,
        1e-10,
    );
    assert_close(
        "sat 500K vv",
        sat_from_373_at_500.vapor_volume,
        sat_500.vapor_volume,
        1e-12,
        1e-10,
    );
}

#[test]
fn vtpr_quantum_beta_covolume_jet_matches_centered_fd() {
    let mut model = init_vtpr(&["C1", "C3"]).unwrap();
    model
        .set_beta_corr(0, "QUANTUM", &[3.0696, 12.682])
        .unwrap();
    let t = 150.0;
    let v = 2.5e-4;
    let n = [0.4, 0.6];

    let h = model.residual_helmholtz_tv(t, v, &n).unwrap();
    let dt = t * 1.0e-5;
    let dv = v * 1.0e-5;
    let hp_t = model.residual_helmholtz_tv(t + dt, v, &n).unwrap();
    let hm_t = model.residual_helmholtz_tv(t - dt, v, &n).unwrap();
    let hp_v = model.residual_helmholtz_tv(t, v + dv, &n).unwrap();
    let hm_v = model.residual_helmholtz_tv(t, v - dv, &n).unwrap();

    assert_close(
        "VTPR+Qbeta F_T",
        h.f_t,
        (hp_t.f - hm_t.f) / (2.0 * dt),
        1e-8,
        1e-6,
    );
    assert_close(
        "VTPR+Qbeta F_TT",
        h.f_tt,
        (hp_t.f_t - hm_t.f_t) / (2.0 * dt),
        1e-8,
        1e-6,
    );
    assert_close(
        "VTPR+Qbeta F_V",
        h.f_v,
        (hp_v.f - hm_v.f) / (2.0 * dv),
        1e-6,
        1e-6,
    );
    assert_close(
        "VTPR+Qbeta F_VV",
        h.f_vv,
        (hp_v.f_v - hm_v.f_v) / (2.0 * dv),
        1e-4,
        1e-6,
    );
    assert_close(
        "VTPR+Qbeta F_TV",
        h.f_tv,
        (hp_t.f_v - hm_t.f_v) / (2.0 * dt),
        1e-6,
        1e-6,
    );

    for i in 0..2 {
        let dn = n[i] * 1.0e-5;
        let (mut np, mut nm) = (n, n);
        np[i] += dn;
        nm[i] -= dn;
        let hp = model.residual_helmholtz_tv(t, v, &np).unwrap();
        let hm = model.residual_helmholtz_tv(t, v, &nm).unwrap();
        assert_close(
            &format!("VTPR+Qbeta F_n[{i}]"),
            h.f_n[i],
            (hp.f - hm.f) / (2.0 * dn),
            1e-8,
            1e-6,
        );
        assert_close(
            &format!("VTPR+Qbeta F_Tn[{i}]"),
            h.f_tn[i],
            (hp.f_t - hm.f_t) / (2.0 * dn),
            1e-8,
            1e-6,
        );
        assert_close(
            &format!("VTPR+Qbeta F_Vn[{i}]"),
            h.f_vn[i],
            (hp.f_v - hm.f_v) / (2.0 * dn),
            1e-6,
            1e-6,
        );
        for j in 0..2 {
            assert_close(
                &format!("VTPR+Qbeta F_nn[{i},{j}]"),
                h.f_nn[i * 2 + j],
                (hp.f_n[j] - hm.f_n[j]) / (2.0 * dn),
                1e-7,
                1e-6,
            );
        }
    }

    // Non-UNIFAC GE/WS with quantum beta must be rejected explicitly rather than dropping b_T.
    let mut hv = Cubic::with_options(
        CubicKind::PengRobinson,
        &["C1", "H2O"],
        CubicOptions {
            mixing_rule: MixingRule::HuronVidal2,
            ..Default::default()
        },
    )
    .unwrap();
    hv.set_beta_corr(0, "QUANTUM", &[3.0696, 12.682]).unwrap();
    assert!(hv.prepare(320.0, &[0.5, 0.5]).is_err());
}

#[test]
fn apparent_composition_equal_dimension_nonidentity_dissociation_and_atomic_mod_fugacity() {
    // Finding #3: H2O + NaCl, KCl, NaBr, KBr -> H2O, Na+, K+, Cl-, Br- (nc=5, nce=5, ncsym=1)
    let mut app = ApparentComposition::with_ncsym(5, 5, 1).unwrap();
    // NaCl (1) -> Na+ (1) + Cl- (3)
    app.set_v_stoich(1, 1, 1.0).unwrap();
    app.set_v_stoich(1, 3, 1.0).unwrap();
    // KCl (2) -> K+ (2) + Cl- (3)
    app.set_v_stoich(2, 2, 1.0).unwrap();
    app.set_v_stoich(2, 3, 1.0).unwrap();
    // NaBr (3) -> Na+ (1) + Br- (4)
    app.set_v_stoich(3, 1, 1.0).unwrap();
    app.set_v_stoich(3, 4, 1.0).unwrap();
    // KBr (4) -> K+ (2) + Br- (4)
    app.set_v_stoich(4, 2, 1.0).unwrap();
    app.set_v_stoich(4, 4, 1.0).unwrap();

    let n = [0.50, 0.05, 0.10, 0.16, 0.19];
    let ne = app.apparent_to_real_mole_numbers(&n).unwrap();
    let expected_ne = [0.50, 0.21, 0.29, 0.15, 0.35];
    for i in 0..5 {
        assert_close(&format!("5x5 ne[{i}]"), ne[i], expected_ne[i], 1e-15, 1e-15);
    }

    // Derivative transforms on quadratic test function F(ne) = 0.5 * ne^T M ne + c^T ne
    let c = [-0.2, -0.5, -0.7, -0.4, -0.9];
    let m = [
        [1.1, 0.1, -0.05, 0.02, 0.03],
        [0.1, 1.4, 0.2, -0.1, 0.05],
        [-0.05, 0.2, 1.6, 0.15, -0.08],
        [0.02, -0.1, 0.15, 1.3, 0.12],
        [0.03, 0.05, -0.08, 0.12, 1.8],
    ];
    let eval_f = |nv: &[f64]| -> f64 {
        let rev = app.apparent_to_real_mole_numbers(nv).unwrap();
        let mut s = 0.0;
        for i in 0..5 {
            s += c[i] * rev[i];
            for j in 0..5 {
                s += 0.5 * rev[i] * m[i][j] * rev[j];
            }
        }
        s
    };
    let mut fe_n = vec![0.0; 5];
    let mut fe_nn = vec![0.0; 25];
    for i in 0..5 {
        fe_n[i] = c[i];
        for j in 0..5 {
            fe_n[i] += m[i][j] * ne[j];
            fe_nn[i * 5 + j] = m[i][j];
        }
    }
    let diffs = app
        .real_to_apparent_differentials(Some(&fe_n), None, None, Some(&fe_nn))
        .unwrap();
    let fn_app = diffs.f_n.unwrap();
    let fnn_app = diffs.f_nn.unwrap();
    let h = 1.0e-5;
    let h2 = 1.0e-4;
    for i in 0..5 {
        let (mut np, mut nm) = (n, n);
        np[i] += h;
        nm[i] -= h;
        assert_close(
            &format!("5x5 F_n[{i}]"),
            fn_app[i],
            (eval_f(&np) - eval_f(&nm)) / (2.0 * h),
            1e-9,
            1e-8,
        );
        for j in 0..5 {
            let (mut npp, mut npm, mut nmp, mut nmm) = (n, n, n, n);
            npp[i] += h2;
            npp[j] += h2;
            npm[i] += h2;
            npm[j] -= h2;
            nmp[i] -= h2;
            nmp[j] += h2;
            nmm[i] -= h2;
            nmm[j] -= h2;
            let fd = (eval_f(&npp) - eval_f(&npm) - eval_f(&nmp) + eval_f(&nmm)) / (4.0 * h2 * h2);
            assert_close(
                &format!("5x5 F_nn[{i},{j}]"),
                fnn_app[i * 5 + j],
                fd,
                1e-7,
                1e-7,
            );
        }
    }

    // Fugacity transform must NOT bypass dissociation when nc == nce == 5, ncsym == 1
    let lnf_r = [-0.15, -0.45, -0.55, -0.35, -0.65];
    let fug = app
        .tp_lnfug_apparent(&n, &ne, 1.0e5, &lnf_r, None, None, None)
        .unwrap();
    let sumn: f64 = n.iter().sum();
    let sumne: f64 = ne.iter().sum();
    assert_close(
        "5x5 lnfug[H2O]",
        fug.ln_fugacity[0],
        lnf_r[0] + (sumn / sumne).ln(),
        1e-14,
        1e-14,
    );
    let expected_nacl =
        (ne[1] / sumne).ln() + lnf_r[1] + (ne[3] / sumne).ln() + lnf_r[3] - (n[1] / sumn).ln();
    assert_close(
        "5x5 lnfug[NaCl]",
        fug.ln_fugacity[1],
        expected_nacl,
        1e-14,
        1e-14,
    );

    // Finding #8: mod_fugacity must leave caller's buffer untouched when validation fails.
    let mut disjoint = ApparentComposition::with_ncsym(3, 5, 1).unwrap();
    disjoint.set_v_stoich(1, 1, 1.0).unwrap();
    disjoint.set_v_stoich(1, 2, 1.0).unwrap();
    disjoint.set_v_stoich(2, 3, 1.0).unwrap();
    disjoint.set_v_stoich(2, 4, 1.0).unwrap();
    let mut buf = [0.0, 0.0, 0.0];
    assert!(
        disjoint
            .mod_fugacity(300.0, 1.0e5, &[0.9, 0.1, 0.0], &mut buf)
            .is_err()
    );
    assert_eq!(
        buf,
        [0.0, 0.0, 0.0],
        "mod_fugacity must not mutate buffer on error"
    );
}

#[test]
fn cpa_association_updates_are_atomic_and_cpa_pr_selection_is_explicit() {
    // Finding #4: failed association updates must leave model state intact.
    let mut cpa = Cpa::new(&["H2O", "MEOH"]).unwrap();
    let orig_kij_eps = cpa.kij_eps.clone();
    let orig_kij_beta = cpa.kij_beta.clone();
    assert!(cpa.set_kij_eps_beta(0, 1, 2.0, 0.0).is_err());
    assert_eq!(cpa.kij_eps, orig_kij_eps);
    assert_eq!(cpa.kij_beta, orig_kij_beta);
    // Subsequent valid rule update must succeed cleanly.
    cpa.set_delta_comb_rule(DeltaCombRule::Elliot).unwrap();
    assert_eq!(cpa.delta_comb_rule(), DeltaCombRule::Elliot);
    assert_eq!(
        cpa.association_params().delta_comb_rule,
        DeltaCombRule::Elliot
    );

    // Failed Elliot update on a mixture containing a non-self-associating cross-site or zero beta
    // must keep delta_comb_rule() synchronized with association_params().delta_comb_rule.
    let mut cpa_sintef = Cpa::with_cpa_options(
        &["H2O", "CO2"],
        CpaOptions {
            parameter_reference: Some("SINTEF"),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(
        cpa_sintef
            .set_delta_comb_rule(DeltaCombRule::Elliot)
            .is_err()
    );
    assert_eq!(cpa_sintef.delta_comb_rule(), DeltaCombRule::Standard);
    assert_eq!(
        cpa_sintef.association_params().delta_comb_rule,
        DeltaCombRule::Standard
    );

    // Finding #5: legacy Cpa::with_options preserves parent CPA-PR binary lookup, while
    // Cpa::with_cpa_options uses explicit EOS-specific ("CPA-PR") selection.
    let legacy_h2o_c3 = Cpa::with_options(&["H2O", "C3"], CpaCubicKind::Pr, None).unwrap();
    assert_close(
        "legacy CPA-PR H2O/C3 kij",
        legacy_h2o_c3.get_kij(0, 1),
        0.1135,
        1e-15,
        1e-15,
    );
    let eos_h2o_c3 = Cpa::with_cpa_options(
        &["H2O", "C3"],
        CpaOptions {
            cubic_kind: CpaCubicKind::Pr,
            ..Default::default()
        },
    )
    .unwrap();
    assert_close(
        "EOS-specific CPA-PR H2O/C3 kij",
        eos_h2o_c3.get_kij(0, 1),
        0.0,
        1e-15,
        1e-15,
    );
    assert!(!eos_h2o_c3.eps_comb_arithmetic[1]);

    let legacy_h2o_co2 = Cpa::with_options(&["H2O", "CO2"], CpaCubicKind::Pr, None).unwrap();
    assert_close(
        "legacy CPA-PR H2O/CO2 kij",
        legacy_h2o_co2.get_kij(0, 1),
        0.04626056,
        1e-15,
        1e-15,
    );
    let eos_h2o_co2 = Cpa::with_cpa_options(
        &["H2O", "CO2"],
        CpaOptions {
            cubic_kind: CpaCubicKind::Pr,
            ..Default::default()
        },
    )
    .unwrap();
    assert_close(
        "EOS-specific CPA-PR H2O/CO2 kij",
        eos_h2o_co2.get_kij(0, 1),
        0.03,
        1e-15,
        1e-15,
    );
}

#[test]
fn wong_sandler_guards_bmix_normalization_critical_rollback_and_cpa_vshift() {
    // Finding #6: validate WS dimensions before indexing & reject inactive WS tuning on HvWongSandler.
    let bad_ws = WongSandlerData::new(1);
    assert!(
        Cubic::with_options(
            CubicKind::PengRobinson,
            &["CO2", "C1"],
            CubicOptions {
                mixing_rule: MixingRule::WongSandler,
                wong_sandler: Some(&bad_ws),
                ..Default::default()
            },
        )
        .is_err()
    );
    assert!(
        Cpa::with_cpa_options(
            &["H2O", "CO2"],
            CpaOptions {
                mixing_rule: MixingRule::WongSandler,
                wong_sandler: Some(&bad_ws),
                ..Default::default()
            },
        )
        .is_err()
    );
    let mut hvws_cubic = Cubic::with_options(
        CubicKind::PengRobinson,
        &["CO2", "C1"],
        CubicOptions {
            mixing_rule: MixingRule::HvWongSandler,
            ..Default::default()
        },
    )
    .unwrap();
    let ws_p = WsPairParams {
        alpha_ij: 0.3,
        alpha_ji: 0.3,
        k_ij: 0.1,
        k_ji: 0.1,
        tau_ij: 0.2,
        tau_ji: -0.1,
    };
    assert!(hvws_cubic.ws_param(0, 1).is_err());
    assert!(hvws_cubic.set_ws_param(0, 1, ws_p).is_err());
    let mut hvws_cpa = Cpa::with_cpa_options(
        &["H2O", "CO2"],
        CpaOptions {
            mixing_rule: MixingRule::HvWongSandler,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(hvws_cpa.ws_param(0, 1).is_err());
    assert!(hvws_cpa.set_ws_param(0, 1, ws_p).is_err());

    // Finding #7: CPA volume translation activation & derivatives.
    let base_cpa = Cpa::new(&["H2O"]).unwrap();
    let mut shift_cpa = Cpa::new(&["H2O"]).unwrap();
    let c_shift = 5.0e-6;
    shift_cpa
        .set_volume_shift_parameters(
            0,
            VolumeShiftParams {
                coefficients: [c_shift, 0.0, 0.0, 0.0, 0.0, 0.0],
                ci_type: TranslationKind::Constant,
            },
        )
        .unwrap();
    assert!(!shift_cpa.volume_translation_enabled());
    shift_cpa.set_volume_translation_enabled(true);
    assert!(shift_cpa.volume_translation_enabled());
    let v_base = base_cpa
        .volume_tp(350.0, 1.0e6, &[1.0], Phase::Liquid)
        .unwrap();
    let v_shift = shift_cpa
        .volume_tp(350.0, 1.0e6, &[1.0], Phase::Liquid)
        .unwrap();
    assert_close(
        "CPA volume shift delta",
        v_base - v_shift,
        c_shift,
        1e-14,
        1e-10,
    );
    // Verify translated CPA TVN derivatives match central FD.
    let (t, v, n) = (350.0, 2.5e-5, [1.0]);
    let h = shift_cpa.residual_helmholtz_tv(t, v, &n).unwrap();
    let dv = v * 1.0e-5;
    let dt = t * 1.0e-5;
    let hp_v = shift_cpa.residual_helmholtz_tv(t, v + dv, &n).unwrap();
    let hm_v = shift_cpa.residual_helmholtz_tv(t, v - dv, &n).unwrap();
    let hp_t = shift_cpa.residual_helmholtz_tv(t + dt, v, &n).unwrap();
    let hm_t = shift_cpa.residual_helmholtz_tv(t - dt, v, &n).unwrap();
    assert_close(
        "shifted CPA F_V",
        h.f_v,
        (hp_v.f - hm_v.f) / (2.0 * dv),
        1e-6,
        1e-6,
    );
    assert_close(
        "shifted CPA F_VV",
        h.f_vv,
        (hp_v.f_v - hm_v.f_v) / (2.0 * dv),
        1e-3,
        1e-5,
    );
    assert_close(
        "shifted CPA F_T",
        h.f_t,
        (hp_t.f - hm_t.f) / (2.0 * dt),
        1e-8,
        1e-6,
    );
    assert_close(
        "shifted CPA F_TV",
        h.f_tv,
        (hp_t.f_v - hm_t.f_v) / (2.0 * dt),
        1e-5,
        1e-5,
    );
    // Also exercise temperature-dependent quadratic volume shift on binary H2O+MEOH CPA
    // so every Peneloux chain-rule term (ct, ctt, ci, cit, f_tn, f_vn, f_nn) is FD-checked.
    let mut quad_cpa = Cpa::new(&["H2O", "MEOH"]).unwrap();
    quad_cpa
        .set_volume_shift_parameters(
            0,
            VolumeShiftParams {
                coefficients: [2.0e-6, -3.0e-9, 1.5e-12, 0.0, 0.0, 0.0],
                ci_type: TranslationKind::Quadratic,
            },
        )
        .unwrap();
    quad_cpa
        .set_volume_shift_parameters(
            1,
            VolumeShiftParams {
                coefficients: [3.5e-6, -4.0e-9, 2.0e-12, 0.0, 0.0, 0.0],
                ci_type: TranslationKind::Quadratic,
            },
        )
        .unwrap();
    quad_cpa.set_volume_translation_enabled(true);
    let (qt, qv, qn) = (355.0, 4.5e-5, [0.6, 0.4]);
    let qh = quad_cpa.residual_helmholtz_tv(qt, qv, &qn).unwrap();
    let qdt = qt * 1.0e-5;
    let qdv = qv * 1.0e-5;
    let qhp_t = quad_cpa.residual_helmholtz_tv(qt + qdt, qv, &qn).unwrap();
    let qhm_t = quad_cpa.residual_helmholtz_tv(qt - qdt, qv, &qn).unwrap();
    let qhp_v = quad_cpa.residual_helmholtz_tv(qt, qv + qdv, &qn).unwrap();
    let qhm_v = quad_cpa.residual_helmholtz_tv(qt, qv - qdv, &qn).unwrap();
    assert_close(
        "quad CPA F_T",
        qh.f_t,
        (qhp_t.f - qhm_t.f) / (2.0 * qdt),
        1e-8,
        1e-6,
    );
    assert_close(
        "quad CPA F_TT",
        qh.f_tt,
        (qhp_t.f_t - qhm_t.f_t) / (2.0 * qdt),
        1e-8,
        1e-6,
    );
    assert_close(
        "quad CPA F_V",
        qh.f_v,
        (qhp_v.f - qhm_v.f) / (2.0 * qdv),
        1e-6,
        1e-6,
    );
    assert_close(
        "quad CPA F_VV",
        qh.f_vv,
        (qhp_v.f_v - qhm_v.f_v) / (2.0 * qdv),
        1e-3,
        1e-5,
    );
    assert_close(
        "quad CPA F_TV",
        qh.f_tv,
        (qhp_t.f_v - qhm_t.f_v) / (2.0 * qdt),
        1e-5,
        1e-5,
    );
    for i in 0..2 {
        let dn = qn[i] * 1.0e-5;
        let (mut np, mut nm) = (qn, qn);
        np[i] += dn;
        nm[i] -= dn;
        let hp = quad_cpa.residual_helmholtz_tv(qt, qv, &np).unwrap();
        let hm = quad_cpa.residual_helmholtz_tv(qt, qv, &nm).unwrap();
        assert_close(
            &format!("quad CPA F_n[{i}]"),
            qh.f_n[i],
            (hp.f - hm.f) / (2.0 * dn),
            1e-8,
            1e-6,
        );
        assert_close(
            &format!("quad CPA F_Tn[{i}]"),
            qh.f_tn[i],
            (hp.f_t - hm.f_t) / (2.0 * dn),
            1e-8,
            1e-6,
        );
        assert_close(
            &format!("quad CPA F_Vn[{i}]"),
            qh.f_vn[i],
            (hp.f_v - hm.f_v) / (2.0 * dn),
            1e-5,
            1e-5,
        );
        for j in 0..2 {
            assert_close(
                &format!("quad CPA F_nn[{i},{j}]"),
                qh.f_nn[i * 2 + j],
                (hp.f_n[j] - hm.f_n[j]) / (2.0 * dn),
                1e-6,
                1e-5,
            );
        }
    }
    // Also exercise CpaOptions { volume_translation: true }.
    let opt_cpa = Cpa::with_cpa_options(
        &["H2O"],
        CpaOptions {
            volume_translation: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(opt_cpa.volume_translation_enabled());

    // Finding #9: calc_bmix_cubic normalizes before quadratic sum at extreme tiny scale.
    let mut bmix_m = Cubic::new(CubicKind::PengRobinson, &["C1", "NC4"]).unwrap();
    bmix_m.set_b_exponent(2.0).unwrap();
    let b_norm = bmix_m.calc_bmix_cubic(&[0.5, 0.5]).unwrap();
    let b_tiny = bmix_m.calc_bmix_cubic(&[5.0e-201, 5.0e-201]).unwrap();
    assert_close("bmix extreme scale", b_tiny, b_norm, 1e-18, 1e-14);

    // Finding #10: redefine_critical_parameters rejects overflow and leaves EOS intact.
    let mut crit_m = Cubic::new(CubicKind::PengRobinson, &["C1", "C3"]).unwrap();
    let orig_tc = crit_m.components()[0].critical_temperature;
    let orig_pc = crit_m.components()[0].critical_pressure;
    assert!(
        crit_m
            .redefine_critical_parameters(0, f64::MAX, 1.0, 0.2)
            .is_err()
    );
    assert_eq!(crit_m.components()[0].critical_temperature, orig_tc);
    assert_eq!(crit_m.components()[0].critical_pressure, orig_pc);
    assert!(crit_m.prepare(300.0, &[0.5, 0.5]).is_ok());

    // Finding #12: verify CpaTpState partial-molar vs raw-mole conventions on H2O/MEOH.
    let bin = Cpa::new(&["H2O", "MEOH"]).unwrap();
    let st = bin
        .state_tp(350.0, 1.0e5, &[0.7, 0.3], Phase::Vapor)
        .unwrap();
    let dn = 1.0e-6;
    let st_p = bin
        .state_tp(350.0, 1.0e5, &[0.7, 0.3 + dn], Phase::Vapor)
        .unwrap();
    let st_m = bin
        .state_tp(350.0, 1.0e5, &[0.7, 0.3 - dn], Phase::Vapor)
        .unwrap();
    let ext_v_fd = ((1.0 + dn) * st_p.volume - (1.0 - dn) * st_m.volume) / (2.0 * dn);
    let z_fd = (st_p.compressibility_factor.value - st_m.compressibility_factor.value) / (2.0 * dn);
    assert_close(
        "partial molar V_dn[1]",
        st.specific_volume.dn[1],
        ext_v_fd,
        1e-9,
        1e-6,
    );
    assert_close(
        "raw mole Z_dn[1]",
        st.compressibility_factor.dn[1],
        z_fd,
        1e-9,
        1e-6,
    );
}

#[test]
fn cpa_volume_recovers_the_first_translated_root_near_the_covolume() {
    let temperature = 300.0;
    let composition = [1.0];
    let mut model = Cpa::new(&["H2O"]).unwrap();
    let covolume = model
        .cubic()
        .prepare(temperature, &composition)
        .unwrap()
        .eos_covolume();
    model.set_volume_translation_enabled(true);
    for shift in [covolume, covolume.next_up(), covolume * (1.0 + 5.0e-13)] {
        model
            .set_volume_shift_parameters(
                0,
                VolumeShiftParams {
                    coefficients: [shift, 0.0, 0.0, 0.0, 0.0, 0.0],
                    ci_type: TranslationKind::Constant,
                },
            )
            .unwrap();
        let prepared = model.prepare(temperature, &composition).unwrap();
        let volume = shift.next_up() - shift;
        let jet = prepared.pressure_and_derivatives(volume.recip()).unwrap();
        assert!(jet.pressure.is_finite() && jet.pressure > 0.0);
        assert!(jet.dp_dv.is_finite() && jet.dp_dv < 0.0);
        for phase in [Phase::Liquid, Phase::Vapor, Phase::MinimumGibbs] {
            let actual = prepared.volume(jet.pressure, phase);
            assert_eq!(actual.unwrap(), volume, "shift {shift:e}, phase {phase:?}");
        }
    }
}

#[test]
fn cpa_volume_requires_positive_closing_pressure_and_respects_translated_boundary() {
    // Round 2 Finding #2: CPA root exits must require positive evaluated pressure
    // and conditioning-aware closure; never accept 0 Pa or negative-pressure liquid roots.
    let h2o = Cpa::new(&["H2O"]).unwrap();
    for (t, p_target) in [(300.0, 1.0e-8), (500.0, 1.0e-10)] {
        let prep = h2o.prepare(t, &[1.0]).unwrap();
        let v_vap = prep.volume(p_target, Phase::Vapor).unwrap();
        let jet_vap = prep.pressure_and_derivatives(1.0 / v_vap).unwrap();
        assert!(jet_vap.pressure > 0.0 && jet_vap.dp_dv < 0.0);
        assert_close(
            &format!("H2O {t}K/{p_target:e}Pa vapor P closure"),
            jet_vap.pressure,
            p_target,
            0.0,
            1e-7,
        );
        // Any accepted root for Liquid or MinimumGibbs must also be strictly positive,
        // mechanically stable, and pressure-closing (never 0 Pa / negative P), and
        // state_tp must succeed whenever volume returns Ok.
        for phase in [Phase::Liquid, Phase::MinimumGibbs] {
            match prep.volume(p_target, phase) {
                Ok(v) => {
                    assert!(v > 0.0);
                    let jet = prep.pressure_and_derivatives(1.0 / v).unwrap();
                    assert!(
                        jet.pressure > 0.0 && jet.dp_dv < 0.0,
                        "H2O {t}K/{p_target:e}Pa {phase:?}: invalid jet P={} dP/dV={}",
                        jet.pressure,
                        jet.dp_dv
                    );
                    assert_close(
                        &format!("H2O {t}K/{p_target:e}Pa {phase:?} P closure"),
                        jet.pressure,
                        p_target,
                        0.0,
                        1e-6,
                    );
                    let st = h2o.state_tp(t, p_target, &[1.0], phase).unwrap();
                    assert!(st.compressibility_factor.value > 0.0);
                }
                Err(Error::NotConverged(_)) => {}
                Err(other) => {
                    panic!("unexpected error at {t}K/{p_target:e}Pa {phase:?}: {other:?}")
                }
            }
        }
    }
    // Ordinary stable two-root state (H2O at 400 K, 200 kPa) still distinguishes Liquid & Vapor.
    let prep400 = h2o.prepare(400.0, &[1.0]).unwrap();
    let vl400 = prep400.volume(2.0e5, Phase::Liquid).unwrap();
    let vv400 = prep400.volume(2.0e5, Phase::Vapor).unwrap();
    assert!(vl400 < 5.0e-5 && vv400 > 1.0e-2);
    assert_close(
        "400K liquid P",
        prep400
            .pressure_and_derivatives(1.0 / vl400)
            .unwrap()
            .pressure,
        2.0e5,
        1e-4,
        1e-9,
    );
    assert_close(
        "400K vapor P",
        prep400
            .pressure_and_derivatives(1.0 / vv400)
            .unwrap()
            .pressure,
        2.0e5,
        1e-4,
        1e-9,
    );

    // Round 2 Finding #3: active physical-volume boundary when constant c > eos_min.
    let mut shifted = Cpa::new(&["H2O"]).unwrap();
    let c_large = 1.794_898_254_300_241e-5;
    shifted
        .set_volume_shift_parameters(
            0,
            VolumeShiftParams {
                coefficients: [c_large, 0.0, 0.0, 0.0, 0.0, 0.0],
                ci_type: TranslationKind::Constant,
            },
        )
        .unwrap();
    shifted.set_volume_translation_enabled(true);
    let prep_s = shifted.prepare(300.0, &[1.0]).unwrap();
    let v_target = 1.0e-13;
    let jet_target = prep_s.pressure_and_derivatives(1.0 / v_target).unwrap();
    assert!(
        jet_target.pressure > 0.0 && jet_target.dp_dv < 0.0,
        "expected positive stable liquid pressure at V=1e-13, got {jet_target:?}"
    );
    let v_liq = prep_s
        .volume(jet_target.pressure, Phase::Liquid)
        .expect("translated liquid root near physical-volume boundary should be found");
    assert_close("translated boundary liquid V", v_liq, v_target, 1e-18, 1e-6);
    let jet_liq = prep_s.pressure_and_derivatives(1.0 / v_liq).unwrap();
    assert_close(
        "translated boundary liquid P closure",
        jet_liq.pressure,
        jet_target.pressure,
        1e-4,
        1e-7,
    );
    let st_liq = shifted
        .state_tp(300.0, jet_target.pressure, &[1.0], Phase::Liquid)
        .unwrap();
    assert!(st_liq.compressibility_factor.value > 0.0 && st_liq.volume < 1.0e-11);
    // Round 3/4 Finding #2: pure-fluid extensivity & extensive-volume centered FD at V=1e-13.
    assert_close(
        "translated boundary pure extensivity V_bar/v",
        st_liq.specific_volume.dn[0] / st_liq.volume,
        1.0,
        1e-12,
        1e-12,
    );
    assert_close(
        "translated boundary pure Gibbs-Duhem dlnphi_dn",
        st_liq.ln_fugacity.dn[0],
        0.0,
        1e-10,
        1e-10,
    );
    let dn = 1.0e-5;
    let st_p = shifted
        .state_tp(300.0, jet_target.pressure, &[1.0 + dn], Phase::Liquid)
        .unwrap();
    let st_m = shifted
        .state_tp(300.0, jet_target.pressure, &[1.0 - dn], Phase::Liquid)
        .unwrap();
    let v_ext_fd = ((1.0 + dn) * st_p.volume - (1.0 - dn) * st_m.volume) / (2.0 * dn);
    assert_close(
        "translated boundary pure extensive V centered FD",
        st_liq.specific_volume.dn[0],
        v_ext_fd,
        1e-18,
        1e-7,
    );
    let v_vap = prep_s.volume(jet_target.pressure, Phase::Vapor).unwrap();
    assert!(
        v_vap > 1.0e-3,
        "expected vapor root at high volume, got {v_vap:e}"
    );

    // Round 4 Findings #1 & #2: all first eight representable EOS volumes
    // v = k * (c_large.next_up() - c_large), k = 1..=8, must be recovered by
    // both Liquid and MinimumGibbs (lower residual Gibbs than vapor) and preserve
    // normalized pure-fluid extensivity V_bar/V == 1 without c - c cancellation.
    let c_ulp = c_large.next_up() - c_large;
    for k in 1..=8usize {
        let v_k = (k as f64) * c_ulp;
        let jet_k = prep_s.pressure_and_derivatives(1.0 / v_k).unwrap();
        assert!(jet_k.pressure > 0.0 && jet_k.dp_dv < 0.0);
        let p_k = jet_k.pressure;

        let v_liq_k = prep_s.volume(p_k, Phase::Liquid).unwrap();
        let v_mg_k = prep_s.volume(p_k, Phase::MinimumGibbs).unwrap();
        let v_vap_k = prep_s.volume(p_k, Phase::Vapor).unwrap();
        assert_close(
            &format!("first-8 representable k={k} Liquid V"),
            v_liq_k,
            v_k,
            0.25 * c_ulp,
            1e-9,
        );
        assert_close(
            &format!("first-8 representable k={k} MinimumGibbs V"),
            v_mg_k,
            v_k,
            0.25 * c_ulp,
            1e-9,
        );
        assert!(
            v_vap_k > 1.0e-2,
            "first-8 representable k={k} expected vapor root > 1e-2, got {v_vap_k:e}"
        );
        let jet_liq_k = prep_s.pressure_and_derivatives(1.0 / v_liq_k).unwrap();
        assert_close(
            &format!("first-8 representable k={k} Liquid P closure"),
            jet_liq_k.pressure,
            p_k,
            1e-6,
            1e-9,
        );

        let st_k = shifted.state_tp(300.0, p_k, &[1.0], Phase::Liquid).unwrap();
        assert_close(
            &format!("first-8 representable k={k} pure extensivity V_bar/V"),
            st_k.specific_volume.dn[0] / st_k.volume,
            1.0,
            1e-12,
            1e-12,
        );
        let h_n = 1.0e-5;
        let vp_k = shifted
            .volume_tp(300.0, p_k, &[1.0 + h_n], Phase::Liquid)
            .unwrap();
        let vm_k = shifted
            .volume_tp(300.0, p_k, &[1.0 - h_n], Phase::Liquid)
            .unwrap();
        let fd_ratio = (((1.0 + h_n) * vp_k - (1.0 - h_n) * vm_k) / (2.0 * h_n)) / st_k.volume;
        assert_close(
            &format!("first-8 representable k={k} extensive-V FD/V"),
            fd_ratio,
            1.0,
            1e-7,
            1e-7,
        );
    }

    // Round 3/4 Finding #1: test at, adjacent to, and on both sides of
    // P_limit = P_unshifted(V = c_large) using the same evaluator.
    let unshifted_prep = h2o.prepare(300.0, &[1.0]).unwrap();
    let limit_jet = unshifted_prep
        .pressure_and_derivatives(1.0 / c_large)
        .unwrap();
    let p_limit = limit_jet.pressure;
    assert!(p_limit > 0.0 && limit_jet.dp_dv < 0.0);

    // At/above P_limit (including limit.next_down(), which is strictly above P(c.next_up())):
    // no representable dense root exists in V > 0; Liquid, Vapor, and MinimumGibbs
    // must all reject the boundary floor and return the sole vapor root.
    for (label, p_above) in [
        ("P_limit.next_down()", p_limit.next_down()),
        ("P_limit", p_limit),
        ("P_limit.next_up()", p_limit.next_up()),
        ("P_limit+0.001", p_limit + 0.001),
        ("P_limit+0.005", p_limit + 0.005),
    ] {
        let v_expected_vap = prep_s.volume(p_above, Phase::Vapor).unwrap();
        assert!(
            v_expected_vap > 1.0e-2,
            "expected vapor root at {label}, got {v_expected_vap:e}"
        );
        for phase in [Phase::Liquid, Phase::MinimumGibbs, Phase::Vapor] {
            let v_got = prep_s.volume(p_above, phase).unwrap();
            assert_close(
                &format!("at/above {label} {phase:?} returns sole vapor root"),
                v_got,
                v_expected_vap,
                1e-12,
                1e-10,
            );
            let jet = prep_s.pressure_and_derivatives(1.0 / v_got).unwrap();
            assert!(jet.pressure > 0.0 && jet.dp_dv < 0.0);
            assert_close(
                &format!("at/above {label} {phase:?} P closure"),
                jet.pressure,
                p_above,
                1e-4,
                1e-7,
            );
        }
    }

    // Below P_limit: dense liquid root is strictly interior (V > 0); Liquid must
    // recover the close positive liquid root with accurate closure and extensivity,
    // while Vapor still recovers the distinct vapor root.
    for delta in [0.001, 0.005] {
        let p_below = p_limit - delta;
        let v_liq_b = prep_s.volume(p_below, Phase::Liquid).unwrap();
        let v_approx = delta / limit_jet.dp_dv.abs();
        assert!(
            v_liq_b > 0.0 && v_liq_b < 1.0e-12,
            "expected interior liquid root below P_limit-{delta}, got {v_liq_b:e}"
        );
        assert_close(
            &format!("below P_limit-{delta} liquid V linear check"),
            v_liq_b,
            v_approx,
            1e-20,
            1e-3,
        );
        let jet_b = prep_s.pressure_and_derivatives(1.0 / v_liq_b).unwrap();
        assert!(jet_b.pressure > 0.0 && jet_b.dp_dv < 0.0);
        assert_close(
            &format!("below P_limit-{delta} liquid P closure"),
            jet_b.pressure,
            p_below,
            1e-4,
            1e-7,
        );
        let st_b = shifted
            .state_tp(300.0, p_below, &[1.0], Phase::Liquid)
            .unwrap();
        assert_close(
            &format!("below P_limit-{delta} pure extensivity V_bar/v"),
            st_b.specific_volume.dn[0] / st_b.volume,
            1.0,
            1e-12,
            1e-12,
        );
        let v_vap_b = prep_s.volume(p_below, Phase::Vapor).unwrap();
        assert!(
            v_vap_b > 1.0e-2,
            "expected distinct vapor root below P_limit-{delta}, got {v_vap_b:e}"
        );
    }

    // Round 3 Finding #2 (mixture): independent translated binary H2O+MEOH CPA
    // with large shifts close to liquid volume + temperature dependence; verify
    // Euler extensivity, centered-FD partial molar volumes, and Gibbs-Duhem.
    let mut mix_shift = Cpa::new(&["H2O", "MEOH"]).unwrap();
    mix_shift
        .set_volume_shift_parameters(
            0,
            VolumeShiftParams {
                coefficients: [1.5e-5, -2.0e-9, 1.0e-12, 0.0, 0.0, 0.0],
                ci_type: TranslationKind::Quadratic,
            },
        )
        .unwrap();
    mix_shift
        .set_volume_shift_parameters(
            1,
            VolumeShiftParams {
                coefficients: [3.2e-5, -3.0e-9, 1.5e-12, 0.0, 0.0, 0.0],
                ci_type: TranslationKind::Quadratic,
            },
        )
        .unwrap();
    mix_shift.set_volume_translation_enabled(true);
    let (mt, mp, mn) = (340.0, 5.0e5, [0.6, 0.4]);
    let mst = mix_shift.state_tp(mt, mp, &mn, Phase::Liquid).unwrap();
    let v_euler = mn[0] * mst.specific_volume.dn[0] + mn[1] * mst.specific_volume.dn[1];
    assert_close(
        "translated binary CPA Euler extensivity",
        v_euler,
        mst.volume,
        1e-16,
        1e-10,
    );
    let mdn = 1.0e-6;
    for j in 0..2 {
        let (mut np, mut nm) = (mn, mn);
        np[j] += mdn;
        nm[j] -= mdn;
        let sp = mix_shift.state_tp(mt, mp, &np, Phase::Liquid).unwrap();
        let sm = mix_shift.state_tp(mt, mp, &nm, Phase::Liquid).unwrap();
        let n_p: f64 = np.iter().sum();
        let n_m: f64 = nm.iter().sum();
        let v_bar_fd = (n_p * sp.volume - n_m * sm.volume) / (2.0 * mdn);
        assert_close(
            &format!("translated binary CPA partial molar V[{j}] FD"),
            mst.specific_volume.dn[j],
            v_bar_fd,
            1e-12,
            1e-6,
        );
        for i in 0..2 {
            let lnf_fd = (sp.ln_fugacity.ln_phi[i] - sm.ln_fugacity.ln_phi[i]) / (2.0 * mdn);
            assert_close(
                &format!("translated binary CPA dlnphi_dn[{i},{j}] FD"),
                mst.ln_fugacity.dn[i * 2 + j],
                lnf_fd,
                1e-6,
                1e-5,
            );
        }
    }
    // Gibbs-Duhem: sum_i n_i d(ln phi_i)/dn_j == 0
    for j in 0..2 {
        let gd = mn[0] * mst.ln_fugacity.dn[j] + mn[1] * mst.ln_fugacity.dn[2 + j];
        assert_close(
            &format!("translated binary CPA Gibbs-Duhem col {j}"),
            gd,
            0.0,
            1e-9,
            1e-9,
        );
    }
}

#[test]
fn extcsp_and_cubic_reject_variable_beta_wong_sandler_consistently() {
    // Round 2 Finding #4: dynamic beta + WS / HvWongSandler must be rejected uniformly
    // across both value-only (shape_factors, volume_tp) and derivative (pressure_tv) paths.
    let ws2 = WongSandlerData::new(2);
    for (label, mixing, ws_opt) in [
        ("HvWongSandler", MixingRule::HvWongSandler, None),
        ("WongSandler", MixingRule::WongSandler, Some(&ws2)),
    ] {
        let ext = ExtCsp::with_options(
            &["H2", "C3"],
            ExtCspOptions {
                shape_eos: CubicKind::PengRobinson,
                shape_mixing: mixing,
                parameter_reference: "QuantumCubic/DEFAULT",
                wong_sandler: ws_opt,
                ..Default::default()
            },
        )
        .unwrap();
        let err_sf = ext.shape_factors(220.0, &[0.4, 0.6]).unwrap_err();
        assert!(
            matches!(err_sf, Error::Unsupported(_)),
            "{label} shape_factors expected Unsupported, got {err_sf:?}"
        );
        let err_vol = ext
            .volume_tp(220.0, 1.0e5, &[0.4, 0.6], Phase::Vapor)
            .unwrap_err();
        assert!(
            matches!(err_vol, Error::Unsupported(_)),
            "{label} volume_tp expected Unsupported, got {err_vol:?}"
        );
        let err_ptv = ext.pressure_tv(220.0, 2.0e-3, &[0.4, 0.6]).unwrap_err();
        assert!(
            matches!(err_ptv, Error::Unsupported(_)),
            "{label} pressure_tv expected Unsupported, got {err_ptv:?}"
        );

        let cb = Cubic::with_options(
            CubicKind::PengRobinson,
            &["H2", "C3"],
            CubicOptions {
                mixing_rule: mixing,
                parameter_reference: "QuantumCubic/DEFAULT",
                wong_sandler: ws_opt,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(matches!(
            cb.prepare(220.0, &[0.4, 0.6]),
            Err(Error::Unsupported(_))
        ));
        assert!(matches!(
            cb.wong_sandler_coefficients(220.0, &[0.4, 0.6]),
            Err(Error::Unsupported(_))
        ));
    }
}

#[test]
fn apparent_composition_asymmetric_salt_salt_fugacity_jacobian_matches_fd() {
    // Round 2 Finding #5: equal-dimension 5x5 H2O + NaCl/KCl/NaBr/KBr mapping with
    // asymmetric real fugacity Jacobian ln_phi_real[Na+] = 0.7 * n_real[K+].
    let mut app = ApparentComposition::with_ncsym(5, 5, 1).unwrap();
    // Real indices: 0=H2O, 1=Na+, 2=K+, 3=Cl-, 4=Br-
    // Apparent indices: 0=H2O, 1=NaCl, 2=KCl, 3=NaBr, 4=KBr
    app.set_v_stoich(1, 1, 1.0).unwrap();
    app.set_v_stoich(1, 3, 1.0).unwrap();
    app.set_v_stoich(2, 2, 1.0).unwrap();
    app.set_v_stoich(2, 3, 1.0).unwrap();
    app.set_v_stoich(3, 1, 1.0).unwrap();
    app.set_v_stoich(3, 4, 1.0).unwrap();
    app.set_v_stoich(4, 2, 1.0).unwrap();
    app.set_v_stoich(4, 4, 1.0).unwrap();

    let n = [0.50, 0.05, 0.10, 0.16, 0.19];
    let ne = app.apparent_to_real_mole_numbers(&n).unwrap();
    let eval_lnfug = |n_vec: &[f64]| -> Vec<f64> {
        let ne_loc = app.apparent_to_real_mole_numbers(n_vec).unwrap();
        let mut lnf_r = vec![0.0; 5];
        lnf_r[1] = 0.7 * ne_loc[2]; // ln_phi_real[Na+] = 0.7 * n_real[K+]
        app.tp_lnfug_apparent(n_vec, &ne_loc, 1.0e5, &lnf_r, None, None, None)
            .unwrap()
            .ln_fugacity
    };

    let (na, k, nc) = (1usize, 2usize, 5usize);
    let mut lnf_r = vec![0.0; nc];
    lnf_r[na] = 0.7 * ne[k];
    let mut dln_r = vec![0.0; nc * nc];
    dln_r[na * nc + k] = 0.7; // d(ln_phi_real[Na+]) / d(n_real[K+]) = 0.7 (asymmetric)

    let res = app
        .tp_lnfug_apparent(&n, &ne, 1.0e5, &lnf_r, None, None, Some(&dln_r))
        .unwrap();
    let dn = res.dn.unwrap();
    // Exact check from Sol's reproduction: dn[NaCl, KCl] = 5.7, dn[KCl, NaCl] = 5.0
    assert_close(
        "asymmetric dn[NaCl, KCl]",
        dn[na * nc + k],
        5.7,
        1e-12,
        1e-12,
    );
    assert_close(
        "asymmetric dn[KCl, NaCl]",
        dn[k * nc + na],
        5.0,
        1e-12,
        1e-12,
    );

    // Full 5x5 centered-difference verification
    let h = 1.0e-6;
    for col in 0..nc {
        let (mut np, mut nm) = (n, n);
        np[col] += h;
        nm[col] -= h;
        let fp = eval_lnfug(&np);
        let fm = eval_lnfug(&nm);
        for row in 0..nc {
            let fd = (fp[row] - fm[row]) / (2.0 * h);
            assert_close(
                &format!("asymmetric dn[{row},{col}]"),
                dn[row * nc + col],
                fd,
                1e-7,
                1e-7,
            );
        }
    }

    // Also verify real_to_apparent_differentials preserves row/column order on an asymmetric matrix
    let diff = app
        .real_to_apparent_differentials(None, None, None, Some(&dln_r))
        .unwrap();
    let f_nn = diff.f_nn.unwrap();
    assert_close(
        "asymmetric F_nn[NaCl, KCl]",
        f_nn[na * nc + k],
        0.7,
        1e-14,
        1e-14,
    );
    assert_close(
        "asymmetric F_nn[KCl, NaCl]",
        f_nn[k * nc + na],
        0.0,
        1e-14,
        1e-14,
    );
}
