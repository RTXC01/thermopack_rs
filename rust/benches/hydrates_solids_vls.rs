use std::{hint::black_box, time::Instant};
use thermopack_rs::{Cpa, Cubic, CubicKind, HydrateModel, SolidEos, TwoPhaseHydrateSpec};

fn bench_ns<F: FnMut(usize) -> f64>(name: &str, rounds: usize, iters: usize, mut f: F) {
    let mut acc = 0.0;
    for i in 0..(iters / 10).max(5) {
        acc += f(i);
    }
    black_box(acc);

    let mut samples = Vec::with_capacity(rounds);
    let mut checksum = 0.0;
    for _ in 0..rounds {
        let mut s = 0.0;
        let start = Instant::now();
        for i in 0..iters {
            s += f(i);
        }
        let ns = start.elapsed().as_nanos() as f64 / iters as f64;
        checksum = black_box(s);
        samples.push(ns);
    }
    samples.sort_by(f64::total_cmp);
    let median = samples[rounds / 2];
    println!(
        "{name}: median={median:.1} ns (min={:.1}, max={:.1}) checksum={checksum:.6e}",
        samples[0],
        samples[rounds - 1]
    );
}

fn main() {
    let rounds = if cfg!(debug_assertions) { 1 } else { 5 };
    let scale = if cfg!(debug_assertions) { 100 } else { 1 };

    // 1. Coupled SolidEos solid_thermo (H2O SRK, CO2 PR, H2O CPA-SRK)
    let seos_h2o_srk = SolidEos::with_solid(
        Cubic::new(CubicKind::SoaveRedlichKwong, &["CO2", "H2O"]).unwrap(),
        "H2O",
    )
    .unwrap();
    bench_ns(
        "solid_eos_h2o_srk_thermo",
        rounds,
        (50_000 / scale).max(10),
        |i| {
            let t = 240.0 + (i % 30) as f64;
            let p = 1.0e5 + (i % 20) as f64 * 2.5e5;
            let res = black_box(&seos_h2o_srk)
                .solid_thermo(black_box(t), black_box(p), black_box(&[0.0, 1.0]))
                .unwrap();
            res.ln_fugacity + res.dln_fugacity_dt
        },
    );

    let seos_co2_pr = SolidEos::with_solid(
        Cubic::new(CubicKind::PengRobinson, &["CO2", "N2"]).unwrap(),
        "CO2",
    )
    .unwrap();
    bench_ns(
        "solid_eos_co2_pr_thermo",
        rounds,
        (50_000 / scale).max(10),
        |i| {
            let t = 190.0 + (i % 25) as f64;
            let p = 1.0e5 + (i % 20) as f64 * 2.0e5;
            let res = black_box(&seos_co2_pr)
                .solid_thermo(black_box(t), black_box(p), black_box(&[1.0, 0.0]))
                .unwrap();
            res.ln_fugacity + res.dln_fugacity_dp * 1.0e6
        },
    );

    let seos_h2o_cpa = SolidEos::with_solid(Cpa::new(&["CO2", "H2O"]).unwrap(), "H2O").unwrap();
    bench_ns(
        "solid_eos_h2o_cpa_thermo",
        rounds,
        (50_000 / scale).max(10),
        |i| {
            let t = 240.0 + (i % 30) as f64;
            let p = 1.0e5 + (i % 20) as f64 * 2.5e5;
            let res = black_box(&seos_h2o_cpa)
                .solid_thermo(black_box(t), black_box(p), black_box(&[0.0, 1.0]))
                .unwrap();
            res.ln_fugacity + res.dln_fugacity_dt
        },
    );

    // 2. HydrateModel Kihara Langmuir + TVn fugacity (SRK and CPA-SRK)
    let hyd_srk = HydrateModel::new(
        Cubic::new(CubicKind::SoaveRedlichKwong, &["CO2", "N2", "H2O"]).unwrap(),
        "DEFAULT",
        true,
    )
    .unwrap();
    bench_ns(
        "hydrate_langmuir_kihara_co2_n2_h2o",
        rounds,
        (20_000 / scale).max(10),
        |i| {
            let t = 250.0 + (i % 40) as f64 * 0.5;
            let (c, ct) = black_box(&hyd_srk)
                .langmuir_constants_kihara(black_box(t))
                .unwrap();
            c[0][0] + c[0][1] + ct[1][0]
        },
    );

    let z_hyd = [0.85, 0.1499, 0.0001];
    bench_ns(
        "hydrate_fugacity_tvn_srk",
        rounds,
        (10_000 / scale).max(10),
        |i| {
            let t = 260.0 + (i % 20) as f64 * 0.5;
            let v = 6.0e-4 + (i % 15) as f64 * 2.0e-5;
            let res = black_box(&hyd_srk)
                .fugacity_water_in_hydrate_tvn(black_box(t), black_box(v), black_box(&z_hyd))
                .unwrap();
            res.fugacity + res.df_dt + res.df_dn[0]
        },
    );

    let hyd_cpa =
        HydrateModel::new(Cpa::new(&["CO2", "N2", "H2O"]).unwrap(), "DEFAULT", true).unwrap();
    bench_ns(
        "hydrate_fugacity_tvn_cpa",
        rounds,
        (5_000 / scale).max(10),
        |i| {
            let t = 260.0 + (i % 20) as f64 * 0.5;
            let v = 6.0e-4 + (i % 15) as f64 * 2.0e-5;
            let res = black_box(&hyd_cpa)
                .fugacity_water_in_hydrate_tvn(black_box(t), black_box(v), black_box(&z_hyd))
                .unwrap();
            res.fugacity + res.df_dt + res.df_dn[0]
        },
    );

    // 3. Two-phase fluid hydrate curve Newton solve
    let hyd_co2 = HydrateModel::new(
        Cubic::new(CubicKind::SoaveRedlichKwong, &["CO2", "H2O"]).unwrap(),
        "DEFAULT",
        true,
    )
    .unwrap();
    let z_co2 = [1.0 - 100.0e-6, 100.0e-6];
    let x2_init = [
        1.9652658382049047e-3,
        -3.0268140104256873,
        5.575_741_283_916_421,
        -7.398_598_893_406_067,
        -9.889_523_967_495_677,
        0.99,
    ];
    bench_ns(
        "hydrate_curve_2ph_newton_srk",
        rounds,
        (2_000 / scale).max(10),
        |_| {
            let pt = black_box(&hyd_co2)
                .newton_two_phase_fluid_hydrate_curve(
                    black_box(&z_co2),
                    black_box(&x2_init),
                    TwoPhaseHydrateSpec::Beta(0.99),
                )
                .unwrap();
            pt.temperature + pt.pressure * 1.0e-6
        },
    );

    // 4. Three-phase VLS line solve (CO2 + N2)
    let z_bin = [0.95, 0.05];
    bench_ns(
        "solid_three_phase_line_co2_n2",
        rounds,
        (2_000 / scale).max(10),
        |i| {
            let p = 1.5e6 + (i % 10) as f64 * 1.0e5;
            let pt = black_box(&seos_co2_pr)
                .three_phase_line_temperature(black_box(p), black_box(&z_bin), 0)
                .unwrap();
            pt.temperature + pt.beta
        },
    );

    // 5. VLS TP flashes (binary S+V and ternary V+L+S)
    bench_ns(
        "vls_tp_flash_binary_sv",
        rounds,
        (2_000 / scale).max(10),
        |i| {
            let t = 192.0 + (i % 10) as f64 * 0.5;
            let fl = black_box(&seos_co2_pr)
                .vls_tp_flash(black_box(t), black_box(5.0e5), black_box(&z_bin))
                .unwrap();
            fl.solid_fraction() + fl.fugacity_residual
        },
    );

    let seos_tern = SolidEos::with_solid(
        Cubic::new(CubicKind::PengRobinson, &["CO2", "C1", "N2"]).unwrap(),
        "CO2",
    )
    .unwrap();
    let z_tern = [0.92, 0.056, 0.024];
    let temps_vls = [212.9, 213.0, 213.1, 213.2, 213.3];
    // Preflight: guarantee every benchmark temperature genuinely converges to 3-phase V+L+S.
    for &t in &temps_vls {
        let fl = seos_tern.vls_tp_flash(t, 3.0e6, &z_tern).unwrap();
        assert_eq!(
            fl.phases.len(),
            3,
            "benchmark state T={t} K must reach genuine 3-phase V+L+S"
        );
    }
    bench_ns(
        "vls_tp_flash_ternary_vls",
        rounds,
        (500 / scale).max(10),
        |i| {
            let t = temps_vls[i % temps_vls.len()];
            let fl = black_box(&seos_tern)
                .vls_tp_flash(black_box(t), black_box(3.0e6), black_box(&z_tern))
                .unwrap();
            fl.solid_fraction() + fl.fugacity_residual
        },
    );
}
