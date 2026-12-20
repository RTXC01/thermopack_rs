"""Validate solideos, h2o_gibbs fluid coupling, vls, solid_saturation, hydrate,
and hydrate_curves Rust parity against live exact-source Fortran."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "tests/fixtures/hydrates_solids_vls.csv"
PROBE = Path(__file__).with_name("hydrates_solids_vls_probe.f90")

EXPECTED_TAGS = {
    "SOLID_COUPLED": "SOLID_COUPLED",
    "SOLID_FORMING": "SOLID_FORMING",
    "VLS_SINGLE": "VLS_SINGLE",
    "VLS_VLWS": "VLS_VLWS",
    "SOLID_SINGLE_EQ": "SOLID_SINGLE_EQ",
    "SOLID_POINT_ENV": "SOLID_POINT_ENV",
    "SOLID_THREE_PH": "SOLID_THREE_PH",
    "SOLID_CORR_SCALED": "SOLID_CORR_SCALED",
    "HYDRATE_KERNEL": "HYDRATE_KERNEL",
    "HYDRATE_TVN": "HYDRATE_TVN",
    "HYDRATE_POYNTING": "HYDRATE_POYNTING",
    "HYDRATE_CURVE_1PH": "HYDRATE_CURVE_1PH",
    "HYDRATE_CURVE_2PH": "HYDRATE_CURVE_2PH",
    "HYDRATE_MAP": "HYDRATE_MAP",
}


def _fmt_vec(vals):
    return " ".join(repr(float(v)) for v in vals)


def cases():
    """Yield (case_id, category, expected_count, stdin_text) tuples."""

    def header(mode, variant, comps, eos, mix, ref, solid_comp, nc, phase_flag):
        return [
            mode,
            variant,
            comps,
            eos,
            mix,
            ref,
            solid_comp,
            f"{nc} {phase_flag}",
        ]

    # ---- 1. SOLID_COUPLED (solideos + h2o_gibbs / co2_gibbs fluid coupling) ----
    def solid_coupled(cid, comps, eos, mix, ref, solid_comp, t, p, z):
        lines = header("SOLID_COUPLED", "default", comps, eos, mix, ref, solid_comp, len(z), 0)
        lines += [f"{t!r} {p!r}", _fmt_vec(z)]
        return (cid, "SOLID_COUPLED", 14, "\n".join(lines) + "\n")

    yield solid_coupled("solid_coupled|H2O|SRK|Classic|DEFAULT|H2O|250|1e5|1.0", "H2O", "SRK", "Classic", "DEFAULT", "H2O", 250.0, 1.0e5, [1.0])
    yield solid_coupled("solid_coupled|H2O|PR|Classic|DEFAULT|H2O|265|5e6|1.0", "H2O", "PR", "Classic", "DEFAULT", "H2O", 265.0, 5.0e6, [1.0])
    yield solid_coupled("solid_coupled|H2O|CPA-SRK|Classic|DEFAULT|H2O|260|2e6|1.0", "H2O", "CPA-SRK", "Classic", "DEFAULT", "H2O", 260.0, 2.0e6, [1.0])
    yield solid_coupled("solid_coupled|CO2,H2O|SRK|Classic|DEFAULT|H2O|255|1e6|0.0,1.0", "CO2,H2O", "SRK", "Classic", "DEFAULT", "H2O", 255.0, 1.0e6, [0.0, 1.0])
    yield solid_coupled("solid_coupled|CO2,H2O|CPA-SRK|Classic|DEFAULT|H2O|270|5e5|0.0,1.0", "CO2,H2O", "CPA-SRK", "Classic", "DEFAULT", "H2O", 270.0, 5.0e5, [0.0, 1.0])
    yield solid_coupled("solid_coupled|CO2|PR|Classic|DEFAULT|CO2|200|1e5|1.0", "CO2", "PR", "Classic", "DEFAULT", "CO2", 200.0, 1.0e5, [1.0])
    yield solid_coupled("solid_coupled|CO2,N2|PR|Classic|DEFAULT|CO2|210|2e6|1.0,0.0", "CO2,N2", "PR", "Classic", "DEFAULT", "CO2", 210.0, 2.0e6, [1.0, 0.0])

    # ---- 2. SOLID_FORMING (solideos::isFormingSolid) ----
    def solid_forming(cid, comps, eos, mix, ref, solid_comp, phase_flag, t, p, z):
        lines = header("SOLID_FORMING", "default", comps, eos, mix, ref, solid_comp, len(z), phase_flag)
        lines += [f"{t!r} {p!r}", _fmt_vec(z)]
        return (cid, "SOLID_FORMING", 2, "\n".join(lines) + "\n")

    # phase_flag: 1=LIQPH, 2=VAPPH
    yield solid_forming("solid_forming|CO2,N2|PR|Classic|DEFAULT|CO2|2|200|1e6|0.95,0.05", "CO2,N2", "PR", "Classic", "DEFAULT", "CO2", 2, 200.0, 1.0e6, [0.95, 0.05])
    yield solid_forming("solid_forming|CO2,N2|PR|Classic|DEFAULT|CO2|2|250|1e6|0.95,0.05", "CO2,N2", "PR", "Classic", "DEFAULT", "CO2", 2, 250.0, 1.0e6, [0.95, 0.05])
    yield solid_forming("solid_forming|CO2,H2O|SRK|Classic|DEFAULT|H2O|1|260|1e5|0.1,0.9", "CO2,H2O", "SRK", "Classic", "DEFAULT", "H2O", 1, 260.0, 1.0e5, [0.1, 0.9])

    # ---- 3. VLS_SINGLE (vlsThermo/vlsSpecificVolume/vlsEnthalpy/vlsEntropy) ----
    def vls_single(cid, comps, eos, mix, ref, solid_comp, phase_flag, t, p, z):
        nc = len(z)
        lines = header("VLS_SINGLE", "default", comps, eos, mix, ref, solid_comp, nc, phase_flag)
        lines += [f"{t!r} {p!r}", _fmt_vec(z)]
        return (cid, "VLS_SINGLE", 6 * nc + 9, "\n".join(lines) + "\n")

    # SOLIDPH = 5, LIQPH = 1, VAPPH = 2
    yield vls_single("vls_single|CO2,N2|PR|Classic|DEFAULT|CO2|5|205|1e6|1.0,0.0", "CO2,N2", "PR", "Classic", "DEFAULT", "CO2", 5, 205.0, 1.0e6, [1.0, 0.0])
    yield vls_single("vls_single|CO2,N2|PR|Classic|DEFAULT|CO2|2|240|1e6|0.9,0.1", "CO2,N2", "PR", "Classic", "DEFAULT", "CO2", 2, 240.0, 1.0e6, [0.9, 0.1])
    yield vls_single("vls_single|CO2,N2|PR|Classic|DEFAULT|CO2|1|220|3e6|0.95,0.05", "CO2,N2", "PR", "Classic", "DEFAULT", "CO2", 1, 220.0, 3.0e6, [0.95, 0.05])
    yield vls_single("vls_single|CO2,H2O|SRK|Classic|DEFAULT|H2O|5|255|5e5|0.0,1.0", "CO2,H2O", "SRK", "Classic", "DEFAULT", "H2O", 5, 255.0, 5.0e5, [0.0, 1.0])

    # ---- 4. VLS_VLWS (specificVolumeVLWS/specificEnthalpyVLWS/specificEntropyVLWS) ----
    def vls_vlws(cid, comps, eos, mix, ref, solid_comp, t, p, betas, y, x, w, zs):
        nc = len(y)
        lines = header("VLS_VLWS", "default", comps, eos, mix, ref, solid_comp, nc, 0)
        lines += [
            f"{t!r} {p!r}",
            _fmt_vec(betas),
            _fmt_vec(y),
            _fmt_vec(x),
            _fmt_vec(w),
            _fmt_vec(zs),
        ]
        return (cid, "VLS_VLWS", 3, "\n".join(lines) + "\n")

    yield vls_vlws(
        "vls_vlws|CO2,N2|PR|Classic|DEFAULT|CO2|210|2e6|0.4,0.35,0.0,0.25",
        "CO2,N2", "PR", "Classic", "DEFAULT", "CO2", 210.0, 2.0e6,
        [0.4, 0.35, 0.0, 0.25], [0.8, 0.2], [0.97, 0.03], [0.0, 0.0], [1.0, 0.0],
    )
    yield vls_vlws(
        "vls_vlws|CO2,H2O|SRK|Classic|DEFAULT|H2O|260|1e6|0.5,0.0,0.2,0.3",
        "CO2,H2O", "SRK", "Classic", "DEFAULT", "H2O", 260.0, 1.0e6,
        [0.5, 0.0, 0.2, 0.3], [0.99, 0.01], [0.0, 0.0], [0.02, 0.98], [0.0, 1.0],
    )

    # ---- 5. SOLID_SINGLE_EQ (solidFluidEqSingleComp specP) ----
    def solid_single_eq(cid, comps, eos, solid_comp, phase_flag, t_guess, p_spec):
        lines = header("SOLID_SINGLE_EQ", "default", comps, eos, "Classic", "DEFAULT", solid_comp, 1, phase_flag)
        lines += [f"{t_guess!r} {p_spec!r}", "1.0"]
        return (cid, "SOLID_SINGLE_EQ", 3, "\n".join(lines) + "\n")

    yield solid_single_eq("solid_single_eq|CO2|PR|CO2|2|200|2e5", "CO2", "PR", "CO2", 2, 200.0, 2.0e5)
    yield solid_single_eq("solid_single_eq|CO2|PR|CO2|1|220|1e7", "CO2", "PR", "CO2", 1, 220.0, 1.0e7)
    yield solid_single_eq("solid_single_eq|CO2|SRK|CO2|2|195|1e5", "CO2", "SRK", "CO2", 2, 195.0, 1.0e5)

    # ---- 6. SOLID_POINT_ENV (multicomponent solidPointOnEnvelope + newton_extrapolate_solid) ----
    def solid_point_env(cid, comps, eos, solid_comp, phase_flag, t, p, beta_sol, s_flag, dln_s, z):
        lines = header("SOLID_POINT_ENV", "default", comps, eos, "Classic", "DEFAULT", solid_comp, len(z), phase_flag)
        lines += [f"{t!r} {p!r} {beta_sol!r} {s_flag} {dln_s!r}", _fmt_vec(z)]
        return (cid, "SOLID_POINT_ENV", 6, "\n".join(lines) + "\n")

    yield solid_point_env("solid_point_env|CO2,N2|PR|CO2|2|200|3e5|0.0|2|-0.05|0.95,0.05", "CO2,N2", "PR", "CO2", 2, 200.0, 3.0e5, 0.0, 2, -0.05, [0.95, 0.05])
    yield solid_point_env("solid_point_env|CO2,N2|PR|CO2|1|216|5e6|0.0|2|0.05|0.95,0.05", "CO2,N2", "PR", "CO2", 1, 216.0, 5.0e6, 0.0, 2, 0.05, [0.95, 0.05])
    yield solid_point_env("solid_point_env|CO2,N2|PR|CO2|2|205|3e5|0.1|1|0.01|0.95,0.05", "CO2,N2", "PR", "CO2", 2, 205.0, 3.0e5, 0.1, 1, 0.01, [0.95, 0.05])

    # ---- 7. SOLID_THREE_PH (tripleAreaEdge + threePhaseLineTemperature + tripleLineDiff) ----
    def solid_three_ph(cid, comps, eos, solid_comp, p_spec, z):
        nc = len(z)
        lines = header("SOLID_THREE_PH", "default", comps, eos, "Classic", "DEFAULT", solid_comp, nc, 0)
        lines += [f"{p_spec!r}", _fmt_vec(z)]
        return (cid, "SOLID_THREE_PH", 9 + 2 * nc, "\n".join(lines) + "\n")

    yield solid_three_ph("solid_three_ph|CO2,N2|PR|CO2|1.5e6|0.95,0.05", "CO2,N2", "PR", "CO2", 1.5e6, [0.95, 0.05])
    yield solid_three_ph("solid_three_ph|CO2,N2|PR|CO2|1.0e6|0.98,0.02", "CO2,N2", "PR", "CO2", 1.0e6, [0.98, 0.02])
    yield solid_three_ph("solid_three_ph|CO2,C1,N2|PR|CO2|1.5e6|0.92,0.04,0.04", "CO2,C1,N2", "PR", "CO2", 1.5e6, [0.92, 0.04, 0.04])

    # ---- 8. SOLID_CORR_SCALED (melting/sublimation with scale_to_eos=.true.) ----
    def solid_corr_scaled(cid, kind, comps, eos, solid_idx, t_lim, n_pts):
        lines = header("SOLID_CORR_SCALED", kind, comps, eos, "Classic", "DEFAULT", "CO2", 1, 0)
        lines += [f"{t_lim!r} {solid_idx} {n_pts}"]
        return (cid, "SOLID_CORR_SCALED", 2 * n_pts, "\n".join(lines) + "\n")

    yield solid_corr_scaled("solid_corr_scaled|melting|CO2|PR|1|300|5", "melting", "CO2", "PR", 1, 300.0, 5)
    yield solid_corr_scaled("solid_corr_scaled|sublimation|CO2|PR|1|160|5", "sublimation", "CO2", "PR", 1, 160.0, 5)
    yield solid_corr_scaled("solid_corr_scaled|sublimation|C1|SRK|1|75|5", "sublimation", "C1", "SRK", 1, 75.0, 5)
    yield solid_corr_scaled("solid_corr_scaled|melting|AR|PR|1|120|5", "melting", "AR", "PR", 1, 120.0, 5)

    # ---- 9. HYDRATE_KERNEL (Kihara potential, zero integrand, Langmuir constants) ----
    def hydrate_kernel(cid, comps, eos, ref, t, r_eval, kparam):
        nc = len(comps.split(","))
        lines = header("HYDRATE_KERNEL", "default", comps, eos, "Classic", ref, "H2O", nc, 0)
        lines += [f"{t!r} {r_eval!r}", _fmt_vec(kparam)]
        return (cid, "HYDRATE_KERNEL", 8 + 4 * nc, "\n".join(lines) + "\n")

    yield hydrate_kernel("hydrate_kernel|CO2,H2O|SRK|DEFAULT|273.16|0.5", "CO2,H2O", "SRK", "DEFAULT", 273.16, 0.5, [20.0, 3.95, 0.7530, 2.9040, 171.97, 273.16])
    yield hydrate_kernel("hydrate_kernel|CO2,H2O|SRK|SLOAN|265.0|0.6", "CO2,H2O", "SRK", "SLOAN", 265.0, 0.6, [24.0, 4.33, 0.6805, 2.97638, 175.405, 265.0])
    yield hydrate_kernel("hydrate_kernel|CO2,H2O|SRK|JAGER|280.0|0.4", "CO2,H2O", "SRK", "JAGER", 280.0, 0.4, [20.0, 3.95, 0.6805, 2.9463252, 175.405, 280.0])
    yield hydrate_kernel("hydrate_kernel|C1,H2O|SRK|AVALONITIS|275.0|0.5", "C1,H2O", "SRK", "AVALONITIS", 275.0, 0.5, [24.0, 4.33, 0.295, 3.067, 199.5, 275.0])
    yield hydrate_kernel("hydrate_kernel|CO2,C1,H2O|SRK|DEFAULT|270.0|0.45", "CO2,C1,H2O", "SRK", "DEFAULT", 270.0, 0.45, [20.0, 3.95, 0.2950, 3.2512, 153.69, 270.0])

    # ---- 10. HYDRATE_POYNTING (poynting_water_ice) ----
    def hydrate_poynting(cid, comps, eos, t, p):
        lines = header("HYDRATE_POYNTING", "default", comps, eos, "Classic", "DEFAULT", "H2O", len(comps.split(",")), 0)
        lines += [f"{t!r} {p!r}"]
        return (cid, "HYDRATE_POYNTING", 3, "\n".join(lines) + "\n")

    yield hydrate_poynting("hydrate_poynting|CO2,H2O|SRK|210|5e5", "CO2,H2O", "SRK", 210.0, 5.0e5)
    yield hydrate_poynting("hydrate_poynting|CO2,H2O|SRK|260|5e6", "CO2,H2O", "SRK", 260.0, 5.0e6)

    # ---- 11. HYDRATE_TVN (fugacity_water_in_hydrate_TVn + TPx baseline + melting T) ----
    def hydrate_tvn(cid, comps, eos, ref, phase_flag, t, v, p, use_ice, z):
        nc = len(z)
        lines = header("HYDRATE_TVN", "default", comps, eos, "Classic", ref, "H2O", nc, phase_flag)
        lines += [f"{t!r} {v!r} {p!r} {1 if use_ice else 0}", _fmt_vec(z)]
        return (cid, "HYDRATE_TVN", 5 + nc, "\n".join(lines) + "\n")

    yield hydrate_tvn("hydrate_tvn|CO2,H2O|SRK|DEFAULT|2|265|8e-4|2e6|ice|0.9999,0.0001", "CO2,H2O", "SRK", "DEFAULT", 2, 265.0, 8.0e-4, 2.0e6, True, [0.9999, 0.0001])
    yield hydrate_tvn("hydrate_tvn|CO2,H2O|SRK|DEFAULT|2|280|7e-4|2.5e6|ice|0.999,0.001", "CO2,H2O", "SRK", "DEFAULT", 2, 280.0, 7.0e-4, 2.5e6, True, [0.999, 0.001])
    yield hydrate_tvn("hydrate_tvn|CO2,H2O|SRK|DEFAULT|2|260|1e-3|1.5e6|poynting|0.9999,0.0001", "CO2,H2O", "SRK", "DEFAULT", 2, 260.0, 1.0e-3, 1.5e6, False, [0.9999, 0.0001])
    yield hydrate_tvn("hydrate_tvn|C1,H2O|PR|SLOAN|2|278|5e-4|4e6|ice|0.9995,0.0005", "C1,H2O", "PR", "SLOAN", 2, 278.0, 5.0e-4, 4.0e6, True, [0.9995, 0.0005])
    yield hydrate_tvn("hydrate_tvn|CO2,N2,H2O|SRK|DEFAULT|2|268|9e-4|2e6|ice|0.8499,0.15,0.0001", "CO2,N2,H2O", "SRK", "DEFAULT", 2, 268.0, 9.0e-4, 2.0e6, True, [0.8499, 0.15, 0.0001])
    yield hydrate_tvn("hydrate_tvn|CO2,H2O|CPA-SRK|DEFAULT|2|276|7.5e-4|2.5e6|ice|0.999,0.001", "CO2,H2O", "CPA-SRK", "DEFAULT", 2, 276.0, 7.5e-4, 2.5e6, True, [0.999, 0.001])

    # ---- 12. HYDRATE_CURVE_1PH (newton_single_phase_fluid_hydrate_curve) ----
    def hydrate_curve_1ph(cid, comps, eos, ref, t, v, s_flag, z):
        lines = header("HYDRATE_CURVE_1PH", "default", comps, eos, "Classic", ref, "H2O", len(z), 0)
        lines += [f"{t!r} {v!r} {s_flag}", _fmt_vec(z)]
        return (cid, "HYDRATE_CURVE_1PH", 3, "\n".join(lines) + "\n")

    yield hydrate_curve_1ph("hydrate_curve_1ph|CO2,H2O|SRK|DEFAULT|263.945|6.121e-4|1|0.9999,0.0001", "CO2,H2O", "SRK", "DEFAULT", 263.94514142386441, 6.1210979165482525e-4, 1, [1.0 - 100.0e-6, 100.0e-6])
    yield hydrate_curve_1ph("hydrate_curve_1ph|CO2,H2O|SRK|DEFAULT|263.945|6.121e-4|2|0.9999,0.0001", "CO2,H2O", "SRK", "DEFAULT", 263.94514142386441, 6.1210979165482525e-4, 2, [1.0 - 100.0e-6, 100.0e-6])
    yield hydrate_curve_1ph("hydrate_curve_1ph|CO2,H2O|SRK|DEFAULT|263.945|6.121e-4|3|0.9999,0.0001", "CO2,H2O", "SRK", "DEFAULT", 263.94514142386441, 6.1210979165482525e-4, 3, [1.0 - 100.0e-6, 100.0e-6])

    # ---- 13. HYDRATE_CURVE_2PH (newton_two_phase_fluid_hydrate_curve) ----
    def hydrate_curve_2ph(cid, comps, eos, ref, x_init, z):
        nc = len(z)
        lines = header("HYDRATE_CURVE_2PH", "default", comps, eos, "Classic", ref, "H2O", nc, 0)
        lines += [_fmt_vec(x_init), _fmt_vec(z)]
        return (cid, "HYDRATE_CURVE_2PH", 2 + nc + 4, "\n".join(lines) + "\n")

    yield hydrate_curve_2ph(
        "hydrate_curve_2ph|CO2,H2O|SRK|DEFAULT|0.99|0.9999,0.0001",
        "CO2,H2O", "SRK", "DEFAULT",
        [1.9652658382049047e-3, -3.0268140104256873, 5.5757412839164209, -7.3985988934060671, -9.8895239674956770, 0.99],
        [1.0 - 100.0e-6, 100.0e-6],
    )

    # ---- 14. HYDRATE_MAP (map_hydrate_appearance_curve) ----
    def hydrate_map(cid, comps, eos, ref, p_lo, p_hi, t_lo, z):
        lines = header("HYDRATE_MAP", "default", comps, eos, "Classic", ref, "H2O", len(z), 0)
        lines += [f"{p_lo!r} {p_hi!r} {t_lo!r}", _fmt_vec(z)]
        return (cid, "HYDRATE_MAP", 7, "\n".join(lines) + "\n")

    yield hydrate_map("hydrate_map|CO2,H2O|SRK|DEFAULT|1e3|1.5e7|100|0.9999,0.0001", "CO2,H2O", "SRK", "DEFAULT", 1.0e3, 1.5e7, 100.0, [1.0 - 100.0e-6, 100.0e-6])


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate_case_definitions(all_cases):
    seen = set()
    for cid, category, expected_count, _ in all_cases:
        if cid in seen:
            raise RuntimeError(f"Duplicate case_id: {cid}")
        seen.add(cid)
        if category not in EXPECTED_TAGS:
            raise RuntimeError(f"Unknown category: {category}")
        if expected_count <= 0:
            raise RuntimeError(f"Invalid expected_count for {cid}: {expected_count}")


def extract_live_case_row(cid, category, expected_count, stdout):
    expected_tag = EXPECTED_TAGS[category]
    matches = []
    for raw in stdout.splitlines():
        parts = raw.strip().split()
        if parts and parts[0] == expected_tag:
            matches.append(parts)
    if len(matches) != 1:
        raise RuntimeError(f"{cid}: expected 1 '{expected_tag}' line, found {len(matches)} in:\n{stdout}")
    vals = matches[0][1:]
    if len(vals) != expected_count:
        raise RuntimeError(f"{cid}: expected {expected_count} values, got {len(vals)}")
    for v in vals:
        x = float(v)
        if not math.isfinite(x):
            raise RuntimeError(f"{cid}: non-finite value {v!r}")
    return expected_tag, vals


def verify_defect_hydrate_tpx_output(stdout):
    lines = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_HYD_TPX")]
    if len(lines) != 1 or len(lines[0]) != 3:
        raise RuntimeError(f"Unexpected DEFECT_HYD_TPX output: {stdout!r}")
    f_tpx, f_tvn = float(lines[0][1]), float(lines[0][2])
    if not (math.isfinite(f_tpx) and math.isfinite(f_tvn)):
        raise RuntimeError("Non-finite DEFECT_HYD_TPX values")
    # At 99.99% CO2, omitting x_CO2=0.9999 shifts f_wh slightly; verify discrepancy exists.
    if abs(f_tpx - f_tvn) <= 1.0e-6 * max(abs(f_tpx), abs(f_tvn)):
        raise RuntimeError(f"Expected TPx/TVn mismatch from omitted x_i, got {f_tpx} vs {f_tvn}")


def verify_defect_kihara_fallback_output(stdout):
    lines = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_KIHARA_FALLBACK")]
    if len(lines) != 1 or len(lines[0]) != 3:
        raise RuntimeError(f"Unexpected DEFECT_KIHARA_FALLBACK output: {stdout!r}")
    c_small, c_large = float(lines[0][1]), float(lines[0][2])
    if not (math.isfinite(c_small) and math.isfinite(c_large)):
        raise RuntimeError("Non-finite DEFECT_KIHARA_FALLBACK values")
    # For C1 at 273.16 K: AVALONITIS gives C_small >> KALORAZI/DEFAULT (~3.7e-6)
    if c_small < 1.0e-5:
        raise RuntimeError(f"Expected Avalonitis C1 fallback (C_small > 1e-5), got {c_small}")


def verify_defect_poynting_dt_output(stdout):
    lines = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_POYNTING_DT")]
    if len(lines) != 1 or len(lines[0]) != 3:
        raise RuntimeError(f"Unexpected DEFECT_POYNTING_DT output: {stdout!r}")
    ana, fd = float(lines[0][1]), float(lines[0][2])
    if not (math.isfinite(ana) and math.isfinite(fd)):
        raise RuntimeError("Non-finite DEFECT_POYNTING_DT values")
    if abs(ana - fd) <= 1.0e-5 * max(abs(ana), abs(fd)):
        raise RuntimeError(f"Expected Poynting dT discrepancy, got ana={ana}, fd={fd}")


def verify_defect_spect_result(returncode, stdout, stderr):
    # Upstream solidFluidEqSingleComp sets X(1)=log(p) instead of XX(1)=log(p), leaving
    # the solver iterate uninitialized and returning either ierr /= 0 or a corrupted
    # finite pressure (~1.688 MPa instead of ~1.48 MPa at 216.8 K).
    # Require returncode == 0 and a finite DEFECT_SPECT observation so missing runtimes,
    # crashes, or NaN outputs fail closed.
    if returncode != 0:
        raise RuntimeError(
            f"DEFECT_SPECT exited with non-zero status {returncode}: stdout={stdout!r} stderr={stderr!r}"
        )
    lines = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_SPECT")]
    if len(lines) != 1 or len(lines[0]) != 4:
        raise RuntimeError(f"Unexpected DEFECT_SPECT output: {stdout!r} / {stderr!r}")
    ierr = int(lines[0][1])
    t_out = float(lines[0][2])
    p_out = float(lines[0][3])
    if not (math.isfinite(t_out) and math.isfinite(p_out)):
        raise RuntimeError(f"Non-finite DEFECT_SPECT values: t={t_out!r}, p={p_out!r}")
    if ierr == 0 and abs(p_out - 1.48e6) < 1.0e5:
        raise RuntimeError(f"Expected specT bug to fail or diverge, got ierr={ierr}, p={p_out}")


def verify_defect_h2o_cp_output(stdout):
    lines = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_H2O_CP")]
    if len(lines) != 1 or len(lines[0]) != 3:
        raise RuntimeError(f"Unexpected DEFECT_H2O_CP output: {stdout!r}")
    dhdt, fd = float(lines[0][1]), float(lines[0][2])
    if not (math.isfinite(dhdt) and math.isfinite(fd)) or fd == 0.0:
        raise RuntimeError(f"Invalid/non-finite DEFECT_H2O_CP values: dhdt={dhdt!r}, fd={fd!r}")
    ratio = dhdt / fd
    if not math.isfinite(ratio) or abs(ratio - 0.01801528) > 1.0e-4:
        raise RuntimeError(f"Expected sh2o_heat_capacity/FD ratio ~0.01801528, got {ratio}")


def verify_upstream_defects(exe, env):
    def run_defect(variant):
        return subprocess.run(
            [exe],
            input=f"DEFECT\n{variant}\n",
            text=True,
            env=env,
            capture_output=True,
            timeout=30,
        )

    r = run_defect("hydrate_tpx_missing_x")
    if r.returncode != 0:
        raise RuntimeError(f"hydrate_tpx_missing_x failed: {r.stdout} {r.stderr}")
    verify_defect_hydrate_tpx_output(r.stdout)

    r = run_defect("hydrate_kihara_unmatched_fallback")
    if r.returncode != 0:
        raise RuntimeError(f"hydrate_kihara_unmatched_fallback failed: {r.stdout} {r.stderr}")
    verify_defect_kihara_fallback_output(r.stdout)

    r = run_defect("hydrate_poynting_dt")
    if r.returncode != 0:
        raise RuntimeError(f"hydrate_poynting_dt failed: {r.stdout} {r.stderr}")
    verify_defect_poynting_dt_output(r.stdout)

    r = run_defect("solid_fluid_eq_spect")
    verify_defect_spect_result(r.returncode, r.stdout, r.stderr)

    r = run_defect("solid_h2o_cp_mw")
    if r.returncode != 0:
        raise RuntimeError(f"solid_h2o_cp_mw failed: {r.stdout} {r.stderr}")
    verify_defect_h2o_cp_output(r.stdout)


def self_test():
    def must_reject(fn, *args):
        try:
            fn(*args)
        except RuntimeError:
            return
        raise AssertionError(f"Expected {fn.__name__}{args!r} to raise RuntimeError")

    must_reject(verify_defect_hydrate_tpx_output, "DEFECT_HYD_TPX 100.0 100.0\n")
    must_reject(verify_defect_hydrate_tpx_output, "DEFECT_HYD_TPX nan 101.0\n")
    verify_defect_hydrate_tpx_output("DEFECT_HYD_TPX 100.0 101.0\n")

    must_reject(verify_defect_kihara_fallback_output, "DEFECT_KIHARA_FALLBACK 2.0e-7 1.0e-6\n")
    must_reject(verify_defect_kihara_fallback_output, "DEFECT_KIHARA_FALLBACK nan 1.0e-2\n")
    verify_defect_kihara_fallback_output("DEFECT_KIHARA_FALLBACK 1.0e-3 1.0e-2\n")

    must_reject(verify_defect_poynting_dt_output, "DEFECT_POYNTING_DT 10.0 10.0\n")
    must_reject(verify_defect_poynting_dt_output, "DEFECT_POYNTING_DT 10.0 nan\n")
    verify_defect_poynting_dt_output("DEFECT_POYNTING_DT 10.0 10.1\n")

    must_reject(verify_defect_spect_result, 127, "", "missing runtime")
    must_reject(verify_defect_spect_result, 1, "", "abort")
    must_reject(verify_defect_spect_result, 0, "DEFECT_SPECT 0 216.8 nan\n", "")
    must_reject(verify_defect_spect_result, 0, "DEFECT_SPECT 0 nan 1.688e6\n", "")
    must_reject(verify_defect_spect_result, 0, "DEFECT_SPECT 0 216.8 inf\n", "")
    must_reject(verify_defect_spect_result, 0, "DEFECT_SPECT 0 216.8 1.48e6\n", "")
    verify_defect_spect_result(0, "DEFECT_SPECT 0 216.8 1.6882539e6\n", "")
    verify_defect_spect_result(0, "DEFECT_SPECT 2 216.8 1.0\n", "")

    must_reject(verify_defect_h2o_cp_output, "DEFECT_H2O_CP 35.0 35.0\n")
    must_reject(verify_defect_h2o_cp_output, "DEFECT_H2O_CP nan 35.0\n")
    must_reject(verify_defect_h2o_cp_output, "DEFECT_H2O_CP 0.6305348 nan\n")
    must_reject(verify_defect_h2o_cp_output, "DEFECT_H2O_CP 0.6305348 0.0\n")
    verify_defect_h2o_cp_output("DEFECT_H2O_CP 0.6305348 35.0\n")

    all_cases = list(cases())
    validate_case_definitions(all_cases)
    must_reject(validate_case_definitions, [all_cases[0], all_cases[0]])
    must_reject(validate_case_definitions, [("bad", "UNKNOWN", 1, "")])
    must_reject(extract_live_case_row, "c1", "VLS_VLWS", 3, "VLS_VLWS 1.0 2.0\n")
    must_reject(extract_live_case_row, "c1", "VLS_VLWS", 3, "VLS_VLWS 1.0 2.0 NaN\n")
    tag, vals = extract_live_case_row("c1", "VLS_VLWS", 3, "VLS_VLWS 1.0 2.0 3.0\n")
    if tag != "VLS_VLWS" or vals != ["1.0", "2.0", "3.0"]:
        raise RuntimeError(f"Unexpected live parse: {(tag, vals)!r}")
    print(f"Self-test passed ({len(all_cases)} pinned case definitions and 5 defect validators)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", default="gfortran")
    parser.add_argument("--reference-dir", default=None)
    parser.add_argument("--write-fixture", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return

    ref = Path(args.reference_dir).resolve() if args.reference_dir else (ROOT / ".reference")
    compiler = Path(shutil.which(args.compiler) or args.compiler).resolve()
    env = dict(os.environ)
    env["PATH"] = os.pathsep.join([str(ref), str(compiler.parent), env["PATH"]])
    lib = ref / ("thermopack.dll" if os.name == "nt" else "libthermopack.so")
    flags = ["-Wl,--stack,33554432"] if os.name == "nt" else ["-Wl,-rpath," + str(ref)]
    all_cases = list(cases())
    validate_case_definitions(all_cases)

    with tempfile.TemporaryDirectory(dir=ref) as tmp:
        exe = Path(tmp) / ("hydrates_solids_vls_probe.exe" if os.name == "nt" else "hydrates_solids_vls_probe")
        subprocess.run(
            [compiler, "-fdefault-real-8", "-fdefault-double-8", "-I", ref, PROBE, lib, *flags, "-o", exe],
            check=True,
            env=env,
        )
        verify_upstream_defects(exe, env)
        live = Path(tmp) / "live.csv"
        with live.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter=";", lineterminator="\n")
            writer.writerow(["case_id", "category", "tag", "values"])
            for cid, category, expected_count, stdin in all_cases:
                proc = subprocess.run([exe], input=stdin, text=True, env=env, capture_output=True, timeout=60)
                if proc.returncode:
                    raise RuntimeError((cid, proc.stdout, proc.stderr))
                tag, values = extract_live_case_row(cid, category, expected_count, proc.stdout)
                writer.writerow([cid, category, tag, ",".join(values)])

        env["HYDRATES_SOLIDS_VLS_FIXTURE"] = str(live)
        subprocess.run(
            ["cargo", "test", "--test", "hydrates_solids_vls", "exact_source_hydrates_solids_vls"],
            cwd=ROOT,
            env=env,
            check=True,
        )
        if args.write_fixture:
            FIXTURE.write_bytes(live.read_bytes())
            metadata = {
                "cases": len(all_cases),
                "fixture_sha256": sha(FIXTURE),
                "probe_sha256": sha(PROBE),
                "build": json.loads((ref / "metadata.json").read_text(encoding="utf-8")),
            }
            FIXTURE.with_suffix(".metadata.json").write_text(
                json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
            )
    print(f"{len(all_cases)} live hydrates / solideos / solid_saturation / VLS cases passed")


if __name__ == "__main__":
    main()
