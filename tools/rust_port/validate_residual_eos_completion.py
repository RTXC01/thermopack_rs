"""Validate PR 8 residual-EOS family completion (SW/PT three-parameter cubics,
PeTS SAFT interface hooks + response/sound, MBWR completion + stableDensity/meta_extrem,
MultiparameterIdealMixture residual TP + TV Fideal, non-DEFAULT MEOS reference states,
non-cubic F_VVV, and LJ-UV boundary) against live exact-source Fortran."""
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
FIXTURE = ROOT / "tests/fixtures/residual_eos_completion.csv"
PROBE = Path(__file__).with_name("residual_eos_completion_probe.f90")

EXPECTED_TAGS = {
    "EOSDATA": "EOSDATA",
    "CUBIC3_TP": "CUBIC3_TP",
    "CUBIC3_TV": "CUBIC3_TV",
    "PETS_SAFT_HOOKS": "PETS_SAFT_HOOKS",
    "MBWR_COMPLETION": "MBWR_COMPLETION",
    "MEOS_MIX_COMPLETION": "MEOS_MIX_COMPLETION",
}


def _fmt_vec(vals):
    return " ".join(repr(float(v)) for v in vals)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cases():
    """Yield (case_id, category, expected_count, stdin_text) tuples."""
    # ---- 1. EOSDATA (SW & PT descriptors) ----
    for label in ["SW", "PT"]:
        yield (f"eosdata|{label}", "EOSDATA", 5, f"EOSDATA\n{label}\n")

    # ---- 2. CUBIC3_TP (SW & PT via init_cubic, init_thermo, init_cubic_pseudo) ----
    def cubic3_tp(cid, submode, comps, eos, alpha, phase_flag, t, p, z, pseudo=None):
        nc = len(z)
        count = 26 + 6 * nc + nc * nc
        lines = [
            "CUBIC3_TP",
            submode,
            comps,
            eos,
            alpha,
            f"{nc} {phase_flag}",
            f"{t!r} {p!r}",
            _fmt_vec(z),
        ]
        if pseudo is not None:
            tcs, pcs, acfs, mws = pseudo
            lines.append(_fmt_vec(tcs))
            lines.append(_fmt_vec(pcs))
            lines.append(_fmt_vec(acfs))
            lines.append(_fmt_vec(mws))
        return (cid, "CUBIC3_TP", count, "\n".join(lines) + "\n")

    # SW pure, binary, ternary (vapor, liquid, min-Gibbs, init_thermo, init_cubic_pseudo)
    yield cubic3_tp("cubic3_tp|cubic|SW|C1|Classic|2|260|2e6|1.0", "cubic", "C1", "SW", "Classic", 2, 260.0, 2.0e6, [1.0])
    yield cubic3_tp("cubic3_tp|cubic|SW|C1,CO2|Classic|2|320|4e6|0.6,0.4", "cubic", "C1,CO2", "SW", "Classic", 2, 320.0, 4.0e6, [0.6, 0.4])
    yield cubic3_tp("cubic3_tp|cubic|SW|C1,C2,C3|Classic|1|220|8e6|0.2,0.3,0.5", "cubic", "C1,C2,C3", "SW", "Classic", 1, 220.0, 8.0e6, [0.2, 0.3, 0.5])
    yield cubic3_tp("cubic3_tp|thermo|SW|C1,CO2,NC4|Classic|3|310|5e6|0.5,0.3,0.2", "thermo", "C1,CO2,NC4", "SW", "Classic", 3, 310.0, 5.0e6, [0.5, 0.3, 0.2])
    yield cubic3_tp(
        "cubic3_tp|pseudo|SW|C1,PSEUDO|Classic|1|310|6e6|0.4,0.6",
        "pseudo",
        "C1,PSEUDO",
        "SW",
        "Classic",
        1,
        310.0,
        6.0e6,
        [0.4, 0.6],
        pseudo=([190.564, 580.0], [4.5992e6, 2.4e6], [0.01142, 0.38], [16.043, 128.0]),
    )

    # PT pure, binary, ternary (vapor, liquid, min-Gibbs, init_thermo, init_cubic_pseudo)
    yield cubic3_tp("cubic3_tp|cubic|PT|C1|Classic|2|260|2e6|1.0", "cubic", "C1", "PT", "Classic", 2, 260.0, 2.0e6, [1.0])
    yield cubic3_tp("cubic3_tp|cubic|PT|C1,CO2|Classic|2|320|4e6|0.6,0.4", "cubic", "C1,CO2", "PT", "Classic", 2, 320.0, 4.0e6, [0.6, 0.4])
    yield cubic3_tp("cubic3_tp|cubic|PT|C1,C2,C3|Classic|1|220|8e6|0.2,0.3,0.5", "cubic", "C1,C2,C3", "PT", "Classic", 1, 220.0, 8.0e6, [0.2, 0.3, 0.5])
    yield cubic3_tp("cubic3_tp|thermo|PT|C1,CO2,NC4|Classic|3|310|5e6|0.5,0.3,0.2", "thermo", "C1,CO2,NC4", "PT", "Classic", 3, 310.0, 5.0e6, [0.5, 0.3, 0.2])
    yield cubic3_tp(
        "cubic3_tp|pseudo|PT|C1,PSEUDO|Classic|1|310|6e6|0.4,0.6",
        "pseudo",
        "C1,PSEUDO",
        "PT",
        "Classic",
        1,
        310.0,
        6.0e6,
        [0.4, 0.6],
        pseudo=([190.564, 580.0], [4.5992e6, 2.4e6], [0.01142, 0.38], [16.043, 128.0]),
    )

    # ---- 3. CUBIC3_TV (SW & PT 10-block Helmholtz + pressure + d2P/dV2 + virials + sound) ----
    def cubic3_tv(cid, comps, eos, alpha, t, v, n_mol):
        nc = len(n_mol)
        count = 17 + 3 * nc + nc * nc
        lines = [
            "CUBIC3_TV",
            comps,
            eos,
            alpha,
            str(nc),
            f"{t!r} {v!r}",
            _fmt_vec(n_mol),
        ]
        return (cid, "CUBIC3_TV", count, "\n".join(lines) + "\n")

    yield cubic3_tv("cubic3_tv|SW|C1|Classic|260|8e-4|1.0", "C1", "SW", "Classic", 260.0, 8.0e-4, [1.0])
    yield cubic3_tv("cubic3_tv|SW|C1,CO2|Classic|320|4e-4|0.6,0.4", "C1,CO2", "SW", "Classic", 320.0, 4.0e-4, [0.6, 0.4])
    yield cubic3_tv("cubic3_tv|SW|C1,C2,C3|Classic|290|5e-4|0.5,0.3,0.2", "C1,C2,C3", "SW", "Classic", 290.0, 5.0e-4, [0.5, 0.3, 0.2])
    yield cubic3_tv("cubic3_tv|PT|C1|Classic|260|8e-4|1.0", "C1", "PT", "Classic", 260.0, 8.0e-4, [1.0])
    yield cubic3_tv("cubic3_tv|PT|C1,CO2|Classic|320|4e-4|0.6,0.4", "C1,CO2", "PT", "Classic", 320.0, 4.0e-4, [0.6, 0.4])
    yield cubic3_tv("cubic3_tv|PT|C1,C2,C3|Classic|290|5e-4|0.5,0.3,0.2", "C1,C2,C3", "PT", "Classic", 290.0, 5.0e-4, [0.5, 0.3, 0.2])

    # ---- 4. PETS_SAFT_HOOKS (dispersion, HS, alpha, de Broglie, capped potential, 1ph/2ph sound) ----
    def pets_case(cid, t, v, p, beta_v, moles):
        lines = [
            "PETS_SAFT_HOOKS",
            f"{t!r} {v!r} {p!r} {beta_v!r}",
            f"{moles!r}",
        ]
        return (cid, "PETS_SAFT_HOOKS", 46, "\n".join(lines) + "\n")

    yield pets_case("pets_hooks|vapor|200|1.5e-3|1e6|-1|1.0", 200.0, 1.5e-3, 1.0e6, -1.0, 1.0)
    yield pets_case("pets_hooks|dense|110|4.5e-5|5e6|-1|1.7", 110.0, 4.5e-5, 5.0e6, -1.0, 1.7)
    yield pets_case("pets_hooks|twophase|100|1e-3|0|0.4|1.0", 100.0, 1.0e-3, 0.0, 0.4, 1.0)
    yield pets_case("pets_hooks|twophase|120|1e-3|0|0.7|1.0", 120.0, 1.0e-3, 0.0, 0.7, 1.0)

    # ---- 5. MBWR_COMPLETION (MBWR_stableDensity + sound_velocity_2ph homogeneous & 2-phase) ----
    def mbwr_case(cid, comp, eos, t, p, beta_v):
        lines = [
            "MBWR_COMPLETION",
            comp,
            eos,
            f"{t!r} {p!r} {beta_v!r}",
        ]
        return (cid, "MBWR_COMPLETION", 3, "\n".join(lines) + "\n")

    yield mbwr_case("mbwr_comp|MBWR32|C1|250|3e6|-1", "C1", "MBWR32", 250.0, 3.0e6, -1.0)
    yield mbwr_case("mbwr_comp|MBWR32|C1|150|2e6|-1", "C1", "MBWR32", 150.0, 2.0e6, -1.0)
    yield mbwr_case("mbwr_comp|MBWR32|C1|150|0|0.35", "C1", "MBWR32", 150.0, 0.0, 0.35)
    yield mbwr_case("mbwr_comp|MBWR19|C1|250|3e6|-1", "C1", "MBWR19", 250.0, 3.0e6, -1.0)
    yield mbwr_case("mbwr_comp|MBWR19|C1|150|0|0.55", "C1", "MBWR19", 150.0, 0.0, 0.55)
    yield mbwr_case("mbwr_comp|MBWR32|N2|110|0|0.4", "N2", "MBWR32", 110.0, 0.0, 0.4)
    yield mbwr_case("mbwr_comp|MBWR32|C3|300|0|0.6", "C3", "MBWR32", 300.0, 0.0, 0.6)

    # ---- 6. MEOS_MIX_COMPLETION (NIST_MEOS_MIX residual TP + constituent NIST alpha0 TV Fideal) ----
    def meos_mix_case(cid, comps, phase_flag, t, p, v, z):
        comp_list = comps.split(",")
        nc = len(z)
        count = 18 + 4 * nc + nc * nc
        lines = [
            "MEOS_MIX_COMPLETION",
            f"{nc} {phase_flag}",
            *comp_list,
            f"{t!r} {p!r} {v!r}",
            _fmt_vec(z),
        ]
        return (cid, "MEOS_MIX_COMPLETION", count, "\n".join(lines) + "\n")

    yield meos_mix_case("meos_mix|C3,R134A|2|330|5e5|4e-3|0.6,0.4", "C3,R134A", 2, 330.0, 5.0e5, 4.0e-3, [0.6, 0.4])
    yield meos_mix_case("meos_mix|C3,R134A|1|260|2e6|1.5e-4|0.35,0.65", "C3,R134A", 1, 260.0, 2.0e6, 1.5e-4, [0.35, 0.65])
    yield meos_mix_case("meos_mix|N-H2,P-H2|2|150|1e6|1.2e-3|0.75,0.25", "N-H2,P-H2", 2, 150.0, 1.0e6, 1.2e-3, [0.75, 0.25])


def validate_case_definitions(all_cases):
    seen = set()
    for cid, category, expected_count, _stdin in all_cases:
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
    for line in stdout.splitlines():
        parts = line.strip().split()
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


def verify_defect_stop(name, returncode, stdout, stderr, expected_substring):
    combined = f"{stdout}\n{stderr}"
    if returncode == 0 or "UNEXPECTED_SUCCESS" in combined:
        raise RuntimeError(f"DEFECT {name}: expected Fortran stop with {expected_substring!r}, got rc={returncode}, out={combined!r}")
    if expected_substring.lower() not in combined.lower():
        raise RuntimeError(f"DEFECT {name}: expected {expected_substring!r} in Fortran stop output, got:\n{combined}")


def verify_defect_meos_ref_noop(out_default, out_iir):
    def parse(tag, out):
        rows = [ln.strip().split() for ln in out.splitlines() if ln.strip().startswith(tag)]
        if len(rows) != 1 or len(rows[0]) != 3:
            raise RuntimeError(f"Unexpected {tag} output: {out!r}")
        h, s = float(rows[0][1]), float(rows[0][2])
        if not (math.isfinite(h) and math.isfinite(s)):
            raise RuntimeError(f"Non-finite {tag}: {(h, s)!r}")
        return h, s

    h_def, s_def = parse("DEFECT_MEOS_REF_DEFAULT", out_default)
    h_iir, s_iir = parse("DEFECT_MEOS_REF_IIR", out_iir)
    if abs(h_def - h_iir) > 1.0e-12 * max(1.0, abs(h_def)) or abs(s_def - s_iir) > 1.0e-12 * max(1.0, abs(s_def)):
        raise RuntimeError(
            f"Expected Fortran init_multiparameter IIR dead-code/no-op to leave (h,s) unchanged, "
            f"got default={(h_def, s_def)} vs iir={(h_iir, s_iir)}"
        )


def verify_defect_mbwr_stable_density(stdout):
    rows = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_MBWR_STABLE_DENSITY")]
    if len(rows) != 1 or len(rows[0]) != 8:
        raise RuntimeError(f"Unexpected DEFECT_MBWR_STABLE_DENSITY output: {stdout!r}")
    vals = [float(x) for x in rows[0][1:]]
    if not all(math.isfinite(x) for x in vals):
        raise RuntimeError("Non-finite DEFECT_MBWR_STABLE_DENSITY values")
    rho_stab, rho_l, rho_v, g_bug_l, g_bug_v, g_si_l, g_si_v = vals
    if not 0.0 < rho_v < rho_l:
        raise RuntimeError(f"Expected distinct positive liquid and vapor roots, got {(rho_l, rho_v)}")
    # At T=150 K, P=1 MPa for C1, P < Psat (~1.04 MPa), so physical SI Gibbs favors vapor,
    # whereas passing V=1/rho_mol_L into MBWR_Gres (1000x volume bug) corrupts Gres by ~R*T*ln(1000).
    if abs(g_bug_l - g_si_l) < 10.0 or abs(g_bug_v - g_si_v) < 10.0:
        raise RuntimeError(
            f"Expected factor-1000 volume unit shift in MBWR_Gres: bug={(g_bug_l, g_bug_v)}, si={(g_si_l, g_si_v)}"
        )
    if not (g_bug_l < g_bug_v and g_si_v < g_si_l):
        raise RuntimeError(
            f"Expected source Gibbs to favor liquid and SI Gibbs to favor vapor, "
            f"got source={(g_bug_l, g_bug_v)}, SI={(g_si_l, g_si_v)}"
        )
    if abs(rho_stab - rho_l) > 1.0e-10 * max(1.0, rho_l):
        raise RuntimeError(
            f"MBWR_stableDensity ({rho_stab}) did not match the source liquid selection ({rho_l})"
        )


def verify_defect_mbwr_meta_extrem(stdout):
    rows = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_MBWR_META_EXTREM")]
    if len(rows) != 1 or len(rows[0]) != 4:
        raise RuntimeError(f"Unexpected DEFECT_MBWR_META_EXTREM output: {stdout!r}")
    rho_ext, rho_meta, found_ext = float(rows[0][1]), float(rows[0][2]), int(rows[0][3])
    if not (math.isfinite(rho_ext) and math.isfinite(rho_meta)):
        raise RuntimeError("Non-finite DEFECT_MBWR_META_EXTREM values")
    # find_extremum locates the positive vapor spinodal (found_ext=1, rho_ext > 0),
    # yet newton_density(..., meta_extrem=.true.) overwrites rho_inout with rho_new = -1.0 at mbwr.f90:916!
    if found_ext != 1 or rho_ext <= 0.0:
        raise RuntimeError(f"Expected find_extremum to succeed with positive spinodal, got {(rho_ext, found_ext)}")
    if abs(rho_meta - (-1.0)) > 1.0e-12:
        raise RuntimeError(
            f"Expected newton_density(..., meta_extrem=.true.) overwrite bug to return -1.0, got {rho_meta}"
        )


def verify_defect_pt_pseudo_asymmetry(out_ab, out_ba):
    def parse(tag, out):
        rows = [ln.strip().split() for ln in out.splitlines() if ln.strip().startswith(tag)]
        if len(rows) != 1 or len(rows[0]) != 5:
            raise RuntimeError(f"Unexpected {tag} output: {out!r}")
        vals = [float(x) for x in rows[0][1:]]
        if not all(math.isfinite(x) for x in vals):
            raise RuntimeError(f"Non-finite {tag}: {vals!r}")
        return vals

    t_ab, p_ab, z_ab, _ = parse("DEFECT_PT_PSEUDO_AB", out_ab)
    t_ba, p_ba, z_ba, _ = parse("DEFECT_PT_PSEUDO_BA", out_ba)
    # src/cubic.f90:1094-1098 copies component 1's (omegaA, omegaB, zcrit) as a placeholder,
    # breaking component-order permutation invariance for PT pseudo-critical points.
    if abs(t_ab - t_ba) < 0.5 and abs(p_ab - p_ba) < 1.0e4 and abs(z_ab - z_ba) < 1.0e-4:
        raise RuntimeError(
            f"Expected Fortran PT cbCalcPseudo component-1 placeholder asymmetry, "
            f"got AB={(t_ab, p_ab, z_ab)} vs BA={(t_ba, p_ba, z_ba)}"
        )


def verify_defect_mbwr_extremum_liquid_sign(stdout):
    rows = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_MBWR_EXTREMUM_LIQ")]
    if len(rows) != 1 or len(rows[0]) != 5:
        raise RuntimeError(f"Unexpected DEFECT_MBWR_EXTREMUM_LIQ output: {stdout!r}")
    rho_out, p_out, dp_drho = float(rows[0][1]), float(rows[0][2]), float(rows[0][3])
    found_ext = int(rows[0][4])
    if not (math.isfinite(rho_out) and math.isfinite(p_out) and math.isfinite(dp_drho)):
        raise RuntimeError("Non-finite DEFECT_MBWR_EXTREMUM_LIQ values")
    # src/mbwr.f90:1443 has inverted convexity sign `>` for LIQPH, causing find_extremum to
    # halve drho until exit right at rho_init=18.0 with found_ext=1 despite dp/drho >> 0.
    if found_ext != 1 or abs(rho_out - 18.0) > 1.0e-3 or dp_drho < 1.0e4:
        raise RuntimeError(
            f"Expected Fortran find_extremum(..., LIQPH) sign bug to stall at rho_init=18.0 "
            f"with large dp/drho, got rho={rho_out}, p={p_out}, dp/drho={dp_drho}, found={found_ext}"
        )


def verify_upstream_defects(exe, env):
    def run_defect(variant, expect_fail=False):
        proc = subprocess.run(
            [exe],
            input=f"DEFECT\n{variant}\n",
            text=True,
            env=env,
            capture_output=True,
            timeout=30,
        )
        if not expect_fail and proc.returncode != 0:
            raise RuntimeError(f"DEFECT {variant} failed ({proc.returncode}): {proc.stdout} {proc.stderr}")
        return proc

    p_lj = run_defect("lj_uv_unknown_eos", expect_fail=True)
    verify_defect_stop("lj_uv_unknown_eos", p_lj.returncode, p_lj.stdout, p_lj.stderr, "unknown eos")

    p_def = run_defect("meos_ref_state_default")
    p_iir = run_defect("meos_ref_state_iir")
    verify_defect_meos_ref_noop(p_def.stdout, p_iir.stdout)

    p_stab = run_defect("mbwr_stable_density_unit_bug")
    verify_defect_mbwr_stable_density(p_stab.stdout)

    p_meta = run_defect("mbwr_meta_extrem_overwrite")
    verify_defect_mbwr_meta_extrem(p_meta.stdout)

    p_mix = run_defect("tv_fres_meos_mix_stops", expect_fail=True)
    verify_defect_stop("tv_fres_meos_mix_stops", p_mix.returncode, p_mix.stdout, p_mix.stderr, "meosNist_mix")

    p_vvv = run_defect("tv_fres_vvv_noncubic_stops", expect_fail=True)
    verify_defect_stop("tv_fres_vvv_noncubic_stops", p_vvv.returncode, p_vvv.stdout, p_vvv.stderr, "F_VVV")

    p_pt_ab = run_defect("pt_pseudo_c1_co2")
    p_pt_ba = run_defect("pt_pseudo_co2_c1")
    verify_defect_pt_pseudo_asymmetry(p_pt_ab.stdout, p_pt_ba.stdout)

    p_ext_liq = run_defect("mbwr_find_extremum_liquid_sign")
    verify_defect_mbwr_extremum_liquid_sign(p_ext_liq.stdout)


def self_test():
    def must_reject(fn, *args):
        try:
            fn(*args)
        except RuntimeError:
            return
        raise RuntimeError(f"Expected {fn.__name__}{args!r} to raise RuntimeError")

    verify_defect_stop("lj_uv", 1, "unknown eos", "", "unknown eos")
    must_reject(verify_defect_stop, "lj_uv", 0, "UNEXPECTED_SUCCESS", "", "unknown eos")
    must_reject(verify_defect_stop, "lj_uv", 1, "wrong error message", "", "unknown eos")

    verify_defect_meos_ref_noop("DEFECT_MEOS_REF_DEFAULT 100.0 20.0\n", "DEFECT_MEOS_REF_IIR 100.0 20.0\n")
    must_reject(verify_defect_meos_ref_noop, "DEFECT_MEOS_REF_DEFAULT 100.0 20.0\n", "DEFECT_MEOS_REF_IIR 200.0 20.0\n")
    must_reject(verify_defect_meos_ref_noop, "DEFECT_MEOS_REF_DEFAULT nan 20.0\n", "DEFECT_MEOS_REF_IIR nan 20.0\n")

    verify_defect_mbwr_stable_density("DEFECT_MBWR_STABLE_DENSITY 22.0 22.0 0.9 -500.0 -100.0 -10.0 -20.0\n")
    must_reject(verify_defect_mbwr_stable_density, "DEFECT_MBWR_STABLE_DENSITY 0.9 22.0 0.9 -500.0 -100.0 -10.0 -20.0\n")
    must_reject(verify_defect_mbwr_stable_density, "DEFECT_MBWR_STABLE_DENSITY 22.0 22.0 0.9 -10.0 -20.0 -10.0 -20.0\n")
    must_reject(verify_defect_mbwr_stable_density, "DEFECT_MBWR_STABLE_DENSITY nan 22.0 0.9 -500.0 -100.0 -10.0 -20.0\n")
    must_reject(verify_defect_mbwr_stable_density, "DEFECT_MBWR_STABLE_DENSITY 22.0 22.0 22.0 -501.0 -500.0 -10.0 -10.0\n")
    must_reject(verify_defect_mbwr_stable_density, "DEFECT_MBWR_STABLE_DENSITY 22.0 22.0 0.9 -500.0 -100.0 -20.0 -10.0\n")

    verify_defect_mbwr_meta_extrem("DEFECT_MBWR_META_EXTREM 2.8 -1.0 1\n")
    must_reject(verify_defect_mbwr_meta_extrem, "DEFECT_MBWR_META_EXTREM 2.8 2.8 1\n")
    must_reject(verify_defect_mbwr_meta_extrem, "DEFECT_MBWR_META_EXTREM -1.0 -1.0 0\n")

    verify_defect_pt_pseudo_asymmetry(
        "DEFECT_PT_PSEUDO_AB 240.0 5.5e6 0.29 1.0e-4\n",
        "DEFECT_PT_PSEUDO_BA 235.0 5.4e6 0.27 1.0e-4\n",
    )
    must_reject(
        verify_defect_pt_pseudo_asymmetry,
        "DEFECT_PT_PSEUDO_AB 240.0 5.5e6 0.29 1.0e-4\n",
        "DEFECT_PT_PSEUDO_BA 240.0 5.5e6 0.29 1.0e-4\n",
    )

    verify_defect_mbwr_extremum_liquid_sign("DEFECT_MBWR_EXTREMUM_LIQ 18.0 5.0e6 2.0e6 1\n")
    must_reject(verify_defect_mbwr_extremum_liquid_sign, "DEFECT_MBWR_EXTREMUM_LIQ 13.5 3.7e6 1.0e-5 1\n")
    must_reject(verify_defect_mbwr_extremum_liquid_sign, "DEFECT_MBWR_EXTREMUM_LIQ 18.0 5.0e6 2.0e6 0\n")

    all_cases = list(cases())
    validate_case_definitions(all_cases)
    must_reject(validate_case_definitions, [all_cases[0], all_cases[0]])
    must_reject(validate_case_definitions, [("bad", "UNKNOWN", 1, "")])
    must_reject(extract_live_case_row, "c1", "MBWR_COMPLETION", 3, "MBWR_COMPLETION 1.0 2.0\n")
    must_reject(extract_live_case_row, "c1", "MBWR_COMPLETION", 3, "MBWR_COMPLETION 1.0 NaN 3.0\n")
    tag, vals = extract_live_case_row("c1", "MBWR_COMPLETION", 3, "MBWR_COMPLETION 1.0 2.0 3.0\n")
    if tag != "MBWR_COMPLETION" or vals != ["1.0", "2.0", "3.0"]:
        raise RuntimeError(f"Unexpected live parse: {(tag, vals)!r}")
    print(f"Self-test passed ({len(all_cases)} pinned case definitions and 8 defect validators)")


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

    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / ("residual_eos_completion_probe.exe" if os.name == "nt" else "residual_eos_completion_probe")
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

        if args.write_fixture:
            FIXTURE.write_bytes(live.read_bytes())
            metadata = {
                "cases": len(all_cases),
                "fixture_sha256": sha(FIXTURE),
                "probe_sha256": sha(PROBE),
                "build": json.loads((ref / "metadata.json").read_text(encoding="utf-8")),
            }
            FIXTURE.with_suffix(".metadata.json").write_text(
                json.dumps(metadata, indent=2) + "\n", encoding="utf-8", newline="\n"
            )

        env["RESIDUAL_EOS_COMPLETION_FIXTURE"] = str(live)
        subprocess.run(
            ["cargo", "test", "--test", "residual_eos_completion", "exact_source_residual_eos_completion"],
            cwd=ROOT,
            env=env,
            check=True,
        )
    print(f"{len(all_cases)} live residual_eos_completion parity cases passed")


if __name__ == "__main__":
    main()
