#!/usr/bin/env python3
"""Read-only forensic audit of the legacy synthetic PC-4037 exploratory archive.

Does NOT redistribute any legacy source or raw rows. Only writes compact
summary statistics to data/legacy_archive_summary.json.
"""
import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "legacy_archive_summary.json"
DEFAULT_JOBS_DIR = Path(
    os.environ.get("PC4037_JOBS_DIR", "/pscratch/sd/x/xhuang6/physics-commons/jobs/PC-4037")
)


def analytic_tvir_fraction(z, tvir_cut=8000.0):
    """Exact analytic fraction of uniform log10(M) in [7, 9] with legacy T_vir > tvir_cut."""
    log_m_min = 6.0 + 1.5 * math.log10((tvir_cut / 1800.0) * (20.0 / (1.0 + z)))
    frac_total = max(0.0, min(1.0, (9.0 - log_m_min) / 2.0))
    per_bin = []
    for j in range(20):
        lo = 7.0 + 0.1 * j
        hi = lo + 0.1
        if hi <= log_m_min:
            per_bin.append(0.0)
        elif lo >= log_m_min:
            per_bin.append(1.0)
        else:
            per_bin.append((hi - log_m_min) / 0.1)
    return log_m_min, frac_total, per_bin


def replay_legacy_one_zone(tvir, lw):
    """Exact Python mirror of legacy solve.cpp cooling() one-zone loop (lines 64-76)."""
    T = float(tvir)
    d = 0.5
    xe = 0.0002
    f = 1e-6
    min_T = T
    d_at_min_T = d
    triggered_molecular = False
    for _ in range(240):
        dt = 5e13 / math.sqrt(d)
        col = f * 3e18 * math.sqrt(d * T)
        shield = (1.0 + col / 1e14) ** -0.75
        xe = max(1e-8, min(0.1, xe / (1.0 + dt * 4e-13 * d * xe)))
        f = min(
            0.1,
            (f + dt * 1e-15 * d * xe * math.sqrt(T / 1e3))
            / (1.0 + dt * (1.4e-12 * lw * shield + 1e-10 * d * math.exp(-52000.0 / T))),
        )
        cooling = (
            5e-26 * f * ((T / 1e3) ** 2.5) / (1.0 + d / 1e4)
            + 1e-19 * xe * math.exp(-118000.0 / T)
        )
        l_rate = d * cooling / (2.07e-16 * T)
        grow = 0.060 * tvir / (tvir + 350.0)
        T = max(50.0, min(2e5, T * math.exp(0.25 * grow) / (1.0 + dt * l_rate)))
        d *= math.exp(grow)
        if T < min_T:
            min_T = T
            d_at_min_T = d
        if T < 3500.0 and d > 100.0:
            triggered_molecular = True
    return {
        "T_vir": tvir,
        "LW": lw,
        "T_end": round(T, 3),
        "min_T": round(min_T, 3),
        "d_at_min_T": round(d_at_min_T, 3),
        "d_end": round(d, 2),
        "f_H2_end": float(f"{f:.6e}"),
        "x_e_end": float(f"{xe:.6e}"),
        "triggered_molecular": triggered_molecular,
    }


def build_summary(jobs_dir: Path):
    assert jobs_dir.is_dir(), f"Missing jobs dir: {jobs_dir}"
    solve_cpp = jobs_dir / "solve.cpp"
    readme = jobs_dir / "README.md"
    assert solve_cpp.is_file() and readme.is_file()

    cpp_text = solve_cpp.read_text(encoding="utf-8")
    readme_text = readme.read_text(encoding="utf-8")
    cpp_sha = hashlib.sha256(cpp_text.encode("utf-8")).hexdigest()

    # Structural presence audit of physical ingredients in legacy solve.cpp cooling()
    cooling_start = cpp_text.index("void cooling(")
    cooling_end = cpp_text.index("void front(")
    cool_fn = cpp_text[cooling_start:cooling_end]

    code_audit = {
        "shared_stub_with_pc3805": "case 4037:case 3805:cooling" in cpp_text,
        "has_halo_mass_function": any(
            tok in cool_fn.lower() for tok in ("sheth", "tormen", "press", "tinker", "dndm", "sigma")
        ),
        "has_hminus_photodetachment": "h-" in cool_fn.lower() or "hminus" in cool_fn.lower() or "0.754" in cool_fn,
        "has_three_body_h2": "1e-32" in cool_fn or "5.5e-29" in cool_fn or "d*d*d" in cool_fn or "three" in cool_fn.lower(),
        "has_h_collisional_ionization": "157809" in cool_fn or ("1e-11" in cool_fn and "exp(-" in cool_fn),
        "has_whb11_shielding": "1.1" in cool_fn or "0.965" in cool_fn or "0.035" in cool_fn,
        "has_dynamical_freefall_timestep": "3.14" in cool_fn or "6.674" in cool_fn or "tff" in cool_fn.lower(),
        "has_gr_or_kh_seed_mass": "edd" in cool_fn.lower() or "mdot" in cool_fn.lower() or "gr" in cool_fn.lower(),
        "hardcoded_stream_zero_for_dc": "stream=dc?0:" in cool_fn,
        "hardcoded_pristine_coin_flip": "r.U()<(r.b?.2:.02)" in cool_fn,
        "explicit_synthetic_disclaimer_in_readme": "synthetic" in readme_text.lower(),
    }

    cases_summary = []
    total_replicates = 0
    total_halos = 0
    total_eligible = 0
    max_analytic_abs_diff = 0.0
    max_hist_mean_diff_from_thermostat = 0.0
    expected_log10_m_thermostat = 5.0 + 1.5 * math.log10(9500.0 / 8000.0)
    expected_sigma_log10 = 0.5 / math.log(10.0)

    for t in range(4):
        p = jobs_dir / f"results_{t}.json"
        assert p.is_file(), f"Missing {p}"
        data = json.loads(p.read_text(encoding="utf-8"))
        assert data["problem"] == "PC-4037" and data["task"] == t and data["failed"] == 0
        by_case = {}
        for row in data["cases"]:
            by_case.setdefault(row["case"], []).append(row)
        for c, rows in sorted(by_case.items()):
            a, b = c % 4, c // 4
            z = 9 + 3 * a
            pf = 0.2 if b else 0.02
            n_rep = len(rows)
            n_tot = int(round(sum(sum(r["total"]) for r in rows)))
            n_el = int(round(sum(sum(r["eligible"]) for r in rows)))
            hist = [int(round(sum(r["seedMassBins"][k] for r in rows))) for k in range(20)]
            assert sum(hist) == n_el, f"Histogram mismatch on case {c}"
            assert n_tot == n_rep * 8192

            log_m_min, f_analytic, _ = analytic_tvir_fraction(z, 8000.0)
            f_obs = n_el / n_tot
            f_cond_obs = f_obs / pf
            diff_cond = f_cond_obs - f_analytic
            se_cond = math.sqrt(max(1e-12, f_obs * (1.0 - f_obs) / n_tot)) / pf
            z_score = diff_cond / se_cond
            max_analytic_abs_diff = max(max_analytic_abs_diff, abs(diff_cond))

            # Binned mean & std of log10(M_seed / M_sun)
            centers = [3.1 + 0.2 * k for k in range(20)]
            mean_logm = sum(centers[k] * hist[k] for k in range(20)) / n_el
            var_logm = sum(((centers[k] - mean_logm) ** 2) * hist[k] for k in range(20)) / n_el
            std_logm = math.sqrt(var_logm)
            max_hist_mean_diff_from_thermostat = max(
                max_hist_mean_diff_from_thermostat, abs(mean_logm - expected_log10_m_thermostat)
            )
            # Check endpoint bins are zero (no clipping observed)
            assert hist[0] == 0 and hist[19] == 0

            # Per-bin monotonicity / flat plateau check for T_vir >> 8000 K
            plateau_bins = [k for k in range(20) if (7.0 + 0.1 * k) > log_m_min]
            plateau_tot = int(round(sum(sum(r["total"][k] for k in plateau_bins) for r in rows)))
            plateau_el = int(round(sum(sum(r["eligible"][k] for k in plateau_bins) for r in rows)))
            plateau_frac = plateau_el / plateau_tot
            plateau_cond = plateau_frac / pf

            total_replicates += n_rep
            total_halos += n_tot
            total_eligible += n_el
            cases_summary.append({
                "case": c,
                "a": a,
                "b": b,
                "redshift": z,
                "pristine_fraction": pf,
                "n_replicates": n_rep,
                "n_halos": n_tot,
                "n_eligible": n_el,
                "observed_eligible_frac": round(f_obs, 8),
                "observed_cond_frac_div_pf": round(f_cond_obs, 6),
                "analytic_no_h2_cut_frac": round(f_analytic, 6),
                "cond_diff_obs_minus_analytic": round(diff_cond, 6),
                "z_score_vs_dead_chemistry": round(z_score, 3),
                "log10_m_min_8000K": round(log_m_min, 6),
                "plateau_cond_frac_div_pf": round(plateau_cond, 6),
                "seed_log10_mean": round(mean_logm, 5),
                "seed_log10_std": round(std_logm, 5),
                "seed_peak_bin_index": int(hist.index(max(hist))),
                "seed_peak_bin_range_log10": [
                    round(3.0 + 0.2 * hist.index(max(hist)), 1),
                    round(3.2 + 0.2 * hist.index(max(hist)), 1),
                ],
                "seed_hist_20bins": hist,
            })

    # Verify LW insensitivity directly via exact mirror of solve.cpp loop
    lw_sweep = [
        replay_legacy_one_zone(tv, lw)
        for tv in (8001.0, 10000.0, 20000.0)
        for lw in (0.0, 1.0, 10.0, 100.0, 1000.0, 10000.0)
    ]
    any_molecular = any(row["triggered_molecular"] for row in lw_sweep)
    assert not any_molecular, "Expected legacy loop to never trigger molecular stage"
    t_end_spread_at_1e4 = max(
        r["T_end"] for r in lw_sweep if r["T_vir"] == 10000.0
    ) - min(r["T_end"] for r in lw_sweep if r["T_vir"] == 10000.0)

    # Check if every single case agrees within 3 sigma with the dead-chemistry prediction
    max_abs_z = max(abs(cs["z_score_vs_dead_chemistry"]) for cs in cases_summary)
    assert max_abs_z < 3.0, f"Unexpected deviation from dead-chemistry formula: max|z|={max_abs_z}"

    summary = {
        "schema": "pc-4037-legacy-audit/1",
        "solve_cpp_sha256": cpp_sha,
        "solve_cpp_bytes": len(cpp_text.encode("utf-8")),
        "total_replicates": total_replicates,
        "total_halos_simulated": total_halos,
        "total_eligible_halos": total_eligible,
        "code_audit": code_audit,
        "dead_chemistry_proof": {
            "all_cases_within_3sigma_of_tvir_only_formula": max_abs_z < 3.0,
            "max_abs_z_score": round(max_abs_z, 3),
            "max_abs_cond_frac_diff": round(max_analytic_abs_diff, 6),
            "deterministic_sweep_any_molecular": any_molecular,
            "deterministic_sweep_lw_0_to_1e4_Tend_spread_K_at_Tvir1e4": round(t_end_spread_at_1e4, 4),
            "expected_thermostat_log10_Mseed": round(expected_log10_m_thermostat, 5),
            "expected_lognormal_sigma_dex": round(expected_sigma_log10, 5),
            "max_hist_mean_diff_from_thermostat_dex": round(max_hist_mean_diff_from_thermostat, 5),
            "root_causes": [
                "Hardcoded collisional dissociation rate 1e-10*n*exp(-52000/T) destroys H2 even at LW=0 before gas cools below 3500 K (no low-density suppression).",
                "Missing H collisional ionization forces x_e to decay monotonically from 2e-4 to ~2e-6, starving H- catalytic formation and pinning T near the Ly-alpha thermostat (~9500 K).",
                "Fixed-per-step density increment grow=0.060*Tv/(Tv+350) drives d from 0.5 to ~5e5-7e5 independent of free-fall time t_ff ~ (G*rho)^(-1/2).",
                "Seed mass 1e5*(T_end/8000)^1.5*exp(0.5*G) locks every halo across all z and pf into log10(M/Msun) ~ 5.11 +/- 0.22 dex (peak bin [5.0, 5.2]).",
                "Uniform log10(M) sampling with no cosmology, HMF, H- photodetachment, WHB11 shielding, 3-body H2, formation heating, dynamical heating, metallicity, or streaming velocity.",
            ],
        },
        "cases": cases_summary,
        "lw_sweep_replay": lw_sweep,
        "redistributed_raw_rows": 0,
    }
    return summary


def verify_summary():
    assert OUT_PATH.is_file(), f"Missing {OUT_PATH}"
    s = json.loads(OUT_PATH.read_text(encoding="utf-8"))
    assert s["schema"] == "pc-4037-legacy-audit/1"
    assert s["redistributed_raw_rows"] == 0
    assert s["total_replicates"] == 4096
    assert s["total_halos_simulated"] == 33554432
    assert len(s["cases"]) == 8
    dcp = s["dead_chemistry_proof"]
    assert dcp["all_cases_within_3sigma_of_tvir_only_formula"] is True
    assert dcp["deterministic_sweep_any_molecular"] is False
    assert dcp["max_abs_z_score"] < 3.0
    assert s["code_audit"]["shared_stub_with_pc3805"] is True
    assert s["code_audit"]["has_halo_mass_function"] is False
    assert s["code_audit"]["has_hminus_photodetachment"] is False
    assert s["code_audit"]["has_three_body_h2"] is False
    assert s["code_audit"]["has_h_collisional_ionization"] is False
    assert s["code_audit"]["has_whb11_shielding"] is False
    # Re-verify deterministic replay directly (zero dependency on legacy archive)
    for row in s["lw_sweep_replay"]:
        re = replay_legacy_one_zone(row["T_vir"], row["LW"])
        assert re["T_end"] == row["T_end"] and re["triggered_molecular"] is False
    # Re-verify analytic prediction against stored case summary
    for cs in s["cases"]:
        _, f_an, _ = analytic_tvir_fraction(cs["redshift"], 8000.0)
        assert abs(cs["analytic_no_h2_cut_frac"] - round(f_an, 6)) < 1e-6
        assert abs(cs["observed_cond_frac_div_pf"] - f_an) < 0.01
    print(
        f"LEGACY_AUDIT_OK reps={s['total_replicates']} halos={s['total_halos_simulated']} "
        f"eligible={s['total_eligible_halos']} max_z={dcp['max_abs_z_score']} "
        f"lw_sweep_mol=False T_spread={dcp['deterministic_sweep_lw_0_to_1e4_Tend_spread_K_at_Tvir1e4']}K "
        f"mean_logM_diff={dcp['max_hist_mean_diff_from_thermostat_dex']}dex"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build-summary", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if args.build_summary:
        s = build_summary(DEFAULT_JOBS_DIR)
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        OUT_PATH.write_text(json.dumps(s, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"LEGACY_SUMMARY_WRITTEN {OUT_PATH} bytes={OUT_PATH.stat().st_size}")
    if args.verify or not args.build_summary:
        verify_summary()


if __name__ == "__main__":
    main()
