#!/usr/bin/env python3
"""29 real mathematical, astrophysical, and manifest tamper tests for PC-004037.

Every test copies or mutates a real invariant and confirms the corresponding
checker strictly REJECTS the tampered input.
"""
import argparse
import copy
import json
import math
import shutil
import sys
import tempfile
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import build_manifest  # noqa: E402
import audit_legacy  # noqa: E402

DCBH_JSON = ROOT / "data" / "dcbh_results.json"
SYM_JSON = ROOT / "data" / "symbolic_proofs.json"
ARB_JSON = ROOT / "data" / "arb_cert_results.json"
PRI_JSON = ROOT / "data" / "primary_source_audit.json"
LEG_JSON = ROOT / "data" / "legacy_archive_summary.json"


def must_reject(fn, label):
    try:
        fn()
    except AssertionError:
        return True
    raise RuntimeError(f"TAMPER TEST FAILED TO REJECT: {label}")


def run_tamper_suite():
    dcbh = json.loads(DCBH_JSON.read_text(encoding="utf-8"))
    sym = json.loads(SYM_JSON.read_text(encoding="utf-8"))
    arb_r = json.loads(ARB_JSON.read_text(encoding="utf-8"))
    pri = json.loads(PRI_JSON.read_text(encoding="utf-8"))
    leg = json.loads(LEG_JSON.read_text(encoding="utf-8"))

    def check_dcbh(d):
        assert abs(d["cosmology"]["sigma_8_check"] - d["cosmology"]["sigma_8_target"]) < 1e-10
        assert d["cosmology"]["Omega_m"] > 0.25 and d["cosmology"]["Omega_m"] < 0.40
        assert abs(d["cosmology"]["hmf_mass_fraction_1em6_1e16_ST"] - 1.0) < 0.30
        assert d["one_zone_convergence"]["T_1e4_rel_diff"] < 2e-2
        assert d["one_zone_convergence"]["Jcrit_rel_diff"] < 0.12
        # Multi-level refinement study bounds and hot/cold audit invariants
        for rs in d["j_crit_refinement_study"]:
            assert rs["band_lo"] <= rs["J_dln0005"] <= rs["band_hi"]
            assert rs["U_GCI"] >= 0.0
            assert rs["env_lo"] <= rs["env_hi"]
        assert len(d["hot_cold_refinement_audit"]) >= 4
        hc_map = {h["label"]: h for h in d["hot_cold_refinement_audit"]}
        assert hc_map["subcritical_J1"]["stable_3500K"] is True
        assert hc_map["supercritical_J3e4"]["stable_3500K"] is True
        # Common time history enforced on every candidate snapshot row
        for s in d["n_dcbh_candidate_snapshots"]:
            for row in s["curve"]:
                assert row["t_common_Myr"] > 0.0
                assert row["n_cand_snapshot_cMpc3"] >= 0.0
        # WHB17 model-comparison band ordered and explicitly labeled
        wmc = d["whb17_model_comparison"]
        assert wmc["ratio_band_lo"] <= wmc["ratio_dln0005"] <= wmc["ratio_band_hi"]
        assert "not an isolated test" in wmc["interpretation"].lower()
        # Revision-2 exact linear xi_mm(r,0), D08 Fig.1 benchmark, and clustering comparison invariants
        xis = d["xi_mm_lin_z0_samples"]
        for i in range(len(xis) - 1):
            assert xis[i]["xi_mm_lin_z0_direct"] > xis[i + 1]["xi_mm_lin_z0_direct"]
        for row in xis:
            assert abs(row["xi_mm_lin_z0_tab"] - row["xi_mm_lin_z0_direct"]) / max(1e-12, abs(row["xi_mm_lin_z0_direct"])) < 1e-2
        d08 = d["d08_fig1_xi_benchmark"]
        assert d08[-1]["in_iliev_nonoverlap_domain"] is True
        assert abs(d08[-1]["ratio_NL_over_MW"] - 1.0) < 0.15
        for row in d["clustering_model_comparison"]:
            assert row["linear_xi_exact_cMpc3"] >= row["unclustered_xi0_cMpc3"]
            assert row["ratio_old_sigD_over_lin"] > 1.0
            assert 0.0 <= row["iliev03_overlap_frac_M4"] <= 1.0
        # Monotonic redshift ordering of cosmic age and growth factor
        grid = d["hmf_redshift_grid"]
        for i in range(len(grid) - 1):
            assert grid[i]["t_Myr"] > grid[i + 1]["t_Myr"]
            assert grid[i]["D_z"] > grid[i + 1]["D_z"]
            assert grid[i]["M_min_1e4K_Msun"] > grid[i + 1]["M_min_1e4K_Msun"]
        # Critical curve decreases monotonically as k_H- increases
        cc = d["critical_curve_kLW_kHm"]
        for i in range(len(cc) - 1):
            assert cc[i]["k_LW_crit_numerical"] >= cc[i + 1]["k_LW_crit_numerical"]
        # WHB11 (less self-shielding => stronger dissociation) gives strictly lower J_crit than DB96,
        # and strictly higher J_crit than optically thin (NONE).
        mat = {(r["spectrum"], r["shielding"]): r["J_crit_3500K_cf025"] for r in d["j_crit_matrix"]}
        assert mat[("BB_1e5", "NONE")] < mat[("BB_1e5", "WHB11")] < mat[("BB_1e5", "DB96")]
        # Soft spectrum BB_1e4 requires lower J_crit than hard BB_1e5
        assert mat[("BB_1e4", "WHB11")] < mat[("BB_1e5", "WHB11")]
        # Dynamical heating never increases J_crit
        dh = d["dynamical_heating_ablation"]
        for i in range(len(dh) - 1):
            assert dh[i]["J_crit_BB1e5"] >= dh[i + 1]["J_crit_BB1e5"]
        # No-wind n_cand_snapshot >= with-wind n_cand_snapshot at every z (same computed J_crit)
        sc = {s["scenario"]: s["curve"] for s in d["n_dcbh_candidate_snapshots"]}
        for rw, rn in zip(sc["ref_DFM14_J300_fidwind"], sc["ref_DFM14_J300_nowind"]):
            assert rn["n_cand_snapshot_cMpc3"] >= rw["n_cand_snapshot_cMpc3"]
        for rw, rn in zip(sc["computed_BB1e4_WHB11_fidwind"], sc["computed_BB1e4_WHB11_nowind"]):
            assert rn["n_cand_snapshot_cMpc3"] >= rw["n_cand_snapshot_cMpc3"]
        # Seed mass histogram normalization, non-negativity, quantile ordering, and GR cap bound
        for sm in d["seed_mass_conditional_illustrations"]:
            h = sm["bins_0p2dex_1e3_1e7"]
            assert len(h) == 20 and all(v >= 0.0 for v in h)
            if sm["has_nonzero_weight"]:
                assert abs(sum(h) - 1.0) < 1e-6
                assert sm["p16_log10M"] <= sm["median_log10M"] <= sm["p84_log10M"]
                if sm["gr_cap"]:
                    assert sm["frac_above_1e6"] < 1e-12
        # Baryon streaming never lowers minimum halo mass
        for row in d["baryon_streaming_vbc"]:
            assert row["M_min_H2_ratio"] >= 1.0 and row["M_min_ACH_ratio"] >= 1.0
        # Track thermodynamic consistency: subcritical cools below 3500 K, supercritical stays hot
        tr = {t["label"]: t for t in d["collapse_tracks"]}
        assert tr["subcritical_J1"]["atomic_cooling_hot"] is False
        assert tr["supercritical_J3e4"]["atomic_cooling_hot"] is True

    # Confirm untampered passes!
    check_dcbh(dcbh)

    tests = []

    def t(name, fn):
        must_reject(fn, name)
        tests.append(name)

    # 1-14: Real astrophysics/math mutations on dcbh_results.json
    def mut(k_fn):
        d = copy.deepcopy(dcbh)
        k_fn(d)
        check_dcbh(d)

    t("T01_sigma8_mismatch", lambda: mut(lambda d: d["cosmology"].update(sigma_8_check=0.8150)))
    t("T02_omega_m_out_of_range", lambda: mut(lambda d: d["cosmology"].update(Omega_m=0.95)))
    t("T03_hmf_mass_conservation_broken", lambda: mut(lambda d: d["cosmology"].update(hmf_mass_fraction_1em6_1e16_ST=1.35)))
    t("T04_step_halving_nonconverged", lambda: mut(lambda d: d["one_zone_convergence"].update(T_1e4_rel_diff=0.05)))
    t("T05_cosmic_time_nonmonotonic", lambda: mut(lambda d: d["hmf_redshift_grid"][1].update(t_Myr=1.0e5)))
    t("T06_growth_factor_inverted", lambda: mut(lambda d: d["hmf_redshift_grid"][1].update(D_z=0.99)))
    t("T07_Mmin_inverted", lambda: mut(lambda d: d["hmf_redshift_grid"][1].update(M_min_1e4K_Msun=1.0e12)))
    t("T08_critical_curve_nonmonotone", lambda: mut(lambda d: d["critical_curve_kLW_kHm"][2].update(k_LW_crit_numerical=1.0e-6)))
    t("T09_WHB11_above_DB96_Jcrit", lambda: mut(lambda d: [r.update(J_crit_3500K_cf025=1.0e6) for r in d["j_crit_matrix"] if r["spectrum"] == "BB_1e5" and r["shielding"] == "WHB11"]))
    t("T10_soft_exceeds_hard_Jcrit", lambda: mut(lambda d: [r.update(J_crit_3500K_cf025=1.0e6) for r in d["j_crit_matrix"] if r["spectrum"] == "BB_1e4" and r["shielding"] == "WHB11"]))
    t("T11_dyn_heating_increases_Jcrit", lambda: mut(lambda d: d["dynamical_heating_ablation"][-1].update(J_crit_BB1e5=1.0e6)))
    t("T12_winds_enhance_n_cand", lambda: mut(lambda d: d["n_dcbh_candidate_snapshots"][6]["curve"][1].update(n_cand_snapshot_cMpc3=0.0)))
    t("T13_seed_hist_unnormalized", lambda: mut(lambda d: d["seed_mass_conditional_illustrations"][6]["bins_0p2dex_1e3_1e7"].__setitem__(5, 0.99)))
    t("T14_GR_cap_violated_above_1e6", lambda: mut(lambda d: d["seed_mass_conditional_illustrations"][6].update(frac_above_1e6=0.05)))
    t("T15_baryon_streaming_lowers_Mmin", lambda: mut(lambda d: d["baryon_streaming_vbc"][1].update(M_min_H2_ratio=0.5)))
    t("T16_subcritical_track_hot", lambda: mut(lambda d: d["collapse_tracks"][0].update(atomic_cooling_hot=True)))
    t("T16b_refinement_band_excludes_fine", lambda: mut(lambda d: d["j_crit_refinement_study"][2].update(band_lo=1.0e6)))
    t("T16c_negative_GCI_uncertainty", lambda: mut(lambda d: d["j_crit_refinement_study"][2].update(U_GCI=-10.0)))
    t("T16d_nonpositive_common_time", lambda: mut(lambda d: d["n_dcbh_candidate_snapshots"][0]["curve"][0].update(t_common_Myr=-1.0)))
    t("T16e_whb17_comparison_band_broken", lambda: mut(lambda d: d["whb17_model_comparison"].update(ratio_band_lo=999.0)))
    t("T16f_xi_mm_nonmonotonic", lambda: mut(lambda d: d["xi_mm_lin_z0_samples"][-1].update(xi_mm_lin_z0_direct=1000.0)))
    t("T16g_d08_NL_large_r_mismatch", lambda: mut(lambda d: d["d08_fig1_xi_benchmark"][-1].update(ratio_NL_over_MW=5.0)))
    t("T16h_clustering_below_unclustered", lambda: mut(lambda d: d["clustering_model_comparison"][0].update(linear_xi_exact_cMpc3=0.0)))

    # 17-19: Symbolic, Arb & Primary-source tamper checks
    def chk_sym(s):
        assert s["all_zero_residual"] is True and s["n_zero_residual"] == s["n_checks"]
    chk_sym(sym)
    t("T17_symbolic_nonzero_residual", lambda: chk_sym({**sym, "all_zero_residual": False}))

    def chk_arb(a):
        assert float(a["fundamental"]["heath_ode_res_80dps"]) < 1e-50
    chk_arb(arb_r)
    t("T18_arb_ode_residual_degraded", lambda: chk_arb({**arb_r, "fundamental": {**arb_r["fundamental"], "heath_ode_res_80dps": "1.0e-10"}}))

    def chk_pri(p):
        assert set(["CALC-08", "CALC-11", "CALC-12"]).issubset(set(p["discrepancy_ids"]))
    chk_pri(pri)
    t("T19_primary_discrepancy_hidden", lambda: chk_pri({**pri, "discrepancy_ids": []}))

    # 20: Legacy audit analytic check
    def chk_leg(l):
        for cs in l["cases"]:
            _, fan, _ = audit_legacy.analytic_tvir_fraction(cs["redshift"], 8000.0)
            assert abs(cs["observed_cond_frac_div_pf"] - fan) < 0.01
    chk_leg(leg)
    t("T20_legacy_analytic_mismatch", lambda: chk_leg({**leg, "cases": [{**leg["cases"][0], "observed_cond_frac_div_pf": 0.1}]}))

    # 21-22: Real manifest SHA-256 tamper & extra-file injection tests in temp dir
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        shutil.copytree(ROOT / "src", tmp / "src")
        shutil.copytree(ROOT / "data", tmp / "data")
        m = build_manifest.build_manifest(tmp)
        mp = tmp / "manifest.json"
        mp.write_text(json.dumps(m, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        assert build_manifest.verify_manifest(tmp, mp) == m["n_files"]

        # T21: single-byte content flip
        tgt = tmp / "data" / "dcbh_results.json"
        orig = tgt.read_bytes()
        tgt.write_bytes(orig[:-2] + b" \n")
        t("T21_manifest_content_tamper", lambda: build_manifest.verify_manifest(tmp, mp))
        tgt.write_bytes(orig)

        # T22: rogue unmanifested file injected
        (tmp / "data" / "rogue.json").write_text("{}\n", encoding="utf-8")
        t("T22_manifest_extra_file", lambda: build_manifest.verify_manifest(tmp, mp))

    print(f"TAMPER_TESTS_REJECTED={len(tests)}/{len(tests)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    ap.parse_args()
    run_tamper_suite()


if __name__ == "__main__":
    main()
