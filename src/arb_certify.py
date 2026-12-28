#!/usr/bin/env python3
"""80-dps mpmath and 50-digit python-flint Arb certification for PC-004037,
plus cross-checks against the ISO C++17 solver output data/dcbh_results.json.
"""
import argparse
import json
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

import mpmath as mp
from flint import arb, ctx

ROOT = Path(__file__).resolve().parent.parent
DCBH_JSON = ROOT / "data" / "dcbh_results.json"
OUT_PATH = ROOT / "data" / "arb_cert_results.json"


def run_certification():
    mp.mp.dps = 80
    ctx.dps = 50

    # Physical constants (CGS, CODATA 2018 / IAU 2015)
    pi_m = mp.pi
    G_m = mp.mpf("6.67430e-8")
    kB_m = mp.mpf("1.380649e-16")
    mp_m = mp.mpf("1.67262192369e-24")
    mH_m = mp.mpf("1.673557546e-24")
    Msun_m = mp.mpf("1.98847e33")
    pc_m = mp.mpf("3.08567758149137e18")
    Mpc_m = pc_m * mp.mpf("1e6")
    yr_m = mp.mpf("3.15576e7")
    c_m = mp.mpf("2.99792458e10")
    sigT_m = mp.mpf("6.6524587321e-25")

    # 1. Arb 50-digit certification of fundamental structure-formation constants
    pi_a = arb.pi()
    delta_c_a = (arb(3) / arb(5)) * ((arb(3) * pi_a / arb(2)) ** (arb(2) / arb(3)))
    p_st = arb("0.3")
    A_st_a = arb(1) / (arb(1) + (arb(2) ** (-p_st)) * (arb("0.5") - p_st).gamma() / pi_a.sqrt())
    # Verify exact Press-Schechter norm in mpmath 80-dps
    ps_norm_err = abs(mp.quad(lambda nu: mp.sqrt(2 / pi_m) * mp.exp(-nu * nu / 2), [0, mp.inf]) - 1)
    # Verify ST normalization in mpmath 80-dps
    A_st_m = 1 / (1 + mp.power(2, -mp.mpf("0.3")) * mp.gamma(mp.mpf("0.2")) / mp.sqrt(pi_m))
    st_norm_int = mp.quad(
        lambda nu: 2 * A_st_m * (1 + mp.power(mp.mpf("0.707") * nu * nu, -mp.mpf("0.3")))
        * mp.sqrt(mp.mpf("0.707") / (2 * pi_m)) * mp.exp(-mp.mpf("0.707") * nu * nu / 2),
        [0, mp.inf],
    )
    st_norm_err = abs(st_norm_int - 1)
    assert ps_norm_err < mp.mpf("1e-70")
    assert st_norm_err < mp.mpf("1e-30")

    # 2. Planck 2018 VI Table 2 baseline cosmology
    h = mp.mpf("0.6736")
    om_b = mp.mpf("0.02237")
    om_c = mp.mpf("0.1200")
    om_nu = mp.mpf("0.06") / mp.mpf("93.14")
    om_h2 = om_b + om_c + om_nu
    Om = om_h2 / (h * h)
    Ol = 1 - Om
    H0 = 100 * h * mp.mpf("1e5") / Mpc_m
    rho_c0 = 3 * H0 * H0 / (8 * pi_m * G_m)

    def E_z(z):
        zp1 = 1 + z
        return mp.sqrt(Om * zp1**3 + Ol)

    def Om_z(z):
        zp1 = 1 + z
        num = Om * zp1**3
        return num / (num + Ol)

    def Delta_c(z):
        d = Om_z(z) - 1
        return 18 * pi_m**2 + 82 * d - 39 * d**2

    def D_unnorm(z):
        a = 1 / (1 + z)
        umax = mp.sqrt(a)
        I = mp.quad(lambda u: 2 * u / (u * u * mp.sqrt(Om / u**6 + Ol))**3, [0, umax])
        return mp.mpf("2.5") * Om * E_z(z) * I

    def t_cosmic_s(z):
        a = 1 / (1 + z)
        umax = mp.sqrt(a)
        return mp.quad(lambda u: 2 * u * u / mp.sqrt(Om + Ol * u**6), [0, umax]) / H0

    def M_min_1e4(z, mu=mp.mpf("1.22")):
        Dc = Delta_c(z)
        rho_vir = (Dc / Om_z(z)) * rho_c0 * Om * (1 + z) ** 3
        vc2 = 2 * kB_m * mp.mpf("1e4") / (mu * mp_m)
        return ((vc2 / G_m) ** mp.mpf("1.5") * mp.sqrt(3 / (4 * pi_m * rho_vir))) / Msun_m

    D0 = D_unnorm(0)
    age_Gyr_m = t_cosmic_s(0) / (mp.mpf("1e9") * yr_m)

    # Check Heath ODE residual at a=0.1 (z=9) in 80-dps mpmath
    def D_of_a(av):
        return D_unnorm(1 / av - 1) / D0

    a_test = mp.mpf("0.1")
    dD = mp.diff(D_of_a, a_test, 1)
    d2D = mp.diff(D_of_a, a_test, 2)
    Ea = mp.sqrt(Om / a_test**3 + Ol)
    dEa = -mp.mpf("1.5") * Om / (a_test**4 * Ea)
    heath_ode_res = abs(d2D + (3 / a_test + dEa / Ea) * dD - mp.mpf("1.5") * Om / (a_test**5 * Ea**2) * D_of_a(a_test))
    assert heath_ode_res < mp.mpf("1e-50")

    # 3. Cross-check against C++17 data/dcbh_results.json
    assert DCBH_JSON.is_file(), f"Missing {DCBH_JSON}"
    cpp = json.loads(DCBH_JSON.read_text(encoding="utf-8"))
    max_H_rel = mp.mpf(0)
    max_t_rel = mp.mpf(0)
    max_D_rel = mp.mpf(0)
    max_Dc_rel = mp.mpf(0)
    max_M4_rel = mp.mpf(0)
    for row in cpp["hmf_redshift_grid"]:
        zr = mp.mpf(str(row["z"]))
        H_ref = H0 * E_z(zr) * Mpc_m / mp.mpf("1e5")
        t_ref = t_cosmic_s(zr) / (mp.mpf("1e6") * yr_m)
        D_ref = D_unnorm(zr) / D0
        Dc_ref = Delta_c(zr)
        M4_ref = M_min_1e4(zr)
        max_H_rel = max(max_H_rel, abs(mp.mpf(str(row["H_kms_Mpc"])) - H_ref) / H_ref)
        max_t_rel = max(max_t_rel, abs(mp.mpf(str(row["t_Myr"])) - t_ref) / t_ref)
        max_D_rel = max(max_D_rel, abs(mp.mpf(str(row["D_z"])) - D_ref) / D_ref)
        max_Dc_rel = max(max_Dc_rel, abs(mp.mpf(str(row["Delta_c"])) - Dc_ref) / Dc_ref)
        max_M4_rel = max(max_M4_rel, abs(mp.mpf(str(row["M_min_1e4K_Msun"])) - M4_ref) / M4_ref)

    assert max_H_rel < mp.mpf("1e-9")
    assert max_t_rel < mp.mpf("1e-8")
    assert max_D_rel < mp.mpf("1e-8")
    assert max_Dc_rel < mp.mpf("1e-9")
    assert max_M4_rel < mp.mpf("1e-9")

    # 4. Self-shielding Arb enclosure comparison (WHB11 Eq.10 vs DB96 Eq.9 vs legacy)
    shield_table = []
    for logN in (13, 14, 15, 16, 17, 18):
        N_a = arb(10) ** logN
        x_a = N_a / arb("5e14")
        T_a = arb(1000)
        b5_a = (arb(str(kB_m)) * T_a / arb(str(mH_m))).sqrt() / arb("1e5")
        sx_a = (arb(1) + x_a).sqrt()
        s2_a = arb("0.035") / sx_a * (arb("-8.5e-4") * sx_a).exp()
        f_whb11 = arb("0.965") / ((arb(1) + x_a / b5_a) ** arb("1.1")) + s2_a
        f_db96 = arb("0.965") / ((arb(1) + x_a / b5_a) ** arb(2)) + s2_a
        f_leg = (arb(1) + N_a / arb("1e14")) ** arb("-0.75")
        ratio_whb_db = f_whb11 / f_db96
        shield_table.append({
            "log10_N_H2": logN,
            "f_WHB11_1000K": float(f_whb11.mid()),
            "f_DB96_1000K": float(f_db96.mid()),
            "f_legacy_075": float(f_leg.mid()),
            "ratio_WHB11_over_DB96": float(ratio_whb_db.mid()),
            "ratio_legacy_over_WHB11": float((f_leg / f_whb11).mid()),
            "arb_width_WHB11": float(f_whb11.rad()),
        })

    # 5. WHB17 Eq.(8) critical curve certified checks & Jeans/Shu/Eddington quantities
    whb17_pts = []
    for khm_s in ("0", "1e-7", "1e-6", "1.6e-6", "3e-6"):
        khm_a = arb(khm_s)
        klw_a = (arb(10) ** arb("-9.05")) / ((arb(1) + khm_a / arb("1.6e-6")) ** arb("0.3")) * (
            arb("-0.95") * khm_a / arb("1.6e-6")
        ).exp()
        whb17_pts.append({"k_Hm": khm_s, "k_LW_WHB17_eq8": f"{float(klw_a.mid()):.8e}"})

    # Shu isothermal accretion rate at T=8000 K (mu=1.22, gamma=5/3) and T=200 K (Pop III)
    mu_p = mp.mpf("1.22")
    cs_8k = mp.sqrt(mp.mpf(5) / 3 * kB_m * 8000 / (mu_p * mH_m))
    cs_200 = mp.sqrt(mp.mpf(5) / 3 * kB_m * 200 / (mu_p * mH_m))
    Mdot_8k = mp.mpf("0.975") * cs_8k**3 / G_m / (Msun_m / yr_m)
    Mdot_200 = mp.mpf("0.975") * cs_200**3 / G_m / (Msun_m / yr_m)
    # Eddington timescale (Salpeter time at eps=0.1, kappa_es = sigma_T / (mu_e m_p), mu_e = 1.15)
    kappa_es = sigT_m / (mp.mpf("1.15") * mp_m)
    t_E_Myr = c_m / (4 * pi_m * G_m * (1 / kappa_es)) / (mp.mpf("1e6") * yr_m)

    # Check C++17 sigma_8 calibration, HMF mass conservation, and convergence
    sig8_err = abs(cpp["cosmology"]["sigma_8_check"] - cpp["cosmology"]["sigma_8_target"])
    assert sig8_err < 1e-10
    assert abs(cpp["cosmology"]["hmf_mass_fraction_1em6_1e16_PS"] - 1.0) < 0.15
    assert abs(cpp["cosmology"]["hmf_mass_fraction_1em6_1e16_ST"] - 1.0) < 0.30
    assert cpp["one_zone_convergence"]["T_1e4_rel_diff"] < 2e-2
    assert cpp["one_zone_convergence"]["Jcrit_rel_diff"] < 0.12

    # Check refinement bounds, linear xi_mm(r,0) monotonicity/tabulation, & seed-mass normalization
    assert cpp["one_zone_convergence"]["Jcrit_band_lo"] <= cpp["one_zone_convergence"]["Jcrit_BB1e5_WHB11_dln0005"] <= cpp["one_zone_convergence"]["Jcrit_band_hi"]
    xis = cpp["xi_mm_lin_z0_samples"]
    assert all(xis[i]["xi_mm_lin_z0_direct"] > xis[i + 1]["xi_mm_lin_z0_direct"] for i in range(len(xis) - 1))
    assert all(abs(r["xi_mm_lin_z0_tab"] - r["xi_mm_lin_z0_direct"]) / abs(r["xi_mm_lin_z0_direct"]) < 1e-2 for r in xis)
    # Cross-check D(z)^2 ratio at z=10 vs z=20 in 80-dps mpmath against C++17 HMF grid
    D10_m = D_unnorm(10) / D0
    D20_m = D_unnorm(20) / D0
    assert abs((D20_m / D10_m) ** 2 - (cpp["hmf_redshift_grid"][8]["D_z"] / cpp["hmf_redshift_grid"][2]["D_z"]) ** 2) < 1e-9
    for sm in cpp["seed_mass_conditional_illustrations"]:
        if sm["has_nonzero_weight"]:
            assert abs(sum(sm["bins_0p2dex_1e3_1e7"]) - 1.0) < 1e-6

    out = {
        "schema": "pc-4037-arb-cert/1",
        "mpmath_dps": 80,
        "arb_dps": 50,
        "fundamental": {
            "delta_c_eds": f"{float(delta_c_a.mid()):.15f}",
            "delta_c_arb_rad": f"{float(delta_c_a.rad()):.3e}",
            "A_ST_exact": f"{float(A_st_a.mid()):.15f}",
            "A_ST_arb_rad": f"{float(A_st_a.rad()):.3e}",
            "ps_norm_err_80dps": f"{float(ps_norm_err):.3e}",
            "st_norm_err_80dps": f"{float(st_norm_err):.3e}",
            "heath_ode_res_80dps": f"{float(heath_ode_res):.3e}",
            "planck18_age_Gyr_80dps": f"{float(age_Gyr_m):.8f}",
        },
        "cpp17_crosscheck_max_rel_err": {
            "H_kms_Mpc": f"{float(max_H_rel):.3e}",
            "t_Myr": f"{float(max_t_rel):.3e}",
            "D_z": f"{float(max_D_rel):.3e}",
            "Delta_c": f"{float(max_Dc_rel):.3e}",
            "M_min_1e4K_Msun": f"{float(max_M4_rel):.3e}",
            "sigma_8_abs_err": f"{sig8_err:.3e}",
            "hmf_mass_frac_PS_1em6_1e16": round(cpp["cosmology"]["hmf_mass_fraction_1em6_1e16_PS"], 6),
            "hmf_mass_frac_ST_1em6_1e16": round(cpp["cosmology"]["hmf_mass_fraction_1em6_1e16_ST"], 6),
            "one_zone_T1e4_step_halving_rel_err": f"{cpp['one_zone_convergence']['T_1e4_rel_diff']:.3e}",
            "one_zone_Jcrit_step_halving_rel_err": f"{cpp['one_zone_convergence']['Jcrit_rel_diff']:.3e}",
            "one_zone_Jcrit_fine_rel_err": f"{cpp['one_zone_convergence']['Jcrit_fine_rel_diff']:.3e}",
        },
        "thermodynamic_scales": {
            "cs_8000K_kms": round(float(cs_8k / mp.mpf("1e5")), 5),
            "Mdot_Shu_8000K_Msun_yr": f"{float(Mdot_8k):.6e}",
            "Mdot_Shu_200K_Msun_yr": f"{float(Mdot_200):.6e}",
            "Mdot_ratio_8000_over_200": round(float(Mdot_8k / Mdot_200), 4),
            "t_Eddington_Myr_mue1p15": round(float(t_E_Myr), 3),
        },
        "shielding_table_1000K": shield_table,
        "whb17_eq8_points": whb17_pts,
    }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    res = run_certification()
    if not args.verify:
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        OUT_PATH.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    else:
        assert OUT_PATH.is_file(), f"Missing {OUT_PATH}"
        stored = json.loads(OUT_PATH.read_text(encoding="utf-8"))
        assert stored == res, "Stored Arb certification differs from live recomputation"
    f = res["fundamental"]
    c = res["cpp17_crosscheck_max_rel_err"]
    print(
        f"ARB_CERT_OK dps=80 arb=50 dc={f['delta_c_eds'][:12]} Ast={f['A_ST_exact'][:12]} "
        f"ode_err={f['heath_ode_res_80dps']} max_H={c['H_kms_Mpc']} max_M4={c['M_min_1e4K_Msun']} "
        f"sig8_err={c['sigma_8_abs_err']} Mdot_ratio={res['thermodynamic_scales']['Mdot_ratio_8000_over_200']}"
    )


if __name__ == "__main__":
    main()
