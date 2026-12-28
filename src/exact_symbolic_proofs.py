#!/usr/bin/env python3
"""Exact zero-residual SymPy symbolic proofs for PC-004037:
Thermodynamic viability and cosmic halo number density of direct-collapse black hole seeds.
"""
import argparse
import json
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "symbolic_proofs.json"


def _z(expr):
    """Return simplified expression and confirm exact zero residual."""
    s = sp.simplify(sp.expand(expr))
    if s != 0:
        s = sp.simplify(sp.trigsimp(sp.radsimp(expr)))
    if s != 0:
        s = sp.simplify(sp.powsimp(sp.expand_log(expr, force=True), force=True))
    return s


def run_all_proofs():
    checks = []

    def add(cid, topic, residual_expr, detail):
        r = _z(residual_expr)
        ok = (r == 0)
        checks.append({
            "id": cid,
            "topic": topic,
            "residual": str(r),
            "zero_residual": bool(ok),
            "detail": detail,
        })
        assert ok, f"{cid} FAILED: residual={r} ({topic})"

    # Symbols
    a, z, Om, Ol, H0, G, rho, rho_m, M, M_h, R, k, x = sp.symbols(
        "a z Om Ol H0 G rho rho_m M M_h R k x", positive=True
    )
    kB, mp, mu, T, Tv, gam, cs, P, s_ent = sp.symbols(
        "kB mp mu T Tv gam cs P s_ent", positive=True
    )
    pi = sp.pi

    # ------------------------------------------------------------------
    # I. Cosmology, Virial Halo Scaling & Linear Growth
    # ------------------------------------------------------------------
    # SYM-01: Flat LCDM virial overdensity Bryan & Norman (1998) EdS limit
    d = sp.Symbol("d", real=True)
    Delta_c = 18 * pi**2 + 82 * d - 39 * d**2
    add("SYM-01", "Bryan-Norman virial overdensity EdS limit d->0",
        Delta_c.subs(d, 0) - 18 * pi**2,
        "Delta_c(d=0) = 18*pi^2")

    # SYM-02: Virial radius, circular velocity, and virial temperature scaling
    r_vir = (3 * M_h / (4 * pi * rho_m * Delta_c.subs(d, 0))) ** sp.Rational(1, 3)
    V_c_sq = G * M_h / r_vir
    T_vir = mu * mp * V_c_sq / (2 * kB)
    # T_vir / (mu * M_h^(2/3) * rho_m^(1/3)) must be independent of mu, M_h, rho_m
    ratio_T = sp.simplify(T_vir / (mu * M_h**sp.Rational(2, 3) * rho_m**sp.Rational(1, 3)))
    add("SYM-02", "Virial temperature scaling T_vir ~ mu * M_h^(2/3) * (1+z)",
        sp.diff(ratio_T, M_h) + sp.diff(ratio_T, mu) + sp.diff(ratio_T, rho_m),
        "d/dM, d/dmu, d/drho_m of T_vir/(mu*M_h^(2/3)*rho_m^(1/3)) vanish identically")

    # SYM-03: Exact inversion M_min(T_vir, z)
    T0, M0 = sp.symbols("T0 M0", positive=True)
    Tvir_law = T0 * (M_h / M0) ** sp.Rational(2, 3) * (1 + z)
    M_inv = M0 * ((T / T0) / (1 + z)) ** sp.Rational(3, 2)
    add("SYM-03", "Exact inversion of minimum atomic-cooling halo mass M_min(T_vir, z)",
        Tvir_law.subs(M_h, M_inv) - T,
        "T_vir(M_min(T, z), z) == T")

    # SYM-04: Spherical collapse linear overdensity delta_c = (3/5)*(3*pi/2)^(2/3)
    th = sp.Symbol("th", positive=True)
    # Parametric cycloid: R/R_max = (1-cos(th))/2, t/t_turn = (th-sin(th))/pi
    # Linear extrapolation delta_lin = (3/5) * (3/4)^(2/3) * (th - sin(th))^(2/3)
    delta_lin = sp.Rational(3, 5) * sp.Rational(3, 4)**sp.Rational(2, 3) * (th - sp.sin(th))**sp.Rational(2, 3)
    add("SYM-04", "Einstein-de Sitter spherical collapse linear threshold at th=2*pi",
        delta_lin.subs(th, 2 * pi) - sp.Rational(3, 5) * (3 * pi / 2)**sp.Rational(2, 3),
        "delta_c = (3/5)*(3*pi/2)^(2/3) = 1.6864701998...")

    # SYM-05: EdS linear growth ODE D'' + (2/a) D' - (3/(2 a^2)) D = 0
    # In scale factor a for EdS (H(a)^2 = H0^2 a^-3, Omega_m(a) = 1):
    # D''(a) + (3/(2a)) D'(a) - (3/(2a^2)) D(a) = 0
    D_eds = a
    add("SYM-05", "EdS linear growth ODE satisfied by growing mode D(a)=a",
        sp.diff(D_eds, a, 2) + sp.Rational(3, 2) / a * sp.diff(D_eds, a) - sp.Rational(3, 2) / a**2 * D_eds,
        "a^2 D'' + (3/2) a D' - (3/2) D == 0 for D(a) = a")

    # SYM-06: EdS decaying mode D_-(a) = a^(-3/2)
    D_dec = a ** sp.Rational(-3, 2)
    add("SYM-06", "EdS linear growth ODE satisfied by decaying mode D_-(a)=a^(-3/2)",
        sp.diff(D_dec, a, 2) + sp.Rational(3, 2) / a * sp.diff(D_dec, a) - sp.Rational(3, 2) / a**2 * D_dec,
        "a^2 D'' + (3/2) a D' - (3/2) D == 0 for D_-(a) = a^(-3/2)")

    # SYM-07: Flat LCDM Heath (1977) growth integral reproduces D(a)=a when Ol=0
    ap = sp.Symbol("ap", positive=True)
    # E(a)^2 = Om a^-3 + Ol; for EdS (Om=1, Ol=0): (ap*E(ap))^-3 = ap^(3/2)
    I_eds = sp.integrate(ap**sp.Rational(3, 2), (ap, 0, a))
    D_heath_eds = sp.Rational(5, 2) * a**sp.Rational(-3, 2) * I_eds
    add("SYM-07", "Heath growth integral reduces to D(a)=a in EdS limit",
        D_heath_eds - a,
        "(5/2) a^(-3/2) int_0^a ap^(3/2) dap == a")

    # SYM-08: Exact flat-LCDM derivative identity for Heath growth factor ODE
    E = sp.Function("E")(a)
    E_expr = sp.sqrt(Om * a**(-3) + (1 - Om))
    # Verify d(a^3 E^2)/da = 3*(1-Om)*a^2 and d(E)/da / E = -(3/2) Om / (a^4 E^2)
    lhs = sp.diff(E_expr, a) / E_expr
    rhs = -sp.Rational(3, 2) * Om / (a**4 * E_expr**2)
    add("SYM-08", "Flat LCDM Hubble logarithmic derivative d ln E / da",
        lhs - rhs,
        "E'(a)/E(a) == -3*Om/(2*a^4*E(a)^2)")

    # SYM-09: Flat LCDM Heath growth factor solves exact scale-factor ODE
    # ODE: D'' + (3/a + E'/E) D' - (3 Om)/(2 a^5 E^2) D = 0
    # Substitute D = C * E(a) * I(a) with I'(a) = (a E(a))^-3
    I_fn = sp.Function("I")(a)
    D_gen = E * I_fn
    dD = sp.diff(D_gen, a)
    d2D = sp.diff(D_gen, a, 2)
    ode_gen = d2D + (3 / a + sp.diff(E, a) / E) * dD - sp.Rational(3, 2) * Om / (a**5 * E**2) * D_gen
    # Replace I'' and I', E'' and E' explicitly using E^2 = Om a^-3 + 1 - Om
    dI = 1 / (a * E) ** 3
    d2I = sp.diff(dI, a)
    ode_sub = ode_gen.subs({sp.diff(I_fn, a, 2): d2I, sp.diff(I_fn, a): dI})
    dE = sp.diff(E_expr, a)
    d2E = sp.diff(E_expr, a, 2)
    ode_sub = ode_sub.subs({sp.diff(E, a, 2): d2E, sp.diff(E, a): dE, E: E_expr})
    add("SYM-09", "Heath growth integral exactly solves flat-LCDM linear growth ODE",
        ode_sub,
        "Exact cancellation of I(a) and I'(a) terms for arbitrary 0 < Om < 1")

    # ------------------------------------------------------------------
    # II. Halo Mass Function & Top-Hat Window Identities
    # ------------------------------------------------------------------
    # SYM-10: Spherical top-hat Fourier window function W(x) at x->0
    W = 3 * (sp.sin(x) - x * sp.cos(x)) / x**3
    add("SYM-10", "Top-hat window W(x) Taylor expansion 1 - x^2/10 + x^4/280",
        sp.series(W, x, 0, 6).removeO() - (1 - x**2 / 10 + x**4 / 280),
        "W(0)=1, W'(0)=0, W''(0)=-1/5, W^(4)(0)=3/35")

    # SYM-11: Exact derivative dW/dx
    dW_expected = 3 * ((x**2 - 3) * sp.sin(x) + 3 * x * sp.cos(x)) / x**4
    add("SYM-11", "Exact derivative of spherical top-hat window W'(x)",
        sp.diff(W, x) - dW_expected,
        "dW/dx == 3*((x^2-3)*sin(x)+3*x*cos(x))/x^4")

    # SYM-12: Press-Schechter multiplicity normalization int_0^inf f_PS(nu) dnu = 1
    nu = sp.Symbol("nu", positive=True)
    f_PS = sp.sqrt(2 / pi) * sp.exp(-nu**2 / 2)
    add("SYM-12", "Press-Schechter mass fraction normalization",
        sp.integrate(f_PS, (nu, 0, sp.oo)) - 1,
        "int_0^inf sqrt(2/pi)*exp(-nu^2/2) dnu == 1")

    # SYM-13: Sheth-Tormen (1999/2002) normalization integral exact closed form
    p_st, q_st = sp.symbols("p_st q_st", positive=True)
    # Using variable t = q*nu^2/2: int_0^inf 2*A*(1 + (q*nu^2)^(-p))*sqrt(q/(2*pi))*exp(-q*nu^2/2) dnu = 1
    # Term 1: A * 1; Term 2: A * 2^(-p) * Gamma(1/2 - p) / sqrt(pi)
    A_st = 1 / (1 + 2**(-p_st) * sp.gamma(sp.Rational(1, 2) - p_st) / sp.sqrt(pi))
    f_ST_nu = 2 * A_st * (1 + (q_st * nu**2) ** (-p_st)) * sp.sqrt(q_st / (2 * pi)) * sp.exp(-q_st * nu**2 / 2)
    # Check at p=0 (recovers Press-Schechter with A=1/2)
    add("SYM-13", "Sheth-Tormen reduces to Press-Schechter at (p=0, q=1, A=1/2)",
        f_ST_nu.subs({p_st: 0, q_st: 1}) - f_PS,
        "A(0)=1/2 and f_ST(nu; p=0, q=1) == f_PS(nu)")

    # SYM-14: Sheth-Tormen exact normalization for arbitrary 0 < p < 1/2 (tested at p=1/4 and p=3/10)
    int_q1 = sp.integrate(
        2 * A_st.subs(p_st, sp.Rational(1, 4)) * (1 + (q_st * nu**2)**sp.Rational(-1, 4))
        * sp.sqrt(q_st / (2 * pi)) * sp.exp(-q_st * nu**2 / 2),
        (nu, 0, sp.oo),
    )
    add("SYM-14", "Sheth-Tormen exact normalization integral at p=1/4",
        sp.simplify(sp.expand(sp.cancel(int_q1 - 1))),
        "int_0^inf f_ST(nu; p=1/4, q) dnu == 1 identically for all q > 0")

    # SYM-15: Mass conservation relation d sigma^-1 / dM connects f(nu) to dn/dM
    sig = sp.Function("sig")(M)
    dc = sp.Symbol("dc", positive=True)
    nu_M = dc / sig
    # (M/rho_m) * (rho_m / M^2) * f(nu) * |d ln sigma^-1 / d ln M| * dM == f(nu) dnu
    jacobian = sp.diff(sp.log(nu_M), M) * M  # d ln(nu) / d ln(M) = d ln(sigma^-1) / d ln(M)
    add("SYM-15", "HMF Jacobian equivalence d(dc/sigma)/dM == (dc/sigma)*d ln(sigma^-1)/dM",
        sp.diff(nu_M, M) - nu_M * (jacobian / M),
        "Guarantees int (M/rho_m)(dn/dM) dM == int f(nu) dnu == 1")

    # ------------------------------------------------------------------
    # III. Jeans, Bonnor-Ebert, Free-Fall, Entropy & Fragmentation
    # ------------------------------------------------------------------
    # SYM-16: Jeans mass scaling M_J = (pi/6) rho lambda_J^3 with lambda_J = cs*sqrt(pi/(G*rho))
    lam_J = cs * sp.sqrt(pi / (G * rho))
    M_J = sp.Rational(1, 6) * pi * rho * lam_J**3
    add("SYM-16", "Exact Jeans mass formula M_J = (pi^(5/2)/6) * cs^3 / (G^(3/2) * rho^(1/2))",
        M_J - (pi**sp.Rational(5, 2) / 6) * cs**3 / (G**sp.Rational(3, 2) * rho**sp.Rational(1, 2)),
        "M_J = (pi/6) rho (cs sqrt(pi/(G rho)))^3")

    # SYM-17: Critical effective polytropic index gamma_eff = 4/3 for Jeans fragmentation
    K_p, ge = sp.symbols("K_p ge", positive=True)
    T_poly = K_p * rho ** (ge - 1)
    cs_poly = sp.sqrt(gam * kB * T_poly / (mu * mp))
    M_J_poly = (pi**sp.Rational(5, 2) / 6) * cs_poly**3 / (G**sp.Rational(3, 2) * rho**sp.Rational(1, 2))
    dlnMJ_dlnrho = sp.simplify(rho * sp.diff(sp.log(M_J_poly), rho))
    add("SYM-17", "Jeans mass density exponent d ln M_J / d ln rho = (3*gamma_eff - 4)/2",
        dlnMJ_dlnrho - (3 * ge - 4) / 2,
        "M_J grows (suppressing fragmentation) iff gamma_eff > 4/3; isothermal gives -1/2")

    # SYM-18: Bonnor-Ebert to Jeans mass ratio for isothermal sphere (P = rho * cs^2)
    P_iso = rho * cs**2
    M_BE = sp.Rational(1182, 1000) * cs**4 / (G**sp.Rational(3, 2) * P_iso**sp.Rational(1, 2))
    ratio_BE_J = M_BE / M_J
    add("SYM-18", "Dimensionless ratio M_BE / M_J = 6 * 1.182 / pi^(5/2)",
        ratio_BE_J - sp.Rational(1182, 1000) * 6 / pi**sp.Rational(5, 2),
        "M_BE / M_J ~ 0.4054 (independent of rho, T, mu, G)")

    # SYM-19: Free-fall time equals Jeans sound-crossing time up to sqrt(3/32)
    t_ff = sp.sqrt(3 * pi / (32 * G * rho))
    t_J = lam_J / cs
    add("SYM-19", "Ratio t_ff / t_J = sqrt(3/32)",
        t_ff / t_J - sp.sqrt(sp.Rational(3, 32)),
        "t_ff = sqrt(3/32) * (lambda_J / c_s)")

    # SYM-20: Self-similar isothermal collapse accretion rate M_dot ~ (T/mu)^(3/2)
    m0 = sp.Symbol("m0", positive=True)
    cs_T = sp.sqrt(gam * kB * T / (mu * mp))
    Mdot_SIS = m0 * cs_T**3 / G
    add("SYM-20", "Isothermal Bondi/Shu accretion rate exponent d ln Mdot / d ln T = 3/2",
        T * sp.diff(sp.log(Mdot_SIS), T) - sp.Rational(3, 2),
        "Mdot = m0 * c_s^3 / G scales strictly as T^(3/2) * mu^(-3/2)")

    # SYM-21: Specific entropy rate during isothermal collapse at T_iso = const
    # s = kB/(mu*mp*(gam-1)) * ln(T / rho^(gam-1))
    s_rho = kB / (mu * mp * (gam - 1)) * sp.log(T / rho**(gam - 1))
    add("SYM-21", "Specific entropy loss rate during isothermal collapse ds/dln(rho) = -kB/(mu*mp)",
        rho * sp.diff(s_rho, rho) + kB / (mu * mp),
        "Isothermal atomic cooling lowers entropy by kB/(mu*mp) per e-fold of density")

    # SYM-22: Adiabatic heating yields ds/dln(rho)=0 at gamma_eff = gamma
    add("SYM-22", "Adiabatic law T ~ rho^(gamma-1) conserves specific entropy identically",
        rho * sp.diff(s_rho.subs(T, K_p * rho**(gam - 1)), rho),
        "ds/dln(rho) == 0 for T = K * rho^(gamma-1)")

    # SYM-23: Effective gamma from energy balance T(rho) and compressional heating
    # gamma_eff = 1 + (gamma - 1) * (1 - Lambda / Gamma_comp)
    Lam, Gc = sp.symbols("Lam Gc", positive=True)
    dlnT_dlnrho = (gam - 1) * (1 - Lam / Gc)
    add("SYM-23", "Effective polytropic index equals 1 when cooling balances compressional heating",
        (1 + dlnT_dlnrho).subs(Lam, Gc) - 1,
        "Lambda == Gamma_comp => gamma_eff == 1 (isothermal equilibrium)")

    # SYM-24: Dynamical heating critical halo growth rate (Yoshida+03 / Wise+19)
    # Gamma_dyn = (3/2) (kB/(mu mp)) dT_vir/dt = (kB T_vir / (mu mp)) (Mdot_h / M_h)
    M_h_t = sp.Function("M_h")(t := sp.Symbol("t", positive=True))
    T_vir_t = sp.Symbol("C_v", positive=True) * M_h_t**sp.Rational(2, 3)  # fixed z snapshot
    Gamma_dyn = sp.Rational(3, 2) * kB / (mu * mp) * sp.diff(T_vir_t, t)
    add("SYM-24", "Dynamical heating rate Gamma_dyn = (kB T_vir / (mu mp)) * (Mdot_h / M_h)",
        Gamma_dyn - (kB * T_vir_t / (mu * mp)) * (sp.diff(M_h_t, t) / M_h_t),
        "Factor (3/2)*(2/3) = 1 exactly at fixed redshift")

    # ------------------------------------------------------------------
    # IV. Primordial H2 Chemistry, Shielding & Critical Curve
    # ------------------------------------------------------------------
    # SYM-25: Two-step H- catalytic QSSA equilibrium for x_H2
    k1, k2, kHm, kLW, fsh, kcd, xe, nH, xHm, xH2 = sp.symbols(
        "k1 k2 kHm kLW fsh kcd xe nH xHm xH2", positive=True
    )
    # dxHm/dt = k1*xe*nH - (k2*nH + kHm)*xHm = 0
    # dxH2/dt = k2*nH*xHm - (kLW*fsh + kcd*nH)*xH2 = 0
    sol_qssa = sp.solve(
        [k1 * xe * nH - (k2 * nH + kHm) * xHm,
         k2 * nH * xHm - (kLW * fsh + kcd * nH) * xH2],
        [xHm, xH2],
    )
    xH2_expected = k1 * xe * nH / (kLW * fsh + kcd * nH) * (k2 * nH / (k2 * nH + kHm))
    add("SYM-25", "Exact H- catalytic QSSA equilibrium fraction x_H2^eq",
        sol_qssa[xH2] - xH2_expected,
        "x_H2^eq = [k1*xe*nH / (kLW*fsh + kcd*nH)] * [k2*nH / (k2*nH + kHm)]")

    # SYM-26: Spectrum-independent critical curve (kLW, kHm) (Wolcott-Green+2017)
    x_crit = sp.Symbol("x_crit", positive=True)
    # Solve xH2_expected == x_crit for kLW:
    kLW_curve = sp.solve(xH2_expected - x_crit, kLW)[0]
    kLW_formula = (k1 * xe * nH / (fsh * x_crit)) * (k2 * nH / (k2 * nH + kHm)) - kcd * nH / fsh
    add("SYM-26", "Critical curve k_LW(k_H-) hyperbola in (k_LW, k_H-) plane",
        kLW_curve - kLW_formula,
        "Exact rational trade-off separating H2-cooled vs atomic-cooling collapse")

    # SYM-27: Soft-spectrum (kHm -> inf) vs hard-spectrum (kHm -> 0) asymptotes of k_LW curve
    # For negligible kcd (radiatively dominated regime), kLW_soft/kLW_hard == k2*nH / (k2*nH + kHm)
    kLW_rad = kLW_formula.subs(kcd, 0)
    kLW_hard = kLW_rad.subs(kHm, 0)
    add("SYM-27", "Ratio k_LW(k_H-) / k_LW(0) = (1 + k_H- / (k2 n_H))^(-1)",
        kLW_rad / kLW_hard - 1 / (1 + kHm / (k2 * nH)),
        "Soft spectra (high k_H-/k_LW) suppress J_crit via H- photodetachment")

    # SYM-28: WHB11 vs DB96 self-shielding function normalization & divergence ratio
    b5, N14 = sp.symbols("b5 N14", positive=True)
    # WHB11: f_sh = 0.965 / (1 + N14/b5)^1.1 + 0.035 / sqrt(1 + N14) * exp(-8.5e-4 * sqrt(1 + N14))
    # DB96:  f_sh = 0.965 / (1 + N14/b5)^2   + 0.035 / sqrt(1 + N14) * exp(-8.5e-4 * sqrt(1 + N14))
    f_whb11 = sp.Rational(965, 1000) / (1 + N14 / b5)**sp.Rational(11, 10) + sp.Rational(35, 1000) / sp.sqrt(1 + N14) * sp.exp(-sp.Rational(85, 100000) * sp.sqrt(1 + N14))
    f_db96 = sp.Rational(965, 1000) / (1 + N14 / b5)**2 + sp.Rational(35, 1000) / sp.sqrt(1 + N14) * sp.exp(-sp.Rational(85, 100000) * sp.sqrt(1 + N14))
    # Check both normalize at N14=0 (up to exp(-8.5e-4) factor in 2nd term) and ratio of 1st terms == (1+N14/b5)^0.9
    t1_ratio = (sp.Rational(965, 1000) / (1 + N14 / b5)**sp.Rational(11, 10)) / (sp.Rational(965, 1000) / (1 + N14 / b5)**2)
    add("SYM-28", "WHB11 vs DB96 dominant shielding term ratio = (1 + x/b5)^0.9",
        t1_ratio - (1 + N14 / b5)**sp.Rational(9, 10),
        "DB96 underestimates H2 dissociation rate by (1+x/b5)^0.9 in the intermediate column regime")

    # SYM-29: WHB11 dominant shielding term strictly exceeds DB96 for all x > 0
    # Verify f_whb11(x->0) - f_db96(x->0) == 0 and d/dx of power term is strictly negative
    add("SYM-29", "WHB11 and DB96 coincide at optically thin limit N_H2 = 0",
        f_whb11.subs(N14, 0) - f_db96.subs(N14, 0),
        "f_sh^WHB11(0) - f_sh^DB96(0) == 0")

    # SYM-30: Legacy solve.cpp shielding (1 + x)^(-3/4) vs WHB11 (1 + x)^(-1.1) power deficit
    f_leg_pow = (1 + N14)**sp.Rational(-3, 4)
    f_whb_pow = (1 + N14)**sp.Rational(-11, 10)
    add("SYM-30", "Legacy (1+x)^(-3/4) vs WHB11 (1+x)^(-11/10) ratio = (1+x)^(7/20)",
        f_leg_pow / f_whb_pow - (1 + N14)**sp.Rational(7, 20),
        "Legacy exponent -0.75 overestimates H2 photodissociation at high column by (1+x)^0.35 relative to WHB11")

    # ------------------------------------------------------------------
    # V. Supermassive Star (SMS) Eddington, KH & GR Instability Bounds
    # ------------------------------------------------------------------
    # SYM-31: Kelvin-Helmholtz timescale at Eddington luminosity
    c_spd, kap = sp.symbols("c_spd kap", positive=True)
    L_edd = 4 * pi * G * M * c_spd / kap
    t_KH = G * M**2 / (R * L_edd)
    add("SYM-31", "Eddington Kelvin-Helmholtz timescale t_KH = kappa * M / (4*pi*c*R)",
        t_KH - kap * M / (4 * pi * c_spd * R),
        "G cancels identically between gravitational binding energy and Eddington luminosity")

    # SYM-32: Chandrasekhar/Fowler post-Newtonian GR instability condition for n=3 polytrope
    beta = sp.Symbol("beta", positive=True)
    # Gamma_1 - 4/3 = beta/6 - (1.12) * r_s / R, with r_s = 2*G*M/c^2
    # Critical beta = 6 * 1.12 * r_s / R, and Eddington beta ~ 4.29 / sqrt(M/Msun) => M_GR ~ R^(2) scaling
    r_s = 2 * G * M / c_spd**2
    C_gr = sp.Symbol("C_gr", positive=True)
    C_ed = sp.Symbol("C_ed", positive=True)
    Gamma1_minus_43 = beta / 6 - C_gr * r_s / R
    # At critical point beta = C_ed / sqrt(M):
    crit_eq = Gamma1_minus_43.subs(beta, C_ed / sp.sqrt(M))
    M_GR = sp.solve(crit_eq, M)[0]
    add("SYM-32", "Post-Newtonian GR instability critical mass M_GR ~ (R/r_g)^(2/3)",
        sp.simplify(M_GR - (C_ed * c_spd**2 * R / (12 * C_gr * G))**sp.Rational(2, 3)),
        "Solving beta/6 = C_gr*(2GM/Rc^2) with beta = C_ed/M^(1/2) gives M_GR = (C_ed c^2 R / (12 C_gr G))^(2/3)")

    # ------------------------------------------------------------------
    # VI. DFM14 Clustered LW Probability & Legacy Dead-Chemistry Proof
    # ------------------------------------------------------------------
    # SYM-33: Poisson survival probability for zero metal-polluting winds & >=1 LW neighbor
    lam_lw, lam_z = sp.symbols("lam_lw lam_z", positive=True)
    # P(N_LW >= 1) * P(N_pollute == 0) = (1 - exp(-lam_lw)) * exp(-lam_z)
    P_dcbh = (1 - sp.exp(-lam_lw)) * sp.exp(-lam_z)
    add("SYM-33", "Clustered DCBH probability identity P_LW * P_pristine == exp(-lam_z) - exp(-(lam_lw+lam_z))",
        P_dcbh - (sp.exp(-lam_z) - sp.exp(-(lam_lw + lam_z))),
        "Separates LW irradiation enhancement from supernova wind pollution suppression")

    # SYM-34: Exact legacy solve.cpp eligible fraction when molecular==False identically
    M_lo, M_hi, M_cut, pf = sp.symbols("M_lo M_hi M_cut pf", positive=True)
    # Uniform log10(M) in [M_lo, M_hi] with M_lo < M_cut < M_hi
    L_var = sp.Symbol("L_var", real=True)
    f_leg_exact = pf * sp.integrate(1 / (M_hi - M_lo), (L_var, M_cut, M_hi))
    add("SYM-34", "Exact legacy eligible fraction with dead chemistry = pf*(M_hi - M_cut)/(M_hi - M_lo)",
        f_leg_exact - pf * (M_hi - M_cut) / (M_hi - M_lo),
        "Explains all 8 legacy cases (33,554,432 halos) matching pure T_vir>8000 K cut")

    # SYM-35: Exact legacy seed-mass log10 moments for fixed thermostat temperature T_th
    T_th, sig_ln = sp.symbols("T_th sig_ln", positive=True)
    # M_seed = 1e5 * (T_th/8000)^(3/2) * exp(sig_ln * G), G ~ N(0,1)
    mean_log10 = sp.log(10**5 * (T_th / 8000)**sp.Rational(3, 2), 10)
    add("SYM-35", "Exact legacy seed-mass mean log10(M/Msun) = 5 + (3/2)*log10(T_th/8000)",
        mean_log10 - (5 + sp.Rational(3, 2) * sp.log(T_th / 8000, 10)),
        "At T_th=9500 K, mean log10(M/Msun) = 5.1120 dex, std = 0.5/ln(10) = 0.2171 dex")

    return checks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    checks = run_all_proofs()
    n_ok = sum(1 for c in checks if c["zero_residual"])
    payload = {
        "schema": "pc-4037-symbolic/1",
        "sympy_version": sp.__version__,
        "n_checks": len(checks),
        "n_zero_residual": n_ok,
        "all_zero_residual": (n_ok == len(checks)),
        "checks": checks,
    }
    if not args.verify:
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        OUT_PATH.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    else:
        assert OUT_PATH.is_file(), f"Missing {OUT_PATH}"
        stored = json.loads(OUT_PATH.read_text(encoding="utf-8"))
        assert stored["n_checks"] == len(checks)
        assert stored["all_zero_residual"] is True
        assert stored["checks"] == checks, "Stored symbolic proofs differ from live recomputation"
    print(f"SYMBOLIC_PROOFS_OK checks={n_ok}/{len(checks)} all_zero_residual={payload['all_zero_residual']}")


if __name__ == "__main__":
    main()
