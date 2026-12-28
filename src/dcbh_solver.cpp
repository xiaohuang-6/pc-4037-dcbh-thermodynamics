// PC-004037: Thermodynamic viability and cosmic halo number density of
// direct-collapse black hole (DCBH) seeds.
//
// Zero-warning ISO C++17 deterministic numerical solver implementing:
//   1. Planck 2018 VI Table 2 baseline flat LCDM cosmology + Eisenstein & Hu
//      (1998) baryonic transfer function + Heath (1977) linear growth factor
//      + Press-Schechter, Sheth-Tormen (1999/2002), and Tinker et al. (2008)
//      halo mass functions + Barkana & Loeb (2001) virial scaling + baryon
//      streaming velocity (v_bc) minimum-mass shift.
//   2. Stiff-stable exponential-Euler chemical subcycling (H-/H2+ QSSA) +
//      1D implicit backward-Euler Newton for ln(T)
//      one-zone primordial chemical & thermodynamic free-fall collapse network
//      (Shang, Bryan & Haiman 2010 Appendix A; Martin, Schwarz & Mandy 1996;
//      Galli & Palla 1998; Cen 1992; Glover & Abel 2008; Ripamonti & Abel 2004)
//      with WHB11 Eq.(10), DB96 Eq.(9)/(37), legacy DB96-like (1+x)^(-0.75),
//      and optically thin self-shielding modes.
//   3. Exact J_crit bisection across T4/T5/T3e4/flat spectra, spectrum-
//      independent (k_LW, k_H-) critical curve (Wolcott-Green et al. 2017,
//      reported as a model-to-model comparison), dynamical-heating ablation
//      (Wise et al. 2019), metallicity fine-structure + dust cooling ablation,
//      microphysics ablations, and 4-level dln(n) refinement uncertainty study
//      (including hot/cold classification stability).
//   4. Deterministic eligible candidate-halo snapshot density following
//      Dijkstra, Ferrara & Mesinger (2014) with a common time history t_eval
//      for BOTH radiation and SN winds (primary: t_eval = t_ff(z)), using
//      computed J_crit thresholds, plus conditional seed-mass illustrations
//      in 0.2 dex bins from 10^3 to 10^7 M_sun (both candidate-probability
//      weighted and unweighted ST-HMF prior) with Haemmerle (2021) GR cap.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.14159265358979323846;
constexpr double G_CGS = 6.67430e-8;          // cm^3 g^-1 s^-2
constexpr double K_B = 1.380649e-16;          // erg K^-1
constexpr double M_P = 1.67262192369e-24;     // g
constexpr double M_H = 1.673557546e-24;       // g
constexpr double M_SUN = 1.98847e33;          // g
constexpr double PC_CM = 3.08567758149137e18; // cm
constexpr double MPC_CM = 1.0e6 * PC_CM;      // cm
constexpr double YR_S = 3.15576e7;            // s
constexpr double C_LIGHT = 2.99792458e10;     // cm s^-1
constexpr double EV_ERG = 1.602176634e-12;    // erg

// 64-point Gauss-Legendre nodes/weights on [-1, 1] computed deterministically
struct GLRule {
  std::vector<double> x;
  std::vector<double> w;
};

GLRule make_gauss_legendre(int n) {
  GLRule r;
  r.x.assign(static_cast<std::size_t>(n), 0.0);
  r.w.assign(static_cast<std::size_t>(n), 0.0);
  const int m = (n + 1) / 2;
  for (int i = 0; i < m; ++i) {
    double z = std::cos(PI * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5));
    double pp = 0.0;
    for (int it = 0; it < 64; ++it) {
      double p1 = 1.0, p2 = 0.0;
      for (int j = 1; j <= n; ++j) {
        double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / static_cast<double>(j);
      }
      pp = n * (z * p1 - p2) / (z * z - 1.0);
      double z1 = z;
      z = z1 - p1 / pp;
      if (std::abs(z - z1) < 1e-15) break;
    }
    const auto idx = static_cast<std::size_t>(i);
    const auto jdx = static_cast<std::size_t>(n - 1 - i);
    r.x[idx] = -z;
    r.x[jdx] = z;
    double wv = 2.0 / ((1.0 - z * z) * pp * pp);
    r.w[idx] = wv;
    r.w[jdx] = wv;
  }
  return r;
}

// =========================================================================
// 1. Cosmology (Planck 2018 VI Table 2, Plik TT,TE,EE+lowE+lensing)
// =========================================================================
struct Cosmology {
  // Exact Table 2 values (arXiv:1807.06209v4 p.15)
  double h = 0.6736;
  double omega_b = 0.02237;
  double omega_c = 0.1200;
  double sum_mnu_eV = 0.06;
  double omega_nu = 0.06 / 93.14;
  double n_s = 0.9649;
  double sigma_8 = 0.8111;
  double T_cmb0 = 2.7255;
  double Y_He = 0.2454;

  double Om = 0.0;      // total matter (b + c + nu)
  double Ob = 0.0;      // baryons
  double Oc = 0.0;      // cdm + nu treated in CDM component for EH98
  double Ol = 0.0;      // flat LCDM
  double H0_cgs = 0.0;  // s^-1
  double rho_c0 = 0.0;  // g cm^-3
  double rho_m0_Msun_Mpc3 = 0.0;
  double y_He = 0.0;    // n_He / n_H
  double X_H = 0.0;

  // Eisenstein & Hu (1998) precomputed scales
  double theta27 = 0.0;
  double om_h2 = 0.0;
  double z_eq = 0.0;
  double k_eq = 0.0;     // Mpc^-1
  double z_d = 0.0;
  double s_sound = 0.0;  // Mpc
  double k_silk = 0.0;   // Mpc^-1
  double alpha_c = 0.0;
  double beta_c = 0.0;
  double alpha_b = 0.0;
  double beta_b = 0.0;
  double beta_node = 0.0;

  double pk_norm = 1.0;
  double D0_unnorm = 1.0;
  GLRule gl64;
  GLRule gl32;
  GLRule gl16;
  std::vector<double> tab_lnR;
  std::vector<double> tab_lns2;
  std::vector<double> tab_lnr_xi;
  std::vector<double> tab_xi0;

  Cosmology() {
    gl64 = make_gauss_legendre(64);
    gl32 = make_gauss_legendre(32);
    gl16 = make_gauss_legendre(16);
    om_h2 = omega_b + omega_c + omega_nu;
    Om = om_h2 / (h * h);
    Ob = omega_b / (h * h);
    Oc = Om - Ob;
    Ol = 1.0 - Om;
    H0_cgs = 100.0 * h * 1.0e5 / MPC_CM;
    rho_c0 = 3.0 * H0_cgs * H0_cgs / (8.0 * PI * G_CGS);
    rho_m0_Msun_Mpc3 = (Om * rho_c0 * MPC_CM * MPC_CM * MPC_CM) / M_SUN;
    X_H = 1.0 - Y_He;
    y_He = Y_He / (4.0 * X_H);

    // EH98 Eqs. (2)-(7), (11)-(12), (14)-(15), (23)-(24)
    theta27 = T_cmb0 / 2.7;
    double th4 = theta27 * theta27 * theta27 * theta27;
    z_eq = 2.50e4 * om_h2 / th4;
    k_eq = 7.46e-2 * om_h2 / (theta27 * theta27);  // Mpc^-1

    double b1_d = 0.313 * std::pow(om_h2, -0.419) * (1.0 + 0.607 * std::pow(om_h2, 0.674));
    double b2_d = 0.238 * std::pow(om_h2, 0.223);
    z_d = 1291.0 * std::pow(om_h2, 0.251) / (1.0 + 0.659 * std::pow(om_h2, 0.828))
          * (1.0 + b1_d * std::pow(omega_b, b2_d));

    auto R_b = [&](double z) {
      return 31.5 * omega_b / th4 * (1000.0 / z);
    };
    double R_d = R_b(z_d);
    double R_eq = R_b(z_eq);
    s_sound = (2.0 / (3.0 * k_eq)) * std::sqrt(6.0 / R_eq)
              * std::log((std::sqrt(1.0 + R_d) + std::sqrt(R_d + R_eq)) / (1.0 + std::sqrt(R_eq)));
    k_silk = 1.6 * std::pow(omega_b, 0.52) * std::pow(om_h2, 0.73)
             * (1.0 + std::pow(10.4 * om_h2, -0.95));

    double fb = Ob / Om;
    double fc = Oc / Om;
    double a1 = std::pow(46.9 * om_h2, 0.670) * (1.0 + std::pow(32.1 * om_h2, -0.532));
    double a2 = std::pow(12.0 * om_h2, 0.424) * (1.0 + std::pow(45.0 * om_h2, -0.582));
    alpha_c = std::pow(a1, -fb) * std::pow(a2, -fb * fb * fb);

    double b1_c = 0.944 / (1.0 + std::pow(458.0 * om_h2, -0.708));
    double b2_c = std::pow(0.395 * om_h2, -0.0266);
    beta_c = 1.0 / (1.0 + b1_c * (std::pow(fc, b2_c) - 1.0));

    double y = (1.0 + z_eq) / (1.0 + z_d);
    double sq1y = std::sqrt(1.0 + y);
    double G_y = y * (-6.0 * sq1y + (2.0 + 3.0 * y) * std::log((sq1y + 1.0) / (sq1y - 1.0)));
    alpha_b = 2.07 * k_eq * s_sound * std::pow(1.0 + R_d, -0.75) * G_y;
    beta_node = 8.41 * std::pow(om_h2, 0.435);
    beta_b = 0.5 + fb + (3.0 - 2.0 * fb) * std::sqrt(std::pow(17.2 * om_h2, 2.0) + 1.0);

    D0_unnorm = growth_unnorm(0.0);
    double R8_Mpc = 8.0 / h;
    double sig8_raw = std::sqrt(sigma2_raw(R8_Mpc));
    pk_norm = (sigma_8 * sigma_8) / (sig8_raw * sig8_raw);
    // Precompute smooth lookup table of ln(sigma^2(R, z=0)) for R in [1e-4, 50] Mpc
    tab_lnR.resize(96);
    tab_lns2.resize(96);
    double lr0 = std::log(1.0e-4), lr1 = std::log(50.0);
    for (std::size_t i = 0; i < 96; ++i) {
      double lr = lr0 + (lr1 - lr0) * static_cast<double>(i) / 95.0;
      tab_lnR[i] = lr;
      tab_lns2[i] = std::log(pk_norm * sigma2_raw(std::exp(lr)));
    }
    // Precompute linear matter two-point correlation function xi_mm^lin(r, z=0)
    // via alias-free composite oscillatory Bessel-j0 transform for r in [1e-3, 100] cMpc.
    tab_lnr_xi.resize(128);
    tab_xi0.resize(128);
    double lx0 = std::log(1.0e-3), lx1 = std::log(100.0);
    for (std::size_t i = 0; i < 128; ++i) {
      double lr = lx0 + (lx1 - lx0) * static_cast<double>(i) / 127.0;
      tab_lnr_xi[i] = lr;
      tab_xi0[i] = xi_mm_lin_z0(std::exp(lr));
    }
  }

  // Exact linear matter two-point correlation function at z=0:
  //   xi_mm^lin(r, 0) = int [k^3 P_0(k) / (2 pi^2)] * j_0(k r) d ln k
  // Uses log-spaced GL(32) for k <= 2*pi/r and pi/r-aligned linear panels of GL(16)
  // for k > 2*pi/r so rapid sin(kr) oscillations incur zero aliasing.
  double xi_mm_lin_z0(double r_cMpc) const {
    const double k_lo = 1.0e-5;
    const double k_max = 5.0e3;
    const double k_sp = std::min(k_max, 2.0 * PI / r_cMpc);
    double tot = 0.0;
    if (k_sp > k_lo) {
      const double a0 = std::log(k_lo), b0 = std::log(k_sp);
      const int n_seg = 24;
      const double seg = (b0 - a0) / static_cast<double>(n_seg);
      for (int s = 0; s < n_seg; ++s) {
        double mid = a0 + (static_cast<double>(s) + 0.5) * seg;
        double hs = 0.5 * seg;
        double loc = 0.0;
        for (std::size_t i = 0; i < gl32.x.size(); ++i) {
          double k = std::exp(mid + hs * gl32.x[i]);
          double Tk = T_EH98(k);
          double kr = k * r_cMpc;
          double j0 = (kr < 1.0e-4) ? (1.0 - kr * kr / 6.0) : (std::sin(kr) / kr);
          double d2 = pk_norm * k * k * k * std::pow(k, n_s) * Tk * Tk / (2.0 * PI * PI);
          loc += gl32.w[i] * d2 * j0;
        }
        tot += hs * loc;
      }
    }
    if (k_max > k_sp) {
      double k = k_sp;
      const double dk = PI / r_cMpc;
      int cnt = 0;
      while (k < k_max && cnt < 4000) {
        double k2 = std::min(k_max, k + dk);
        double mid = 0.5 * (k + k2);
        double hs = 0.5 * (k2 - k);
        double loc = 0.0;
        for (std::size_t i = 0; i < gl16.x.size(); ++i) {
          double kv = mid + hs * gl16.x[i];
          double Tk = T_EH98(kv);
          double kr = kv * r_cMpc;
          double d2 = pk_norm * kv * kv * kv * std::pow(kv, n_s) * Tk * Tk / (2.0 * PI * PI);
          loc += gl16.w[i] * d2 * (std::sin(kr) / kr) / kv;
        }
        tot += hs * loc;
        k = k2;
        ++cnt;
      }
    }
    return tot;
  }

  double xi_mm_lin_z0_fast(double r_cMpc) const {
    double lr = std::clamp(std::log(r_cMpc), tab_lnr_xi.front(), tab_lnr_xi.back());
    double t = (lr - tab_lnr_xi.front()) / (tab_lnr_xi.back() - tab_lnr_xi.front()) * 127.0;
    std::size_t i = std::min<std::size_t>(126, static_cast<std::size_t>(t));
    double f = t - static_cast<double>(i);
    return tab_xi0[i] * (1.0 - f) + tab_xi0[i + 1] * f;
  }

  double sigma2_z0_fast(double R_Mpc) const {
    double lr = std::clamp(std::log(R_Mpc), tab_lnR.front(), tab_lnR.back());
    double t = (lr - tab_lnR.front()) / (tab_lnR.back() - tab_lnR.front()) * 95.0;
    std::size_t i = std::min<std::size_t>(94, static_cast<std::size_t>(t));
    double f = t - static_cast<double>(i);
    return std::exp(tab_lns2[i] * (1.0 - f) + tab_lns2[i + 1] * f);
  }

  double E_z(double z) const {
    double zp1 = 1.0 + z;
    return std::sqrt(Om * zp1 * zp1 * zp1 + Ol);
  }

  double H_cgs(double z) const { return H0_cgs * E_z(z); }

  double Om_z(double z) const {
    double zp1 = 1.0 + z;
    double num = Om * zp1 * zp1 * zp1;
    return num / (num + Ol);
  }

  double Delta_c(double z) const {
    double d = Om_z(z) - 1.0;
    return 18.0 * PI * PI + 82.0 * d - 39.0 * d * d;  // BL01 Eq.(22)
  }

  // Heath (1977) growth integral with u = sqrt(a), a in [0, 1/(1+z)]
  double growth_unnorm(double z) const {
    double a = 1.0 / (1.0 + z);
    double umax = std::sqrt(a);
    double sum = 0.0;
    for (std::size_t i = 0; i < gl64.x.size(); ++i) {
      double u = 0.5 * umax * (gl64.x[i] + 1.0);
      double ap = u * u;
      double Eap = std::sqrt(Om / (ap * ap * ap) + Ol);
      // 2 * u * (ap * Eap)^(-3)
      double apE = ap * Eap;
      double val = 2.0 * u / (apE * apE * apE);
      sum += gl64.w[i] * val;
    }
    double I = 0.5 * umax * sum;
    return 2.5 * Om * E_z(z) * I;
  }

  double D_z(double z) const { return growth_unnorm(z) / D0_unnorm; }

  // Cosmic time in seconds: int_0^a da' / (H0 a' E(a')) with u = sqrt(a')
  double cosmic_time_s(double z) const {
    double a = 1.0 / (1.0 + z);
    double umax = std::sqrt(a);
    double sum = 0.0;
    for (std::size_t i = 0; i < gl64.x.size(); ++i) {
      double u = 0.5 * umax * (gl64.x[i] + 1.0);
      double ap = u * u;
      double denom = std::sqrt(Om + Ol * ap * ap * ap);
      double val = 2.0 * u * u / denom;
      sum += gl64.w[i] * val;
    }
    return 0.5 * umax * sum / H0_cgs;
  }

  // Exact EH98 baryonic transfer function T(k), k in Mpc^-1
  double T_EH98(double k) const {
    double q = k / (13.41 * k_eq);
    auto T0_tilde = [&](double ac, double bc) {
      double C = 14.2 / ac + 386.0 / (1.0 + 69.9 * std::pow(q, 1.08));
      double L = std::log(std::exp(1.0) + 1.8 * bc * q);
      return L / (L + C * q * q);
    };
    double ks = k * s_sound;
    double ks4 = std::pow(ks / 5.4, 4.0);
    double f = 1.0 / (1.0 + ks4);
    double Tc = f * T0_tilde(1.0, beta_c) + (1.0 - f) * T0_tilde(alpha_c, beta_c);

    double s_tilde = s_sound / std::cbrt(1.0 + std::pow(beta_node / ks, 3.0));
    double x = k * s_tilde;
    double j0 = (x < 1e-4) ? (1.0 - x * x / 6.0) : (std::sin(x) / x);
    double term1 = T0_tilde(1.0, 1.0) / (1.0 + std::pow(ks / 5.2, 2.0));
    double term2 = alpha_b / (1.0 + std::pow(beta_b / ks, 3.0))
                   * std::exp(-std::pow(k / k_silk, 1.4));
    double Tb = (term1 + term2) * j0;
    return (Ob / Om) * Tb + (Oc / Om) * Tc;
  }

  static double W_tophat(double x) {
    if (x < 1e-2) {
      double x2 = x * x;
      return 1.0 - x2 / 10.0 + x2 * x2 / 280.0 - x2 * x2 * x2 / 15120.0;
    }
    return 3.0 * (std::sin(x) - x * std::cos(x)) / (x * x * x);
  }

  static double dW_dx(double x) {
    if (x < 1e-2) {
      double x2 = x * x;
      return -x / 5.0 + x * x2 / 70.0 - x * x2 * x2 / 2520.0;
    }
    double x2 = x * x;
    return 3.0 * ((x2 - 3.0) * std::sin(x) + 3.0 * x * std::cos(x)) / (x2 * x2);
  }

  // Raw variance sigma^2(R) with pk_norm=1, R in Mpc
  double sigma2_raw(double R_Mpc) const {
    const double lnk_min = std::log(1.0e-5);
    const double lnk_max = std::log(5.0e3);
    const int n_seg = 48;
    const double seg = (lnk_max - lnk_min) / n_seg;
    double sum = 0.0;
    for (int s = 0; s < n_seg; ++s) {
      double a = lnk_min + s * seg;
      double b = a + seg;
      double mid = 0.5 * (a + b);
      double hseg = 0.5 * seg;
      double loc = 0.0;
      for (std::size_t i = 0; i < gl32.x.size(); ++i) {
        double lnk = mid + hseg * gl32.x[i];
        double k = std::exp(lnk);
        double Tk = T_EH98(k);
        double W = W_tophat(k * R_Mpc);
        double Pk = std::pow(k, n_s) * Tk * Tk;
        loc += gl32.w[i] * (k * k * k * Pk * W * W / (2.0 * PI * PI));
      }
      sum += hseg * loc;
    }
    return sum;
  }

  // Exact analytical d sigma^2 / d ln R (normalized)
  void sigma_and_dlnsiginv_dlnM(double M_Msun, double z, double& sig_z, double& dlnsiginv_dlnM) const {
    double R = std::cbrt(3.0 * M_Msun / (4.0 * PI * rho_m0_Msun_Mpc3));
    const double lnk_min = std::log(1.0e-5);
    const double lnk_max = std::log(5.0e3);
    const int n_seg = 48;
    const double seg = (lnk_max - lnk_min) / n_seg;
    double s2 = 0.0;
    double ds2 = 0.0;
    for (int s = 0; s < n_seg; ++s) {
      double a = lnk_min + s * seg;
      double b = a + seg;
      double mid = 0.5 * (a + b);
      double hseg = 0.5 * seg;
      double l0 = 0.0, l1 = 0.0;
      for (std::size_t i = 0; i < gl32.x.size(); ++i) {
        double lnk = mid + hseg * gl32.x[i];
        double k = std::exp(lnk);
        double Tk = T_EH98(k);
        double kr = k * R;
        double W = W_tophat(kr);
        double dW = dW_dx(kr);
        double pre = k * k * k * std::pow(k, n_s) * Tk * Tk / (2.0 * PI * PI);
        l0 += gl32.w[i] * pre * W * W;
        l1 += gl32.w[i] * pre * (2.0 * W * dW * kr);
      }
      s2 += hseg * l0;
      ds2 += hseg * l1;
    }
    double sig0 = std::sqrt(pk_norm * s2);
    sig_z = sig0 * D_z(z);
    // d ln(sigma^-1) / d ln M = -(1/6) * (d ln sigma^2 / d ln R)
    dlnsiginv_dlnM = -ds2 / (6.0 * s2);
  }

  // Barkana & Loeb (2001) Eqs. (24)-(26) exact physical formulas
  double r_vir_kpc(double M_Msun, double z) const {
    double Dc = Delta_c(z);
    double rho_mz = rho_c0 * Om * std::pow(1.0 + z, 3.0);
    double rho_vir = Dc / Om_z(z) * rho_mz;
    double r_cm = std::cbrt(3.0 * M_Msun * M_SUN / (4.0 * PI * rho_vir));
    return r_cm / (1.0e3 * PC_CM);
  }

  double V_c_kms(double M_Msun, double z) const {
    double r_cm = r_vir_kpc(M_Msun, z) * 1.0e3 * PC_CM;
    return std::sqrt(G_CGS * M_Msun * M_SUN / r_cm) / 1.0e5;
  }

  double T_vir_K(double M_Msun, double z, double mu = 1.22) const {
    double vc = V_c_kms(M_Msun, z) * 1.0e5;
    return mu * M_P * vc * vc / (2.0 * K_B);
  }

  double M_min_Tvir_Msun(double T_target, double z, double mu = 1.22) const {
    double Dc = Delta_c(z);
    double rho_vir = (Dc / Om_z(z)) * rho_c0 * Om * std::pow(1.0 + z, 3.0);
    double vc2 = 2.0 * K_B * T_target / (mu * M_P);
    double M_g = std::pow(vc2 / G_CGS, 1.5) * std::sqrt(3.0 / (4.0 * PI * rho_vir));
    return M_g / M_SUN;
  }

  // Halo mass functions dn/dlnM in cMpc^-3
  static double f_PS(double sig) {
    constexpr double dc = 1.686470199841145;
    double nu = dc / sig;
    return std::sqrt(2.0 / PI) * nu * std::exp(-0.5 * nu * nu);
  }

  static double f_ST(double sig) {
    constexpr double dc = 1.686470199841145;
    constexpr double A = 0.32218363494689; // exact 1/(1 + 2^-0.3 Gamma(0.2)/sqrt(pi))
    constexpr double a = 0.707;
    constexpr double p = 0.3;
    double nu = dc / sig;
    double anu2 = a * nu * nu;
    return A * std::sqrt(2.0 * a / PI) * (1.0 + std::pow(anu2, -p)) * nu * std::exp(-0.5 * anu2);
  }

  static double f_Tinker08_200(double sig, double z) {
    // Tinker et al. (2008) Table 2 (Delta=200) & Eqs. (3), (5)-(8)
    // Note: Tinker+08 cautions extrapolating Eqs.(5)-(8) beyond z=2.5;
    // here we evaluate capped at z_eff = min(z, 2.5) as recommended on p.14.
    double ze = std::min(z, 2.5);
    double alpha = std::pow(10.0, -std::pow(0.75 / std::log10(200.0 / 75.0), 1.2));
    double A = 0.186 * std::pow(1.0 + ze, -0.14);
    double a = 1.47 * std::pow(1.0 + ze, -0.06);
    double b = 2.57 * std::pow(1.0 + ze, -alpha);
    double c = 1.19;
    return A * (std::pow(sig / b, -a) + 1.0) * std::exp(-c / (sig * sig));
  }

  double dndlnM(double M_Msun, double z, const std::string& model) const {
    double sig = 0.0, jac = 0.0;
    sigma_and_dlnsiginv_dlnM(M_Msun, z, sig, jac);
    double f = 0.0;
    if (model == "PS") f = f_PS(sig);
    else if (model == "ST") f = f_ST(sig);
    else if (model == "Tinker08") f = f_Tinker08_200(sig, z);
    else throw std::runtime_error("unknown HMF");
    return (rho_m0_Msun_Mpc3 / M_Msun) * f * jac;
  }

  // Linear halo bias (Sheth, Mo & Tormen 2001)
  static double bias_ST(double sig) {
    constexpr double dc = 1.686470199841145;
    constexpr double a = 0.707;
    constexpr double p = 0.3;
    double nu = dc / sig;
    double anu2 = a * nu * nu;
    return 1.0 + (anu2 - 1.0) / dc + (2.0 * p) / (dc * (1.0 + std::pow(anu2, p)));
  }

  double integrate_number_density(double M_lo, double M_hi, double z, const std::string& model, int n_pts = 48) const {
    double llo = std::log(M_lo), lhi = std::log(M_hi);
    GLRule g = make_gauss_legendre(n_pts);
    double sum = 0.0;
    for (std::size_t i = 0; i < g.x.size(); ++i) {
      double lnM = 0.5 * (lhi - llo) * g.x[i] + 0.5 * (lhi + llo);
      sum += g.w[i] * dndlnM(std::exp(lnM), z, model);
    }
    return 0.5 * (lhi - llo) * sum;
  }
};

// =========================================================================
// 2. Primordial Chemical & Thermodynamic One-Zone Collapse Network
// =========================================================================
enum class ShieldModel { WHB11, DB96, LEGACY_075, NONE };
enum class Spectrum { BB_1E4, BB_3E4, BB_1E5, FLAT };

struct ChemConfig {
  double z = 15.0;
  double J21 = 0.0;
  Spectrum spec = Spectrum::BB_1E5;
  bool use_custom_rates = false;
  double k_LW_custom = 0.0;
  double k_Hm_custom = 0.0;
  ShieldModel shield = ShieldModel::WHB11;
  double col_factor = 0.25;         // WHB17 p.3: N_H2 = 0.25 * lambda_J * n_H2
  double alpha_dyn = 0.0;           // extra dynamical heating / (n_tot k_B T / t_ff)
  double Z_Zsun = 0.0;              // metallicity in solar units
  bool include_Hm_photodetach = true;
  bool include_H_coll_ion = true;
  bool include_three_body = true;
  bool include_form_heating = true;
  bool include_msm96_low_density = true;
  bool include_dust = true;
  double y_He = 0.0813;
  double dln_n = 0.02;
  double n_start = 0.1;
  double n_end = 1.0e10;
  double T_init = 8000.0;
  double xe_init = 2.0e-4;
  double xH2_init = 1.0e-6;
};

struct PhotodissRates {
  double k_LW = 0.0;
  double k_Hm = 0.0;
  double k_H2p = 0.0;
};

// Blackbody photodetachment/photodissociation rate coefficients (SBH10 Appendix A + WHB17 Eq.6)
// Note: T4/T5 ratios match SBH10 p.15 Reactions (25) & (28); FLAT uses k_LW = 1.39e-12*J21.
PhotodissRates photo_rates(const ChemConfig& cfg) {
  PhotodissRates p;
  if (cfg.use_custom_rates) {
    p.k_LW = cfg.k_LW_custom;
    p.k_Hm = cfg.include_Hm_photodetach ? cfg.k_Hm_custom : 0.0;
    p.k_H2p = 0.0;
    return p;
  }
  switch (cfg.spec) {
    case Spectrum::BB_1E4:
      // SBH10 Appendix A (25) & (28): alpha=2000, beta=3
      p.k_LW = 3.0e-12 * cfg.J21;
      p.k_Hm = cfg.include_Hm_photodetach ? 2.0e-7 * cfg.J21 : 0.0;
      p.k_H2p = 5.0e-10 * cfg.J21;
      break;
    case Spectrum::BB_3E4:
      // Intermediate blackbody (~3e4 K) obtained via exact Planck integral ratio vs 1e4/1e5 K
      p.k_LW = 1.25e-12 * cfg.J21;
      p.k_Hm = cfg.include_Hm_photodetach ? 4.3e-10 * cfg.J21 : 0.0;
      p.k_H2p = 1.0e-10 * cfg.J21;
      break;
    case Spectrum::BB_1E5:
      // SBH10 Appendix A (25) & (28): alpha=0.1, beta=0.9
      p.k_LW = 0.9e-12 * cfg.J21;
      p.k_Hm = cfg.include_Hm_photodetach ? 1.0e-11 * cfg.J21 : 0.0;
      p.k_H2p = 1.5e-11 * cfg.J21;
      break;
    case Spectrum::FLAT:
      // WHB17 Eq.(6): beta=1
      p.k_LW = 1.39e-12 * cfg.J21;
      p.k_Hm = cfg.include_Hm_photodetach ? 1.1e-10 * cfg.J21 : 0.0;
      p.k_H2p = 2.0e-11 * cfg.J21;
      break;
  }
  return p;
}

double shielding_factor(double N_H2, double T, ShieldModel m) {
  if (m == ShieldModel::NONE || N_H2 <= 0.0) return 1.0;
  if (m == ShieldModel::LEGACY_075) {
    // Legacy solve.cpp Eq.: (1 + N_H2 / 1e14)^(-0.75) (5x wrong scale & wrong slope)
    return std::pow(1.0 + N_H2 / 1.0e14, -0.75);
  }
  // WHB11 Eq. (9) [DB96, alpha=2.0] and Eq. (10) [WHB11, alpha=1.1]
  double x = N_H2 / 5.0e14;
  // Thermal Doppler width for H2 (mass = 2 m_H): b = sqrt(2 k_B T / (2 m_H)) = sqrt(k_B T / m_H)
  double b5 = std::max(0.1, std::sqrt(K_B * T / M_H) / 1.0e5);
  double alpha = (m == ShieldModel::DB96) ? 2.0 : 1.1;
  double s1 = 0.965 / std::pow(1.0 + x / b5, alpha);
  double sx = std::sqrt(1.0 + x);
  double s2 = 0.035 / sx * std::exp(-8.5e-4 * sx);
  return std::clamp(s1 + s2, 0.0, 1.0);
}

// Polynomial helper for SBH10 Appendix A fits
double sbh_poly_exp(double lnT, std::initializer_list<double> c) {
  double acc = 0.0;
  double p = 1.0;
  for (double ci : c) {
    acc += ci * p;
    p *= lnT;
  }
  return std::exp(std::clamp(acc, -120.0, 40.0));
}

// H collisional ionization (SBH10 Appendix A Reaction 1, Janev+1987)
double rate_H_ci(double T) {
  double TeV = std::max(1.0e-3, T / 11604.51812);
  if (TeV < 0.1) return 0.0;
  return sbh_poly_exp(std::log(TeV), {
    -32.71396786375, 13.53655609057, -5.739328757388, 1.563154982022,
    -0.2877056004391, 0.03482559773736999, -0.00263197617559,
    0.0001119543953861, -2.039149852002e-6
  });
}

// H+ + e- Case B recombination (Hui & Gnedin 1997, cited in WHB17 p.3)
double rate_H_recB(double T) {
  double lam = 2.0 * 157807.0 / std::max(10.0, T);
  return 2.753e-14 * std::pow(lam, 1.5) / std::pow(1.0 + std::pow(lam / 2.740, 0.407), 2.242);
}

// H + e- -> H- + gamma (SBH10 Appendix A Reaction 9, Hutchins 1976 / Abel+1997)
double rate_k1_Hm_form(double T) {
  // Abel et al. (1997) / Galli & Palla (1998) standard fit used in WHB17 p.3
  return 1.4e-18 * std::pow(T, 0.928) * std::exp(-T / 16200.0);
}

// H- + H -> H2 + e- (SBH10 Appendix A Reaction 10)
double rate_k2_Hm_ad(double T) {
  double TeV = std::max(1.0e-4, T / 11604.51812);
  if (TeV <= 0.1) return 1.43e-9;
  return sbh_poly_exp(std::log(TeV), {
    -20.06913897587003, 0.2289800603272916, 0.03599837721023835,
    -0.004555120027032095, -0.0003105115447124016, 0.0001073294010367247,
    -8.36671960467864e-6, 2.238306228891639e-7
  });
}

// H- + H+ -> 2H (SBH10 Appendix A Reaction 13)
double rate_k4_Hm_mn(double T) {
  double TeV = std::max(1.0e-4, T / 11604.51812);
  return 6.5e-9 / std::sqrt(TeV);
}

// H- + e- -> H + 2e- (SBH10 Appendix A Reaction 19)
double rate_Hm_e_cd(double T) {
  double TeV = std::max(1.0e-3, T / 11604.51812);
  if (TeV < 0.05) return 0.0;
  return sbh_poly_exp(std::log(TeV), {
    -18.01849334273, 2.360852208681, -0.2827443061704, 0.01623316639567,
    -0.03365012031362999, 0.01178329782711, -0.001656194699504,
    0.0001068275202678, -2.631285809207e-6
  });
}

// H- + H -> 2H + e- (SBH10 Appendix A Reaction 20)
double rate_Hm_H_cd(double T) {
  double TeV = std::max(1.0e-3, T / 11604.51812);
  if (TeV <= 0.1) return 2.56e-9 * std::pow(TeV, 1.78186);
  return sbh_poly_exp(std::log(TeV), {
    -20.37260896533324, 1.139449335841631, -0.1421013521554148,
    0.00846445538663, -0.0014327641212992, 0.0002012250284791,
    0.0000866396324309, -0.00002585009680264, 2.4555011970392e-6,
    -8.06838246118e-8
  });
}

// H + H+ -> H2+ + gamma (SBH10 Appendix A Reaction 7)
double rate_H2p_form(double T) {
  if (T <= 6700.0) return 1.85e-23 * std::pow(T, 1.8);
  double r = T / 56200.0;
  return 5.81e-16 * std::pow(r, -0.6657 * std::log10(r));
}

// H2+ + e- -> 2H (SBH10 Appendix A Reaction 11)
double rate_H2p_dr(double T) {
  return (T <= 617.0) ? 1.0e-8 : (1.32e-6 * std::pow(T, -0.76));
}

// H2 + H+ -> H2+ + H (SBH10 Appendix A Reaction 17)
double rate_H2_ct(double T) {
  double TeV = std::max(1.0e-3, T / 11604.51812);
  if (TeV < 0.05) return 0.0;
  return sbh_poly_exp(std::log(TeV), {
    -24.24914687731536, 3.400824447095291, -3.898003964650152,
    2.045587822403071, -0.5416182856220388, 0.0841077503763412,
    -0.007879026154483455, 0.0004138398421504563, -9.36345888928611e-6
  });
}

// H2 + H -> 3H density-dependent rate (Martin, Schwarz & Mandy 1996 / Glover & Abel 2008)
double rate_H2_cd_H(double T, double n_H, bool include_low_density) {
  if (T < 300.0) return 0.0;
  double t4 = std::log10(std::max(100.0, T) / 1.0e4);
  double k_H = 3.52e-9 * std::exp(-43900.0 / T);       // LTE ceiling (MSM96)
  if (!include_low_density) return k_H;
  double k_L = 6.67e-12 * std::sqrt(T) * std::exp(-(1.0 + 63593.0 / T));
  double n_cr = std::pow(10.0, 4.0 - 0.416 * t4 - 0.327 * t4 * t4);
  double x = n_H / std::max(1.0, n_cr);
  return std::pow(k_H, x / (1.0 + x)) * std::pow(k_L, 1.0 / (1.0 + x));
}

// H2 + H2 -> 2H + H2 (density-dependent, Glover & Abel 2008 / Shapiro & Kang 1987)
double rate_H2_cd_H2(double T, double n_H) {
  if (T < 500.0) return 0.0;
  double k_H = 1.3e-9 * std::exp(-53300.0 / T);
  double k_L = 5.996e-30 * std::pow(T, 4.1881) / std::pow(1.0 + 6.761e-6 * T, 5.6881)
               * std::exp(-54657.4 / T);
  double n_cr = 1.0e4 * std::pow(T / 1.0e4, -0.5);
  double x = n_H / std::max(1.0, n_cr);
  return std::pow(std::max(1e-100, k_H), x / (1.0 + x))
         * std::pow(std::max(1e-100, k_L), 1.0 / (1.0 + x));
}

// H2 + e- -> 2H + e- (SBH10 Appendix A Reaction 18)
double rate_H2_cd_e(double T) {
  if (T < 500.0) return 0.0;
  return 5.6e-11 * std::exp(-102124.0 / T) * std::sqrt(T);
}

// Three-body H2 formation (Glover 2008 intermediate rates)
double rate_3b_H(double T) {
  return 7.7e-31 * std::pow(std::max(50.0, T), -0.464);
}
double rate_3b_H2(double T) {
  return rate_3b_H(T) / 8.0;
}

// Galli & Palla (1998) H2 cooling rate per H2 molecule per H atom [erg cm^3 s^-1]
// combined with LTE limit and high-density optical-depth escape (Ripamonti & Abel 2004).
double lambda_H2_per_vol(double T, double n_H, double n_H0, double n_H2) {
  double Tc = std::clamp(T, 13.0, 1.0e5);
  double lgT = std::log10(Tc);
  double lgT2 = lgT * lgT;
  double logL_low = -103.0 + 97.59 * lgT - 48.05 * lgT2 + 10.80 * lgT2 * lgT - 0.9032 * lgT2 * lgT2;
  double L_low = std::pow(10.0, std::clamp(logL_low, -45.0, -15.0)); // erg cm^3 s^-1

  double T3 = Tc / 1000.0;
  double L_rot = 9.5e-22 * std::pow(T3, 3.76) / (1.0 + 0.12 * std::pow(T3, 2.1))
                 * std::exp(-std::pow(0.13 / T3, 3.0))
                 + 3.0e-24 * std::exp(-0.51 / T3);
  double L_vib = 6.7e-19 * std::exp(-5.86 / T3) + 1.6e-18 * std::exp(-11.7 / T3);
  double L_LTE = L_rot + L_vib; // erg s^-1 per H2

  double denom = 1.0 + L_LTE / std::max(1.0e-60, n_H0 * L_low);
  double cool = n_H2 * L_LTE / denom;

  // High-density line-escape fraction (Ripamonti & Abel 2004)
  if (n_H > 1.0e9) {
    cool *= std::min(1.0, std::pow(n_H / 1.0e9, -0.45));
  }
  return cool;
}

// H2-H2 & H2-He collision-induced emission (Ripamonti & Abel 2004)
double lambda_CIE_per_vol(double T, double n_H, double n_H2) {
  if (n_H < 1.0e8) return 0.0;
  double a_T = 7.2e-36 * std::pow(T / 1000.0, 2.3);
  double tau_cie = std::pow(n_H / 1.0e14, 2.8);
  double f_esc = (tau_cie < 1.0e-6) ? 1.0 : ((1.0 - std::exp(-tau_cie)) / tau_cie);
  return a_T * n_H2 * n_H * f_esc;
}

// Fine-structure [C II] 158 um / [O I] 63 um (exact two-level Einstein-A + neutral-H
// collisional excitation; Hollenbach & McKee 1989 / Bromm & Loeb 2003) + dust cooling.
// Includes exact CMB radiative floor factor (1 - T_cmb / T) so gas cannot cool below T_cmb(z).
double lambda_metal_dust(double T, double n_H, double Z_Zsun, bool include_dust, double z) {
  if (Z_Zsun <= 0.0) return 0.0;
  double T_cmb = 2.7255 * (1.0 + z);
  if (T <= T_cmb) return 0.0;
  double cmb_fac = 1.0 - T_cmb / T;
  // Neutral-H collisional de-excitation rates (cm^3 s^-1):
  // [C II] 158 um: dE/kB = 91.21 K, g1/g0 = 2, A10 = 2.29e-6 s^-1, q10_H ~ 7.6e-10*(T/100)^0.14
  // [O I]  63 um: dE/kB = 227.7 K, g1/g0 = 3/5, A10 = 8.91e-5 s^-1, q10_H ~ 1.0e-10*(T/100)^0.32
  double f_C = 1.4e-4 * Z_Zsun;
  double f_O = 3.2e-4 * Z_Zsun;
  double q_C = 7.6e-10 * std::pow(T / 100.0, 0.14);
  double q_O = 1.0e-10 * std::pow(T / 100.0, 0.32);
  double ncr_C = 2.29e-6 / q_C;
  double ncr_O = 8.91e-5 / q_O;
  double dE_C = 91.21 * K_B;
  double dE_O = 227.7 * K_B;
  double L_C_low = 2.0 * dE_C * q_C * std::exp(-91.21 / T);
  double L_O_low = 0.6 * dE_O * q_O * std::exp(-227.7 / T);
  double cool_gas = cmb_fac * (n_H * n_H) * (
      f_C * L_C_low / (1.0 + n_H / ncr_C)
      + f_O * L_O_low / (1.0 + n_H / ncr_O));
  double cool_dust = 0.0;
  if (include_dust && n_H > 1.0e5) {
    // Dust-gas collisional energy transfer (Hollenbach & McKee 1979 / Omukai 2000)
    double T_d = std::max(T_cmb, 50.0);
    if (T > T_d) {
      double f_esc = std::min(1.0, std::pow(n_H / 1.0e13, -1.0));
      cool_dust = 1.2e-31 * n_H * n_H * std::sqrt(T / 1000.0) * (T - T_d) * Z_Zsun * f_esc;
    }
  }
  return cool_gas + cool_dust;
}

struct TrackPoint {
  double n_H = 0.0;
  double T = 0.0;
  double x_e = 0.0;
  double x_H2 = 0.0;
  double gamma_eff = 0.0;
  double s_norm = 0.0;
  double M_J_Msun = 0.0;
  double M_BE_Msun = 0.0;
  double Mdot_Shu = 0.0;
};

struct CollapseResult {
  double min_T_highn = 0.0;    // min T for n_H in [1e2, 1e7] cm^-3
  double T_at_1e4 = 0.0;
  double T_at_1e6 = 0.0;
  double xH2_at_1e4 = 0.0;
  double xe_at_1e4 = 0.0;
  double gamma_eff_min = 0.0;
  double Mdot_Shu_at_1e4 = 0.0;
  double T_end = 0.0;
  bool atomic_cooling_hot = false;  // min_T_highn > 3500 K
  bool strict_hot_5000 = false;     // min_T_highn > 5000 K
  std::vector<TrackPoint> track;
};

struct StateDeriv {
  double fT = 0.0;    // d ln T / d ln n_H
  double fxe = 0.0;   // d x_e / d ln n_H
  double fxH2 = 0.0;  // d x_H2 / d ln n_H
};

StateDeriv compute_rhs(double n_H, double lnT, double xe, double xH2, const ChemConfig& cfg, const PhotodissRates& pr) {
  double T = std::clamp(std::exp(lnT), 20.0, 2.0e5);
  xe = std::clamp(xe, 1.0e-12, 0.99);
  xH2 = std::clamp(xH2, 1.0e-16, 0.499);
  double xH0 = std::max(1.0e-12, 1.0 - xe - 2.0 * xH2);
  double xHp = xe;

  double rho = (1.0 + 4.0 * cfg.y_He) * n_H * M_H;
  double t_ff = std::sqrt(3.0 * PI / (32.0 * G_CGS * rho));
  double n_tot = n_H * (1.0 + cfg.y_He + xe - xH2);
  double mu = (1.0 + 4.0 * cfg.y_He) / (1.0 + cfg.y_He + xe - xH2);
  double cs = std::sqrt((5.0 / 3.0) * K_B * T / (mu * M_H));
  double lam_J = cs * std::sqrt(PI / (G_CGS * rho));

  // Chemical rates
  double k_ci = cfg.include_H_coll_ion ? rate_H_ci(T) : 0.0;
  double k_rec = rate_H_recB(T);
  double k1 = rate_k1_Hm_form(T);
  double k2 = rate_k2_Hm_ad(T);
  double k4 = rate_k4_Hm_mn(T);
  double k_Hm_e = rate_Hm_e_cd(T);
  double k_Hm_H = rate_Hm_H_cd(T);

  // H- QSSA
  double Hm_prod = k1 * xH0 * xe * n_H;
  double Hm_dest = k2 * xH0 * n_H + k4 * xHp * n_H + k_Hm_e * xe * n_H + k_Hm_H * xH0 * n_H + pr.k_Hm;
  double xHm = Hm_prod / std::max(1.0e-50, Hm_dest);

  // H2+ QSSA
  double k_H2p_f = rate_H2p_form(T);
  double k_H2p_ct = 6.0e-10;
  double k_H2p_dr = rate_H2p_dr(T);
  double k_ct = rate_H2_ct(T);
  double H2p_prod = k_H2p_f * xH0 * xHp * n_H + k_ct * xH2 * xHp * n_H;
  double H2p_dest = k_H2p_ct * xH0 * n_H + k_H2p_dr * xe * n_H + pr.k_H2p;
  double xH2p = H2p_prod / std::max(1.0e-50, H2p_dest);

  // H2 dissociation (LW + self-shielding + collisional)
  double N_H2 = cfg.col_factor * lam_J * (xH2 * n_H);
  double fsh = shielding_factor(N_H2, T, cfg.shield);
  double k_LW_eff = pr.k_LW * fsh;
  double k_cd_H = rate_H2_cd_H(T, n_H, cfg.include_msm96_low_density);
  double k_cd_H2 = rate_H2_cd_H2(T, n_H);
  double k_cd_e = rate_H2_cd_e(T);
  double k_3bH = cfg.include_three_body ? rate_3b_H(T) : 0.0;
  double k_3bH2 = cfg.include_three_body ? rate_3b_H2(T) : 0.0;

  double n_H0 = xH0 * n_H;
  double n_H2 = xH2 * n_H;
  double n_e = xe * n_H;
  double n_Hp = xHp * n_H;

  // dx_e / dt (normalized by n_H)
  double dxe_dt = k_ci * xH0 * n_e - k_rec * xHp * n_e
                  - k1 * xH0 * n_e + (k2 * n_H0 + k_Hm_e * n_e + k_Hm_H * n_H0 + pr.k_Hm) * xHm
                  - k_H2p_dr * xH2p * n_e;
  // dx_H2 / dt
  double form_3b = (k_3bH * n_H0 + k_3bH2 * n_H2) * xH0 * n_H0;
  double form_cat = k2 * xHm * n_H0 + k_H2p_ct * xH2p * n_H0;
  double dest_H2 = (k_LW_eff + k_cd_H * n_H0 + k_cd_H2 * n_H2 + k_cd_e * n_e + k_ct * n_Hp) * xH2;
  double dxH2_dt = form_cat + form_3b - dest_H2;

  // Cooling & heating rates [erg cm^-3 s^-1]
  // H Ly-alpha collisional excitation (Cen 1992)
  double L_Lya = 7.5e-19 / (1.0 + std::sqrt(T / 1.0e5)) * std::exp(-118348.0 / T) * n_e * n_H0;
  // H collisional ionization cooling (13.6 eV)
  double L_ci = 2.179e-11 * k_ci * n_e * n_H0;
  // H Case B recombination cooling
  double L_rec = 8.7e-27 * std::sqrt(T) * std::pow(T / 1.0e3, -0.2) / (1.0 + std::pow(T / 1.0e6, 0.7)) * n_e * n_Hp;
  // Free-free bremsstrahlung
  double L_ff = 1.42e-27 * std::sqrt(T) * 1.2 * n_e * n_Hp;
  // H2 rovibrational cooling (Galli & Palla 1998 + Ripamonti & Abel 2004 escape)
  double L_H2 = lambda_H2_per_vol(T, n_H, n_H0, n_H2);
  // H2 collisional dissociation cooling (4.48 eV)
  double L_diss = 7.17e-12 * (k_cd_H * n_H0 + k_cd_H2 * n_H2 + k_cd_e * n_e) * n_H2;
  // H2 formation heating (three-body + H- channel with density efficiency)
  double G_form = 0.0;
  if (cfg.include_form_heating) {
    double n_cr_fh = 1.0e6 * std::pow(std::max(100.0, T), -0.5) / (1.0 + 1.6 * xH0 * std::exp(-std::pow(400.0 / T, 2.0)));
    double f_heat = 1.0 / (1.0 + n_cr_fh / std::max(1.0e-3, n_H));
    G_form = 7.17e-12 * f_heat * (form_3b * n_H) + 5.65e-12 * f_heat * (k2 * xHm * n_H0 * n_H);
  }
  // H2-H2 CIE
  double L_CIE = lambda_CIE_per_vol(T, n_H, n_H2);
  // Compton cooling/heating off CMB
  double T_cmb = 2.7255 * (1.0 + cfg.z);
  double L_Comp = 5.65e-36 * std::pow(1.0 + cfg.z, 4.0) * (T - T_cmb) * n_e;
  // Metals + dust (with CMB floor at redshift z)
  double L_Z = lambda_metal_dust(T, n_H, cfg.Z_Zsun, cfg.include_dust, cfg.z);
  // Optional dynamical heating (Wise et al. 2019)
  double G_dyn = cfg.alpha_dyn * (n_tot * K_B * T / t_ff);

  double Lambda_net = L_Lya + L_ci + L_rec + L_ff + L_H2 + L_diss + L_CIE + L_Comp + L_Z - G_form - G_dyn;

  // Exact adiabatic + cooling equation (SYM-23): d ln T / d ln n = (gam - 1)*(1 - t_ff * Lambda_net / (n_tot * kB * T))
  double gam = 5.0 / 3.0;
  double fT = (gam - 1.0) * (1.0 - t_ff * Lambda_net / (n_tot * K_B * T));
  return {fT, dxe_dt * t_ff, dxH2_dt * t_ff};
}

CollapseResult run_one_zone(const ChemConfig& cfg, bool save_track = false) {
  PhotodissRates pr = photo_rates(cfg);
  double ln_n = std::log(cfg.n_start);
  double ln_n_end = std::log(cfg.n_end);
  double lnT = std::log(cfg.T_init);
  double xe = cfg.xe_init;
  double xH2 = cfg.xH2_init;

  CollapseResult res;
  res.min_T_highn = 1.0e9;
  res.gamma_eff_min = 1.0e9;
  bool got_1e4 = false, got_1e6 = false;
  double next_save_log10n = std::log10(cfg.n_start);

  auto record_point = [&](double n_H, double T, double xe_v, double xH2_v, double geff) {
    double rho = (1.0 + 4.0 * cfg.y_He) * n_H * M_H;
    double mu = (1.0 + 4.0 * cfg.y_He) / (1.0 + cfg.y_He + xe_v - xH2_v);
    double cs = std::sqrt((5.0 / 3.0) * K_B * T / (mu * M_H));
    double lam_J = cs * std::sqrt(PI / (G_CGS * rho));
    double M_J = (PI / 6.0) * rho * lam_J * lam_J * lam_J / M_SUN;
    double M_BE = 1.182 * std::pow(cs, 4.0) / (std::pow(G_CGS, 1.5) * std::sqrt(rho * cs * cs)) / M_SUN;
    double Mdot_Shu = 0.975 * cs * cs * cs / G_CGS / (M_SUN / YR_S);
    double s_norm = 1.5 / mu * std::log(T / std::pow(n_H, 2.0 / 3.0));
    res.track.push_back({n_H, T, xe_v, xH2_v, geff, s_norm, M_J, M_BE, Mdot_Shu});
  };

  if (save_track) {
    StateDeriv d0 = compute_rhs(std::exp(ln_n), lnT, xe, xH2, cfg, pr);
    record_point(std::exp(ln_n), std::exp(lnT), xe, xH2, 1.0 + d0.fT);
    next_save_log10n += 0.25;
  }

  while (ln_n < ln_n_end - 1.0e-12) {
    double h = std::min(cfg.dln_n, ln_n_end - ln_n);
    double n_H_cur = std::exp(ln_n);
    // Split chemical/thermal step cleanly using exponential Euler for stiff linear-in-x
    // production/destruction (guaranteed positive, cannot jump across the f_sh barrier!).
    bool in_crit = (n_H_cur >= 50.0 && n_H_cur <= 2.0e5);
    int n_sub = in_crit ? 8 : 2;
    int n_cm = in_crit ? 4 : 2;
    double hs = h / static_cast<double>(n_sub);
    double lnT_prev = lnT;
    for (int sub = 0; sub < n_sub; ++sub) {
      double n_mid = n_H_cur * std::exp((sub + 0.5) * hs);
      double T = std::clamp(std::exp(lnT), 20.0, 2.0e5);
      double xH0 = std::max(1.0e-12, 1.0 - xe - 2.0 * xH2);
      double xHp = xe;
      double rho = (1.0 + 4.0 * cfg.y_He) * n_mid * M_H;
      double t_ff = std::sqrt(3.0 * PI / (32.0 * G_CGS * rho));
      double dt = hs * t_ff;
      double n_tot = n_mid * (1.0 + cfg.y_He + xe - xH2);
      double mu = (1.0 + 4.0 * cfg.y_He) / (1.0 + cfg.y_He + xe - xH2);
      double cs = std::sqrt((5.0 / 3.0) * K_B * T / (mu * M_H));
      double lam_J = cs * std::sqrt(PI / (G_CGS * rho));

      double k_ci = cfg.include_H_coll_ion ? rate_H_ci(T) : 0.0;
      double k_rec = rate_H_recB(T);
      double k1 = rate_k1_Hm_form(T);
      double k2 = rate_k2_Hm_ad(T);
      double k4 = rate_k4_Hm_mn(T);
      double k_Hm_e = rate_Hm_e_cd(T);
      double k_Hm_H = rate_Hm_H_cd(T);
      double k_H2p_f = rate_H2p_form(T);
      double k_H2p_ct = 6.0e-10;
      double k_H2p_dr = rate_H2p_dr(T);
      double k_ct = rate_H2_ct(T);
      double k_cd_H = rate_H2_cd_H(T, n_mid, cfg.include_msm96_low_density);
      double k_cd_H2 = rate_H2_cd_H2(T, n_mid);
      double k_cd_e = rate_H2_cd_e(T);
      double k_3bH = cfg.include_three_body ? rate_3b_H(T) : 0.0;
      double k_3bH2 = cfg.include_three_body ? rate_3b_H2(T) : 0.0;

      // Subcycle (x_e, x_H2) with exact exponential Euler on production/destruction form
      // using current shielding factor updated at each micro-step (no barrier jump!).
      for (int cm = 0; cm < n_cm; ++cm) {
        double dtm = dt / static_cast<double>(n_cm);
        double xH0_m = std::max(1.0e-12, 1.0 - xe - 2.0 * xH2);
        double n_H0_m = xH0_m * n_mid;
        double n_H2_m = xH2 * n_mid;
        double n_e_m = xe * n_mid;
        double n_Hp_m = xe * n_mid;

        // H- & H2+ QSSA
        double Hm_prod = k1 * xH0_m * xe * n_mid;
        double Hm_dest = k2 * n_H0_m + k4 * n_Hp_m + k_Hm_e * n_e_m + k_Hm_H * n_H0_m + pr.k_Hm;
        double xHm = Hm_prod / std::max(1.0e-50, Hm_dest);

        double H2p_prod = k_H2p_f * xH0_m * xe * n_mid + k_ct * xH2 * xe * n_mid;
        double H2p_dest = k_H2p_ct * n_H0_m + k_H2p_dr * n_e_m + pr.k_H2p;
        double xH2p = H2p_prod / std::max(1.0e-50, H2p_dest);

        // x_e update: d x_e / dt = P_e - D_e * x_e
        double P_e = k_ci * xH0_m * n_e_m + (k2 * n_H0_m + k_Hm_e * n_e_m + k_Hm_H * n_H0_m + pr.k_Hm) * xHm;
        double D_e = k_rec * n_Hp_m + k1 * n_H0_m + k_H2p_dr * n_mid * xH2p;
        if (D_e * dtm > 1.0e-6) {
          double xe_eq = P_e / D_e;
          xe = xe_eq + (xe - xe_eq) * std::exp(-D_e * dtm);
        } else {
          xe = xe + (P_e - D_e * xe) * dtm;
        }
        xe = std::clamp(xe, 1.0e-12, 0.99);

        // x_H2 update: d x_H2 / dt = P_H2 - D_H2 * x_H2 (self-shielding fixed per micro-step)
        double N_H2 = cfg.col_factor * lam_J * (xH2 * n_mid);
        double fsh = shielding_factor(N_H2, T, cfg.shield);
        double P_H2 = k2 * xHm * n_H0_m + k_H2p_ct * xH2p * n_H0_m
                      + (k_3bH * n_H0_m + k_3bH2 * n_H2_m) * xH0_m * n_H0_m;
        double D_H2 = pr.k_LW * fsh + k_cd_H * n_H0_m + k_cd_H2 * n_H2_m + k_cd_e * n_e_m + k_ct * n_Hp_m;
        if (D_H2 * dtm > 1.0e-6) {
          double xH2_eq = P_H2 / D_H2;
          xH2 = xH2_eq + (xH2 - xH2_eq) * std::exp(-D_H2 * dtm);
        } else {
          xH2 = xH2 + (P_H2 - D_H2 * xH2) * dtm;
        }
        xH2 = std::clamp(xH2, 1.0e-16, 0.499);
        if (xe + 2.0 * xH2 > 0.995) {
          double sc = 0.995 / (xe + 2.0 * xH2);
          xe *= sc;
          xH2 *= sc;
        }
      }

      // Implicit 1D Newton for lnT (guaranteed monotone cooling thermostat at Ly-alpha wall!)
      double uT = lnT;
      double yT = lnT;
      for (int it = 0; it < 12; ++it) {
        StateDeriv d = compute_rhs(n_mid, yT, xe, xH2, cfg, pr);
        double g = yT - uT - hs * d.fT;
        if (std::abs(g) < 1.0e-9) break;
        double eps = 1.0e-5;
        StateDeriv dp = compute_rhs(n_mid, yT + eps, xe, xH2, cfg, pr);
        double dg = 1.0 - hs * (dp.fT - d.fT) / eps;
        if (std::abs(dg) < 1.0e-6) dg = 1.0;
        double step = std::clamp(-g / dg, -0.5, 0.5);
        yT = std::clamp(yT + step, std::log(20.0), std::log(2.0e5));
      }
      lnT = yT;
      // Keep unused-warning clean: xH0, xHp, n_tot used below if needed
      (void)xH0; (void)xHp; (void)n_tot;
    }

    double geff = 1.0 + (lnT - lnT_prev) / h;
    ln_n += h;
    double n_H = std::exp(ln_n);
    double T = std::exp(lnT);

    if (n_H >= 1.0e2 && n_H <= 1.0e7) {
      res.min_T_highn = std::min(res.min_T_highn, T);
      res.gamma_eff_min = std::min(res.gamma_eff_min, geff);
    }
    if (!got_1e4 && n_H >= 1.0e4) {
      got_1e4 = true;
      res.T_at_1e4 = T;
      res.xH2_at_1e4 = xH2;
      res.xe_at_1e4 = xe;
      double mu = (1.0 + 4.0 * cfg.y_He) / (1.0 + cfg.y_He + xe - xH2);
      double cs = std::sqrt((5.0 / 3.0) * K_B * T / (mu * M_H));
      res.Mdot_Shu_at_1e4 = 0.975 * cs * cs * cs / G_CGS / (M_SUN / YR_S);
    }
    if (!got_1e6 && n_H >= 1.0e6) {
      got_1e6 = true;
      res.T_at_1e6 = T;
    }
    if (save_track && std::log10(n_H) >= next_save_log10n - 1.0e-6) {
      record_point(n_H, T, xe, xH2, geff);
      next_save_log10n += 0.25;
    }
  }
  res.T_end = std::exp(lnT);
  res.atomic_cooling_hot = (res.min_T_highn > 3500.0);
  res.strict_hot_5000 = (res.min_T_highn > 5000.0);
  return res;
}

double find_J_crit(ChemConfig cfg, double T_thresh = 3500.0, double lo_log = -2.0, double hi_log = 7.0, int iters = 30) {
  cfg.J21 = std::pow(10.0, lo_log);
  if (run_one_zone(cfg, false).min_T_highn > T_thresh) return 0.0;
  cfg.J21 = std::pow(10.0, hi_log);
  if (run_one_zone(cfg, false).min_T_highn <= T_thresh) return std::pow(10.0, hi_log);
  double a = lo_log, b = hi_log;
  for (int i = 0; i < iters; ++i) {
    double m = 0.5 * (a + b);
    cfg.J21 = std::pow(10.0, m);
    if (run_one_zone(cfg, false).min_T_highn > T_thresh) b = m;
    else a = m;
  }
  return std::pow(10.0, 0.5 * (a + b));
}

double find_kLW_crit(ChemConfig cfg, double k_Hm, double T_thresh = 3500.0) {
  cfg.use_custom_rates = true;
  cfg.k_Hm_custom = k_Hm;
  double lo = -14.0, hi = -5.0;
  cfg.k_LW_custom = std::pow(10.0, lo);
  if (run_one_zone(cfg, false).min_T_highn > T_thresh) return 0.0;
  cfg.k_LW_custom = std::pow(10.0, hi);
  if (run_one_zone(cfg, false).min_T_highn <= T_thresh) return std::pow(10.0, hi);
  for (int i = 0; i < 30; ++i) {
    double m = 0.5 * (lo + hi);
    cfg.k_LW_custom = std::pow(10.0, m);
    if (run_one_zone(cfg, false).min_T_highn > T_thresh) hi = m;
    else lo = m;
  }
  return std::pow(10.0, 0.5 * (lo + hi));
}

// =========================================================================
// 3. Eligible Candidate-Halo Snapshots (DFM14 Common-Time) & Seed-Mass Illustrations
// =========================================================================
struct DFMScenario {
  std::string name;
  std::string threshold_source; // e.g. "computed_BB1e4_WHB11" or "fixed_DFM14_ref"
  double J_crit;
  double f_esc_LW;
  double f_star;
  double wind_scale;      // 1.0 = DFM14 Eq.(5), 0.0 = no winds, 1.5 = strong winds
  double P_gen_z10;       // Trenti & Stiavelli (2007/2009) genetic pristine fraction
  double P_gen_z20;
};

// Virial-overdensity halo free-fall time in Myr (DFM14: ~83 * ((1+z)/11)^(-3/2) Myr)
double halo_t_ff_Myr(const Cosmology& cosmo, double z) {
  double rho_mz = cosmo.rho_c0 * cosmo.Om * std::pow(1.0 + z, 3.0);
  return std::sqrt(3.0 * PI / (32.0 * G_CGS * cosmo.Delta_c(z) * rho_mz)) / (1.0e6 * YR_S);
}

// DFM14 Eq.(5) outflow radius (physical kpc) at explicit common time t_eval_Myr.
// Monotonically increasing in t_eval_Myr (scales as t^(2/5)).
double dfm_wind_radius_pkpc(const Cosmology& cosmo, double M_Msun, double z,
                            double f_star, double wind_scale, double t_eval_Myr) {
  if (wind_scale <= 0.0 || t_eval_Myr <= 0.0) return 0.0;
  double M_star = f_star * (cosmo.Ob / cosmo.Om) * M_Msun;
  // DFM14 footnote 4: n = 60 * Omega_b * rho_crit * (1+z)^3 / m_p (~0.021 [(1+z)/11]^3 cm^-3)
  double n_wind = 60.0 * cosmo.Ob * cosmo.rho_c0 * std::pow(1.0 + z, 3.0) / M_P;
  // DFM14 Eq.(5): r_s = 3e-2 * (M_star/Msun)^(1/5) * n^(-1/5) * t_6^(2/5) kpc
  return wind_scale * 3.0e-2 * std::pow(M_star, 0.2)
         * std::pow(std::max(1.0e-6, n_wind), -0.2) * std::pow(t_eval_Myr, 0.4);
}

// DFM14 Eqs.(6)-(8): single-source LW intensity J_21(r_pkpc, M, z, t_eval_Myr)
// evaluated at explicit time t_eval_Myr. Because Q_LW(t) is strictly decreasing in t,
// requiring J_21(r, M, z, t_eval) >= J_crit guarantees J_21(t) >= J_crit for all t in [0, t_eval].
double dfm_J21_single(const Cosmology& cosmo, double M_Msun, double r_pkpc, double z,
                      double f_star, double f_esc_LW, double t_eval_Myr) {
  double M_star = f_star * (cosmo.Ob / cosmo.Om) * M_Msun;
  // Exact DFM14 Eq.(6): <Q_LW(t)> = Q0 * (1 + t_6/4)^(-3/2) * exp(-t_6/300), Q0 = 1e47 s^-1 Msun^-1
  double Q_LW = 1.0e47 * std::pow(1.0 + t_eval_Myr / 4.0, -1.5) * std::exp(-t_eval_Myr / 300.0);
  double h_nu_mean = 12.4 * EV_ERG;
  double dnu_LW = (13.6 - 11.2) * EV_ERG / 6.62607015e-27;
  double L_LW = (h_nu_mean / dnu_LW) * Q_LW * f_esc_LW * M_star; // erg s^-1 Hz^-1
  double r_cm = r_pkpc * 1.0e3 * PC_CM;
  // Ahn et al. (2009) f_mod(r_cMpc / alpha)
  double r_cMpc = r_pkpc * (1.0 + z) / 1000.0;
  double alpha = std::pow(cosmo.h / 0.7, -1.0) * std::pow(cosmo.Om / 0.27, -0.5) * std::pow((1.0 + z) / 21.0, -0.5);
  double ra = r_cMpc / alpha;
  double f_mod = (ra <= 97.39) ? (1.7 * std::exp(-std::pow(ra / 116.29, 0.68)) - 0.7) : 0.0;
  double J = (L_LW / (16.0 * PI * PI * r_cm * r_cm)) * std::max(0.0, f_mod);
  return J / 1.0e-21;
}

// Precomputed neighbor mass-bin table so mass-dependent candidate probability
// P_cand(M_host, z) can be integrated efficiently and identically (DFM14 Eq.15).
enum class ClusterModel {
  LINEAR_XI_EXACT,            // primary: b_ST(M_H,z) b_ST(M,z) D(z)^2 xi_mm^lin(r,0) (no ad-hoc boost, no cap)
  ILIEV03_NL_EXACT,           // Iliev+03 (astro-ph/0209216) Eq.(8) non-linear Eulerian bias where xi0 < 0.85*min(s1,s2)
  DFM14_EQ17_RESCALED_LINEAR, // b_ST(M_H,10) b_ST(M,10) D(10)^2 xi_mm^lin(r,0) * (D(z)/D(10))^2
  UNCLUSTERED,                // xi = 0 Poisson baseline
  OLD_SIGD_NO_ADHOC,          // diagnostic only: b_ST(M_H,z) b_ST(M,z) sigma(r) D(z)
  SUPERSEDED_REV1_CAP500      // diagnostic only: rev-1 term with 1+(0.05/r)^0.9 and cap 500
};

// Underflow-safe Iliev et al. (2003, arXiv:astro-ph/0209216) Eqs.(2),(5),(7)-(8)
// non-linear Eulerian bias two-point correlation function xi_NL(M1, M2, r, z).
// Note: corrects printed typos in Iliev+03 Eqs.(5),(7) (xi-sigma^2 -> sigma^2-xi,
// confirmed by Eqs.(3)&(9)) and uses physical linear overdensity g = max(0, 1 + D(z)*delta_0)
// so large-r limit matches Mo & White (1996) b_MW(M1,z) b_MW(M2,z) D(z)^2 xi_mm^lin(r,0).
// Valid strictly for non-overlapping Lagrangian regime 0 < xi0 < 0.85 * min(s1, s2).
double xi_iliev03_nl(const Cosmology& cosmo, double s1_0, double s2_0, double xi0, double Dz,
                     bool& used_nl_domain) {
  constexpr double dc = 1.686470199841145;
  double nu = dc / Dz;
  double b1_mw = 1.0 + ((nu * nu / s1_0) - 1.0) / dc;
  double b2_mw = 1.0 + ((nu * nu / s2_0) - 1.0) / dc;
  if (xi0 <= 0.0 || xi0 >= 0.85 * std::min(s1_0, s2_0)) {
    used_nl_domain = false;
    return std::max(-1.0, b1_mw * b2_mw * Dz * Dz * xi0);
  }
  used_nl_domain = true;
  double ds1 = s1_0 - xi0;
  double ds2 = s2_0 - xi0;
  double d_lo = -10.0 * std::sqrt(xi0);
  double d_hi = nu;
  const int n_pan = 16;
  const double dp = (d_hi - d_lo) / static_cast<double>(n_pan);
  double max_ln = -1.0e300;
  double max_ln1 = -1.0e300;
  double max_ln2 = -1.0e300;
  std::vector<double> ln_n, ln_d1, ln_d2;
  ln_n.reserve(static_cast<std::size_t>(n_pan) * cosmo.gl32.x.size());
  ln_d1.reserve(static_cast<std::size_t>(n_pan) * cosmo.gl32.x.size());
  ln_d2.reserve(static_cast<std::size_t>(n_pan) * cosmo.gl32.x.size());

  for (int ip = 0; ip < n_pan; ++ip) {
    double mid = d_lo + (static_cast<double>(ip) + 0.5) * dp;
    double hs = 0.5 * dp;
    for (std::size_t i = 0; i < cosmo.gl32.x.size(); ++i) {
      double d0 = mid + hs * cosmo.gl32.x[i];
      double g = 1.0 + Dz * d0;
      double u = nu - d0;
      if (g <= 0.0 || u <= 0.0) continue;
      // Q0 = G(d0, xi0) * (1 - exp(-2*nu*(nu - d0)/xi0))
      double arg = 2.0 * nu * u / xi0;
      double fac_q = (arg > 700.0) ? 1.0 : -std::expm1(-arg);
      if (fac_q <= 0.0) continue;
      double lw = std::log(hs * cosmo.gl32.w[i]) - 0.5 * d0 * d0 / xi0 + std::log(fac_q);
      double lf1 = std::log(u) - 0.5 * u * u / ds1;
      double lf2 = std::log(u) - 0.5 * u * u / ds2;
      double lg = std::log(g);
      double lnn = lw + 2.0 * lg + lf1 + lf2;
      double lnd1 = lw + lg + lf1;
      double lnd2 = lw + lg + lf2;
      if (lnn > max_ln) max_ln = lnn;
      if (lnd1 > max_ln1) max_ln1 = lnd1;
      if (lnd2 > max_ln2) max_ln2 = lnd2;
      ln_n.push_back(lnn);
      ln_d1.push_back(lnd1);
      ln_d2.push_back(lnd2);
    }
  }
  if (ln_n.empty()) {
    used_nl_domain = false;
    return std::max(-1.0, b1_mw * b2_mw * Dz * Dz * xi0);
  }
  double sn = 0.0, sd1 = 0.0, sd2 = 0.0;
  for (std::size_t k = 0; k < ln_n.size(); ++k) {
    sn += std::exp(ln_n[k] - max_ln);
    sd1 += std::exp(ln_d1[k] - max_ln1);
    sd2 += std::exp(ln_d2[k] - max_ln2);
  }
  // Constant prefactors (2*pi*xi0)^(-1/2) cancel identically between numerator and den1*den2
  // except for one factor of (2*pi*xi0)^(-1/2) that sits inside lw -> restore ln(2*pi*xi0)/2
  double ln_pref = 0.5 * std::log(2.0 * PI * xi0);
  double ln_ratio = (max_ln + std::log(sn)) - (max_ln1 + std::log(sd1)) - (max_ln2 + std::log(sd2)) + ln_pref;
  return std::max(-1.0, std::expm1(std::min(700.0, ln_ratio)));
}

struct DFMNeighborNode {
  double M;
  double wM_dndln_eps;
  double bM;
  double bM_z10;
  double sM_0;
  double r_vir_M;
  double r_wind;
  double r_inner;
  double r_LW;
};

struct DFMNeighborTable {
  double z = 0.0;
  double M4 = 0.0;
  double M_max = 1.0e14;
  double t_rad_Myr = 0.0;
  double t_wind_Myr = 0.0;
  double P_gen_M4 = 0.0;
  double eps_DC = 0.1;
  GLRule gR;
  std::vector<DFMNeighborNode> nodes;
};

DFMNeighborTable build_dfm_neighbor_table(const Cosmology& cosmo, double z, const DFMScenario& sc,
                                          double t_rad_Myr, double t_wind_Myr, double M_max = 1.0e14) {
  DFMNeighborTable tab;
  tab.z = z;
  tab.M4 = cosmo.M_min_Tvir_Msun(1.0e4, z, 1.22);
  tab.M_max = M_max;
  tab.t_rad_Myr = t_rad_Myr;
  tab.t_wind_Myr = t_wind_Myr;
  tab.gR = make_gauss_legendre(24);
  double Dz = cosmo.D_z(z);
  double Dz10 = cosmo.D_z(10.0);

  // Genetic pristine fraction interpolated linearly in log10 between z=10 and z=20
  // (DFM14 Eq. 16 approximation: evaluated at M_4(z)).
  double t_z = std::clamp((z - 10.0) / 10.0, 0.0, 1.5);
  double log_Pgen = std::log10(sc.P_gen_z10) * (1.0 - t_z) + std::log10(sc.P_gen_z20) * t_z;
  tab.P_gen_M4 = std::clamp(std::pow(10.0, log_Pgen), 1.0e-4, 1.0);

  double llo = std::log(tab.M4), lhi = std::log(M_max);
  // Composite Gauss-Legendre (16 sub-intervals x 16-pt = 256 nodes) resolves the
  // steep r_LW(M) > r_inner(M) turn-on cleanly across 6-7 decades in halo mass.
  const int n_pan = 16;
  const double dpan = (lhi - llo) / static_cast<double>(n_pan);
  GLRule gM = make_gauss_legendre(16);
  tab.nodes.reserve(static_cast<std::size_t>(n_pan) * gM.x.size());

  for (int ip = 0; ip < n_pan; ++ip) {
    double a = llo + static_cast<double>(ip) * dpan;
    double b = a + dpan;
    for (std::size_t im = 0; im < gM.x.size(); ++im) {
      double lnM = 0.5 * (b - a) * gM.x[im] + 0.5 * (b + a);
      double wM = 0.5 * (b - a) * gM.w[im];
      double M = std::exp(lnM);
      double sigM = 0.0, jacM = 0.0;
      cosmo.sigma_and_dlnsiginv_dlnM(M, z, sigM, jacM);
      double dndln = (cosmo.rho_m0_Msun_Mpc3 / M) * Cosmology::f_ST(sigM) * jacM;
      double bM = Cosmology::bias_ST(sigM);
      double sM_0 = (sigM / Dz) * (sigM / Dz);
      double bM_z10 = Cosmology::bias_ST(std::sqrt(sM_0) * Dz10);

      double r_vir_M = cosmo.r_vir_kpc(M, z);
      double r_wind = dfm_wind_radius_pkpc(cosmo, M, z, sc.f_star, sc.wind_scale, t_wind_Myr);
      double r_inner = std::max(r_vir_M, r_wind);

      double r_lo = 0.05, r_hi = 2000.0;
      double r_LW = 0.0;
      if (dfm_J21_single(cosmo, M, r_lo, z, sc.f_star, sc.f_esc_LW, t_rad_Myr) >= sc.J_crit) {
        double ra_b = std::log(r_lo), rb_b = std::log(r_hi);
        for (int it = 0; it < 32; ++it) {
          double m = 0.5 * (ra_b + rb_b);
          if (dfm_J21_single(cosmo, M, std::exp(m), z, sc.f_star, sc.f_esc_LW, t_rad_Myr) >= sc.J_crit) ra_b = m;
          else rb_b = m;
        }
        r_LW = std::exp(0.5 * (ra_b + rb_b));
      }
      tab.nodes.push_back({M, wM * tab.eps_DC * dndln, bM, bM_z10, sM_0, r_vir_M, r_wind, r_inner, r_LW});
    }
  }
  return tab;
}

struct DFMCandProb {
  double lam_LW = 0.0;
  double lam_LW_overlap = 0.0;
  double lam_pollute = 0.0;
  double P_LW = 0.0;
  double P_clean_wind = 0.0;
  double P_gen = 0.0;
  double P_cand = 0.0;
};

DFMCandProb eval_dfm_prob_at_mass(const Cosmology& cosmo, const DFMNeighborTable& tab, double M_host,
                                  ClusterModel cmodel = ClusterModel::LINEAR_XI_EXACT) {
  double sigH = 0.0, jacH = 0.0;
  cosmo.sigma_and_dlnsiginv_dlnM(M_host, tab.z, sigH, jacH);
  double bH = Cosmology::bias_ST(sigH);
  double Dz = cosmo.D_z(tab.z);
  double Dz10 = cosmo.D_z(10.0);
  double sH_0 = (sigH / Dz) * (sigH / Dz);
  double bH_z10 = Cosmology::bias_ST(std::sqrt(sH_0) * Dz10);
  double lam_LW = 0.0;
  double lam_LW_ov = 0.0;
  double lam_pol = 0.0;

  for (const auto& nd : tab.nodes) {
    if (nd.r_wind <= nd.r_vir_M && nd.r_LW <= nd.r_inner) continue;
    auto one_plus_xi = [&](double r_pkpc, bool& used_ov) {
      double r_cMpc = r_pkpc * (1.0 + tab.z) / 1000.0;
      double rc_safe = std::max(1.0e-3, r_cMpc);
      used_ov = false;
      switch (cmodel) {
        case ClusterModel::LINEAR_XI_EXACT: {
          double xi0 = cosmo.xi_mm_lin_z0_fast(rc_safe);
          return 1.0 + std::max(-1.0, bH * nd.bM * Dz * Dz * xi0);
        }
        case ClusterModel::ILIEV03_NL_EXACT: {
          double xi0 = cosmo.xi_mm_lin_z0_fast(rc_safe);
          bool in_nl = false;
          double xi_nl = xi_iliev03_nl(cosmo, sH_0, nd.sM_0, xi0, Dz, in_nl);
          used_ov = (!in_nl && xi0 > 0.0);
          return 1.0 + xi_nl;
        }
        case ClusterModel::DFM14_EQ17_RESCALED_LINEAR: {
          double xi0 = cosmo.xi_mm_lin_z0_fast(rc_safe);
          double xi_z10 = bH_z10 * nd.bM_z10 * Dz10 * Dz10 * xi0;
          return 1.0 + std::max(-1.0, xi_z10 * (Dz / Dz10) * (Dz / Dz10));
        }
        case ClusterModel::UNCLUSTERED:
          return 1.0;
        case ClusterModel::OLD_SIGD_NO_ADHOC: {
          double s2r = cosmo.sigma2_z0_fast(rc_safe) * Dz * Dz;
          return 1.0 + bH * nd.bM * std::sqrt(s2r);
        }
        case ClusterModel::SUPERSEDED_REV1_CAP500: {
          double s2r = cosmo.sigma2_z0_fast(rc_safe) * Dz * Dz;
          double xi_old = bH * nd.bM * std::sqrt(s2r);
          return 1.0 + std::min(500.0, xi_old * (1.0 + std::pow(0.05 / rc_safe, 0.9)));
        }
      }
      return 1.0;
    };
    if (nd.r_wind > nd.r_vir_M) {
      double ra = std::log(nd.r_vir_M), rb = std::log(nd.r_wind);
      double v_pol = 0.0;
      for (std::size_t ir = 0; ir < tab.gR.x.size(); ++ir) {
        double lr = 0.5 * (rb - ra) * tab.gR.x[ir] + 0.5 * (rb + ra);
        double wr = 0.5 * (rb - ra) * tab.gR.w[ir];
        double rp = std::exp(lr);
        double rc = rp * (1.0 + tab.z) / 1000.0;
        bool ov_dum = false;
        v_pol += wr * (4.0 * PI * rc * rc * rc) * one_plus_xi(rp, ov_dum);
      }
      lam_pol += nd.wM_dndln_eps * v_pol;
    }
    if (nd.r_LW > nd.r_inner) {
      double ra = std::log(nd.r_inner), rb = std::log(nd.r_LW);
      double v_lw = 0.0;
      double v_lw_ov = 0.0;
      for (std::size_t ir = 0; ir < tab.gR.x.size(); ++ir) {
        double lr = 0.5 * (rb - ra) * tab.gR.x[ir] + 0.5 * (rb + ra);
        double wr = 0.5 * (rb - ra) * tab.gR.w[ir];
        double rp = std::exp(lr);
        double rc = rp * (1.0 + tab.z) / 1000.0;
        bool ov = false;
        double term = wr * (4.0 * PI * rc * rc * rc) * one_plus_xi(rp, ov);
        v_lw += term;
        if (ov) v_lw_ov += term;
      }
      lam_LW += nd.wM_dndln_eps * v_lw;
      lam_LW_ov += nd.wM_dndln_eps * v_lw_ov;
    }
  }
  DFMCandProb out;
  out.lam_LW = lam_LW;
  out.lam_LW_overlap = lam_LW_ov;
  out.lam_pollute = lam_pol;
  out.P_LW = -std::expm1(-lam_LW);
  out.P_clean_wind = std::exp(-lam_pol);
  out.P_gen = tab.P_gen_M4;
  out.P_cand = out.P_LW * out.P_clean_wind * out.P_gen;
  return out;
}

struct DFMResult {
  double M4_Msun = 0.0;
  double t_rad_Myr = 0.0;
  double t_wind_Myr = 0.0;
  double n_ACH_ST = 0.0;
  double lam_LW_M4 = 0.0;
  double lam_pollute_M4 = 0.0;
  double P_LW_M4 = 0.0;
  double P_clean_wind_M4 = 0.0;
  double P_gen_M4 = 0.0;
  double overlap_frac_M4 = 0.0;
  double n_cand_eq16_M4_cMpc3 = 0.0;  // DFM14 Eq.(16) single-mass approx at M4
  double n_cand_snapshot_cMpc3 = 0.0; // DFM14 Eq.(15) mass-integrated candidate snapshot
};

DFMResult eval_dfm_redshift(const Cosmology& cosmo, double z, const DFMScenario& sc,
                            double t_rad_Myr, double t_wind_Myr, double M_max = 1.0e14,
                            ClusterModel cmodel = ClusterModel::LINEAR_XI_EXACT) {
  DFMNeighborTable tab = build_dfm_neighbor_table(cosmo, z, sc, t_rad_Myr, t_wind_Myr, M_max);
  DFMResult out;
  out.M4_Msun = tab.M4;
  out.t_rad_Myr = t_rad_Myr;
  out.t_wind_Myr = t_wind_Myr;
  out.n_ACH_ST = cosmo.integrate_number_density(tab.M4, M_max, z, "ST", 64);

  DFMCandProb p4 = eval_dfm_prob_at_mass(cosmo, tab, tab.M4, cmodel);
  out.lam_LW_M4 = p4.lam_LW;
  out.lam_pollute_M4 = p4.lam_pollute;
  out.P_LW_M4 = p4.P_LW;
  out.P_clean_wind_M4 = p4.P_clean_wind;
  out.P_gen_M4 = p4.P_gen;
  out.overlap_frac_M4 = (p4.lam_LW > 0.0) ? (p4.lam_LW_overlap / p4.lam_LW) : 0.0;
  out.n_cand_eq16_M4_cMpc3 = out.n_ACH_ST * p4.P_cand;

  // Mass-integrated candidate snapshot (DFM14 Eq.15, with P_gen approximated at M4)
  double llo = std::log(tab.M4), lhi = std::log(M_max);
  GLRule gH = make_gauss_legendre(40);
  double n_int = 0.0;
  for (std::size_t ih = 0; ih < gH.x.size(); ++ih) {
    double lnM = 0.5 * (lhi - llo) * gH.x[ih] + 0.5 * (lhi + llo);
    double wM = 0.5 * (lhi - llo) * gH.w[ih];
    double Mh = std::exp(lnM);
    DFMCandProb ph = eval_dfm_prob_at_mass(cosmo, tab, Mh, cmodel);
    n_int += wM * cosmo.dndlnM(Mh, z, "ST") * ph.P_cand;
  }
  out.n_cand_snapshot_cMpc3 = n_int;
  return out;
}

// Conditional capped seed-mass illustrations in 20 bins (0.2 dex from 10^3 to 10^7 M_sun).
// Deterministic Gauss-Legendre(40) over halo mass M_h in [M4, 1e10 Msun] and 61-point
// uniform normal quadrature on g in [-4.5, 4.5] representing Bullock+2001 lognormal spin
// (lambda_0 = 0.035, sigma_ln = 0.5).
// Conditional on: assumed hot collapse track T_eq(10^4 cm^-3), f_acc, t_KH = 2 Myr,
// and spin-inflow mapping. Supports weighting by either ST HMF * P_cand(M_h, z) or ST HMF alone.
struct SeedMassDist {
  std::array<double, 20> hist{}; // normalized probability density per 0.2 dex bin
  bool has_nonzero_weight = false;
  double total_weight_cMpc3 = 0.0;
  double frac_1e4_1e6 = 0.0;
  double frac_below_1e4 = 0.0;
  double frac_above_1e6 = 0.0;
  double median_log10M = 0.0;
  double p16_log10M = 0.0;
  double p84_log10M = 0.0;
};

double haemmerle_M_GR_cap(double Mdot_Msun_yr) {
  // Haemmerle (2021) arXiv:2010.08229v1 Table 1 (Z=0):
  // Mdot=1 -> 2.29e5, 10 -> 4.37e5, 100 -> >4.25e5, 1000 -> >5.25e5 Msun
  // Smooth physical interpolation capping spherical SMS at ~5.5e5 Msun
  if (Mdot_Msun_yr < 0.04) return 1.0e3; // UV ionization feedback truncates accretion (Hosokawa+13)
  double lm = std::log10(Mdot_Msun_yr);
  double val = 2.29e5 * std::pow(10.0, 0.28 * lm);
  return std::min(5.5e5, val);
}

SeedMassDist compute_seed_mass_dist(const Cosmology& cosmo, double z, double T_eq, double f_acc,
                                    bool use_gr_cap, const DFMNeighborTable* cand_tab = nullptr) {
  // 61-point symmetric uniform quadrature on standard normal variable g in [-4.5, 4.5]
  constexpr int NG = 61;
  double dg = 9.0 / (NG - 1);
  double M4 = cosmo.M_min_Tvir_Msun(1.0e4, z, 1.22);
  double llo = std::log(M4), lhi = std::log(1.0e10);
  GLRule gM = make_gauss_legendre(40);

  double mu = 1.22;
  double cs_eq = std::sqrt((5.0 / 3.0) * K_B * T_eq / (mu * M_H));
  double Mdot_base = f_acc * cs_eq * cs_eq * cs_eq / G_CGS / (M_SUN / YR_S);
  double t_KH_yr = 2.0e6; // typical SMS accretion window prior to collapse / feedback (Myr scale)
  double f_b = cosmo.Ob / cosmo.Om;

  SeedMassDist dist;
  double w_tot = 0.0;
  for (std::size_t im = 0; im < gM.x.size(); ++im) {
    double lnM = 0.5 * (lhi - llo) * gM.x[im] + 0.5 * (lhi + llo);
    double wM = 0.5 * (lhi - llo) * gM.w[im];
    double Mh = std::exp(lnM);
    double P_cand = cand_tab ? eval_dfm_prob_at_mass(cosmo, *cand_tab, Mh).P_cand : 1.0;
    double wt_M = wM * cosmo.dndlnM(Mh, z, "ST") * P_cand;
    if (wt_M <= 0.0) continue;
    double T_vir = cosmo.T_vir_K(Mh, z, mu);
    // Inflow rate scales weakly with (T_vir / T_eq)^(1/2) modulated by angular momentum spin
    double Mdot_h = Mdot_base * std::pow(T_vir / 1.0e4, 0.5);

    for (int ig = 0; ig < NG; ++ig) {
      double g = -4.5 + ig * dg;
      double wg = std::exp(-0.5 * g * g) / std::sqrt(2.0 * PI) * dg;
      // Halo spin modulation (lower spin -> higher compact inflow; Bullock+01 sigma_ln = 0.5)
      double Mdot = Mdot_h * std::exp(-0.55 * g);
      // Core gas supply limit: Lodato & Natarajan (2006) efficiency scales inversely with spin
      double eps_col = std::clamp(0.03 * std::exp(-0.65 * g), 1.0e-4, 0.2);
      double M_supply = f_b * eps_col * Mh;
      double M_acc = Mdot * t_KH_yr;
      double M_seed = std::min(M_supply, M_acc);
      if (use_gr_cap) {
        double M_gr = haemmerle_M_GR_cap(Mdot);
        M_seed = std::min(M_seed, M_gr);
      }
      double logM = std::log10(std::max(1.0, M_seed));
      int bin = std::clamp(static_cast<int>(std::floor((logM - 3.0) / 0.2)), 0, 19);
      double w = wt_M * wg;
      dist.hist[static_cast<std::size_t>(bin)] += w;
      w_tot += w;
      if (logM < 4.0) dist.frac_below_1e4 += w;
      else if (logM <= 6.0) dist.frac_1e4_1e6 += w;
      else dist.frac_above_1e6 += w;
    }
  }
  dist.total_weight_cMpc3 = w_tot;
  if (w_tot > 0.0) {
    dist.has_nonzero_weight = true;
    for (int k = 0; k < 20; ++k) dist.hist[static_cast<std::size_t>(k)] /= w_tot;
    dist.frac_below_1e4 /= w_tot;
    dist.frac_1e4_1e6 /= w_tot;
    dist.frac_above_1e6 /= w_tot;

    auto quantile = [&](double q) {
      double c = 0.0;
      for (int k = 0; k < 20; ++k) {
        double p = dist.hist[static_cast<std::size_t>(k)];
        if (c + p >= q && p > 0.0) {
          double frac = (q - c) / p;
          return 3.0 + 0.2 * (k + frac);
        }
        c += p;
      }
      return 7.0;
    };
    dist.p16_log10M = quantile(0.16);
    dist.median_log10M = quantile(0.50);
    dist.p84_log10M = quantile(0.84);
  }
  return dist;
}

struct RefinementSummary {
  double j_004 = 0.0;
  double j_002 = 0.0;
  double j_001 = 0.0;
  double j_0005 = 0.0;
  bool monotone = false;
  double p_obs = 0.0;
  bool p_obs_valid = false;
  double j_rich_p1 = 0.0;
  double safety_factor = 3.0;
  double u_gci = 0.0;
  double band_lo = 0.0;
  double band_hi = 0.0;
  double env_lo = 0.0;
  double env_hi = 0.0;
  double rel_uncert = 0.0;
};

RefinementSummary eval_jcrit_refinement(const ChemConfig& base_cfg, double T_thresh = 3500.0) {
  auto run_d = [&](double dl) {
    ChemConfig c = base_cfg;
    c.dln_n = dl;
    return find_J_crit(c, T_thresh);
  };
  RefinementSummary s;
  s.j_004 = run_d(0.04);
  s.j_002 = run_d(0.02);
  s.j_001 = run_d(0.01);
  s.j_0005 = run_d(0.005);
  s.env_lo = std::min({s.j_004, s.j_002, s.j_001, s.j_0005});
  s.env_hi = std::max({s.j_004, s.j_002, s.j_001, s.j_0005});

  double d21 = s.j_002 - s.j_001;
  double d10 = s.j_001 - s.j_0005;
  s.j_rich_p1 = 2.0 * s.j_0005 - s.j_001;
  if (d21 * d10 > 0.0 && std::abs(d10) > 0.0) {
    double ratio = std::abs(d21) / std::abs(d10);
    s.p_obs = std::log2(ratio);
    s.p_obs_valid = true;
    s.monotone = (ratio > 1.0);
    if (s.monotone) {
      double p_use = std::clamp(s.p_obs, 0.8, 2.0);
      s.safety_factor = (s.p_obs >= 0.7 && s.p_obs <= 1.3) ? 1.25 : 3.0;
      s.u_gci = s.safety_factor * std::abs(d10) / (std::pow(2.0, p_use) - 1.0);
    } else {
      s.safety_factor = 3.0;
      s.u_gci = 3.0 * std::max(std::abs(d10), std::abs(d21));
    }
  } else {
    s.p_obs_valid = false;
    s.monotone = false;
    s.safety_factor = 3.0;
    s.u_gci = 3.0 * std::max(std::abs(d10), std::abs(d21));
  }
  s.band_lo = std::max(0.0, s.j_0005 - s.u_gci);
  s.band_hi = s.j_0005 + s.u_gci;
  s.rel_uncert = (s.j_0005 > 0.0) ? (s.u_gci / s.j_0005) : 0.0;
  return s;
}

std::string fmt(double v, int prec = 8) {
  std::ostringstream o;
  o << std::setprecision(prec) << v;
  return o.str();
}

} // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "Usage: dcbh_solver <output.json>\n";
    return 2;
  }
  const std::string out_path = argv[1];
  Cosmology cosmo;

  std::ostringstream j;
  j << std::setprecision(10);
  j << "{\n";
  j << "  \"schema\": \"pc-4037-dcbh-solver/3\",\n";

  // ---- 1. Cosmology ----
  double sig8_check = 0.0, jac8 = 0.0;
  cosmo.sigma_and_dlnsiginv_dlnM(
      (4.0 * PI / 3.0) * std::pow(8.0 / cosmo.h, 3.0) * cosmo.rho_m0_Msun_Mpc3, 0.0, sig8_check, jac8);
  double t0_Gyr = cosmo.cosmic_time_s(0.0) / (1.0e9 * YR_S);
  // Numerical HMF mass-conservation sum rule over [1e-4, 1e16] M_sun at z=0
  auto mass_moment = [&](const std::string& model, double m_lo) {
    double llo = std::log(m_lo), lhi = std::log(1.0e16);
    GLRule g = make_gauss_legendre(128);
    double sum = 0.0;
    for (std::size_t i = 0; i < g.x.size(); ++i) {
      double lnM = 0.5 * (lhi - llo) * g.x[i] + 0.5 * (lhi + llo);
      double M = std::exp(lnM);
      sum += g.w[i] * (M / cosmo.rho_m0_Msun_Mpc3) * cosmo.dndlnM(M, 0.0, model);
    }
    return 0.5 * (lhi - llo) * sum;
  };
  double mc_PS = mass_moment("PS", 1.0e2);
  double mc_ST = mass_moment("ST", 1.0e2);
  double mc_PS_full = mass_moment("PS", 1.0e-6);
  double mc_ST_full = mass_moment("ST", 1.0e-6);

  j << "  \"cosmology\": {\n";
  j << "    \"source\": \"Planck 2018 VI Table 2 (Plik TT,TE,EE+lowE+lensing, arXiv:1807.06209v4)\",\n";
  j << "    \"h\": " << cosmo.h << ",\n";
  j << "    \"omega_b\": " << cosmo.omega_b << ",\n";
  j << "    \"omega_c\": " << cosmo.omega_c << ",\n";
  j << "    \"omega_nu\": " << cosmo.omega_nu << ",\n";
  j << "    \"Omega_m\": " << cosmo.Om << ",\n";
  j << "    \"Omega_b\": " << cosmo.Ob << ",\n";
  j << "    \"Omega_L\": " << cosmo.Ol << ",\n";
  j << "    \"n_s\": " << cosmo.n_s << ",\n";
  j << "    \"sigma_8_target\": " << cosmo.sigma_8 << ",\n";
  j << "    \"sigma_8_check\": " << sig8_check << ",\n";
  j << "    \"age_Gyr\": " << t0_Gyr << ",\n";
  j << "    \"z_eq\": " << cosmo.z_eq << ",\n";
  j << "    \"k_eq_Mpc_inv\": " << cosmo.k_eq << ",\n";
  j << "    \"z_d\": " << cosmo.z_d << ",\n";
  j << "    \"s_sound_Mpc\": " << cosmo.s_sound << ",\n";
  j << "    \"k_silk_Mpc_inv\": " << cosmo.k_silk << ",\n";
  j << "    \"rho_m0_Msun_Mpc3\": " << cosmo.rho_m0_Msun_Mpc3 << ",\n";
  j << "    \"hmf_mass_fraction_1e2_1e16_PS\": " << mc_PS << ",\n";
  j << "    \"hmf_mass_fraction_1e2_1e16_ST\": " << mc_ST << ",\n";
  j << "    \"hmf_mass_fraction_1em6_1e16_PS\": " << mc_PS_full << ",\n";
  j << "    \"hmf_mass_fraction_1em6_1e16_ST\": " << mc_ST_full << "\n";
  j << "  },\n";

  // ---- 2. HMF Redshift Grid & Baryon Streaming ----
  const std::vector<double> z_grid = {6, 8, 10, 12, 14, 15, 16, 18, 20, 22, 25, 30};
  j << "  \"hmf_redshift_grid\": [\n";
  for (std::size_t i = 0; i < z_grid.size(); ++i) {
    double z = z_grid[i];
    double M4 = cosmo.M_min_Tvir_Msun(1.0e4, z, 1.22);
    double M8k = cosmo.M_min_Tvir_Msun(8.0e3, z, 1.22);
    double n_PS = cosmo.integrate_number_density(M4, 1.0e11, z, "PS", 48);
    double n_ST = cosmo.integrate_number_density(M4, 1.0e11, z, "ST", 48);
    double n_Tk = cosmo.integrate_number_density(M4, 1.0e11, z, "Tinker08", 48);
    double n_ST_leg = cosmo.integrate_number_density(1.0e7, 1.0e9, z, "ST", 48);
    j << "    {\"z\": " << z
      << ", \"H_kms_Mpc\": " << cosmo.H_cgs(z) * MPC_CM / 1.0e5
      << ", \"t_Myr\": " << cosmo.cosmic_time_s(z) / (1.0e6 * YR_S)
      << ", \"D_z\": " << cosmo.D_z(z)
      << ", \"Delta_c\": " << cosmo.Delta_c(z)
      << ", \"M_min_1e4K_Msun\": " << M4
      << ", \"M_min_8e3K_Msun\": " << M8k
      << ", \"n_ACH_PS_cMpc3\": " << n_PS
      << ", \"n_ACH_ST_cMpc3\": " << n_ST
      << ", \"n_ACH_Tinker08_cMpc3\": " << n_Tk
      << ", \"n_1e7_1e9_ST_cMpc3\": " << n_ST_leg
      << "}" << (i + 1 < z_grid.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // Baryon streaming velocity v_bc shift (Fialkov et al. 2012: V_cool^2 = V_0^2 + (alpha_bc * v_bc)^2, alpha_bc ~ 4.0)
  j << "  \"baryon_streaming_vbc\": [\n";
  const std::vector<double> z_str = {10.0, 15.0, 20.0};
  const std::vector<double> sig_fac = {0.0, 1.0, 2.0, 3.0};
  bool first_s = true;
  for (double z : z_str) {
    double vbc_rms_kms = 30.0 * (1.0 + z) / 1000.0; // rms streaming at z
    double M_mh0 = cosmo.M_min_Tvir_Msun(1.0e3, z, 1.22);
    double M_ac0 = cosmo.M_min_Tvir_Msun(1.0e4, z, 1.22);
    double V_mh0 = cosmo.V_c_kms(M_mh0, z);
    double V_ac0 = cosmo.V_c_kms(M_ac0, z);
    for (double sf : sig_fac) {
      double vbc = sf * vbc_rms_kms;
      double V_mh = std::sqrt(V_mh0 * V_mh0 + std::pow(4.0 * vbc, 2.0));
      double V_ac = std::sqrt(V_ac0 * V_ac0 + std::pow(4.0 * vbc, 2.0));
      // M ~ V_c^3 at fixed z
      double M_mh = M_mh0 * std::pow(V_mh / V_mh0, 3.0);
      double M_ac = M_ac0 * std::pow(V_ac / V_ac0, 3.0);
      if (!first_s) j << ",\n";
      first_s = false;
      j << "    {\"z\": " << z << ", \"vbc_sigma\": " << sf
        << ", \"vbc_kms\": " << vbc
        << ", \"M_min_H2_Msun\": " << M_mh
        << ", \"M_min_H2_ratio\": " << (M_mh / M_mh0)
        << ", \"M_min_ACH_Msun\": " << M_ac
        << ", \"M_min_ACH_ratio\": " << (M_ac / M_ac0) << "}";
    }
  }
  j << "\n  ],\n";

  // ---- 3. Four-Level Refinement Study, Hot/Cold Audit & Representative Collapse Tracks ----
  ChemConfig c_conv;
  c_conv.z = 15.0; c_conv.spec = Spectrum::BB_1E5; c_conv.shield = ShieldModel::WHB11; c_conv.dln_n = 0.02;
  RefinementSummary ref_bb1e5_whb11 = eval_jcrit_refinement(c_conv, 3500.0);
  double jc_02 = ref_bb1e5_whb11.j_002;
  double jc_01 = ref_bb1e5_whb11.j_001;
  c_conv.J21 = 3.0e4; c_conv.dln_n = 0.02;
  CollapseResult r_02 = run_one_zone(c_conv, false);
  c_conv.dln_n = 0.01;
  CollapseResult r_01 = run_one_zone(c_conv, false);
  c_conv.dln_n = 0.005;
  CollapseResult r_005 = run_one_zone(c_conv, false);

  j << "  \"one_zone_convergence\": {\n";
  j << "    \"Jcrit_BB1e5_WHB11_dln004\": " << ref_bb1e5_whb11.j_004 << ",\n";
  j << "    \"Jcrit_BB1e5_WHB11_dln002\": " << jc_02 << ",\n";
  j << "    \"Jcrit_BB1e5_WHB11_dln001\": " << jc_01 << ",\n";
  j << "    \"Jcrit_BB1e5_WHB11_dln0005\": " << ref_bb1e5_whb11.j_0005 << ",\n";
  j << "    \"Jcrit_rel_diff\": " << std::abs(jc_02 - jc_01) / std::max(1.0e-12, jc_01) << ",\n";
  j << "    \"Jcrit_fine_rel_diff\": " << std::abs(jc_01 - ref_bb1e5_whb11.j_0005) / std::max(1.0e-12, ref_bb1e5_whb11.j_0005) << ",\n";
  j << "    \"Jcrit_GCI_uncert\": " << ref_bb1e5_whb11.u_gci << ",\n";
  j << "    \"Jcrit_band_lo\": " << ref_bb1e5_whb11.band_lo << ",\n";
  j << "    \"Jcrit_band_hi\": " << ref_bb1e5_whb11.band_hi << ",\n";
  j << "    \"T_1e4_dln002\": " << r_02.T_at_1e4 << ",\n";
  j << "    \"T_1e4_dln001\": " << r_01.T_at_1e4 << ",\n";
  j << "    \"T_1e4_dln0005\": " << r_005.T_at_1e4 << ",\n";
  j << "    \"T_1e4_rel_diff\": " << std::abs(r_02.T_at_1e4 - r_01.T_at_1e4) / r_01.T_at_1e4 << ",\n";
  j << "    \"T_1e4_fine_rel_diff\": " << std::abs(r_01.T_at_1e4 - r_005.T_at_1e4) / r_005.T_at_1e4 << "\n";
  j << "  },\n";

  auto spec_name = [](Spectrum s) -> std::string {
    switch (s) {
      case Spectrum::BB_1E4: return "BB_1e4";
      case Spectrum::BB_3E4: return "BB_3e4";
      case Spectrum::BB_1E5: return "BB_1e5";
      case Spectrum::FLAT:   return "FLAT";
    }
    return "UNK";
  };
  auto sh_name = [](ShieldModel m) -> std::string {
    switch (m) {
      case ShieldModel::WHB11:      return "WHB11";
      case ShieldModel::DB96:       return "DB96";
      case ShieldModel::LEGACY_075: return "LEGACY_075";
      case ShieldModel::NONE:       return "NONE";
    }
    return "UNK";
  };

  // Multi-level refinement uncertainty ranges across spectra and shielding models
  struct RefCase { Spectrum sp; ShieldModel sm; };
  std::vector<RefCase> ref_cases = {
    {Spectrum::BB_1E4, ShieldModel::WHB11},
    {Spectrum::BB_3E4, ShieldModel::WHB11},
    {Spectrum::BB_1E5, ShieldModel::WHB11},
    {Spectrum::FLAT,   ShieldModel::WHB11},
    {Spectrum::BB_1E5, ShieldModel::DB96},
    {Spectrum::BB_1E5, ShieldModel::LEGACY_075},
    {Spectrum::BB_1E5, ShieldModel::NONE}
  };
  j << "  \"j_crit_refinement_study\": [\n";
  for (std::size_t ir = 0; ir < ref_cases.size(); ++ir) {
    ChemConfig rc;
    rc.z = 15.0; rc.spec = ref_cases[ir].sp; rc.shield = ref_cases[ir].sm;
    RefinementSummary rs = (ref_cases[ir].sp == Spectrum::BB_1E5 && ref_cases[ir].sm == ShieldModel::WHB11)
                           ? ref_bb1e5_whb11 : eval_jcrit_refinement(rc, 3500.0);
    j << "    {\"spectrum\": \"" << spec_name(rc.spec)
      << "\", \"shielding\": \"" << sh_name(rc.shield)
      << "\", \"J_dln004\": " << rs.j_004
      << ", \"J_dln002\": " << rs.j_002
      << ", \"J_dln001\": " << rs.j_001
      << ", \"J_dln0005\": " << rs.j_0005
      << ", \"monotone_converging\": " << (rs.monotone ? "true" : "false")
      << ", \"p_obs\": " << (rs.p_obs_valid ? fmt(rs.p_obs, 6) : "null")
      << ", \"J_rich_p1\": " << rs.j_rich_p1
      << ", \"safety_factor\": " << rs.safety_factor
      << ", \"U_GCI\": " << rs.u_gci
      << ", \"band_lo\": " << rs.band_lo
      << ", \"band_hi\": " << rs.band_hi
      << ", \"env_lo\": " << rs.env_lo
      << ", \"env_hi\": " << rs.env_hi
      << ", \"rel_uncert\": " << rs.rel_uncert
      << "}" << (ir + 1 < ref_cases.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // Representative tracks for BB_1E5 + WHB11 at z=15 (plus refinement-bracket stability check)
  j << "  \"collapse_tracks\": [\n";
  std::vector<std::pair<std::string, double>> track_specs = {
    {"subcritical_J1", 1.0},
    {"below_crit_0p8Jc", 0.8 * jc_02},
    {"above_crit_1p2Jc", 1.2 * jc_02},
    {"supercritical_J3e4", 3.0e4}
  };
  for (std::size_t it = 0; it < track_specs.size(); ++it) {
    ChemConfig ct;
    ct.z = 15.0; ct.spec = Spectrum::BB_1E5; ct.shield = ShieldModel::WHB11;
    ct.J21 = track_specs[it].second;
    CollapseResult tr = run_one_zone(ct, true);
    j << "    {\"label\": \"" << track_specs[it].first
      << "\", \"J21\": " << ct.J21
      << ", \"min_T_highn\": " << tr.min_T_highn
      << ", \"T_at_1e4\": " << tr.T_at_1e4
      << ", \"xH2_at_1e4\": " << tr.xH2_at_1e4
      << ", \"xe_at_1e4\": " << tr.xe_at_1e4
      << ", \"gamma_eff_min\": " << tr.gamma_eff_min
      << ", \"Mdot_Shu_at_1e4\": " << tr.Mdot_Shu_at_1e4
      << ", \"atomic_cooling_hot\": " << (tr.atomic_cooling_hot ? "true" : "false")
      << ", \"points\": [";
    for (std::size_t ip = 0; ip < tr.track.size(); ++ip) {
      const auto& p = tr.track[ip];
      j << "{\"n\":" << fmt(p.n_H, 5) << ",\"T\":" << fmt(p.T, 5)
        << ",\"xe\":" << fmt(p.x_e, 4) << ",\"xH2\":" << fmt(p.x_H2, 4)
        << ",\"geff\":" << fmt(p.gamma_eff, 4) << ",\"s\":" << fmt(p.s_norm, 5)
        << ",\"MJ\":" << fmt(p.M_J_Msun, 5) << ",\"MBE\":" << fmt(p.M_BE_Msun, 5)
        << ",\"Mdot\":" << fmt(p.Mdot_Shu, 4) << "}"
        << (ip + 1 < tr.track.size() ? "," : "");
    }
    j << "]}" << (it + 1 < track_specs.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // Hot/cold classification stability across dln_n in {0.04, 0.02, 0.01, 0.005}
  const std::vector<double> dln_levels = {0.04, 0.02, 0.01, 0.005};
  std::vector<std::pair<std::string, double>> hc_specs = track_specs;
  hc_specs.push_back({"below_GCI_band_lo", ref_bb1e5_whb11.band_lo});
  hc_specs.push_back({"at_dln002_Jcrit", ref_bb1e5_whb11.j_002});
  hc_specs.push_back({"at_finest_GCI_band_hi", ref_bb1e5_whb11.band_hi});
  j << "  \"hot_cold_refinement_audit\": [\n";
  for (std::size_t it = 0; it < hc_specs.size(); ++it) {
    double minT_lo = 1.0e9, minT_hi = 0.0;
    std::vector<bool> h35, h50;
    for (double dl : dln_levels) {
      ChemConfig ct;
      ct.z = 15.0; ct.spec = Spectrum::BB_1E5; ct.shield = ShieldModel::WHB11;
      ct.J21 = hc_specs[it].second; ct.dln_n = dl;
      CollapseResult r = run_one_zone(ct, false);
      minT_lo = std::min(minT_lo, r.min_T_highn);
      minT_hi = std::max(minT_hi, r.min_T_highn);
      h35.push_back(r.atomic_cooling_hot);
      h50.push_back(r.strict_hot_5000);
    }
    bool stable35 = std::all_of(h35.begin(), h35.end(), [&](bool v) { return v == h35[0]; });
    bool stable50 = std::all_of(h50.begin(), h50.end(), [&](bool v) { return v == h50[0]; });
    j << "    {\"label\": \"" << hc_specs[it].first
      << "\", \"J21\": " << hc_specs[it].second
      << ", \"min_T_across_levels_lo\": " << minT_lo
      << ", \"min_T_across_levels_hi\": " << minT_hi
      << ", \"hot_3500K_levels\": [";
    for (std::size_t k = 0; k < h35.size(); ++k) j << (h35[k] ? "true" : "false") << (k + 1 < h35.size() ? "," : "");
    j << "], \"hot_5000K_levels\": [";
    for (std::size_t k = 0; k < h50.size(); ++k) j << (h50[k] ? "true" : "false") << (k + 1 < h50.size() ? "," : "");
    j << "], \"stable_3500K\": " << (stable35 ? "true" : "false")
      << ", \"stable_5000K\": " << (stable50 ? "true" : "false")
      << "}" << (it + 1 < hc_specs.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // ---- 4. J_crit Matrix (Spectra x Shielding Models x Criterion) ----

  j << "  \"j_crit_matrix\": [\n";
  bool first_jc = true;
  for (Spectrum sp : {Spectrum::BB_1E4, Spectrum::BB_3E4, Spectrum::BB_1E5, Spectrum::FLAT}) {
    for (ShieldModel sm : {ShieldModel::WHB11, ShieldModel::DB96, ShieldModel::LEGACY_075, ShieldModel::NONE}) {
      ChemConfig c;
      c.z = 15.0; c.spec = sp; c.shield = sm;
      double jc35 = find_J_crit(c, 3500.0);
      double jc50 = find_J_crit(c, 5000.0);
      // Also compare SBH10 col_factor = 0.5 vs WHB17 col_factor = 0.25
      c.col_factor = 0.5;
      double jc35_cf05 = find_J_crit(c, 3500.0);
      if (!first_jc) j << ",\n";
      first_jc = false;
      j << "    {\"spectrum\": \"" << spec_name(sp)
        << "\", \"shielding\": \"" << sh_name(sm)
        << "\", \"J_crit_3500K_cf025\": " << jc35
        << ", \"J_crit_5000K_cf025\": " << jc50
        << ", \"J_crit_3500K_cf050\": " << jc35_cf05 << "}";
    }
  }
  j << "\n  ],\n";

  // Redshift sensitivity of J_crit (CMB Compton)
  j << "  \"j_crit_redshift_sensitivity\": [\n";
  const std::vector<double> z_jc = {10.0, 15.0, 20.0, 30.0};
  for (std::size_t i = 0; i < z_jc.size(); ++i) {
    ChemConfig c;
    c.z = z_jc[i]; c.spec = Spectrum::BB_1E5; c.shield = ShieldModel::WHB11;
    double jc = find_J_crit(c, 3500.0);
    j << "    {\"z\": " << z_jc[i] << ", \"J_crit_BB1e5_WHB11\": " << jc << "}"
      << (i + 1 < z_jc.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // ---- 5. Spectrum-independent critical curve (k_LW, k_H-) (model comparison vs WHB17 Eq.8) ----
  const std::vector<double> kHm_grid = {
    0.0, 1.0e-8, 3.0e-8, 1.0e-7, 3.0e-7, 1.0e-6, 1.6e-6, 2.0e-6, 3.0e-6, 5.0e-6, 1.0e-5, 3.0e-5
  };
  double klw0_04 = 0.0, klw0_02 = 0.0, klw0_01 = 0.0, klw0_005 = 0.0;
  {
    ChemConfig cr; cr.z = 15.0; cr.shield = ShieldModel::WHB11; cr.col_factor = 0.25;
    cr.dln_n = 0.04;  klw0_04 = find_kLW_crit(cr, 0.0, 3500.0);
    cr.dln_n = 0.02;  klw0_02 = find_kLW_crit(cr, 0.0, 3500.0);
    cr.dln_n = 0.01;  klw0_01 = find_kLW_crit(cr, 0.0, 3500.0);
    cr.dln_n = 0.005; klw0_005 = find_kLW_crit(cr, 0.0, 3500.0);
  }
  j << "  \"critical_curve_kLW_kHm\": [\n";
  for (std::size_t i = 0; i < kHm_grid.size(); ++i) {
    double khm = kHm_grid[i];
    ChemConfig c;
    c.z = 15.0; c.shield = ShieldModel::WHB11; c.col_factor = 0.25;
    double klw_num = (i == 0) ? klw0_02 : find_kLW_crit(c, khm, 3500.0);
    // WHB17 Eq.(8): 10^(-9.05) / (1 + kHm/1.6e-6)^0.3 * exp(-0.95 * kHm / 1.6e-6)
    double klw_whb17 = std::pow(10.0, -9.05) / std::pow(1.0 + khm / 1.6e-6, 0.3)
                       * std::exp(-0.95 * khm / 1.6e-6);
    j << "    {\"k_Hm_s_inv\": " << khm
      << ", \"k_LW_crit_numerical\": " << klw_num
      << ", \"k_LW_crit_WHB17_eq8\": " << klw_whb17
      << ", \"ratio_num_over_WHB17\": " << (klw_whb17 > 0.0 ? klw_num / klw_whb17 : 0.0)
      << "}" << (i + 1 < kHm_grid.size() ? "," : "") << "\n";
  }
  j << "  ],\n";
  {
    double klw_whb0 = std::pow(10.0, -9.05);
    double d10 = std::abs(klw0_01 - klw0_005);
    double d21 = std::abs(klw0_02 - klw0_01);
    double u_klw0 = (d21 > d10 && (klw0_02 - klw0_01) * (klw0_01 - klw0_005) > 0.0)
                    ? (1.25 * d10) : (3.0 * std::max(d10, d21));
    j << "  \"whb17_model_comparison\": {\n";
    j << "    \"k_LW_crit_kHm0_dln004\": " << klw0_04 << ",\n";
    j << "    \"k_LW_crit_kHm0_dln002\": " << klw0_02 << ",\n";
    j << "    \"k_LW_crit_kHm0_dln001\": " << klw0_01 << ",\n";
    j << "    \"k_LW_crit_kHm0_dln0005\": " << klw0_005 << ",\n";
    j << "    \"k_LW_crit_kHm0_WHB17_eq8\": " << klw_whb0 << ",\n";
    j << "    \"ratio_dln002\": " << (klw0_02 / klw_whb0) << ",\n";
    j << "    \"ratio_dln0005\": " << (klw0_005 / klw_whb0) << ",\n";
    j << "    \"ratio_band_lo\": " << (std::max(0.0, klw0_005 - u_klw0) / klw_whb0) << ",\n";
    j << "    \"ratio_band_hi\": " << ((klw0_005 + u_klw0) / klw_whb0) << ",\n";
    j << "    \"interpretation\": \"Model-to-model comparison between distinct one-zone setups (not an isolated test of a single chemistry-rate update): WHB17 differs simultaneously in species (9 incl. He/He+/He++ vs H+neutral-He), collapse background (top-hat DM z_ta=17 vs gas-only free-fall), integrator (lsodar vs exponential-Euler splitting), and rate/cooling prescriptions (Kreckel+10, Stenrup+09, Lenzuni+91, Glover 2015a/b vs SBH10 Appendix A, Galli & Palla 1998, Ripamonti & Abel 2004).\"\n";
    j << "  },\n";
  }

  // ---- 6. Dynamical Heating Ablation (Wise et al. 2019) ----
  const std::vector<double> adyn_grid = {0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0};
  j << "  \"dynamical_heating_ablation\": [\n";
  for (std::size_t i = 0; i < adyn_grid.size(); ++i) {
    double ad = adyn_grid[i];
    ChemConfig c4, c5;
    c4.z = 15.0; c4.spec = Spectrum::BB_1E4; c4.shield = ShieldModel::WHB11; c4.alpha_dyn = ad;
    c5.z = 15.0; c5.spec = Spectrum::BB_1E5; c5.shield = ShieldModel::WHB11; c5.alpha_dyn = ad;
    double jc4 = find_J_crit(c4, 3500.0);
    double jc5 = find_J_crit(c5, 3500.0);
    // SYM-24: alpha_dyn = (2/3) * (Mdot_h/M_h) * t_ff for monatomic gamma=5/3 => (Mdot_h/M_h)*t_ff = 1.5 * alpha_dyn
    j << "    {\"alpha_dyn\": " << ad
      << ", \"Mdot_over_M_times_tff\": " << (1.5 * ad)
      << ", \"J_crit_BB1e4\": " << jc4
      << ", \"J_crit_BB1e5\": " << jc5
      << "}" << (i + 1 < adyn_grid.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // ---- 7. Metallicity & Dust Cooling Ablation (with refinement hot/cold stability) ----
  const std::vector<double> Z_grid = {0.0, 1.0e-5, 3.0e-5, 1.0e-4, 3.0e-4, 1.0e-3, 3.0e-3, 1.0e-2};
  j << "  \"metallicity_ablation\": [\n";
  for (std::size_t i = 0; i < Z_grid.size(); ++i) {
    ChemConfig cg, cd;
    cg.z = 15.0; cg.spec = Spectrum::BB_1E5; cg.J21 = 3.0e4; cg.shield = ShieldModel::WHB11;
    cg.Z_Zsun = Z_grid[i]; cg.include_dust = false;
    cd = cg; cd.include_dust = true;
    CollapseResult rg = run_one_zone(cg, false);
    CollapseResult rd = run_one_zone(cd, false);
    double g_minT_lo = rg.min_T_highn, g_minT_hi = rg.min_T_highn;
    double d_minT_lo = rd.min_T_highn, d_minT_hi = rd.min_T_highn;
    bool g_stable = true, d_stable = true;
    for (double dl : dln_levels) {
      ChemConfig cg2 = cg, cd2 = cd;
      cg2.dln_n = dl; cd2.dln_n = dl;
      CollapseResult rg2 = run_one_zone(cg2, false);
      CollapseResult rd2 = run_one_zone(cd2, false);
      g_minT_lo = std::min(g_minT_lo, rg2.min_T_highn);
      g_minT_hi = std::max(g_minT_hi, rg2.min_T_highn);
      d_minT_lo = std::min(d_minT_lo, rd2.min_T_highn);
      d_minT_hi = std::max(d_minT_hi, rd2.min_T_highn);
      if (rg2.atomic_cooling_hot != rg.atomic_cooling_hot) g_stable = false;
      if (rd2.atomic_cooling_hot != rd.atomic_cooling_hot) d_stable = false;
    }
    j << "    {\"Z_Zsun\": " << Z_grid[i]
      << ", \"min_T_gas_only\": " << rg.min_T_highn
      << ", \"min_T_with_dust\": " << rd.min_T_highn
      << ", \"T_1e4_with_dust\": " << rd.T_at_1e4
      << ", \"hot_gas_only\": " << (rg.atomic_cooling_hot ? "true" : "false")
      << ", \"hot_with_dust\": " << (rd.atomic_cooling_hot ? "true" : "false")
      << ", \"min_T_gas_only_ref_lo\": " << g_minT_lo
      << ", \"min_T_gas_only_ref_hi\": " << g_minT_hi
      << ", \"min_T_with_dust_ref_lo\": " << d_minT_lo
      << ", \"min_T_with_dust_ref_hi\": " << d_minT_hi
      << ", \"hot_gas_only_ref_stable\": " << (g_stable ? "true" : "false")
      << ", \"hot_with_dust_ref_stable\": " << (d_stable ? "true" : "false")
      << "}" << (i + 1 < Z_grid.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // ---- 8. Microphysics Ablations ----
  ChemConfig base;
  base.z = 15.0; base.spec = Spectrum::BB_1E5; base.shield = ShieldModel::WHB11;
  double jc_base5 = find_J_crit(base, 3500.0);
  base.spec = Spectrum::BB_1E4;
  double jc_base4 = find_J_crit(base, 3500.0);

  struct AblRow { std::string name; double jc4; double jc5; };
  std::vector<AblRow> abls;
  auto add_abl = [&](const std::string& name, auto mod_fn) {
    ChemConfig c4, c5;
    c4.z = 15.0; c4.spec = Spectrum::BB_1E4; c4.shield = ShieldModel::WHB11; mod_fn(c4);
    c5.z = 15.0; c5.spec = Spectrum::BB_1E5; c5.shield = ShieldModel::WHB11; mod_fn(c5);
    abls.push_back({name, find_J_crit(c4, 3500.0), find_J_crit(c5, 3500.0)});
  };
  add_abl("baseline_WHB11", [](ChemConfig&) {});
  add_abl("no_Hm_photodetachment", [](ChemConfig& c) { c.include_Hm_photodetach = false; });
  add_abl("no_H_collisional_ionization", [](ChemConfig& c) { c.include_H_coll_ion = false; });
  add_abl("no_three_body_H2", [](ChemConfig& c) { c.include_three_body = false; });
  add_abl("no_H2_formation_heating", [](ChemConfig& c) { c.include_form_heating = false; });
  add_abl("no_low_density_msm96_suppression", [](ChemConfig& c) { c.include_msm96_low_density = false; });
  add_abl("DB96_shielding_alpha2", [](ChemConfig& c) { c.shield = ShieldModel::DB96; });
  add_abl("legacy_075_shielding", [](ChemConfig& c) { c.shield = ShieldModel::LEGACY_075; });

  j << "  \"microphysics_ablations\": [\n";
  for (std::size_t i = 0; i < abls.size(); ++i) {
    j << "    {\"ablation\": \"" << abls[i].name
      << "\", \"J_crit_BB1e4\": " << abls[i].jc4
      << ", \"ratio_BB1e4\": " << (jc_base4 > 0.0 ? abls[i].jc4 / jc_base4 : 0.0)
      << ", \"J_crit_BB1e5\": " << abls[i].jc5
      << ", \"ratio_BB1e5\": " << (jc_base5 > 0.0 ? abls[i].jc5 / jc_base5 : 0.0)
      << "}" << (i + 1 < abls.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // ---- 9. Eligible Candidate-Halo Snapshots (DFM14, common time t_eval = t_ff(z)) ----
  ChemConfig c_fid4;
  c_fid4.z = 15.0; c_fid4.spec = Spectrum::BB_1E4; c_fid4.shield = ShieldModel::WHB11;
  double Jc_BB1e4 = find_J_crit(c_fid4, 3500.0);
  ChemConfig c_fid4_dyn = c_fid4; c_fid4_dyn.alpha_dyn = 1.0;
  double Jc_BB1e4_adyn1 = find_J_crit(c_fid4_dyn, 3500.0);
  double Jc_BB1e5 = jc_02;

  // All scenarios enforce a common evaluation time t_rad = t_wind = t_ff(z) so that
  // J_LW(t) >= J_crit and r > r_s(t) hold simultaneously for all t in [0, t_ff(z)].
  // Scenarios labeled "computed_*" feed the solver's own J_crit threshold directly;
  // "ref_*" keep fixed literature benchmark J_crit values for comparison.
  // No ad-hoc additive dyn_boost is used; dynamical heating enters via computed Jc_BB1e4_adyn1.
  std::vector<DFMScenario> scenarios = {
    {"computed_BB1e4_WHB11_lowwind", "computed_BB1e4_WHB11",       Jc_BB1e4,       1.0, 0.05, 0.5, 1.0, 0.3},
    {"computed_BB1e4_WHB11_fidwind", "computed_BB1e4_WHB11",       Jc_BB1e4,       1.0, 0.05, 1.0, 1.0, 0.1},
    {"computed_BB1e4_WHB11_nowind",  "computed_BB1e4_WHB11",       Jc_BB1e4,       1.0, 0.05, 0.0, 1.0, 0.1},
    {"computed_BB1e4_adyn1_fidwind", "computed_BB1e4_WHB11_adyn1", Jc_BB1e4_adyn1, 1.0, 0.05, 1.0, 1.0, 0.1},
    {"computed_BB1e5_WHB11_fidwind", "computed_BB1e5_WHB11",       Jc_BB1e5,       1.0, 0.05, 1.0, 1.0, 0.1},
    {"ref_DFM14_J300_fidwind",       "fixed_DFM14_benchmark",      300.0,          1.0, 0.05, 1.0, 1.0, 0.1},
    {"ref_DFM14_J300_nowind",        "fixed_DFM14_benchmark",      300.0,          1.0, 0.05, 0.0, 1.0, 0.1},
    {"ref_pessimistic_J1000_fesc05", "fixed_pessimistic_bracket",  1000.0,         0.5, 0.05, 1.5, 1.0, 0.1}
  };
  const std::vector<double> z_dcbh = {8, 10, 12, 14, 15, 16, 18, 20, 22, 25};
  j << "  \"n_candidate_snapshot_meta\": {\n";
  j << "    \"time_history\": \"common t_rad = t_wind = t_ff(z) (DFM14 Eqs. 5-8); guarantees J_LW(t)>=J_crit and r>r_s(t) for all t in [0, t_ff(z)]\",\n";
  j << "    \"clustering_primary\": \"Exact linear two-point halo correlation xi_hh(M_H,M,r,z) = max(-1, b_ST(M_H,z) b_ST(M,z) D(z)^2 xi_mm^lin(r,0)) from Planck 2018 + EH98 P_0(k) via oscillatory Bessel-j0 transform; ad-hoc factor 1+(0.05/r)^0.9 and cap of 500 removed. Exact D(z)^2 scaling (DFM14 Eq.17).\",\n";
  j << "    \"nonlinear_clustering_note\": \"Exact Iliev et al. (2003, astro-ph/0209216) Eq.(8) non-linear Eulerian bias is reported separately in clustering_model_comparison and d08_fig1_xi_benchmark, with explicit overlap_pair_fraction tracking where xi0 >= 0.85*min(sigma_1^2, sigma_2^2). Underlying matter field remains quasi-linear at z=10-25 (sigma_lin^2(0.05-1 cMpc, z) = 0.02-0.60).\",\n";
  j << "    \"M_neighbor_max_Msun\": 1.0e14,\n";
  j << "    \"P_gen_approx\": \"DFM14 Eq.(16): evaluated at M_4(z) inside Eq.(15) mass integral\",\n";
  j << "    \"luminosity_scatter\": \"sigma_LW = 0 (deterministic mean Eq.6 luminosity, single-neighbor criterion; lower than DFM14 Fig.4 which adds sigma_LW=0.4 dex scatter and multi-neighbor summation)\",\n";
  j << "    \"interpretation\": \"Instantaneous eligible candidate-halo snapshot number densities at redshift z (cMpc^-3), NOT cumulative merger-tree BH remnant densities.\"\n";
  j << "  },\n";
  j << "  \"n_dcbh_candidate_snapshots\": [\n";
  for (std::size_t is = 0; is < scenarios.size(); ++is) {
    const auto& sc = scenarios[is];
    j << "    {\"scenario\": \"" << sc.name
      << "\", \"threshold_source\": \"" << sc.threshold_source
      << "\", \"J_crit\": " << sc.J_crit
      << ", \"f_esc_LW\": " << sc.f_esc_LW
      << ", \"wind_scale\": " << sc.wind_scale
      << ", \"curve\": [\n";
    for (std::size_t iz = 0; iz < z_dcbh.size(); ++iz) {
      double z = z_dcbh[iz];
      double t_ff = halo_t_ff_Myr(cosmo, z);
      DFMResult dr = eval_dfm_redshift(cosmo, z, sc, t_ff, t_ff, 1.0e14);
      j << "      {\"z\": " << z
        << ", \"t_common_Myr\": " << dr.t_rad_Myr
        << ", \"M4_Msun\": " << dr.M4_Msun
        << ", \"n_ACH_ST\": " << dr.n_ACH_ST
        << ", \"lam_LW_M4\": " << dr.lam_LW_M4
        << ", \"lam_pollute_M4\": " << dr.lam_pollute_M4
        << ", \"P_LW_M4\": " << dr.P_LW_M4
        << ", \"P_clean_wind_M4\": " << dr.P_clean_wind_M4
        << ", \"P_gen_M4\": " << dr.P_gen_M4
        << ", \"n_cand_eq16_M4_cMpc3\": " << dr.n_cand_eq16_M4_cMpc3
        << ", \"n_cand_snapshot_cMpc3\": " << dr.n_cand_snapshot_cMpc3
        << "}" << (iz + 1 < z_dcbh.size() ? "," : "") << "\n";
    }
    j << "    ]}" << (is + 1 < scenarios.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // Common-time-history sensitivity check & M_max truncation audit (ref_DFM14_J300_fidwind)
  const DFMScenario sc_ref300 = scenarios[5]; // ref_DFM14_J300_fidwind
  const std::vector<double> z_sens = {10.0, 15.0, 20.0, 25.0};
  j << "  \"common_time_history_comparison\": [\n";
  for (std::size_t iz = 0; iz < z_sens.size(); ++iz) {
    double z = z_sens[iz];
    double t_ff = halo_t_ff_Myr(cosmo, z);
    DFMResult r_tff = eval_dfm_redshift(cosmo, z, sc_ref300, t_ff, t_ff, 1.0e14);
    DFMResult r_t10 = eval_dfm_redshift(cosmo, z, sc_ref300, 10.0, 10.0, 1.0e14);
    DFMResult r_t4  = eval_dfm_redshift(cosmo, z, sc_ref300, 4.0,  4.0,  1.0e14);
    DFMResult r_mis = eval_dfm_redshift(cosmo, z, sc_ref300, 10.0, t_ff, 1.0e14);
    DFMResult r_m11 = eval_dfm_redshift(cosmo, z, sc_ref300, t_ff, t_ff, 1.0e11);
    DFMResult r_m13 = eval_dfm_redshift(cosmo, z, sc_ref300, t_ff, t_ff, 1.0e13);
    j << "    {\"z\": " << z
      << ", \"t_ff_Myr\": " << t_ff
      << ", \"common_tff_cMpc3\": " << r_tff.n_cand_snapshot_cMpc3
      << ", \"common_t10Myr_unrecal_cMpc3\": " << r_t10.n_cand_snapshot_cMpc3
      << ", \"common_t4Myr_unrecal_cMpc3\": " << r_t4.n_cand_snapshot_cMpc3
      << ", \"superseded_mismatched_t10_tff_cMpc3\": " << r_mis.n_cand_snapshot_cMpc3
      << ", \"common_tff_Mmax1e11_cMpc3\": " << r_m11.n_cand_snapshot_cMpc3
      << ", \"common_tff_Mmax1e13_cMpc3\": " << r_m13.n_cand_snapshot_cMpc3
      << "}" << (iz + 1 < z_sens.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // ---- 9b. Linear xi_mm^lin(r,0) Samples, D08 Fig.1 Benchmark, and Clustering Model Comparison ----
  j << "  \"xi_mm_lin_z0_samples\": [\n";
  const std::vector<double> r_xi_samp = {0.01, 0.05, 0.1, 0.5, 1.0, 5.0, 10.0};
  for (std::size_t i = 0; i < r_xi_samp.size(); ++i) {
    double rc = r_xi_samp[i];
    j << "    {\"r_cMpc\": " << rc
      << ", \"xi_mm_lin_z0_direct\": " << cosmo.xi_mm_lin_z0(rc)
      << ", \"xi_mm_lin_z0_tab\": " << cosmo.xi_mm_lin_z0_fast(rc)
      << ", \"sigma_z0\": " << std::sqrt(cosmo.sigma2_z0_fast(rc))
      << "}" << (i + 1 < r_xi_samp.size() ? "," : "") << "\n";
  }
  j << "  ],\n";

  // D08 Fig.1 benchmark: z=10, M=m=1.7e8 Msun (Iliev+03 Eq.8 vs linear MW & ST)
  j << "  \"d08_fig1_xi_benchmark\": [\n";
  {
    const double z_d08 = 10.0;
    const double M_d08 = 1.7e8;
    const double Dz10 = cosmo.D_z(z_d08);
    double sig_d08 = 0.0, jac_d08 = 0.0;
    cosmo.sigma_and_dlnsiginv_dlnM(M_d08, z_d08, sig_d08, jac_d08);
    double s0_d08 = (sig_d08 / Dz10) * (sig_d08 / Dz10);
    double b_st_d08 = Cosmology::bias_ST(sig_d08);
    constexpr double dc_d08 = 1.686470199841145;
    double nu_d08 = dc_d08 / sig_d08;
    double b_mw_d08 = 1.0 + (nu_d08 * nu_d08 - 1.0) / dc_d08;
    const std::vector<double> r_d08 = {0.02, 0.05, 0.1, 0.3, 1.0, 5.0, 10.0};
    for (std::size_t i = 0; i < r_d08.size(); ++i) {
      double rc = r_d08[i];
      double xi0 = cosmo.xi_mm_lin_z0(rc);
      bool in_nl = false;
      double xi_nl = xi_iliev03_nl(cosmo, s0_d08, s0_d08, xi0, Dz10, in_nl);
      double xi_mw = b_mw_d08 * b_mw_d08 * Dz10 * Dz10 * xi0;
      double xi_st = b_st_d08 * b_st_d08 * Dz10 * Dz10 * xi0;
      j << "    {\"r_cMpc\": " << rc
        << ", \"xi_mm_lin_z0\": " << xi0
        << ", \"sigma2_M0\": " << s0_d08
        << ", \"xi_lin_MW\": " << xi_mw
        << ", \"xi_lin_ST\": " << xi_st
        << ", \"xi_iliev03_NL\": " << xi_nl
        << ", \"in_iliev_nonoverlap_domain\": " << (in_nl ? "true" : "false")
        << ", \"ratio_NL_over_MW\": " << (xi_mw > 0.0 ? xi_nl / xi_mw : 0.0)
        << "}" << (i + 1 < r_d08.size() ? "," : "") << "\n";
    }
  }
  j << "  ],\n";

  // Clustering model comparison isolating rev-1 -> rev-2 (sigma*D -> D^2*xi_mm^lin, no ad-hoc, no cap)
  j << "  \"clustering_model_comparison\": [\n";
  {
    const std::vector<std::size_t> cmp_idx = {1, 5}; // computed_BB1e4_WHB11_fidwind, ref_DFM14_J300_fidwind
    bool first_cm = true;
    for (std::size_t ic : cmp_idx) {
      const DFMScenario& scc = scenarios[ic];
      for (double z : z_sens) {
        double t_ff = halo_t_ff_Myr(cosmo, z);
        DFMResult r_lin  = eval_dfm_redshift(cosmo, z, scc, t_ff, t_ff, 1.0e14, ClusterModel::LINEAR_XI_EXACT);
        DFMResult r_nl   = eval_dfm_redshift(cosmo, z, scc, t_ff, t_ff, 1.0e14, ClusterModel::ILIEV03_NL_EXACT);
        DFMResult r_eq17 = eval_dfm_redshift(cosmo, z, scc, t_ff, t_ff, 1.0e14, ClusterModel::DFM14_EQ17_RESCALED_LINEAR);
        DFMResult r_unc  = eval_dfm_redshift(cosmo, z, scc, t_ff, t_ff, 1.0e14, ClusterModel::UNCLUSTERED);
        DFMResult r_old0 = eval_dfm_redshift(cosmo, z, scc, t_ff, t_ff, 1.0e14, ClusterModel::OLD_SIGD_NO_ADHOC);
        DFMResult r_rev1 = eval_dfm_redshift(cosmo, z, scc, t_ff, t_ff, 1.0e14, ClusterModel::SUPERSEDED_REV1_CAP500);
        if (!first_cm) j << ",\n";
        first_cm = false;
        j << "    {\"scenario\": \"" << scc.name
          << "\", \"z\": " << z
          << ", \"linear_xi_exact_cMpc3\": " << r_lin.n_cand_snapshot_cMpc3
          << ", \"iliev03_NL_cMpc3\": " << r_nl.n_cand_snapshot_cMpc3
          << ", \"iliev03_overlap_frac_M4\": " << r_nl.overlap_frac_M4
          << ", \"dfm14_eq17_lin_cMpc3\": " << r_eq17.n_cand_snapshot_cMpc3
          << ", \"unclustered_xi0_cMpc3\": " << r_unc.n_cand_snapshot_cMpc3
          << ", \"old_sigD_no_adhoc_cMpc3\": " << r_old0.n_cand_snapshot_cMpc3
          << ", \"superseded_rev1_cap500_cMpc3\": " << r_rev1.n_cand_snapshot_cMpc3
          << ", \"ratio_old_sigD_over_lin\": " << (r_lin.n_cand_snapshot_cMpc3 > 0.0 ? r_old0.n_cand_snapshot_cMpc3 / r_lin.n_cand_snapshot_cMpc3 : 0.0)
          << ", \"ratio_rev1_over_lin\": " << (r_lin.n_cand_snapshot_cMpc3 > 0.0 ? r_rev1.n_cand_snapshot_cMpc3 / r_lin.n_cand_snapshot_cMpc3 : 0.0)
          << "}";
      }
    }
  }
  j << "\n  ],\n";

  // ---- 10. Conditional Capped Seed-Mass Illustrations (0.2 dex bins, 10^3-10^7 Msun) ----
  // Explicitly conditional on the assumed hot track T_eq(10^4 cm^-3), f_acc, t_KH = 2 Myr,
  // and Bullock+01 spin-inflow mapping. Primary entries weight by ST HMF * P_cand(M_h, z)
  // using computed BB_1e4/WHB11 thresholds at common t_ff(z); unweighted ST-prior entries
  // are reported alongside for direct comparison.
  double T_eq_hot = r_02.T_at_1e4;
  const DFMScenario sc_w = scenarios[1]; // computed_BB1e4_WHB11_fidwind
  j << "  \"seed_mass_conditional_meta\": {\n";
  j << "    \"T_eq_source\": \"BB_1e5, WHB11, J21=3e4, z=15, dln_n=0.02 at n_H=1e4 cm^-3\",\n";
  j << "    \"T_eq_1e4_K\": " << T_eq_hot << ",\n";
  j << "    \"t_KH_yr\": 2000000.0,\n";
  j << "    \"weighting_scenario\": \"computed_BB1e4_WHB11_fidwind (common t_rad=t_wind=t_ff(z))\",\n";
  j << "    \"interpretation\": \"Separate illustrations conditional on the assumed hot track, f_acc, t_KH, spin-inflow scaling, and halo weights (NOT unconditional cosmological P(M_seed|z) predictions).\"\n";
  j << "  },\n";
  j << "  \"seed_mass_conditional_illustrations\": [\n";
  struct SMConfig { std::string label; double z; double f_acc; bool gr_cap; bool weight_pcand; };
  std::vector<SMConfig> sm_cfgs = {
    {"z10_facc10_GRcap_Pcand",   10.0, 10.0, true,  true},
    {"z15_facc10_GRcap_Pcand",   15.0, 10.0, true,  true},
    {"z20_facc10_GRcap_Pcand",   20.0, 10.0, true,  true},
    {"z15_facc1_GRcap_Pcand",    15.0,  1.0, true,  true},
    {"z15_facc47_GRcap_Pcand",   15.0, 46.9, true,  true},
    {"z15_facc10_noGRcap_Pcand", 15.0, 10.0, false, true},
    {"z15_facc10_GRcap_STonly",  15.0, 10.0, true,  false},
    {"z15_facc10_noGRcap_STonly",15.0, 10.0, false, false}
  };
  for (std::size_t i = 0; i < sm_cfgs.size(); ++i) {
    const auto& sc = sm_cfgs[i];
    SeedMassDist d;
    if (sc.weight_pcand) {
      double t_ff = halo_t_ff_Myr(cosmo, sc.z);
      DFMNeighborTable tab = build_dfm_neighbor_table(cosmo, sc.z, sc_w, t_ff, t_ff, 1.0e14);
      d = compute_seed_mass_dist(cosmo, sc.z, T_eq_hot, sc.f_acc, sc.gr_cap, &tab);
    } else {
      d = compute_seed_mass_dist(cosmo, sc.z, T_eq_hot, sc.f_acc, sc.gr_cap, nullptr);
    }
    j << "    {\"label\": \"" << sc.label
      << "\", \"z\": " << sc.z
      << ", \"f_acc\": " << sc.f_acc
      << ", \"T_eq_1e4_K\": " << T_eq_hot
      << ", \"gr_cap\": " << (sc.gr_cap ? "true" : "false")
      << ", \"weight_mode\": \"" << (sc.weight_pcand ? "ST_x_Pcand_computed_BB1e4" : "ST_halo_prior_only")
      << "\", \"has_nonzero_weight\": " << (d.has_nonzero_weight ? "true" : "false")
      << ", \"total_weight_cMpc3\": " << d.total_weight_cMpc3
      << ", \"frac_below_1e4\": " << d.frac_below_1e4
      << ", \"frac_1e4_1e6\": " << d.frac_1e4_1e6
      << ", \"frac_above_1e6\": " << d.frac_above_1e6
      << ", \"p16_log10M\": " << d.p16_log10M
      << ", \"median_log10M\": " << d.median_log10M
      << ", \"p84_log10M\": " << d.p84_log10M
      << ", \"bins_0p2dex_1e3_1e7\": [";
    for (int k = 0; k < 20; ++k) {
      j << fmt(d.hist[static_cast<std::size_t>(k)], 8) << (k < 19 ? "," : "");
    }
    j << "]}" << (i + 1 < sm_cfgs.size() ? "," : "") << "\n";
  }
  j << "  ]\n";
  j << "}\n";

  std::ofstream ofs(out_path, std::ios::binary);
  if (!ofs) {
    std::cerr << "Failed to open output: " << out_path << "\n";
    return 1;
  }
  ofs << j.str();
  ofs.close();
  std::cout << "DCBH_SOLVER_OK bytes=" << j.str().size()
            << " Jcrit_BB1e5_WHB11=" << jc_02
            << " Jcrit_BB1e4_WHB11=" << Jc_BB1e4
            << " T_1e4_hot=" << T_eq_hot
            << "\n";
  return 0;
}
