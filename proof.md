# Proof, Methodology, and Verification Report — PC-004037

**Problem:** PC-004037 *Thermodynamic viability and cosmic halo number density of direct-collapse black hole seeds* (`computational_prediction`, `has_checker: false`).
**Claim classification:** **partial result** (no 3D radiation-hydrodynamics, MHD, binary fragmentation, inhomogeneous IGM enrichment, or JWST selection-function modeling).

---

## 1. Exact Symbolic Proofs (`35/35`, Zero Residual)

`src/exact_symbolic_proofs.py` verifies 35 closed-form identities in SymPy (`data/symbolic_proofs.json`, `all_zero_residual = true`):

| IDs | Domain | Key Proved Identities |
|---|---|---|
| `SYM-01`–`SYM-04` | Virial scaling & collapse | Bryan–Norman (1998) EdS limit $\Delta_c(0)=18\pi^2$ (Barkana & Loeb 2001 `arXiv:astro-ph/0010468` Eq. `(22)`); $T_{\rm vir}\propto \mu M_h^{2/3}\rho_m^{1/3}$; exact inversion $M_{\rm min}(T_{\rm vir}, z)$; $\delta_c = \frac{3}{5}(\frac{3\pi}{2})^{2/3}$. |
| `SYM-05`–`SYM-09` | Linear growth ODE | EdS growing/decaying modes $a, a^{-3/2}$; exact Heath (1977) integral solves the flat-$\Lambda$CDM scale-factor ODE $D''+(3/a+E'/E)D'-\frac{3\Omega_m}{2a^5E^2}D=0$ identically for all $0<\Omega_m<1$. |
| `SYM-10`–`SYM-15` | HMF & window identities | Top-hat $W(x) = 1 - x^2/10 + x^4/280 + \dots$ and exact $W'(x)$; Press–Schechter normalization; Sheth–Tormen exact $A(p) = [1 + 2^{-p}\Gamma(1/2-p)/\sqrt{\pi}]^{-1}$ reducing to PS at $p=0$ and integrating to `1` identically at $p=1/4$; HMF Jacobian equivalence. |
| `SYM-16`–`SYM-24` | Jeans, entropy & heating | $M_J = \frac{\pi^{5/2}}{6}c_s^3/(G^{3/2}\rho^{1/2})$; critical fragmentation exponent $\mathrm{d}\ln M_J/\mathrm{d}\ln\rho = (3\gamma_{\rm eff}-4)/2$ (threshold $\gamma_{\rm eff}=4/3$); $M_{\rm BE}/M_J = 6(1.182)/\pi^{5/2}\approx 0.4054$; $t_{\rm ff}/t_J = \sqrt{3/32}$; $\dot{M}_{\rm SIS}\propto T^{3/2}$; isothermal entropy loss $\mathrm{d}s/\mathrm{d}\ln\rho = -k_B/(\mu m_p)$; adiabatic entropy conservation; $\gamma_{\rm eff}=1$ at $\Lambda=\Gamma_{\rm comp}$; dynamical heating $\Gamma_{\rm dyn} = (k_B T_{\rm vir}/(\mu m_p))(\dot{M}_h/M_h)$. |
| `SYM-25`–`SYM-30` | $\mathrm{H}_2$ chemistry & shielding | Exact two-step $\mathrm{H}^-$ QSSA equilibrium $x_{\rm H_2}^{\rm eq} = \frac{k_1 x_e n_{\rm H}}{k_{\rm LW}f_{\rm sh}+k_{\rm cd}n_{\rm H}}\frac{k_2 n_{\rm H}}{k_2 n_{\rm H}+k_{\rm H^-}}$; hyperbolic critical curve $k_{\rm LW}(k_{\rm H^-})$ and soft/hard asymptote $(1+k_{\rm H^-}/(k_2 n_{\rm H}))^{-1}$; WHB11 Eq. `(10)` vs. DB96 Eq. `(9)` dominant-term ratio $(1+x/b_5)^{0.9}$; legacy $(1+x)^{-3/4}$ vs. WHB11 $(1+x)^{-1.1}$ ratio $(1+x)^{7/20}$. |
| `SYM-31`–`SYM-32` | SMS & GR instability | Eddington Kelvin–Helmholtz time $t_{\rm KH} = \kappa M/(4\pi c R)$ (exact cancellation of $G$); post-Newtonian $n=3$ polytrope critical mass $M_{\rm GR} = (C_{\rm ed}c^2 R/(12 C_{\rm gr}G))^{2/3}$. |
| `SYM-33`–`SYM-35` | Clustering & legacy audit | Poisson survival identity $(1-e^{-\lambda_{\rm LW}})e^{-\lambda_Z} = e^{-\lambda_Z}-e^{-(\lambda_{\rm LW}+\lambda_Z)}$; exact dead-chemistry legacy eligible fraction $p_f(M_{\rm hi}-M_{\rm cut})/(M_{\rm hi}-M_{\rm lo})$; exact legacy seed-mass mean $\log_{10}(M/M_\odot)=5+\frac{3}{2}\log_{10}(T_{\rm th}/8000)$. |

---

## 2. Cosmology, Halo Population, and Arb Certification

The ISO C++17 solver (`src/dcbh_solver.cpp`, compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`) implements Planck 2018 VI Table 2 (`Plik TT,TE,EE+lowE+lensing`, `arXiv:1807.06209v4` p. 15: $h=0.6736$, $\omega_b=0.02237$, $\omega_c=0.1200$, $\omega_\nu=0.06/93.14$, $n_s=0.9649$, $\sigma_8=0.8111$, $T_{\rm CMB,0}=2.7255\text{ K}$), the full Eisenstein & Hu (1998) baryonic transfer function (`arXiv:astro-ph/9709112`, Eqs. `(2)–(24)`), 64-point Gauss–Legendre Heath (1977) growth factor, and Press–Schechter / Sheth–Tormen ($A=0.322183635, a=0.707, p=0.3$) / Tinker et al. (2008, $\Delta=200$, Table 2 & Eqs. `(3), (5)–(8)` capped at $z_{\rm eff}=\min(z,2.5)$ per p. 14 caution) HMFs.

80-dps `mpmath` / 50-digit `python-flint` Arb certification (`data/arb_cert_results.json`):
- $\delta_c = 1.686470199841146$ (`rad = 2.416e-50`), $A_{\rm ST}(0.3) = 0.322183634959529$ (`rad = 3.685e-51`), `ps_norm_err = 0.000e+00`, `st_norm_err = 1.099e-34`, Heath ODE residual at $a=0.1$: `6.747e-80`, cosmic age `13.80205899 Gyr` (Planck 2018 printed `13.797 ± 0.023 Gyr`).
- C++17 cross-check max relative errors across $z \in [6, 30]$: `H(z)` `2.962e-10`, `t(z)` `2.292e-10`, `D(z)` `3.343e-10`, `Delta_c(z)` `2.710e-10`, `M_min(10^4 K, z)` `4.388e-10`, `sigma_8_abs_err = 0.000e+00`.
- Numerical HMF mass-conservation sum rules at $z=0$: PS gives `0.8992` on $[10^2, 10^{16}]\,M_\odot$ and `0.9103` on $[10^{-6}, 10^{16}]\,M_\odot$; ST gives `0.7106` and `0.7256` (slow low-mass CDM tail $\propto \nu^{1-2p}=\nu^{0.4}$ without a free-streaming cutoff).
- Atomic-cooling halo density $n_{\rm ACH}(M > M_4, z)$ ($\text{cMpc}^{-3}$, $T_{\rm vir}=10^4\text{ K}$, $\mu=1.22$):
  - $z=10$ ($M_4=2.813\times 10^7\,M_\odot$): PS `11.81`, ST `12.16`, Tinker08 `10.28`.
  - $z=15$ ($M_4=1.604\times 10^7\,M_\odot$): PS `2.075`, ST `4.151`, Tinker08 `2.891`.
  - $z=20$ ($M_4=1.067\times 10^7\,M_\odot$): PS `0.1485`, ST `0.7146`, Tinker08 `0.3658`.
- Baryon streaming velocity ($v_{\rm bc} = 3\sigma_{\rm rms} = 1.440\text{ km/s}$ at $z=15$): increases $\mathrm{H}_2$ minihalo $M_{\rm min}$ by `6.413×` (`5.073e5 -> 3.253e6 M_sun`) while raising atomic-cooling $M_{\rm min}$ by only `1.389×` (`1.604e7 -> 2.229e7 M_sun`).

**Arb Self-Shielding Comparison ($T = 1000\text{ K}$):**

| $\log_{10} N_{\rm H_2}$ | $f_{\rm WHB11}$ Eq. `(10)` | $f_{\rm DB96}$ Eq. `(9)` | $f_{\rm legacy}$ (`1e14`, `-0.75`) | WHB11 / DB96 | legacy / WHB11 |
|---:|---:|---:|---:|---:|---:|
| 13 | `9.923e-1` | `9.863e-1` | `9.310e-1` | `1.006×` | `0.938×` |
| 14 | `9.281e-1` | `8.754e-1` | `5.946e-1` | `1.060×` | `0.641×` |
| 15 | `5.598e-1` | `3.555e-1` | `1.656e-1` | `1.574×` | `0.296×` |
| 16 | `1.061e-1` | `2.283e-2` | `3.139e-2` | `4.648×` | `0.296×` |
| 17 | `1.137e-2` | `2.633e-3` | `5.619e-3` | `4.317×` | `0.494×` |
| 18 | `1.472e-3` | `7.552e-4` | `9.999e-4` | `1.949×` | `0.679×` |

---

## 3. One-Zone Primordial Network, $J_{\rm crit}$, and Ablations

Along exact free-fall collapse $\mathrm{d}\ln n_{\rm H}/\mathrm{d}t = 1/t_{\rm ff}$ ($n_{\rm H}\in[0.1, 10^{10}]\text{ cm}^{-3}$), the solver evolves $(T, x_e, x_{\rm H_2})$ with QSSA for $\mathrm{H}^-$ and $\mathrm{H}_2^+$. Stiff chemical updates use exponential Euler $x_{\rm new} = x_{\rm eq} + (x - x_{\rm eq})e^{-D\Delta t}$ with adaptive micro-stepping in the bottleneck $n_{\rm H}\in[50, 2\times 10^5]\text{ cm}^{-3}$ (`n_sub=8, n_cm=4`) and implicit 1D Newton for $\ln T$. This avoids the spurious self-shielded fixed-point jump exhibited by naive backward-Euler Newton across the steep $f_{\rm sh}(N_{\rm H_2})$ slope.

Step-halving convergence (`dln n = 0.02` vs. `0.01`, `BB_1e5`, `WHB11`, $z=15$):
- `J_crit`: `9,976.53` vs. `9,470.32` (`5.35%`).
- `T(n=10^4)` at $J_{21}=3\times 10^4$: `7,721.44 K` vs. `7,731.02 K` (`0.124%`).

**Representative Collapse Tracks (`BB_1e5`, `WHB11`, $z=15$):**

| Track | $J_{21}$ | $T_{\rm min}$ (K) | $T(10^4)$ (K) | $x_{\rm H_2}(10^4)$ | $x_e(10^4)$ | $\gamma_{\rm eff,min}$ | $\dot{M}_{\rm Shu}(10^4)$ ($M_\odot/\mathrm{yr}$) | Hot? |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `subcritical_J1` | `1.0` | `252.8` | `274.5` | `3.87e-4` | `1.02e-6` | `0.708` | `0.0013` | No |
| `below_crit_0p8Jc` | `7,981.23` | `614.3` | `2,847.4` | `7.35e-7` | `1.18e-5` | `-6.687` | `0.0419` | No |
| `above_crit_1p2Jc` | `11,971.84` | `6,852.8` | `7,539.4` | `5.60e-8` | `2.20e-5` | `0.901` | `0.1804` | Yes |
| `supercritical_J3e4` | `30,000.0` | `6,852.7` | `7,721.4` | `5.22e-8` | `3.63e-5` | `0.968` | `0.1869` | Yes |

Notice the `253.0×` accretion-rate ratio certified by Arb (`Mdot_Shu(8000 K) = 1.985e-1` vs. `Mdot_Shu(200 K) = 7.846e-4 M_sun/yr`), cleanly bracketing the Hosokawa et al. (2013) bloated-SMS threshold $\dot{M}_{\rm crit} \approx 0.04\,M_\odot\,\mathrm{yr}^{-1}$.

**$J_{\rm crit}$ Matrix ($z=15$, $T_{\rm min} > 3500\text{ K}$, $N_{\rm H_2} = 0.25\lambda_J n_{\rm H_2}$):**

| Spectrum | `WHB11` ($\alpha=1.1$) | `DB96` ($\alpha=2.0$) | `LEGACY_075` (`1e14, -0.75`) | `NONE` | `WHB11` ($0.5\lambda_J$) |
|---|---:|---:|---:|---:|---:|
| `BB_1e4` (Pop II proxy) | `232.94` | `335.09` | `478.76` | `128.64` | `289.44` |
| `BB_3e4` | `6,217.89` | `18,524.12` | `26,865.77` | `561.52` | `10,987.00` |
| `BB_1e5` (Pop III proxy) | `9,976.53` | `49,600.75` | `72,413.74` | `775.94` | `20,592.44` |
| `FLAT` | `6,292.18` | `26,312.34` | `39,222.94` | `502.94` | `12,499.48` |

Redshift dependence of `J_crit` (`BB_1e5`, `WHB11`) across $z=10\text{–}30$ is negligible (`9,976.54 -> 9,976.40`). Compared against Wolcott-Green, Haiman & Bryan (2017) `arXiv:1609.02142` Eq. `(8)` (`k_LW(0) = 10^-9.05 = 8.913e-10 s^-1`), our independent SBH10/Galli & Palla (1998)/MSM96 baseline gives `k_LW(0) = 9.022e-9 s^-1` (`10.12×` higher, matching SBH10 Table 3's one-zone `T5` value `1.2e4` within `17%` while quantifying the known `~1 dex` downward shift from updated Glover 2015 chemistry in WHB17).

**Microphysics & Dynamical-Heating Ablations ($z=15$, `WHB11`):**
- Removing $\mathrm{H}^-$ photodetachment: `BB_1e4` `2,960.19` (**`12.708×`**), `BB_1e5` `10,015.76` (`1.004×`).
- Removing H collisional ionization: `BB_1e4` `73.20` (`0.314×`), `BB_1e5` `2,760.12` (`0.277×`).
- Removing three-body $\mathrm{H}_2$: unchanged (`1.000×`) because bottleneck occurs near $n\sim 10^3\text{–}10^4\text{ cm}^{-3}$.
- Removing $\mathrm{H}_2$ formation heating: `1.002×` / `1.007×`.
- Removing MSM96 low-density suppression: **`0.00`** for both spectra (reproduces legacy `solve.cpp`'s dead chemistry!).
- Dynamical heating ($\alpha_{\rm dyn} = 0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0$; $(\dot{M}_h/M_h)t_{\rm ff} = 1.5\alpha_{\rm dyn}$): monotonically reduces `BB_1e4` from `232.94` to `79.49` (`2.93×`) and `BB_1e5` from `9,976.53` to `5,643.96` (`1.77×`).
- Metallicity ($J_{21}=3\times 10^4, z=15$, two-level `[C II]`/`[O I]` neutral-H rates + dust with exact $T_{\rm CMB}=43.61\text{ K}$ floor): gas-only stays hot through $10^{-3}\,Z_\odot$ ($T_{\rm min}=6{,}917\text{ K}$), dropping to `59.6 K` at $3\times 10^{-3}\,Z_\odot$; with dust it stays hot through $10^{-4}\,Z_\odot$ (`6,163 K`), dropping to `604.4 K` at $3\times 10^{-4}\,Z_\odot$, `80.0 K` at $10^{-3}\,Z_\odot$, and approaching the CMB floor `45.9 K` at $10^{-2}\,Z_\odot$.

---

## 4. Comoving DCBH Number Density and Birth-Mass Distribution

Following Dijkstra, Ferrara & Mesinger (2014, `arXiv:1405.6743`, Eqs. `(5)–(8), (15)` and footnote 4 `n = 60 Omega_b rho_crit (1+z)^3 / m_p`, active starburst age `t_burst = 10 Myr`), the clustered Poisson survival integral yields $n_{\rm DCBH}(z)$ ($\text{cMpc}^{-3}$):

| Scenario | $J_{\rm crit}$ | $z=10$ | $z=15$ | $z=20$ | $z=25$ |
|---|---:|---:|---:|---:|---:|
| `optimistic_J100_lowwind` | `232.9` | `8.23e-4` | `2.88e-5` | `3.00e-7` | `1.26e-9` |
| `fiducial_DFM14_J300` | `300.0` | `1.72e-5` | `2.03e-7` | `3.17e-10` | `1.82e-13` |
| `fiducial_no_winds` | `300.0` | `8.49e-4` | `4.11e-5` | `7.77e-7` | `6.42e-9` |
| `pessimistic_J1000_fesc05` | `1,000.0` | `0.00` | `0.00` | `0.00` | `0.00` |
| `dyn_heat_assisted_1e-4` | `300.0` | `1.21e-3` | `1.31e-4` | `7.14e-6` | `2.21e-7` |

The fiducial curve falls squarely inside the published DFM14 abstract range (`10^-12 - 10^-7 cMpc^-3` at $z=20$; `10^-10 - 10^-5 cMpc^-3` at $z=10$, slightly above the upper edge at $z=10$), and SN winds suppress abundance by `49×` ($z=10$), `202×` ($z=15$), and `2,452×` ($z=20$). Under `pessimistic_J1000_fesc05`, the single-neighbor blast-wave radius exceeds the $J_{21}\ge 1000$ irradiation radius across all halo masses and redshifts evaluated, giving `0.00`.

Deterministic birth-mass distributions (`0.2 dex` bins, $10^3\text{–}10^7\,M_\odot$, integrated over the ST HMF and Bullock et al. 2001 lognormal spin distribution, Haemmerlé 2021 `arXiv:2010.08229v1` Table 1 GR cap):
- `z10_facc10_GRcap`: `100.00%` in $[10^4, 10^6]\,M_\odot$, `(p16, med, p84) = (5.05, 5.41, 5.55)` dex.
- `z15_facc10_GRcap`: `99.98%` in $[10^4, 10^6]\,M_\odot$, `(4.80, 5.13, 5.48)` dex.
- `z20_facc10_GRcap`: `99.80%` in $[10^4, 10^6]\,M_\odot$, `(4.58, 4.92, 5.29)` dex.
- `z15_facc1_GRcap`: `99.91%` in $[10^4, 10^6]\,M_\odot$, `(4.80, 5.10, 5.31)` dex.
- `z15_facc47_GRcap`: `99.98%` in $[10^4, 10^6]\,M_\odot$, `(4.80, 5.13, 5.54)` dex.
- `z15_facc10_noGRcap`: `97.18%` in $[10^4, 10^6]\,M_\odot$, `2.80%` above $10^6\,M_\odot$.

---

## 5. Legacy Synthetic Archive Forensic Audit

Read-only audit (`src/audit_legacy.py`, `data/legacy_archive_summary.json`, zero redistributed rows) of the legacy synthetic exploratory harness (`solve.cpp` SHA-256 `68da675a44b41c65c523173d133b3cff01e1cf5416f3e4b6a13b298e414598b3`, `4,096` replicates, `33,554,432` halos, `3,316,944` eligible):
- **Dead chemistry proof:** All 8 cases agree with the pure `T_vir > 8000 K` formula `pf * (9 - log10 M_min)/2` within `max|z| = 2.847 < 3.0` (`max|diff| = 0.002677`); deterministic replay across `LW in {0, 1, 10, 100, 1000, 10000}` and `T_vir in {8001, 10000, 20000} K` triggers `molecular=true` **0/18 times**, with `T_end` spread of only `0.05 K` at `T_vir = 10^4 K`.
- **Seed-mass lock-in:** All 8 histograms match the fixed Ly$\alpha$ thermostat mean `5 + 1.5*log10(9500/8000) = 5.11195 dex` to within `0.00041 dex` (peak bin `[5.0, 5.2]`, `sigma = 0.5/ln(10) = 0.21715 dex`).
- **Root causes:** LTE-level `1e-10*n*exp(-52000/T)` collisional dissociation with no low-density suppression; missing H collisional ionization; fixed-per-step density growth `0.060*Tv/(Tv+350)` decoupled from $t_{\rm ff}$; missing $\mathrm{H}^-$ photodetachment, WHB11 shielding (`5×` wrong column scale and wrong `-0.75` slope), 3-body $\mathrm{H}_2$, formation heating, dynamical heating, metallicity, streaming velocity, cosmology/HMF, and SMS/GR seed physics; shared stub with `PC-3805`.

---

## 6. Computed Primary-Source Audit

`src/audit_primary_sources.py` (`data/primary_source_audit.json`, zero hardcoded `verified`/`confirmed` booleans) checks **14** PDF-printed formulas (`10/14` match, `4` discrepancies) and lists `8` `manual_reading_only` entries. All four discrepancies were verified visually via Ghostscript PNG renders:
- **`CALC-08`** (`arXiv:0906.4773`, Eq. `(6)`, p. 6): prints $\frac{\mathrm{d}\rho_b}{\mathrm{d}t} = \frac{\mathrm{d}\rho_b}{t_{\rm ff}}$ instead of $\frac{\rho_b}{t_{\rm ff}}$ (extra differential operator `d` on RHS).
- **`CALC-09`** (`arXiv:0906.4773`, Appendix `(7)`, p. 14): `+10.19%` piecewise jump at $T=6700\text{ K}$ (`1.4260e-16` vs. `1.5712e-16 cm^3 s^-1` using $\log_{10}$; ambiguous `log` produces a `5×` drop if read as $\ln$).
- **`CALC-11`** (`arXiv:0906.4773`, Appendix `(21)`, p. 15): `+13.17%` piecewise jump at $T=10^4\text{ K}$ (`2.2196e-10` vs. `2.5119e-10 cm^3 s^-1`).
- **`CALC-12`** (`arXiv:1609.02142`, Eq. `(5)`, p. 4): prints $k_{\rm H^-} = 4\pi n_{\rm H^-}\int_{0.76\text{ eV}}^{13.6\text{ eV}} \sigma_{\nu,\rm H^-}\frac{J_\nu}{h\nu}\mathrm{d}\nu$ — spurious factor $n_{\rm H^-}$ ($\text{cm}^{-3}$) yields volumetric rate ($\text{cm}^{-3}\text{s}^{-1}$) rather than rate coefficient $k_{\rm H^-}$ ($\text{s}^{-1}$); compare Eq. `(3)` on the same page, which properly omits $n_{\rm H_2}$.
