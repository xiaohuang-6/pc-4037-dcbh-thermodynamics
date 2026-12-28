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

## 3. One-Zone Primordial Network, $J_{\rm crit}$, Refinement Uncertainty, and Ablations

Along exact free-fall collapse $\mathrm{d}\ln n_{\rm H}/\mathrm{d}t = 1/t_{\rm ff}$ ($n_{\rm H}\in[0.1, 10^{10}]\text{ cm}^{-3}$), the solver evolves $(T, x_e, x_{\rm H_2})$ with QSSA for $\mathrm{H}^-$ and $\mathrm{H}_2^+$. Stiff chemical updates use exponential Euler $x_{\rm new} = x_{\rm eq} + (x - x_{\rm eq})e^{-D\Delta t}$ with adaptive micro-stepping in the bottleneck $n_{\rm H}\in[50, 2\times 10^5]\text{ cm}^{-3}$ (`n_sub=8, n_cm=4`) and implicit 1D Newton for $\ln T$. This avoids the spurious self-shielded fixed-point jump exhibited by naive backward-Euler Newton across the steep $f_{\rm sh}(N_{\rm H_2})$ slope.

**Four-Level Grid-Refinement Study ($z=15$, `dln_n` $\in \{0.04, 0.02, 0.01, 0.005\}$, exact $2\times$ halving):**

Every tested configuration shows monotone, textbook first-order convergence ($p_{\rm obs} \in [1.007, 1.072]$, Roache safety factor $F_s = 1.25$). Reported $95\%$-style Roache GCI brackets use $U_{\rm GCI} = F_s |J_{0.005} - J_{0.01}| / (2^{p_{\rm use}} - 1)$ around the finest level $J_{0.005}$, alongside the first-order Richardson extrapolation $J_{\rm Rich} = 2 J_{0.005} - J_{0.01}$:

| Spectrum | Shielding | `0.04` | `0.02` | `0.01` | `0.005` | $p_{\rm obs}$ | $J_{\rm Rich}$ | GCI Band (`±rel`) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `BB_1e4` | `WHB11` | `243.68` | `232.94` | `227.66` | `225.05` | `1.014` | `222.44` | `[221.85, 228.25]` (`±1.42%`) |
| `BB_3e4` | `WHB11` | `6,773.67` | `6,217.89` | `5,947.65` | `5,814.69` | `1.023` | `5,681.72` | `[5,653.69, 5,975.68]` (`±2.77%`) |
| `BB_1e5` | `WHB11` | `11,038.46` | `9,976.53` | `9,470.32` | `9,223.81` | `1.038` | `8,977.30` | `[8,931.32, 9,516.30]` (`±3.17%`) |
| `FLAT` | `WHB11` | `6,937.19` | `6,292.18` | `5,983.15` | `5,832.13` | `1.033` | `5,681.11` | `[5,651.71, 6,012.55]` (`±3.09%`) |
| `BB_1e5` | `DB96` | `52,856.83` | `49,600.75` | `47,985.46` | `47,181.45` | `1.007` | `46,377.43` | `[46,185.43, 48,177.47]` (`±2.11%`) |
| `BB_1e5` | `LEGACY_075` | `80,555.98` | `72,413.74` | `68,538.32` | `66,655.00` | `1.041` | `64,771.67` | `[64,429.40, 68,880.59]` (`±3.34%`) |
| `BB_1e5` | `NONE` | `866.85` | `775.94` | `734.78` | `715.21` | `1.072` | `695.63` | `[693.02, 737.39]` (`±3.10%`) |

For `BB_1e5`, `WHB11`, $J_{21}=3\times 10^4$, `T(n=10^4)` converges to `0.124%` (`7,721.44` vs. `7,731.02 K` for `0.02` vs. `0.01`) and `0.057%` (`7,731.02` vs. `7,735.47 K` for `0.01` vs. `0.005`).

**Hot/Cold Classification Stability Across All 4 Refinement Levels (`BB_1e5`, `WHB11`, $z=15$, `3500 K` and `5000 K` cutoffs):**
- **Stably cold (`[F,F,F,F]`):** `subcritical_J1` (`min_T` $\in [252.2, 253.3]\text{ K}$), `below_crit_0p8Jc` (`7,981.23`, `[572.3, 693.7] K`), and `below_GCI_band_lo` (`8,931.32`, `[571.9, 696.6] K`).
- **Stably hot (`[T,T,T,T]`):** `above_crit_1p2Jc` (`11,971.84`, `[6,739.3, 7,049.1] K`) and `supercritical_J3e4` (`30,000`, `[6,739.1, 7,049.1] K`).
- **Refinement-sensitive transition (`[F,F,T,T]`):** `at_finest_GCI_band_hi` (`9,516.30`, `[571.8, 6,656.5] K`) and `at_dln002_Jcrit` (`9,976.53`, `[571.7, 6,933.8] K`) classify cold on coarse grids (`0.04, 0.02`) and hot on fine grids (`0.01, 0.005`). Thus hot/cold labels are only guaranteed refinement-invariant outside the discretization transition band (`< 8,931` cold, `> 11,038` hot across all 4 levels; `> 9,516` hot on the two finest levels).
- **Metallicity ablation (`J21=3e4, z=15`):** All 8 metallicity points (both `gas_only` and `with_dust`) retain identical hot/cold (`3500 K`) classification across all 4 levels (`stable = True`). The widest temperature spread sits at `Z=3e-4` with dust (`min_T` $\in [537.9, 2,180.6]\text{ K}$), still cold at every level.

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

Redshift dependence of `J_crit` (`BB_1e5`, `WHB11`, baseline `dln_n=0.02`) across $z=10\text{–}30$ is negligible (`9,976.54 -> 9,976.40`).

**Model-to-model comparison vs. Wolcott-Green, Haiman & Bryan (2017) `arXiv:1609.02142` Eq. `(8)`:**
At $k_{\rm H^-}=0$, WHB17 Eq. `(8)` yields $10^{-9.05} = 8.913\times 10^{-10}\text{ s}^{-1}$. Our one-zone solver yields $k_{\rm LW,crit}(0) = 9.991\times 10^{-9}$ (`dln_n=0.04`), $9.022\times 10^{-9}$ (`0.02`, ratio **`10.12×`**), $8.560\times 10^{-9}$ (`0.01`), and $8.336\times 10^{-9}\text{ s}^{-1}$ (`0.005`, ratio **`9.35×`**, GCI band **`[9.04×, 9.67×]`**). We report this strictly as a **comparison between distinct one-zone models**, not as an isolated measurement of any single chemistry-rate update: WHB17 (`arXiv:1609.02142` p. 3) differs simultaneously in species network (9 species including $\mathrm{He}/\mathrm{He}^+/\mathrm{He}^{++}$ vs. H-only ionization with constant neutral He), collapse background (top-hat DM overdensity with $z_{\rm ta}=17$ and constant $\rho_{\rm DM}$ after virialization vs. pure gas free-fall), ODE integrator (`lsodar` vs. first-order exponential-Euler splitting), and rate/cooling prescriptions (Kreckel+10, Stenrup+09, Lenzuni+91, Glover 2015a,b vs. SBH10 Appendix A, Galli & Palla 1998, Ripamonti & Abel 2004).

**Microphysics & Dynamical-Heating Ablations ($z=15$, `WHB11`):**
- Removing $\mathrm{H}^-$ photodetachment: `BB_1e4` `2,960.19` (**`12.708×`**), `BB_1e5` `10,015.76` (`1.004×`).
- Removing H collisional ionization: `BB_1e4` `73.20` (`0.314×`), `BB_1e5` `2,760.12` (`0.277×`).
- Removing three-body $\mathrm{H}_2$: unchanged (`1.000×`) because bottleneck occurs near $n\sim 10^3\text{–}10^4\text{ cm}^{-3}$.
- Removing $\mathrm{H}_2$ formation heating: `1.002×` / `1.007×`.
- Removing MSM96 low-density suppression: **`0.00`** for both spectra (reproduces legacy `solve.cpp`'s dead chemistry!).
- Dynamical heating ($\alpha_{\rm dyn} = 0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0$; $(\dot{M}_h/M_h)t_{\rm ff} = 1.5\alpha_{\rm dyn}$): monotonically reduces `BB_1e4` from `232.94` to `79.49` (`2.93×`) and `BB_1e5` from `9,976.53` to `5,643.96` (`1.77×`).
- Metallicity ($J_{21}=3\times 10^4, z=15$, two-level `[C II]`/`[O I]` neutral-H rates + dust with exact $T_{\rm CMB}=43.61\text{ K}$ floor): gas-only stays hot through $10^{-3}\,Z_\odot$ ($T_{\rm min}=6{,}917\text{ K}$), dropping to `59.6 K` at $3\times 10^{-3}\,Z_\odot$; with dust it stays hot through $10^{-4}\,Z_\odot$ (`6,163 K`), dropping to `604.4 K` at $3\times 10^{-4}\,Z_\odot$, `80.0 K` at $10^{-3}\,Z_\odot$, and approaching the CMB floor `45.9 K` at $10^{-2}\,Z_\odot$.

---

## 4. Eligible Candidate-Halo Snapshots (Common Time History, Exact Two-Point Correlation) and Conditional Seed-Mass Illustrations

**Common Time History (`t_rad = t_wind = t_ff(z)`):** Following Dijkstra, Ferrara & Mesinger (2014, `arXiv:1405.6743`, Eqs. `(5)–(8), (11), (15)–(17)` and footnote 4 `n = 60 Omega_b rho_crit (1+z)^3 / m_p`), **both** the LW photon rate $\langle Q_{\rm LW}(t)\rangle$ and the SN outflow radius $r_s(M,t)$ are evaluated at the **exact same common time** $t_{\rm eval} = t_{\rm ff}(z)$ (`83.55 Myr` at $z=10$, `47.62 Myr` at $z=15$, `31.67 Myr` at $z=20$, `22.98 Myr` at $z=25$). Because $Q_{\rm LW}(t)$ decreases monotonically while $r_s(t) \propto t^{2/5}$ increases monotonically, requiring $r_s(M, t_{\rm ff}) < r < r_{\rm LW}(M, t_{\rm ff})$ guarantees both $J_{\rm LW}(r, M, t) \ge J_{\rm crit}$ and $r > r_s(M, t)$ at **every instant** $t \in [0, t_{\rm ff}(z)]$.

**Exact Two-Point Halo Correlation Function (`revision-2`, `pc-4037-dcbh-solver/3`):** Replacing the superseded `revision-1` term $b_H b_M \sigma(r) D(z)\,[1+(0.05/r)^{0.9}]$ (capped at `500`), our primary clustering model computes the **exact linear matter two-point correlation function** directly from the Planck 2018 VI + EH98 power spectrum $P_0(k)$ via alias-free oscillatory Bessel-$j_0$ quadrature (log-spaced `GL(32)` for $k\le 2\pi/r$, $\pi/r$-aligned linear `GL(16)` panels for $k>2\pi/r$, tabulated on 128 log-spaced nodes in $r\in[10^{-3},100]\text{ cMpc}$, max table error `0.16%` across `[0.01, 10] cMpc`):
$$\xi_{\rm hh}^{\rm lin}(M_H, M, r, z) = \max\!\left(-1,\; b_{\rm ST}(M_H, z)\, b_{\rm ST}(M, z)\, D(z)^2\, \xi_{\rm mm}^{\rm lin}(r, 0)\right),$$
scaling strictly as $D(z)^2$ (DFM14 Eq. `(17)`), with the ad-hoc `1 + (0.05/r)^0.9` boost and arbitrary cap of `500` **completely removed**. We also implement the exact non-linear Eulerian bias formalism of Iliev et al. (2003, `arXiv:astro-ph/0209216`, Eqs. `(2), (5), (7)–(8)`, directly cited by D08 `arXiv:0810.0014` Eq. `(1)` and DFM14 Eq. `(11)`), correcting the printed typos in Iliev+03 Eqs. `(5), (7)` ($\xi-\sigma^2 \to \sigma^2-\xi$, confirmed by Eqs. `(3)&(9)`) and using $g=\max(0, 1+D(z)\delta_0)$ so the large-$r$ limit matches Mo & White (1996) `b_MW(M_1,z) b_MW(M_2,z) D(z)^2 xi_mm^lin(r,0)` (`d08_fig1_xi_benchmark` at $z=10, M=m=1.7\times 10^8\,M_\odot$: `NL/MW = 1.575, 1.238, 1.064, 1.027` at `r = 0.3, 1.0, 5.0, 10.0 cMpc`). At $z=10\text{–}25$ and $r=0.05\text{–}1.0\text{ cMpc}$, the dark-matter density field remains quasi-linear ($\sigma_{\rm lin}^2(r,z)=0.02\text{–}0.60$), while in our common-$t_{\rm ff}$ fiducial-wind scenarios **`100.0%` (`overlap_frac_M4 = 1.000`)** of the clean-LW pair integral lies in the overlapping Lagrangian regime $\xi_{\rm mm}^{\rm lin}(r,0) \ge 0.85 \min(\sigma_H^2,\sigma_M^2)$ where Iliev+03 exits its non-overlapping excursion-set domain (falling back to linear Mo & White bias, which sits `1.75×–1.91×` above `b_ST` linear theory).

Neighbor masses are integrated over $[M_4(z), 10^{14}\,M_\odot]$ using composite `16 × GL(16)` (`256` nodes); truncation checks against $M_{\rm max}=10^{13}\,M_\odot$ converge to `<1%` at $z=15\text{–}25$ (`1.128e-14` vs. `1.133e-14` at $z=15$; `8.124e-16` vs. `8.063e-16` at $z=20$; `6.397e-18` vs. `6.428e-18` at $z=25$). All counts below are **instantaneous eligible candidate-halo snapshot densities** ($\text{cMpc}^{-3}$ at redshift $z$, integrating DFM14 Eq. `(15)` with $P_{\rm gen}$ evaluated at $M_4(z)$ per Eq. `(16)`), **not** cumulative merger-tree black-hole remnant densities, and assume **zero luminosity scatter** ($\sigma_{\rm LW} = 0$, single-neighbor criterion).

| Scenario | Threshold Source | $J_{\rm crit}$ | $z=10$ | $z=15$ | $z=20$ | $z=25$ |
|---|---|---:|---:|---:|---:|---:|
| `computed_BB1e4_WHB11_lowwind` | solver (`BB_1e4`, $w=0.5$, $P_{\rm gen,20}=0.3$) | `232.94` | `3.77e-14` | `7.82e-10` | `1.07e-10` | `1.45e-12` |
| `computed_BB1e4_WHB11_fidwind` | solver (`BB_1e4`, $w=1.0$, $P_{\rm gen,20}=0.1$) | `232.94` | `2.29e-14` | `1.76e-13` | `9.83e-15` | `7.29e-17` |
| `computed_BB1e4_WHB11_nowind` | solver (`BB_1e4`, $w=0.0$, $P_{\rm gen,20}=0.1$) | `232.94` | `3.78e-14` | `4.51e-10` | `2.81e-10` | `1.46e-11` |
| `computed_BB1e4_adyn1_fidwind` | solver (`BB_1e4`, $\alpha_{\rm dyn}=1.0$, $w=1.0$) | `152.33` | `5.14e-12` | `9.16e-12` | `3.67e-13` | `2.69e-15` |
| `computed_BB1e5_WHB11_fidwind` | solver (`BB_1e5`, $w=1.0$) | `9,976.53` | `0.00` | `0.00` | `1.28e-113` | `1.26e-68` |
| `ref_DFM14_J300_fidwind` | fixed benchmark ($w=1.0$) | `300.00` | `3.42e-17` | `1.13e-14` | `8.06e-16` | `6.43e-18` |
| `ref_DFM14_J300_nowind` | fixed benchmark ($w=0.0$) | `300.00` | `3.44e-17` | `3.06e-11` | `4.25e-11` | `2.91e-12` |
| `ref_pessimistic_J1000_fesc05` | fixed bracket ($f_{\rm esc}=0.5, w=1.5$) | `1,000.00` | `0.00` | `9.54e-49` | `3.92e-42` | `2.22e-41` |

**Clustering Model Comparison (`clustering_model_comparison`, `cMpc^-3`):**

| Scenario | $z$ | `linear_xi_exact` (primary) | `iliev03_NL` (`ov=1.000`) | `dfm14_eq17_lin` (`b` at $z=10$) | Unclustered ($\xi=0$) | `old_sigD / lin` | `rev1_cap500 / lin` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `BB_1e4` `fidwind` | `10` | `2.29e-14` | `4.00e-14` | `2.29e-14` | `1.64e-15` | `2.60×` | `2.84×` |
| `BB_1e4` `fidwind` | `15` | `1.76e-13` | `3.23e-13` | `5.37e-14` | `1.13e-14` | `3.04×` | `3.60×` |
| `BB_1e4` `fidwind` | `20` | `9.83e-15` | `1.85e-14` | `1.40e-15` | `5.25e-16` | `3.49×` | `4.50×` |
| `BB_1e4` `fidwind` | `25` | `7.29e-17` | `1.39e-16` | `6.21e-18` | `3.23e-18` | `3.94×` | `5.52×` |
| `ref_J300` `fidwind` | `10` | `3.42e-17` | `5.99e-17` | `3.42e-17` | `2.30e-18` | `2.79×` | `3.01×` |
| `ref_J300` `fidwind` | `15` | `1.13e-14` | `2.08e-14` | `3.42e-15` | `6.87e-16` | `3.11×` | `3.66×` |
| `ref_J300` `fidwind` | `20` | `8.06e-16` | `1.52e-15` | `1.13e-16` | `4.12e-17` | `3.57×` | `4.54×` |
| `ref_J300` `fidwind` | `25` | `6.43e-18` | `1.23e-17` | `5.36e-19` | `2.74e-19` | `4.01×` | `5.53×` |

*Key physical notes:*
- Replacing only $b_H b_M \sigma(r) D(z)$ with exact linear $b_H b_M D(z)^2 \xi_{\rm mm}^{\rm lin}(r,0)$ lowers densities by `2.60×–3.94×` (`BB_1e4`) and `2.79×–4.01×` (`ref_J300`) across $z=10\text{–}25$; also removing `1+(0.05/r)^0.9` and cap `500` accounts for the full `2.84×–5.52×` (`BB_1e4`) and `3.01×–5.53×` (`ref_J300`) reduction vs. `revision-1`. Exact linear clustering boosts counts by `14×–24×` relative to unclustered Poisson ($\xi=0$).
- Common-time sensitivity at `ref_DFM14_J300_fidwind` (unrecalibrated $f_\star = 0.05$; DFM14 Appendix B cautions shorter burst ages overproduce the $z=8$ UV-LF unless $f_\star$ is lowered): common `t=10 Myr` gives `3.09e-4` ($z=10$), `1.87e-6` ($z=15$), `2.50e-9` ($z=20$), `9.34e-13` ($z=25$); common `t=4 Myr` gives `2.83e-3`, `5.01e-5`, `2.46e-7`, `4.15e-10`; the superseded mismatched `(10 Myr, t_ff)` gave `1.78e-5`, `6.74e-8`, `7.91e-11`, `3.50e-14`.
- Our deterministic $\sigma_{\rm LW}=0$, single-neighbor common-$t_{\rm ff}$ snapshots lie well below DFM14 Fig. 4 (`10^-10`–`10^-5` at $z=10$, `10^-12`–`10^-7` at $z=20$), which additionally includes $\sigma_{\rm LW}=0.4\text{ dex}$ lognormal luminosity scatter, multi-neighbor flux summation, and lower $J_{\rm crit}=30,100$ cases.
- Winds suppress `ref_DFM14_J300` by `1.01×` ($z=10$, dominated by $M>10^{13}\,M_\odot$ where $r_{\rm LW}\gg r_s$), `2,698×` ($z=15$), `5.27×10^4×` ($z=20$), and `4.53×10^5×` ($z=25$). (`computed_BB1e4_WHB11_lowwind` exceeds `nowind` at $z=15$ solely because it also raises $P_{\rm gen}(z=20)$ from `0.1` to `0.3`.) Using the solver's computed dynamical-heating threshold (`alpha_dyn=1.0`, `J_crit=152.33`) raises `BB_1e4` snapshots by `37×`–`225×` relative to `alpha_dyn=0`.

**Conditional Capped Seed-Mass Illustrations (`0.2 dex` bins, $10^3\text{–}10^7\,M_\odot$):**
Reported explicitly as **separate illustrations conditional on** the assumed hot collapse track (`BB_1e5, WHB11, J21=3e4, z=15, dln_n=0.02`, giving `T_eq(10^4 cm^-3) = 7,721.44 K`), assumed `f_acc`, `t_KH = 2 Myr`, Bullock+2001 spin-inflow scaling, and halo weights — **not** as unconditional cosmological $P(M_{\rm seed}\mid z)$ predictions. Primary rows weight each halo mass by $(\mathrm{d}n_{\rm ST}/\mathrm{d}\ln M_h)\,P_{\rm cand}(M_h, z)$ using `computed_BB1e4_WHB11_fidwind` at common $t_{\rm ff}(z)$ with exact linear $\xi_{\rm hh}^{\rm lin}$; unweighted ST-prior rows are shown alongside for comparison:
- `z10_facc10_GRcap_Pcand` ($w_{\rm tot}=2.29\times 10^{-14}$): `100.00%` in $[10^4, 10^6]\,M_\odot$, `(p16, med, p84) = (5.06, 5.42, 5.56)` dex.
- `z15_facc10_GRcap_Pcand` ($w_{\rm tot}=1.76\times 10^{-13}$): `99.98%` in $[10^4, 10^6]\,M_\odot$, `(4.81, 5.15, 5.49)` dex.
- `z20_facc10_GRcap_Pcand` ($w_{\rm tot}=9.83\times 10^{-15}$): `99.81%` in $[10^4, 10^6]\,M_\odot$, `(4.59, 4.93, 5.31)` dex.
- `z15_facc1_GRcap_Pcand`: `99.91%` in $[10^4, 10^6]\,M_\odot$, `(4.81, 5.11, 5.32)` dex.
- `z15_facc47_GRcap_Pcand`: `99.98%` in $[10^4, 10^6]\,M_\odot$, `(4.81, 5.15, 5.57)` dex.
- `z15_facc10_noGRcap_Pcand`: `96.43%` in $[10^4, 10^6]\,M_\odot$, `3.56%` above $10^6\,M_\odot$, `(4.81, 5.15, 5.57)` dex.
- `z15_facc10_GRcap_STonly` ($w_{\rm tot}=4.15$): `99.98%` in $[10^4, 10^6]\,M_\odot$, `(4.80, 5.13, 5.48)` dex.
- `z15_facc10_noGRcap_STonly`: `97.18%` in $[10^4, 10^6]\,M_\odot$, `2.80%` above $10^6\,M_\odot$, `(4.80, 5.13, 5.54)` dex.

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
