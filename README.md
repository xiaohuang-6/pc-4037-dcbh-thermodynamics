# PC-004037: Thermodynamic Viability and Cosmic Halo Number Density of Direct-Collapse Black Hole Seeds

**Scope:** **partial result** for Physics Commons problem **PC-004037** (*Astrophysics / galaxies-and-black-holes*, `has_checker: false`).

This repository provides a reproducible, deterministic, multi-layer certified framework analyzing:
1. Exact **35/35 zero-residual SymPy symbolic proofs** (`src/exact_symbolic_proofs.py`, `data/symbolic_proofs.json`) covering flat-$\Lambda$CDM virial scaling, linear growth ODE, top-hat window and Press–Schechter / Sheth–Tormen normalization, Jeans / Bonnor–Ebert / entropy / critical polytropic index $\gamma_{\rm eff} = 4/3$, dynamical heating rate balance, two-step $\mathrm{H}^-$ QSSA equilibrium and $(k_{\rm LW}, k_{\rm H^-})$ critical curve, WHB11 vs. DB96 vs. legacy shielding ratios, Eddington Kelvin–Helmholtz timescale and post-Newtonian GR instability scaling, Dijkstra–Ferrara–Mesinger (2014) Poisson survival identity, and exact analytic predictions for the legacy synthetic archive.
2. **Zero-warning ISO C++17 deterministic numerical solver** (`src/dcbh_solver.cpp`, compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`, output `data/dcbh_results.json`): Planck 2018 VI Table 2 flat $\Lambda$CDM cosmology, Eisenstein & Hu (1998) baryonic transfer function, Heath (1977) growth factor, Press–Schechter / Sheth–Tormen / Tinker et al. (2008) HMFs, baryon streaming velocity ($v_{\rm bc}$) shift, stiff-stable exponential-Euler + implicit-$T$ one-zone primordial collapse network (with WHB11 / DB96 / legacy / optically-thin shielding, $T_\star = 10^4, 3\times 10^4, 10^5\text{ K}$ blackbody and flat spectra, $(k_{\rm LW}, k_{\rm H^-})$ critical curve, dynamical heating, two-level `[C II]`/`[O I]` + dust cooling with CMB floor, and microphysics ablations), Dijkstra–Ferrara–Mesinger (2014) clustered-neighbor comoving DCBH number density $n_{\rm DCBH}(z)$, and deterministic birth-mass distributions $P(M_{\rm seed}\mid z)$ in 0.2 dex bins from $10^3$ to $10^7\,M_\odot$ with Haemmerlé (2021) GR instability cap.
3. **80-dps `mpmath` and 50-digit `python-flint` Arb certification** (`src/arb_certify.py`, `data/arb_cert_results.json`) cross-checking the C++17 solver and certifying fundamental structure-formation constants, shielding factors, and accretion scales.
4. **Read-only legacy synthetic archive audit** (`src/audit_legacy.py`, `data/legacy_archive_summary.json`, zero raw rows or third-party source redistributed) proving that all 33,554,432 simulated halos in the prior synthetic toy harness suffered dead chemistry (`0/18` deterministic sweeps across `LW = 0..10^4` trigger the molecular stage).
5. **Computed primary-source audit** (`src/audit_primary_sources.py`, `data/primary_source_audit.json`, zero hardcoded `verified`/`confirmed` booleans) split strictly into `checked_by_calculation` (`10/14` matches, `4` visually confirmed printed discrepancies/discontinuities) and `manual_reading_only` (`8` entries), citing PDF-printed equation numbers only.
6. **22/22 real mathematical, astrophysical, and manifest tamper tests** (`src/tamper_suite.py`), SHA-256 manifest (`manifest.json`, `src/build_manifest.py`), and `verify.sh` full gate (refuses `python3 -O`, enforces `PYC_COUNT=0`, `LEAK_HITS=0`, and byte-identical C++17 replay).

## Quick Verification

```bash
bash verify.sh
```

Every verification script strictly refuses `python3 -O`. No compiled binaries, bytecode, PDFs, `.tex` sources, or raw legacy archive rows are tracked.

## Key Verified Results

- **Critical UV flux ($z=15$, WHB11 Eq. `(10)`, $N_{\rm H_2} = 0.25\lambda_J n_{\rm H_2}$):** $J_{\rm crit} = 232.94$ (`BB_1e4`, Pop II proxy), $6{,}217.89$ (`BB_3e4`), $6{,}292.18$ (`FLAT`), and $9{,}976.53$ (`BB_1e5`, Pop III proxy; step-halving `9,470.32`, `5.35%`; `T_1e4` at $J_{21}=3\times 10^4$ converges to `0.124%`). Switching to DB96 (`alpha=2`) raises $J_{\rm crit}$ by `1.44×` (`BB_1e4`) to `4.97×` (`BB_1e5`); legacy `(1+x)^(-0.75)` raises it by `2.06×` to `7.26×`.
- **Microphysics ablations:** Dropping $\mathrm{H}^-$ photodetachment inflates `BB_1e4` $J_{\rm crit}$ by `12.71×` (`232.94 -> 2,960.19`) vs. only `1.004×` for `BB_1e5`; dropping H collisional ionization lowers $J_{\rm crit}$ to `0.314×` / `0.277×`; dropping MSM96 low-density suppression collapses $J_{\rm crit} \to 0.00$ identically; dynamical heating ($\alpha_{\rm dyn}: 0 \to 3$) lowers $J_{\rm crit}$ by `2.93×` (`BB_1e4`) and `1.77×` (`BB_1e5`).
- **Critical metallicity ($J_{21} = 3\times 10^4, z=15$, exact CMB floor $T_{\rm CMB}=43.61\text{ K}$):** Gas-only `[C II]`/`[O I]` stays hot through $10^{-3}\,Z_\odot$ ($T_{\rm min}=6{,}917\text{ K}$) and drops to $59.6\text{ K}$ at $3\times 10^{-3}\,Z_\odot$; adding dust cooling triggers collapse to $604.4\text{ K}$ at $3\times 10^{-4}\,Z_\odot$ and $80.0\text{ K}$ at $10^{-3}\,Z_\odot$.
- **Comoving number density $n_{\rm DCBH}(z)$ ($\text{cMpc}^{-3}$):** Fiducial DFM14-like (`J_crit=300`, `wind_scale=1.0`) gives `1.72e-5` ($z=10$), `2.03e-7` ($z=15$), `3.17e-10` ($z=20$), `1.82e-13` ($z=25$); removing SN galactic winds raises $n_{\rm DCBH}$ by `49×` ($z=10$), `202×` ($z=15$), and `2,452×` ($z=20$). The `pessimistic_J1000_fesc05` bracket yields `0.0` (single-neighbor wind sterilization covers the entire $J_{21}\ge 1000$ zone).
- **Birth-mass distribution ($0.2$ dex bins, $10^3\text{–}10^7\,M_\odot$):** With Haemmerlé (2021) GR cap, `99.80%–100.00%` of viable seeds lie in $[10^4, 10^6]\,M_\odot$ (median $\log_{10}(M/M_\odot) = 5.41, 5.13, 4.92$ at $z=10,15,20$). Removing the GR cap spills `2.80%` above $10^6\,M_\odot$ at $z=15$.
- **Primary-source discrepancies:** `CALC-08` (`arXiv:0906.4773` Eq. `(6)`, p. 6 printed typo $\mathrm{d}\rho_b/\mathrm{d}t = \mathrm{d}\rho_b/t_{\rm ff}$), `CALC-09` (`arXiv:0906.4773` Appendix `(7)`, p. 14 `+10.19%` jump at $6700\text{ K}$ and ambiguous `log`), `CALC-11` (`arXiv:0906.4773` Appendix `(21)`, p. 15 `+13.17%` jump at $10^4\text{ K}$), and `CALC-12` (`arXiv:1609.02142` Eq. `(5)`, p. 4 spurious $n_{\rm H^-}$ factor turning $k_{\rm H^-}$ into a volumetric rate).

## What Remains Open

3D radiation-hydrodynamics turbulence, magnetic fields, angular-momentum transport, binary/multi-object fragmentation and mergers, X-ray/photoevaporation feedback, inhomogeneous IGM metal-enrichment geometry, non-LTE $\mathrm{H}_2$ rovibrational level populations, and direct forward-modeling against JWST high-$z$ AGN/LRD luminosity functions are **not** solved here and remain open.

## License

Code is licensed under **Apache-2.0**; prose and derived numerical data are licensed under **CC BY 4.0**. See [LICENSE](LICENSE).

## Contributor

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | `xiaohuang-6` | solver
