# Week 11: CALPHAD — Redlich–Kister, sublattices and Gibbs-energy minimization

From a thermodynamic database to a phase diagram, with each step checked. The Gibbs energies of Cu–Ni (COST507) and Pb–Sn are written by hand from their TDB files (piecewise SGTE functions for the pure elements, Redlich–Kister excess terms, the Inden–Hillert–Jarl magnetic term) and agree with pycalphad to 3×10⁻⁹ J/mol for Cu–Ni and 2×10⁻¹¹ J/mol for Pb–Sn; that is program verification. The equilibria are then this run's own: a convex hull over all phases finds where the two-phase regions are, Newton's method on the equal chemical potentials refines each tie line to machine precision, and fsolve finds the Pb–Sn eutectic as the one temperature where three phases coexist. Comparing the calculated diagrams with experiment is model validation, a separate question: the two ends of the Cu–Ni tie line at 1250 °C are 0.7 and 2.2 wt% off the textbook values, and the Pb–Sn eutectic is 1.6 K low. With pycalphad, Cu–Mg shows how a sublattice model places antisite defects in the Laves phase Cu₂Mg, and how the same phase comes back as "stable" above 2836 K through an extrapolation artefact.

The executed notebook [`work/lab11.ipynb`](work/lab11.ipynb) shows every number and figure; [`work/lab11.html`](work/lab11.html) is the same notebook as a web page. The TDB files are read from the installed pycalphad package and are not part of this repository.

## Tasks

| Task | What is done | Checked against |
|---|---|---|
| 0 | SGTE reference states, melting points and entropies of fusion; Redlich–Kister excess terms; the magnetic term of Ni and Cu–Ni; sublattice composition and entropy; wt% conversions | the SER condition H(298.15 K) = 0; pycalphad's melting points; hand values |
| 1 | The hand-written Gibbs energies of Pb–Sn (three phases) and Cu–Ni (two phases, magnetic) at many (T, x); the complex-step G′ | pycalphad's GM; ΔR·T·ln 2 for the other gas constant; central differences |
| 2 | Cu–Ni tie lines at 1400–1700 K by hull and Newton, with and without magnetism; the 1250 °C tie line; the low-temperature fcc miscibility gap and its critical point | pycalphad's `equilibrium`; G″ = G‴ = 0; the textbook tie line (experiment) |
| 3 | The Pb–Sn hull of three phases; the eutectic from four equations; the phase diagram by continuation; the lever rule for Pb–40 wt% Sn | pycalphad's `equilibrium`; the experimental eutectic (183 °C, 18.3 / 61.9 / 97.8 wt% Sn) |
| 4 | Cu–Mg with pycalphad: invariant temperatures, Cu₂Mg site fractions, the Laves phase up to 3600 K; the sensitivity of the Pb–Sn eutectic to each L₀ | the mass balance of the site fractions; a second database, COST507 |

## Key results

- **Program verification.** The hand-written Gibbs energies agree with pycalphad to 2.2×10⁻¹¹ J/mol (Pb–Sn, round-off) and 2.9×10⁻⁹ J/mol (Cu–Ni with its magnetic term, up to 847.78 J/mol). The second difference is not round-off: pycalphad adds 10⁻⁹ K to T_C to avoid a division by zero, and with the same shift it falls to 5.8×10⁻¹¹ J/mol. With the CODATA gas constant instead of pycalphad's 8.3145 the difference is exactly ΔR·T·ln 2. The Cu–Ni tie lines agree with pycalphad's `equilibrium` to 10⁻⁹ or better.
- **The pure elements.** The SGTE functions give H = 0 at 298.15 K for Cu, and for Ni only with its magnetic term (1839.07 J/mol without). The melting points of Cu, Ni, Pb and Sn are 1357.77, 1728.25, 600.65 and 505.06 K, the same as pycalphad's, and the entropies of fusion 9.768, 10.114, 7.948 and 13.917 J/(mol·K). For Ni they include the magnetic term of the solid, −1.69 J/mol there; without it they would be 1728.085 K and 10.110.
- **Cu–Ni.** At 1250 °C the liquid holds 30.78 and the solid 44.67 wt% Ni against the textbook's 31.5 and 42.5, and a Cu–35 wt% Ni alloy is 0.304 solid against 0.32. Below 644 K the fcc phase separates; the critical point is (0.6052, 644.19 K), and magnetism pushes the Ni side out (639.79 K without it).
- **Pb–Sn.** The eutectic is at 454.5621 K (181.41 °C) with 61.66, 16.99 and 95.80 wt% Sn in the three phases; the experiment says 183 °C and 61.9, 18.3, 97.8 wt%. The temperature is off by 1.59 K but the solid solubilities by 1.31 and 2.00 wt%. Shifting the liquid's L₀ by +117.0 J/mol moves the eutectic onto 183 °C, so one kelvin on the phase diagram asks for tens of J/mol of thermodynamic accuracy. It repairs only the temperature: the solids stay at 17.28 and 95.74 wt%.
- **Sublattices and extrapolation.** In Cu–Mg (pycalphad) the five invariants are at 992.0, 1070.6, 824.5, 840.8 and 759.6 K. Stoichiometric Cu₂Mg at 1000 K carries both antisite defects (y′_Mg = 0.0013418 and y″_Cu = 0.0026836, twice as much because there are half as many Mg sites). The same Laves phase melts at 1070.6 K and becomes stable again from 2836.2 K, an artefact of its heat-capacity polynomial; COST507's LAVES_C15 does the same from 2832.6 K.

Sources: SGTE functions of the pure elements (Dinsdale, Calphad 15, 317 (1991)); Cu–Ni from an Mey, Calphad 16, 255 (1992), in COST507; Pb–Sn from Ngai and Chang, Calphad 5, 267 (1981); Cu–Mg from Liang et al., Calphad 22, 527 (1998), with the parameters of Coughanowr et al., Z. Metallkd. 82, 574 (1991). The experimental tie line and eutectic are the values commonly used in textbooks (Callister, *Materials Science and Engineering*).

## Validation

Each value, next to an independent check where there is one: pycalphad, a closed form, a second method, a difference quotient, experiment (model validation) or a hand calculation.

| Task | Quantity | This run | Check | Check from | Rel. diff |
|---|---|---|---|---|---|
| 0 | H of GHSERCU, 298.15 K (J/mol) | 0.0016816883 | 0 | SER: H(298.15 K) = 0 | 1.7×10⁻³\* |
| 0 | H of GHSERNI + magnetic (J/mol) | −0.0032861465 | 0 | SER: H(298.15 K) = 0 | 3.3×10⁻³\* |
| 0 | Tm of Ni (K) | 1728.2529 | 1728.2529 | pycalphad, G\_liq = G\_sol | 5.1×10⁻¹⁴ |
| 0 | dS\_fus of Ni | 10.114043 |  |  |  |
| 0 | Cu-Ni fcc EG, x = 0.5, 1500 K | 3295.2438 | 3295.2438 | EH - T ES | 0 |
| 0 | Tc of Cu-Ni fcc, x = 0.5 (K) | 82.625 | 82.625 | 316.5 + 0.25 (-935.5) | 0 |
| 0 | S\_conf (Cu,Mg)2(Cu,Mg)1, random | 5.2922971 | 5.2922971 | ideal mixing of 1/3 | 1.7×10⁻¹⁶ |
| 1a | Pb-Sn: max \|G - pycalphad\| (J/mol) | 2.1827873×10⁻¹¹ | 0 | pycalphad calculate | 2.2×10⁻¹¹\* |
| 1a | Pb-Sn with CODATA R: max diff | 0.01813786 | 0.01813786 | dR T ln 2 (700 K, x = 1/2) | 5.6×10⁻¹⁰ |
| 1b | Cu-Ni: max \|G - pycalphad\| (J/mol) | 2.9322109×10⁻⁹ | 0 | pycalphad calculate | 2.9×10⁻⁹\* |
| 1b | Cu-Ni fcc, T\_C + 1e-9 K: max diff | 5.8207661×10⁻¹¹ | 0 | pycalphad calculate | 5.8×10⁻¹¹\* |
| 1c | central difference error, h = 1e-06 | 1.2069358×10⁻⁷ |  |  |  |
| 2a | liquid x\_Ni, 1523.15 K | 0.32501192 | 0.32501192 | pycalphad equilibrium | 4.1×10⁻¹¹ |
| 2a | fcc x\_Ni, 1523.15 K | 0.46637755 | 0.46637755 | pycalphad equilibrium | 2.7×10⁻¹⁰ |
| 2b | liquid at 1250 C (wt% Ni) | 30.783297 | 31.5 | textbook (experiment) | 2.3×10⁻² |
| 2b | fcc at 1250 C (wt% Ni) | 44.667116 | 42.5 | textbook (experiment) | 5.1×10⁻² |
| 2b | solid mass fraction, Cu-35 wt% Ni | 0.30371348 | 0.32 | textbook (experiment) | 5.1×10⁻² |
| 2c | critical T, with magnetism (K) | 644.18963 | 644.18963 | fsolve G'' = G''' = 0 | 2.5×10⁻¹² |
| 2c | critical x, with magnetism | 0.60524677 | 0.60524651 | fsolve G'' = G''' = 0 | 4.3×10⁻⁷ |
| 2c | critical T, without magnetism (K) | 639.78666 | 639.78666 | fsolve G'' = G''' = 0 | 4.0×10⁻¹³ |
| 3b | eutectic T\_E (K) | 454.56206 | 454.56203 | pycalphad, bisection | 5.6×10⁻⁸ |
| 3b | eutectic T\_E against 183 C (K) | 454.56206 | 456.15 | experiment | 3.5×10⁻³ |
| 3b | eutectic liquid (wt% Sn) | 61.660192 | 61.9 | experiment | 3.9×10⁻³ |
| 3b | alpha at T\_E (wt% Sn) | 16.990077 | 18.3 | experiment | 7.2×10⁻² |
| 3b | beta at T\_E (wt% Sn) | 95.803732 | 97.8 | experiment | 2.0×10⁻² |
| 3b | max residual (J/mol) | 1.0913936×10⁻¹¹ | 0 | four equations | 1.1×10⁻¹¹\* |
| 3d | primary alpha, Pb-40 wt% Sn | 0.48489223 | 0.50229358 | experimental compositions | 3.5×10⁻² |
| 4a | Cu2Mg congruent melting | 1070.6371 |  |  |  |
| 4a | Cu2Mg y'\_Mg, x = 1/3, 1000 K | 0.0013418115 | 0.0013418115 | mass balance: y"\_Cu / 2 | 7.2×10⁻¹⁴ |
| 4b | Cu2Mg stable again (K) | 2836.2114 |  |  |  |
| 4b | COST507: LAVES\_C15 stable again (K) | 2832.5968 |  |  |  |
| 4c | liquid dL0 for T\_E = 456.15 K (J/mol) | 117.0277 |  |  |  |

<details>
<summary>Full summary table (108 rows, as printed at the end of the notebook)</summary>

`05` is the value printed in the course's reference solution (not included in this repository). A `*` in `Rel. diff` means the check value is 0 and the absolute value is shown. Rows checked against experiment measure the model, not the program.

| Task | Quantity | This run | Check | Check from | Rel. diff | 05 |
|---|---|---|---|---|---|---|
| 0 | H of GHSERCU, 298.15 K (J/mol) | 0.0016816883 | 0 | SER: H(298.15 K) = 0 | 1.7×10⁻³\* | 0.00 |
| 0 | S of GHSERCU, 298.15 K | 33.150002 | 33.150002 | difference of G | 1.2×10⁻¹⁰ | 33.150 |
| 0 | Cp of GHSERCU, 298.15 K | 24.447048 | 24.44706 | second difference of G | 4.6×10⁻⁷ | 24.45 |
| 0 | H of GHSERNI + magnetic (J/mol) | −0.0032861465 | 0 | SER: H(298.15 K) = 0 | 3.3×10⁻³\* | 0.00 |
| 0 | Tm of Cu (K) | 1357.77 | 1357.77 | pycalphad, G\_liq = G\_sol | 1.7×10⁻¹³ | 1357.770 |
| 0 | Tm of Ni (K) | 1728.2529 | 1728.2529 | pycalphad, G\_liq = G\_sol | 5.1×10⁻¹⁴ | 1728.085 |
| 0 | Tm of Pb (K) | 600.65 | 600.65 | pycalphad, G\_liq = G\_sol | 2.2×10⁻¹³ | 600.650 |
| 0 | Tm of Sn (K) | 505.06001 | 505.06001 | pycalphad, G\_liq = G\_sol | 2.3×10⁻¹⁶ | 505.060 |
| 0 | dS\_fus of Cu | 9.7684288 |  |  |  | 9.768 |
| 0 | dS\_fus of Ni | 10.114043 |  |  |  | 10.110 |
| 0 | dS\_fus of Pb | 7.9479635 |  |  |  | 7.948 |
| 0 | dS\_fus of Sn | 13.917394 |  |  |  | 13.917 |
| 0 | Cu-Ni fcc EG, x = 0.5, 1500 K | 3295.2438 | 3295.2438 | EH - T ES | 0 | 3295.24 |
| 0 | Cu-Ni fcc EG, x = 0.3, 600 K | 2000.0013 |  |  |  | 2000.0 |
| 0 | Pb-Sn liquid EG, x = 0.7, 456 K | 1191.7847 |  |  |  | 1191.78 |
| 0 | G\_mag of Ni, 300 K (J/mol) | −870.9326 |  |  |  | -870.93 |
| 0 | G\_mag of Ni, 633 K (J/mol) | −97.690421 |  |  |  | -97.69 |
| 0 | G\_mag of Ni, 1000 K (J/mol) | −15.109132 |  |  |  | -15.11 |
| 0 | Tc of Cu-Ni fcc, x = 0.5 (K) | 82.625 | 82.625 | 316.5 + 0.25 (-935.5) | 0 | 82.6 |
| 0 | S\_conf (Cu,Mg)2(Cu,Mg)1, random | 5.2922971 | 5.2922971 | ideal mixing of 1/3 | 1.7×10⁻¹⁶ | 5.292 |
| 0 | S\_conf, antisite defects | 0.10804549 |  |  |  | 0.108 |
| 0 | 31.5 wt% Ni as x\_Ni | 0.33238684 |  |  |  | 0.3324 |
| 0 | 42.5 wt% Ni as x\_Ni | 0.44451838 |  |  |  | 0.4459 |
| 0 | 35 wt% Ni as x\_Ni | 0.36828007 |  |  |  | 0.3683 |
| 0 | 18.3 wt% Sn as x\_Sn | 0.28107167 |  |  |  | 0.2811 |
| 0 | 61.9 wt% Sn as x\_Sn | 0.73929487 |  |  |  | 0.7393 |
| 0 | 97.8 wt% Sn as x\_Sn | 0.98727611 |  |  |  | 0.9873 |
| 1a | Pb-Sn: max \|G - pycalphad\| (J/mol) | 2.1827873×10⁻¹¹ | 0 | pycalphad calculate | 2.2×10⁻¹¹\* | 1.5e-11 |
| 1a | Pb-Sn with CODATA R: max diff | 0.01813786 | 0.01813786 | dR T ln 2 (700 K, x = 1/2) | 5.6×10⁻¹⁰ | 1.8e-2 |
| 1b | Cu-Ni: max \|G - pycalphad\| (J/mol) | 2.9322109×10⁻⁹ | 0 | pycalphad calculate | 2.9×10⁻⁹\* | 2.9e-9 |
| 1b | Cu-Ni fcc, T\_C + 1e-9 K: max diff | 5.8207661×10⁻¹¹ | 0 | pycalphad calculate | 5.8×10⁻¹¹\* |  |
| 1b | largest \|G\_mag\| (J/mol) | 847.77908 |  |  |  | 847.78 |
| 1c | complex-step G' (J/mol) | 6543.7802 |  |  |  | 6543.780176677770 |
| 1c | central difference error, h = 1e-02 | 0.63214401 |  |  |  | 0.632 |
| 1c | central difference error, h = 1e-05 | 6.663895×10⁻⁷ |  |  |  | 6.7e-7 |
| 1c | central difference error, h = 1e-06 | 1.2069358×10⁻⁷ |  |  |  | 1.2e-7 |
| 2a | liquid x\_Ni, 1400 K | 0.071445618 | 0.071445618 | pycalphad equilibrium | 9.8×10⁻¹⁴ | 0.071446 |
| 2a | fcc x\_Ni, 1400 K | 0.10923385 | 0.10923385 | pycalphad equilibrium | 9.8×10⁻¹⁴ | 0.109234 |
| 2a | liquid x\_Ni, 1450 K | 0.16490385 |  |  |  | 0.164904 |
| 2a | fcc x\_Ni, 1450 K | 0.25004393 |  |  |  | 0.250044 |
| 2a | liquid x\_Ni, 1500 K | 0.27033809 |  |  |  | 0.270338 |
| 2a | fcc x\_Ni, 1500 K | 0.3984852 |  |  |  | 0.398485 |
| 2a | liquid x\_Ni, 1523.15 K | 0.32501192 | 0.32501192 | pycalphad equilibrium | 4.1×10⁻¹¹ | 0.325012 |
| 2a | fcc x\_Ni, 1523.15 K | 0.46637755 | 0.46637755 | pycalphad equilibrium | 2.7×10⁻¹⁰ | 0.466378 |
| 2a | liquid x\_Ni, 1550 K | 0.39502201 |  |  |  | 0.395022 |
| 2a | fcc x\_Ni, 1550 K | 0.54201732 |  |  |  | 0.542017 |
| 2a | liquid x\_Ni, 1600 K | 0.54878403 | 0.54878402 | pycalphad equilibrium | 2.7×10⁻¹⁰ | 0.548784 |
| 2a | fcc x\_Ni, 1600 K | 0.67285247 | 0.67285247 | pycalphad equilibrium | 1.8×10⁻¹⁰ | 0.672852 |
| 2a | liquid x\_Ni, 1650 K | 0.72600366 |  |  |  | 0.726004 |
| 2a | fcc x\_Ni, 1650 K | 0.79811424 |  |  |  | 0.798114 |
| 2a | liquid x\_Ni, 1700 K | 0.90409853 | 0.90409853 | pycalphad equilibrium | 4.4×10⁻¹⁵ | 0.904099 |
| 2a | fcc x\_Ni, 1700 K | 0.9261974 | 0.9261974 | pycalphad equilibrium | 3.6×10⁻¹⁵ | 0.926197 |
| 2a | without magnetism: liquid change, 1700 K | 0.00033683175 |  |  |  | 3.4e-4 |
| 2a | max Newton steps | 3 |  |  |  | 3 |
| 2b | liquid at 1250 C (wt% Ni) | 30.783297 | 31.5 | textbook (experiment) | 2.3×10⁻² | 30.78 |
| 2b | fcc at 1250 C (wt% Ni) | 44.667116 | 42.5 | textbook (experiment) | 5.1×10⁻² | 44.67 |
| 2b | solid mass fraction, Cu-35 wt% Ni | 0.30371348 | 0.32 | textbook (experiment) | 5.1×10⁻² | 0.304 |
| 2c | fcc gap with magnetism, 400 K (x1) | 0.10879372 |  |  |  | 0.10879 |
| 2c | fcc gap with magnetism, 400 K (x2) | 0.97746384 |  |  |  | 0.97746 |
| 2c | fcc gap with magnetism, 500 K (x1) | 0.21746803 |  |  |  | 0.21747 |
| 2c | fcc gap with magnetism, 500 K (x2) | 0.94767747 |  |  |  | 0.94768 |
| 2c | fcc gap with magnetism, 550 K (x1) | 0.29535511 |  |  |  | 0.29536 |
| 2c | fcc gap with magnetism, 550 K (x2) | 0.88767545 |  |  |  | 0.88768 |
| 2c | fcc gap with magnetism, 600 K (x1) | 0.3930342 |  |  |  | 0.39303 |
| 2c | fcc gap with magnetism, 600 K (x2) | 0.80727341 |  |  |  | 0.80727 |
| 2c | fcc gap with magnetism, 620 K (x1) | 0.44819593 |  |  |  | 0.44820 |
| 2c | fcc gap with magnetism, 620 K (x2) | 0.75773494 |  |  |  | 0.75773 |
| 2c | fcc gap with magnetism, 640 K (x1) | 0.53991105 |  |  |  | 0.53991 |
| 2c | fcc gap with magnetism, 640 K (x2) | 0.67000948 |  |  |  | 0.67001 |
| 2c | fcc gap without magnetism, 600 K (x1) | 0.40622339 |  |  |  | 0.40622 |
| 2c | critical T, with magnetism (K) | 644.18963 | 644.18963 | fsolve G'' = G''' = 0 | 2.5×10⁻¹² | 644.19 |
| 2c | critical x, with magnetism | 0.60524677 | 0.60524651 | fsolve G'' = G''' = 0 | 4.3×10⁻⁷ | 0.6053 |
| 2c | critical T, without magnetism (K) | 639.78666 | 639.78666 | fsolve G'' = G''' = 0 | 4.0×10⁻¹³ | 639.79 |
| 3a | hull at 455 K: liquid lower end | 0.736 |  |  |  | 0.736 |
| 3a | hull at 455 K: liquid upper end | 0.7405 |  |  |  | 0.7405 |
| 3b | eutectic T\_E (K) | 454.56206 | 454.56203 | pycalphad, bisection | 5.6×10⁻⁸ | 454.5621 |
| 3b | eutectic T\_E against 183 C (K) | 454.56206 | 456.15 | experiment | 3.5×10⁻³ |  |
| 3b | eutectic liquid x\_Sn | 0.73733265 |  |  |  | 0.737333 |
| 3b | eutectic liquid (wt% Sn) | 61.660192 | 61.9 | experiment | 3.9×10⁻³ | 61.66 |
| 3b | alpha at T\_E (wt% Sn) | 16.990077 | 18.3 | experiment | 7.2×10⁻² | 16.99 |
| 3b | beta at T\_E (wt% Sn) | 95.803732 | 97.8 | experiment | 2.0×10⁻² | 95.80 |
| 3b | max residual (J/mol) | 1.0913936×10⁻¹¹ | 0 | four equations | 1.1×10⁻¹¹\* | 1e-11 |
| 3b | fcc end of L + fcc at 455 K | 0.26264176 | 0.26264176 | pycalphad equilibrium | 7.8×10⁻¹⁰ | 0.262642 |
| 3b | bct end of fcc + bct at 454 K | 0.97565208 | 0.97565208 | pycalphad equilibrium | 2.4×10⁻¹⁰ | 0.975652 |
| 3c | alpha + beta at 300 K: alpha end | 0.045699539 |  |  |  | about 0.04 |
| 3d | primary alpha, Pb-40 wt% Sn | 0.48489223 | 0.50229358 | experimental compositions | 3.5×10⁻² | 0.485 |
| 3d | total alpha below T\_E | 0.70804649 | 0.72704403 | experimental compositions | 2.6×10⁻² | 0.708 |
| 4a | L -> fcc + Cu2Mg (eutectic) | 992.01393 |  |  |  | 992.0 |
| 4a | Cu2Mg congruent melting | 1070.6371 |  |  |  | 1070.6 |
| 4a | L -> Cu2Mg + CuMg2 (eutectic) | 824.48387 |  |  |  | 824.5 |
| 4a | CuMg2 congruent melting | 840.82012 |  |  |  | 840.8 |
| 4a | L -> CuMg2 + hcp (eutectic) | 759.57794 |  |  |  | 759.6 |
| 4a | Cu2Mg y'\_Mg, x = 0.3333, 1000 K | 0.0013171198 |  |  |  | 0.001317 |
| 4a | Cu2Mg y"\_Cu, x = 0.3333, 1000 K | 0.0027342396 |  |  |  | 0.002734 |
| 4a | x from the site fractions | 0.3333 | 0.3333 | the condition x = 0.3333 | 0 |  |
| 4a | Cu2Mg y'\_Mg, x = 1/3, 1000 K | 0.0013418115 | 0.0013418115 | mass balance: y"\_Cu / 2 | 7.2×10⁻¹⁴ |  |
| 4b | Cu2Mg melting at x = 1/3 (K) | 1070.6372 | 1070.6371 | bisection on liquid > 1/2 | 4.5×10⁻⁸ | 1070.637 |
| 4b | Cu2Mg stable again (K) | 2836.2114 |  |  |  | 2836.211 |
| 4b | COST507: LAVES\_C15 stable again (K) | 2832.5968 |  |  |  |  |
| 4c | T\_E shift, LIQUID dL0 = -500 (K) | −7.0947963 |  |  |  | -7.10 |
| 4c | T\_E shift, LIQUID dL0 = +500 (K) | 6.5785183 |  |  |  | +6.58 |
| 4c | T\_E shift, LIQUID dL0 = -1000 (K) | −14.639489 |  |  |  | -14.64 |
| 4c | T\_E shift, LIQUID dL0 = +1000 (K) | 12.601742 |  |  |  | +12.60 |
| 4c | T\_E shift, FCC\_A1 dL0 = -1000 (K) | 5.2557965 |  |  |  | +5.26 |
| 4c | T\_E shift, FCC\_A1 dL0 = +1000 (K) | −3.9034347 |  |  |  | -3.90 |
| 4c | T\_E shift, BCT\_A5 dL0 = -1000 (K) | 1.326074 |  |  |  | +1.33 |
| 4c | T\_E shift, BCT\_A5 dL0 = +1000 (K) | −0.96409462 |  |  |  | -0.96 |
| 4c | liquid dL0 for T\_E = 456.15 K (J/mol) | 117.0277 |  |  |  | 117.0 |

</details>

## Differences from the course's reference solution

Every number of the course's reference solution that this run computes agrees with it to the digits it gives, except the first three points and entries at round-off level; the notebook's last section has the details:

- **42.5 wt% Ni is x_Ni = 0.44452**, not 0.4459 (the assignment's own molar masses give 0.72410/1.62896).
- **The melting point of Ni is 1728.25 K** with ΔS_fus = 10.114 J/(mol·K), not 1728.085 K and 10.110, which leave out the magnetic term of the solid.
- **Last digits.** The critical composition of the fcc gap is 0.6052, not 0.6053; ΔL₀ = −500 J/mol of the liquid shifts T_E by −7.09 K, not −7.10; the α end at 300 K is 0.0457, given as "about 0.04".
- **COST507 above 3000 K.** The assignment evaluates it at 3000–4000 K, but the file defines Mg only up to 3000 K; the return of the Laves phase is therefore located inside the range. The curve of cumg.tdb in `fig4_cumg.png` does go on to 3600 K: above 3000 K (Mg) and 3200 K (Cu) pycalphad continues the last polynomials of that file, so there it is an extrapolation.
- **Round-off at the edge of the tolerances.** The Pb–Sn liquid differs from pycalphad by 2.2×10⁻¹¹ J/mol (the assignment asks for < 2×10⁻¹¹; one unit in the last place of |G| ≈ 2×10⁴ J/mol is 3.6×10⁻¹²). Near x_Sn = 1 the chemical potential of Pb moves by about 10⁻⁸ J/mol per unit in the last place of x, so the Newton steps of the L + β continuation at 505.0 K stop on a converged composition with |Δμ| = 3.3×10⁻⁹ J/mol rather than 10⁻⁹.
- **Entropies of fusion from the analytic S.** Cu, Pb and Sn melt exactly at a break of their SGTE functions, where G_liquid − G_solid jumps by 1.5×10⁻⁴ to 8.5×10⁻⁴ J/mol; a difference quotient across the break is wrong, the analytic S of the pieces gives the reference values.

## Figures

![Pure elements](work/figures/fig1_unary.png)

*Task 1. Left: G_liquid − G_solid of Cu, Ni, Pb and Sn against T/Tm, crossing zero with slope −Tm·ΔS_fus = −ΔH_fus. Right: the heat capacity of fcc and liquid Cu from the SGTE functions; the T⁻⁹ and T⁷ terms make each phase's Cp approach the other's beyond the melting point.*

![Cu–Ni](work/figures/fig2_cuni.png)

*Task 2. Left: the Cu–Ni liquidus and solidus by continuation, pycalphad's tie-line ends, and the textbook tie line at 1250 °C. Right: the Gibbs energies of liquid and fcc at 1250 °C relative to the pure elements, with their common tangent.*

![Pb–Sn](work/figures/fig3_pbsn.png)

*Task 3. Left: the Pb–Sn phase diagram by continuation from the eutectic, pycalphad's points, and the experimental eutectic. Right: the three phases at the eutectic temperature and the one line tangent to all three.*

![Cu–Mg](work/figures/fig4_cumg.png)

*Task 4(a)(b). Left: the Cu–Mg phase diagram from cumg.tdb (pycalphad). Right: the phase fraction of Cu₂Mg at x_Mg = 1/3: it melts at 1070.6 K and returns at 2836.2 K.*

![Sensitivity](work/figures/fig5_sens.png)

*Task 2(c) and 4(c). Left: the Cu–Ni fcc miscibility gap with and without magnetism, and the Curie temperature of fcc. Right: the Pb–Sn eutectic temperature against a shift of one phase's L₀; the liquid matters most, β least.*

## Files

| File | Contents |
|---|---|
| `work/tdb_gibbs.py` | SGTE pieces with analytic H, S, Cp; the magnetic term; the Pb–Sn and Cu–Ni phases; melting points; unit conversions; sublattice formulas |
| `work/phase_equilibria.py` | complex-step derivatives and chemical potentials; the multi-phase hull; two-phase Newton; three-phase fsolve; continuation; critical point; lever rule; sensitivity |
| `work/pycalphad_checks.py` | pycalphad GM, melting points and equilibria; Cu–Mg invariants, site fractions, the Laves revival; COST507's LAVES_C15 |
| `work/test_*.py` | 19 tests |
| `work/lab11.ipynb`, `work/lab11.html` | the executed notebook |
| `work/figures/` | the five figures above |

## Run

```bash
conda activate cms
pip install pycalphad==0.12.0     # listed in environment.yml
cd week11/work
pytest -q
jupyter lab lab11.ipynb   # Run All, about a minute
```
