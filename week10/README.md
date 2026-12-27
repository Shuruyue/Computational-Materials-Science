# Week 10: thermodynamics and statistical mechanics — regular solutions, the common tangent and the spinodal

From counting to phase diagrams. Statistical mechanics gives the free energy from the microstates: Stirling's formula turns the count of arrangements into the ideal mixing entropy, with an error that the next term of the series predicts ever more closely as the number of sites grows, and the heat capacity is the variance of the energy. The regular solution adds a nearest-neighbour bond energy in the mean-field approximation; its chemical potentials are the intercepts of the tangent, its spinodal and critical temperature Ω/2R have closed forms, and the two-phase region is found robustly by a convex hull of sampled points refined by Newton's method on the common tangent to machine precision. An asymmetric Redlich–Kister term moves and raises the critical point, which three independent methods locate to 10⁻⁸. The applications are the miscibility gap of InGaN, which limits the indium content of green LEDs, and Au–Ni fitted to its critical point, which shows how little one point fixes.

The executed notebook [`work/lab10.ipynb`](work/lab10.ipynb) shows every number and figure; [`work/lab10.html`](work/lab10.html) is the same notebook as a web page.

## Tasks

| Task | What is done | Checked against |
|---|---|---|
| 0 | The ideal-gas ΔG and two-dimensional Newton; Stirling; the two-level heat capacity; the regular solution at Ω = 20 kJ/mol (G, μ, γ, T_c, spinodal, binodal, ω); an asymmetric critical point and the Au–Ni inverse problem; mean-field critical temperatures | hand values; RT ln(xγ_B); the quadratic for the critical point |
| 1 | Stirling for N = 10 … 10⁶; the two-level system at six temperatures; the periodic Ising ring (Z, energy variance, neighbour correlation) | the exact count (gammaln) and the next term; formula, fluctuation and difference; enumeration of 2^N states against the transfer matrix |
| 2 | Chemical potentials as intercepts; the spinodal at 600–1200 K three ways; T_c; the step size of a difference G″ | RT ln(xγ); the closed-form spinodal; Ω/2R |
| 3 | The symmetric binodal in u = ln x; convex hull and Newton at 1000 K; the asymmetric solution L₀ = 20, L₁ = −5 kJ/mol (critical point, two-phase region, lever rule) | brentq on the binodal equation; quadratic, fsolve and the spinodal maximum against each other; equal chemical potentials |
| 4 | InGaN with Ω = 5.98 kcal/mol; Au–Ni from (0.730, 1089.5 K); the mean-field error of Ω = 2RT_c | the forward critical point; literature (Ho–Stringfellow, later Monte Carlo, the assessed Au–Ni diagram) |

## Key results

- **Counting.** At x = 0.3 Stirling's main term exceeds the exact ln W/N by 0.13211513 at N = 10 and 7.0464×10⁻⁶ at N = 10⁶, and the next term ln(2πNx(1 − x))/(2N) predicts it to a ratio 1.0242 → 1.000000; for a 1000-site cell at 1000 K that is 29.9 J/mol. The heat capacity of the two-level system is the same by formula and by fluctuation to 1.1×10⁻¹⁶ and peaks at kT/Δ = 0.4167783 (C/k = 0.4392288). For the Ising ring, enumeration and the transfer matrix agree to 2.7×10⁻¹⁶, and the energy variance equals ∂²ln Z/∂β².
- **The regular solution.** At Ω = 20 kJ/mol the chemical potentials from the tangent intercepts equal RT ln(xγ) to 1.8×10⁻¹² J/mol, the spinodal from the analytic G″ equals the closed form to round-off, and the spinodal temperature peaks at Ω/2R = 1202.7236 K. A difference G″ has its best step near h = 10⁻⁵, where truncation h² and round-off ε/h² balance.
- **The common tangent.** The convex hull finds the two-phase region from 40 samples, but only to within one sampling step (up to 0.50 of a step at 1000 K, 0.99 at 300 K) and not monotonically in M. Newton started from it converges quadratically (steps of 6.2×10⁻³, 3.7×10⁻⁴, 1.2×10⁻⁶, 1.2×10⁻¹¹ …) to 0.169140901973331 at 1000 K. At low temperature the binodal approaches e^(−Ω/RT) (ratio 1.0050 at 300 K).
- **Asymmetry.** With L₁ = −5 kJ/mol the critical point moves to x_c = 0.6420799180 and T_c = 1341.2343829 K, 139 K above the regular solution; the quadratic, fsolve and the maximum of the spinodal temperature agree to 10⁻⁸, and the two phases' chemical potentials agree to 1.7×10⁻¹¹ J/mol.
- **InGaN.** The symmetric fit gives T_c = 1504.63 K (1231.48 °C); Ho and Stringfellow's own value is 1523 K, later Monte Carlo gives 1550 K. At 800 °C the solubility is 9.2% against below 6% in their full calculation, and x = 0.25 lies inside the spinodal (0.23225): in this model of strain-free bulk material, green-LED compositions are unstable at growth temperature. The coherency strain of a thin layer and the kinetics of growth, the usual reasons given for why such layers can be grown, are not in the model.
- **Au–Ni and the mean field.** Fitting L₀ = 10644.59 and L₁ = −8938.50 J/mol to the critical point reproduces it and gives an asymmetric gap; a regular solution with the same T_c puts the gap at x = ½. Below the fitted point both are extrapolations. At 600 and 300 °C the fit dissolves 45.7% and 27.7% Ni in the Au-rich phase, the assessed phase diagram about 22% and 2%: one critical point does not fix the low-temperature solubility. On a simple cubic lattice Ω = 2RT_c underestimates the bond energy by 25% (ratio 0.752), because the mean field overestimates T_c.

Literature values: Ω and the solubility limit from Ho and Stringfellow, Appl. Phys. Lett. 69, 2701 (1996), their T_c as quoted in [arXiv:cond-mat/0607051](https://arxiv.org/abs/cond-mat/0607051); Monte Carlo from Adhikari and Kofke, J. Appl. Phys. 95, 6129 (2004); the Au–Ni critical point from the assessment of Wang, Lu, Sundman and Su, Calphad 29, 263 (2005), and its diagram at 300 and 600 °C as read by Collette, Wu and Rack, J. Alloys Compd. 793, 695 (2019).

## Validation

Each value of this run, next to an independent check where there is one: a closed form, the exact count, another route to the same quantity (fluctuation, transfer matrix, fsolve, the spinodal maximum, the activity form), a hand calculation or a literature value. The rows checked against literature measure the model, not the program.

| Task | Quantity | This run | Check | Check from | Rel. diff |
|---|---|---|---|---|---|
| 0 | dG = RT ln 10, 300 K (J/mol) | 5743.4273 | 5743.4273 | R T ln 10 | 0 |
| 0 | mu\_B at x = 0.3 (J/mol) | −210.38687 | −210.38687 | RT ln(x gamma\_B) | 4.2×10⁻¹⁵ |
| 0 | T\_c = Omega/2R (K) | 1202.7236 |  |  |  |
| 0 | asymmetric s\_c | 0.28415984 | 0.28415984 | (-8 + sqrt 172)/18 | 2.0×10⁻¹⁶ |
| 1a | Stirling - exact, N = 1000000 | 7.0463703×10⁻⁶ | 7.0463699×10⁻⁶ | ln(2 pi N x(1-x))/(2N) | 4.4×10⁻⁸ |
| 1b | max \|fluctuation - formula\| C/k | 1.110223×10⁻¹⁶ | 0 | identity | 1.1×10⁻¹⁶\* |
| 1b | peak kT/Delta (brentq) | 0.41677828 | 0.41677828 | minimize\_scalar | 8.4×10⁻¹¹ |
| 1c | Ising Z, N = 14 | 106161.22 | 106161.22 | transfer matrix | 2.7×10⁻¹⁶ |
| 1c | energy variance, N = 10 | 11.328345 | 11.328346 | d2 lnZ/d beta2 (difference) | 1.2×10⁻⁸ |
| 1c | &lt;s0 s1>, K = 0.5, N = 14 | 0.46215163 | 0.46215163 | (t + t^(N-1))/(1 + t^N) | 2.4×10⁻¹⁶ |
| 2a | max \|mu - RT ln(x gamma)\| (J/mol) | 1.8189894×10⁻¹² | 0 | activity form | 1.8×10⁻¹²\* |
| 2b | spinodal, 1000 K | 0.29472352 | 0.29472352 | brentq on analytic G'' | 1.9×10⁻¹⁶ |
| 2c | max T\_s(x) (K) | 1202.7236 | 1202.7236 | Omega/2R | 1.9×10⁻¹⁶ |
| 3a | x\_b / e^(-Omega/RT), 300 K | 1.0049904 | 1 | low-T limit | 5.0×10⁻³ |
| 3b | Newton from M = 40: x1 | 0.1691409 | 0.1691409 | brentq binodal | 6.6×10⁻¹⁶ |
| 3c | critical x\_c (quadratic) | 0.64207992 | 0.64207992 | fsolve G'' = G''' = 0 | 0 |
| 3c | critical T\_c (quadratic) (K) | 1341.2344 | 1341.2344 | max of spinodal T\_s(x) | 1.7×10⁻¹⁶ |
| 3c | max \|mu\_alpha - mu\_beta\| (J/mol) | 1.6711965×10⁻¹¹ | 0 | equal chemical potentials | 1.7×10⁻¹¹\* |
| 3c | lever rule f\_beta, x0 = 0.5 | 0.37712534 |  |  |  |
| 4a | InGaN T\_c (K) | 1504.6264 | 1523 | literature (Ho-Stringfellow) | 1.2×10⁻² |
| 4a | InGaN binodal, 800 C | 0.092202366 |  |  |  |
| 4a | InGaN spinodal, 800 C | 0.2322471 |  |  |  |
| 4a | x\_b at that T, x = 0.25 | 0.25 | 0.25 | x\_b(T) inverts to x | 1.1×10⁻¹⁵ |
| 4b | Au-Ni forward T\_c (K) | 1089.5 | 1089.5 | the fitted critical point | 0 |
| 4b | Au-Ni RK x1, 600 C | 0.45671761 | 0.22 | literature (phase diagram) | 1.1 |
| 4c | omega(mean field) / omega(true) | 0.75191667 | 0.75191667 | 4.5115 / 6 | 0 |

<details>
<summary>Full summary table (125 rows, as printed at the end of the notebook)</summary>

`05` is the value printed in the course's reference solution (not included in this repository). A `*` in `Rel. diff` means the check value is 0 and the absolute value is shown.

| Task | Quantity | This run | Check | Check from | Rel. diff | 05 |
|---|---|---|---|---|---|---|
| 0 | dG = RT ln 10, 300 K (J/mol) | 5743.4273 | 5743.4273 | R T ln 10 | 0 | 5743.1 |
| 0 | Newton step 3: x1 | 0.70833333 | 0.70833333 | hand: 17/24 | 0 | 0.708333 |
| 0 | Newton step 3: error | 0.0012265521 |  |  |  | 1.23e-3 |
| 0 | mixing entropy, x = 0.3 (k) | 0.6108643 |  |  |  | 0.6108643 |
| 0 | ln W/N exact, N = 100 | 0.58642096 |  |  |  | 0.5864210 |
| 0 | two-level C/k at kT/Delta = 0.5 | 0.41997434 | 0.41997434 | fluctuation u^2 p(1 - p) | 1.3×10⁻¹⁶ | 0.4199743 |
| 0 | peak: u from u tanh(u/2) = 2 | 2.3993573 |  |  |  | 2.3993573 |
| 0 | G at x = 0.3 (J/mol) | −879.0084 |  |  |  | -879.0084 |
| 0 | G' at x = 0.3 (J/mol) | 955.17361 |  |  |  | 955.1736 |
| 0 | G'' at x = 0.3 (J/mol) | −407.32087 |  |  |  | -407.3209 |
| 0 | mu\_A at x = 0.3 (J/mol) | −1165.5605 |  |  |  | -1165.5605 |
| 0 | mu\_B at x = 0.3 (J/mol) | −210.38687 | −210.38687 | RT ln(x gamma\_B) | 4.2×10⁻¹⁵ | -210.3869 |
| 0 | ln gamma\_B at x = 0.3 | 1.1786691 | 1.1786691 | Omega (1 - x)^2 / RT | 1.9×10⁻¹⁶ | 1.178669 |
| 0 | T\_c = Omega/2R (K) | 1202.7236 |  |  |  | 1202.7236 |
| 0 | omega, fcc (eV) | 0.017273783 |  |  |  | 0.017274 |
| 0 | asymmetric s\_c | 0.28415984 | 0.28415984 | (-8 + sqrt 172)/18 | 2.0×10⁻¹⁶ | 0.2841598 |
| 0 | Au-Ni L0 (J/mol) | 10644.59 |  |  |  | 10644.59 |
| 0 | Au-Ni L1 (J/mol) | −8938.5023 |  |  |  | -8938.50 |
| 0 | square lattice kT\_c/J, exact | 2.2691853 |  |  |  | 2.269185 |
| 0 | mean field / exact, square | 1.7627472 |  |  |  | 1.763 |
| 1a | Stirling - exact, N = 10 | 0.13211513 | 0.12899072 | ln(2 pi N x(1-x))/(2N) | 2.4×10⁻² | 1.3212e-1 (ratio 1.0242) |
| 1a | Stirling - exact, N = 100 | 0.024443346 | 0.024411998 | ln(2 pi N x(1-x))/(2N) | 1.3×10⁻³ | 2.4443e-2 (ratio 1.0013) |
| 1a | Stirling - exact, N = 1000 | 0.0035928058 | 0.0035924923 | ln(2 pi N x(1-x))/(2N) | 8.7×10⁻⁵ | 3.5928e-3 (ratio 1.00009) |
| 1a | Stirling - exact, N = 10000 | 0.00047438162 | 0.00047437848 | ln(2 pi N x(1-x))/(2N) | 6.6×10⁻⁶ | 4.7438e-4 (ratio 1.000007) |
| 1a | Stirling - exact, N = 100000 | 5.8950805×10⁻⁵ | 5.8950774×10⁻⁵ | ln(2 pi N x(1-x))/(2N) | 5.3×10⁻⁷ | 5.8951e-5 (ratio 1.000001) |
| 1a | Stirling - exact, N = 1000000 | 7.0463703×10⁻⁶ | 7.0463699×10⁻⁶ | ln(2 pi N x(1-x))/(2N) | 4.4×10⁻⁸ | 7.0464e-6 (ratio 1.000000) |
| 1b | max \|fluctuation - formula\| C/k | 1.110223×10⁻¹⁶ | 0 | identity | 1.1×10⁻¹⁶\* | &lt; 2e-16 |
| 1b | max \|difference - formula\| C/k | 2.5514289×10⁻⁸ | 0 | O(h^2) truncation | 2.6×10⁻⁸\* | &lt; 3e-8 |
| 1b | peak kT/Delta (brentq) | 0.41677828 | 0.41677828 | minimize\_scalar | 8.4×10⁻¹¹ | 0.4167783 |
| 1b | peak C/k | 0.43922884 | 0.43922884 | minimize\_scalar | 1.3×10⁻¹⁶ | 0.4392288 |
| 1c | Ising Z, N = 6 | 143.7378 | 143.7378 | transfer matrix | 2.0×10⁻¹⁶ | 143.7377975209 |
| 1c | Ising Z, N = 10 | 3891.5171 | 3891.5171 | transfer matrix | 2.3×10⁻¹⁶ | 3891.517107698 |
| 1c | Ising Z, N = 14 | 106161.22 | 106161.22 | transfer matrix | 2.7×10⁻¹⁶ | 106161.2158062 |
| 1c | energy variance, N = 10 | 11.328345 | 11.328346 | d2 lnZ/d beta2 (difference) | 1.2×10⁻⁸ | 11.32834542 |
| 1c | &lt;s0 s1>, K = 0.5, N = 6 | 0.47853141 | 0.47853141 | (t + t^(N-1))/(1 + t^N) | 2.3×10⁻¹⁶ | 0.478531413810 |
| 1c | &lt;s0 s1>, K = 0.5, N = 10 | 0.46287268 | 0.46287268 | (t + t^(N-1))/(1 + t^N) | 1.2×10⁻¹⁶ | 0.462872677072 |
| 1c | &lt;s0 s1>, K = 0.5, N = 14 | 0.46215163 | 0.46215163 | (t + t^(N-1))/(1 + t^N) | 2.4×10⁻¹⁶ | 0.462151627022 |
| 2a | max \|mu - RT ln(x gamma)\| (J/mol) | 1.8189894×10⁻¹² | 0 | activity form | 1.8×10⁻¹²\* | 1.85e-12 |
| 2b | spinodal, 600 K | 0.14604653 | 0.14604653 | brentq on analytic G'' | 0 | 0.146046527450 |
| 2b | spinodal, 800 K | 0.2106719 | 0.2106719 | brentq on analytic G'' | 2.6×10⁻¹⁶ | 0.210671903127 |
| 2b | spinodal, 1000 K | 0.29472352 | 0.29472352 | brentq on analytic G'' | 1.9×10⁻¹⁶ | 0.294723516812 |
| 2b | spinodal, 1150 K | 0.3953138 | 0.3953138 | brentq on analytic G'' | 1.4×10⁻¹⁶ | 0.395313803525 |
| 2b | spinodal, 1200 K | 0.47620669 | 0.47620669 | brentq on analytic G'' | 7.0×10⁻¹⁶ | 0.476206692958 |
| 2b | difference-G'' spinodal - closed, 600 K | −2.4738881×10⁻⁸ |  |  |  | 5.5e-8 (round-off) |
| 2b | difference-G'' spinodal - closed, 800 K | −2.5516524×10⁻⁸ |  |  |  | -4.1e-8 (round-off) |
| 2b | difference-G'' spinodal - closed, 1000 K | −1.993243×10⁻⁷ |  |  |  | -6.2e-8 (round-off) |
| 2b | difference-G'' spinodal - closed, 1150 K | 1.0520117×10⁻⁷ |  |  |  | -4.9e-7 (round-off) |
| 2b | difference-G'' spinodal - closed, 1200 K | −6.711379×10⁻⁷ |  |  |  | 1.3e-6 (round-off) |
| 2c | max T\_s(x) (K) | 1202.7236 | 1202.7236 | Omega/2R | 1.9×10⁻¹⁶ | 1202.7235504 |
| 2c | difference G'' rel. error, h = 1e-02 | 0.0083447348 |  |  |  | 8.345e-3 |
| 2c | difference G'' rel. error, h = 1e-03 | 8.2118129×10⁻⁵ |  |  |  | 8.212e-5 |
| 2c | difference G'' rel. error, h = 1e-04 | 8.2100819×10⁻⁷ |  |  |  | 8.210e-7 |
| 2c | best step of the difference G'' | 1×10⁻⁵ |  |  |  | 1e-5 |
| 3a | binodal x\_b, 300 K | 0.00033107058 |  |  |  | 3.3107e-4 |
| 3a | binodal x\_b, 600 K | 0.021032327 |  |  |  | 0.021032 |
| 3a | binodal x\_b, 800 K | 0.070089278 |  |  |  | 0.070089 |
| 3a | binodal x\_b, 1000 K | 0.1691409 |  |  |  | 0.169141 |
| 3a | binodal x\_b, 1150 K | 0.32188175 |  |  |  | 0.321882 |
| 3a | binodal x\_b, 1200 K | 0.45882613 |  |  |  | 0.458826 |
| 3a | x\_b / e^(-Omega/RT), 300 K | 1.0049904 | 1 | low-T limit | 5.0×10⁻³ | 1.0050 |
| 3b | hull end x1, M = 20 | 0.15 | 0.1691409 | brentq binodal | 1.1×10⁻¹ |  |
| 3b | hull end x1, M = 40 | 0.175 | 0.1691409 | brentq binodal | 3.5×10⁻² |  |
| 3b | hull end x1, M = 80 | 0.175 | 0.1691409 | brentq binodal | 3.5×10⁻² |  |
| 3b | hull end x1, M = 160 | 0.16875 | 0.1691409 | brentq binodal | 2.3×10⁻³ |  |
| 3b | hull end x1, M = 320 | 0.16875 | 0.1691409 | brentq binodal | 2.3×10⁻³ |  |
| 3b | hull end x1, M = 640 | 0.16875 | 0.1691409 | brentq binodal | 2.3×10⁻³ |  |
| 3b | hull end x1, M = 1280 | 0.16953125 | 0.1691409 | brentq binodal | 2.3×10⁻³ |  |
| 3b | Newton from M = 40: x1 | 0.1691409 | 0.1691409 | brentq binodal | 6.6×10⁻¹⁶ | 0.169140901973331 |
| 3b | Newton steps from M = 40 | 5 |  |  |  | 5 |
| 3b | Newton steps from M = 400 | 4 |  |  |  | 4 |
| 3b | largest hull error / h, 1000 K | 0.50109737 |  |  |  |  |
| 3b | largest hull error / h, 300 K | 0.99337859 |  |  |  |  |
| 3c | critical x\_c (quadratic) | 0.64207992 | 0.64207992 | fsolve G'' = G''' = 0 | 0 | 0.6420799180 |
| 3c | critical T\_c (quadratic) (K) | 1341.2344 | 1341.2344 | max of spinodal T\_s(x) | 1.7×10⁻¹⁶ | 1341.2343829 |
| 3c | two-phase x1, 600 K | 0.055753844 |  |  |  | 0.055754 |
| 3c | two-phase x2, 600 K | 0.9930423 |  |  |  | 0.993042 |
| 3c | two-phase x1, 800 K | 0.13258206 |  |  |  | 0.132582 |
| 3c | two-phase x2, 800 K | 0.97268412 |  |  |  | 0.972684 |
| 3c | two-phase x1, 1000 K | 0.23948471 |  |  |  | 0.239485 |
| 3c | two-phase x2, 1000 K | 0.93027704 |  |  |  | 0.930277 |
| 3c | two-phase x1, 1100 K | 0.30702012 |  |  |  | 0.307020 |
| 3c | two-phase x2, 1100 K | 0.89613643 |  |  |  | 0.896136 |
| 3c | two-phase x1, 1200 K | 0.39015823 |  |  |  | 0.390158 |
| 3c | two-phase x2, 1200 K | 0.84661191 |  |  |  | 0.846612 |
| 3c | two-phase x1, 1300 K | 0.51047388 |  |  |  | 0.510474 |
| 3c | two-phase x2, 1300 K | 0.75988403 |  |  |  | 0.759884 |
| 3c | max \|mu\_alpha - mu\_beta\| (J/mol) | 1.6711965×10⁻¹¹ | 0 | equal chemical potentials | 1.7×10⁻¹¹\* | &lt; 2e-11 |
| 3c | lever rule f\_beta, x0 = 0.5 | 0.37712534 |  |  |  | 0.377125 |
| 3c | two-phase G at x0 = 0.5 (J/mol) | −1076.1177 |  |  |  | -1076.118 |
| 3c | single-phase G at x0 = 0.5 (J/mol) | −763.14632 |  |  |  | -763.146 |
| 4a | InGaN binodal, 600 C | 0.040385492 |  |  |  | 0.04039 |
| 4a | InGaN spinodal, 600 C | 0.17608264 |  |  |  | 0.17608 |
| 4a | InGaN binodal, 700 C | 0.062712317 |  |  |  | 0.06271 |
| 4a | InGaN spinodal, 700 C | 0.202835 |  |  |  | 0.20283 |
| 4a | InGaN binodal, 800 C | 0.092202366 |  |  |  | 0.09220 |
| 4a | InGaN spinodal, 800 C | 0.2322471 |  |  |  | 0.23225 |
| 4a | InGaN binodal, 900 C | 0.13075374 |  |  |  | 0.13075 |
| 4a | InGaN spinodal, 900 C | 0.26531681 |  |  |  | 0.26532 |
| 4a | InGaN binodal, 1000 C | 0.18179341 |  |  |  | 0.18179 |
| 4a | InGaN spinodal, 1000 C | 0.30388581 |  |  |  | 0.30389 |
| 4a | InGaN x = 0.15: spinodal T (K) | 767.35947 |  |  |  | 767.36 |
| 4a | InGaN x = 0.15: binodal T (K) | 1214.387 |  |  |  | 1214.39 |
| 4a | x\_b at that T, x = 0.15 | 0.15 | 0.15 | x\_b(T) inverts to x | 7.4×10⁻¹⁶ |  |
| 4a | InGaN x = 0.25: spinodal T (K) | 1128.4698 |  |  |  | 1128.47 |
| 4a | InGaN x = 0.25: binodal T (K) | 1369.57 |  |  |  | 1369.57 |
| 4a | x\_b at that T, x = 0.25 | 0.25 | 0.25 | x\_b(T) inverts to x | 1.1×10⁻¹⁵ |  |
| 4a | InGaN T\_c (K) | 1504.6264 | 1523 | literature (Ho-Stringfellow) | 1.2×10⁻² | 1504.63 |
| 4b | Au-Ni forward x\_c | 0.73 | 0.73 | the fitted critical point | 0 | 0.730000 |
| 4b | Au-Ni forward T\_c (K) | 1089.5 | 1089.5 | the fitted critical point | 0 | 1089.5000 |
| 4b | Au-Ni RK x1, 500 K | 0.23838378 |  |  |  | 0.23838 |
| 4b | Au-Ni RK x2, 500 K | 0.99300428 |  |  |  | 0.99300 |
| 4b | Au-Ni RK x1, 700 K | 0.34670488 |  |  |  | 0.34670 |
| 4b | Au-Ni RK x2, 700 K | 0.96950726 |  |  |  | 0.96951 |
| 4b | Au-Ni RK x1, 900 K | 0.47635299 |  |  |  | 0.47635 |
| 4b | Au-Ni RK x2, 900 K | 0.91676179 |  |  |  | 0.91676 |
| 4b | Au-Ni RK x1, 1000 K | 0.56226162 |  |  |  | 0.56226 |
| 4b | Au-Ni RK x2, 1000 K | 0.86679757 |  |  |  | 0.86680 |
| 4b | Au-Ni RK x1, 300 C | 0.27658074 | 0.02 | literature (phase diagram) | 1.3×10¹ |  |
| 4b | Au-Ni RK x2, 300 C | 0.9868373 | 0.995 | literature (phase diagram) | 8.2×10⁻³ |  |
| 4b | Au-Ni RK x1, 600 C | 0.45671761 | 0.22 | literature (phase diagram) | 1.1 |  |
| 4b | Au-Ni RK x2, 600 C | 0.92647927 | 0.96 | literature (phase diagram) | 3.5×10⁻² |  |
| 4b | Au-Ni regular x1, 700 K | 0.061076012 |  |  |  | 0.06108 |
| 4b | Au-Ni regular x1, 900 K | 0.16472811 |  |  |  | 0.16473 |
| 4b | Au-Ni regular x1, 1000 K | 0.26005786 |  |  |  | 0.26006 |
| 4c | omega(mean field) / omega(true) | 0.75191667 | 0.75191667 | 4.5115 / 6 | 0 | 0.752 |

</details>

## Differences from the course's reference solution

Every number of the course's reference solution that this run computes agrees with it to the digits it gives, except one arithmetic slip and entries at round-off level; the notebook's last section has the details:

- **RT ln 10 at 300 K is 5743.43 J/mol**, not 5743.1: the reference's own product 8.314463 × 300 × 2.302585 equals 5743.43.
- **Round-off values.** The spinodal from a difference G″ (h = 10⁻⁵) and the bottom of the step-size V depend on how G is evaluated; this run's values have the same size as the reference's (10⁻⁸ to 10⁻⁶) but not the same digits. At 1200 K the closed-form spinodal and the analytic brentq differ by 3.3×10⁻¹⁶ (the assignment asks for < 2×10⁻¹⁶); against 40 digits they are off by +1.2×10⁻¹⁶ and −2.1×10⁻¹⁶.
- **The root of the critical-point quadratic.** For Au–Ni both roots lie in (−1, 1); the one with the highest positive T_c is the critical point.

## Figures

![Statistical mechanics](work/figures/fig1_stat.png)

*Task 1. Left: Stirling's error per site against N, with the next term of the series as the curve. Right: the heat capacity of the two-level system by formula (line) and by fluctuation (circles), with its peak.*

![Regular solution](work/figures/fig2_regular.png)

*Task 2. Left: ΔG_m at 1.2T_c, T_c and 1000 K; at 1000 K the common tangent touches at the binodal (dots), inside of which lies the spinodal (squares). Right: the phase diagram with the binodal, the spinodal, the critical point and the low-temperature limit e^(−Ω/RT).*

![Common tangent](work/figures/fig3_tangent.png)

*Task 3(b). Left: the error of the convex hull's end against the sampling step h: below one step, mostly below h/2, and irregular. Right: Newton's steps from two hull starts, quadratic convergence to below 10⁻¹⁴.*

![Asymmetric solution](work/figures/fig4_asym.png)

*Task 3(c). Left: at 1000 K the common tangent of the asymmetric solution is not horizontal; its intercepts are the chemical potentials of A and B in both phases. Right: the asymmetric miscibility gap and spinodal, the critical point at x = 0.642, 139 K above the regular solution with the same L₀.*

![InGaN and Au–Ni](work/figures/fig5_apps.png)

*Task 4. Left: the InGaN miscibility gap in °C with the 700–800 °C growth window, x = 0.25 and the solubility limit of Ho and Stringfellow (red bar). Right: Au–Ni with two Redlich–Kister coefficients fitted to the critical point, against the regular solution with the same T_c and the assessed phase diagram at 300 and 600 °C (crosses): away from the fitted point the extrapolation is far off on the Au side.*

## Files

| File | Contents |
|---|---|
| `work/statmech.py` | Stirling, the two-level system, the periodic Ising ring (enumeration and transfer matrix), Newton in two unknowns, exact Ising critical temperatures |
| `work/regular_solution.py` | Redlich–Kister free energy with analytic derivatives, chemical potentials, spinodals, the symmetric binodal, convex hull, common-tangent Newton, critical points, the inverse problem |
| `work/alloys.py` | InGaN and Au–Ni, the mean-field correction |
| `work/test_*.py` | 17 tests |
| `work/lab10.ipynb`, `work/lab10.html` | the executed notebook |
| `work/figures/` | the five figures above |

## Run

```bash
conda activate cms
cd week10/work
pytest -q
jupyter lab lab10.ipynb   # Run All, well under a minute
```
