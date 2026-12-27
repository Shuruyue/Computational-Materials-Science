# Week 9: Practical check I — reaction–diffusion mini-projects

Both options of the week's mini-project, with the weight on verification. **Option A** follows a CVD precursor into a trench of aspect ratio 10: the step coverage 1/cosh φ from finite volumes, a two-dimensional finite-element check of its reduction to one dimension, and the filling of the trench with the void it leaves. **Option B** follows boron through a drive-in under a growing dry oxide: the Si/SiO₂ interface moves into the silicon and the oxide takes up more boron than the consumed silicon held (segregation), checked against a similarity solution and then run for the complete predeposition and drive-in. The results are set against exact solutions, conservation laws, independent methods or three-grid Richardson estimates; option B reuses week 7's Deal–Grove, boron and Thomas modules.

The executed notebook [`work/lab09.ipynb`](work/lab09.ipynb) shows every number and figure; [`work/lab09.html`](work/lab09.html) is the same notebook as a web page. The filling runs of Task A3 (about two minutes) are kept in [`work/results/fill_cases.json`](work/results/fill_cases.json) and recomputed only when their parameters or the code change.

## Tasks

| Task | What is done | Checked against |
|---|---|---|
| 0 | Hand values of both options: Thiele modulus, step coverage and effectiveness, kinetic theory, the SC ≥ 0.9 design rule; boron diffusivities, Deal–Grove, the similarity coefficients; Richardson extrapolation | the arccosh formula; brentq on Deal–Grove; the interface condition of the similarity solution |
| A1 | Cell-centred finite volumes for the one-dimensional Thiele problem: convergence, the opening flux, four sticking coefficients | the cosh solution; exact conservation |
| A2 | The half trench with P1 elements (scikit-fem) and a Robin sidewall, four meshes, two sticking coefficients; what a reacting floor and the hydraulic diameter of a slit would change | the 1D model; the first-order estimates Bi_w/2 and φ tanh φ · Bi_w/6 − Bi_w/3; inflow = wall reaction; the closed form with a reacting floor |
| A3 | Filling by Heun steps: the closing threshold, grid convergence of the void, the void against φ₀, two trenches with the same φ₀ | Richardson (p = 1) and a second solver with nodes graded to the opening; the continuum closing time τ = 1; a halved time step |
| B1 | The moving grid with r = 1 and a uniform profile; the drive-in in an inert ambient | the uniform state and Q_ox = X(1 h) − X(0); Smith's closed form and week 7's finite volumes |
| B2 | The similarity solution ahead of X = α√t, N = 50–1600 | the similarity solution; conservation |
| B3 | Predeposition plus 1 h of dry oxidation at 1100 °C: junction depth, dose split, peak, the segregation coefficient from 0.05 to 20; the start from bare silicon | Richardson (p = 2); conservation; the N₂ drive-in |
| 4 | Convergence overview of both options and the verification table | the theoretical slopes |

## Key results

- **Program verification.** The trench profile converges at order 1.99 to the cosh solution (7.29×10⁻⁶ at N = 160) and its opening flux equals the total reaction to 3.2×10⁻¹⁴. The moving-interface scheme converges at order 2.00 to the similarity solution (4.67×10⁻⁶ at N = 1600) with a dose balance below 9.2×10⁻¹⁵, keeps a uniform profile uniform to 1.6×10⁻¹⁴ when the oxide takes exactly the consumed boron, and with the interface at rest gives week 7's finite volumes bit for bit.
- **Option A: reducing the diffusion model to one dimension costs 0.06%.** At s = 0.01 the step coverage is 1/cosh φ = 0.540960; the two-dimensional sidewall value 0.540632 is lower by a relative 6.07×10⁻⁴, as the first-order estimate says (6.06×10⁻⁴), and the centre of the trench exceeds the wall by Bi_w/2 = 3s/16. Step coverage ≥ 0.9 needs s ≤ 0.14548/AR². Two simplifications of the assignment, shared by both models, cost more: if the floor of the trench reacted too, the bottom value at s = 0.01 would be 4.9% lower (16% at s = 0.1), and at AR = 10 the limit would be s ≤ 1.3228×10⁻³ instead of 1.4548×10⁻³; and D_K = wv̄/3 belongs to a circular pore of diameter w, while with the hydraulic diameter 2w of a slit the step coverage at s = 0.01 would be 0.714780 instead of 0.540960.
- **Option A: the void is a robust output, the closing time is not.** The continuum model closes at τ = 1 exactly; the computed closing moves from 1.029 to 1.073 (s = 0.01) and from 1.103 to 1.527 (s = 0.1) when the threshold ω_min goes from 10⁻³ to 10⁻⁴, while the void fraction changes in the sixth decimal (0.554420 and 0.554418). The void converges at first order; extrapolated it is 0.23745, 0.55505 and 0.84218 for s = 10⁻³, 10⁻² and 10⁻¹. A second solver gives 0.2374469, 0.5550446 and 0.8421684; before rounding, the extrapolated values are 1.3×10⁻⁶, 3.5×10⁻⁶ and 8.1×10⁻⁶ above these. For small φ₀ it tends to 0.70 φ₀.
- **Option B: the oxide takes 64% of the boron.** After 1 h of dry oxidation at 1100 °C (m = 0.3) only 0.3640 of the dose stays in silicon; with m = 0.1, the other end of the range given for boron, 0.1625. The interface concentration, 1.7357×10¹⁸ cm⁻³, is 4.30 times below the surface concentration after an N₂ drive-in, the peak of 2.23×10¹⁸ cm⁻³ sits 0.17 μm below the interface, and the junction (1.415506 μm from the original surface, extrapolated) is 21.7 nm shallower than after the N₂ drive-in, 59.5 nm when measured from the interface. All this belongs to the assignment's start, with the first 25 nm of oxide already there and free of boron. The 11 nm of silicon they consumed held 31% of the dose: if they grow during the first 3 min instead, only 0.2040 of the dose stays.
- **Grid errors are small.** The junction depth at N = 600 is 1.7×10⁻⁴ μm from its extrapolation and the void fraction at N = 1600 is at most 1.9×10⁻⁴ from its own; what remains uncertain are the models (Knudsen against ballistic transport, the segregation coefficient, oxidation-enhanced and concentration-dependent diffusion, boron moving in the oxide), which these checks do not test.

## Validation

Each value, next to an independent check where there is one: an exact solution, a conservation law, another method, a first-order estimate, or Richardson extrapolation.

| Task | Quantity | This run | Check | Check from | Rel. diff |
|---|---|---|---|---|---|
| 0 | phi, AR = 10, s = 0.01 | 1.2247449 |  |  |  |
| 0 | s for SC = 0.9, AR = 10 | 0.0014548316 | 0.0014548316 | arccosh(1/0.9)^2/(1.5 AR^2) | 8.9×10⁻¹⁶ |
| 0 | D\_K (cm^2/s) | 1.2832608 |  |  |  |
| 0 | Q0 (cm^-2) | 3.1816651×10¹⁴ | 3.1816651×10¹⁴ | exact cell averages, N = 600 | 3.9×10⁻¹⁶ |
| 0 | x\_ox(1 h) (um) | 0.11079524 | 0.11079524 | brentq on x^2 + Ax = B(t+tau) | 0 |
| 0 | c\_i/C\_B, m = 0.3 | 0.41448211 |  |  |  |
| 0 | interface residual, m = 0.3 | −2.7755576×10⁻¹⁷ | 0 | exact (similarity) | 2.8×10⁻¹⁷\* |
| A1a | max \|c - cosh solution\|, N = 160 | 7.2894438×10⁻⁶ |  |  |  |
| A1a | observed order, N 80 -> 160 | 1.9931049 | 2 | second order | 3.4×10⁻³ |
| A1a | max \|flux - sum reaction\|, N 20-160 | 3.2418512×10⁻¹⁴ | 0 | exact conservation | 3.2×10⁻¹⁴\* |
| A1b | bottom cell, s = 0.1, N = 160 | 0.041578416 | 0.041577534 | cosh(phi h/2)/cosh(phi) | 2.1×10⁻⁵ |
| A2a | wall SC, s = 0.01, 32 x 320 | 0.5406318 |  |  |  |
| A2a | max \|inflow - wall reaction\| | 1.374123×10⁻¹² | 0 | exact (weak form) | 1.4×10⁻¹²\* |
| A2b | (centre - wall)/wall, s = 0.01 | 0.0018755911 | 0.001875 | Bi\_w/2 estimate | 3.2×10⁻⁴ |
| A2b | 2D/1D wall SC - 1, s = 0.1 | 0.011575816 | 0.011685217 | phi tanh phi Bi/6 - Bi/3 | 9.4×10⁻³ |
| A2c | 2D wall SC, reacting floor, s = 0.01 | 0.5141422 | 0.51446344 | 1D closed form | 6.2×10⁻⁴ |
| A3a | closing tau, s = 0.1, w\_min = 0.0001 | 1.5265019 | 1 | continuum: exactly 1 | 5.3×10⁻¹ |
| A3b | void p\_obs, s = 0.01 | 1.0362401 | 1 | first order | 3.6×10⁻² |
| A3b | void extrapolated (p = 1), s = 0.01 | 0.55504812 | 0.55504464 | second solver (graded nodes) | 6.3×10⁻⁶ |
| A3b | void, N = 400, dtau halved (s 0.01) | 0.55442034 | 0.5544204 | the run with dtau = 0.2/N | 1.1×10⁻⁷ |
| A3c | void/phi0, s = 1e-06, N = 800 | 0.69901384 |  |  |  |
| A3d | second solver, AR = 20, s = 1e-4 | 0.15801325 | 0.15801325 | AR 10, s = 4e-4 (same phi0) | 0 |
| B1a | max \|c - 1\|, N = 600 | 1.5543122×10⁻¹⁴ | 0 | exact (uniform) | 1.6×10⁻¹⁴\* |
| B1a | Q\_ox (um), N = 600 | 0.037749905 | 0.037749905 | X(1 h) - X(0) | 7.5×10⁻¹⁵ |
| B1b | N2 junction extrapolated (p\_obs) (um) | 1.4372602 | 1.437251 | Smith (week 7) | 6.4×10⁻⁶ |
| B1b | N = 150: max \|c - week 7\| / max c | 0 | 0 | week 7's integrate() | 0\* |
| B2 | observed order, N 800 -> 1600 | 1.997842 | 2 | second order | 1.1×10⁻³ |
| B2 | max \|dose balance\|, N = 50-1600 | 9.1524013×10⁻¹⁵ | 0 | conservation | 9.2×10⁻¹⁵\* |
| B2 | c\_i/C\_B extrapolated, N = 1600 | 0.41448455 | 0.41448211 | similarity solution | 5.9×10⁻⁶ |
| B3a | junction (surface), N = 600 (um) | 1.4156744 | 1.4155061 | Richardson (p = 2) | 1.2×10⁻⁴ |
| B3a | dose balance, N = 600 | 1.7447201×10⁻¹⁴ | 0 | conservation | 1.7×10⁻¹⁴\* |
| B3b | Q\_Si/Q0, N = 600 | 0.36400253 |  |  |  |
| B3b | N2 surface / dry interface c | 4.2975943 |  |  |  |
| B3b | junction N2 - dry, surface (nm) | 21.744923 |  |  |  |
| B3c | Q\_Si/Q0, m = 0.1 | 0.16245811 |  |  |  |
| B3d | Q\_Si/Q0, first 25 nm grown in 3 min | 0.20398554 |  |  |  |

<details>
<summary>Full summary table (213 rows, as printed at the end of the notebook)</summary>

`05` is the value printed in the course's reference solution (not included in this repository). A `*` in `Rel. diff` means the check value is 0 and the absolute value is shown.

| Task | Quantity | This run | Check | Check from | Rel. diff | 05 |
|---|---|---|---|---|---|---|
| 0 | phi, AR = 10, s = 0.01 | 1.2247449 |  |  |  | 1.224745 |
| 0 | cosh phi | 1.8485652 | 1.8485652 | (e^phi + e^-phi)/2 | 0 | 1.848565 |
| 0 | c(1) = SC = 1/cosh phi | 0.5409601 |  |  |  | 0.540960 |
| 0 | eta = tanh(phi)/phi | 0.68671303 |  |  |  | 0.686713 |
| 0 | phi tanh phi | 1.0300695 |  |  |  | 1.030070 |
| 0 | vbar (m/s) | 384.97823 |  |  |  | 384.98 |
| 0 | D\_K (cm^2/s) | 1.2832608 |  |  |  | 1.28326 |
| 0 | mean free path (um) | 65.264141 |  |  |  | 65.26 |
| 0 | Kn = lambda/w | 65.264141 |  |  |  | 65.3 |
| 0 | SC, s = 0.0001 | 0.99254659 |  |  |  | 0.992547 |
| 0 | eta, s = 0.0001 | 0.99502982 |  |  |  | 0.995030 |
| 0 | SC, s = 0.001 | 0.92941796 |  |  |  | 0.929418 |
| 0 | eta, s = 0.001 | 0.95282829 |  |  |  | 0.952828 |
| 0 | SC, s = 0.01 | 0.5409601 |  |  |  | 0.540960 |
| 0 | eta, s = 0.01 | 0.68671303 |  |  |  | 0.686713 |
| 0 | SC, s = 0.1 | 0.041574489 |  |  |  | 0.041574 |
| 0 | eta, s = 0.1 | 0.25797565 |  |  |  | 0.257976 |
| 0 | s for SC = 0.9, AR = 5 | 0.0058193264 | 0.0058193264 | arccosh(1/0.9)^2/(1.5 AR^2) | 7.5×10⁻¹⁶ | 5.8193e-3 |
| 0 | s for SC = 0.9, AR = 10 | 0.0014548316 | 0.0014548316 | arccosh(1/0.9)^2/(1.5 AR^2) | 8.9×10⁻¹⁶ | 1.4548e-3 |
| 0 | s for SC = 0.9, AR = 20 | 0.0003637079 | 0.0003637079 | arccosh(1/0.9)^2/(1.5 AR^2) | 1.5×10⁻¹⁶ | 3.6371e-4 |
| 0 | s for SC = 0.9, AR = 40 | 9.0926975×10⁻⁵ | 9.0926975×10⁻⁵ | arccosh(1/0.9)^2/(1.5 AR^2) | 1.2×10⁻¹⁵ | 9.0927e-5 |
| 0 | D\_B(950 C) (cm^2/s) | 4.4169887×10⁻¹⁵ |  |  |  | 4.41699e-15 |
| 0 | D\_B(1100 C) (cm^2/s) | 1.5938881×10⁻¹³ |  |  |  | 1.59389e-13 |
| 0 | sqrt(D1 t1) (nm) | 28.196772 |  |  |  | 28.1968 |
| 0 | sqrt(D2 t2) (nm) | 239.54117 |  |  |  | 239.541 |
| 0 | Q0 (cm^-2) | 3.1816651×10¹⁴ | 3.1816651×10¹⁴ | exact cell averages, N = 600 | 3.9×10⁻¹⁶ | 3.18167e14 |
| 0 | B, dry, 1100 C (um^2/h) | 0.023617435 |  |  |  | 0.0236174 |
| 0 | B/A, dry (100), 1100 C (um/h) | 0.16932304 |  |  |  | 0.169323 |
| 0 | tau (h) | 0.17411027 |  |  |  | 0.174110 |
| 0 | x\_ox(1 h) (um) | 0.11079524 | 0.11079524 | brentq on x^2 + Ax = B(t+tau) | 0 | 0.110795 |
| 0 | X(1 h) (um) | 0.037749905 |  |  |  | 0.0377499 |
| 0 | molar volume ratio Si/SiO2 | 0.44355138 |  |  |  | 0.4436 |
| 0 | c\_i/C\_B, m = 0.1 | 0.17644147 |  |  |  | 0.176441 |
| 0 | c\_i/C\_B, m = 0.3 | 0.41448211 |  |  |  | 0.414482 |
| 0 | A, m = 0.3 | −0.69556403 |  |  |  | -0.695564 |
| 0 | interface residual, m = 0.3 | −2.7755576×10⁻¹⁷ | 0 | exact (similarity) | 2.8×10⁻¹⁷\* |  |
| 0 | c\_i/C\_B, m = 1 | 0.78528933 |  |  |  | 0.785289 |
| 0 | A for m = 1/0.44 (r = 1) | 0 | 0 | exact: g = 0 | 0\* | 0 |
| 0 | c\_i/C\_B, m = 10 | 1.1990445 |  |  |  | 1.199044 |
| 0 | p\_obs of the three junctions | 2.0913228 |  |  |  | 2.091 |
| 0 | extrapolated, p = 2 (um) | 1.4155057 |  |  |  | 1.415506 |
| 0 | extrapolated, p = p\_obs (um) | 1.4155192 |  |  |  | 1.415520 |
| A1a | max \|c - cosh solution\|, N = 20 | 0.00045098665 |  |  |  | 4.510e-4 |
| A1a | max \|c - cosh solution\|, N = 40 | 0.0001149639 |  |  |  | 1.150e-4 |
| A1a | max \|c - cosh solution\|, N = 80 | 2.9018754×10⁻⁵ |  |  |  | 2.902e-5 |
| A1a | max \|c - cosh solution\|, N = 160 | 7.2894438×10⁻⁶ |  |  |  | 7.289e-6 |
| A1a | opening flux, N = 20 | 1.0295185 | 1.0300695 | phi tanh phi (O(h^2) apart) | 5.3×10⁻⁴ | 1.0295185 |
| A1a | opening flux, N = 40 | 1.0299317 | 1.0300695 | phi tanh phi (O(h^2) apart) | 1.3×10⁻⁴ | 1.0299317 |
| A1a | opening flux, N = 80 | 1.0300351 | 1.0300695 | phi tanh phi (O(h^2) apart) | 3.3×10⁻⁵ | 1.0300351 |
| A1a | opening flux, N = 160 | 1.0300609 | 1.0300695 | phi tanh phi (O(h^2) apart) | 8.4×10⁻⁶ | 1.0300609 |
| A1a | observed order, N 80 -> 160 | 1.9931049 | 2 | second order | 3.4×10⁻³ | 1.99 |
| A1a | max \|flux - sum reaction\|, N 20-160 | 3.2418512×10⁻¹⁴ | 0 | exact conservation | 3.2×10⁻¹⁴\* | 2.4e-12 |
| A1b | bottom cell, s = 0.0001, N = 160 | 0.99254659 | 0.99254666 | cosh(phi h/2)/cosh(phi) | 7.3×10⁻⁸ | 0.99254659 |
| A1b | mean h sum c, s = 0.0001, N = 160 | 0.99502972 | 0.99502982 | tanh(phi)/phi | 9.7×10⁻⁸ | 0.99502972 |
| A1b | bottom cell, s = 0.001, N = 160 | 0.92941799 | 0.92941864 | cosh(phi h/2)/cosh(phi) | 7.0×10⁻⁷ | 0.92941799 |
| A1b | mean h sum c, s = 0.001, N = 160 | 0.95282739 | 0.95282829 | tanh(phi)/phi | 9.5×10⁻⁷ | 0.95282739 |
| A1b | bottom cell, s = 0.01, N = 160 | 0.54096146 | 0.54096406 | cosh(phi h/2)/cosh(phi) | 4.8×10⁻⁶ | 0.54096146 |
| A1b | mean h sum c, s = 0.01, N = 160 | 0.68670728 | 0.68671303 | tanh(phi)/phi | 8.4×10⁻⁶ | 0.68670728 |
| A1b | bottom cell, s = 0.1, N = 160 | 0.041578416 | 0.041577534 | cosh(phi h/2)/cosh(phi) | 2.1×10⁻⁵ | 0.04157842 |
| A1b | mean h sum c, s = 0.1, N = 160 | 0.25795672 | 0.25797565 | tanh(phi)/phi | 7.3×10⁻⁵ | 0.25795672 |
| A1b | error ratio N 80/160, min of eight | 3.9984929 | 4 | second order | 3.8×10⁻⁴ | 4.0 |
| A1b | error ratio N 80/160, max of eight | 4.000059 | 4 | second order | 1.5×10⁻⁵ | 4.0 |
| A2a | wall SC, s = 0.01, 4 x 40 | 0.54061528 |  |  |  | 0.540615 |
| A2a | wall SC, s = 0.01, 8 x 80 | 0.54062787 |  |  |  | 0.540628 |
| A2a | wall SC, s = 0.01, 16 x 160 | 0.54063102 |  |  |  | 0.540631 |
| A2a | wall SC, s = 0.01, 32 x 320 | 0.5406318 |  |  |  | 0.540632 |
| A2a | centre, s = 0.01, 4 x 40 | 0.54162945 |  |  |  | 0.541629 |
| A2a | centre, s = 0.01, 8 x 80 | 0.54164191 |  |  |  | 0.541642 |
| A2a | centre, s = 0.01, 16 x 160 | 0.54164503 |  |  |  | 0.541645 |
| A2a | centre, s = 0.01, 32 x 320 | 0.54164581 |  |  |  | 0.541646 |
| A2a | max \|c\_w - 1D\|, s = 0.01, 32 x 320 | 0.0011098806 |  |  |  | 1.110e-3 |
| A2a | inflow 2D/1D, s = 0.01, 32 x 320 | 0.99913159 |  |  |  | 0.999132 |
| A2a | wall SC, s = 0.1, 4 x 40 | 0.041986854 |  |  |  | 0.041987 |
| A2a | wall SC, s = 0.1, 8 x 80 | 0.042039348 |  |  |  | 0.042039 |
| A2a | wall SC, s = 0.1, 16 x 160 | 0.042052468 |  |  |  | 0.042052 |
| A2a | wall SC, s = 0.1, 32 x 320 | 0.042055747 |  |  |  | 0.042056 |
| A2a | centre, s = 0.1, 4 x 40 | 0.042778078 |  |  |  | 0.042778 |
| A2a | centre, s = 0.1, 8 x 80 | 0.042830411 |  |  |  | 0.042830 |
| A2a | centre, s = 0.1, 16 x 160 | 0.04284349 |  |  |  | 0.042843 |
| A2a | centre, s = 0.1, 32 x 320 | 0.042846759 |  |  |  | 0.042847 |
| A2a | max \|c\_w - 1D\|, s = 0.1, 32 x 320 | 0.0092490402 |  |  |  | 9.249e-3 |
| A2a | inflow 2D/1D, s = 0.1, 32 x 320 | 0.99429393 |  |  |  | 0.994294 |
| A2a | max \|inflow - wall reaction\| | 1.374123×10⁻¹² | 0 | exact (weak form) | 1.4×10⁻¹²\* |  |
| A2b | (centre - wall)/wall, s = 0.01 | 0.0018755911 | 0.001875 | Bi\_w/2 estimate | 3.2×10⁻⁴ | 1.876e-3 |
| A2b | 2D/1D wall SC - 1, s = 0.01 | −0.00060687861 | −0.00060620654 | phi tanh phi Bi/6 - Bi/3 | 1.1×10⁻³ | -6.06e-4 |
| A2b | (centre - wall)/wall, s = 0.1 | 0.018808652 | 0.01875 | Bi\_w/2 estimate | 3.1×10⁻³ | 1.881e-2 |
| A2b | 2D/1D wall SC - 1, s = 0.1 | 0.011575816 | 0.011685217 | phi tanh phi Bi/6 - Bi/3 | 9.4×10⁻³ | +1.159e-2 |
| A2c | 2D wall SC, reacting floor, s = 0.01 | 0.5141422 | 0.51446344 | 1D closed form | 6.2×10⁻⁴ |  |
| A2c | its change from an inert floor, s = 0.01 | −0.048997497 | −0.048980796 | 1D closed form | 3.4×10⁻⁴ |  |
| A2c | SC with D\_K doubled, s = 0.01 | 0.71478027 |  |  |  |  |
| A2c | 2D wall SC, reacting floor, s = 0.1 | 0.035202419 | 0.034834625 | 1D closed form | 1.1×10⁻² |  |
| A2c | its change from an inert floor, s = 0.1 | −0.16295818 | −0.16211537 | 1D closed form | 5.2×10⁻³ |  |
| A2c | SC with D\_K doubled, s = 0.1 | 0.12878154 |  |  |  |  |
| A2c | s for SC = 0.9, AR = 10, reacting floor | 0.0013227699 |  |  |  |  |
| A3a | closing tau, s = 0.01, w\_min = 0.001 | 1.0290436 | 1 | continuum: exactly 1 | 2.9×10⁻² | 1.029044 |
| A3a | void, s = 0.01, w\_min = 0.001 | 0.5544204 |  |  |  | 0.554420 |
| A3a | closing tau, s = 0.01, w\_min = 0.0001 | 1.0730471 | 1 | continuum: exactly 1 | 7.3×10⁻² | 1.073047 |
| A3a | void, s = 0.01, w\_min = 0.0001 | 0.55441797 |  |  |  | 0.554418 |
| A3a | closing tau, s = 0.1, w\_min = 0.001 | 1.102826 | 1 | continuum: exactly 1 | 1.0×10⁻¹ | 1.102826 |
| A3a | void, s = 0.1, w\_min = 0.001 | 0.84141786 |  |  |  | 0.841418 |
| A3a | closing tau, s = 0.1, w\_min = 0.0001 | 1.5265019 | 1 | continuum: exactly 1 | 5.3×10⁻¹ | 1.526502 |
| A3a | void, s = 0.1, w\_min = 0.0001 | 0.84141559 |  |  |  | 0.841416 |
| A3b | void, s = 0.001, N = 400 | 0.23713328 | 0.23744694 | second solver (graded nodes) | 1.3×10⁻³ | 0.237133 |
| A3b | void, s = 0.001, N = 800 | 0.23729221 | 0.23744694 | second solver (graded nodes) | 6.5×10⁻⁴ | 0.237292 |
| A3b | void, s = 0.001, N = 1600 | 0.23737022 | 0.23744694 | second solver (graded nodes) | 3.2×10⁻⁴ | 0.237370 |
| A3b | void p\_obs, s = 0.001 | 1.0268059 | 1 | first order | 2.7×10⁻² | 1.03 |
| A3b | void extrapolated (p = 1), s = 0.001 | 0.23744823 | 0.23744694 | second solver (graded nodes) | 5.4×10⁻⁶ | 0.237448 |
| A3b | bottom omega, s = 0.001, N = 1600 | 0.30934062 |  |  |  | 0.30934 |
| A3b | void, s = 0.01, N = 400 | 0.55441797 | 0.55504464 | second solver (graded nodes) | 1.1×10⁻³ | 0.554418 |
| A3b | void, s = 0.01, N = 800 | 0.554737 | 0.55504464 | second solver (graded nodes) | 5.5×10⁻⁴ | 0.554737 |
| A3b | void, s = 0.01, N = 1600 | 0.55489256 | 0.55504464 | second solver (graded nodes) | 2.7×10⁻⁴ | 0.554893 |
| A3b | void p\_obs, s = 0.01 | 1.0362401 | 1 | first order | 3.6×10⁻² | 1.03 |
| A3b | void extrapolated (p = 1), s = 0.01 | 0.55504812 | 0.55504464 | second solver (graded nodes) | 6.3×10⁻⁶ | 0.555049 |
| A3b | bottom omega, s = 0.01, N = 1600 | 0.70404116 |  |  |  | 0.70404 |
| A3b | void, s = 0.1, N = 400 | 0.84141559 | 0.84216839 | second solver (graded nodes) | 8.9×10⁻⁴ | 0.841416 |
| A3b | void, s = 0.1, N = 800 | 0.84180503 | 0.84216839 | second solver (graded nodes) | 4.3×10⁻⁴ | 0.841805 |
| A3b | void, s = 0.1, N = 1600 | 0.84199077 | 0.84216839 | second solver (graded nodes) | 2.1×10⁻⁴ | 0.841991 |
| A3b | void p\_obs, s = 0.1 | 1.0681926 | 1 | first order | 6.8×10⁻² | 1.06 |
| A3b | void extrapolated (p = 1), s = 0.1 | 0.8421765 | 0.84216839 | second solver (graded nodes) | 9.6×10⁻⁶ | 0.842177 |
| A3b | bottom omega, s = 0.1, N = 1600 | 0.98005342 |  |  |  | 0.98005 |
| A3b | void, N = 400, dtau halved (s 0.01) | 0.55442034 | 0.5544204 | the run with dtau = 0.2/N | 1.1×10⁻⁷ | 0.554420 |
| A3c | void, phi0 = 0.01225 | 0.0087177069 |  |  |  | 0.00872 |
| A3c | void, phi0 = 0.02178 | 0.015260658 |  |  |  | 0.01526 |
| A3c | void, phi0 = 0.03873 | 0.026835294 |  |  |  | 0.02684 |
| A3c | void, phi0 = 0.06887 | 0.047149025 |  |  |  | 0.04715 |
| A3c | void, phi0 = 0.1225 | 0.082262709 |  |  |  | 0.08226 |
| A3c | void, phi0 = 0.2178 | 0.14146609 |  |  |  | 0.14147 |
| A3c | void, phi0 = 0.3873 | 0.2368114 |  |  |  | 0.23681 |
| A3c | void, phi0 = 0.6887 | 0.37751301 |  |  |  | 0.37751 |
| A3c | void, phi0 = 1.225 | 0.5537591 |  |  |  | 0.55376 |
| A3c | void, phi0 = 2.178 | 0.72239762 |  |  |  | 0.72240 |
| A3c | void, phi0 = 3.873 | 0.84058484 |  |  |  | 0.84058 |
| A3c | void/phi0, s = 1e-06, N = 800 | 0.69901384 |  |  |  | 0.6990 |
| A3c | void/phi0, s = 1e-05, N = 800 | 0.69271445 |  |  |  | 0.6927 |
| A3c | void/phi0, s = 0.0001, N = 800 | 0.67297879 |  |  |  | 0.6730 |
| A3d | second solver, AR = 20, s = 1e-4 | 0.15801325 | 0.15801325 | AR 10, s = 4e-4 (same phi0) | 0 |  |
| A3d | void, phi0 = 0.24495, N = 200 | 0.15757657 | 0.15801325 | second solver (graded nodes) | 2.8×10⁻³ | 0.157577 |
| A3d | void, phi0 = 0.24495, N = 800 | 0.15790758 | 0.15801325 | second solver (graded nodes) | 6.7×10⁻⁴ | 0.157908 |
| B1a | max \|c - 1\|, N = 150 | 1.2212453×10⁻¹⁴ | 0 | exact (uniform) | 1.2×10⁻¹⁴\* | 1.9e-14 |
| B1a | Q\_ox (um), N = 150 | 0.037749905 | 0.037749905 | X(1 h) - X(0) | 3.7×10⁻¹⁵ | 0.037749904815962 |
| B1a | dose balance, N = 150 | −1.110223×10⁻¹⁶ | 0 | conservation | 1.1×10⁻¹⁶\* | -1.6e-15 |
| B1a | max \|c - 1\|, N = 600 | 1.5543122×10⁻¹⁴ | 0 | exact (uniform) | 1.6×10⁻¹⁴\* | 1.8e-14 |
| B1a | Q\_ox (um), N = 600 | 0.037749905 | 0.037749905 | X(1 h) - X(0) | 7.5×10⁻¹⁵ | 0.037749904815962 |
| B1a | dose balance, N = 600 | −5.5511151×10⁻¹⁶ | 0 | conservation | 5.6×10⁻¹⁶\* | -1.8e-15 |
| B1b | N2 junction, N = 150 (um) | 1.4410746 |  |  |  | 1.441075 |
| B1b | N2 surface cell, N = 150 (cm^-3) | 7.4598399×10¹⁸ | 7.4594264×10¹⁸ | Smith (week 7) | 5.5×10⁻⁵ | 7.45984e18 |
| B1b | N2 dose balance, N = 150 | −1.1035355×10⁻¹³ | 0 | conservation | 1.1×10⁻¹³\* | -2.4e-14 |
| B1b | N2 junction, N = 300 (um) | 1.4381885 |  |  |  | 1.438188 |
| B1b | N2 surface cell, N = 300 (cm^-3) | 7.45953×10¹⁸ | 7.4594264×10¹⁸ | Smith (week 7) | 1.4×10⁻⁵ | 7.45953e18 |
| B1b | N2 dose balance, N = 300 | 2.4578745×10⁻¹³ | 0 | conservation | 2.5×10⁻¹³\* | -4.8e-13 |
| B1b | N2 junction, N = 600 (um) | 1.4374861 |  |  |  | 1.437486 |
| B1b | N2 surface cell, N = 600 (cm^-3) | 7.4594523×10¹⁸ | 7.4594264×10¹⁸ | Smith (week 7) | 3.5×10⁻⁶ | 7.45945e18 |
| B1b | N2 dose balance, N = 600 | 7.0748402×10⁻¹³ | 0 | conservation | 7.1×10⁻¹³\* | -1.6e-12 |
| B1b | N2 junction p\_obs | 2.0388441 | 2 | second order | 1.9×10⁻² | 2.04 |
| B1b | N2 junction extrapolated (p\_obs) (um) | 1.4372602 | 1.437251 | Smith (week 7) | 6.4×10⁻⁶ | 1.437260 |
| B1b | Smith's surface concentration (cm^-3) | 7.4594264×10¹⁸ |  |  |  | 7.45943e18 |
| B1b | N = 150: max \|c - week 7\| / max c | 0 | 0 | week 7's integrate() | 0\* |  |
| B2 | max error vs similarity, N = 50 | 0.0053126122 |  |  |  | 5.313e-3 |
| B2 | max error vs similarity, N = 100 | 0.0011949604 |  |  |  | 1.195e-3 |
| B2 | max error vs similarity, N = 200 | 0.00029704401 |  |  |  | 2.970e-4 |
| B2 | max error vs similarity, N = 400 | 7.4415437×10⁻⁵ |  |  |  | 7.442e-5 |
| B2 | max error vs similarity, N = 800 | 1.8650744×10⁻⁵ |  |  |  | 1.865e-5 |
| B2 | max error vs similarity, N = 1600 | 4.6696655×10⁻⁶ |  |  |  | 4.670e-6 |
| B2 | observed order, N 800 -> 1600 | 1.997842 | 2 | second order | 1.1×10⁻³ | 2.00 |
| B2 | max \|dose balance\|, N = 50-1600 | 9.1524013×10⁻¹⁵ | 0 | conservation | 9.2×10⁻¹⁵\* | 9e-15 |
| B2 | c\_i/C\_B extrapolated, N = 1600 | 0.41448455 | 0.41448211 | similarity solution | 5.9×10⁻⁶ | 0.4144846 |
| B3a | junction (surface), N = 150 (um) | 1.418331 |  |  |  | 1.418331 |
| B3a | junction (interface), N = 150 (um) | 1.3805811 |  |  |  | 1.380581 |
| B3a | c\_i, N = 150 (cm^-3) | 1.73594×10¹⁸ |  |  |  | 1.73594e18 |
| B3a | Q\_Si, N = 150 (cm^-2) | 1.1582299×10¹⁴ |  |  |  | 1.15823e14 |
| B3a | dose balance, N = 150 | 8.2874207×10⁻¹⁵ | 0 | conservation | 8.3×10⁻¹⁵\* | -3e-15 |
| B3a | peak, N = 150 (cm^-3) | 2.2302819×10¹⁸ |  |  |  | 2.23028e18 |
| B3a | peak below the interface, N = 150 (um) | 0.1705347 |  |  |  | 0.1705 |
| B3a | junction (surface), N = 300 (um) | 1.4161794 |  |  |  | 1.416179 |
| B3a | junction (interface), N = 300 (um) | 1.3784295 |  |  |  | 1.378429 |
| B3a | c\_i, N = 300 (cm^-3) | 1.7357726×10¹⁸ |  |  |  | 1.73577e18 |
| B3a | Q\_Si, N = 300 (cm^-2) | 1.1581547×10¹⁴ |  |  |  | 1.15815e14 |
| B3a | dose balance, N = 300 | 9.8140508×10⁻¹⁵ | 0 | conservation | 9.8×10⁻¹⁵\* | -5e-15 |
| B3a | peak, N = 300 (cm^-3) | 2.2299417×10¹⁸ |  |  |  | 2.22994e18 |
| B3a | peak below the interface, N = 300 (um) | 0.16890988 |  |  |  | 0.1689 |
| B3a | c\_i, N = 600 (cm^-3) | 1.7357274×10¹⁸ |  |  |  | 1.73573e18 |
| B3a | Q\_Si, N = 600 (cm^-2) | 1.1581341×10¹⁴ |  |  |  | 1.15813e14 |
| B3a | dose balance, N = 600 | 1.7447201×10⁻¹⁴ | 0 | conservation | 1.7×10⁻¹⁴\* | -2e-14 |
| B3a | peak, N = 600 (cm^-3) | 2.2298859×10¹⁸ |  |  |  | 2.22989e18 |
| B3a | peak below the interface, N = 600 (um) | 0.16970719 |  |  |  | 0.1697 |
| B3a | Q\_ox, N = 600 (cm^-2) | 2.0235309×10¹⁴ |  |  |  | 2.02353e14 |
| B3a | junction p\_obs | 2.0911779 | 2 | second order | 4.6×10⁻² | 2.09 |
| B3a | junction (surface), N = 600 (um) | 1.4156744 | 1.4155061 | Richardson (p = 2) | 1.2×10⁻⁴ | 1.415674 |
| B3a | junction (interface), N = 600 (um) | 1.3779245 | 1.3777562 | Richardson (p = 2) | 1.2×10⁻⁴ | 1.377924 |
| B3b | Q\_Si/Q0, N = 600 | 0.36400253 |  |  |  | 0.36400 |
| B3b | Q\_ox/Q0, N = 600 | 0.63599747 | 0.63599747 | 1 - Q\_Si/Q0 (conservation) | 2.7×10⁻¹⁴ | 0.63600 |
| B3b | N2 surface / dry interface c | 4.2975943 |  |  |  | 4.30 |
| B3b | junction N2 - dry, surface (nm) | 21.744923 |  |  |  | 21.8 |
| B3b | junction N2 - dry, interface (nm) | 59.494828 |  |  |  | 59.5 |
| B3c | Q\_Si/Q0, m = 0.1 | 0.16245811 |  |  |  | 0.16246 |
| B3c | c\_i, m = 0.1 (cm^-3) | 3.7503561×10¹⁷ |  |  |  | 3.7504e17 |
| B3c | junction (interface), m = 0.1 (um) | 1.351952 |  |  |  | 1.35195 |
| B3c | Q\_Si/Q0, m = 0.3 | 0.364009 |  |  |  | 0.36401 |
| B3c | c\_i, m = 0.3 (cm^-3) | 1.7357726×10¹⁸ |  |  |  | 1.7358e18 |
| B3c | junction (interface), m = 0.3 (um) | 1.3784295 |  |  |  | 1.37843 |
| B3c | Q\_Si/Q0, m = 1 | 0.67791178 |  |  |  | 0.67791 |
| B3c | c\_i, m = 1 (cm^-3) | 4.7255529×10¹⁸ |  |  |  | 4.7256e18 |
| B3c | junction (interface), m = 1 (um) | 1.3941993 |  |  |  | 1.39420 |
| B3c | Q\_Si/Q0, m = 2.27 | 0.83277286 |  |  |  | 0.83277 |
| B3c | c\_i, m = 2.27 (cm^-3) | 6.4320188×10¹⁸ |  |  |  | 6.4320e18 |
| B3c | junction (interface), m = 2.27 (um) | 1.3988353 |  |  |  | 1.39884 |
| B3c | Q\_Si/Q0, m = 10 | 0.95761972 |  |  |  | 0.95762 |
| B3c | c\_i, m = 10 (cm^-3) | 7.8874484×10¹⁸ |  |  |  | 7.8874e18 |
| B3c | junction (interface), m = 10 (um) | 1.4018701 |  |  |  | 1.40187 |
| B3d | dose in the first 11 nm / Q0 | 0.30792283 |  |  |  |  |
| B3d | Q\_Si/Q0, first 25 nm grown in 1 min | 0.19162744 |  |  |  |  |
| B3d | Q\_Si/Q0, first 25 nm grown in 3 min | 0.20398554 |  |  |  |  |
| B3d | Q\_Si/Q0, first 25 nm grown in 6 min | 0.22387742 |  |  |  |  |

</details>

## Differences from the course's reference solution

Every number of the course's reference solution that this run computes agrees with it to the digits it gives, except entries at round-off level and a few derived quantities that it formed from rounded or extrapolated values. The notebook's last section has the details:

- **The opening flux minus the total reaction is at most 3.2×10⁻¹⁴ in size** (the reference solution: up to 2.4×10⁻¹², growing with N). Week 7's row-excess Thomas eliminates with the small reaction term itself instead of forming it as the difference of large diagonal entries.
- **The observed orders of the void fraction are 1.027, 1.036 and 1.068 from the unrounded values** (the reference solution: 1.03, 1.03, 1.06, which the six-decimal values also give here); the neighbouring-grid differences are only 0.8–3.9×10⁻⁴.
- **The junction under dry oxygen is 21.7 nm shallower than under N₂**, not 21.8: Smith's exact N₂ junction is 1.437251 μm, the value extrapolated from three grids with the observed order 1.437260 μm.
- **The 2D/1D differences of Task A2(b)** are −6.069×10⁻⁴ and 1.1576×10⁻² (the reference solution: −6.06×10⁻⁴ and 1.159×10⁻², from the rounded step coverages).
- **The dose balances are relative to the initial dose**; like the reference solution's they are at round-off level, and their signs and digits depend on the order of the floating-point operations.

## Figures

![Thiele](work/figures/fig1_thiele.png)

*Tasks A1 and A2. Left: the cosh solution (lines), finite volumes at N = 20 (circles) and the two-dimensional sidewall value (dotted) for s = 10⁻³, 10⁻² and 10⁻¹. Right: step coverage 1/cosh φ and effectiveness tanh φ/φ against the Thiele modulus, with the finite-volume values at N = 160.*

![Filling](work/figures/fig2_fill.png)

*Task A3. Left: the voids at closing for four sticking coefficients, drawn ±ω/2 about the trench centre. Right: the void fraction against φ₀; it tends to 0.70 φ₀ (dotted) and is 4% below that line at φ₀ = 0.12.*

![Similarity](work/figures/fig1_similarity.png)

*Task B2. Left: the depleted boron profile in the silicon ahead of the moving interface, the similarity solution and finite volumes at N = 100. Right: the maximum error against N, slope −2.*

![Process](work/figures/fig2_process.png)

*Task B3. Left: boron after 1 h at 1100 °C in N₂ (with Smith's closed form) and in dry oxygen, with the oxidized silicon shaded. Right: the fraction of the dose left in silicon against the segregation coefficient.*

![Convergence](work/figures/fig3_convergence.png)

*Task 4. Errors against exact solutions and neighbouring-grid differences against N: the Thiele profile, the similarity solution and the junction depths at slope −2, the void fraction at slope −1.*

## Files

| File | Contents |
|---|---|
| `work/hand_calculations.py` | Task 0 formulas: Thiele modulus, step coverage, effectiveness, wall Biot number, kinetic theory, the design rule; segregation ratio and similarity coefficients; observed order and Richardson extrapolation |
| `work/thiele.py` | finite volumes for (ω²c′)′ = φ₀²c with a half-cell opening and harmonic face coefficients; the Heun filling with the interpolated closing; a second solver for the void; the step coverage with a reacting floor |
| `work/trench2d.py` | the half trench with P1 elements (scikit-fem), the Robin sidewall (and floor), the inflow from the reactions |
| `work/segregation.py` | finite volumes in the Landau coordinate with moving faces and segregation at the interface, Crank–Nicolson with a Rannacher start; the similarity solution; the drive-ins |
| `work/case_store.py` | stores long runs per case in JSON, keyed by their parameters and a hash of the code |
| `work/results/fill_cases.json` | the 29 filling runs of Task A3 (closing time, void, bottom width, the closing profile for N ≤ 400) |
| `work/test_*.py` | 32 tests |
| `work/lab09.ipynb`, `work/lab09.html` | the executed notebook |
| `work/figures/` | the five figures above |

## Run

```bash
conda activate cms
cd week09/work
pytest -q
jupyter lab lab09.ipynb   # Run All, about a minute with results/fill_cases.json in place
```
