# Week 12: Phase field I — the Cahn–Hilliard equation, linear stability and explicit differences

The one-dimensional Cahn–Hilliard equation by explicit finite differences, checked in three separate layers. First the simulation against its own difference equation: linearised, it multiplies a Fourier mode by exactly 1 + ΔtR_d per step, so the measured growth rate of a small mode must equal ln(1 + ΔtR_d)/Δt up to the cubic term, which falls with the square of the amplitude. Then the difference equation against the continuous one: the error in the growth rate is first order in time and second order in space, and fourth order at the fastest mode k_max, where R(k) is stationary. Last the physics: the fastest mode is k_max = √(−f″/2κ) (the syllabus criterion), relaxed interfaces carry the tanh energy σ = 2√2/3, and the plateaus of a regular solution sit at the binodal of week 10's common tangent. The explicit stability limit, close to Δx⁴/8 on fine grids, is tested on both sides, before and after phase separation.

The executed notebook [`work/lab12.ipynb`](work/lab12.ipynb) shows every number and figure; [`work/lab12.html`](work/lab12.html) is the same notebook as a web page. The seven relaxation runs of Task 4 (about eight minutes) are kept in [`work/results/relax_cases.json`](work/results/relax_cases.json) and recomputed only when their parameters or the code change.

## Tasks

| Task | What is done | Checked against |
|---|---|---|
| 0 | Hand values: f′, f″, the spinodal, the energy of a small wave, the tanh profile; k_max, λ_max, R_max, k_c for four compositions; the main grid, K², R_d and Δt_c; conservation in one step; binodal, f″ and σ of the regular solution | numerical maxima of R and R_d; g(π/Δx) = −1; week 10's common tangent; σ = 2√2/3 |
| 1 | Growth rates of seven single modes (a₀ = 10⁻¹⁰ and 10⁻⁶) and the neighbours of k_max; spinodal decomposition from noise, one seed to t = 400 and 200 seeds to t = 30 | ln(1 + ΔtR_d)/Δt; k_max = √(−f″/2κ) |
| 2 | Space error of the growth rate at k_max and at half of it (N = 64–1024); time error (Δt = 0.01–0.00125) | the leading-order formulas −k⁸Δx⁴/144, ∂R/∂(k²)·(−k⁴Δx²/12) and −ΔtR_d²/2 |
| 3 | Δt_c against Δx⁴/8; runs on either side of the limit, from noise and from the separated state | g(π/Δx) = ±1; the most negative eigenvalue of the linearised operator |
| 4 | Coarsening to t = 400; two relaxed tanh interfaces (N = 80–320); growth rates of the regular solution in the u and c forms; its two-phase equilibria (θ = 0.8, 0.9) | F decreasing, mass conserved; 2σ; the difference equation; the binodal and 2σ |

## Key results

- **Program verification.** The measured growth rates of seven modes equal the exact rate of the linearised difference equation to 8.8×10⁻¹⁴; that largest difference, at m = 16, is the cubic term of f′ and falls to round-off, 10⁻¹⁶, when a₀ is lowered from 10⁻¹⁰ to 10⁻¹². One step multiplies a mode by 1 + ΔtR_d to 10⁻¹², the total mass drifts by 9.0×10⁻¹⁴ over 80 000 steps, and F falls at every record.
- **The syllabus criterion.** The fastest of the measured modes is m = 16, k = 0.707107 = √(−f″/2κ); its neighbours m = 15 and 17 grow 1.70% and 1.25% more slowly. From noise with seed 12 the structure-factor peak starts at the strongest mode of the noise (m = 13); m = 16 overtakes it at t = 15, holds the peak until t = 52, and loses it before the first domains disappear (still 15 regions at t = 60, 13 at t = 80). One seed is weak evidence, because by t = 30 the fastest mode has gained only 14% and 10% on its neighbours: over 200 seeds the peak at t = 30 is exactly at m = 16 in 30.0% of the runs, within 15–17 in 83.0% and within 14–18 in 97.5%.
- **A second-order scheme that looks fourth order at k_max.** R_d − R falls by 15.97 per halving of Δx at k_max but by 4.00 at half of k_max, as the leading-order formulas say; checking only k_max would suggest a fourth-order method. The time error follows −ΔtR_d²/2 and at Δt = 0.005 is about four times the space error of N = 256.
- **Stability on both sides.** While c is near 0 the limit at N = 256 is Δt_c = 0.012884 (f″ = −1): Δt = 0.0128 is stable for the 2000 steps tested and 0.0130 blows up at step 1116. As the domains form, f″ rises and the limit falls: continued, the run with 0.0128 blows up after about 6500 steps, from round-off, to which its highest mode had decayed. For the separated state of t = 400 it is 0.010774, from the most negative eigenvalue of the linearised operator: 0.0107 is stable for 20 000 steps, 0.0108 and 0.011 blow up at steps 5720 and 727. Δt_c for f″ = 2, 0.010302, is a safe bound for every state with |c| ≤ 1; its ratio to Δx⁴/8 rises to 0.9905 at N = 1024.
- **Interfaces and the regular solution.** Two relaxed interfaces carry F − 2σ = −4.916×10⁻⁴ at N = 320, falling at second order. The plateaus of the regular solution sit at week 10's binodal to 1.25×10⁻⁷ (θ = 0.8) and 1.09×10⁻⁶ (θ = 0.9), a gap set by the finite plateau width, not by the grid. Stored as u = c − ½ the perturbation grows exactly as predicted; stored as the last digits of c ≈ 0.5 its growth rate is off by a relative 1.15×10⁻⁴.

## Validation

Each value, next to an independent check where there is one: the exact prediction of the difference equation, a closed form, a numerical maximum, week 10's common tangent, a leading-order error formula, or a conservation or equilibrium condition.

| Task | Quantity | This run | Check | Check from | Rel. diff |
|---|---|---|---|---|---|
| 0 | spinodal composition | 0.57735027 | 0.57735027 | sqrt(1/3) | 1.9×10⁻¹⁶ |
| 0 | f'(c) at x = 1 | −0.38314928 | −0.38314928 | +kappa c\_xx (closed form) | 0 |
| 0 | k\_max, c0 = 0.55 | 0.21505813 | 0.21505813 | numerical max of R(k) | 6.2×10⁻¹⁰ |
| 0 | R\_max, c0 = 0.55 | 0.0021390625 | 0.0021390625 | numerical max of R(k) | 0 |
| 0 | max of R\_d (numerical) | 0.25 | 0.25 | R\_max = f''^2/4 | 0 |
| 0 | k of the R\_d maximum | 0.711731 | 0.711731 | numerical max of R\_d(k) | 2.3×10⁻¹⁰ |
| 0 | g(pi/dx) at dt\_c(f'' = 2) | −1 | −1 | definition of dt\_c | 0 |
| 0 | one step: change of sum c | 0 | 0 | exact conservation | 0\* |
| 0 | x\_b, theta = 0.8 | 0.14479411 | 0.14479411 | week 10 hull + Newton | 5.8×10⁻¹⁶ |
| 0 | sigma, double well (quad) | 0.94280904 | 0.94280904 | 2 sqrt(2)/3 | 1.2×10⁻¹⁶ |
| 1a | measured rate, m = 16 | 0.24980307 | 0.24980307 | ln(1 + dt R\_d)/dt | 3.5×10⁻¹³ |
| 1a | measured rate, m = 24 | −0.10149058 | −0.10149058 | ln(1 + dt R\_d)/dt | 4.0×10⁻¹⁵ |
| 1a | k of the fastest measured mode | 0.70710678 | 0.70710678 | sqrt(-f''/(2 kappa)) | 0 |
| 1a | m = 16, a0 = 1e-12: measured - predicted | −8.3266727×10⁻¹⁷ | 0 | linearised equation | 8.3×10⁻¹⁷\* |
| 1b | a0 = 1e-6: measured - predicted, m = 16 | −8.8217868×10⁻⁶ |  |  |  |
| 1c | peak mode at t = 30 | 16 | 16 | k\_max (m = 16) | 0 |
| 1c | mean peak mode, 200 seeds, t = 30 | 15.755 | 16 | k\_max (m = 16) | 1.5×10⁻² |
| 2a | ratio m = 16, N 512 -> 1024 | 15.969189 | 16 | fourth order (stationary R) | 1.9×10⁻³ |
| 2a | ratio m = 8, N 512 -> 1024 | 3.9994376 | 4 | second order | 1.4×10⁻⁴ |
| 2a | R\_d - R, m = 16, N = 256 | −4.0865138×10⁻⁵ |  |  |  |
| 2b | measured - R\_d, dt = 0.005 | −0.0001560689 | −0.00015619892 | -dt R\_d^2/2 (leading order) | 8.3×10⁻⁴ |
| 3a | dt\_c(2)/(dx^4/8), N = 1024 | 0.99045372 | 1 | dx -> 0 limit | 9.5×10⁻³ |
| 3b | blow-up step, dt = 0.0130 | 1116 |  |  |  |
| 3c | limit of the t = 400 state | 0.010774052 |  |  |  |
| 3c | blow-up step, dt = 0.011 | 727 |  |  |  |
| 4a | max \|mass drift\| | 9.0266414×10⁻¹⁴ | 0 | exact conservation | 9.0×10⁻¹⁴\* |
| 4a | F(400) | 22.300831 |  |  |  |
| 4b | F - 2 sigma, t = 100, N = 320 | −0.00049155017 |  |  |  |
| 4b | F - 2 sigma ratio, N 160 -> 320 | 4.0124382 | 4 | second order | 3.1×10⁻³ |
| 4c | u form - predicted, theta = 0.9 | −1.3877788×10⁻¹⁷ | 0 | exact difference equation | 1.4×10⁻¹⁷\* |
| 4c | theta 0.9, a0 = 1e-10: c form rel. | 0.00011458605 |  |  |  |
| 4d | plateau - x\_b, theta = 0.8, N = 240 | 1.2516113×10⁻⁷ |  |  |  |
| 4d | excess - 2 sigma ratio, theta = 0.8 | 4.0203355 | 4 | second order | 5.1×10⁻³ |
| 4d | std of mu, theta = 0.9, N = 240 | 5.8946824×10⁻¹⁰ | 0 | equilibrium: mu uniform | 5.9×10⁻¹⁰\* |

<details>
<summary>Full summary table (147 rows, as printed at the end of the notebook)</summary>

`05` is the value printed in the course's reference solution (not included in this repository). A `*` in `Rel. diff` means the check value is 0 and the absolute value is shown. Rows checked against a leading-order formula differ from it by the next order.

| Task | Quantity | This run | Check | Check from | Rel. diff | 05 |
|---|---|---|---|---|---|---|
| 0 | f'(0.5) | −0.375 |  |  |  | -0.375 |
| 0 | spinodal composition | 0.57735027 | 0.57735027 | sqrt(1/3) | 1.9×10⁻¹⁶ | 0.577350 |
| 0 | dF/L, A = 0.1, k = 0.5 | −0.001875 | −0.001875 | quad over a period - 3A^4/32 | 2.2×10⁻¹⁵ | -0.001875 |
| 0 | dF/L, A = 0.1, k = 1.2 | 0.0011 | 0.0011 | quad over a period - 3A^4/32 | 4.5×10⁻¹⁵ | +0.0011 |
| 0 | tanh profile c(1) | 0.60885937 |  |  |  | 0.608859 |
| 0 | f'(c) at x = 1 | −0.38314928 | −0.38314928 | +kappa c\_xx (closed form) | 0 | -0.383149 |
| 0 | k\_max, c0 = 0.0 | 0.70710678 | 0.70710678 | numerical max of R(k) | 6.2×10⁻¹⁰ | 0.707107 |
| 0 | lambda\_max, c0 = 0.0 | 8.8857659 |  |  |  | 8.885766 |
| 0 | R\_max, c0 = 0.0 | 0.25 | 0.25 | numerical max of R(k) | 0 | 0.25 |
| 0 | k\_c, c0 = 0.0 | 1 |  |  |  | 1 |
| 0 | k\_max, c0 = 0.3 | 0.6041523 | 0.6041523 | numerical max of R(k) | 6.2×10⁻¹⁰ | 0.604152 |
| 0 | lambda\_max, c0 = 0.3 | 10.400002 |  |  |  | 10.400002 |
| 0 | R\_max, c0 = 0.3 | 0.133225 | 0.133225 | numerical max of R(k) | 0 | 0.133225 |
| 0 | k\_c, c0 = 0.3 | 0.85440037 |  |  |  | 0.854400 |
| 0 | k\_max, c0 = 0.5 | 0.35355339 | 0.35355339 | numerical max of R(k) | 6.2×10⁻¹⁰ | 0.353553 |
| 0 | lambda\_max, c0 = 0.5 | 17.771532 |  |  |  | 17.771532 |
| 0 | R\_max, c0 = 0.5 | 0.015625 | 0.015625 | numerical max of R(k) | 0 | 0.015625 |
| 0 | k\_c, c0 = 0.5 | 0.5 |  |  |  | 0.5 |
| 0 | k\_max, c0 = 0.55 | 0.21505813 | 0.21505813 | numerical max of R(k) | 6.2×10⁻¹⁰ | 0.215058 |
| 0 | lambda\_max, c0 = 0.55 | 29.216218 |  |  |  | 29.216218 |
| 0 | R\_max, c0 = 0.55 | 0.0021390625 | 0.0021390625 | numerical max of R(k) | 0 | 0.00213906 |
| 0 | k\_c, c0 = 0.55 | 0.30413813 |  |  |  | 0.304138 |
| 0 | L | 142.17225 |  |  |  | 142.172254 |
| 0 | K^2 at k\_max, N = 256 | 0.49360742 |  |  |  | 0.493607 |
| 0 | R\_d at k\_max, N = 256 | 0.24995913 |  |  |  | 0.249959 |
| 0 | max of R\_d (numerical) | 0.25 | 0.25 | R\_max = f''^2/4 | 0 | 0.25 |
| 0 | k of the R\_d maximum | 0.711731 | 0.711731 | numerical max of R\_d(k) | 2.3×10⁻¹⁰ | 0.711731 |
| 0 | dt\_c, f'' = -1 | 0.012884212 |  |  |  | 0.0128842 |
| 0 | dt\_c, f'' = 2 | 0.010302052 |  |  |  | 0.0103021 |
| 0 | g(pi/dx) at dt\_c(f'' = 2) | −1 | −1 | definition of dt\_c | 0 | -1 |
| 0 | one step: change of sum c | 0 | 0 | exact conservation | 0\* | -3.6e-15 |
| 0 | x\_b, theta = 0.8 | 0.14479411 | 0.14479411 | week 10 hull + Newton | 5.8×10⁻¹⁶ | 0.14479411 |
| 0 | f''(x\_b), theta = 0.8 | 1.230267 |  |  |  | 1.23027 |
| 0 | sigma, theta = 0.8 | 0.082382195 |  |  |  | 0.0823822 |
| 0 | x\_b, theta = 0.9 | 0.23728524 | 0.23728524 | week 10 hull + Newton | 5.8×10⁻¹⁶ | 0.23728524 |
| 0 | f''(x\_b), theta = 0.9 | 0.48644945 |  |  |  | 0.48645 |
| 0 | sigma, theta = 0.9 | 0.030398612 |  |  |  | 0.0303986 |
| 0 | x\_b, theta = 0.95 | 0.3102574 | 0.3102574 | week 10 hull + Newton | 3.2×10⁻¹⁵ | 0.31025740 |
| 0 | f''(x\_b), theta = 0.95 | 0.21964956 |  |  |  | 0.21965 |
| 0 | sigma, theta = 0.95 | 0.010965956 |  |  |  | 0.0109660 |
| 0 | sigma, double well (quad) | 0.94280904 | 0.94280904 | 2 sqrt(2)/3 | 1.2×10⁻¹⁶ | 0.942809 |
| 1a | measured rate, m = 4 | 0.030247626 | 0.030247626 | ln(1 + dt R\_d)/dt | 1.1×10⁻¹⁶ | 0.0302476 |
| 1a | measured rate, m = 8 | 0.1090443 | 0.1090443 | ln(1 + dt R\_d)/dt | 2.5×10⁻¹⁶ | 0.1090443 |
| 1a | measured rate, m = 12 | 0.20115623 | 0.20115623 | ln(1 + dt R\_d)/dt | 6.1×10⁻¹⁵ | 0.2011562 |
| 1a | measured rate, m = 16 | 0.24980307 | 0.24980307 | ln(1 + dt R\_d)/dt | 3.5×10⁻¹³ | 0.2498031 |
| 1a | measured rate, m = 20 | 0.17932939 | 0.17932939 | ln(1 + dt R\_d)/dt | 4.2×10⁻¹⁵ | 0.1793294 |
| 1a | measured rate, m = 24 | −0.10149058 | −0.10149058 | ln(1 + dt R\_d)/dt | 4.0×10⁻¹⁵ | -0.1014906 |
| 1a | measured rate, m = 28 | −0.69584999 | −0.69584999 | ln(1 + dt R\_d)/dt | 1.6×10⁻¹⁶ | -0.6958500 |
| 1a | k of the fastest measured mode | 0.70710678 | 0.70710678 | sqrt(-f''/(2 kappa)) | 0 | 0.707107 |
| 1a | m = 16: difference 1e-9 / 1e-10 | 100.04846 | 100 | cubic term, prop. to a0^2 | 4.8×10⁻⁴ |  |
| 1a | m = 16, a0 = 1e-12: measured - predicted | −8.3266727×10⁻¹⁷ | 0 | linearised equation | 8.3×10⁻¹⁷\* |  |
| 1b | a0 = 1e-6: measured - predicted, m = 8 | −6.5754471×10⁻¹¹ |  |  |  | about 1e-10 |
| 1b | a0 = 1e-6: measured - predicted, m = 12 | −1.2658893×10⁻⁷ |  |  |  | -1.27e-7 |
| 1b | a0 = 1e-6: measured - predicted, m = 16 | −8.8217868×10⁻⁶ |  |  |  | -8.82e-6 |
| 1b | a0 = 1e-6: measured - predicted, m = 20 | −6.7941089×10⁻⁸ |  |  |  | -6.8e-8 |
| 1c | peak mode at t = 10 | 13 |  |  |  | 13 |
| 1c | peak mode at t = 30 | 16 | 16 | k\_max (m = 16) | 0 | 16 |
| 1c | mean peak mode, 200 seeds, t = 30 | 15.755 | 16 | k\_max (m = 16) | 1.5×10⁻² |  |
| 1c | first t with max\|c\| > 0.9 | 44 |  |  |  | 44 |
| 1c | positive regions at t = 50 | 15 |  |  |  | 15 |
| 2a | R\_d - R, m = 16, N = 64 | −0.0089709815 |  |  |  | -8.9710e-3 |
| 2a | R\_d - R, m = 16, N = 128 | −0.00063400209 |  |  |  | -6.3400e-4 |
| 2a | R\_d - R, m = 16, N = 256 | −4.0865138×10⁻⁵ |  |  |  | -4.0865e-5 |
| 2a | R\_d - R, m = 16, N = 512 | −2.5738362×10⁻⁶ |  |  |  | -2.5738e-6 |
| 2a | R\_d - R, m = 16, N = 1024 | −1.6117513×10⁻⁷ |  |  |  | -1.6118e-7 |
| 2a | R\_d - R, m = 8, N = 64 | −0.0047607623 |  |  |  | -4.7608e-3 |
| 2a | R\_d - R, m = 8, N = 128 | −0.0012011637 |  |  |  | -1.2012e-3 |
| 2a | R\_d - R, m = 8, N = 256 | −0.00030097049 |  |  |  | -3.0097e-4 |
| 2a | R\_d - R, m = 8, N = 512 | −7.5284992×10⁻⁵ |  |  |  | -7.5285e-5 |
| 2a | R\_d - R, m = 8, N = 1024 | −1.8823894×10⁻⁵ |  |  |  | -1.8824e-5 |
| 2a | ratio m = 16, N 512 -> 1024 | 15.969189 | 16 | fourth order (stationary R) | 1.9×10⁻³ | 15.97 |
| 2a | ratio m = 8, N 512 -> 1024 | 3.9994376 | 4 | second order | 1.4×10⁻⁴ | 4.00 |
| 2a | R\_d - R, m = 16, N = 256 (formula) | −4.0865138×10⁻⁵ | −4.1287355×10⁻⁵ | -k^8 dx^4/144 | 1.0×10⁻² | -4.0865e-5 |
| 2a | R\_d - R, m = 8, N = 256 (formula) | −0.00030097049 | −0.00030119642 | dR/dk^2 (-k^4 dx^2/12) | 7.5×10⁻⁴ | -3.0097e-4 |
| 2b | measured - R\_d, dt = 0.01 | −0.00031187824 | −0.00031239785 | -dt R\_d^2/2 (leading order) | 1.7×10⁻³ | -3.1188e-4 |
| 2b | measured - R\_d, dt = 0.005 | −0.0001560689 | −0.00015619892 | -dt R\_d^2/2 (leading order) | 8.3×10⁻⁴ | -1.5607e-4 |
| 2b | measured - R\_d, dt = 0.0025 | −7.8066941×10⁻⁵ | −7.8099461×10⁻⁵ | -dt R\_d^2/2 (leading order) | 4.2×10⁻⁴ | -7.8067e-5 |
| 2b | measured - R\_d, dt = 0.00125 | −3.9041599×10⁻⁵ | −3.9049731×10⁻⁵ | -dt R\_d^2/2 (leading order) | 2.1×10⁻⁴ | -3.9042e-5 |
| 3a | dt\_c(f'' = -1), N = 128 | 0.27509984 |  |  |  | 0.27510 |
| 3a | dt\_c(f'' = 2), N = 128 | 0.11766837 |  |  |  | 0.11767 |
| 3a | dt\_c(2)/(dx^4/8), N = 128 | 0.61848646 | 1 | dx -> 0 limit | 3.8×10⁻¹ | 0.619 |
| 3a | dt\_c(f'' = -1), N = 256 | 0.012884212 |  |  |  | 0.012884 |
| 3a | dt\_c(f'' = 2), N = 256 | 0.010302052 |  |  |  | 0.010302 |
| 3a | dt\_c(2)/(dx^4/8), N = 256 | 0.86639154 | 1 | dx -> 0 limit | 1.3×10⁻¹ | 0.866 |
| 3a | dt\_c(f'' = -1), N = 512 | 0.00075777978 |  |  |  | 7.5778e-4 |
| 3a | dt\_c(f'' = 2), N = 512 | 0.00071558436 |  |  |  | 7.1558e-4 |
| 3a | dt\_c(2)/(dx^4/8), N = 512 | 0.96287803 | 1 | dx -> 0 limit | 3.7×10⁻² | 0.963 |
| 3a | dt\_c(f'' = -1), N = 1024 | 4.6673199×10⁻⁵ |  |  |  | 4.6673e-5 |
| 3a | dt\_c(f'' = 2), N = 1024 | 4.6004866×10⁻⁵ |  |  |  | 4.6005e-5 |
| 3a | dt\_c(2)/(dx^4/8), N = 1024 | 0.99045372 | 1 | dx -> 0 limit | 9.5×10⁻³ | 0.991 |
| 3b | g(pi/dx), dt = 0.0128 | −0.98692789 |  |  |  | -0.98693 |
| 3b | g(pi/dx), dt = 0.013 | −1.0179736 |  |  |  | -1.01797 |
| 3b | blow-up step, dt = 0.0130 | 1116 |  |  |  | 1116 |
| 3b | blow-up step, dt = 0.0128 continued | 6485 |  |  |  |  |
| 3c | g(pi/dx), f'' = 2, dt = 0.01 | −0.94136076 |  |  |  | -0.94136 |
| 3c | g(pi/dx), f'' = 2, dt = 0.011 | −1.1354968 |  |  |  | -1.13550 |
| 3c | blow-up step, dt = 0.011 | 727 |  |  |  | 727 |
| 3c | limit of the t = 400 state | 0.010774052 |  |  |  |  |
| 3c | blow-up step, dt = 0.0108 | 5720 |  |  |  |  |
| 4a | F(0) | 35.543382 |  |  |  | 35.5434 |
| 4a | F(400) | 22.300831 |  |  |  | 22.3008 |
| 4a | largest F(t+1) - F(t) | −5.950736×10⁻⁶ |  |  |  | -5.95e-6 |
| 4a | max \|mass drift\| | 9.0266414×10⁻¹⁴ | 0 | exact conservation | 9.0×10⁻¹⁴\* | 6.6e-14 |
| 4a | positive regions at t = 80 | 13 |  |  |  | 13 |
| 4a | positive regions at t = 400 | 12 |  |  |  | 12 |
| 4a | max c at t = 400 | 0.98114602 |  |  |  | 0.981 |
| 4a | min c at t = 400 | −0.98368247 |  |  |  | -0.984 |
| 4b | max\|c - tanh\|, t = 100, N = 80 | 0.007352772 |  |  |  | 7.353e-3 |
| 4b | F - 2 sigma, t = 100, N = 80 | −0.0079915552 |  |  |  | -7.992e-3 |
| 4b | std of mu, t = 100, N = 80 | 2.6946233×10⁻⁶ | 0 | equilibrium: mu uniform | 2.7×10⁻⁶\* | 2.7e-6 |
| 4b | max\|c - tanh\|, t = 100, N = 160 | 0.0017653993 |  |  |  | 1.765e-3 |
| 4b | F - 2 sigma, t = 100, N = 160 | −0.0019723147 |  |  |  | -1.972e-3 |
| 4b | std of mu, t = 100, N = 160 | 6.623031×10⁻⁷ | 0 | equilibrium: mu uniform | 6.6×10⁻⁷\* | 6.6e-7 |
| 4b | max\|c - tanh\|, t = 100, N = 320 | 0.00044185933 |  |  |  | 4.419e-4 |
| 4b | F - 2 sigma, t = 100, N = 320 | −0.00049155017 |  |  |  | -4.916e-4 |
| 4b | std of mu, t = 100, N = 320 | 1.64132×10⁻⁷ | 0 | equilibrium: mu uniform | 1.6×10⁻⁷\* | 1.6e-7 |
| 4b | F - 2 sigma ratio, N 160 -> 320 | 4.0124382 | 4 | second order | 3.1×10⁻³ | 4.01 |
| 4b | max\|c - tanh\| ratio, N 160 -> 320 | 3.9953875 | 4 | second order | 1.2×10⁻³ | 3.99 |
| 4c | u form - predicted, theta = 0.8 | −4.1633363×10⁻¹⁷ | 0 | exact difference equation | 4.2×10⁻¹⁷\* | 3.6e-14 |
| 4c | c form - predicted, theta = 0.8 | 4.6620248×10⁻⁶ |  |  |  | 4.7e-6 |
| 4c | measured rate (u), theta = 0.8 | 0.039997834 | 0.04 | R\_max = (1 - theta)^2 | 5.4×10⁻⁵ | 0.0399978 |
| 4c | u form - predicted, theta = 0.9 | −1.3877788×10⁻¹⁷ | 0 | exact difference equation | 1.4×10⁻¹⁷\* | -1.2e-14 |
| 4c | c form - predicted, theta = 0.9 | 1.1457979×10⁻⁶ |  |  |  | 1.1e-6 |
| 4c | measured rate (u), theta = 0.9 | 0.0099994534 | 0.01 | R\_max = (1 - theta)^2 | 5.5×10⁻⁵ | 0.0099995 |
| 4c | u form - predicted, theta = 0.95 | −3.0357661×10⁻¹⁸ | 0 | exact difference equation | 3.0×10⁻¹⁸\* | 8.4e-16 |
| 4c | c form - predicted, theta = 0.95 | 2.8240742×10⁻⁷ |  |  |  | 2.6e-7 |
| 4c | measured rate (u), theta = 0.95 | 0.0024998629 | 0.0025 | R\_max = (1 - theta)^2 | 5.5×10⁻⁵ | 0.0024999 |
| 4c | theta 0.9, a0 = 1e-10: c form rel. | 0.00011458605 |  |  |  | 1.13e-4 |
| 4c | theta 0.9, a0 = 1e-10: u form rel. | −1.3878546×10⁻¹⁵ |  |  |  | -1.2e-12 |
| 4c | theta 0.9, a0 = 1e-08: c form rel. | −9.4939582×10⁻⁸ |  |  |  | -9.6e-8 |
| 4c | theta 0.9, a0 = 1e-08: u form rel. | −1.2161076×10⁻¹³ |  |  |  | -1.4e-12 |
| 4c | theta 0.9, a0 = 1e-06: c form rel. | −1.1690283×10⁻⁹ |  |  |  | -1.31e-9 |
| 4c | theta 0.9, a0 = 1e-06: u form rel. | −1.2029166×10⁻⁹ |  |  |  | -1.20e-9 |
| 4d | plateau - x\_b, theta = 0.8, N = 120 | 1.4370958×10⁻⁷ |  |  |  | 1.44e-7 |
| 4d | excess - 2 sigma, theta = 0.8, N = 120 | −0.00031246092 |  |  |  | -3.12e-4 |
| 4d | std of mu, theta = 0.8, N = 120 | 1.0602216×10⁻¹¹ | 0 | equilibrium: mu uniform | 1.1×10⁻¹¹\* | 1e-11 |
| 4d | plateau - x\_b, theta = 0.8, N = 240 | 1.2516113×10⁻⁷ |  |  |  | 1.25e-7 |
| 4d | excess - 2 sigma, theta = 0.8, N = 240 | −7.7720111×10⁻⁵ |  |  |  | -7.77e-5 |
| 4d | std of mu, theta = 0.8, N = 240 | 1.1032419×10⁻¹¹ | 0 | equilibrium: mu uniform | 1.1×10⁻¹¹\* | 1e-11 |
| 4d | plateau - x\_b, theta = 0.9, N = 120 | 1.1828206×10⁻⁶ |  |  |  | 1.18e-6 |
| 4d | excess - 2 sigma, theta = 0.9, N = 120 | −9.6089421×10⁻⁵ |  |  |  | -9.61e-5 |
| 4d | std of mu, theta = 0.9, N = 120 | 5.8718808×10⁻¹⁰ | 0 | equilibrium: mu uniform | 5.9×10⁻¹⁰\* | 6e-10 |
| 4d | plateau - x\_b, theta = 0.9, N = 240 | 1.0883256×10⁻⁶ |  |  |  | 1.09e-6 |
| 4d | excess - 2 sigma, theta = 0.9, N = 240 | −2.3915297×10⁻⁵ |  |  |  | -2.39e-5 |
| 4d | std of mu, theta = 0.9, N = 240 | 5.8946824×10⁻¹⁰ | 0 | equilibrium: mu uniform | 5.9×10⁻¹⁰\* | 6e-10 |
| 4d | excess - 2 sigma ratio, theta = 0.8 | 4.0203355 | 4 | second order | 5.1×10⁻³ |  |
| 4d | excess - 2 sigma ratio, theta = 0.9 | 4.0179062 | 4 | second order | 4.5×10⁻³ |  |

</details>

## Differences from the course's reference solution

Every number of the course's reference solution that this run computes agrees with it to the digits it gives, except for the points below; the notebook's last section has the details:

- **The u-form growth rates of Task 4(c) agree with the prediction to a relative 10⁻¹⁵**, not 10⁻¹². With ΔtR_d ≈ 10⁻⁴, `np.log(1 + x)` loses the digits of x that do not fit next to 1; the prediction here uses `np.log1p(x)`, and the notebook shows that the naive form is off by exactly the reference solution's amounts.
- **Three ratios differ in the last digit.** Δt_c(2)/(Δx⁴/8) is 0.6185 at N = 128 and 0.9905 at N = 1024 (4.6005×10⁻⁵/4.6448×10⁻⁵ = 0.99046), not 0.619 and 0.991; the ratio of max|c − tanh| for N = 160 → 320 is 3.995, not 3.99.
- **Round-off quantities differ in their last digits** (the mass drift, the c-form errors), as they depend on the order of the floating-point operations.

## Figures

![Dispersion](work/figures/fig1_dispersion.png)

*Tasks 1(a) and 2. Left: the continuous growth rate R(k), the discrete R_d(k) for N = 256 and the measured rates, with k_max. Right: the space error of the growth rate at k_max (slope 4) and at half of it (slope 2) against Δx, and the time error against Δt (slope 1).*

![Stability](work/figures/fig2_stability.png)

*Task 3. The amplitude of the highest mode k = π/Δx on either side of the stability limit, from noise (left, limit 0.012884) and from the separated state of t = 400 (right, limit 0.010774). The dip on the right is where the growing part of the mode cancels its value in the separated state.*

![Evolution](work/figures/fig3_evolution.png)

*Tasks 1(c) and 4(a), seed 12. Left: c(x) from noise to separated domains. Right: the total free energy and the wavenumber of the structure-factor peak: at the strongest mode of the noise until t = 14, at k_max from t = 15 to t = 52, then at smaller k.*

![Regular solution](work/figures/fig4_regular.png)

*Task 4(c)(d). Left: R_max = (1 − θ)² and k_max = √(1 − θ) with the measured rates. Right: the equilibrium profiles at θ = 0.8 and 0.9 with the binodal compositions dotted.*

## Files

| File | Contents |
|---|---|
| `work/free_energy.py` | the double well and the regular solution (c and u forms), the tanh interface, the binodal by brentq on ln x, σ by quadrature |
| `work/linear_stability.py` | R(k), K², R_d, the growth factor and the predicted rate, Δt_c for a uniform state and for any state, k_max, R_max, k_c, the leading space and time errors |
| `work/ch_explicit.py` | the explicit scheme with np.roll, the energy F, mode amplitudes, single-mode rates, the noise run, the peaks of many seeds, stability runs, relaxation and the long Task 4 runs |
| `work/results/relax_cases.json` | the seven relaxation runs of Task 4(b)(d) |
| `work/test_*.py` | 32 tests |
| `work/lab12.ipynb`, `work/lab12.html` | the executed notebook |
| `work/figures/` | the four figures above |

The notebook imports week 9's `case_store.py` (the run store) and week 10's `regular_solution.py` (the common tangent used as a check).

## Run

```bash
conda activate cms
cd week12/work
pytest -q
jupyter lab lab12.ipynb   # Run All, about a minute with results/relax_cases.json in place
```
