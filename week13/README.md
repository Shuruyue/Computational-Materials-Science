# Week 13: Phase field II — the semi-implicit Fourier method, the structure factor and coarsening

The two-dimensional Cahn–Hilliard equation in Fourier space: the stiff κk⁴ term is taken at the new time, f′(c) at the old one, two transforms per step. The step is no longer limited by Δx, only by 8κ/(Mf″²) = 2, against 0.025 for the explicit scheme on the same grid. First the program is checked against its own scheme (each mode grows by exactly g per step, the amount of the component never changes, the equilibrium equals a Newton solution), then the scheme against the equation (exponential accuracy in space, first order in time). Four noise runs on 512 × 512 points to t = 10⁴ then give the syllabus criterion L ∝ t^(1/3), measured with three definitions of the length and tested against the time step, the box, the window of the fit and the composition.

The executed notebook [`work/lab13.ipynb`](work/lab13.ipynb) shows every number and figure; [`work/lab13.html`](work/lab13.html) is the same notebook as a web page. The 32 long runs are kept in [`work/results/`](work/results/) and computed again only when their parameters or the code change.

## Tasks

| Task | What is done | Checked against |
|---|---|---|
| 0 | Hand values: the wave numbers of the grid, differences against k², the explicit limit in 2D, the growth factor g, an implicit–explicit scalar step, Gibbs–Thomson, times from t^(1/3) and t^(1/2) | one step of the program; the largest value over a grid; relaxed circular domains |
| 1 | Single modes, conservation, the flat interface on 11 grids (Fourier and differences), its fixed points for four Δt, stripes | gⁿ; Newton's method on the same grid; a grid three times finer; 2σL and the period |
| 2 | Growth rate at k_max for five Δt; a forming pattern for nine Δt; 3000 steps on either side of Δt = 2; the stabilised scheme | ln g/Δt − R; first order with a finite reference step and with an extrapolated one |
| 3 | Spinodal decomposition on 512 × 512 (seeds 1–4) to t = 10⁴ | linear theory of the noise; conservation; F falling at every record |
| 4 | Exponents of three lengths, local exponents, the Porod tail, dynamic scaling; three Δt, 16 runs in a smaller box, four runs with droplets (c₀ = 0.4) | ⅓; S = 16/(L_F k³)·(x/sinh x)² without free parameters; the run with the smallest Δt; the larger box |

## Key results

- **Program verification.** Nine single modes equal gⁿ to a relative 3.2×10⁻¹⁴ or better, and (6, 8) grows exactly as (10, 0). The coefficient ĉ₀₀, which is the amount of the component, does not change in a single bit in any run. The relaxed flat interface equals a Newton solution of the same discrete equation, and its fixed point does not depend on Δt.
- **Exponential accuracy in space.** The error of the flat interface is 1.50×10⁻³ at Δx = 1, 4.59×10⁻⁷ at Δx = 0.5 and 1.6×10⁻¹³ at Δx = 0.25; differences give 3.54×10⁻², 7.35×10⁻³ and 1.77×10⁻³.
- **First order in time, and stable is not accurate.** The error of the growth rate at k_max is −(3/32)Δt, three times that of the explicit step. Beyond Δt = 2 the run does not blow up: it alternates between two states. The change per step jumps from 0.0177 at Δt = 1.98 to 0.1907 at Δt = 2.02 while the change over two steps stays at 0.0161. The energy F is a poor warning: at Δt = 2.02 and 2.1 it still falls at every one of 3000 steps, at 2.3 it rises at 60 of them.
- **The syllabus criterion.** The length from the interface energy, L_F, grows with an exponent of 0.337 ± 0.016 over t = 10³–10⁴ (four seeds, standard deviation) and 0.326 ± 0.002 over 100–1000; the first moment of S(k) up to 2.5 times its peak gives 0.340 ± 0.016 and 0.320 ± 0.002. The late value agrees with ⅓ within its standard error of 0.008; the early one, with a standard error of 0.001, is still below it. The first moment over all k gives 0.262 ± 0.012: wave numbers above 2.5 times the peak, the Porod tail, hold 17% of Σ|k|S at t = 10³ and 32% at 10⁴, so this length grows more slowly than the pattern.
- **What moves the exponent.** Not the late time step (0.322–0.323 for Δt = 0.25, 0.5 and 1.0), and no effect of the box is seen: over t = 3000–2×10⁴, 16 runs on 256 × 256 points give 0.350 ± 0.008 and four on 512 × 512 0.346 ± 0.012 (standard errors), although L_F reaches 0.30 of the smaller box; a change of less than about 0.03 would not be noticed. The length from the first moment, cut at 2.5 times the peak, is 5.5% longer in the smaller box at the end (2.6 standard errors); its exponents agree. Single runs scatter by 0.030 (standard deviation), so one run cannot show an effect of the box; the one that the assignment asks for (seed 1, 0.267) is the lowest of the 16. The 16 runs also put the late exponent about two standard errors above ⅓, which four runs are too few to show. Droplets at c₀ = 0.4 are still below ⅓: 0.297 ± 0.001 over t = 300–10⁴ (four seeds, standard deviation).
- **The Porod tail has no free parameter.** Between three times the peak and k = 1.5 the measured S(k) equals 16/(L_F k³) times the factor (x/sinh x)² of the tanh profile, x = πk/√2, to within 1% on average at t = 10³, 3000 and 10⁴, with a scatter of 4–6% from shell to shell.

## Validation

Each value, next to an independent check where there is one: the exact factor or rate of the scheme, a Newton solution, a closed form, the linear theory of the noise, the same run with a smaller step, the larger box, or a conservation law. The exponents of Task 4(a) are means over four seeds; their scatter is in the notebook.

| Task | Quantity | This run | Check | Check from | Rel. diff |
|---|---|---|---|---|---|
| 0 | g, k = 0.7071, dt = 0.5, f'' = -1 | 1.1111111 | 1.1111111 | (1 - dt k^2 f'')/(1 + dt k^4) | 1.5×10⁻¹³ |
| 0 | explicit dt\_c, f'' = 2, dx = 0.5 | 0.0018382353 | 0.0018382353 | max over a 64 x 64 grid | 0 |
| 0 | relaxed droplet: mu, R = 29.7 | 0.015872933 | 0.015883993 | sigma/(2R) | 7.0×10⁻⁴ |
| 1a | a(20)/a0, mode (3, 4), dt = 0.1 | 36.750423 | 36.750423 | g^n | 3.2×10⁻¹⁴ |
| 1a | a(20)/a0, mode (6, 8), dt = 0.5 | 1.605288 | 1.605288 | g^n | 3.3×10⁻¹⁵ |
| 1a | a(20)/a0, mode (10, 0), dt = 0.5 | 1.605288 | 1.605288 | g^n | 3.3×10⁻¹⁵ |
| 1b | change of the total, 200 steps | −5.6843419×10⁻¹⁴ | 0 | exact conservation | 5.7×10⁻¹⁴\* |
| 1b | change of c\_hat\_00 | 0 | 0 | exact conservation | 0\* |
| 1c | max\|c - tanh\|, spectral, N = 80 | 0.0014969338 | 0.0014969338 | Newton, same grid | 1.3×10⁻¹⁰ |
| 1c | max\|c - tanh\|, spectral, N = 160 | 4.5883608×10⁻⁷ | 4.5883583×10⁻⁷ | Newton, same grid | 5.4×10⁻⁷ |
| 1c | max\|c - tanh\|, difference, N = 160 | 0.0073530545 | 0.0073530545 | Newton, same grid | 2.6×10⁻¹¹ |
| 1c | error against the 3N grid, N = 320 | 1.6123214×10⁻¹³ |  |  |  |
| 1c | fixed points dt 0.1 and 1.9: distance | 3.3928416×10⁻¹³ | 0 | dt cancels | 3.4×10⁻¹³\* |
| 1d | L\_F of the stripes | 64 | 64 | period | 1.7×10⁻⁹ |
| 2a | measured rate - R, dt = 0.1 | −0.0090244842 | −0.0090244842 | ln g/dt - R | 9.2×10⁻¹⁴ |
| 2a | explicit rate - R, dt = 0.1 | −0.0030738741 |  |  |  |
| 2b | ratio, dt = 0.0125 -> 0.00625 | 2.970476 | 3 | (2^j - 1)/(2^(j-1) - 1) | 9.8×10⁻³ |
| 2b | ratio vs extrapolated, to dt = 0.003125 | 1.9927091 | 2 | first order | 3.6×10⁻³ |
| 2c | dt\_c on the 128 x 128 grid, f'' = 2 | 2.0000113 | 2 | 8 kappa/(M f''^2) | 5.7×10⁻⁶ |
| 2c | one-step change, dt = 1.98 | 0.017681076 |  |  |  |
| 2c | one-step change, dt = 2.02 | 0.19067455 |  |  |  |
| 2c | two-step change, dt = 2.02 | 0.016053691 |  |  |  |
| 2c | steps with a rise of F, dt = 2.02 | 0 |  |  |  |
| 2c | steps with a rise of F, dt = 2.3 | 60 |  |  |  |
| 3 | k1 at t = 10, seed 1 | 0.69295071 | 0.6943248 | linear theory | 2.0×10⁻³ |
| 3 | max \|change of the total\|, seed 3 | 2.7067237×10⁻¹² | 0 | exact conservation | 2.7×10⁻¹²\* |
| 4a | L\_F: exponent, 100-1000 | 0.32631562 | 0.33333333 | L^3 ~ t | 2.1×10⁻² |
| 4a | L\_F: exponent, 1000-10000 | 0.33706097 | 0.33333333 | L^3 ~ t | 1.1×10⁻² |
| 4a | L1 trunc.: exponent, 1000-10000 | 0.33968903 | 0.33333333 | L^3 ~ t | 1.9×10⁻² |
| 4a | L1 all k: exponent, 1000-10000 | 0.26246061 |  |  |  |
| 4c | slope / factor, up to k = 1.5, t = 10000 | −3.0196646 | −3 | Porod | 6.6×10⁻³ |
| 4c | S/formula, up to k = 1.5, t = 10000 | 1.0007561 | 1 | 16/(L\_F k^3) (x/sinh x)^2 | 7.6×10⁻⁴ |
| 4d | L\_F(1e4), N = 256, dt = 0.5 | 53.892508 | 53.931235 | dt = 0.25 | 7.2×10⁻⁴ |
| 4d | L\_F(1e4), N = 256, dt = 1.0 | 53.702201 | 53.931235 | dt = 0.25 | 4.2×10⁻³ |
| 4d | N = 256, seed 1: exponent, 3000-2e4 | 0.26718996 |  |  |  |
| 4d | N = 256, 16 seeds: exponent, 3000-2e4 | 0.34982713 | 0.34634541 | 512 box, 4 seeds | 1.0×10⁻² |
| 4d | perturbed by 1e-10: largest change | 1.3834103×10⁻⁸ |  |  |  |
| 4e | droplets, seed 5: exponent, 300-1e4 | 0.29476784 |  |  |  |
| 4e | droplets, 4 seeds: exponent, 300-1e4 | 0.29655352 |  |  |  |

<details>
<summary>Full summary table (210 rows, as printed at the end of the notebook)</summary>

`05` is the value printed in the course's reference solution (not included in this repository). A `*` in `Rel. diff` means the check value is 0 and the absolute value is shown.

| Task | Quantity | This run | Check | Check from | Rel. diff | 05 |
|---|---|---|---|---|---|---|
| 0 | dk, N = 512 | 0.012271846 |  |  |  | 0.012272 |
| 0 | k\_max in units of dk | 57.620244 |  |  |  | 57.6 |
| 0 | K^2 at k\_max, dx = 1 | 0.47951081 |  |  |  | 0.47951 |
| 0 | K^2/k^2 at the Nyquist k | 0.40528473 | 0.40528473 | 4/pi^2 | 0 | 0.405 |
| 0 | K^2/k^2 - 1, dx = 0.5, k = 1 | −0.020660495 |  |  |  | -2.07 % |
| 0 | explicit dt\_c, f'' = 2, dx = 1.0 | 0.025 | 0.025 | max over a 64 x 64 grid | 0 | 0.025 |
| 0 | explicit dt\_c, f'' = -1, dx = 1.0 | 0.035714286 | 0.035714286 | max over a 64 x 64 grid | 0 | 0.035714 |
| 0 | explicit dt\_c, f'' = 2, dx = 0.5 | 0.0018382353 | 0.0018382353 | max over a 64 x 64 grid | 0 | 1.838e-3 |
| 0 | g, k = 0.7071, dt = 0.5, f'' = -1 | 1.1111111 | 1.1111111 | (1 - dt k^2 f'')/(1 + dt k^4) | 1.5×10⁻¹³ | 1.11111 |
| 0 | g, k = 3.1416, dt = 0.5, f'' = -1 | 0.1194016 | 0.1194016 | (1 - dt k^2 f'')/(1 + dt k^4) | 6.2×10⁻¹³ | 0.119402 |
| 0 | g, k = 1.0000, dt = 0.5, f'' = 2 | 3.5169937×10⁻¹¹ | 0 | (1 - dt k^2 f'')/(1 + dt k^4) | 3.5×10⁻¹¹\* | 0 |
| 0 | g, k = 1.0000, dt = 1.0, f'' = 2 | −0.5 | −0.5 | (1 - dt k^2 f'')/(1 + dt k^4) | 1.1×10⁻¹⁰ | -0.5 |
| 0 | g, k = 1.0000, dt = 2.0, f'' = 2 | −1 | −1 | (1 - dt k^2 f'')/(1 + dt k^4) | 7.0×10⁻¹¹ | -1 |
| 0 | g, k = 1.0000, dt = 3.0, f'' = 2 | −1.25 | −1.25 | (1 - dt k^2 f'')/(1 + dt k^4) | 6.3×10⁻¹¹ | -1.25 |
| 0 | semi-implicit dt\_c, f'' = 2 | 2 |  |  |  | 2 |
| 0 | IMEX factor, dt = 0.1 | 0.1 |  |  |  | 0.1 |
| 0 | IMEX factor, dt = 0.01 | 0.505 |  |  |  | 0.505 |
| 0 | Gibbs-Thomson mu, R = 5 | 0.094280904 |  |  |  | 0.0943 |
| 0 | Gibbs-Thomson mu, R = 10 | 0.047140452 |  |  |  | 0.0471 |
| 0 | Gibbs-Thomson mu, R = 20 | 0.023570226 |  |  |  | 0.0236 |
| 0 | relaxed droplet: mu, R = 9.2 | 0.051740519 | 0.05138447 | sigma/(2R) | 6.9×10⁻³ |  |
| 0 | relaxed droplet: mu, R = 19.6 | 0.02415563 | 0.024066229 | sigma/(2R) | 3.7×10⁻³ |  |
| 0 | relaxed droplet: mu, R = 29.7 | 0.015872933 | 0.015883993 | sigma/(2R) | 7.0×10⁻⁴ |  |
| 0 | t at L = 128 from t^(1/3) | 106546.36 |  |  |  | 1.07e5 |
| 0 | t at L = 128 from t^(1/2) | 22474.623 |  |  |  | 2.2e4 |
| 1a | a(20)/a0, mode (3, 4), dt = 0.1 | 36.750423 | 36.750423 | g^n | 3.2×10⁻¹⁴ |  |
| 1a | a(20)/a0, mode (6, 8), dt = 0.1 | 1.8907594 | 1.8907594 | g^n | 8.7×10⁻¹⁵ | 1.8907594301 |
| 1a | a(20)/a0, mode (10, 0), dt = 0.1 | 1.8907594 | 1.8907594 | g^n | 8.7×10⁻¹⁵ | 1.8907594301 |
| 1a | a(20)/a0, mode (3, 4), dt = 0.5 | 30.131298 | 30.131298 | g^n | 3.8×10⁻¹⁵ |  |
| 1a | a(20)/a0, mode (6, 8), dt = 0.5 | 1.605288 | 1.605288 | g^n | 3.3×10⁻¹⁵ | 1.6052880343 |
| 1a | a(20)/a0, mode (10, 0), dt = 0.5 | 1.605288 | 1.605288 | g^n | 3.3×10⁻¹⁵ | 1.6052880343 |
| 1a | a(20)/a0, mode (3, 4), dt = 1.0 | 24.262017 | 24.262017 | g^n | 3.5×10⁻¹⁵ |  |
| 1a | a(20)/a0, mode (6, 8), dt = 1.0 | 1.430811 | 1.430811 | g^n | 1.1×10⁻¹⁵ | 1.4308110388 |
| 1a | a(20)/a0, mode (10, 0), dt = 1.0 | 1.430811 | 1.430811 | g^n | 6.2×10⁻¹⁶ | 1.4308110388 |
| 1b | change of the total, 200 steps | −5.6843419×10⁻¹⁴ | 0 | exact conservation | 5.7×10⁻¹⁴\* | 5.7e-14 |
| 1b | change of c\_hat\_00 | 0 | 0 | exact conservation | 0\* | 0 |
| 1c | max\|c - tanh\|, spectral, N = 32 | 0.05288061 | 0.05288061 | Newton, same grid | 3.2×10⁻¹³ | 5.29e-2 |
| 1c | max\|c - tanh\|, difference, N = 32 | 0.13308527 | 0.13308527 | Newton, same grid | 8.1×10⁻¹⁴ | 1.33e-1 |
| 1c | F - 2 sigma, spectral, N = 32 | −0.24359854 |  |  |  | -2.44e-1 |
| 1c | max\|c - tanh\|, spectral, N = 40 | 0.046440165 | 0.046440165 | Newton, same grid | 7.1×10⁻¹³ |  |
| 1c | max\|c - tanh\|, difference, N = 40 | 0.14753133 | 0.14753133 | Newton, same grid | 1.4×10⁻¹³ |  |
| 1c | F - 2 sigma, spectral, N = 40 | −0.10440841 |  |  |  |  |
| 1c | max\|c - tanh\|, spectral, N = 48 | 0.029534363 | 0.029534363 | Newton, same grid | 1.9×10⁻¹² |  |
| 1c | max\|c - tanh\|, difference, N = 48 | 0.13234307 | 0.13234307 | Newton, same grid | 2.6×10⁻¹³ |  |
| 1c | F - 2 sigma, spectral, N = 48 | −0.039935272 |  |  |  |  |
| 1c | max\|c - tanh\|, spectral, N = 64 | 0.0074380555 | 0.0074380555 | Newton, same grid | 2.0×10⁻¹¹ | 7.44e-3 |
| 1c | max\|c - tanh\|, difference, N = 64 | 0.072892669 | 0.072892669 | Newton, same grid | 1.4×10⁻¹² | 7.29e-2 |
| 1c | F - 2 sigma, spectral, N = 64 | −0.0048614779 |  |  |  | -4.86e-3 |
| 1c | max\|c - tanh\|, spectral, N = 80 | 0.0014969338 | 0.0014969338 | Newton, same grid | 1.3×10⁻¹⁰ | 1.50e-3 |
| 1c | max\|c - tanh\|, difference, N = 80 | 0.035416897 | 0.035416897 | Newton, same grid | 5.4×10⁻¹² | 3.54e-2 |
| 1c | F - 2 sigma, spectral, N = 80 | −0.00052728059 |  |  |  | -5.27e-4 |
| 1c | max\|c - tanh\|, spectral, N = 96 | 0.0002854504 | 0.0002854504 | Newton, same grid | 7.6×10⁻¹⁰ | 2.86e-4 |
| 1c | max\|c - tanh\|, difference, N = 96 | 0.019096724 | 0.019096724 | Newton, same grid | 1.2×10⁻¹¹ | 1.91e-2 |
| 1c | F - 2 sigma, spectral, N = 96 | −5.303121×10⁻⁵ |  |  |  | -5.30e-5 |
| 1c | max\|c - tanh\|, spectral, N = 128 | 1.0746246×10⁻⁵ | 1.0746245×10⁻⁵ | Newton, same grid | 2.2×10⁻⁸ | 1.08e-5 |
| 1c | max\|c - tanh\|, difference, N = 128 | 0.011272505 | 0.011272505 | Newton, same grid | 1.4×10⁻¹¹ | 1.13e-2 |
| 1c | F - 2 sigma, spectral, N = 128 | −4.5052356×10⁻⁷ |  |  |  | -4.51e-7 |
| 1c | max\|c - tanh\|, spectral, N = 160 | 4.5883608×10⁻⁷ | 4.5883583×10⁻⁷ | Newton, same grid | 5.4×10⁻⁷ | 4.59e-7 |
| 1c | max\|c - tanh\|, difference, N = 160 | 0.0073530545 | 0.0073530545 | Newton, same grid | 2.6×10⁻¹¹ | 7.35e-3 |
| 1c | F - 2 sigma, spectral, N = 160 | −3.240449×10⁻⁹ |  |  |  | -3.24e-9 |
| 1c | max\|c - tanh\|, spectral, N = 192 | 2.1622941×10⁻⁸ | 2.1622687×10⁻⁸ | Newton, same grid | 1.2×10⁻⁵ | 2.16e-8 |
| 1c | max\|c - tanh\|, difference, N = 192 | 0.0048354453 | 0.0048354453 | Newton, same grid | 4.2×10⁻¹¹ | 4.84e-3 |
| 1c | F - 2 sigma, spectral, N = 192 | −2.0825786×10⁻¹¹ |  |  |  | -2.1e-11 |
| 1c | max\|c - tanh\|, spectral, N = 256 | 5.6287516×10⁻¹¹ | 5.6027738×10⁻¹¹ | Newton, same grid | 4.6×10⁻³ | 5.63e-11 |
| 1c | max\|c - tanh\|, difference, N = 256 | 0.0027985513 | 0.0027985513 | Newton, same grid | 6.8×10⁻¹¹ | 2.80e-3 |
| 1c | max\|c - tanh\|, spectral, N = 320 | 8.3910656×10⁻¹³ | 8.7196916×10⁻¹³ | Newton, same grid | 3.8×10⁻² | 8.39e-13 |
| 1c | max\|c - tanh\|, difference, N = 320 | 0.0017652991 | 0.0017652991 | Newton, same grid | 9.9×10⁻¹¹ | 1.77e-3 |
| 1c | difference: error ratio, N 160 -> 320 | 4.1653308 | 4 | second order | 4.1×10⁻² |  |
| 1c | error against the 3N grid, N = 160 | 4.5883583×10⁻⁷ | 4.5883583×10⁻⁷ | tanh start | 0 | 4.59e-7 |
| 1c | error against the 3N grid, N = 320 | 1.6123214×10⁻¹³ |  |  |  |  |
| 1c | max\|c - tanh\|, N = 128, dt = 0.1 | 1.0746246×10⁻⁵ | 1.0746246×10⁻⁵ | dt = 1.9 | 2.1×10⁻⁹ | 1.0746e-5 |
| 1c | fixed points dt 0.1 and 1.9: distance | 3.3928416×10⁻¹³ | 0 | dt cancels | 3.4×10⁻¹³\* | 9e-12 |
| 1c | 200000 steps of 0.1: without the shift | 1.6008835×10⁻¹³ | 0 | dt cancels | 1.6×10⁻¹³\* |  |
| 1d | F of the stripes | 120.67956 | 120.67956 | 2 sigma L\_x | 1.7×10⁻⁹ | 120.679557 |
| 1d | L\_F of the stripes | 64 | 64 | period | 1.7×10⁻⁹ | 64.000000 |
| 2a | measured rate - R, dt = 0.4 | −0.032471558 | −0.032471558 | ln g/dt - R | 4.3×10⁻¹⁵ | -3.247e-2 |
| 2a | explicit rate - R, dt = 0.4 | −0.01172455 |  |  |  | -1.172e-2 |
| 2a | measured rate - R, dt = 0.2 | −0.017399922 | −0.017399922 | ln g/dt - R | 2.6×10⁻¹⁴ | -1.740e-2 |
| 2a | explicit rate - R, dt = 0.2 | −0.0060491792 |  |  |  | -6.049e-3 |
| 2a | measured rate - R, dt = 0.1 | −0.0090244842 | −0.0090244842 | ln g/dt - R | 9.2×10⁻¹⁴ | -9.024e-3 |
| 2a | explicit rate - R, dt = 0.1 | −0.0030738741 |  |  |  | -3.074e-3 |
| 2a | measured rate - R, dt = 0.05 | −0.0045981482 | −0.0045981482 | ln g/dt - R | 2.4×10⁻¹³ | -4.598e-3 |
| 2a | explicit rate - R, dt = 0.05 | −0.0015496 |  |  |  | -1.550e-3 |
| 2a | measured rate - R, dt = 0.025 | −0.0023211901 | −0.0023211901 | ln g/dt - R | 2.1×10⁻¹² | -2.321e-3 |
| 2a | explicit rate - R, dt = 0.025 | −0.00077800997 |  |  |  | -7.780e-4 |
| 2b | max\|c - c\_ref\|, dt = 0.4 | 0.50345269 |  |  |  | 0.5035 |
| 2b | max\|c - c\_ref\|, dt = 0.2 | 0.29360247 |  |  |  | 0.2936 |
| 2b | ratio, dt = 0.4 -> 0.2 | 1.7147427 | 2.015873 | (2^j - 1)/(2^(j-1) - 1) | 1.5×10⁻¹ | 1.715 |
| 2b | max\|c - c\_ref\|, dt = 0.1 | 0.1532121 |  |  |  | 0.1532 |
| 2b | ratio, dt = 0.2 -> 0.1 | 1.9163138 | 2.0322581 | (2^j - 1)/(2^(j-1) - 1) | 5.7×10⁻² | 1.916 |
| 2b | max\|c - c\_ref\|, dt = 0.05 | 0.08016554 |  |  |  | 0.08017 |
| 2b | ratio, dt = 0.1 -> 0.05 | 1.9111965 | 2.0666667 | (2^j - 1)/(2^(j-1) - 1) | 7.5×10⁻² | 1.911 |
| 2b | max\|c - c\_ref\|, dt = 0.025 | 0.03900239 |  |  |  | 0.03900 |
| 2b | ratio, dt = 0.05 -> 0.025 | 2.0554007 | 2.1428571 | (2^j - 1)/(2^(j-1) - 1) | 4.1×10⁻² | 2.055 |
| 2b | max\|c - c\_ref\|, dt = 0.0125 | 0.017056187 |  |  |  | 0.01706 |
| 2b | ratio, dt = 0.025 -> 0.0125 | 2.2867004 | 2.3333333 | (2^j - 1)/(2^(j-1) - 1) | 2.0×10⁻² | 2.287 |
| 2b | max\|c - c\_ref\|, dt = 0.00625 | 0.0057419038 |  |  |  | 0.005742 |
| 2b | ratio, dt = 0.0125 -> 0.00625 | 2.970476 | 3 | (2^j - 1)/(2^(j-1) - 1) | 9.8×10⁻³ | 2.970 |
| 2b | ratio vs extrapolated, to dt = 0.003125 | 1.9927091 | 2 | first order | 3.6×10⁻³ |  |
| 2c | dt\_c on the 128 x 128 grid, f'' = 2 | 2.0000113 | 2 | 8 kappa/(M f''^2) | 5.7×10⁻⁶ | 2.000011 |
| 2c | one-step change, dt = 1.0 | 0.0064421985 |  |  |  | 0.0064 |
| 2c | two-step change, dt = 1.0 | 0.012869679 |  |  |  | 0.0129 |
| 2c | one-step change, dt = 1.5 | 0.0087243659 |  |  |  | 0.0087 |
| 2c | two-step change, dt = 1.5 | 0.017463574 |  |  |  | 0.0175 |
| 2c | one-step change, dt = 1.8 | 0.0070207952 |  |  |  | 0.0070 |
| 2c | two-step change, dt = 1.8 | 0.014056981 |  |  |  | 0.0141 |
| 2c | one-step change, dt = 1.9 | 0.0077318772 |  |  |  | 0.0077 |
| 2c | two-step change, dt = 1.9 | 0.015454474 |  |  |  | 0.0155 |
| 2c | one-step change, dt = 1.98 | 0.017681076 |  |  |  | 0.0177 |
| 2c | two-step change, dt = 1.98 | 0.015922647 |  |  |  | 0.0159 |
| 2c | one-step change, dt = 2.02 | 0.19067455 |  |  |  | 0.1907 |
| 2c | two-step change, dt = 2.02 | 0.016053691 |  |  |  | 0.0161 |
| 2c | steps with a rise of F, dt = 2.02 | 0 |  |  |  |  |
| 2c | one-step change, dt = 2.1 | 0.27501928 |  |  |  | 0.2750 |
| 2c | two-step change, dt = 2.1 | 0.016848193 |  |  |  | 0.0168 |
| 2c | steps with a rise of F, dt = 2.1 | 0 |  |  |  |  |
| 2c | one-step change, dt = 2.3 | 0.4546683 |  |  |  | 0.4547 |
| 2c | two-step change, dt = 2.3 | 0.017935254 |  |  |  | 0.0179 |
| 2c | steps with a rise of F, dt = 2.3 | 60 |  |  |  |  |
| 2c | one-step change, dt = 2.5 | 0.52896211 |  |  |  | 0.5290 |
| 2c | two-step change, dt = 2.5 | 0.01937778 |  |  |  | 0.0194 |
| 2c | steps with a rise of F, dt = 2.5 | 800 |  |  |  |  |
| 2c | one-step change, dt = 3.0 | 0.69717641 |  |  |  | 0.6972 |
| 2c | two-step change, dt = 3.0 | 0.017839784 |  |  |  | 0.0178 |
| 2c | steps with a rise of F, dt = 3.0 | 1091 |  |  |  |  |
| 2c | one-step change, dt = 4.0 | 0.85655629 |  |  |  | 0.8566 |
| 2c | two-step change, dt = 4.0 | 0.014796343 |  |  |  | 0.0148 |
| 2c | steps with a rise of F, dt = 4.0 | 1393 |  |  |  |  |
| 2d | A = 1, dt = 5: max\|c\| | 1.0279065 |  |  |  | 1.0279 |
| 2d | A = 1, dt = 5: min g, f'' = 2 | −0.366747 |  |  |  | -0.3667 |
| 2d | A = 1, dt = 20: max\|c\| | 1.0089056 |  |  |  | 1.0089 |
| 2d | A = 1, dt = 20: min g, f'' = 2 | −0.57460716 |  |  |  | -0.5746 |
| 3 | k1 at t = 10, seed 1 | 0.69295071 | 0.6943248 | linear theory | 2.0×10⁻³ | 0.6930 |
| 3 | k1 at t = 20, seed 1 | 0.69443258 | 0.69863255 | linear theory | 6.0×10⁻³ | 0.6944 |
| 3 | max\|c\| at t = 100, seed 1 | 1.0383868 |  |  |  | 1.0384 |
| 3 | max\|c\| at t = 1e4, seed 1 | 1.0335158 |  |  |  | 1.0335 |
| 3 | max \|change of the total\|, seed 1 | 1.3506973×10⁻¹² | 0 | exact conservation | 1.4×10⁻¹²\* | 1.6e-12 |
| 3 | F(1e4), seed 1 | 8563.0502 |  |  |  | 8563 |
| 3 | k1 at t = 10, seed 2 | 0.69420817 | 0.6943248 | linear theory | 1.7×10⁻⁴ | 0.6942 |
| 3 | k1 at t = 20, seed 2 | 0.69566821 | 0.69863255 | linear theory | 4.2×10⁻³ | 0.6957 |
| 3 | max\|c\| at t = 100, seed 2 | 1.0365409 |  |  |  | 1.0365 |
| 3 | max\|c\| at t = 1e4, seed 2 | 1.0386649 |  |  |  | 1.0387 |
| 3 | max \|change of the total\|, seed 2 | 1.3843371×10⁻¹² | 0 | exact conservation | 1.4×10⁻¹²\* | 1.2e-12 |
| 3 | F(1e4), seed 2 | 8399.3986 |  |  |  | 8399 |
| 3 | k1 at t = 10, seed 3 | 0.69253703 | 0.6943248 | linear theory | 2.6×10⁻³ | 0.6925 |
| 3 | k1 at t = 20, seed 3 | 0.69494927 | 0.69863255 | linear theory | 5.3×10⁻³ | 0.6949 |
| 3 | max\|c\| at t = 100, seed 3 | 1.0388158 |  |  |  | 1.0388 |
| 3 | max\|c\| at t = 1e4, seed 3 | 1.0291071 |  |  |  | 1.0291 |
| 3 | max \|change of the total\|, seed 3 | 2.7067237×10⁻¹² | 0 | exact conservation | 2.7×10⁻¹²\* | 1.8e-12 |
| 3 | F(1e4), seed 3 | 8150.1117 |  |  |  | 8150 |
| 3 | k1 at t = 10, seed 4 | 0.69411163 | 0.6943248 | linear theory | 3.1×10⁻⁴ | 0.6941 |
| 3 | k1 at t = 20, seed 4 | 0.69555705 | 0.69863255 | linear theory | 4.4×10⁻³ | 0.6956 |
| 3 | max\|c\| at t = 100, seed 4 | 1.0375599 |  |  |  | 1.0376 |
| 3 | max\|c\| at t = 1e4, seed 4 | 1.0202037 |  |  |  | 1.0202 |
| 3 | max \|change of the total\|, seed 4 | 1.324274×10⁻¹² | 0 | exact conservation | 1.3×10⁻¹²\* | 1.5e-12 |
| 3 | F(1e4), seed 4 | 8760.232 |  |  |  | 8760 |
| 4a | L\_F: exponent, 100-1000 | 0.32631562 | 0.33333333 | L^3 ~ t | 2.1×10⁻² | 0.326 +- 0.002 |
| 4a | L\_F: exponent, 300-3000 | 0.32641633 | 0.33333333 | L^3 ~ t | 2.1×10⁻² | 0.326 +- 0.009 |
| 4a | L\_F: exponent, 1000-10000 | 0.33706097 | 0.33333333 | L^3 ~ t | 1.1×10⁻² | 0.337 +- 0.016 |
| 4a | L\_F: L(1e4) | 58.412693 |  |  |  | 58.4 +- 1.8 |
| 4a | L1 trunc.: exponent, 100-1000 | 0.31959131 | 0.33333333 | L^3 ~ t | 4.1×10⁻² | 0.320 +- 0.002 |
| 4a | L1 trunc.: exponent, 300-3000 | 0.32648975 | 0.33333333 | L^3 ~ t | 2.1×10⁻² | 0.326 +- 0.009 |
| 4a | L1 trunc.: exponent, 1000-10000 | 0.33968903 | 0.33333333 | L^3 ~ t | 1.9×10⁻² | 0.340 +- 0.016 |
| 4a | L1 trunc.: L(1e4) | 59.063902 |  |  |  | 59.1 +- 2.1 |
| 4a | L1 all k: exponent, 100-1000 | 0.27362472 |  |  |  | 0.274 +- 0.002 |
| 4a | L1 all k: exponent, 300-3000 | 0.26060581 |  |  |  | 0.261 +- 0.007 |
| 4a | L1 all k: exponent, 1000-10000 | 0.26246061 |  |  |  | 0.262 +- 0.012 |
| 4a | L1 all k: L(1e4) | 44.35534 |  |  |  | 44.4 +- 1.0 |
| 4a | L\_F^3 against t: slope | 19.835135 |  |  |  | -1301 + 19.8 t |
| 4a | L1 trunc.^3 against t: slope | 20.973474 |  |  |  | 602 + 21.0 t |
| 4b | L\_F: lowest local exponent | 0.32015292 |  |  |  | 0.320-0.342 |
| 4b | L\_F: highest local exponent | 0.34160026 |  |  |  | 0.320-0.342 |
| 4b | L1 trunc.: lowest local exponent | 0.31054542 |  |  |  | 0.311-0.359 |
| 4b | L1 trunc.: highest local exponent | 0.35914687 |  |  |  | 0.311-0.359 |
| 4b | L1 all k: lowest local exponent | 0.25601291 |  |  |  | 0.256-0.287 |
| 4b | L1 all k: highest local exponent | 0.28721141 |  |  |  | 0.256-0.287 |
| 4c | slope, 3 k\_peak &lt; k &lt; 0.7, t = 1000 | −3.0712224 | −4.2267245 | Porod x tanh factor | 2.7×10⁻¹ | -3.07 |
| 4c | slope / factor, up to k = 1.5, t = 1000 | −3.0747958 | −3 | Porod | 2.5×10⁻² |  |
| 4c | S/formula, up to k = 1.5, t = 1000 | 1.0080845 | 1 | 16/(L\_F k^3) (x/sinh x)^2 | 8.1×10⁻³ |  |
| 4c | share of the tail in sum \|k\|S, t = 1000 | 0.17007626 |  |  |  | 17 % |
| 4c | slope, 3 k\_peak &lt; k &lt; 0.7, t = 3000 | −3.6689818 | −3.8478503 | Porod x tanh factor | 4.6×10⁻² |  |
| 4c | slope / factor, up to k = 1.5, t = 3000 | −2.9891266 | −3 | Porod | 3.6×10⁻³ |  |
| 4c | S/formula, up to k = 1.5, t = 3000 | 0.99554791 | 1 | 16/(L\_F k^3) (x/sinh x)^2 | 4.5×10⁻³ |  |
| 4c | share of the tail in sum \|k\|S, t = 3000 | 0.27582369 |  |  |  | 28 % |
| 4c | slope, 3 k\_peak &lt; k &lt; 0.7, t = 10000 | −3.788788 | −3.7247208 | Porod x tanh factor | 1.7×10⁻² |  |
| 4c | slope / factor, up to k = 1.5, t = 10000 | −3.0196646 | −3 | Porod | 6.6×10⁻³ |  |
| 4c | S/formula, up to k = 1.5, t = 10000 | 1.0007561 | 1 | 16/(L\_F k^3) (x/sinh x)^2 | 7.6×10⁻⁴ |  |
| 4c | share of the tail in sum \|k\|S, t = 10000 | 0.32368232 |  |  |  | 32 % |
| 4d | L\_F(1e4), N = 256, dt = 0.25 | 53.931235 |  |  |  | 53.93 |
| 4d | exponent 100-1e4, N = 256, dt = 0.25 | 0.32244096 |  |  |  | 0.322 |
| 4d | L\_F(1e4), N = 256, dt = 0.5 | 53.892508 | 53.931235 | dt = 0.25 | 7.2×10⁻⁴ | 53.89 |
| 4d | exponent 100-1e4, N = 256, dt = 0.5 | 0.32270944 |  |  |  | 0.323 |
| 4d | L\_F(1e4), N = 256, dt = 1.0 | 53.702201 | 53.931235 | dt = 0.25 | 4.2×10⁻³ | 53.70 |
| 4d | exponent 100-1e4, N = 256, dt = 1.0 | 0.32255237 |  |  |  | 0.323 |
| 4d | early step 0.025: change of L\_F(1e4) | 0.0097523116 |  |  |  |  |
| 4d | early step 0.025: largest change | 0.021337522 |  |  |  |  |
| 4d | perturbed by 1e-10: change of L\_F(1e4) | 2.7557232×10⁻⁹ |  |  |  |  |
| 4d | perturbed by 1e-10: largest change | 1.3834103×10⁻⁸ |  |  |  |  |
| 4d | N = 256, seed 1: exponent, 3000-2e4 | 0.26718996 |  |  |  | 0.264 |
| 4d | N = 256, seed 1: L\_F(2e4) | 66.265617 |  |  |  | 66.3 |
| 4d | N = 256, 16 seeds: exponent, 3000-2e4 | 0.34982713 | 0.34634541 | 512 box, 4 seeds | 1.0×10⁻² |  |
| 4d | N = 256, 16 seeds: L\_F(2e4) | 76.167582 | 74.459289 | 512 box, 4 seeds | 2.3×10⁻² |  |
| 4e | droplets, seed 5: exponent, 1000-1e4 | 0.28122756 |  |  |  | 0.281 |
| 4e | droplets, seed 5: exponent, 300-1e4 | 0.29476784 |  |  |  | 0.295 |
| 4e | droplets, seed 5: exponent, 100-1000 | 0.23955555 |  |  |  | 0.240 |
| 4e | droplets, seed 5: L\_F(100) | 14.54644 |  |  |  | 14.6 |
| 4e | droplets, seed 5: L\_F(1000) | 25.155297 |  |  |  | 25.2 |
| 4e | droplets, seed 5: L\_F(10000) | 48.46334 |  |  |  | 48.5 |
| 4e | droplets, 4 seeds: exponent, 1000-1e4 | 0.28755871 |  |  |  |  |
| 4e | droplets, 4 seeds: exponent, 300-1e4 | 0.29655352 |  |  |  |  |

</details>

## Differences from the course's reference solution

Where the course's reference solution prints a number that this run computes, the two agree to the digits given, apart from round-off residuals near 10⁻¹⁴, one unit in the last digit of L_F(100) of the droplets (14.6 there, 14.5 here) and the points below; the notebook's last section has the details:

- **Single runs are reproducible.** The reference solution expects single seeds to drift apart because coarsening is chaotic. Here the values that it prints for single seeds in Tasks 3 and 4 come out with the same digits (the exceptions are L_F(100) above, the next point and the last one), and an extra noise of 10⁻¹⁰ in the initial state changes L_F by 1.4×10⁻⁸ at most.
- **The 256 × 256 box.** The reference solution takes the low exponent of its one run for an effect of the box; 16 seeds show none. For that run it prints L_F = 38.8 and 54.2 at t = 3000 and 10⁴ and the exponent 0.264, here 38.4, 53.9 and 0.267. It does not state its record times; read at 80 times spread evenly in ln t, for example, of which the nearest are 3058 and 10227, this run gives the same three numbers.
- **The distance of 9×10⁻¹² between the fixed points for Δt = 0.1 and 1.9** is not incomplete convergence. It is 3.4×10⁻¹³ when μ is uniform to round-off, and it grows with further steps as a rigid shift of the profile, which costs no energy.
- **Small errors of the flat interface.** The 8.4×10⁻¹³ at Δx = 0.25 is not a discretization error, which is 1.6×10⁻¹³. It is the tail of the periodic images, which the tanh start lacks. At N = 96 and 128 the last digit differs (2.85×10⁻⁴ and 1.07×10⁻⁵; reference 2.86 and 1.08), and Newton's method confirms the values here.
- **The Porod slope of −3.07 at t = 10³** is a coincidence of a window with nine shells: the finite interface width alone makes the expected slope there −4.2. With the tanh factor divided out the slopes are −3.08, −2.99 and −3.02 at t = 10³, 3000 and 10⁴.
- **The total amount** moves by 1.3–2.7×10⁻¹² (reference 1.2–1.8×10⁻¹²) when it is added up from c. That is rounding of the inverse transform and of the sum; ĉ₀₀ does not change.

## Figures

![Spectral accuracy](work/figures/fig1_spectral.png)

*Task 1(c). Left: the error of the relaxed flat interface against Δx, by differences (slope 2) and by Fourier (parallel to exp(−π²/(√2Δx)), which the nearest pole of the tanh gives); the open circle is the discretization error at Δx = 0.25, against the equilibrium on a grid three times finer. Right: the growth factor per step after phase separation, f″ = 2; Δt = 2 touches −1 at k = 1.*

![Time step](work/figures/fig2_timestep.png)

*Task 2. Left: the error in the growth rate at k_max (semi-implicit and explicit) and of a forming pattern at t = 60, all first order; the open symbols use the run with Δt = 0.003125 as the reference and fall too fast. Right: the change over one and over two steps after 3000 steps from a separated state.*

![Snapshots](work/figures/fig3_snapshots.png)

*Task 3, seed 1: the composition at t = 50, 300, 1000 and 10⁴ on 512 × 512 points.*

![Coarsening](work/figures/fig4_coarsening.png)

*Task 4(a)(b), means of four seeds. Left: three definitions of the length against time. Right: the local exponent in windows from t/√3 to √3t.*

![Scaling](work/figures/fig5_scaling.png)

*Task 4(c)(e)(f). Left: the structure factor with the Porod law at t = 10⁴, sharp (dotted) and with the tanh factor (dashed). Centre: S/L₁² against kL₁/2π. Right: droplets of the minority phase at c₀ = 0.4 and t = 10⁴.*

## Files

| File | Contents |
|---|---|
| `work/spectral_ch.py` | the grid with k² and the rfft weights, the semi-implicit step (plain and stabilised), the energy by Parseval, the starting fields |
| `work/scheme_theory.py` | closed forms: g, the rates, the critical steps, Gibbs–Thomson, the linear structure factor, the Porod tail of tanh interfaces |
| `work/solver_checks.py` | single modes, the relaxed interface, the Newton equilibrium, stripes, the runs of Task 2, droplets |
| `work/structure_factor.py`, `work/exponents.py` | shell averages, the three lengths, the Porod share; fits |
| `work/coarsening.py`, `work/run_coarsening.py` | one noise run with its records; the 32 long runs |
| `work/stored_runs.py` | the store of long runs: one JSON file per case, recomputed only when its parameters or code change |
| `work/results/` | the records and S(k) of these runs |
| `work/test_*.py` | 32 tests |
| `work/lab13.ipynb`, `work/lab13.html` | the executed notebook |
| `work/figures/` | the five figures above |

The store uses the source hash of week 9's `case_store.py`.

## Run

```bash
conda activate cms
cd week13/work
pytest -q
jupyter lab lab13.ipynb      # Run All, about a minute with results/ in place
python run_coarsening.py     # only the runs that are missing; all 32 take about 15 min with 6 processes
```

`run_coarsening.py` also writes the composition fields of Figures 3 and 5 to `work/data/`, which is not in the repository; without them the notebook leaves out those panels. After a change of the figures only the notebook has to run again.
