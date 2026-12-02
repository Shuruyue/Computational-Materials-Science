# Week 6: ADI in two dimensions, ghost-point boundaries, convection–diffusion, and the numerical diffusion of upwinding

Two dimensions and convection. In 2D, explicit diffusion is limited to r ≤ ¼ and Crank–Nicolson needs a sparse solve with a wide band; Peaceman–Rachford ADI splits each step into an x-implicit and a y-implicit half step, so every half step is a set of independent tridiagonal systems, one per grid line, and the scheme stays unconditionally stable and second order. It is verified with manufactured solutions, one of which is exact in space and measures the time error alone. Neumann and Robin boundaries are written as ghost points in the first and last rows of each matrix; a one-sided difference instead makes the whole solution first order. With convection, central differences oscillate once the cell Péclet number exceeds 2, and upwinding stays monotone at the price of a numerical diffusion (uΔx/2)(1 − C), measured here exactly from the variance of a wave packet. The applications are the quenching of a 50 mm steel bar in water, oil and air, and the solute boundary layer ahead of a solidification front. The Thomas algorithm (vectorized over grid lines) and every time loop are written from scratch; no PDE solver is called.

The executed notebook [`work/lab06.ipynb`](work/lab06.ipynb) shows every number and figure; [`work/lab06.html`](work/lab06.html) is the same notebook as a web page.

## Tasks

| Task | What is done | Checked against |
|---|---|---|
| 0 | The five-point Laplacian; Robin ghost points, the slab series and the product solution; the discrete solutions of central, upwind and exponentially fitted schemes; one upwind and one Lax–Wendroff step; the ADI amplification factor and the U\* boundary | the next truncation term −π²h²/30; hand values; (ρⁱ − 1)/(ρᴺ − 1) solved with Thomas; the moments C and C(1 − C); closed forms |
| 1 | ADI with Dirichlet boundaries: time order with manufactured solution A, two choices of the U\* boundary, space–time order with B, 2D FTCS at r = 0.24, 0.25, 0.26 | A is exact in space (error independent of N); a sine mode multiplied by exactly g; ADI = CN + (r²/4)δ_x²δ_y²(Uⁿ⁺¹ − Uⁿ); a 2048-step ADI run |
| 2 | Slab with a Robin surface (ghost point and one-sided difference); square bar by ADI; quench times of a 50 mm bar in water, oil and air; lumped capacity | the series solution (roots, orthogonality, the Robin condition); the product solution θ₁(x)θ₁(y); ADI at the series time |
| 3 | Steady u c′ = D c″ at Pe = 50 with central, upwind and exponentially fitted schemes, N = 10 … 640 | the exact solution and each scheme's exact discrete solution; upwinding = central differences with D + uh/2 |
| 4 | Upwind and Lax–Wendroff convection of a Gaussian and a square wave; upwind convection with FTCS diffusion; the solute boundary layer of Al–2 wt% Cu solidifying at 10 μm/s; the length of the initial transient | the exact numerical diffusion (uΔx/2)(1 − C); the Gaussian peak; Smith–Tiller–Rutter; the Tiller steady state |

## Key results

- **ADI, verified.** Manufactured solution A is quadratic in space, so the five-point Laplacian is exact and its error is pure time error: slope 2.001, and with 8 steps the error is 3.73–3.78×10⁻⁴ for N = 8 to 64. Filling the U\* boundary with g(t + Δt/2) is still second order but 22.0 times worse than the corrected boundary value. Manufactured solution B with Δt = h gives slope 2.000 down to 2.39×10⁻⁵ at N = 256. 2D FTCS reaches the same spatial error with 4096 steps at r = ¼ and blows up to 10¹¹¹ at r = 0.26.
- **One first-order boundary point spoils the solution.** For the slab with a Robin surface the ghost point gives slope 2.00 (7.6×10⁻⁷ at M = 160), the one-sided difference slope 1.00 and an error 84 times larger at M = 10. The square bar by ADI converges at second order to the product solution (centre 0.639113 against 0.639108).
- **Quenching a 50 mm bar.** The centre reaches 550 °C after 25.8 s in water, 51.0 s in oil and 556.5 s in air, against 39.8, 87.2 and 1097 s for a slab of the same thickness; ADI reproduces the oil time (550.015 °C at 51.03 s). The lumped model is 4% short in air (Bi = 0.04) but 45% short in oil (Bi = 0.83).
- **Oscillation is the discrete solution.** At P_Δ = 5 central differences have ρ = −2.333, and cᵢ = (ρⁱ − 1)/(ρᴺ − 1) alternates in sign (c₉ = −0.429); at P_Δ = 2 the boundary layer disappears entirely (error e⁻² = 0.1353). Upwinding is exactly central differencing with D + uh/2 (difference 9×10⁻¹⁹), monotone but only first order; exponential fitting is exact at the grid points (< 10⁻¹⁴).
- **Numerical diffusion, measured exactly.** The variance of a Gaussian convected by upwinding grows by 2T·(uΔx/2)(1 − C) to round-off (2.000, 1.250, 0.500 ×10⁻³ for C = 0.2, 0.5, 0.8), because upwinding is a random walk. Lax–Wendroff adds no variance but overshoots a square wave to −0.211 and 1.222. With physical diffusion added, C + 2s = 1.12 looks harmless at T = 0.5 and reaches 10⁶ at T = 1.
- **Solidification.** The solid composition follows the Smith–Tiller–Rutter solution with errors 1.35×10⁻³, 3.39×10⁻⁴, 8.47×10⁻⁵ for Δx = 10, 5, 2.5 μm (second order, although the interface row is only first order locally), and the interface liquid reaches 11.763 wt% (exact 11.764). The initial transient reaches 0.95C₀ after 5.49 mm; Tiller's approximation says 4.96 mm.

## Validation

Each value of this run next to an independent check: a closed form or exact formula, the exact discrete solution, a series or product solution, the Smith–Tiller–Rutter solution, a fine-step run, or a hand calculation.

| Task | Quantity | This run | Check | Check from | Rel. diff |
|---|---|---|---|---|---|
| 0 | error / leading term, h = 0.25 | 0.97966327 | 0.97943832 | 1 - pi^2 h^2/30 | 2.3×10⁻⁴ |
| 0 | ghost theta\_11 | 0.50666667 | 0.50666667 | 0.60 - 2 (1/12) 0.56 | 0 |
| 0 | max \|Thomas - formula\|, P = 5 | 1.110223×10⁻¹⁶ | 0 | exact | 1.1×10⁻¹⁶\* |
| 0 | upwind variance increase, C = 0.2 | 0.16 | 0.16 | C(1 - C) | 0 |
| 0 | exercise 7.2: U\* | 0.275 | 0.275 | hand calculation | 0 |
| 1a | A: slope 32 -> 64 steps | 2.0012098 | 2 | theory | 6.0×10⁻⁴ |
| 1a | A, 8 steps: error N=8 / N=64 | 0.9879931 | 1 | N-independent (time error) | 1.2×10⁻² |
| 1b | ratio to corrected U\*, 8 steps | 22.019404 |  |  |  |
| 1c | B: slope N = 128 -> 256 | 1.9999804 | 2 | theory | 9.8×10⁻⁶ |
| 1d | FTCS r = 0.25: max error | 0.00046884295 | 0.00046751665 | ADI, 2048 steps | 2.8×10⁻³ |
| 2a | ghost: slope M = 10 -> 20 | 1.9996956 | 2 | theory | 1.5×10⁻⁴ |
| 2a | one-sided: slope M = 80 -> 160 | 1.0015985 | 1 | theory | 1.6×10⁻³ |
| 2b | square: centre, M = 80 | 0.63911289 | 0.63910799 | product solution | 7.7×10⁻⁶ |
| 2c | oil: bar centre time (s) | 51.029002 |  |  |  |
| 2c | ADI oil, centre at the series time (C) | 550.01494 | 550 | series solution | 2.7×10⁻⁵ |
| 3a | central minimum, N = 10 | −0.42887012 | −0.42887012 | c9 = (rho^9 - 1)/(rho^10 - 1) | 2.6×10⁻¹⁶ |
| 3a | central error, N = 25 (P = 2) | 0.13533528 | 0.13533528 | exact c(0.96) ~ e^-2 | 0 |
| 3a | exp. fitting: max error over all N | 6.9944051×10⁻¹⁵ | 0 | exact at grid points | 7.0×10⁻¹⁵\* |
| 3c | max \|upwind - central(D + uh/2)\| | 8.6736174×10⁻¹⁹ | 0 | identity | 8.7×10⁻¹⁹\* |
| 4a | upwind D\_num, C = 0.2 | 0.002 | 0.002 | (u dx/2)(1 - C) | 6.5×10⁻¹⁶ |
| 4a | upwind D\_num, C = 0.8 | 0.0005 | 0.0005 | (u dx/2)(1 - C) | 2.0×10⁻¹⁵ |
| 4a | amount ratio - 1, C = 0.2 | 2.220446×10⁻¹⁶ | 0 | conservation | 2.2×10⁻¹⁶\* |
| 4b | total D, C = 0.5 | 0.00225 | 0.00225 | D + (u dx/2)(1 - C) | 5.8×10⁻¹⁶ |
| 4c | error ratio dx 5 -> 2.5 um | 3.9989871 | 4 | second order | 2.5×10⁻⁴ |
| 4c | interface liquid t = 2000 s, 2.5 um | 11.763071 | 11.764068 | C0 (exact Cs/C0)/k | 8.5×10⁻⁵ |
| 4d | transient length to 0.95 (mm), exact | 5.4901291 |  |  |  |

<details>
<summary>Full summary table (121 rows, as printed at the end of the notebook)</summary>

`05` is the value printed in the course's reference solution (not included in this repository); entries marked (mag.) there are numbers the reference itself calls "order of magnitude". A `*` in `Rel. diff` means the check value is 0 and the absolute value is shown.

| Task | Quantity | This run | Check | Check from | Rel. diff | 05 |
|---|---|---|---|---|---|---|
| 0 | 5-point Laplacian of sin sin, h = 0.25 | −18.745166 |  |  |  | -18.745166 |
| 0 | error / leading term, h = 0.25 | 0.97966327 | 0.97943832 | 1 - pi^2 h^2/30 | 2.3×10⁻⁴ | 0.97966 |
| 0 | 5-point Laplacian of sin sin, h = 0.125 | −19.48684 |  |  |  | -19.486840 |
| 0 | error / leading term, h = 0.125 | 0.99487371 | 0.99485958 | 1 - pi^2 h^2/30 | 1.4×10⁻⁵ | 0.99487 |
| 0 | 5-point Laplacian of sin sin, h = 0.0625 | −19.675873 |  |  |  | -19.675873 |
| 0 | error / leading term, h = 0.0625 | 0.99871578 | 0.9987149 | 1 - pi^2 h^2/30 | 8.9×10⁻⁷ | 0.99872 |
| 0 | 5-point Laplacian of x^2 + 2y^2 | 6 | 6 | exact | 0 | 6 |
| 0 | ghost theta\_11 | 0.50666667 | 0.50666667 | 0.60 - 2 (1/12) 0.56 | 0 | 0.506667 |
| 0 | row 10 x dx^2 | −0.013333333 | −0.013333333 | 2(0.60) - (13/6)(0.56) | 0 | -0.013333 |
| 0 | one-sided theta\_10 | 0.55384615 | 0.55384615 | 0.60 x 12/13 | 2.0×10⁻¹⁶ | 0.553846 |
| 0 | lambda\_1 | 0.80357547 |  |  |  | 0.8035755 |
| 0 | slab centre, Fo = 0.5 | 0.7994423 |  |  |  | 0.7994423 |
| 0 | square corner, Fo = 0.5 | 0.30873958 |  |  |  | 0.3087396 |
| 0 | c9 central, P = 5 | −0.42887012 |  |  |  | -0.428870 |
| 0 | c9 upwind, P = 5 | 0.16666665 |  |  |  | 0.166667 |
| 0 | c(0.9) exact, Pe = 50 | 0.006737947 | 0.006737947 | closed form | 1.3×10⁻¹⁶ | 0.006738 |
| 0 | c9 central, P = 1 | 0.33332204 |  |  |  | 0.333322 |
| 0 | max \|Thomas - formula\|, P = 5 | 1.110223×10⁻¹⁶ | 0 | exact | 1.1×10⁻¹⁶\* | 1.1e-16 |
| 0 | upwind variance increase, C = 0.2 | 0.16 | 0.16 | C(1 - C) | 0 | 0.16 |
| 0 | upwind variance increase, C = 0.5 | 0.25 | 0.25 | C(1 - C) | 0 | 0.25 |
| 0 | Lax-Wendroff \|variance incr.\|, C = 0.5 | 0 | 0 | exact | 0\* | 0 |
| 0 | g\_ADI(r=0.5; pi, pi/2) | 0 | 0 | (1-2r)/(1+2r) = 0 | 0\* | 0 |
| 0 | g\_ADI(r=1; pi, pi) | 0.11111111 | 0.11111111 | ((1-2r)/(1+2r))^2 | 0 | 0.111111 |
| 0 | g\_ADI(r=100; pi, pi) | 0.98019851 | 0.98019851 | ((1-2r)/(1+2r))^2 | 0 | 0.980199 |
| 0 | g\_ADI(r=10; pi/8, pi/8) | 0.01838366 |  |  |  | 0.018384 |
| 0 | exercise 7.2: U\* | 0.275 | 0.275 | hand calculation | 0 | 0.275 |
| 1a | A: error, 2 steps | 0.0077009494 |  |  |  | 7.7009e-3 |
| 1a | A: error, 8 steps | 0.00037738477 |  |  |  | 3.7738e-4 |
| 1a | A: error, 64 steps | 5.7923871×10⁻⁶ |  |  |  | 5.7924e-6 |
| 1a | A: slope 32 -> 64 steps | 2.0012098 | 2 | theory | 6.0×10⁻⁴ | 2.001 |
| 1a | A, 8 steps: error N=8 / N=64 | 0.9879931 | 1 | N-independent (time error) | 1.2×10⁻² | 3.7307/3.7761 |
| 1b | U\* = g(t+dt/2): error, 8 steps | 0.0083097877 |  |  |  | 8.3098e-3 |
| 1b | U\* = g(t+dt/2): slope 64 -> 128 | 2.0001684 | 2 | theory | 8.4×10⁻⁵ | 2.000 |
| 1b | ratio to corrected U\*, 8 steps | 22.019404 |  |  |  | 22.02 |
| 1c | B: error, N = 8 | 0.024351708 |  |  |  | 2.4352e-2 |
| 1c | B: error, N = 256 | 2.3895032×10⁻⁵ |  |  |  | 2.3895e-5 |
| 1c | B: slope N = 128 -> 256 | 1.9999804 | 2 | theory | 9.8×10⁻⁶ | 2.000 |
| 1d | FTCS r = 0.24: steps | 4267 |  |  |  | 4267 |
| 1d | FTCS r = 0.25: max error | 0.00046884295 | 0.00046751665 | ADI, 2048 steps | 2.8×10⁻³ | 4.6884e-4 |
| 1d | FTCS r = 0.26: max error | 1.683517×10¹¹¹ |  |  |  | 1.7e111 (mag.) |
| 1d | ADI 32 steps: max error | 0.0015288442 |  |  |  | 1.5288e-3 |
| 2a | series centre, Fo = 0.1 | 0.99413284 |  |  |  | 0.994133 |
| 2a | series centre, Fo = 0.5 | 0.7994423 |  |  |  | 0.799442 |
| 2a | series centre, Fo = 1.0 | 0.57916438 |  |  |  | 0.579164 |
| 2a | ghost: error, M = 10 | 0.00019430439 |  |  |  | 1.9430e-4 |
| 2a | ghost: error, M = 160 | 7.6455762×10⁻⁷ |  |  |  | 7.6456e-7 |
| 2a | ghost: slope M = 10 -> 20 | 1.9996956 | 2 | theory | 1.5×10⁻⁴ | 2.000 |
| 2a | one-sided: error, M = 10 | 0.016286339 |  |  |  | 1.6286e-2 |
| 2a | one-sided: slope M = 80 -> 160 | 1.0015985 | 1 | theory | 1.6×10⁻³ | 1.002 |
| 2a | one-sided / ghost, M = 10 | 83.818684 |  |  |  | 84 (lecture notes) |
| 2a | ghost, M = 160 with 8000 steps | 7.5944429×10⁻⁷ |  |  |  |  |
| 2b | square: error, M = 10 | 0.00031074624 |  |  |  | 3.1075e-4 |
| 2b | square: error, M = 80 | 4.9000239×10⁻⁶ |  |  |  | 4.9000e-6 |
| 2b | square: slope M = 10 -> 20 | 1.9993203 | 2 | theory | 3.4×10⁻⁴ | 1.999 |
| 2b | square: centre, M = 80 | 0.63911289 | 0.63910799 | product solution | 7.7×10⁻⁶ | 0.639113 |
| 2b | square: corner, M = 80 | 0.30873914 | 0.30873958 | product solution | 1.4×10⁻⁶ | 0.308739 |
| 2c | alpha (m^2/s) | 6.4102564×10⁻⁶ | 6.4102564×10⁻⁶ | k/(rho c\_p) | 0 | 6.4103e-6 |
| 2c | water: slab centre time (s) | 39.789867 |  |  |  | 39.79 |
| 2c | water: bar centre time (s) | 25.769194 |  |  |  | 25.77 |
| 2c | water: bar corner at that time (C) | 76.444703 |  |  |  | 76.4 |
| 2c | water: lumped time (s) | 5.3290637 |  |  |  | 5.33 |
| 2c | oil: slab centre time (s) | 87.15007 |  |  |  | 87.15 |
| 2c | oil: bar centre time (s) | 51.029002 |  |  |  | 51.03 |
| 2c | oil: bar corner at that time (C) | 296.57164 |  |  |  | 296.6 |
| 2c | oil: lumped time (s) | 27.941212 |  |  |  | 27.94 |
| 2c | air: slab centre time (s) | 1096.839 |  |  |  | 1096.8 |
| 2c | air: bar centre time (s) | 556.51078 |  |  |  | 556.51 |
| 2c | air: bar corner at that time (C) | 528.92206 |  |  |  | 528.9 |
| 2c | air: lumped time (s) | 532.90637 |  |  |  | 532.91 |
| 2c | ADI oil, centre at the series time (C) | 550.01494 | 550 | series solution | 2.7×10⁻⁵ | 550.015 |
| 3a | central error, N = 10 | 0.43560807 |  |  |  | 0.43561 |
| 3a | central minimum, N = 10 | −0.42887012 | −0.42887012 | c9 = (rho^9 - 1)/(rho^10 - 1) | 2.6×10⁻¹⁶ | -0.42887 |
| 3a | central downward segments, N = 20 | 7 |  |  |  | 7 |
| 3a | central error, N = 25 (P = 2) | 0.13533528 | 0.13533528 | exact c(0.96) ~ e^-2 | 0 | 0.13534 |
| 3a | central error, N = 640 | 0.00018721363 |  |  |  | 1.8721e-4 |
| 3a | central slope N = 320 -> 640 | 2.0002006 | 2 | theory | 1.0×10⁻⁴ | 2.000 |
| 3a | upwind error, N = 10 | 0.15992871 |  |  |  | 0.15993 |
| 3a | upwind error, N = 20 | 0.20362929 |  |  |  | 0.20363 |
| 3a | upwind error, N = 640 | 0.013922398 |  |  |  | 0.013922 |
| 3a | upwind slope N = 320 -> 640 | 0.95464067 | 1 | theory | 4.5×10⁻² | 0.96 |
| 3a | exp. fitting: max error over all N | 6.9944051×10⁻¹⁵ | 0 | exact at grid points | 7.0×10⁻¹⁵\* | 9.3e-15 |
| 3b | central c8, N = 10 | 0.18350279 | 0.18350279 | discrete solution | 3.0×10⁻¹⁶ | 0.18350 |
| 3b | upwind c8, N = 10 | 0.027777762 | 0.027777762 | discrete solution | 0 | 0.02778 |
| 3c | max \|upwind - central(D + uh/2)\| | 8.6736174×10⁻¹⁹ | 0 | identity | 8.7×10⁻¹⁹\* | 5.6e-17 |
| 3c | effective Pe, N = 20 | 22.222222 | 22.222222 | 1/(D + uh/2) | 0 | 22.222 |
| 4a | upwind D\_num, C = 0.2 | 0.002 | 0.002 | (u dx/2)(1 - C) | 6.5×10⁻¹⁶ | 2.000e-3 |
| 4a | upwind peak, C = 0.2 | 0.55693105 | 0.55708601 | Gaussian with that variance | 2.8×10⁻⁴ | 0.556931 |
| 4a | amount ratio - 1, C = 0.2 | 2.220446×10⁻¹⁶ | 0 | conservation | 2.2×10⁻¹⁶\* | 2e-16 |
| 4a | centre shift, C = 0.2 | 0.5 | 0.5 | u T | 0 | 0.5 |
| 4a | upwind D\_num, C = 0.5 | 0.00125 | 0.00125 | (u dx/2)(1 - C) | 5.2×10⁻¹⁶ | 1.250e-3 |
| 4a | upwind peak, C = 0.5 | 0.64672288 | 0.64699664 | Gaussian with that variance | 4.2×10⁻⁴ | 0.646723 |
| 4a | upwind D\_num, C = 0.8 | 0.0005 | 0.0005 | (u dx/2)(1 - C) | 2.0×10⁻¹⁵ | 5.000e-4 |
| 4a | upwind peak, C = 0.8 | 0.80167223 | 0.80178373 | Gaussian with that variance | 1.4×10⁻⁴ | 0.801672 |
| 4a | upwind D\_num, C = 1.0 | −6.505213×10⁻¹⁹ | 0 | (u dx/2)(1 - C) | 6.5×10⁻¹⁹\* | -6.5e-19 |
| 4a | upwind peak, C = 1.0 | 1 | 1 | Gaussian with that variance | 4.4×10⁻¹⁶ | 1.000000 |
| 4a | Lax-Wendroff min, C = 0.5 | −0.006520399 |  |  |  | -6.520e-3 |
| 4a | Lax-Wendroff \|variance incr.\|, C = 0.5 | 7.5894152×10⁻¹⁹ | 0 | exact | 7.6×10⁻¹⁹\* | 6.5e-19 |
| 4a | Lax-Wendroff min, C = 0.8 | −0.00037829311 |  |  |  | -3.783e-4 |
| 4a | Lax-Wendroff \|variance incr.\|, C = 0.8 | 4.3368087×10⁻¹⁹ | 0 | exact | 4.3×10⁻¹⁹\* | 3.3e-19 |
| 4a | square wave: upwind max | 0.82103596 |  |  |  | 0.82104 |
| 4a | square wave: Lax-Wendroff min | −0.21083476 |  |  |  | -0.21083 |
| 4a | square wave: Lax-Wendroff max | 1.2223044 |  |  |  | 1.22230 |
| 4b | total D, C = 0.2 | 0.003 | 0.003 | D + (u dx/2)(1 - C) | 4.3×10⁻¹⁶ | 3.0e-3 |
| 4b | total D, C = 0.4 | 0.0025 | 0.0025 | D + (u dx/2)(1 - C) | 0 | 2.5e-3 |
| 4b | total D, C = 0.5 | 0.00225 | 0.00225 | D + (u dx/2)(1 - C) | 5.8×10⁻¹⁶ | 2.25e-3 |
| 4b | C = 0.8: g(pi) | −1.24 | −1.24 | 1 - 2(C + 2s) | 1.8×10⁻¹⁶ | -1.24 |
| 4b | C = 0.8, T = 0.5: max \|c\| | 0.61208476 |  |  |  | 0.6121 |
| 4b | C = 0.8, T = 1: max \|c\| | 3825031.2 |  |  |  | 3.8e6 (mag.) |
| 4b | C = 0.8, T = 2: max \|c\| | 5.5195316×10²⁹ |  |  |  | 5.5e29 (mag.) |
| 4c | max \|Cs/C0 - STR\|, dx = 10 um | 0.0013537955 |  |  |  | 1.3538e-3 |
| 4c | max \|Cs/C0 - STR\|, dx = 5 um | 0.00033879254 |  |  |  | 3.3879e-4 |
| 4c | max \|Cs/C0 - STR\|, dx = 2.5 um | 8.4719588×10⁻⁵ |  |  |  | 8.4720e-5 |
| 4c | error ratio dx 5 -> 2.5 um | 3.9989871 | 4 | second order | 2.5×10⁻⁴ | 3.999 |
| 4c | Cs/C0 at t = 60 s, dx = 5 um | 0.47028585 | 0.47035685 | Smith-Tiller-Rutter | 1.5×10⁻⁴ | 0.47029 |
| 4c | Cs/C0 at t = 600 s, dx = 5 um | 0.96038546 | 0.96067993 | Smith-Tiller-Rutter | 3.1×10⁻⁴ | 0.96039 |
| 4c | interface liquid t = 2000 s, 2.5 um | 11.763071 | 11.764068 | C0 (exact Cs/C0)/k | 8.5×10⁻⁵ | 11.7631 |
| 4c | max \|c - Tiller steady\|, 2.5 um | 0.0016347626 |  |  |  | 0.0016 |
| 4d | transient length to 0.95 (mm), exact | 5.4901291 |  |  |  | 5.4901 |
| 4d | Tiller approximation (mm) | 4.9577695 |  |  |  | 4.9578 |
| 4d | largest \|exact - Tiller approx.\| | 0.071034789 |  |  |  | 0.07103 (0.279 mm) |
| 4d | upwind D\_num/D, dx = 50 um | 0.083333333 |  |  |  | 8.33% |

</details>

## Differences from the course's reference solution

Every number of the course's reference solution that this run computes agrees with it to the digits it gives. The last section of the notebook lists what this run adds:

- **Writing the upwind step as an increment.** As (1 − C)cᵢ + Ccᵢ₋₁ the weights do not add up to exactly 1 in floating point for C = 0.2, and the amount drifts by 2.7×10⁻¹⁴ over 500 steps; written as cᵢ + C(cᵢ₋₁ − cᵢ) it is conserved to 2×10⁻¹⁶, as the assignment requires.
- **Derived rather than observed:** the error of the five-point Laplacian divided by its leading term is 1 − π²h²/30 + O(h⁴). The Robin ghost row at the solidification interface has a local truncation error D c‴(0)Δx/3, only first order, yet the solution is second order.
- **Confirmed with numbers:** the slope 1.992 of the ghost points at M = 160 is the time error of 2000 steps (with 8000 steps it is 2.002); one ADI step equals 2D CN plus the cross term (r²/4)δ_x²δ_y²(Uⁿ⁺¹ − Uⁿ), to 10⁻¹³.

## Figures

![Manufactured solutions](work/figures/fig1_mms.png)

*Task 1. Left: manufactured solution A (N = 32), whose error is time error only: slope 2 for both boundary choices of U\*, with the uncorrected one 22 times higher. Right: manufactured solution B with Δt = h: slope 2 in space and time together.*

![Robin boundaries and the oil quench](work/figures/fig2_robin.png)

*Task 2. Left: slab with a Robin surface (Bi = 5/6) against the series solution: the ghost point is second order, the one-sided difference first order and two orders of magnitude worse. Right: the full section of the 50 mm bar after 51.0 s of oil quenching (ADI, quarter mirrored): 550 °C at the centre, 297 °C at the corners.*

![Quench curves](work/figures/fig3_quench.png)

*Task 2(c). Centre temperature of the 50 mm steel bar (solid) and of a slab of the same thickness (dashed) in water, oil and air; dots mark 550 °C. The bar cools from two directions and is always faster.*

![Steady convection–diffusion](work/figures/fig4_steady.png)

*Task 3, Pe = 50. Left: N = 10 (P_Δ = 5): central differences alternate in sign (c₉ = −0.43), upwinding is monotone but its boundary layer far too thick, exponential fitting lies on the exact solution. Right: the error against Δx. Central differences converge at second order once P_Δ < 2 (vertical line); upwinding approaches first order slowly.*

![Numerical diffusion](work/figures/fig5_numdiff.png)

*Task 4(a). Left: a Gaussian convected by 0.5 with upwinding at C = 0.2, 0.5, 0.8; the peaks fall to 0.557, 0.647, 0.802 as the variance grows by exactly 2T·(uΔx/2)(1 − C). Right: a square wave at C = 0.5: upwinding smears it, Lax–Wendroff keeps its width but oscillates between −0.21 and 1.22.*

![Solidification](work/figures/fig6_solidification.png)

*Task 4(c)(d), Al–2 wt% Cu at V = 10 μm/s. Left: Cu in the liquid ahead of the interface (Δx = 5 μm) building up to the Tiller steady state, 11.76 wt% at the interface and 0.3 mm thick. Right: solid composition against solidified length; the numerical values lie on the Smith–Tiller–Rutter solution, and Tiller's approximation is low over the first millimetre and slightly high after it.*

## Files

| File | Contents |
|---|---|
| `work/tridiag.py` | the Thomas algorithm for a fixed matrix, one right-hand side or a block of them (one per grid line) |
| `work/adi.py` | five-point Laplacian, manufactured solutions A and B, ADI factor, corrected U\* boundary, Peaceman–Rachford ADI with Dirichlet boundaries, 2D FTCS |
| `work/quench.py` | Robin and Neumann ghost points, one-sided alternative, slab series, CN for the slab, ADI for the square bar, product solution, quench times |
| `work/advection.py` | steady central, upwind and exponentially fitted schemes with their exact discrete solutions; upwind, Lax–Wendroff, upwind + FTCS diffusion; moments |
| `work/solidification.py` | the solute boundary layer with a Robin ghost point at the interface; Smith–Tiller–Rutter and Tiller solutions |
| `work/test_*.py` | 40 tests |
| `work/lab06.ipynb`, `work/lab06.html` | the executed notebook |
| `work/figures/` | the six figures above |

## Run

```bash
conda activate cms
cd week06/work
pytest -q
jupyter lab lab06.ipynb   # Run All, well under a minute
```
