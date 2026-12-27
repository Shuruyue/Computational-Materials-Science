# Week 8: finite elements — weak form, assembly, convergence orders, and the Joule heating of a copper line

The finite element method from the weak form up. In one dimension everything is written from scratch: element matrices, assembly, Dirichlet, Neumann and Robin ends, the Thomas solve, the mass matrix. With the load integrated exactly, linear elements are exact at the nodes, so the error is that of interpolation: h² in L² and h in H¹; integrating the load with two Gauss points leaves h⁴ at the nodes, and taking h fᵢ as in finite differences leaves h². Consistent and lumped mass matrices err by nearly the same amount in opposite directions. In two dimensions scikit-fem does the bookkeeping: P1 triangles on a structured mesh reproduce the five-point Laplacian, so finite elements and finite differences differ only in the right-hand side. The application is the Joule heating of a copper line in SiO₂ during an electromigration test, where the corner of the copper sets the convergence order, close to 4/3, and with it the Richardson extrapolation.

The executed notebook [`work/lab08.ipynb`](work/lab08.ipynb) shows every number and figure; [`work/lab08.html`](work/lab08.html) is the same notebook as a web page.

## Tasks

| Task | What is done | Checked against |
|---|---|---|
| 0 | Assembly of three elements by hand; Gauss rules and the interpolation error; the weak form with a Robin term; the mass-matrix decay rates; P1 element matrices and the stiffness row of a node in scikit-fem; q = j²ρ and the 1D estimate | hand values; exact integrals and the bound h²π²/8; both sides of the weak form; the five-point stencil |
| 1 | −u″ = f with u = x sin 3x on uniform grids (N = 4 … 256) with three load rules, and on the grid xᵢ = (i/N)² | the interpolant Iₕu, whose L² and H¹ errors the finite-element solution matches; slopes 2, 1 and 4 |
| 2 | Two layers with κ = 1 and 0.01, nodes on or off the interface; a Robin end; consistent, lumped and average mass matrices for u_t = u_xx | the broken-line solution; u = −x²/2 + 2x/3; the decay-rate formulas of §9.7 |
| 3 | −Δu = f with u = cos(πx)eʸ on P1 triangles (N = 4 … 128); the five-point Laplacian on the same grid | the manufactured solution; the identical stiffness matrix |
| 4 | Joule heating of a copper line (j = 5 MA/cm²) in SiO₂ and in a low-k dielectric; the heat through the bottom by reaction and by gradient; Black's law | the total heat; the order set by the 270° corner, 4/3 for a perfect conductor and 1.3386 for this copper; Richardson extrapolation with either |

## Key results

- **Nodal exactness.** With the load integrated exactly the one-dimensional solution is the interpolant of the exact solution: the nodal error is round-off (2.6×10⁻¹⁴ at most), and the L² and H¹ errors equal those of interpolation, 3.55×10⁻² to 8.737×10⁻⁶ and 0.4504 to 0.007073, slopes 2 and 1. It also holds on the non-uniform grid xᵢ = (i/N)².
- **The load rule sets the nodal error.** Two Gauss points per element leave a fourth-order nodal error (8.688×10⁻¹² at N = 256); the finite-difference load h fᵢ leaves a second-order one (2.75×10⁻² at N = 4), even though its L² error is 25–31% smaller.
- **Interfaces and boundaries.** With a node on the interface between κ = 1 and 0.01 the solution is the exact broken line; with the interface inside an element its κ̄ is the arithmetic mean 0.505, the flux comes out 9.57% high at N = 11, and more Gauss points change nothing. A Robin end changes one entry of K and one of b, and u(1) = 1/6 to round-off.
- **Mass matrices.** For sin πx at N = 8 the decay rate of the grid is too high with the consistent mass matrix (+1.2916%), too low with the lumped one (−1.2785%) and off by only −0.00997% with their average: the second-order errors are equal and opposite, which leaves fourth order. The rates measured with CN are the formulas' with the CN factor to round-off, 8×10⁻⁷ higher.
- **Two dimensions.** On P1 triangles L² and nodal errors are second order (6.986×10⁻⁵ and 1.58×10⁻⁵ at N = 128) and H¹ first order (0.03347); nodes are no longer exact. The stiffness row of an interior node is 4, −1, −1, −1, −1: the five-point Laplacian; applied to the finite-difference solution it gives h²f to round-off. The two solutions differ by up to 3.882×10⁻⁴ (N = 32), more than either error (2.529×10⁻⁴ and 2.802×10⁻⁴), because at that node the two errors have opposite signs, as at about half of the interior nodes.
- **The copper line.** The maximum temperature rise converges from 4.297655 K (r = 1) to 4.483080 K (r = 32). The corner of the copper sets the order: 4/3 for a perfect conductor, 1.3386 for copper that conducts 279 times better than the oxide; the measured orders rise from 1.283 to 1.336. Richardson extrapolation gives 4.484979 K with p = 4/3 and 4.484967 K with p = 1.3386, 46% of the 1D estimate of 9.821 K. The reaction at the bottom nodes equals the generated heat to 5.3×10⁻¹¹, while the gradient of the bottom elements is first order (−8.01% at r = 1, −0.260% at r = 32). With a low-k dielectric the line heats by 20.886 K, which shortens an electromigration test at 300 °C by Black's factor 1.94 (1.153 in SiO₂) in the assignment's form exp(EₐΔT/kT²), which is linearized in ΔT; the full Arrhenius ratio is 1.898 (1.152). The resistivity is held at 2.2 μΩ·cm, the lecture notes' value for a thin copper film; with the usual +0.4% per K it would be about twice that at 300 °C, and with it the temperature rise and the exponent of Black's factor.

## Validation

Each value of this run, next to an independent check where there is one: the exact or manufactured solution, the interpolant, a closed form, the identical matrix, the total heat, the order set by the corner, or a hand calculation.

| Task | Quantity | This run | Check | Check from | Rel. diff |
|---|---|---|---|---|---|
| 0 | u(0.25), three elements | 0.09375 | 0.09375 | exact x(1 - x)/2 | 0 |
| 0 | 2-point Gauss: int xi^4 | 0.22222222 | 0.22222222 | 2 (1/sqrt 3)^4 = 2/9 | 1.2×10⁻¹⁶ |
| 0 | weak form lhs, v = x^2 | 0.33333333 | 0.33333333 | int v (the right side) | 1.7×10⁻¹⁶ |
| 0 | max \|row sum\|, both triangles | 0 | 0 | hats sum to 1 | 0\* |
| 0 | 1D estimate q t d / k\_ox (K) | 9.8214286 |  |  |  |
| 1a | L2 error, N = 256 | 8.7370319×10⁻⁶ | 8.7370319×10⁻⁶ | interpolant I\_h u | 1.1×10⁻⁹ |
| 1a | H1 error, N = 256 | 0.0070730087 | 0.0070730087 | interpolant I\_h u | 0 |
| 1a | nodal error, max over N | 2.6201263×10⁻¹⁴ | 0 | nodal exactness | 2.6×10⁻¹⁴\* |
| 1a | L2 slope, N 128 -> 256 | 1.9999909 | 2 | second order | 4.6×10⁻⁶ |
| 1b | Gauss2 nodal slope, N 128 -> 256 | 3.9960737 | 4 | fourth order | 9.8×10⁻⁴ |
| 1b | nodal load: nodal error, N = 256 | 6.6396605×10⁻⁶ |  |  |  |
| 1c | non-uniform: nodal, max over N | 1.5543122×10⁻¹⁵ | 0 | nodal exactness | 1.6×10⁻¹⁵\* |
| 2a | nodes on the interface: max L2 | 4.0213409×10⁻¹⁴ | 0 | exact (broken line) | 4.0×10⁻¹⁴\* |
| 2a | cut element: flux error, N = 11 | 0.095703545 | 0.095703545 | elements in series | 5.6×10⁻¹⁴ |
| 2a | flux error, N = 41, with 10 Gauss points | 0.023996181 | 0.023996181 | the 2-point result | 2.0×10⁻¹⁰ |
| 2b | Robin: u(1), N = 16 | 0.16666667 | 0.16666667 | exact 1/6 | 0 |
| 2c | consistent: lambda/pi^2 - 1, N = 8 | 0.012916129 | 0.012916129 | formula of §9.7 with CN | 7.9×10⁻¹² |
| 2c | lumped: lambda/pi^2 - 1, N = 8 | −0.012785091 | −0.012785091 | formula of §9.7 with CN | 4.9×10⁻¹² |
| 2c | average: lambda/pi^2 - 1, N = 8 | −9.9608236×10⁻⁵ | −9.9608236×10⁻⁵ | formula of §9.7 with CN | 9.3×10⁻¹⁰ |
| 2c | max \|measured - formula\| lambda | 8.3260283×10⁻⁷ | 0 | CN time error only | 8.3×10⁻⁷\* |
| 3a | 2D L2 slope, N 64 -> 128 | 1.9999552 | 2 | second order | 2.2×10⁻⁵ |
| 3a | 2D H1 slope, N 64 -> 128 | 0.99993965 | 1 | first order | 6.0×10⁻⁵ |
| 3b | \|A u\_FD - h^2 f\|, interior (same A) | 4.0072112×10⁻¹⁵ | 0 | identical matrices | 4.0×10⁻¹⁵\* |
| 3b | max \|u\_FD - u\_P1\|, interior, N = 32 | 0.00038819896 |  |  |  |
| 4a | order of the corner, k\_Cu/k\_ox = 279 | 1.3385859 | 1.3333333 | perfect conductor: 4/3 | 3.9×10⁻³ |
| 4a | order from the ratio, r = 32 | 1.3360748 | 1.3385859 | order of the corner | 1.9×10⁻³ |
| 4a | extrapolated max dT (K), p = 4/3 | 4.4849789 | 4.4849674 | p of the corner, 1.3386 | 2.5×10⁻⁶ |
| 4b | \|reaction / heat - 1\|, max over r | 5.3288374×10⁻¹¹ | 0 | hats sum to 1 | 5.3×10⁻¹¹\* |
| 4b | gradient flux error, r = 32 | −0.0026031121 |  |  |  |
| 4c | low-k: extrapolated max dT (K) | 20.886334 | 20.886322 | p of the corner, 1.3345 | 5.6×10⁻⁷ |
| 4d | Black factor, SiO2 | 1.1532585 |  |  |  |

<details>
<summary>Full summary table (162 rows, as printed at the end of the notebook)</summary>

`05` is the value printed in the course's reference solution (not included in this repository). A `*` in `Rel. diff` means the check value is 0 and the absolute value is shown.

| Task | Quantity | This run | Check | Check from | Rel. diff | 05 |
|---|---|---|---|---|---|---|
| 0 | u(0.25), three elements | 0.09375 | 0.09375 | exact x(1 - x)/2 | 0 | 0.09375 |
| 0 | u(0.5), three elements | 0.125 | 0.125 | exact x(1 - x)/2 | 0 | 0.125 |
| 0 | 2-point Gauss: int e^x - (e - 1) | −0.00038545045 |  |  |  | -3.855e-4 |
| 0 | 2-point Gauss: int xi^4 | 0.22222222 | 0.22222222 | 2 (1/sqrt 3)^4 = 2/9 | 1.2×10⁻¹⁶ | 2/9 (exact 2/5) |
| 0 | interpolation error, h = 0.25 | 0.070377623 |  |  |  | 0.070378 |
| 0 | its location x | 0.37836 |  |  |  | 0.37836 |
| 0 | weak form lhs, v = x | 0.5 | 0.5 | int v (the right side) | 0 | 1/2 |
| 0 | weak form lhs, v = x^2 | 0.33333333 | 0.33333333 | int v (the right side) | 1.7×10⁻¹⁶ | 1/3 |
| 0 | lambda consistent, N = 8 | 9.9970807 |  |  |  | 9.997081 |
| 0 | lambda lumped, N = 8 | 9.7434198 |  |  |  | 9.743420 |
| 0 | lambda average, N = 8 | 9.8686205 |  |  |  | 9.868621 |
| 0 | K\_11 of (0,0), (2,0), (0,1) | 1.25 | 1.25 | hand: (1 + 4)/4 | 0 | 1.25 |
| 0 | max \|row sum\|, both triangles | 0 | 0 | hats sum to 1 | 0\* | 0 |
| 0 | centre row: diagonal, N = 4 | 4 | 4 | five-point stencil | 2.0×10⁻¹⁵ | 4 |
| 0 | q = j^2 rho (W/m^3) | 5.5×10¹³ | 5.5×10¹³ | (5e10)^2 x 2.2e-8 | 0 | 5.5e13 |
| 0 | heat per metre of line (W/m) | 27.5 | 27.5 | hand | 0 | 27.5 |
| 0 | 1D estimate q t d / k\_ox (K) | 9.8214286 |  |  |  | 9.821 |
| 1a | L2 error, N = 4 | 0.035515862 | 0.035515862 | interpolant I\_h u | 2.5×10⁻¹⁵ | 3.552e-2 |
| 1a | L2 error, N = 8 | 0.0089280055 | 0.0089280055 | interpolant I\_h u | 4.5×10⁻¹⁵ | 8.928e-3 |
| 1a | L2 error, N = 16 | 0.0022354874 | 0.0022354874 | interpolant I\_h u | 9.1×10⁻¹⁵ | 2.235e-3 |
| 1a | L2 error, N = 32 | 0.00055909597 | 0.00055909597 | interpolant I\_h u | 1.3×10⁻¹² | 5.591e-4 |
| 1a | L2 error, N = 64 | 0.0001397881 | 0.0001397881 | interpolant I\_h u | 4.9×10⁻¹² | 1.398e-4 |
| 1a | L2 error, N = 128 | 3.4947907×10⁻⁵ | 3.4947907×10⁻⁵ | interpolant I\_h u | 5.6×10⁻¹¹ | 3.495e-5 |
| 1a | L2 error, N = 256 | 8.7370319×10⁻⁶ | 8.7370319×10⁻⁶ | interpolant I\_h u | 1.1×10⁻⁹ | 8.737e-6 |
| 1a | H1 error, N = 4 | 0.45043724 | 0.45043724 | interpolant I\_h u | 1.2×10⁻¹⁶ | 0.4504 |
| 1a | H1 error, N = 8 | 0.22602037 | 0.22602037 | interpolant I\_h u | 0 | 0.2260 |
| 1a | H1 error, N = 16 | 0.11312768 | 0.11312768 | interpolant I\_h u | 0 | 0.1131 |
| 1a | H1 error, N = 32 | 0.056579038 | 0.056579038 | interpolant I\_h u | 0 | 0.05658 |
| 1a | H1 error, N = 64 | 0.028291435 | 0.028291435 | interpolant I\_h u | 0 | 0.02829 |
| 1a | H1 error, N = 128 | 0.014145957 | 0.014145957 | interpolant I\_h u | 0 | 0.01415 |
| 1a | H1 error, N = 256 | 0.0070730087 | 0.0070730087 | interpolant I\_h u | 0 | 0.007073 |
| 1a | nodal error, max over N | 2.6201263×10⁻¹⁴ | 0 | nodal exactness | 2.6×10⁻¹⁴\* | &lt; 3e-14 |
| 1a | L2 slope, N 128 -> 256 | 1.9999909 | 2 | second order | 4.6×10⁻⁶ | 2.000 |
| 1a | H1 slope, N 128 -> 256 | 0.99999388 | 1 | first order | 6.1×10⁻⁶ | 1.000 |
| 1b | Gauss2 load: nodal error, N = 4 | 0.00014973223 |  |  |  | 1.497e-4 |
| 1b | Gauss2 load: nodal error, N = 8 | 9.1217677×10⁻⁶ |  |  |  | 9.122e-6 |
| 1b | Gauss2 load: nodal error, N = 16 | 5.6649625×10⁻⁷ |  |  |  | 5.665e-7 |
| 1b | Gauss2 load: nodal error, N = 32 | 3.5458424×10⁻⁸ |  |  |  | 3.546e-8 |
| 1b | Gauss2 load: nodal error, N = 64 | 2.2184203×10⁻⁹ |  |  |  | 2.218e-9 |
| 1b | Gauss2 load: nodal error, N = 128 | 1.3863455×10⁻¹⁰ |  |  |  | 1.386e-10 |
| 1b | Gauss2 load: nodal error, N = 256 | 8.6882723×10⁻¹² |  |  |  | 8.688e-12 |
| 1b | Gauss2 nodal slope, N 128 -> 256 | 3.9960737 | 4 | fourth order | 9.8×10⁻⁴ | 4.00 |
| 1b | nodal load: nodal error, N = 4 | 0.027523701 |  |  |  | 2.752e-2 |
| 1b | nodal load: nodal error, N = 8 | 0.0067128305 |  |  |  | 6.713e-3 |
| 1b | nodal load: nodal error, N = 16 | 0.0016977864 |  |  |  | 1.698e-3 |
| 1b | nodal load: nodal error, N = 32 | 0.00042438318 |  |  |  | 4.244e-4 |
| 1b | nodal load: nodal error, N = 64 | 0.00010624487 |  |  |  | 1.062e-4 |
| 1b | nodal load: nodal error, N = 128 | 2.6558742×10⁻⁵ |  |  |  | 2.656e-5 |
| 1b | nodal load: nodal error, N = 256 | 6.6396605×10⁻⁶ |  |  |  | 6.640e-6 |
| 1b | nodal load: L2 error, N = 4 | 0.026770803 |  |  |  | 2.677e-2 |
| 1b | nodal load: L2 error, N = 8 | 0.0063333209 |  |  |  | 6.333e-3 |
| 1b | nodal load: L2 error, N = 16 | 0.001560986 |  |  |  | 1.561e-3 |
| 1c | non-uniform: L2, N = 8 | 0.025666242 |  |  |  | 2.567e-2 |
| 1c | non-uniform: H1, N = 8 | 0.36854498 |  |  |  | 0.3685 |
| 1c | non-uniform: L2, N = 16 | 0.0064290443 |  |  |  | 6.429e-3 |
| 1c | non-uniform: H1, N = 16 | 0.18427628 |  |  |  | 0.1843 |
| 1c | non-uniform: L2, N = 32 | 0.0016082255 |  |  |  | 1.608e-3 |
| 1c | non-uniform: H1, N = 32 | 0.0921513 |  |  |  | 0.09215 |
| 1c | non-uniform: L2, N = 64 | 0.00040212093 |  |  |  | 4.021e-4 |
| 1c | non-uniform: H1, N = 64 | 0.04607774 |  |  |  | 0.04608 |
| 1c | non-uniform: nodal, max over N | 1.5543122×10⁻¹⁵ | 0 | nodal exactness | 1.6×10⁻¹⁵\* | &lt; 2e-15 |
| 1c | non-uniform: largest element, N = 8 | 0.234375 | 0.234375 | 1 - (7/8)^2 | 0 | 0.2344 |
| 2a | nodes on the interface: max \|flux err\| | 1.1214141×10⁻¹¹ | 0 | exact (broken line) | 1.1×10⁻¹¹\* | 2e-12 (round-off) |
| 2a | nodes on the interface: max L2 | 4.0213409×10⁻¹⁴ | 0 | exact (broken line) | 4.0×10⁻¹⁴\* | 2e-14 (round-off) |
| 2a | cut element: flux error, N = 11 | 0.095703545 | 0.095703545 | elements in series | 5.6×10⁻¹⁴ | +9.570e-2 |
| 2a | cut element: L2, N = 11 | 0.0351354 |  |  |  | 3.514e-2 |
| 2a | cut element: H1, N = 11 | 0.43236105 |  |  |  | 0.4324 |
| 2a | cut element: nodal, N = 11 | 0.086141804 |  |  |  | 8.614e-2 |
| 2a | cut element: flux error, N = 21 | 0.047945407 | 0.047945407 | elements in series | 1.7×10⁻¹³ | +4.795e-2 |
| 2a | cut element: L2, N = 21 | 0.018449071 |  |  |  | 1.845e-2 |
| 2a | cut element: H1, N = 21 | 0.30631766 |  |  |  | 0.3063 |
| 2a | cut element: nodal, N = 21 | 0.04521019 |  |  |  | 4.521e-2 |
| 2a | cut element: flux error, N = 41 | 0.023996181 | 0.023996181 | elements in series | 1.7×10⁻¹⁰ | +2.400e-2 |
| 2a | cut element: L2, N = 41 | 0.009461041 |  |  |  | 9.461e-3 |
| 2a | cut element: H1, N = 41 | 0.21680929 |  |  |  | 0.2168 |
| 2a | cut element: nodal, N = 41 | 0.023179117 |  |  |  | 2.318e-2 |
| 2a | cut element: flux error, N = 81 | 0.012003968 | 0.012003968 | elements in series | 3.7×10⁻¹¹ | +1.200e-2 |
| 2a | cut element: L2, N = 81 | 0.0047918419 |  |  |  | 4.792e-3 |
| 2a | cut element: H1, N = 81 | 0.15338168 |  |  |  | 0.1534 |
| 2a | cut element: nodal, N = 81 | 0.011738387 |  |  |  | 1.174e-2 |
| 2a | flux error, N = 41, with 10 Gauss points | 0.023996181 | 0.023996181 | the 2-point result | 2.0×10⁻¹⁰ | (same) |
| 2b | Robin: u(1), N = 4 | 0.16666667 | 0.16666667 | exact 1/6 | 1.7×10⁻¹⁶ | 0.166666666666667 |
| 2b | Robin: L2, N = 4 | 0.0057054433 |  |  |  | 5.705e-3 |
| 2b | Robin: H1, N = 4 | 0.072168784 |  |  |  | 7.217e-2 |
| 2b | Robin: u(1), N = 8 | 0.16666667 | 0.16666667 | exact 1/6 | 0 | 0.166666666666667 |
| 2b | Robin: L2, N = 8 | 0.0014263608 |  |  |  | 1.426e-3 |
| 2b | Robin: H1, N = 8 | 0.036084392 |  |  |  | 3.608e-2 |
| 2b | Robin: u(1), N = 16 | 0.16666667 | 0.16666667 | exact 1/6 | 0 | 0.166666666666667 |
| 2b | Robin: L2, N = 16 | 0.00035659021 |  |  |  | 3.566e-4 |
| 2b | Robin: H1, N = 16 | 0.018042196 |  |  |  | 1.804e-2 |
| 2b | Robin: u(1), N = 32 | 0.16666667 | 0.16666667 | exact 1/6 | 7.2×10⁻¹⁵ | 0.166666666666667 |
| 2b | Robin: L2, N = 32 | 8.9147552×10⁻⁵ |  |  |  | 8.915e-5 |
| 2b | Robin: H1, N = 32 | 0.009021098 |  |  |  | 9.021e-3 |
| 2b | Robin: nodal error, max over N | 1.5265567×10⁻¹⁵ | 0 | nodal exactness | 1.5×10⁻¹⁵\* | 2e-15 |
| 2c | consistent: lambda/pi^2 - 1, N = 8 | 0.012916129 | 0.012916129 | formula of §9.7 with CN | 7.9×10⁻¹² | +1.292e-2 |
| 2c | consistent: lambda/pi^2 - 1, N = 16 | 0.0032169563 | 0.0032169563 | formula of §9.7 with CN | 2.8×10⁻¹¹ | +3.217e-3 |
| 2c | consistent: lambda/pi^2 - 1, N = 32 | 0.00080352963 | 0.00080352963 | formula of §9.7 with CN | 1.1×10⁻¹⁰ | +8.035e-4 |
| 2c | consistent: lambda/pi^2 - 1, N = 64 | 0.00020089496 | 0.00020089496 | formula of §9.7 with CN | 4.6×10⁻¹⁰ | +2.009e-4 |
| 2c | lumped: lambda/pi^2 - 1, N = 8 | −0.012785091 | −0.012785091 | formula of §9.7 with CN | 4.9×10⁻¹² | -1.279e-2 |
| 2c | lumped: lambda/pi^2 - 1, N = 16 | −0.0032085556 | −0.0032085556 | formula of §9.7 with CN | 7.0×10⁻¹² | -3.209e-3 |
| 2c | lumped: lambda/pi^2 - 1, N = 32 | −0.00080285148 | −0.00080285148 | formula of §9.7 with CN | 6.9×10⁻¹³ | -8.029e-4 |
| 2c | lumped: lambda/pi^2 - 1, N = 64 | −0.00020070036 | −0.00020070036 | formula of §9.7 with CN | 2.0×10⁻¹⁰ | -2.007e-4 |
| 2c | average: lambda/pi^2 - 1, N = 8 | −9.9608236×10⁻⁵ | −9.9608236×10⁻⁵ | formula of §9.7 with CN | 9.3×10⁻¹⁰ | -9.96e-5 |
| 2c | average: lambda/pi^2 - 1, N = 16 | −6.1213797×10⁻⁶ | −6.1213795×10⁻⁶ | formula of §9.7 with CN | 1.9×10⁻⁸ | -6.12e-6 |
| 2c | average: lambda/pi^2 - 1, N = 32 | −3.060427×10⁻⁷ | −3.0604274×10⁻⁷ | formula of §9.7 with CN | 1.5×10⁻⁷ | -3.06e-7 |
| 2c | average: lambda/pi^2 - 1, N = 64 | 5.6980002×10⁻⁸ | 5.6980116×10⁻⁸ | formula of §9.7 with CN | 2.0×10⁻⁶ | +5.7e-8 (CN error) |
| 2c | max \|measured - formula\| lambda | 8.3260283×10⁻⁷ | 0 | CN time error only | 8.3×10⁻⁷\* | 8e-7 |
| 3a | 2D L2, N = 4 | 0.070711368 |  |  |  | 7.071e-2 |
| 3a | 2D L2, N = 8 | 0.017835749 |  |  |  | 1.784e-2 |
| 3a | 2D L2, N = 16 | 0.0044682752 |  |  |  | 4.468e-3 |
| 3a | 2D L2, N = 32 | 0.001117634 |  |  |  | 1.118e-3 |
| 3a | 2D L2, N = 64 | 0.00027944337 |  |  |  | 2.794e-4 |
| 3a | 2D L2, N = 128 | 6.9863011×10⁻⁵ |  |  |  | 6.986e-5 |
| 3a | 2D H1, N = 4 | 1.0559897 |  |  |  | 1.0560 |
| 3a | 2D H1, N = 8 | 0.53360986 |  |  |  | 0.5336 |
| 3a | 2D H1, N = 16 | 0.26751791 |  |  |  | 0.2675 |
| 3a | 2D H1, N = 32 | 0.13384844 |  |  |  | 0.1339 |
| 3a | 2D H1, N = 64 | 0.06693542 |  |  |  | 0.06694 |
| 3a | 2D H1, N = 128 | 0.03346911 |  |  |  | 0.03347 |
| 3a | 2D nodal, N = 4 | 0.014294158 |  |  |  | 1.429e-2 |
| 3a | 2D nodal, N = 8 | 0.0039813791 |  |  |  | 3.981e-3 |
| 3a | 2D nodal, N = 16 | 0.0010079063 |  |  |  | 1.008e-3 |
| 3a | 2D nodal, N = 32 | 0.00025293498 |  |  |  | 2.529e-4 |
| 3a | 2D nodal, N = 64 | 6.3363079×10⁻⁵ |  |  |  | 6.336e-5 |
| 3a | 2D nodal, N = 128 | 1.5845184×10⁻⁵ |  |  |  | 1.585e-5 |
| 3a | dofs, N = 128 | 16641 | 16641 | (N + 1)^2 | 0 | 16641 |
| 3a | 2D L2 slope, N 64 -> 128 | 1.9999552 | 2 | second order | 2.2×10⁻⁵ | 2.000 |
| 3a | 2D H1 slope, N 64 -> 128 | 0.99993965 | 1 | first order | 6.0×10⁻⁵ | 1.000 |
| 3b | max \|b\_i - h^2 f\_i\| / h^2, N = 32 | 0.017870373 |  |  |  | 1.787e-2 |
| 3b | max \|u\_FD - u\_P1\|, interior, N = 32 | 0.00038819896 |  |  |  | 3.882e-4 |
| 3b | nodal error P1, N = 32 | 0.00025293498 |  |  |  | 2.529e-4 |
| 3b | nodal error five-point, N = 32 | 0.00028020547 |  |  |  | 2.802e-4 |
| 3b | \|A u\_FD - h^2 f\|, interior (same A) | 4.0072112×10⁻¹⁵ | 0 | identical matrices | 4.0×10⁻¹⁵\* |  |
| 4a | max dT (K), r = 1 | 4.2976548 |  |  |  | 4.297655 |
| 4a | max dT (K), r = 2 | 4.4088925 |  |  |  | 4.408893 |
| 4a | max dT (K), r = 4 | 4.4546112 |  |  |  | 4.454611 |
| 4a | max dT (K), r = 8 | 4.472911 |  |  |  | 4.472911 |
| 4a | max dT (K), r = 16 | 4.4801952 |  |  |  | 4.480195 |
| 4a | max dT (K), r = 32 | 4.4830805 |  |  |  | 4.483080 |
| 4a | order from the ratio, r = 4 | 1.282791 | 1.3385859 | order of the corner | 4.2×10⁻² | 1.283 |
| 4a | order from the ratio, r = 8 | 1.3209502 | 1.3385859 | order of the corner | 1.3×10⁻² | 1.321 |
| 4a | order from the ratio, r = 16 | 1.3289934 | 1.3385859 | order of the corner | 7.2×10⁻³ | 1.329 |
| 4a | order from the ratio, r = 32 | 1.3360748 | 1.3385859 | order of the corner | 1.9×10⁻³ | 1.336 |
| 4a | order of the corner, k\_Cu/k\_ox = 279 | 1.3385859 | 1.3333333 | perfect conductor: 4/3 | 3.9×10⁻³ |  |
| 4a | dofs, r = 32 | 49601 | 49601 | 257 x 193 nodes | 0 | 49601 |
| 4a | extrapolated max dT (K), p = 4/3 | 4.4849789 | 4.4849674 | p of the corner, 1.3386 | 2.5×10⁻⁶ | 4.48498 |
| 4a | Cu max - min at r = 32 (K) | 0.023005425 |  |  |  | 0.023 |
| 4a | 2D max dT / 1D estimate | 0.45665239 |  |  |  | 46% |
| 4b | \|reaction / heat - 1\|, max over r | 5.3288374×10⁻¹¹ | 0 | hats sum to 1 | 5.3×10⁻¹¹\* | 4e-11 (round-off) |
| 4b | gradient flux error, r = 1 | −0.080117403 |  |  |  | -8.012% |
| 4b | gradient flux error, r = 2 | −0.041021927 |  |  |  | -4.102% |
| 4b | gradient flux error, r = 4 | −0.020704806 |  |  |  | -2.071% |
| 4b | gradient flux error, r = 8 | −0.010391004 |  |  |  | -1.039% |
| 4b | gradient flux error, r = 16 | −0.0052031768 |  |  |  | -0.520% |
| 4b | gradient flux error, r = 32 | −0.0026031121 |  |  |  | -0.260% |
| 4c | low-k: max dT (K), r = 8 | 20.829122 |  |  |  | 20.829 |
| 4c | low-k: max dT (K), r = 16 | 20.863605 |  |  |  | 20.864 |
| 4c | low-k: max dT (K), r = 32 | 20.877314 |  |  |  | 20.877 |
| 4c | low-k: order, r = 32 | 1.3307461 | 1.3344631 | order of the corner | 2.8×10⁻³ | 1.331 |
| 4c | low-k: extrapolated max dT (K) | 20.886334 | 20.886322 | p of the corner, 1.3345 | 5.6×10⁻⁷ | 20.886 |
| 4d | Black factor, SiO2 | 1.1532585 |  |  |  | 1.153 |
| 4d | Black factor, low-k | 1.9426277 |  |  |  | 1.94 |

</details>

## Differences from the course's reference solution

Every number of the course's reference solution that this run computes agrees with it to the digits it gives, except entries at round-off level and three last digits: the average mass matrix of Task 0 is off by −0.00997% at N = 8 (05 prints −0.00996%, the value of Task 2(c), with the time error of CN), the H¹ error of Task 3 at N = 32 is 0.133848 (05 prints 0.1339) and the gradient flux at r = 4 is off by −2.0705% (05 prints −2.071%). Two round-off entries sit at the edge of the assignment's wording (the notebook's last section has the details):

- **Nodes on the interface, N = 80:** the flux error is 1.1×10⁻¹¹ against the assignment's "< 10⁻¹¹" (05 prints 2×10⁻¹² and calls it round-off). The flux κ̄(u₀ − u₁)/h subtracts two numbers that agree to four digits, and the Thomas sweeps cross a hundredfold jump of κ.
- **Robin end, N = 32:** u(1) prints as 0.166666666666665 (1.7×10⁻¹⁵ below 1/6); the nodal error meets the assignment's < 2×10⁻¹⁵.

## Figures

![One-dimensional convergence](work/figures/fig1_fem1d.png)

*Task 1. Left: L² and H¹ errors for u = x sin 3x with the exact load, slopes 2 and 1 (identical to the interpolation errors). Right: the maximum nodal error for the three load rules: second order with h fᵢ, fourth order with two Gauss points, round-off with the exact load.*

![Interfaces and mass matrices](work/figures/fig2_interface_mass.png)

*Task 2. Left: two layers with a node on the interface (N = 10, exact) and with the interface inside an element (N = 11, the slow layer made too conductive). Right: the error of the decay rate of sin πx: consistent and lumped mass matrices err equally in opposite directions at second order, their average at fourth order (the last point is the CN time error).*

![P1 triangles](work/figures/fig3_fem2d.png)

*Task 3. Left: the N = 4 mesh and the stiffness row of the centre node, the five-point stencil. Right: L², H¹ and nodal errors of the manufactured solution, slopes 2, 1 and 2.*

![Joule heating](work/figures/fig4_joule.png)

*Task 4. Left: the temperature rise around the copper line (r = 8, one period): the copper is nearly isothermal and the gradient sits in the SiO₂ below and beside it. Right: the error of the maximum against the extrapolated value falls as h^(4/3), set by the corner (the two finest grids lie on that slope by construction, because the value is extrapolated from them); the gradient flux through the bottom is first order (the reaction is exact).*

## Files

| File | Contents |
|---|---|
| `work/fem1d.py` | one-dimensional linear elements from scratch: Thomas, Gauss rules, assembly, boundary conditions, load rules, errors, mass matrices and CN |
| `work/fem2d.py` | the P1 element matrix formula, the manufactured Poisson problem in scikit-fem, error functionals, the five-point Laplacian |
| `work/joule.py` | the copper line in SiO₂: materials by element, reaction and gradient fluxes, orders, the order set by the corner, Richardson extrapolation, Black's law |
| `work/test_*.py` | 23 tests |
| `work/lab08.ipynb`, `work/lab08.html` | the executed notebook |
| `work/figures/` | the four figures above |

## Run

```bash
conda activate cms
pip install scikit-fem==12.0.2      # listed in environment.yml
cd week08/work
pytest -q
jupyter lab lab08.ipynb     # Run All, well under a minute
```
