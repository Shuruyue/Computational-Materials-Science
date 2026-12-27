# Week 7: finite volumes, conservation, Deal–Grove oxidation and two-step diffusion

Conservation as the starting point. The cell-centred finite-volume method writes "what enters a cell minus what leaves it" for every cell and approximates only the face fluxes, so the total is conserved exactly on any grid, while the scheme that expands (Dc′)′ into Dc″ + D′c′ is just as second order and still drifts. Between two materials the face needs the harmonic mean of the half cells and a grid aligned with the interface; the time lag of a membrane is an exact benchmark for the transient, both for the equation and for the grid. The applications are from silicon processing: Deal–Grove oxidation, checked by solving the transient diffusion of the oxidant in the growing oxide on a grid that moves with it, and a boron predeposition followed by a drive-in, on a stretched grid that needs about 14 times fewer cells than a uniform one for the same maximum error of the profile. The Thomas algorithm and every time loop are written from scratch; no PDE solver is called.

The executed notebook [`work/lab07.ipynb`](work/lab07.ipynb) shows every number and figure; [`work/lab07.html`](work/lab07.html) is the same notebook as a web page.

## Tasks

| Task | What is done | Checked against |
|---|---|---|
| 0 | Three finite-volume cells by hand; harmonic and arithmetic faces; the time lag of one and two layers; Deal–Grove rates at 1000 °C and the stable quadratic root; the two-step boron profile | hand values; 10601/2424 in exact rational arithmetic; brentq on the Deal–Grove equation; the §8.10 integral against an image-method convolution |
| 1 | D = 10^(2x): finite volumes against the non-conservative difference scheme FD-N, steady (N = 10 … 160) and with zero flux at both ends (CN to t = 1) | the exact solution and flux; one flux on every face; the left null vector of the FD-N matrix, which predicts its final value for any Δt |
| 2 | Two layers with D₁/D₂ = 100: harmonic and arithmetic faces, the interface on a face or inside a cell; the time lag from the cumulative outflow | the broken-line exact solution; t_L = 1/6 and 10601/2424; the grid's own time lag Σh_jc_j(1 − c_j)/F_h |
| 3 | Deal–Grove for dry and wet oxidation of (100) and (111) silicon at 900–1200 °C; the two limits; moving-grid finite volumes for the oxidant in the growing oxide; the quasi-steady error as a function of ε = C\*/N₁ | brentq on x² + Ax = B(t + τ); the closed forms at the crossover; backward Euler on the Deal–Grove ODE; the oxygen budget |
| 4 | Boron predeposition (950 °C, 30 min) and drive-in (1100 °C, 60 min) on a stretched and a uniform grid; the junction depth; the drive-in without a Rannacher start | the erfc and its exact cell averages; the dose 2C_s√(D₁t₁/π) and the time integral of the surface flux; dose conservation; the §8.10 integral |

## Key results

- **Conservation is structure, not accuracy.** With D = 10^(2x) the non-conservative scheme is second order and even has the smaller nodal error (6.205×10⁻³ against 2.081×10⁻² at N = 10), but its face fluxes differ by 7.45% of F and, with zero flux at both ends, its total drifts by 5.868×10⁻³ (N = 10, slope 2). The finite-volume method has one flux on every face (spread below 10⁻¹³ of F) and keeps its total to 2.7×10⁻¹², round-off. The drift is predictable: the left null vector of the FD-N matrix gives the final value 1.0058684606, equal to the run to 2.1×10⁻¹⁴ and the same with a time step four times smaller.
- **Interfaces need harmonic faces on aligned grids.** With the interface on a face the harmonic faces reproduce the broken-line solution to 5.05×10⁻¹⁴; arithmetic faces overestimate the flux by 10.629% at N = 10, exactly the 48.52h of resistance they leave out, and an interface inside a cell is first order as well (−8.18% at N = 11).
- **The time lag is exact on the grid.** The numerical time lag equals the grid's own Σh_jc_j(1 − c_j)/F_h to 5.4×10⁻¹⁴ for one layer, so its error is exactly h²/12 (0.1675 at N = 10); for two layers it converges to 10601/2424 = 4.37335 at second order (4.3746392 at N = 80).
- **Deal–Grove, and why the quasi-steady assumption is safe.** After 1 h at 1000 °C the oxide on (100) silicon is 58.07 nm thick in dry oxygen, starting from 25 nm, and 388.4 nm in steam (H₂O), starting from bare silicon; at the crossover A²/(4B) = 1.2950 h both limits are far off (+20.7% and +141%). Solving the transient diffusion in the oxide on a grid that moves with it gives the same first-order time error as backward Euler on the Deal–Grove ODE; after 10 h in dry oxygen the two differ by −9.94×10⁻⁸ μm at every Δt, which is the quasi-steady error: −0.043ε μm for these conditions and any ε up to 10⁻². The oxygen budget closes to 1.79×10⁻¹⁶ μm per step and the grid size does not matter (M = 5 and 80 differ by 1.9×10⁻¹⁰ μm).
- **Two-step diffusion.** The predeposition dose is 3.18167×10¹⁴ cm⁻²; on the stretched grid the numerical dose equals the time integral of the numerical surface flux to 6.05×10⁻¹⁴ and the drive-in conserves it to 7.5×10⁻¹³. The profiles converge at second order. After the drive-in the stretched grid with N = 150 has the maximum error of a uniform grid with N = 2040 (3.00×10⁻⁴; 2.17×10⁻⁴ with N = 2400). The junction lies deeper, where the stretched cells are wide, and there uniform grids are better: the stretched one misses it by 3.8×10⁻³ μm, uniform ones by 5.1×10⁻⁴ μm (N = 150) and 6.2×10⁻⁵ μm (N = 2400). After the drive-in the surface is 7.459×10¹⁸ cm⁻³ and the junction 1.437251 μm (Gauss approximation 1.430991 μm). This holds for a constant intrinsic D, as the assignment asks; at 10²⁰ cm⁻³ the real D of boron is larger, so the numbers verify the method and do not predict a process. Without the Rannacher start of the drive-in the surface value is 5% too high at N = 600 and gets worse as the grid is refined.

## Validation

Each value of this run, next to an independent check where there is one: a closed form or exact formula, an exact fraction, a root found by brentq, the image-method convolution, the left null vector, the grid's time-lag prediction, a conservation identity, or a hand calculation.

| Task | Quantity | This run | Check | Check from | Rel. diff |
|---|---|---|---|---|---|
| 0 | t\_L bilayer (formula of 8.4) | 4.3733498 | 4.3733498 | exact fraction 10601/2424 | 0 |
| 0 | x(1 h) (um) | 0.058074696 | 0.058074696 | brentq on x^2 + Ax = B(t+tau) | 1.2×10⁻¹⁶ |
| 0 | textbook root, s = 1e-17 | 4.1633363×10⁻¹⁷ | 4.3010753×10⁻¹⁷ | the stable root | 3.2×10⁻² |
| 0 | junction after drive-in, exact (um) | 1.437251 | 1.437251 | brentq on the convolution | 0 |
| 0 | c(1.0 um), integral of 8.10 | 9.9508058×10¹⁶ | 9.9508058×10¹⁶ | image convolution | 6.4×10⁻¹⁶ |
| 1a | FV (max - min)/F of faces, max over N | 9.3368114×10⁻¹⁴ | 0 | one flux on every face | 9.3×10⁻¹⁴\* |
| 1a | FD-N flux (max - min)/F, N = 10 | 0.074515943 |  |  |  |
| 1a | FV error slope, N 80 -> 160 | 1.9788645 | 2 | second order | 1.1×10⁻² |
| 1b | FV \|total change\|, max over N | 2.7411406×10⁻¹² | 0 | exact conservation | 2.7×10⁻¹²\* |
| 1b | FD-N total change, N = 10 | 0.0058684606 |  |  |  |
| 1b | FD-N total at t = 1, N = 10 | 1.0058685 | 1.0058685 | left null vector | 2.1×10⁻¹⁴ |
| 1b | N = 10, dt = 2.5e-4: total at t = 1 | 1.0058685 | 1.0058685 | the run with dt = 1e-3 | 2.4×10⁻¹⁴ |
| 2a | harmonic max error, max N = 10..80 | 5.0515148×10⁻¹⁴ | 0 | exact (broken line) | 5.1×10⁻¹⁴\* |
| 2a | arithmetic max error, N = 10 | 0.09471488 | 0.09471488 | rational arithmetic | 6.7×10⁻¹⁵ |
| 2a | arithmetic flux error, N = 10, by hand | 0.10629114 | 0.10629114 | resistance 48.52h missing | 9.3×10⁻¹⁵ |
| 2b | t\_L one layer, N = 10 | 0.1675 | 0.1675 | 1/6 + h^2/12 | 2.3×10⁻¹³ |
| 2b | t\_L two layers, N = 80 | 4.3746392 | 4.3746392 | sum h c (1 - c) / F\_h | 9.5×10⁻¹¹ |
| 2b | two layers: error slope, N 40 -> 80 | 1.9999997 | 2 | second order | 1.7×10⁻⁷ |
| 3a | x(1 h), wet (100) 1000 C (um) | 0.38844915 | 0.38844915 | brentq on x^2 + Ax = B(t+tau) | 1.4×10⁻¹⁶ |
| 3b | x at the crossover (um) | 0.048159977 | 0.048159977 | (sqrt 2 - 1) A/2 | 2.9×10⁻¹⁶ |
| 3c | Deal-Grove x(10 h) (um) | 0.2363565 | 0.2363565 | brentq on x^2 + Ax = B(t+tau) | 1.2×10⁻¹⁶ |
| 3c | FVM error slope, dt 0.0125 -> 0.00625 | 0.99766474 | 1 | first order (BE) | 2.3×10⁻³ |
| 3c | oxygen budget residual, max (um) | 1.7932704×10⁻¹⁶ | 0 | exact balance | 1.8×10⁻¹⁶\* |
| 3c | x(10 h): M = 5 minus M = 80 (um) | 1.9401522×10⁻¹⁰ | 0 | straight profile is exact | 1.9×10⁻¹⁰\* |
| 4a | \|dose / surface-flux integral - 1\|, max | 6.0507155×10⁻¹⁴ | 0 | exact conservation | 6.1×10⁻¹⁴\* |
| 4a | predep. error slope, N 300 -> 600 | 1.9385807 | 2 | second order | 3.1×10⁻² |
| 4b | \|drive-in dose change\|, max over N | 7.5184303×10⁻¹³ | 0 | exact conservation | 7.5×10⁻¹³\* |
| 4b | surface after drive-in, N = 600 | 7.4592825×10¹⁸ | 7.4594264×10¹⁸ | (2 Cs/pi) arctan beta | 1.9×10⁻⁵ |
| 4c | junction depth, N = 600 (um) | 1.4375413 | 1.437251 | brentq on the 8.10 integral | 2.0×10⁻⁴ |
| 4e | no Rannacher: surface, N = 600 | 7.8504509×10¹⁸ | 7.4594264×10¹⁸ | (2 Cs/pi) arctan beta | 5.2×10⁻² |

<details>
<summary>Full summary table (188 rows, as printed at the end of the notebook)</summary>

`05` is the value printed in the course's reference solution (not included in this repository). A `*` in `Rel. diff` means the check value is 0 and the absolute value is shown.

| Task | Quantity | This run | Check | Check from | Rel. diff | 05 |
|---|---|---|---|---|---|---|
| 0 | T\_3/2, three cells | 0.66666667 | 0.66666667 | hand: 1/(0.5 + 1) | 0 | 2/3 |
| 0 | T\_5/2, three cells | 0.33333333 | 0.33333333 | hand: 1/(1 + 2) | 0 | 1/3 |
| 0 | c\_1 after two explicit steps | 0.66 | 0.66 | hand | 0 | 0.66 |
| 0 | c\_2 after two explicit steps | 0.165 | 0.165 | hand | 1.7×10⁻¹⁶ | 0.165 |
| 0 | c\_3 after two explicit steps | 0.01 | 0.01 | hand | 3.5×10⁻¹⁶ | 0.01 |
| 0 | total after two steps - 1 | 0 | 0 | exact conservation | 0\* | 0 |
| 0 | explicit limit of the grid | 1.5 | 1.5 | hand: min(1.5, 2, 3) | 0 | 1.5 |
| 0 | T harmonic, D = (1, 0.01) | 0.01980198 | 0.01980198 | two half cells in series | 0 | 0.0198020 |
| 0 | T arithmetic / T harmonic | 25.5025 | 25.5025 | 0.505 x 50.5 | 0 | 25.5025 |
| 0 | bilayer steady flux | 0.01980198 | 0.01980198 | 1/(0.5/1 + 0.5/0.01) | 0 | 0.0198020 |
| 0 | t\_L bilayer (formula of 8.4) | 4.3733498 | 4.3733498 | exact fraction 10601/2424 | 0 | 4.373350 |
| 0 | t\_L,h single layer, N = 4 | 0.171875 | 0.171875 | 1/6 + h^2/12 | 0 | 0.171875 |
| 0 | kT at 1000 C (eV) | 0.10971158 |  |  |  | 0.1097116 |
| 0 | B, dry, 1000 C (um^2/h) | 0.010438759 |  |  |  | 0.0104388 |
| 0 | B/A, dry (100), 1000 C (um/h) | 0.044890755 |  |  |  | 0.0448908 |
| 0 | A (um) | 0.23253694 |  |  |  | 0.232537 |
| 0 | tau (h) | 0.61678056 |  |  |  | 0.616781 |
| 0 | x(1 h) (um) | 0.058074696 | 0.058074696 | brentq on x^2 + Ax = B(t+tau) | 1.2×10⁻¹⁶ | 0.0580747 |
| 0 | time to 0.1 um (h) | 2.5688179 | 2.5688179 | brentq on x(t) = 0.1 | 1.7×10⁻¹⁶ | 2.56882 |
| 0 | stable root, s = 1e-17 | 4.3010753×10⁻¹⁷ | 4.3010753×10⁻¹⁷ | series s/A - s^2/A^3 | 1.4×10⁻¹⁶ | 4.3011e-17 |
| 0 | textbook root, s = 1e-17 | 4.1633363×10⁻¹⁷ | 4.3010753×10⁻¹⁷ | the stable root | 3.2×10⁻² | 4.1633e-17 (3.2% off) |
| 0 | backward Euler, 0.025 um + 0.1 h | 0.028602771 |  |  |  | 0.0286028 |
| 0 | exact x(0.1 h) from 0.025 um | 0.028647563 | 0.028647563 | brentq on x^2 + Ax = B(t+tau) | 1.2×10⁻¹⁶ | 0.0286476 |
| 0 | eps = C\*/N1 | 2.3111111×10⁻⁶ | 2.3111111×10⁻⁶ | 5.2e16 / 2.25e22 | 0 | 2.31111e-6 |
| 0 | D = B/(2 eps) (um^2/h) | 2258.3853 |  |  |  | 2258.39 |
| 0 | k = 2D/A (um/h) | 19423.885 |  |  |  | 19423.9 |
| 0 | D1 at 950 C (cm^2/s) | 4.4169887×10⁻¹⁵ |  |  |  | 4.41699e-15 |
| 0 | sqrt(D1 t1) (nm) | 28.196772 |  |  |  | 28.1968 |
| 0 | dose Q (cm^-2) | 3.1816651×10¹⁴ | 3.1816651×10¹⁴ | quad of Cs erfc | 0 | 3.18167e14 |
| 0 | predeposition junction (nm) | 176.14035 | 176.14035 | erfcinv | 1.6×10⁻¹⁶ | 176.14 |
| 0 | D2 at 1100 C (cm^2/s) | 1.5938881×10⁻¹³ |  |  |  | 1.59389e-13 |
| 0 | sqrt(D2 t2) (nm) | 239.54117 |  |  |  | 239.541 |
| 0 | beta = sqrt(D1 t1/(D2 t2)) | 0.11771159 |  |  |  | 0.117712 |
| 0 | surface after drive-in, Gauss | 7.4937527×10¹⁸ |  |  |  | 7.49375e18 |
| 0 | surface after drive-in, exact | 7.4594264×10¹⁸ | 7.4594264×10¹⁸ | image convolution at x = 0 | 0 | 7.45943e18 |
| 0 | junction after drive-in, Gauss (um) | 1.4309914 |  |  |  | 1.430991 |
| 0 | junction after drive-in, exact (um) | 1.437251 | 1.437251 | brentq on the convolution | 0 | 1.437251 |
| 0 | c(0.5 um), integral of 8.10 | 2.5350171×10¹⁸ | 2.5350171×10¹⁸ | image convolution | 4.0×10⁻¹⁶ | 2.53502e18 |
| 0 | c(1.0 um), integral of 8.10 | 9.9508058×10¹⁶ | 9.9508058×10¹⁶ | image convolution | 6.4×10⁻¹⁶ | 9.95081e16 |
| 1a | exact flux F | 4.6516871 |  |  |  | 4.651687 |
| 1a | FV max error, N = 10 | 0.020809975 |  |  |  | 2.081e-2 |
| 1a | FV max error, N = 20 | 0.0059335411 |  |  |  | 5.934e-3 |
| 1a | FV max error, N = 40 | 0.0015777819 |  |  |  | 1.578e-3 |
| 1a | FV max error, N = 80 | 0.00040638375 |  |  |  | 4.064e-4 |
| 1a | FV max error, N = 160 | 0.00010309527 |  |  |  | 1.031e-4 |
| 1a | FV flux rel. error, N = 10 | −0.017306066 |  |  |  | -1.731e-2 |
| 1a | FV flux rel. error, N = 20 | −0.0043949483 |  |  |  | -4.395e-3 |
| 1a | FV flux rel. error, N = 40 | −0.0011031 |  |  |  | -1.103e-3 |
| 1a | FV flux rel. error, N = 80 | −0.00027604905 |  |  |  | -2.760e-4 |
| 1a | FV flux rel. error, N = 160 | −6.9029413×10⁻⁵ |  |  |  | -6.903e-5 |
| 1a | FV (max - min)/F of faces, max over N | 9.3368114×10⁻¹⁴ | 0 | one flux on every face | 9.3×10⁻¹⁴\* | &lt; 1e-13 (round-off) |
| 1a | FD-N max error, N = 10 | 0.0062052498 |  |  |  | 6.205e-3 |
| 1a | FD-N max error, N = 20 | 0.0015211796 |  |  |  | 1.521e-3 |
| 1a | FD-N max error, N = 40 | 0.00037846737 |  |  |  | 3.785e-4 |
| 1a | FD-N max error, N = 80 | 9.4527296×10⁻⁵ |  |  |  | 9.453e-5 |
| 1a | FD-N max error, N = 160 | 2.3633051×10⁻⁵ |  |  |  | 2.363e-5 |
| 1a | FD-N flux (max - min)/F, N = 10 | 0.074515943 |  |  |  | 7.452e-2 |
| 1a | FD-N flux (max - min)/F, N = 20 | 0.019411272 |  |  |  | 1.941e-2 |
| 1a | FD-N flux (max - min)/F, N = 40 | 0.0049647483 |  |  |  | 4.965e-3 |
| 1a | FD-N flux (max - min)/F, N = 80 | 0.0012561081 |  |  |  | 1.256e-3 |
| 1a | FD-N flux (max - min)/F, N = 160 | 0.00031595228 |  |  |  | 3.160e-4 |
| 1a | FV error slope, N 80 -> 160 | 1.9788645 | 2 | second order | 1.1×10⁻² | 2 |
| 1a | FD-N error slope, N 80 -> 160 | 1.9999251 | 2 | second order | 3.7×10⁻⁵ | 2 |
| 1b | FV \|total change\|, max over N | 2.7411406×10⁻¹² | 0 | exact conservation | 2.7×10⁻¹²\* | &lt; 1e-10 (round-off) |
| 1b | FD-N total change, N = 10 | 0.0058684606 |  |  |  | 5.8685e-3 |
| 1b | FD-N total change, N = 20 | 0.001592008 |  |  |  | 1.5920e-3 |
| 1b | FD-N total change, N = 40 | 0.00040575514 |  |  |  | 4.0576e-4 |
| 1b | FD-N total change, N = 80 | 0.00010192213 |  |  |  | 1.0192e-4 |
| 1b | FD-N total change, N = 160 | 2.5510712×10⁻⁵ |  |  |  | 2.5511e-5 |
| 1b | FD-N drift slope, N 80 -> 160 | 1.9982922 | 2 | second order | 8.5×10⁻⁴ | 2 |
| 1b | FD-N total at t = 1, N = 10 | 1.0058685 | 1.0058685 | left null vector | 2.1×10⁻¹⁴ | 1.0058684606 |
| 1b | FD-N total at t = 1, N = 20 | 1.001592 | 1.001592 | left null vector | 9.3×10⁻¹⁴ | 1.0015920080 |
| 1b | FD-N total at t = 1, N = 40 | 1.0004058 | 1.0004058 | left null vector | 5.4×10⁻¹¹ | 1.0004057552 |
| 1b | N = 10, dt = 2.5e-4: total at t = 1 | 1.0058685 | 1.0058685 | the run with dt = 1e-3 | 2.4×10⁻¹⁴ | 1.0058684606 |
| 2a | harmonic \|flux error\|, max N = 10..80 | 5.1861293×10⁻¹⁴ | 0 | exact (broken line) | 5.2×10⁻¹⁴\* | &lt; 1e-12 |
| 2a | harmonic max error, max N = 10..80 | 5.0515148×10⁻¹⁴ | 0 | exact (broken line) | 5.1×10⁻¹⁴\* | &lt; 1e-14 |
| 2a | arithmetic flux rel. error, N = 10 | 0.10629114 | 0.10629114 | rational arithmetic | 9.4×10⁻¹⁵ | +1.0629e-1 |
| 2a | arithmetic max error, N = 10 | 0.09471488 | 0.09471488 | rational arithmetic | 6.7×10⁻¹⁵ | 9.472e-2 |
| 2a | arithmetic flux rel. error, N = 20 | 0.050463652 | 0.050463652 | rational arithmetic | 7.1×10⁻¹⁴ | +5.046e-2 |
| 2a | arithmetic max error, N = 20 | 0.047465811 | 0.047465811 | rational arithmetic | 6.1×10⁻¹⁴ | 4.747e-2 |
| 2a | arithmetic flux rel. error, N = 40 | 0.024610849 | 0.024610849 | rational arithmetic | 3.2×10⁻¹³ | +2.461e-2 |
| 2a | arithmetic max error, N = 40 | 0.023757998 | 0.023757998 | rational arithmetic | 3.3×10⁻¹³ | 2.376e-2 |
| 2a | arithmetic flux rel. error, N = 80 | 0.012155842 | 0.012155842 | rational arithmetic | 4.6×10⁻¹² | +1.216e-2 |
| 2a | arithmetic max error, N = 80 | 0.011885043 | 0.011885043 | rational arithmetic | 4.2×10⁻¹² | 1.189e-2 |
| 2a | mid-cell interface flux error, N = 11 | −0.081818182 | −0.081818182 | rational arithmetic | 3.6×10⁻¹⁵ | -8.18e-2 |
| 2a | mid-cell interface max error, N = 11 | 0.081008101 | 0.081008101 | rational arithmetic | 1.2×10⁻¹⁴ | 8.10e-2 |
| 2a | mid-cell interface flux error, N = 21 | −0.044594595 | −0.044594595 | rational arithmetic | 3.0×10⁻¹⁴ | -4.46e-2 |
| 2a | mid-cell interface max error, N = 21 | 0.044153064 | 0.044153064 | rational arithmetic | 3.5×10⁻¹⁴ | 4.42e-2 |
| 2a | mid-cell interface flux error, N = 41 | −0.023349057 | −0.023349057 | rational arithmetic | 2.3×10⁻¹³ | -2.33e-2 |
| 2a | mid-cell interface max error, N = 41 | 0.023117878 | 0.023117878 | rational arithmetic | 1.9×10⁻¹³ | 2.31e-2 |
| 2a | mid-cell interface flux error, N = 81 | −0.011956522 | −0.011956522 | rational arithmetic | 1.5×10⁻¹² | -1.20e-2 |
| 2a | mid-cell interface max error, N = 81 | 0.01183814 | 0.01183814 | rational arithmetic | 1.5×10⁻¹² | 1.18e-2 |
| 2a | arithmetic flux error, N = 10, by hand | 0.10629114 | 0.10629114 | resistance 48.52h missing | 9.3×10⁻¹⁵ | 1.1063 - 1 |
| 2b | t\_L one layer, N = 10 | 0.1675 | 0.1675 | 1/6 + h^2/12 | 2.3×10⁻¹³ | 0.1675000 |
| 2b | t\_L one layer, N = 20 | 0.166875 | 0.166875 | 1/6 + h^2/12 | 2.8×10⁻¹³ | 0.1668750 |
| 2b | t\_L one layer, N = 40 | 0.16671875 | 0.16671875 | 1/6 + h^2/12 | 3.1×10⁻¹³ | 0.1667188 |
| 2b | t\_L one layer, N = 80 | 0.16667969 | 0.16667969 | 1/6 + h^2/12 | 2.7×10⁻¹³ | 0.1666797 |
| 2b | t\_L two layers, N = 10 | 4.4558663 | 4.4558663 | sum h c (1 - c) / F\_h | 9.7×10⁻¹¹ | 4.455866 |
| 2b | t\_L two layers, N = 20 | 4.393979 | 4.393979 | sum h c (1 - c) / F\_h | 9.9×10⁻¹¹ | 4.393979 |
| 2b | t\_L two layers, N = 40 | 4.3785071 | 4.3785071 | sum h c (1 - c) / F\_h | 9.8×10⁻¹¹ | 4.378507 |
| 2b | t\_L two layers, N = 80 | 4.3746392 | 4.3746392 | sum h c (1 - c) / F\_h | 9.5×10⁻¹¹ | 4.374639 |
| 2b | two layers: error slope, N 40 -> 80 | 1.9999997 | 2 | second order | 1.7×10⁻⁷ | 2 |
| 2b | one layer: max \|t\_L - prediction\| | 5.4178884×10⁻¹⁴ | 0 | exact identity | 5.4×10⁻¹⁴\* | 3e-13 |
| 3a | x(1 h), dry (100) 900 C (um) | 0.033340452 | 0.033340452 | brentq on x^2 + Ax = B(t+tau) | 0 | 0.033340 |
| 3a | x(1 h), dry (100) 1000 C (um) | 0.058074696 | 0.058074696 | brentq on x^2 + Ax = B(t+tau) | 1.2×10⁻¹⁶ | 0.058075 |
| 3a | x(1 h), dry (100) 1100 C (um) | 0.11079524 | 0.11079524 | brentq on x^2 + Ax = B(t+tau) | 0 | 0.11080 |
| 3a | x(1 h), dry (100) 1200 C (um) | 0.18473712 | 0.18473712 | brentq on x^2 + Ax = B(t+tau) | 0 | 0.18474 |
| 3a | x(1 h), dry (111) 1000 C (um) | 0.069766666 | 0.069766666 | brentq on x^2 + Ax = B(t+tau) | 0 | 0.069767 |
| 3a | x(1 h), dry (111) 1100 C (um) | 0.1259431 | 0.1259431 | brentq on x^2 + Ax = B(t+tau) | 0 | 0.12594 |
| 3a | x(1 h), wet (100) 1000 C (um) | 0.38844915 | 0.38844915 | brentq on x^2 + Ax = B(t+tau) | 1.4×10⁻¹⁶ | 0.38845 |
| 3a | x(1 h), wet (111) 1200 C (um) | 0.88424293 | 0.88424293 | brentq on x^2 + Ax = B(t+tau) | 1.3×10⁻¹⁶ | 0.88424 |
| 3a | dry (100) 900 C: to 0.1 um (h) | 10.237717 |  |  |  | 10.238 |
| 3a | wet (100) 1000 C: B (um^2/h) | 0.31546326 |  |  |  | 0.31546 |
| 3a | wet (100) 1000 C: B/A (um/h) | 0.74461353 |  |  |  | 0.74461 |
| 3a | wet (100) 1000 C: to 0.1 um (h) | 0.16599727 |  |  |  | 0.16600 |
| 3b | crossover A^2/(4B) (h) | 1.2950157 |  |  |  | 1.2950 |
| 3b | x at the crossover (um) | 0.048159977 | 0.048159977 | (sqrt 2 - 1) A/2 | 2.9×10⁻¹⁶ | 0.048160 |
| 3b | linear approx. - 1 at the crossover | 0.20710678 | 0.20710678 | 1/(2(sqrt 2 - 1)) - 1 | 1.1×10⁻¹⁵ | +20.7% |
| 3b | parabolic approx. - 1 at the crossover | 1.4142136 | 1.4142136 | 1/(sqrt 2 - 1) - 1 | 3.1×10⁻¹⁶ | +141% |
| 3b | linear approx. - 1, t + tau = 0.01 h | 0.0019267661 |  |  |  | +0.19% |
| 3b | parabolic approx. - 1, t + tau = 1000 h | 0.036633625 |  |  |  | +3.66% |
| 3c | Deal-Grove x(10 h) (um) | 0.2363565 | 0.2363565 | brentq on x^2 + Ax = B(t+tau) | 1.2×10⁻¹⁶ | 0.2363565 |
| 3c | FVM error, dt = 0.1 h | −0.00067229787 |  |  |  | -6.723e-4 |
| 3c | FVM error, dt = 0.05 h | −0.00033738704 |  |  |  | -3.374e-4 |
| 3c | FVM error, dt = 0.025 h | −0.00016904281 |  |  |  | -1.690e-4 |
| 3c | FVM error, dt = 0.0125 h | −8.4646334×10⁻⁵ |  |  |  | -8.465e-5 |
| 3c | FVM error, dt = 0.00625 h | −4.239173×10⁻⁵ |  |  |  | -4.239e-5 |
| 3c | BE ODE error, dt = 0.1 h | −0.00067219852 |  |  |  | -6.722e-4 |
| 3c | BE ODE error, dt = 0.05 h | −0.00033728765 |  |  |  | -3.373e-4 |
| 3c | BE ODE error, dt = 0.025 h | −0.00016894339 |  |  |  | -1.689e-4 |
| 3c | BE ODE error, dt = 0.0125 h | −8.4546901×10⁻⁵ |  |  |  | -8.455e-5 |
| 3c | BE ODE error, dt = 0.00625 h | −4.2292291×10⁻⁵ |  |  |  | -4.229e-5 |
| 3c | FVM - ODE, dt = 0.1 h | −9.9346126×10⁻⁸ |  |  |  | -9.935e-8 |
| 3c | FVM - ODE, dt = 0.05 h | −9.9396043×10⁻⁸ |  |  |  | -9.940e-8 |
| 3c | FVM - ODE, dt = 0.025 h | −9.9420699×10⁻⁸ |  |  |  | -9.942e-8 |
| 3c | FVM - ODE, dt = 0.0125 h | −9.943295×10⁻⁸ |  |  |  | -9.943e-8 |
| 3c | FVM - ODE, dt = 0.00625 h | −9.9439052×10⁻⁸ |  |  |  | -9.944e-8 |
| 3c | FVM error slope, dt 0.0125 -> 0.00625 | 0.99766474 | 1 | first order (BE) | 2.3×10⁻³ | 1 |
| 3c | oxygen budget residual, max (um) | 1.7932704×10⁻¹⁶ | 0 | exact balance | 1.8×10⁻¹⁶\* | &lt; 3e-15 |
| 3c | mean iterations, dt = 0.1 h | 7.85 |  |  |  | 7.3 |
| 3c | mean iterations, dt = 0.05 h | 6.895 |  |  |  | 6.4 |
| 3c | mean iterations, dt = 0.025 h | 6.2775 |  |  |  | 5.7 |
| 3c | mean iterations, dt = 0.0125 h | 5.56375 |  |  |  | 5.1 |
| 3c | mean iterations, dt = 0.00625 h | 5.185625 |  |  |  | 4.7 |
| 3c | x(10 h): M = 5 minus M = 80 (um) | 1.9401522×10⁻¹⁰ | 0 | straight profile is exact | 1.9×10⁻¹⁰\* | 1.9e-10 |
| 3d | (x - x\_ODE)/eps, eps = 2.31e-06 | −0.043026513 |  |  |  | -0.04303 |
| 3d | (x - x\_ODE)/eps, eps = 0.0001 | −0.043024768 |  |  |  | -0.04302 |
| 3d | (x - x\_ODE)/eps, eps = 0.001 | −0.0430087 |  |  |  | -0.04301 |
| 3d | (x - x\_ODE)/eps, eps = 0.01 | −0.042848824 |  |  |  | -0.04285 |
| 3d | (x - x\_ODE)/eps, eps = 0.1 | −0.041326896 |  |  |  | -0.04133 |
| 4a | N = 150: smallest cell (nm) | 1.3684797 |  |  |  | 1.3685 |
| 4a | N = 150: largest cell (um) | 0.1195459 |  |  |  | 0.11955 |
| 4a | dose rel. error, N = 75 | −0.0014325954 |  |  |  | -1.4326e-3 |
| 4a | predeposition max error, N = 75 | 0.00088044908 |  |  |  | 8.804e-4 |
| 4a | dose rel. error, N = 150 | −0.00035876285 |  |  |  | -3.5876e-4 |
| 4a | predeposition max error, N = 150 | 0.00022103885 |  |  |  | 2.210e-4 |
| 4a | dose rel. error, N = 300 | −9.0278411×10⁻⁵ |  |  |  | -9.0278e-5 |
| 4a | predeposition max error, N = 300 | 5.5857539×10⁻⁵ |  |  |  | 5.586e-5 |
| 4a | dose rel. error, N = 600 | −2.3154674×10⁻⁵ |  |  |  | -2.3155e-5 |
| 4a | predeposition max error, N = 600 | 1.4571721×10⁻⁵ |  |  |  | 1.457e-5 |
| 4a | predep. error slope, N 300 -> 600 | 1.9385807 | 2 | second order | 3.1×10⁻² | 2 |
| 4a | \|dose / surface-flux integral - 1\|, max | 6.0507155×10⁻¹⁴ | 0 | exact conservation | 6.1×10⁻¹⁴\* | 7e-14 (round-off) |
| 4b | \|drive-in dose change\|, max over N | 7.5184303×10⁻¹³ | 0 | exact conservation | 7.5×10⁻¹³\* | 6e-13 (round-off) |
| 4b | drive-in max error, N = 75 | 0.0011999983 |  |  |  | 1.2000e-3 |
| 4b | drive-in max error, N = 150 | 0.00030024255 |  |  |  | 3.0024e-4 |
| 4b | drive-in max error, N = 300 | 7.5386722×10⁻⁵ |  |  |  | 7.5387e-5 |
| 4b | drive-in max error, N = 600 | 1.9166199×10⁻⁵ |  |  |  | 1.9166e-5 |
| 4b | drive-in error slope, N 300 -> 600 | 1.9757462 | 2 | second order | 1.2×10⁻² | 2 |
| 4b | surface after drive-in, N = 600 | 7.4592825×10¹⁸ | 7.4594264×10¹⁸ | (2 Cs/pi) arctan beta | 1.9×10⁻⁵ | 7.4593e18 |
| 4c | junction depth, N = 75 (um) | 1.452057 | 1.437251 | brentq on the 8.10 integral | 1.0×10⁻² | 1.45206 |
| 4c | junction depth, N = 150 (um) | 1.4410445 | 1.437251 | brentq on the 8.10 integral | 2.6×10⁻³ | 1.44105 |
| 4c | junction depth, N = 300 (um) | 1.4382266 | 1.437251 | brentq on the 8.10 integral | 6.8×10⁻⁴ | 1.43823 |
| 4c | junction depth, N = 600 (um) | 1.4375413 | 1.437251 | brentq on the 8.10 integral | 2.0×10⁻⁴ | 1.43754 |
| 4d | uniform: predep. max error, N = 150 | 0.036149209 |  |  |  | 3.615e-2 |
| 4d | uniform: drive-in max error, N = 150 | 0.062549219 |  |  |  | 6.260e-2 |
| 4d | uniform: junction depth, N = 150 (um) | 1.4367389 | 1.437251 | brentq on the 8.10 integral | 3.6×10⁻⁴ | 1.43674 |
| 4d | uniform: predep. max error, N = 600 | 0.002354305 |  |  |  | 2.354e-3 |
| 4d | uniform: drive-in max error, N = 600 | 0.0034807326 |  |  |  | 3.481e-3 |
| 4d | uniform: junction depth, N = 600 (um) | 1.4373236 | 1.437251 | brentq on the 8.10 integral | 5.1×10⁻⁵ | 1.43732 |
| 4d | uniform: predep. max error, N = 2400 | 0.00014792261 |  |  |  | 1.479e-4 |
| 4d | uniform: drive-in max error, N = 2400 | 0.00021658278 |  |  |  | 2.166e-4 |
| 4d | uniform: junction depth, N = 2400 (um) | 1.4373127 | 1.437251 | brentq on the 8.10 integral | 4.3×10⁻⁵ | 1.43731 |
| 4e | no Rannacher: surface, N = 150 | 7.4944757×10¹⁸ | 7.4594264×10¹⁸ | (2 Cs/pi) arctan beta | 4.7×10⁻³ | 7.4945e18 |
| 4e | no Rannacher: max error, N = 150 | 0.0073728023 |  |  |  | 7.37e-3 |
| 4e | no Rannacher: surface, N = 300 | 7.6622228×10¹⁸ | 7.4594264×10¹⁸ | (2 Cs/pi) arctan beta | 2.7×10⁻² | 7.6622e18 |
| 4e | no Rannacher: max error, N = 300 | 0.027187086 |  |  |  | 2.72e-2 |
| 4e | no Rannacher: surface, N = 600 | 7.8504509×10¹⁸ | 7.4594264×10¹⁸ | (2 Cs/pi) arctan beta | 5.2×10⁻² | 7.8505e18 |
| 4e | no Rannacher: max error, N = 600 | 0.052420302 |  |  |  | 5.24e-2 |

</details>

## Differences from the course's reference solution

Every number of the course's reference solution that this run computes agrees with it to the digits it gives, except entries at round-off level, the iteration counts of Task 3(c) and three values of Tasks 2 and 4. The last section of the notebook gives the details:

- **The moving grid needs a careful tridiagonal solve.** At 25 nm the diffusion conductance of a cell of the oxide is about a hundred times the interface term; added into one diagonal entry the interface term keeps only about 14 digits, and depending on the order of the additions the fixed point on x^{n+1} can miss the assignment's 10⁻¹⁵x (with Δt = 0.05 h it cycled between two values 2.7×10⁻¹⁵x apart). Solving with each row's excess over its off-diagonals computed directly (the geometric conservation law gives it in closed form) makes every step converge and the oxygen budget close to round-off. This run needs about half an iteration per step more than 05 (7.85 against 7.3 at Δt = 0.1 h) with the same converged thickness.
- **Three values.** On the uniform grid with N = 150 the drive-in error is 6.255×10⁻² of the exact surface value, as the assignment defines it, against 6.260×10⁻² in 05, which is the same error divided by the exact value at the centre of the first cell. The junction for N = 150 is 1.4410445 μm, which rounds to 1.44104 against 05's 1.44105, and the largest error of the arithmetic faces with N = 10 is 0.0947149 (exact rational arithmetic) against 9.472×10⁻².
- **The interface cell of an odd N.** (10/21 + 11/21)/2 is 0.49999999999999994 in floating point; a literal x_j ≥ 0.5 puts the middle cell of N = 21 into the fast layer (flux error +4.90% instead of −4.46%). This run allows 10⁻¹² in the comparison.

## Figures

![Conservation](work/figures/fig1_conservation.png)

*Task 1. Left: steady state with D = 10^(2x), N = 20. The finite-volume flux is the same on all 21 faces, 0.44% below the exact flux; the non-conservative scheme's flux runs from 4.68 to 4.59 across the domain. Right: change of the total with zero flux at both ends: the non-conservative scheme drifts at second order, the finite-volume method only by round-off.*

![Interfaces and the time lag](work/figures/fig2_interface.png)

*Task 2. Left: the two-layer steady state with N = 10: harmonic faces fall on the exact broken line, arithmetic faces make the slow layer too permeable. Right: the cumulative outflow of the two-layer membrane (N = 80) becomes parallel to t − t_L.*

![Deal–Grove](work/figures/fig3_dealgrove.png)

*Task 3(a)(b). Left: dry oxidation of (100) silicon from 25 nm at 900–1200 °C. Right: 1000 °C on log–log axes: linear growth (slope 1) below the crossover A²/(4B) = 1.295 h, parabolic growth (slope ½) far above it. Real dry oxides thinner than about 25 nm grow faster than this model.*

![Moving grid](work/figures/fig4_oxidation.png)

*Task 3(c)(d). Left: the error of the moving-grid finite volumes at 10 h lies on top of the error of backward Euler on the Deal–Grove ODE: first order in time, the same time error. Right: their difference, the quasi-steady error, is proportional to ε; for real dry oxidation it is 10⁻⁷ μm.*

![Two-step diffusion](work/figures/fig5_doping.png)

*Task 4. Left: the boron profile after the predeposition (erfc) and after the drive-in (exact two-step solution), with the finite-volume values for N = 150, the Gauss approximation and the junction at 1.437 μm. Right: maximum errors of the profile against the number of cells: second order on both grids; the stretched grid needs about 14 times fewer cells for the same error after the drive-in.*

## Files

| File | Contents |
|---|---|
| `work/fvm.py` | the finite-volume core: Thomas (and its row-excess form for M-matrices), uniform and stretched grids, face transmissibilities, the theta method with a Rannacher start and the time integrals of the boundary fluxes, explicit steps |
| `work/conservation.py` | Task 1: finite volumes and the non-conservative scheme with D = 10^(2x); the left null vector |
| `work/timelag.py` | Task 0 step 2 and Task 2: harmonic and arithmetic faces, two layers, the time lag and its discrete prediction |
| `work/oxidation.py` | Task 0 step 3 and Task 3: Deal–Grove rates and thicknesses, backward Euler on the Deal–Grove ODE, the moving-grid finite volumes |
| `work/doping.py` | Task 0 step 4 and Task 4: predeposition, drive-in, the exact two-step solution, junction depths |
| `work/test_*.py` | 33 tests |
| `work/lab07.ipynb`, `work/lab07.html` | the executed notebook |
| `work/figures/` | the five figures above |

## Run

```bash
conda activate cms
cd week07/work
pytest -q
jupyter lab lab07.ipynb   # Run All, well under a minute
```
