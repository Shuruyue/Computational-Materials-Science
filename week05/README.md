# Week 5: Implicit diffusion (BTCS, Crank–Nicolson), a concentration-dependent D(c), and the Boltzmann–Matano method

FTCS is bound by r = DΔt/Δx² ≤ ½. Taking the second difference at the new time level (BTCS) or averaging the two levels (Crank–Nicolson) removes that limit, at the price of one tridiagonal solve per step with the Thomas algorithm. This week measures what each costs: BTCS is first order in time and never oscillates; CN is second order but multiplies the shortest wave by nearly −1 when r is large, so it needs a start-up with two BTCS half steps (Rannacher). A diffusivity that depends on concentration turns the equation into c_t = (D(c)c_x)_x, solved in face-flux form with Picard iteration and checked against the Boltzmann similarity solution. Running the Boltzmann–Matano method the other way, D(c) is recovered from a profile, including the noise of a simulated chemical analysis. The application is carbon in austenite: Wells and Mehl's diffusion couple, and carburizing times with D(C). The Thomas algorithm and every time loop are written from scratch; no PDE solver is called.

The executed notebook [`work/lab05.ipynb`](work/lab05.ipynb) shows every number and figure; [`work/lab05.html`](work/lab05.html) is the same notebook as a web page.

## Tasks

| Task | What is done | Checked against |
|---|---|---|
| 0 | BTCS and CN by hand (7 points, r = 1 and 10) with Thomas; amplification factors; one grid point with Picard and Newton; the Matano formula on a sampled erfc | Gaussian elimination in exact rational arithmetic and `solve_banded`; the closed forms of g; a `brentq` root and the slope g′(c*) of the iteration map; the derived leading error D(½) = 1 + Δx²/8 |
| 1 | θ method (FTCS, BTCS, CN) on the semi-infinite solid at r = 0.4 and at r = 10, 5, 2.5, with and without Rannacher; corner values; the oscillation; FTCS at r = 10 | erfc; the method-of-lines solution; the eigen-decomposition of the FTCS map |
| 2 | Time error against the method-of-lines solution; Richardson estimates; three refinement paths (r = 0.4, Δt = Δx/2, Δt = Δx); the sawtooth left after N steps | the matrix exponential; slopes 1 and 2; the asymptotic form e^{−T/(Dλ²)}e^{−Δx²/(12λ⁴)} |
| 3 | D(c) = 10^{c−1} diffusion couple with CN + Picard + Rannacher; self-similarity and conservation; lagged, Picard and extrapolated D; Boltzmann–Matano on the profiles; spatial convergence; the non-conservative form | the Boltzmann similarity solution (`solve_bvp`) and its identities; exact conservation and the Matano plane; a fine-step reference |
| 4 | Wells–Mehl D(C) at 925 °C; the 1.0 \| 0.1 wt% couple; layer analysis with σ = 0.01 wt% noise (300 seeds); single-stage and boost–diffuse carburizing with D(C); Boltzmann–Matano on carburized profiles | similarity solutions of the couple and the semi-infinite solid; the slope noise σ/(√2 h); the week 4 superposition time; the input D(C) |

## Key results

- **Hand table to the last digit.** Every row of lecture notes §6.1 and §6.3 is reproduced; Thomas agrees with exact rational elimination to 2×10⁻¹⁶. At r = 10 the first CN step overshoots (c₁ = 1.274498) and the second undershoots (c₁ = 0.522275 < c₂ = 0.639206): the sawtooth from the step at the surface is multiplied by g(π) = −19/21 each step. BTCS multiplies it by 1/41 and stays in [0, 1].
- **Space and time errors apart.** The method of lines, integrated exactly in time, carries only the spatial error, 1.3567×10⁻⁴ at Δx = 0.1. Against it BTCS has slope 1.000 and CN + Rannacher slope 2.000; against erfc CN stops at that spatial error. Richardson estimates match the true time error to 1.0002 (CN + Rannacher, N = 20).
- **Why CN with Δt = λΔx does not converge.** r = λ/Δx grows with refinement, g(π) → −1, and the fraction of the start-up sawtooth left at T tends to e^{−T/(Dλ²)} whatever the grid: 0.36786 for λ = 1 at M = 400, on the predicted e^{−1}e^{−Δx²/12}. Plain CN stays at 9.3×10⁻⁴ (Δt = Δx/2) and 5.7×10⁻² (Δt = Δx); with Rannacher it is second order.
- **D(c): conservation and similarity.** CN + Picard in face-flux form reproduces the similarity solution (8.4×10⁻⁴ at t = 1, Δx = 0.1), conserves the amount to 2.5×10⁻¹³ and keeps the Matano plane at the original interface; c(x = 0) stays at 0.600, not 0.5, because the high side diffuses faster. From a smooth start Picard and extrapolation are second order and lagged coefficients first order; from the step the measured order wanders between 1.4 and 2.2. Writing D(cᵢ)δ²cᵢ instead loses 0.477 of the 10 units of material on the left.
- **Boltzmann–Matano.** On a sampled erfc the error of D(½) is 1 + Δx²/8 (derived and confirmed to 5×10⁻⁷). On the simulated profile the error peaks at +1.8% at c* = 0.1 (low D, profile only 3–4 cells wide) and falls by 4 per halving. With σ = 0.01 wt% of analysis noise the directly differenced D scatters by 20% at mid-range, exactly the predicted slope noise σ/(√2 h), and is useless at the ends; smoothing first removes the bias, leaving a scatter of ±8% in the middle and ±33–35% at the ends.
- **Carburizing with D(C).** A 1.0 mm case at 925 °C takes 6.448 h with D(C), 0.04% from a constant D at 0.70 wt%: the equivalent constant D sits at 0.699 wt%. Week 4's 6.02 h came from a different fit of the same data (7% higher D). Boost–diffuse with D(C) takes 6.9495 h; with constant D the same code matches week 4's superposition solution to 0.2 s. Applied to the two-stage profile, Boltzmann–Matano returns D 7–42% too high: the profile is not a function of x/√t, so the method does not apply.

## Validation

Each value of this run next to an independent check: a closed form or exact formula, exact rational arithmetic, the method-of-lines solution, a similarity solution, a converged run, the week 4 superposition solution, or the input D.

| Task | Quantity | This run | Check | Check from | Rel. diff |
|---|---|---|---|---|---|
| 0 | CN r=10 step 1: c1 | 1.2744977 | 1.274498 | lecture notes §6.3 (6 d.p.) | 2.4×10⁻⁷ |
| 0 | max \|Thomas - exact rational\| | 2.220446×10⁻¹⁶ | 0 | exact | 2.2×10⁻¹⁶\* |
| 0 | Picard error ratio (k = 8) | 0.20248819 | 0.20248821 | g'(c\*) by central diff. | 1.2×10⁻⁷ |
| 0 | Matano D(0.5) on erfc, dx = 0.1 | 1.0012505 | 1.00125 | leading error 1 + dx^2/8 | 4.5×10⁻⁷ |
| 1a | CN (corner Cs) max error, r = 0.4 | 0.00013533405 | 0.00013566746 | method of lines (space only) | 2.5×10⁻³ |
| 1b | CN largest c, dt = 0.1 | 1.2834849 |  |  |  |
| 1b | CN + Rannacher max error, dt = 0.1 | 0.00048673344 |  |  |  |
| 1d | FTCS r = 10, 10 steps: max \|c\| | 1.8957607×10¹⁴ | 1.8957607×10¹⁴ | eigen-decomposition of I + rA | 3.3×10⁻¹⁵ |
| 2a | MOL spatial error, dx = 0.1 | 0.00013566746 |  |  |  |
| 2b | CNR slope N = 320 -> 640 | 2.0000024 | 2 | theory | 1.2×10⁻⁶ |
| 2c | Richardson ratio, CNR N = 20 | 1.0001511 | 1 | true time error | 1.5×10⁻⁴ |
| 2d | dt=dx CN max error, dx = 0.0125 | 0.056783219 |  |  |  |
| 2e | \|g(pi)\|^N, lambda = 1.0, M = 400 | 0.36786028 | 0.36786028 | exp(-1/l^2 - dx^2/(12 l^4)) | 4.9×10⁻⁹ |
| 3a | int\_0^inf f deta | 0.34049106 | 0.34049106 | 2 x (-D f'(0)) | 1.6×10⁻¹⁶ |
| 3b | c(x = 0), t = 1 | 0.60019017 | 0.60007853 | f(0) | 1.9×10⁻⁴ |
| 3c | amount change, t = 1.0 | 2.5224267×10⁻¹³ | 0 | conservation | 2.5×10⁻¹³\* |
| 3d | Picard slope, N = 19 -> 38 | 2.0000133 | 2 | theory | 6.6×10⁻⁶ |
| 3e | error ratio at c\* = 0.1, dx 0.1/0.05 | 4.0287072 | 4 | second order | 7.2×10⁻³ |
| 3g | wrong form: amount change | −0.47743681 |  |  |  |
| 4b | couple: c(x = 0) (wt%) | 0.57135203 | 0.57135195 | f(0) of the Boltzmann ODE | 1.5×10⁻⁷ |
| 4c | 300 direct: std at 0.5 | 0.20114422 | 0.20248344 | sigma/(sqrt2 h \|dc/dx\|) | 6.6×10⁻³ |
| 4d | D(C) time, Cs = 1.00 (h) | 6.4480908 |  |  |  |
| 4d | equivalent constant D: wt% C | 0.69929719 |  |  |  |
| 4e | D(C) two-stage time, dt = 60 s (h) | 6.9495035 | 6.9494921 | dt = 3.75 s run | 1.6×10⁻⁶ |
| 4e | constant 0.12 fit two-stage time (h) | 6.3730034 | 6.3729589 | week 4 superposition | 7.0×10⁻⁶ |
| 4f | two stage: D/input at 0.8 | 1.4212131 |  |  |  |

<details>
<summary>Full summary table (168 rows, as printed at the end of the notebook)</summary>

`05` is the value printed in the course's reference solution (not included in this repository); entries marked (mag.) there are numbers the reference itself calls "order of magnitude". A `*` in `Rel. diff` means the check value is 0 and the absolute value is shown.

| Task | Quantity | This run | Check | Check from | Rel. diff | 05 |
|---|---|---|---|---|---|---|
| 0 | BTCS r=10 step 1: c1 | 0.714875 | 0.714875 | lecture notes §6.1 (6 d.p.) | 3.3×10⁻⁹ | 0.714875 |
| 0 | CN r=10 step 1: c1 | 1.2744977 | 1.274498 | lecture notes §6.3 (6 d.p.) | 2.4×10⁻⁷ | 1.274498 |
| 0 | CN r=10 step 2: c1 | 0.52227522 | 0.522275 | lecture notes §6.3 (6 d.p.) | 4.2×10⁻⁷ | 0.522275 |
| 0 | CN r=10 step 2: c2 | 0.63920641 | 0.639206 | lecture notes §6.3 (6 d.p.) | 6.4×10⁻⁷ | 0.639206 |
| 0 | max \|Thomas - solve\_banded\| | 1.110223×10⁻¹⁶ | 0 | exact | 1.1×10⁻¹⁶\* | 1e-16 (order) |
| 0 | max \|Thomas - exact rational\| | 2.220446×10⁻¹⁶ | 0 | exact | 2.2×10⁻¹⁶\* |  |
| 0 | g\_FTCS(r=10, pi) | −39 | −39 | 1 - 4r | 0 | -39 |
| 0 | g\_BTCS(r=10, pi) | 0.024390244 | 0.024390244 | 1/(1 + 4r) | 0 | 0.024390 |
| 0 | g\_CN(r=10, pi) | −0.9047619 | −0.9047619 | (1 - 2r)/(1 + 2r) | 0 | -0.904762 |
| 0 | g\_BTCS(r=0.4, pi) | 0.38461538 | 0.38461538 | 1/(1 + 4r) | 0 | 0.384615 |
| 0 | g\_CN(r=0.4, pi) | 0.11111111 | 0.11111111 | (1 - 2r)/(1 + 2r) | 3.7×10⁻¹⁶ | 0.111111 |
| 0 | Picard first iterate | 0.22328878 | 0.22328878 | D\_L/(1 + D\_L + D\_R), exact | 0 | 0.22329 |
| 0 | Picard limit | 0.27652793 | 0.27652793 | brentq root | 3.1×10⁻¹³ | 0.2765279349 |
| 0 | Picard iterations to 1e-12 | 18 |  |  |  | 18 |
| 0 | Picard error ratio (k = 8) | 0.20248819 | 0.20248821 | g'(c\*) by central diff. | 1.2×10⁻⁷ | 0.202 |
| 0 | Newton iterations to 1e-12 | 5 |  |  |  | 4 (5th confirms) |
| 0 | Matano D(0.5) on erfc, dx = 0.1 | 1.0012505 | 1.00125 | leading error 1 + dx^2/8 | 4.5×10⁻⁷ | 1.00125 |
| 0 | Matano D(0.1) on erfc, dx = 0.1 | 0.99988103 | 1 | input D = 1 | 1.2×10⁻⁴ | 0.99988 |
| 0 | \|x\_M\| on erfc, dx = 0.1 | 3.3306691×10⁻¹⁶ | 0 | antisymmetry | 3.3×10⁻¹⁶\* | 2e-16 |
| 0 | Matano D(0.5) on erfc, dx = 0.05 | 1.0003125 | 1.0003125 | leading error 1 + dx^2/8 | 2.8×10⁻⁸ | 1.00031 |
| 1a | BTCS max error, r = 0.4 | 0.00059494714 |  |  |  | 5.9495e-4 (x = 1.0, low) |
| 1a | CN (corner Cs) max error, r = 0.4 | 0.00013533405 | 0.00013566746 | method of lines (space only) | 2.5×10⁻³ | 1.3533e-4 (x = 2.7, high) |
| 1a | CN (corner mean) max error, r = 0.4 | 0.00026679937 |  |  |  | 2.6680e-4 (x = 1.1, low) |
| 1a | max \|CN - MOL\|, r = 0.4 | 7.6766512×10⁻⁷ |  |  |  | 7.7e-7 |
| 1b | BTCS max error, dt = 0.1 | 0.013812546 |  |  |  | 1.3813e-2 |
| 1b | CN max error, dt = 0.1 | 0.056285079 |  |  |  | 5.6285e-2 |
| 1b | CN largest c, dt = 0.1 | 1.2834849 |  |  |  | 1.28348 |
| 1b | CN non-monotone steps, dt = 0.1 | 10 |  |  |  | 10 / 10 |
| 1b | CN + Rannacher max error, dt = 0.1 | 0.00048673344 |  |  |  | 4.8673e-4 |
| 1b | BTCS max error, dt = 0.05 | 0.0069266092 |  |  |  | 6.9266e-3 |
| 1b | CN max error, dt = 0.05 | 0.0009320617 |  |  |  | 9.3206e-4 |
| 1b | CN largest c, dt = 0.05 | 1.0733501 |  |  |  | 1.07335 |
| 1b | CN non-monotone steps, dt = 0.05 | 2 |  |  |  | 2 / 20 |
| 1b | CN + Rannacher max error, dt = 0.05 | 0.00012976342 |  |  |  | 1.2976e-4 |
| 1b | BTCS max error, dt = 0.025 | 0.0034826594 |  |  |  | 3.4827e-3 |
| 1b | CN max error, dt = 0.025 | 0.00012263425 |  |  |  | 1.2263e-4 |
| 1b | CN largest c, dt = 0.025 | 1 |  |  |  | 1.00000 |
| 1b | CN non-monotone steps, dt = 0.025 | 0 |  |  |  | 0 / 40 |
| 1b | CN + Rannacher max error, dt = 0.025 | 0.00013064806 |  |  |  | 1.3065e-4 |
| 1c | CN step 1: c1 (r = 10) | 1.2834849 |  |  |  | 1.2835 |
| 1c | CN step 2: c1 (r = 10) | 0.56015872 |  |  |  | 0.5602 |
| 1c | CN step 2: c2 (r = 10) | 0.71895523 |  |  |  | 0.7190 |
| 1c | CN + Rannacher t = 0.2: c1 | 0.88569539 | 0.87436706 | erfc | 1.3×10⁻² | 0.8857 |
| 1d | FTCS r = 10, 10 steps: max \|c\| | 1.8957607×10¹⁴ | 1.8957607×10¹⁴ | eigen-decomposition of I + rA | 3.3×10⁻¹⁵ | 1.9e14 (mag.) |
| 2a | MOL spatial error, dx = 0.1 | 0.00013566746 |  |  |  | 1.3567e-4 (x = 2.7) |
| 2a | max \|MOL eigen - expm\| | 1.9984014×10⁻¹⁴ | 0 | exact | 2.0×10⁻¹⁴\* |  |
| 2a | MOL error ratio dx 0.1/0.05 | 3.9983415 | 4 | second order | 4.1×10⁻⁴ |  |
| 2b | BTCS time error, N = 10 | 0.013766812 |  |  |  | 1.377e-2 |
| 2b | BTCS time error, N = 640 | 0.00021450017 |  |  |  | 2.145e-4 |
| 2b | BTCS slope N = 320 -> 640 | 1.0001578 | 1 | theory | 1.6×10⁻⁴ | 1.000 |
| 2b | CN time error, N = 10 | 0.056273394 |  |  |  | 5.627e-2 |
| 2b | CN time error, N = 640 | 1.1713705×10⁻⁷ |  |  |  | 1.171e-7 |
| 2b | CN slope N = 320 -> 640 | 1.9999957 | 2 | theory | 2.1×10⁻⁶ | 2.000 |
| 2b | CNR time error, N = 10 | 0.00049841899 |  |  |  | 4.984e-4 |
| 2b | CNR time error, N = 640 | 7.9285855×10⁻⁸ |  |  |  | 7.929e-8 |
| 2b | CNR slope N = 320 -> 640 | 2.0000024 | 2 | theory | 1.2×10⁻⁶ | 2.000 |
| 2b | CN time error, N = 40 | 2.997934×10⁻⁵ |  |  |  | 2.998e-5 |
| 2b | CNR time error, N = 20 | 8.1238069×10⁻⁵ |  |  |  | 8.124e-5 |
| 2b | CN vs erfc, N = 640 | 0.00013561659 | 0.00013566746 | MOL spatial error | 3.7×10⁻⁴ | 1.356e-4 |
| 2c | Richardson ratio, CNR N = 10 | 1.3113053 | 1 | true time error | 3.1×10⁻¹ | 1.311 |
| 2c | Richardson ratio, CNR N = 20 | 1.0001511 | 1 | true time error | 1.5×10⁻⁴ | 1.0002 |
| 2c | Richardson ratio, BTCS N = 20 | 1.0010208 | 1 | true time error | 1.0×10⁻³ | 1.0010 |
| 2d | r=0.4 BTCS slope, last pair | 1.9998355 | 2 | theory | 8.2×10⁻⁵ | 2.00 |
| 2d | r=0.4 CN max error, dx = 0.1 | 0.00013533405 |  |  |  | 1.353e-4 |
| 2d | dt=dx/2 BTCS slope, last pair | 1.0012493 | 1 | theory | 1.2×10⁻³ | 1.00 |
| 2d | dt=dx/2 CN max error, dx = 0.0125 | 0.00093308843 |  |  |  | 9.331e-4 |
| 2d | dt=dx/2 CNR max error, dx = 0.2 | 0.00051939942 |  |  |  | 5.194e-4 |
| 2d | dt=dx/2 CNR max error, dx = 0.0125 | 2.0271611×10⁻⁶ |  |  |  | 2.027e-6 |
| 2d | dt=dx/2 CNR slope, last pair | 1.9999611 | 2 | theory | 1.9×10⁻⁵ | 2.00 |
| 2d | dt=dx CN max error, dx = 0.0125 | 0.056783219 |  |  |  | 5.678e-2 |
| 2e | \|g(pi)\|^N, lambda = 0.5, M = 50 | 0.01734153 | 0.017364397 | exp(-1/l^2 - dx^2/(12 l^4)) | 1.3×10⁻³ | 0.017342 |
| 2e | \|g(pi)\|^N, lambda = 0.5, M = 400 | 0.018300376 | 0.018300382 | exp(-1/l^2 - dx^2/(12 l^4)) | 3.1×10⁻⁷ | 0.018300 |
| 2e | \|g(pi)\|^N, lambda = 1.0, M = 50 | 0.36664783 | 0.36665522 | exp(-1/l^2 - dx^2/(12 l^4)) | 2.0×10⁻⁵ | 0.366648 |
| 2e | \|g(pi)\|^N, lambda = 1.0, M = 400 | 0.36786028 | 0.36786028 | exp(-1/l^2 - dx^2/(12 l^4)) | 4.9×10⁻⁹ | 0.367860 |
| 3a | f(0) | 0.60007853 | 0.60007853 | solve\_bvp at tol 1e-10 | 1.3×10⁻¹³ | 0.600079 |
| 3a | f(-1) | 0.86891253 |  |  |  | 0.868913 |
| 3a | f(0.5) | 0.33253269 |  |  |  | 0.332533 |
| 3a | f(1) | 0.063637369 |  |  |  | 0.063637 |
| 3a | -D f'(0) | 0.17024553 |  |  |  | 0.170246 |
| 3a | int\_0^inf f deta | 0.34049106 | 0.34049106 | 2 x (-D f'(0)) | 1.6×10⁻¹⁶ | 0.340491 |
| 3a | \|int eta df\| | 4.6505572×10⁻¹⁷ | 0 | Matano plane at eta = 0 | 4.7×10⁻¹⁷\* | 1e-16 |
| 3b | max error vs similarity, t = 1 | 0.0008402956 |  |  |  | 8.403e-4 (x = 0.7, low) |
| 3b | c(x = 0), t = 1 | 0.60019017 | 0.60007853 | f(0) | 1.9×10⁻⁴ | 0.600190 |
| 3b | Picard mean iterations | 5.7326733 |  |  |  | 5.73 |
| 3b | tridiagonal solves | 579 |  |  |  | 579 |
| 3c | max error vs similarity, t = 0.25 | 0.0028715634 |  |  |  | 2.872e-3 |
| 3c | amount change, t = 0.25 | −1.7763568×10⁻¹⁵ | 0 | conservation | 1.8×10⁻¹⁵\* | 8e-16 |
| 3c | Matano plane x\_M, t = 0.25 | −1.3877788×10⁻¹⁶ | 0 | original interface | 1.4×10⁻¹⁶\* | 1e-15 |
| 3c | c(x = 0), t = 0.25 | 0.60052055 | 0.60007853 | f(0) | 7.4×10⁻⁴ | 0.600521 |
| 3c | max error vs similarity, t = 0.5 | 0.0016129243 |  |  |  | 1.613e-3 |
| 3c | amount change, t = 0.5 | 0 | 0 | conservation | 0\* | 2e-15 |
| 3c | Matano plane x\_M, t = 0.5 | 1.110223×10⁻¹⁶ | 0 | original interface | 1.1×10⁻¹⁶\* | -2e-15 |
| 3c | max error vs similarity, t = 1.0 | 0.0008402956 |  |  |  | 8.403e-4 |
| 3c | amount change, t = 1.0 | 2.5224267×10⁻¹³ | 0 | conservation | 2.5×10⁻¹³\* | 2.5e-13 |
| 3c | Matano plane x\_M, t = 1.0 | 2.5246472×10⁻¹³ | 0 | original interface | 2.5×10⁻¹³\* | 2.5e-13 |
| 3d | lagged error, N = 19 | 0.0023460961 |  |  |  | 2.346e-3 |
| 3d | lagged slope, N = 304 -> 608 | 1.0026178 | 1 | theory | 2.6×10⁻³ | 1.00 |
| 3d | Picard error, N = 19 | 6.1113105×10⁻⁵ |  |  |  | 6.111e-5 |
| 3d | Picard error, N = 608 | 5.9529854×10⁻⁸ |  |  |  | 5.953e-8 |
| 3d | Picard slope, N = 19 -> 38 | 2.0000133 | 2 | theory | 6.6×10⁻⁶ | 2.00 |
| 3d | Picard mean iterations, N = 19 | 7.9473684 |  |  |  | 7.95 |
| 3d | Picard mean iterations, N = 608 | 4.1332237 |  |  |  | 4.13 |
| 3d | extrapolation error, N = 19 | 0.00027812671 |  |  |  | 2.781e-4 |
| 3d | extrapolation error, N = 608 | 2.7387501×10⁻⁷ |  |  |  | 2.739e-7 |
| 3d | extrapolation slope, N = 304 -> 608 | 2.0011961 | 2 | theory | 6.0×10⁻⁴ | 2.00 |
| 3d | step start: slope N = 20 -> 40 | 2.2346394 |  |  |  | 2.23 |
| 3d | step start: slope N = 80 -> 160 | 1.4301228 |  |  |  | 1.43 |
| 3d | step start: slope N = 320 -> 640 | 1.6854724 |  |  |  | 1.68 |
| 3e | D(0.1) rel. error (%), dx = 0.1 | 1.7761046 |  |  |  | +1.78 |
| 3e | max \|rel. error\| c\* >= 0.5 (%), dx = 0.1 | 0.19433126 |  |  |  | 0.19 (&lt; 0.2) |
| 3e | max \|rel. error\| (%), dx = 0.05 | 0.44086218 |  |  |  | 0.44 |
| 3e | max \|rel. error\| (%), dx = 0.025 | 0.10982491 |  |  |  | 0.11 |
| 3e | error ratio at c\* = 0.1, dx 0.1/0.05 | 4.0287072 | 4 | second order | 7.2×10⁻³ |  |
| 3e | exact f sampled: D(0.02) rel. error (%) | −3.0398218 |  |  |  | -3.04 |
| 3e | exact f sampled: D(0.2) rel. error (%) | 1.4520874 |  |  |  | +1.45 |
| 3f | step start: error, dx = 0.025 | 6.1377946×10⁻⁵ |  |  |  | 6.138e-5 |
| 3f | step start: slope dx 0.05 -> 0.025 | 1.9016278 |  |  |  | 1.90 |
| 3f | t0 = 0.05 start: error, dx = 0.025 | 6.9992803×10⁻⁵ |  |  |  | 6.999e-5 |
| 3f | t0 = 0.05 start: slope dx 0.05 -> 0.025 | 2.0021753 | 2 | theory | 1.1×10⁻³ | 2.00 |
| 3g | wrong form: max difference | 0.26452371 |  |  |  | 0.265 (x = 0.2) |
| 3g | wrong form: c(x = 0) | 0.34388441 |  |  |  | 0.344 |
| 3g | wrong form: amount change | −0.47743681 |  |  |  | -0.477 |
| 4a | D(0.1) (m^2/s) | 1.104933×10⁻¹¹ | 1.104933×10⁻¹¹ | 0.076 exp(-Q/RT) | 2.9×10⁻¹⁶ | 1.10493e-11 |
| 4a | D(0.7) (m^2/s) | 1.6283223×10⁻¹¹ |  |  |  | 1.62832e-11 |
| 4a | D(1.0) (m^2/s) | 1.890017×10⁻¹¹ |  |  |  | 1.89002e-11 |
| 4a | D(1.0)/D(0.1) | 1.7105263 | 1.7105263 | 0.13/0.076 | 2.6×10⁻¹⁶ | 1.7105 |
| 4a | wt% C where linear fit = 0.12 fit | 0.83333333 | 0.83333333 | 0.05/0.06 | 0 | 0.8333 |
| 4b | couple: max error vs similarity (wt%) | 5.9435989×10⁻⁶ |  |  |  | 5.94e-6 (x = 1.88 mm) |
| 4b | couple: c(x = 0) (wt%) | 0.57135203 | 0.57135195 | f(0) of the Boltzmann ODE | 1.5×10⁻⁷ | 0.571352 |
| 4b | couple: c(-1 mm) (wt%) | 0.84835949 | 0.84835954 | similarity | 6.6×10⁻⁸ | 0.84836 |
| 4b | couple: c(+1 mm) (wt%) | 0.24991263 | 0.24991352 | similarity | 3.6×10⁻⁶ | 0.24991 |
| 4b | couple: largest r | 2.8350255 |  |  |  | 2.835 |
| 4b | FTCS step limit (s) | 10.581915 |  |  |  | 10.582 |
| 4b | FTCS steps | 3403 |  |  |  | 3403 |
| 4c | no noise: min D/input | 0.99076402 | 1 | input D(C) | 9.2×10⁻³ | 0.991 |
| 4c | no noise: max D/input | 1.0016179 | 1 | input D(C) | 1.6×10⁻³ | 1.002 |
| 4c | seed 2026 direct: D/input at 0.15 | 0.35741143 |  |  |  | 0.357 |
| 4c | seed 2026 smoothed: D/input at 0.15 | 0.5133458 |  |  |  | 0.513 |
| 4c | 300 direct: std at 0.5 | 0.20114422 | 0.20248344 | sigma/(sqrt2 h \|dc/dx\|) | 6.6×10⁻³ | 0.20 |
| 4c | 300 direct: std at 0.95 | 9.8647282 |  |  |  | 9.86 |
| 4c | 300 smoothed: mean at 0.15 | 0.98260982 | 1 | input D(C) | 1.7×10⁻² | 0.983 |
| 4c | 300 smoothed: std at 0.5 | 0.077403025 |  |  |  | 0.077 |
| 4c | 300 smoothed: std at 0.15 | 0.34487304 |  |  |  | 0.345 |
| 4c | 300 smoothed: std at 0.95 | 0.32865127 |  |  |  | 0.329 |
| 4c | pure noise: SG slope noise ratio | 0.18625952 |  |  |  | 0.19 (lecture notes §0.5) |
| 4d | D(C) time, Cs = 1.00 (h) | 6.4480908 |  |  |  | 6.4481 |
| 4d | D(C) time, Cs = 0.80 (h) | 9.4646538 |  |  |  | 9.4647 |
| 4d | D(C) time, Cs = 1.10 (h) | 5.6290158 |  |  |  | 5.6290 |
| 4d | constant 0.12 fit time (h) | 6.0159522 | 6.016 | week 4 (erfc) | 7.9×10⁻⁶ | 6.0160 |
| 4d | constant D(0.7) time (h) | 6.4456631 |  |  |  | 6.4457 |
| 4d | equivalent constant D: wt% C | 0.69929719 |  |  |  | 0.6993 |
| 4d | CN max \|c - similarity\| (wt%) | 3.7276562×10⁻⁶ |  |  |  | 3.73e-6 |
| 4d | CN depth of 0.40 wt% (mm) | 1.000001 | 1 | design depth | 1.0×10⁻⁶ | 1.000001 |
| 4d | CN largest r | 11.336745 |  |  |  | 11.34 |
| 4d | FTCS steps for the same run | 8775 |  |  |  | 8775 |
| 4d | D(C) - D(0.7) profile: largest (wt%) | 0.022541609 |  |  |  | 0.0225 (0.43 mm) |
| 4e | D(C) two-stage time, dt = 60 s (h) | 6.9495035 | 6.9494921 | dt = 3.75 s run | 1.6×10⁻⁶ | 6.94950 |
| 4e | D(C) two-stage time, dt = 15 s (h) | 6.9494914 | 6.9494921 | dt = 3.75 s run | 9.3×10⁻⁸ | 6.94949 |
| 4e | D(C) depth after the boost (mm) | 0.73003877 |  |  |  | 0.7300 |
| 4e | D(C) no half steps, dt = 60 s (h) | 6.949494 | 6.9494921 | dt = 3.75 s run | 2.7×10⁻⁷ | 6.95013 |
| 4e | D(C) no half steps, dt = 15 s (h) | 6.9494909 | 6.9494921 | dt = 3.75 s run | 1.8×10⁻⁷ | 6.94965 |
| 4e | constant D(0.7) two-stage time (h) | 7.0367715 |  |  |  | 7.03677 |
| 4e | constant 0.12 fit two-stage time (h) | 6.3730034 | 6.3729589 | week 4 superposition | 7.0×10⁻⁶ | 6.37300 |
| 4e | no half steps - with, dt = 60 s (s) | −0.034313468 |  |  |  | +2.3 (6.95013 - 6.94950 h) |
| 4e | jump inside step: shift, dt = 60 s (s) | −33.409924 |  |  |  | tens of seconds |
| 4f | single stage: max \|D/input - 1\| | 5.4990692×10⁻⁵ | 0 | input D(C) | 5.5×10⁻⁵\* | 5e-5 |
| 4f | two stage: D/input at 0.25 | 1.0707845 |  |  |  | 1.071 |
| 4f | two stage: D/input at 0.8 | 1.4212131 |  |  |  | 1.421 |

</details>

## Differences from the course's reference solution

Almost every value of the course's reference solution agrees with this run to the digits it gives, including the Picard counts, the 300-seed noise statistics and the two-stage times. The last section of the notebook lists, with numbers, where they differ or where this run adds a check. In short:

- **Boost–diffuse without the half steps after the switch.** The reference (and the lecture notes) give 6.95013 h at Δt = 60 s, 2.3 s above the run with the half steps. Here the two differ by only −0.03 s (−0.56 s at 240 s, falling as Δt²), and both converge to 6.94949 h. The oscillation after the switch is real (c₁ = 0.686, 0.928, 0.738, … around the new surface value 0.80), but it stays in the first few cells and dies out within a few steps. The 2.3 s could not be reproduced with the switching rule the reference prescribes; putting the jump inside the step instead shifts the time by −33 s.
- **Noisy layers.** How to interpolate D at c* when the noisy profile crosses c* more than once is not specified. Dropping layers with a non-negative slope and interpolating the rest sorted by c reproduces every number of the reference. A first-crossing rule gives the same mid-range values but different end values, where the direct D is unusable anyway.
- **Additional derivations and checks:** the leading error 1 + Δx²/8 of the Matano D(½); r = 0.4 at Δx = 0.2 (62.5 steps) run with N = 62; the first extrapolated step without cⁿ⁻¹ taken as one lagged step; Thomas against exact rational elimination; the FTCS blow-up against the eigen-decomposition; the sawtooth fraction against its asymptotic form.

## Figures

![Implicit methods and the CN oscillation](work/figures/fig1_implicit.png)

*Task 1, Δx = 0.1, Δt = 0.1 (r = 10). Left: after one step CN overshoots the surface value (c₁ = 1.28) while BTCS is smooth and low. Middle: after two steps CN has flipped (c₁ = 0.56 < c₂); with Rannacher's two BTCS half steps instead of the first step, CN follows erfc. Right: the amplification factors at r = 10. CN's sawtooth factor tends to −19/21; BTCS damps it to 1/41; exact time integration of the semi-discrete system gives exp(−4r sin²(θ/2)).*

![Convergence](work/figures/fig2_convergence.png)

*Task 2. Left: time error against the method-of-lines solution at Δx = 0.1: BTCS slope 1, CN + Rannacher slope 2 from N = 20, plain CN slope 2 only once the start-up oscillation has decayed (N ≥ 40). The grey line is the spatial error, the floor of any comparison with erfc. Right: refining Δt with Δx. Plain CN does not converge for Δt = Δx/2 or Δt = Δx; CN + Rannacher is second order, BTCS first order.*

![Concentration-dependent diffusion couple](work/figures/fig3_couple.png)

*Task 3, D(c) = 10^(c−1). Left: CN + Picard (points) and the similarity solution (lines) at t = 0.25, 0.5, 1; the high side reaches further and all profiles cross x = 0 at the same 0.600. Middle: against η = x/√t the three times collapse onto f(η). Right: D(c\*) recovered by Boltzmann–Matano from the t = 1 profiles, relative to the input; the error is largest on the low-D side and falls by 4 per halving of Δx. Crosses: the exact profile sampled at Δx = 0.1 (the error of the four steps alone).*

![Carbon in austenite](work/figures/fig4_steel.png)

*Task 4, 925 °C. Top left: the 1.0 \| 0.1 wt% couple after 10 h and the 81 simulated layers with σ = 0.01 wt%; x = 0 carries 0.571 wt%. Top right: D(C) from those layers. Directly differenced (crosses, seed 2026) the values scatter far outside ±10%; after Savitzky–Golay smoothing the mean of 300 noisy analyses lies on the input, with scatter growing toward both ends. Bottom left: single stage at Cₛ = 1.00 wt%; D(C) and a constant D at 0.7 wt% both put 0.40 wt% at 1 mm after 6.45 h, with slightly different shapes. Bottom right: boost–diffuse with D(C), 0.40 wt% at 0.73 mm after the 3 h boost and at 1 mm after 6.95 h.*

## Files

| File | Contents |
|---|---|
| `work/implicit.py` | the Thomas algorithm (with c′, d′ for the hand table, and a version with stored pivots for a constant matrix), `theta_method(M, L, dt, T, theta, cs, c0, corner, rannacher)`, the hand calculation, amplification factors, the sawtooth fraction |
| `work/nonlinear.py` | face-flux CN/BTCS step with Picard, lagged or extrapolated D, runs with Rannacher half steps at any step; one-point Picard and Newton; the Boltzmann similarity solution; Matano plane and Boltzmann–Matano D(c\*); the non-conservative form |
| `work/austenite.py` | Wells–Mehl D(C) at 925 °C, the steel couple, layer analysis with noise and smoothing, case times from the semi-infinite similarity solution, single-stage and boost–diffuse runs |
| `work/test_*.py` | 42 tests |
| `work/lab05.ipynb`, `work/lab05.html` | the executed notebook |
| `work/figures/` | the four figures above |

Uses `week04/work` (the method-of-lines solution, erfc, the 0.12 fit of D and the superposition time) and, through it, `week01/work`.

## Run

```bash
conda activate cms
cd week05/work
pytest -q
jupyter lab lab05.ipynb   # Run All, about a minute
```
