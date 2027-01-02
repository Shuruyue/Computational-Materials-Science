# Week 14: Phase field III — Allen–Cahn, motion by curvature and grain growth

The order parameter of this week is not conserved: φ_t = −L[f′(φ) − κ∇²φ], in Fourier space with the gradient term at the new time. Boundaries then move with a velocity Lκ times their curvature, whatever f is. First the program is checked against its own scheme and against closed forms for the boundary. A shrinking circle gives the syllabus criterion R² = R₀² − 2Lκt; the errors of the time step (17% at Δt = 0.5) and of the finite boundary width (0.4% at R₀ = 20) are both calculated beforehand. Noise runs give the exponent of non-conserved coarsening, and polycrystals with 16 order parameters give ⟨R⟩² ∝ t and the von Neumann–Mullins law. Two things that the plain runs hide are separated here: mergers of grains that share an order parameter, which raise the growth rate by 43%, and the triple junctions, whose effect, calculated without a fit, accounts for most of the remaining deviation; what it leaves comes mainly from grains so small that their corners are only a few grid points apart.

The executed notebook [`work/lab14.ipynb`](work/lab14.ipynb) shows every number and figure; [`work/lab14.html`](work/lab14.html) is the same notebook as a web page. The long runs are kept in [`work/results/`](work/results/) and computed again only when their parameters or the code change.

![Grain maps](work/figures/fig3_grains.png)

*Task 4, seed 1: 700 Voronoi grains on 384 × 384 points and what is left of them. Top: the 16 random colours of the assignment, where grains of one colour merge when they meet. Bottom: the same start without mergers. A grain keeps its colour from panel to panel.*

## Tasks

| Task | What is done | Checked against |
|---|---|---|
| 0 | Hand values: both kinds of dynamics, growth rates, step limits, the free energy of two order parameters, curvature, the integrals of the profile, lifetimes, counting junctions | one step of the program; complex-step derivatives; closed forms; the 700 Voronoi cells |
| 1 | Single modes, the flat interface, the grain boundary for γ = 1, 1.5 and 3 | gⁿ; week 13's Newton solution; √2/3 and the tanh; a boundary-value problem |
| 2 | Shrinking circles: five radii, two models, six Δt, three Δx | R₀² − 2Lκt with the factor 1/(1 + 0.4Δt) and the expansion for a finite width |
| 3 | Coarsening of two phases from noise, 512 × 512 and 1024 × 1024, four seeds each | ½; the theory of Ohta, Jasnow and Kawasaki without free parameters |
| 4 | Polycrystals with 700 and 2800 grains, with and without mergers of grains that share an order parameter; three Δt; a control run with too few colours; isolated grains with three and four sides; the velocities of all corners in two boxes | ⟨A⟩ ∝ t; a run with one order parameter per grain; (π/3)Lκ(n − 6) with the step factor and the calculated effect of the junctions |

## Key results

- **Program verification.** Eight single modes equal gⁿ to a relative 8.3×10⁻¹³ or better. The relaxed interface equals a Newton solution of the same equation to 8×10⁻¹⁶. The grain boundary has σ_gb = √2/3 to ten digits for γ = 1.5 and equals the solution of a boundary-value problem for γ = 1 and 3.
- **R² falls linearly (syllabus criterion).** With Δt = 0.5 the slope is 17% below 2Lκ. That is the time step: 1/(1 + 0.4Δt), derived beforehand, holds for all six time steps tried. What is left at R₀ = 20 is 0.4%, the finite width: the next order of the expansion in 1/R has the coefficient (π² − 6)/6 and predicts 1.00428, measured 1.00436 at Δx = 0.5 and Δt = 0.05.
- **⟨R⟩² ∝ t (syllabus criterion).** The mean grain area ⟨A⟩ = π⟨R⟩² grows linearly, with the 16 colours of the assignment and without mergers (next point). Without them the mean of two boxes with 768 × 768 points and 2800 grains each is 146 + 1.125t over t = 300–1500, and the largest distance of a record from this line is 20. The exponents of ⟨R⟩ are still below ½, 0.290 over t = 100–500 and 0.435 ± 0.014 over 500–1500 (standard error, two seeds), because the offset counts: the lines through t = 100–500 predict 0.419 ± 0.002 for the later window.
- **Mergers make the grains grow too fast.** 10.5 and 11.3% of the grains that disappear after t = 300 in the large boxes with 16 random colours do not shrink away: they touch a grain of the same colour and become one with it. This raises the growth rate by 43%, from 1.125 to 1.607 (less than half of it by the mergers themselves; the other grains also vanish faster, by 21–24%), and brings the exponent of ⟨R⟩ over t = 500–1500 up to 0.543 and 0.516 by coincidence. In the runs without mergers a grain gets another order parameter before it can meet one of its own colour (a known remedy: [Krill and Chen, 2002](https://doi.org/10.1016/S1359-6454%2802%2900084-8)); a run with one order parameter for every grain shows that this does not disturb the growth. With 6 greedy colours nearly half of the losses are mergers, and the mean area grows four to eight times as fast as without them. All this is an artefact of the model, not physics.
- **von Neumann–Mullins.** dA/dt is linear in n − 6 with a slope of 1.02 in the runs of the assignment, between π/3 = 1.047 and π/3/1.1 = 0.952. The step factor holds: slope × (1 + 0.4Δt) changes by less than 1% between Δt = 0.125 and 0.5. What is left is an excess of 7–8% over the step law.
- **The triple junctions** account for this excess to within 2% of dA/dt for the grains with 3, 4 and 5 sides that can be followed over 10 time units. Where three boundaries overlap, a moving pattern dissipates less than three sharp boundaries would. The excess energy of a junction at rest, −0.641σ_gb, gives the effect without a fit: a grain with n sides shrinks faster by bₙ/√A, with b₄ = 0.967; isolated four-sided grains give 0.95–1.07, depending on the runs and the fit. In the large boxes without mergers the mean excess for n = 3, 4 and 5 is 6.6 ± 0.5, 6.7 ± 0.1 and 6.6 ± 0.3% (standard errors), calculated 5.5, 6.6 and 6.7%. The close agreement for n = 5 is an average over a dependence on the size: 11.4 ± 0.3% (calculated 9.7) up to 250 cells and 4.4 ± 0.1% (5.3) above; the formula is only the leading order in 1/√A. Grains with 3 sides below about 150 cells and with 4 sides below about 100 hardly count in these numbers, because a grain is followed only if 80% of it is covered after 10 time units; above 250 cells this rule removes none. For the smaller ones bₙ/√A is too low (see “All shrinking grains” below). As the grains grow the whole slope approaches the step law, from 10% above it at t = 200–500 to 6% at 1000–1500. Grains with 7 to 10 sides grow 9–11% faster than the step law, and the junctions of a regular grain explain only 4.5–4.7% (next point).
- **Why the growing grains are faster still.** A corner belongs to three grains, and a small neighbour that shrinks pulls its corners along, faster than the corners of a regular grain would move. With the velocities of all corners, measured in the large boxes in single time steps so that no grain has to be followed, the same formula gives 8.4 of the 10.4% by which grains with 7 to 10 sides exceed the step law; a regular grain would give 4.7%. Only 11% of their corners touch a grain below 100 cells, but these make up three quarters of the 3.7% between the two calculations. The excess is 29% next to a neighbour below 25 cells, and 5.0% with no neighbour below 200 cells and no remains of a vanished one.
- **What the velocities leave over**, 2.0%, comes from the small neighbours too. The formula is the first order in the velocity and needs corners that are several boundary widths apart. Those of a small grain are fast and close together; it loses area faster than the formula says, as an isolated four-sided grain also does to a smaller extent, and its neighbours gain it. With no neighbour below 200 cells and no remains of a vanished one nothing is left on average (0.0 ± 0.1%). In 71% of the growing grains every corner is more than 4 grid points (1.3 boundary widths) away from the next one and nothing remains of a vanished grain: there the formula gives 6.4 of 6.8%, and it holds grain by grain, with a root mean square deviation of 0.017 instead of 0.113 cells per unit of time.
- **All shrinking grains**, the small ones included, exceed the step law by 25.4, 14.6 and 8.4% (3, 4 and 5 sides). The velocities of the corners give 25.4, 12.1 and 7.0%, regular grains 15.1, 9.5 and 7.0%. The full agreement for three sides is a coincidence of two deviations with opposite signs.
- **Non-conserved coarsening.** L_F grows with an exponent of 0.479 ± 0.038 over t = 100–1000 (four seeds, standard deviation), 0.476 ± 0.019 in a box with four times the area. Lines L_F² = L₀² + Kt through the earlier records, t = 20–100, predict 0.483 for that window, so the offset L₀² explains the difference from ½. The slope K = 35.3 ± 1.6 (standard error, larger box) is 15% above the approximate theory (30.8).

## Validation

Each value, next to an independent check where there is one: the exact factor of the scheme, a Newton solution, a boundary-value problem, a closed form, the expansion for a finite width, the junction theory, a line through earlier records, or a run with one order parameter for every grain. Numbers of grains and exponents of single runs have no check; their scatter between the seeds is in the notebook. In the rows of 4f the check contains the velocities of the corners, measured in the same two states as dA/dt, so they test the formula for the junctions and not the run. The excess of a grain with a given number of sides is larger in 4f than in 4c, because 4c counts only grains that keep their number of sides for 10 time units and can be followed. That leaves out most small ones and those with a neighbour about to vanish.

| Task | Quantity | This run | Check | Check from | Rel. diff |
|---|---|---|---|---|---|
| 0 | explicit dt\_c, f'' = 2, dx = 1.0 | 0.2 | 0.2 | max over a 64 x 64 grid | 0 |
| 0 | int K ds with four corners | 2.0943951 |  |  |  |
| 0 | I2/I1 | 0.4 | 0.4 | 2/5 | 1.4×10⁻¹⁶ |
| 1a | a(10)/a0, mode (0, 0), dt = 0.1 | 13780.612 | 13780.612 | g^n | 8.3×10⁻¹³ |
| 1a | a(10)/a0, mode (6, 8), dt = 0.5 | 1.2745695 | 1.2745695 | g^n | 1.9×10⁻¹⁵ |
| 1a | a(10)/a0, mode (10, 0), dt = 0.5 | 1.2745695 | 1.2745695 | g^n | 2.8×10⁻¹⁵ |
| 1b | max\|phi - tanh\| at t = 2000 | 4.5883583×10⁻⁷ | 4.5883583×10⁻⁷ | Newton (week 13) | 1.8×10⁻⁹ |
| 1b | max\|phi - Newton solution\| | 8.3266727×10⁻¹⁶ | 0 | same equation | 8.3×10⁻¹⁶\* |
| 1c | sigma\_gb, gamma = 1.5 | 0.47140452 | 0.47140452 | closed form | 1.2×10⁻¹⁶ |
| 1c | max\|eta1 - tanh\|, gamma = 1.5 | 4.5187409×10⁻¹³ | 0 | closed form | 4.5×10⁻¹³\* |
| 1c | sigma\_gb, gamma = 1.0 | 0.38748745 | 0.38748745 | boundary-value problem | 1.6×10⁻¹³ |
| 1c | eta1 + eta2 in the centre, gamma = 1.0 | 1.1274481 | 1.1274481 | boundary-value problem | 9.7×10⁻¹⁵ |
| 2a | slope of R^2, R0 = 80 | −1.6661734 | −1.6670482 | step and width corrections | 5.2×10⁻⁴ |
| 2a | slope x 1.2/(-2), R0 = 20 | 1.0040824 | 1.0037202 | width correction | 3.6×10⁻⁴ |
| 2a | slope x 1.2/(-2), R0 = 80 | 0.99970402 | 1.0002289 | width correction | 5.2×10⁻⁴ |
| 2a | slope x 1.2/(-2), R0 = 20, dx = 0.5 | 1.0043404 | 1.0037202 | width correction | 6.2×10⁻⁴ |
| 2a | two order parameters: max\|dR\|, R0 = 80 | 1.4210855×10⁻¹⁴ | 0 | same equation | 1.4×10⁻¹⁴\* |
| 2a | lifetime from the line, R0 = 40 | 960.30669 | 960 | R0^2/2 x 1.2 | 3.2×10⁻⁴ |
| 2b | slope/(-2), dt = 0.5 | 0.83671771 | 0.83641677 | step and width corrections | 3.6×10⁻⁴ |
| 2b | slope/(-2), dt = 0.1 | 0.9656423 | 0.96567944 | step and width corrections | 3.8×10⁻⁵ |
| 2b | slope/(-2), dt = 0.01 | 1.00015 | 1.0002706 | step and width corrections | 1.2×10⁻⁴ |
| 2c | slope, dx = 0.5 | −1.9693247 | −1.9691847 | step and width corrections | 7.1×10⁻⁵ |
| 3 | L\_F(1000), box 1024 | 188.01419 | 175.4116 | OJK theory | 7.2×10⁻² |
| 3 | exponent of L\_F, 100-1000, box 512 | 0.47929285 | 0.48295523 | line through t = 20-100 | 7.6×10⁻³ |
| 3 | exponent of L\_F, 100-1000, box 1024 | 0.47604795 | 0.48275969 | line through t = 20-100 | 1.4×10⁻² |
| 3 | slope of (mean L\_F)^2, box 1024 | 35.228457 | 30.769231 | OJK theory | 1.4×10⁻¹ |
| 4b | slope of &lt;A>, 300-1500, 768, seed 1 | 1.6520101 |  |  |  |
| 4b | no mergers: slope of &lt;A>, 768, seed 1 | 1.1585299 |  |  |  |
| 4b | no mergers: slope of &lt;A>, 768, mean | 1.1247875 |  |  |  |
| 4b | no mergers: exponent 100-500, 768, mean | 0.29014381 |  |  |  |
| 4b | no mergers: exponent 500-1500, 768, mean | 0.43505399 | 0.41869672 | line through t = 100-500 | 3.9×10⁻² |
| 4b | 192 box, colours changed: N(992) | 24 | 24 | one order parameter each | 0 |
| 4c | dA/dt, n = 3 | −2.9657895 | −2.9814602 | step and junctions | 5.3×10⁻³ |
| 4c | dA/dt, n = 4 | −2.0185254 | −2.0203729 | step and junctions | 9.1×10⁻⁴ |
| 4c | dA/dt, n = 5 | −1.0120681 | −1.0143333 | step and junctions | 2.2×10⁻³ |
| 4c | dA/dt, n = 7 | 1.0640795 | 0.99845348 | step and junctions | 6.6×10⁻² |
| 4c | dA/dt over step, n = 5 | 1.0664351 | 1.0669635 | junctions, regular grain | 5.0×10⁻⁴ |
| 4c | dA/dt over step, n = 5, A &lt;= 250 | 1.1141347 | 1.0972555 | junctions, regular grain | 1.5×10⁻² |
| 4c | dA/dt over step, n = 5, A > 250 | 1.0443419 | 1.052933 | junctions, regular grain | 8.2×10⁻³ |
| 4c | dA/dt over step, n = 4, A > 250 | 1.0546582 | 1.0497927 | junctions, regular grain | 4.6×10⁻³ |
| 4c | dA/dt over step, n = 8, A > 250 | 1.0927707 | 1.0455217 | junctions, regular grain | 4.5×10⁻² |
| 4c | slope x (1 + 0.4 dt), dt = 0.125 | 1.1219106 | 1.0471976 | pi/3 | 7.1×10⁻² |
| 4c | slope x (1 + 0.4 dt), dt = 0.5 | 1.1288226 | 1.0471976 | pi/3 | 7.8×10⁻² |
| 4c | n = 4 over step, t = 200-500, 768 | 1.0672659 | 1.0727935 | junctions | 5.2×10⁻³ |
| 4c | n = 4 over step, t = 1000-1500, 768 | 1.0635148 | 1.0589457 | junctions | 4.3×10⁻³ |
| 4d | slope of &lt;A>, 300-1500, seed 1 | 6.9908604 |  |  |  |
| 4e | j = excess energy/sigma\_gb | −0.64142436 | −0.6414247 | gradient term | 5.2×10⁻⁷ |
| 4e | b of four-sided grains, dx = 0.5 | 0.95807281 | 0.96662932 | -4 j/sqrt(3 g) | 8.9×10⁻³ |
| 4e | n = 4, sqrt A = 30: rate, dt = 0.25 | 1.0346517 | 1.0339794 | fit of the dx = 0.5 runs | 6.5×10⁻⁴ |
| 4f | n = 5 over step, single steps | 1.0837235 | 1.069863 | velocities of the corners | 1.3×10⁻² |
| 4f | n = 7-10 over step, single steps | 1.104112 | 1.0837428 | velocities of the corners | 1.9×10⁻² |
| 4f | n = 7-10, corners > 4 apart | 1.0680473 | 1.0640526 | velocities of the corners | 3.8×10⁻³ |

<details>
<summary>Full summary table (218 rows, as printed at the end of the notebook)</summary>

`05` is the value printed in the course's reference solution (not included in this repository). A `*` in `Rel. diff` means the check value is 0 and the absolute value is shown.

| Task | Quantity | This run | Check | Check from | Rel. diff | 05 |
|---|---|---|---|---|---|---|
| 0 | phi\_t, uniform phi = 0.1 | 0.099 | 0.099 | -L f'(phi) | 4.8×10⁻¹⁵ | +0.099 |
| 0 | phi\_t, uniform phi = -0.5 | −0.375 | −0.375 | -L f'(phi) | 8.3×10⁻¹⁵ | -0.375 |
| 0 | R(0) | 1 |  |  |  | 1 |
| 0 | R(0.5) | 0.75 |  |  |  | 0.75 |
| 0 | Cahn-Hilliard R(0.5) | 0.1875 |  |  |  | 0.1875 |
| 0 | explicit dt\_c, f'' = 2, dx = 1.0 | 0.2 | 0.2 | max over a 64 x 64 grid | 0 | 0.2 |
| 0 | explicit dt\_c, f'' = 2, dx = 0.5 | 0.058823529 | 0.058823529 | max over a 64 x 64 grid | 0 | 0.0588 |
| 0 | semi-implicit dt\_c, f'' = 2 | 1 |  |  |  | 1 |
| 0 | g(k = 0) about phi = 1, dt = 1 | −1.000003 | −1 | 1 - dt L f'' | 3.0×10⁻⁶ |  |
| 0 | f at (eta1, eta2) = (0.5, 0.5) | 0.125 |  |  |  | 0.125 |
| 0 | f at (eta1, eta2) = (1, 0) | 0 |  |  |  | 0 |
| 0 | f at (eta1, eta2) = (1, 1) | 1.25 |  |  |  | 1.25 |
| 0 | d2f/d(eta1)^2 at (1, 0) | 2 | 2 | f''(1) of the double well | 0 | 2 |
| 0 | d2f/d(eta2)^2 at (1, 0) | 2 | 2 | f''(1) of the double well | 0 | 2 |
| 0 | int K ds with four corners | 2.0943951 |  |  |  | 2.094 |
| 0 | phi\_r/r at r = R = 20 | −0.035355339 | −0.035355339 | -1/(20 sqrt 2) | 0 | -0.0354 |
| 0 | I1 = int Phi'^2 dx | 0.94280904 | 0.94280904 | 2 sqrt 2/3 | 1.2×10⁻¹⁶ | 0.942809 |
| 0 | I2 = int Phi''^2 dx | 0.37712362 | 0.37712362 | 4 sqrt 2/15 | 0 | 0.377124 |
| 0 | I2/I1 | 0.4 | 0.4 | 2/5 | 1.4×10⁻¹⁶ | 0.4 |
| 0 | lifetime, R0 = 40 | 800 |  |  |  | 800 |
| 0 | boundaries of the 700 Voronoi cells | 2082 | 2100 | 3F | 8.6×10⁻³ |  |
| 1a | a(10)/a0, mode (0, 0), dt = 0.1 | 13780.612 | 13780.612 | g^n | 8.3×10⁻¹³ | 1.37806e4 |
| 1a | a(10)/a0, mode (3, 4), dt = 0.1 | 1274.1298 | 1274.1298 | g^n | 6.6×10⁻¹⁵ | 1274.13 |
| 1a | a(10)/a0, mode (6, 8), dt = 0.1 | 1.3900965 | 1.3900965 | g^n | 1.4×10⁻¹⁴ | 1.3900964850 |
| 1a | a(10)/a0, mode (10, 0), dt = 0.1 | 1.3900965 | 1.3900965 | g^n | 1.4×10⁻¹⁴ | 1.3900964850 |
| 1a | a(10)/a0, mode (0, 0), dt = 0.5 | 3325.2567 | 3325.2567 | g^n | 3.0×10⁻¹⁴ | 3325.26 |
| 1a | a(10)/a0, mode (3, 4), dt = 0.5 | 341.78586 | 341.78586 | g^n | 1.7×10⁻¹⁶ | 341.786 |
| 1a | a(10)/a0, mode (6, 8), dt = 0.5 | 1.2745695 | 1.2745695 | g^n | 1.9×10⁻¹⁵ | 1.2745695431 |
| 1a | a(10)/a0, mode (10, 0), dt = 0.5 | 1.2745695 | 1.2745695 | g^n | 2.8×10⁻¹⁵ | 1.2745695431 |
| 1b | max\|phi - tanh\| at t = 2000 | 4.5883583×10⁻⁷ | 4.5883583×10⁻⁷ | Newton (week 13) | 1.8×10⁻⁹ | 4.588e-7 |
| 1b | F - 2 sigma | −3.240449×10⁻⁹ | −3.240449×10⁻⁹ | Newton (week 13) | 0 | -3.240e-9 |
| 1b | mean phi | −2.4980018×10⁻¹⁷ | 0 | symmetry | 2.5×10⁻¹⁷\* | 0 |
| 1b | max\|phi - Newton solution\| | 8.3266727×10⁻¹⁶ | 0 | same equation | 8.3×10⁻¹⁶\* |  |
| 1c | sigma\_gb, gamma = 1.5 | 0.47140452 | 0.47140452 | closed form | 1.2×10⁻¹⁶ | 0.471405 |
| 1c | eta1 + eta2 in the centre, gamma = 1.5 | 1 | 1 | closed form | 1.1×10⁻¹⁶ | 1.0000 |
| 1c | 10-90 % width, gamma = 1.5 | 3.1073448 | 3.1073448 | closed form | 1.1×10⁻¹⁵ | 3.1165 |
| 1c | max\|eta1 - tanh\|, gamma = 1.5 | 4.5187409×10⁻¹³ | 0 | closed form | 4.5×10⁻¹³\* | 6.6e-4 |
| 1c | sigma\_gb, gamma = 1.0 | 0.38748745 | 0.38748745 | boundary-value problem | 1.6×10⁻¹³ | 0.387487 |
| 1c | eta1 + eta2 in the centre, gamma = 1.0 | 1.1274481 | 1.1274481 | boundary-value problem | 9.7×10⁻¹⁵ | 1.1251 |
| 1c | 10-90 % width, gamma = 1.0 | 3.7929565 | 3.7929565 | boundary-value problem | 3.2×10⁻¹³ | 3.8019 |
| 1c | sigma\_gb, gamma = 3.0 | 0.57167588 | 0.57167588 | boundary-value problem | 3.7×10⁻¹⁴ | 0.571676 |
| 1c | eta1 + eta2 in the centre, gamma = 3.0 | 0.82228725 | 0.82228725 | boundary-value problem | 1.1×10⁻¹⁴ | 0.8289 |
| 1c | 10-90 % width, gamma = 3.0 | 2.5805768 | 2.5805768 | boundary-value problem | 3.6×10⁻¹³ | 2.5940 |
| 2a | slope of R^2, R0 = 10 | −1.6978665 | −1.6928671 | step and width corrections | 3.0×10⁻³ | -1.69794 |
| 2a | slope x 1.2/(-2), R0 = 10 | 1.0187199 | 1.0157203 | width correction | 3.0×10⁻³ | 1.01876 |
| 2a | two order parameters: max\|dR\|, R0 = 10 | 4.1744386×10⁻¹⁴ | 0 | same equation | 4.2×10⁻¹⁴\* |  |
| 2a | slope of R^2, R0 = 20 | −1.6734707 | −1.6728669 | step and width corrections | 3.6×10⁻⁴ | -1.67349 |
| 2a | slope x 1.2/(-2), R0 = 20 | 1.0040824 | 1.0037202 | width correction | 3.6×10⁻⁴ | 1.00410 |
| 2a | two order parameters: max\|dR\|, R0 = 20 | 2.8421709×10⁻¹⁴ | 0 | same equation | 2.8×10⁻¹⁴\* |  |
| 2a | slope of R^2, R0 = 40 | −1.6678704 | −1.6681965 | step and width corrections | 2.0×10⁻⁴ | -1.66788 |
| 2a | slope x 1.2/(-2), R0 = 40 | 1.0007223 | 1.0009179 | width correction | 2.0×10⁻⁴ | 1.00073 |
| 2a | two order parameters: max\|dR\|, R0 = 40 | 2.1316282×10⁻¹⁴ | 0 | same equation | 2.1×10⁻¹⁴\* |  |
| 2a | slope of R^2, R0 = 60 | −1.6667127 | −1.6673453 | step and width corrections | 3.8×10⁻⁴ | -1.66672 |
| 2a | slope x 1.2/(-2), R0 = 60 | 1.0000276 | 1.0004072 | width correction | 3.8×10⁻⁴ | 1.00003 |
| 2a | two order parameters: max\|dR\|, R0 = 60 | 1.4210855×10⁻¹⁴ | 0 | same equation | 1.4×10⁻¹⁴\* |  |
| 2a | slope of R^2, R0 = 80 | −1.6661734 | −1.6670482 | step and width corrections | 5.2×10⁻⁴ | -1.66618 |
| 2a | slope x 1.2/(-2), R0 = 80 | 0.99970402 | 1.0002289 | width correction | 5.2×10⁻⁴ | 0.99971 |
| 2a | two order parameters: max\|dR\|, R0 = 80 | 1.4210855×10⁻¹⁴ | 0 | same equation | 1.4×10⁻¹⁴\* |  |
| 2a | slope x 1.2/(-2), R0 = 20, dx = 0.5 | 1.0043404 | 1.0037202 | width correction | 6.2×10⁻⁴ |  |
| 2a | slope x 1.2/(-2), R0 = 40, dx = 0.5 | 1.0010653 | 1.0009179 | width correction | 1.5×10⁻⁴ |  |
| 2a | slope x 1.2/(-2), R0 = 60, dx = 0.5 | 1.0004722 | 1.0004072 | width correction | 6.5×10⁻⁵ |  |
| 2a | lifetime from the line, R0 = 40 | 960.30669 | 960 | R0^2/2 x 1.2 | 3.2×10⁻⁴ | 960 |
| 2b | slope/(-2), dt = 0.5 | 0.83671771 | 0.83641677 | step and width corrections | 3.6×10⁻⁴ | 0.83672 |
| 2b | slope/(-2), dt = 0.25 | 0.91312386 | 0.91300294 | step and width corrections | 1.3×10⁻⁴ | 0.91313 |
| 2b | slope/(-2), dt = 0.1 | 0.9656423 | 0.96567944 | step and width corrections | 3.8×10⁻⁵ | 0.96565 |
| 2b | slope/(-2), dt = 0.05 | 0.98450694 | 0.98459237 | step and width corrections | 8.7×10⁻⁵ | 0.98452 |
| 2b | slope/(-2), dt = 0.02 | 0.99621925 | 0.99633257 | step and width corrections | 1.1×10⁻⁴ | 0.99623 |
| 2b | slope/(-2), dt = 0.01 | 1.00015 | 1.0002706 | step and width corrections | 1.2×10⁻⁴ | 1.00016 |
| 2c | slope, dx = 1.0 | −1.9690139 | −1.9691847 | step and width corrections | 8.7×10⁻⁵ | -1.96904 |
| 2c | slope, dx = 0.5 | −1.9693247 | −1.9691847 | step and width corrections | 7.1×10⁻⁵ | -1.96932 |
| 2c | slope, dx = 0.25 | −1.9693247 | −1.9691847 | step and width corrections | 7.1×10⁻⁵ | -1.96932 |
| 3 | L\_F(10), box 512 | 24.133682 |  |  |  | 24.1 |
| 3 | L\_F(30), box 512 | 38.012795 |  |  |  | 38.0 |
| 3 | L\_F(100), box 512 | 63.021767 | 55.47002 | OJK theory | 1.4×10⁻¹ | 63.0 |
| 3 | L\_F(300), box 512 | 104.68871 | 96.076892 | OJK theory | 9.0×10⁻² | 104.7 |
| 3 | L\_F(1000), box 512 | 185.66196 | 175.4116 | OJK theory | 5.8×10⁻² | 185.7 |
| 3 | exponent of L\_F, 30-300, box 512 | 0.43634583 |  |  |  | 0.436 +- 0.028 |
| 3 | exponent of L\_F, 100-1000, box 512 | 0.47929285 | 0.48295523 | line through t = 20-100 | 7.6×10⁻³ | 0.479 +- 0.038 |
| 3 | exponent of L\_F, 30-1000, box 512 | 0.45779424 |  |  |  | 0.458 +- 0.022 |
| 3 | slope of (mean L\_F)^2, box 512 | 34.981734 | 30.769231 | OJK theory | 1.4×10⁻¹ | 35.0 |
| 3 | L\_F(10), box 1024 | 24.314911 |  |  |  |  |
| 3 | L\_F(30), box 1024 | 38.379726 |  |  |  |  |
| 3 | L\_F(100), box 1024 | 63.530972 | 55.47002 | OJK theory | 1.5×10⁻¹ |  |
| 3 | L\_F(300), box 1024 | 105.05585 | 96.076892 | OJK theory | 9.3×10⁻² |  |
| 3 | L\_F(1000), box 1024 | 188.01419 | 175.4116 | OJK theory | 7.2×10⁻² |  |
| 3 | exponent of L\_F, 30-300, box 1024 | 0.43723615 |  |  |  |  |
| 3 | exponent of L\_F, 100-1000, box 1024 | 0.47604795 | 0.48275969 | line through t = 20-100 | 1.4×10⁻² |  |
| 3 | exponent of L\_F, 30-1000, box 1024 | 0.45684241 |  |  |  |  |
| 3 | slope of (mean L\_F)^2, box 1024 | 35.228457 | 30.769231 | OJK theory | 1.4×10⁻¹ |  |
| 3 | mean phi at t = 1000, seed 1 | −0.06534232 |  |  |  | -0.065 |
| 3 | mean phi at t = 1000, seed 2 | −0.032401686 |  |  |  | -0.032 |
| 3 | mean phi at t = 1000, seed 3 | −0.2024356 |  |  |  | -0.202 |
| 3 | mean phi at t = 1000, seed 4 | −0.076045647 |  |  |  | -0.076 |
| 4b | grains at t = 2, seed 1 | 700 |  |  |  | 700 |
| 4b | &lt;A> at t = 2, seed 1 | 210.65143 |  |  |  | 210.7 |
| 4b | grains at t = 52, seed 1 | 612 |  |  |  | 610 |
| 4b | &lt;A> at t = 52, seed 1 | 240.94118 |  |  |  | 241.7 |
| 4b | grains at t = 102, seed 1 | 518 |  |  |  | 516 |
| 4b | &lt;A> at t = 102, seed 1 | 284.66409 |  |  |  | 285.8 |
| 4b | grains at t = 302, seed 1 | 291 |  |  |  | 296 |
| 4b | &lt;A> at t = 302, seed 1 | 506.72165 |  |  |  | 498.2 |
| 4b | grains at t = 502, seed 1 | 195 |  |  |  | 202 |
| 4b | &lt;A> at t = 502, seed 1 | 756.18462 |  |  |  | 730.0 |
| 4b | grains at t = 1002, seed 1 | 105 |  |  |  | 99 |
| 4b | &lt;A> at t = 1002, seed 1 | 1404.3429 |  |  |  | 1489.5 |
| 4b | grains at t = 1492, seed 1 | 70 |  |  |  | 57 |
| 4b | &lt;A> at t = 1492, seed 1 | 2106.5143 |  |  |  | 2586.9 |
| 4b | grains at t = 2, seed 2 | 701 |  |  |  | 700 |
| 4b | &lt;A> at t = 2, seed 2 | 210.35093 |  |  |  | 210.7 |
| 4b | grains at t = 52, seed 2 | 610 |  |  |  | 610 |
| 4b | &lt;A> at t = 52, seed 2 | 241.73115 |  |  |  | 241.7 |
| 4b | grains at t = 102, seed 2 | 516 |  |  |  | 514 |
| 4b | &lt;A> at t = 102, seed 2 | 285.76744 |  |  |  | 286.9 |
| 4b | grains at t = 302, seed 2 | 291 |  |  |  | 286 |
| 4b | &lt;A> at t = 302, seed 2 | 506.72165 |  |  |  | 515.6 |
| 4b | grains at t = 502, seed 2 | 200 |  |  |  | 205 |
| 4b | &lt;A> at t = 502, seed 2 | 737.28 |  |  |  | 719.3 |
| 4b | grains at t = 1002, seed 2 | 94 |  |  |  | 96 |
| 4b | &lt;A> at t = 1002, seed 2 | 1568.6809 |  |  |  | 1536.0 |
| 4b | grains at t = 1492, seed 2 | 57 |  |  |  | 56 |
| 4b | &lt;A> at t = 1492, seed 2 | 2586.9474 |  |  |  | 2633.1 |
| 4b | slope of &lt;A>, 100-1500, 384, seed 1 | 1.2712879 |  |  |  | 1.487 |
| 4b | slope of &lt;A>, 300-1500, 384, seed 1 | 1.2766826 |  |  |  | 1.554 |
| 4b | slope of &lt;A>, 500-1500, 384, seed 1 | 1.2643712 |  |  |  | 1.616 |
| 4b | exponent of &lt;R>, 100-500, 384, seed 1 | 0.31885265 |  |  |  | 0.310 |
| 4b | exponent of &lt;R>, 500-1500, 384, seed 1 | 0.44335502 |  |  |  | 0.529 |
| 4b | slope of &lt;A>, 100-1500, 384, seed 2 | 1.696809 |  |  |  | 1.772 |
| 4b | slope of &lt;A>, 300-1500, 384, seed 2 | 1.8209061 |  |  |  | 1.933 |
| 4b | slope of &lt;A>, 500-1500, 384, seed 2 | 1.9580482 |  |  |  | 2.133 |
| 4b | exponent of &lt;R>, 100-500, 384, seed 2 | 0.30738166 |  |  |  | 0.301 |
| 4b | exponent of &lt;R>, 500-1500, 384, seed 2 | 0.61260331 |  |  |  | 0.656 |
| 4b | slope of &lt;A>, 300-1500, 768, seed 1 | 1.6520101 |  |  |  |  |
| 4b | exponent of &lt;R>, 100-500, 768, seed 1 | 0.31059176 |  |  |  |  |
| 4b | exponent of &lt;R>, 500-1500, 768, seed 1 | 0.54257336 |  |  |  |  |
| 4b | slope of &lt;A>, 300-1500, 768, seed 2 | 1.5612062 |  |  |  |  |
| 4b | exponent of &lt;R>, 100-500, 768, seed 2 | 0.31519549 |  |  |  |  |
| 4b | exponent of &lt;R>, 500-1500, 768, seed 2 | 0.51595952 |  |  |  |  |
| 4b | no mergers: slope of &lt;A>, 384, seed 1 | 0.89473242 |  |  |  |  |
| 4b | no mergers: exponent 500-1500, 384, s. 1 | 0.35349452 |  |  |  |  |
| 4b | no mergers: slope of &lt;A>, 384, seed 2 | 1.2425869 |  |  |  |  |
| 4b | no mergers: exponent 500-1500, 384, s. 2 | 0.50524659 |  |  |  |  |
| 4b | no mergers: slope of &lt;A>, 768, seed 1 | 1.1585299 |  |  |  |  |
| 4b | no mergers: exponent 500-1500, 768, s. 1 | 0.44853871 |  |  |  |  |
| 4b | no mergers: slope of &lt;A>, 768, seed 2 | 1.091045 |  |  |  |  |
| 4b | no mergers: exponent 500-1500, 768, s. 2 | 0.42139808 |  |  |  |  |
| 4b | no mergers: slope of &lt;A>, 768, mean | 1.1247875 |  |  |  |  |
| 4b | no mergers: exponent 100-500, 768, mean | 0.29014381 |  |  |  |  |
| 4b | no mergers: exponent 500-1500, 768, mean | 0.43505399 | 0.41869672 | line through t = 100-500 | 3.9×10⁻² |  |
| 4b | 192 box, colours changed: F(992) | 781.09443 | 781.09078 | one order parameter each | 4.7×10⁻⁶ |  |
| 4b | 192 box, colours changed: N(992) | 24 | 24 | one order parameter each | 0 |  |
| 4c | dA/dt, n = 3 | −2.9657895 | −2.9814602 | step and junctions | 5.3×10⁻³ | -2.944 |
| 4c | dA/dt, n = 4 | −2.0185254 | −2.0203729 | step and junctions | 9.1×10⁻⁴ | -2.013 |
| 4c | dA/dt, n = 5 | −1.0120681 | −1.0143333 | step and junctions | 2.2×10⁻³ | -1.007 |
| 4c | dA/dt, n = 6 | 0.030626821 |  |  |  | +0.035 |
| 4c | dA/dt, n = 7 | 1.0640795 | 0.99845348 | step and junctions | 6.6×10⁻² | +1.062 |
| 4c | dA/dt, n = 8 | 2.0699847 | 1.9924074 | step and junctions | 3.9×10⁻² | +2.091 |
| 4c | dA/dt, n = 9 | 3.0654344 | 2.9769311 | step and junctions | 3.0×10⁻² | +3.091 |
| 4c | dA/dt, n = 10 | 4.1161435 | 3.9635907 | step and junctions | 3.8×10⁻² | +4.078 |
| 4c | dA/dt, n = 11 | 5.0268041 | 4.9227261 | step and junctions | 2.1×10⁻² | +5.037 |
| 4c | dA/dt, n = 12 | 5.9958904 | 5.9161312 | step and junctions | 1.3×10⁻² | +6.018 |
| 4c | slope against n - 6, seed 1 | 1.0217792 | 0.95199777 | (pi/3)/1.1 | 7.3×10⁻² | 1.013 |
| 4c | merged pairs, t >= 200, seed 1 | 19 |  |  |  | 35 |
| 4c | slope against n - 6, seed 2 | 1.0163499 | 0.95199777 | (pi/3)/1.1 | 6.8×10⁻² | 1.030 |
| 4c | merged pairs, t >= 200, seed 2 | 23 |  |  |  | 31 |
| 4c | slope x (1 + 0.4 dt), dt = 0.125 | 1.1219106 | 1.0471976 | pi/3 | 7.1×10⁻² |  |
| 4c | slope x (1 + 0.4 dt), dt = 0.25 | 1.1239572 | 1.0471976 | pi/3 | 7.3×10⁻² |  |
| 4c | slope x (1 + 0.4 dt), dt = 0.5 | 1.1288226 | 1.0471976 | pi/3 | 7.8×10⁻² |  |
| 4c | slope vs n - 6, 768, seeds 1 + 2 | 1.0219479 | 0.95199777 | (pi/3)/1.1 | 7.3×10⁻² |  |
| 4c | slope vs n - 6, 768, 1 + 2, no mergers | 1.0310924 | 0.95199777 | (pi/3)/1.1 | 8.3×10⁻² |  |
| 4c | slope x 1.1/(pi/3), t = 200-500, 768 | 1.1020047 |  |  |  |  |
| 4c | n = 4 over step, t = 200-500, 768 | 1.0672659 | 1.0727935 | junctions | 5.2×10⁻³ |  |
| 4c | slope x 1.1/(pi/3), t = 500-1000, 768 | 1.0777699 |  |  |  |  |
| 4c | n = 4 over step, t = 500-1000, 768 | 1.0676657 | 1.0647685 | junctions | 2.7×10⁻³ |  |
| 4c | slope x 1.1/(pi/3), t = 1000-1500, 768 | 1.0630199 |  |  |  |  |
| 4c | n = 4 over step, t = 1000-1500, 768 | 1.0635148 | 1.0589457 | junctions | 4.3×10⁻³ |  |
| 4c | dA/dt over step, n = 3 | 1.0664571 | 1.0546692 | junctions, regular grain | 1.1×10⁻² |  |
| 4c | dA/dt over step, n = 3, A &lt;= 250 | 1.0622456 | 1.0584054 | junctions, regular grain | 3.6×10⁻³ |  |
| 4c | dA/dt over step, n = 4 | 1.0665137 | 1.0656552 | junctions, regular grain | 8.1×10⁻⁴ |  |
| 4c | dA/dt over step, n = 4, A &lt;= 250 | 1.0761473 | 1.0785448 | junctions, regular grain | 2.2×10⁻³ |  |
| 4c | dA/dt over step, n = 4, A > 250 | 1.0546582 | 1.0497927 | junctions, regular grain | 4.6×10⁻³ |  |
| 4c | dA/dt over step, n = 5 | 1.0664351 | 1.0669635 | junctions, regular grain | 5.0×10⁻⁴ |  |
| 4c | dA/dt over step, n = 5, A &lt;= 250 | 1.1141347 | 1.0972555 | junctions, regular grain | 1.5×10⁻² |  |
| 4c | dA/dt over step, n = 5, A > 250 | 1.0443419 | 1.052933 | junctions, regular grain | 8.2×10⁻³ |  |
| 4c | dA/dt over step, n = 7 | 1.1077958 | 1.047248 | junctions, regular grain | 5.8×10⁻² |  |
| 4c | dA/dt over step, n = 7, A > 250 | 1.1077174 | 1.0471965 | junctions, regular grain | 5.8×10⁻² |  |
| 4c | dA/dt over step, n = 8 | 1.0927707 | 1.0455217 | junctions, regular grain | 4.5×10⁻² |  |
| 4c | dA/dt over step, n = 8, A > 250 | 1.0927707 | 1.0455217 | junctions, regular grain | 4.5×10⁻² |  |
| 4c | dA/dt over step, n = 9 | 1.0881361 | 1.0451455 | junctions, regular grain | 4.1×10⁻² |  |
| 4c | dA/dt over step, n = 9, A > 250 | 1.0881361 | 1.0451455 | junctions, regular grain | 4.1×10⁻² |  |
| 4c | dA/dt over step, n = 10 | 1.0939384 | 1.04536 | junctions, regular grain | 4.6×10⁻² |  |
| 4c | dA/dt over step, n = 10, A > 250 | 1.0939384 | 1.04536 | junctions, regular grain | 4.6×10⁻² |  |
| 4d | colours used, seed 1 | 6 |  |  |  | 6 |
| 4d | grains at t = 2, seed 1 | 661 |  |  |  | 669 |
| 4d | grains at t = 1492, seed 1 | 15 |  |  |  | 12 |
| 4d | slope of &lt;A>, 300-1500, seed 1 | 6.9908604 |  |  |  | 10.4 |
| 4d | exponent of &lt;R>, 100-1500, seed 1 | 0.61540334 |  |  |  | 0.727 |
| 4d | slope against n - 6, seed 1 | 1.132528 |  |  |  | 1.240 |
| 4d | colours used, seed 2 | 6 |  |  |  | 5 |
| 4d | grains at t = 2, seed 2 | 662 |  |  |  | 663 |
| 4d | grains at t = 1492, seed 2 | 19 |  |  |  | 11 |
| 4d | slope of &lt;A>, 300-1500, seed 2 | 4.9832656 |  |  |  | 11.8 |
| 4d | exponent of &lt;R>, 100-1500, seed 2 | 0.58345269 |  |  |  | 0.770 |
| 4d | slope against n - 6, seed 2 | 1.1302654 |  |  |  | 1.365 |
| 4e | j = excess energy/sigma\_gb | −0.64142436 | −0.6414247 | gradient term | 5.2×10⁻⁷ |  |
| 4e | b of four-sided grains, dx = 0.5 | 0.95807281 | 0.96662932 | -4 j/sqrt(3 g) | 8.9×10⁻³ |  |
| 4e | n = 4, sqrt A = 30: rate, dt = 0.125 | 1.034565 | 1.0339794 | fit of the dx = 0.5 runs | 5.7×10⁻⁴ |  |
| 4e | n = 4, sqrt A = 30: rate, dt = 0.25 | 1.0346517 | 1.0339794 | fit of the dx = 0.5 runs | 6.5×10⁻⁴ |  |
| 4e | n = 4, sqrt A = 30: rate, dt = 0.5 | 1.0348172 | 1.0339794 | fit of the dx = 0.5 runs | 8.1×10⁻⁴ |  |
| 4e | n = 3, sqrt A = 20.3: rate | 1.0410412 | 1.0377684 | 1 + b/sqrt A | 3.2×10⁻³ |  |
| 4f | n = 3 over step, single steps | 1.2540779 | 1.2537375 | velocities of the corners | 2.7×10⁻⁴ |  |
| 4f | n = 4 over step, single steps | 1.1460456 | 1.1209474 | velocities of the corners | 2.2×10⁻² |  |
| 4f | n = 5 over step, single steps | 1.0837235 | 1.069863 | velocities of the corners | 1.3×10⁻² |  |
| 4f | n = 7 over step, single steps | 1.112772 | 1.0887702 | velocities of the corners | 2.2×10⁻² |  |
| 4f | n = 8 over step, single steps | 1.0985041 | 1.0799001 | velocities of the corners | 1.7×10⁻² |  |
| 4f | n = 9 over step, single steps | 1.0966954 | 1.0790343 | velocities of the corners | 1.6×10⁻² |  |
| 4f | n = 10 over step, single steps | 1.1047466 | 1.089203 | velocities of the corners | 1.4×10⁻² |  |
| 4f | n = 7-10 over step, single steps | 1.104112 | 1.0837428 | velocities of the corners | 1.9×10⁻² |  |
| 4f | n = 7-10, corners > 4 apart | 1.0680473 | 1.0640526 | velocities of the corners | 3.8×10⁻³ |  |

</details>

## Differences from the course's reference solution

The deterministic values and the two-phase runs agree with the course's reference solution to the digits it prints, except for the points below; the polycrystals start with other colours and agree within the scatter. Details are in the notebook's last section.

- **Mergers.** The reference solution counts them and shows what they do with greedy colours. That they also raise the growth rate with 16 random colours, by 43%, is not in it.
- **The 7% of the von Neumann slope** is left open in the reference solution, which names the triple junctions as the first of three possible reasons. Here their effect is calculated, and it accounts for the excess of the grains with 3–5 sides that are large enough to be followed to within 2% of dA/dt and, with the measured velocities of the corners, for 8.4 of the 10.4% of those with 7–10 sides; the step factor, which the reference solution doubts for polycrystals, holds.
- **The 0.03% at R₀ = 60 and 80** that it takes for noise of the fit is the grid spacing Δx = 1.
- **Its circles are centred between grid points**, these on a grid point; that changes the fifth digit of the slopes.
- **η₁ + η₂ in the centre of the boundary** is 1.1274 for γ = 1 and 0.8223 for γ = 3; its 1.1251 and 0.8289 belong to the nearest grid point.
- **The exponent below ½ in Task 3.** Of its two reasons, the early transient and the box, only the first is confirmed: the offset L₀² of the early records predicts the exponent, and a box with four times the area gives the same exponent within the scatter.
- **The control run with greedy colours** starts from another order among grains with equally many neighbours: 661 and 662 grains at t = 2 with 6 colours each, instead of 669 and 663 with 6 and 5. The artefact is the same but less extreme (exponents 0.615 and 0.583 instead of 0.727 and 0.770).

## Figures

![Circle](work/figures/fig1_circle.png)

*Task 2. (a) R² against time for four circles with two order parameters and Δt = 0.5; dashed: R₀² − 2Lκt/1.2. (b) The slope against the time step; the crosses include the correction for the finite width. (c) What is left after the step factor, with the expansion. The grid spacing Δx = 1 lowers the points at large R₀; the one for R₀ = 80 is negative (−3.0×10⁻⁴) and cannot be shown on this axis.*

![Coarsening](work/figures/fig2_coarsening.png)

*Task 3, seed 1 at t = 10, 100 and 1000, and L_F for the Allen–Cahn and the Cahn–Hilliard equation. The non-conserved pattern is coarse from the start, because the longest waves grow fastest.*

![Grain growth](work/figures/fig4_graingrowth.png)

*Task 4. (a) Mean grain area (solid) with the 16 colours of the assignment (thin: 384 boxes; red: 768 boxes) and without mergers (black, with the line through t = 300–1500, dashed); dotted: number of grains in the 384 boxes. (b) dA/dt against the number of sides, both seeds of the 384 box.*

![Junctions](work/figures/fig5_junctions.png)

*Task 4(e). The rate dA/dt over the sharp law with the step factor, against 1/√A. Black: calculated from the energy of a junction at rest. Blue and red lines: isolated grains, two grid spacings and several sizes. Symbols: polycrystals with their standard errors; green: the large boxes without mergers at t = 200–500, 500–1000 and 1000–1500 (for n = 3 only 17, 42 and 48 entries).*

![Corners](work/figures/fig6_corners.png)

*Task 4(f). The excess of dA/dt over the sharp law with the step factor. Grains with 7 to 10 sides in the large boxes without mergers, (a) against the area of their smallest neighbour and (b) against the smallest distance from one of their corners to the next corner; the last point stands for all larger values. (c) An isolated grain with 4 sides while it shrinks. Black solid lines: calculated with the measured velocities of the corners; dotted: for a regular grain of the same size. Grains that hold remains of a vanished neighbour are not shown in (a) and (b). Nothing is fitted.*

## Files

| File | Contents |
|---|---|
| `work/allen_cahn.py` | free energies and forces for one and for p order parameters, the semi-implicit step, the energy, the linear theory |
| `work/single_grains.py`, `work/run_circles.py` | the circle and the flat grain boundary; the 21 stored circles |
| `work/finite_width.py` | the corrections for the finite boundary width: circle and triple junction |
| `work/corner_motion.py`, `work/run_corners.py` | the velocities of the corners and what they add to dA/dt; the 4 stored runs for it |
| `work/grains.py` | Voronoi cells, colours, periodic labels, sides, tracking, new colours during a run |
| `work/growth_runs.py`, `work/run_growth.py` | one long run with its records; the 34 stored long runs |
| `work/growth_statistics.py` | dA/dt by the number of sides and with the part of the corners, local rates, the theory of two-phase coarsening |
| `work/results/` | the records of the stored runs |
| `work/test_*.py` | 52 tests |
| `work/lab14.ipynb`, `work/lab14.html` | the executed notebook |
| `work/figures/` | the six figures above |

The Fourier grid, the noise, the store of long runs, the fits and the Cahn–Hilliard runs shown for comparison come from [`week13/work`](../week13/work/).

## Run

```bash
conda activate cms
cd week14/work
pytest -q
jupyter lab lab14.ipynb      # Run All, under a minute with results/ in place
python run_circles.py        # only the circles that are missing; all take about 2 min with 8 processes
python run_growth.py         # only the long runs that are missing; all take about an hour with 6 processes
python run_corners.py        # the same for Task 4(f); all take about 45 minutes
```

`run_growth.py` also writes the fields of Figure 2 and the grain maps of Figure 3 to `work/data/`, which is not in the repository; without them the notebook leaves out those panels. `run_corners.py` keeps the values of every grain and every corner there, which the notebook does not need. After a change of the figures only the notebook has to run again.
