# Computational Materials Science

[![CI](https://github.com/Shuruyue/Computational-Materials-Science/actions/workflows/ci.yml/badge.svg)](https://github.com/Shuruyue/Computational-Materials-Science/actions/workflows/ci.yml)
![Python 3.12](https://img.shields.io/badge/python-3.12-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

**[Interactive page](https://shuruyue.github.io/Computational-Materials-Science/web/numerical-methods.html)**: recompute the core experiments of weeks 1–4 in the browser, from quadrature errors against their exact formulas and the V-shaped error of finite differences to forward Euler exploding on a stiff problem and explicit diffusion breaking down just above r = ½. The error always does what theory says: Simpson's rule falls from order 4 to 1.5 for √x, the central difference bottoms out at 3.8×10⁻¹³ near h = 5.6×10⁻⁶ before round-off takes over, forward Euler at hλ = −2.05 amplifies its truncation error to 10³⁷, and FTCS at r = 0.51 passes an error of 1 after 187 steps while r = 1/6 with the right starting value reaches fourth order.

[![The interactive page: the V-shaped error of finite differences](web/numerical-methods.png)](https://shuruyue.github.io/Computational-Materials-Science/web/numerical-methods.html)

Weekly programming assignments for a course in computational materials science. Each week a numerical method is written as tested code and shown to be correct against theory (**verification**: exact error formulas, closed forms, exact discrete solutions, high-precision reruns), then applied to a materials problem and compared with experiment or literature data (**validation**).

Python 3 with NumPy, SciPy and Matplotlib. The core algorithms (quadrature and difference rules, linear solvers, time stepping, finite volumes and 1D finite elements, convex hull and common tangent) are written from scratch, and library solvers are what they are compared with. SciPy supplies special functions, scalar root finding and minimization, reference quadrature and the solution of small nonlinear systems, such as the Pb–Sn eutectic of week 11. Two packages do more, as the assignments ask: scikit-fem assembles and solves the 2D finite elements of weeks 8 and 9, and pycalphad computes the Cu–Mg phase diagram of week 11.

## Weeks

| Week | Topic | Key results |
|---|---|---|
| [week01](week01/) | Convergence of numerical quadrature; Debye heat capacity of Cu | Observed orders 2.000 / 4.000 for the trapezoid / Simpson rules; the error for √x matches its exact error formula to a relative 10⁻⁹, and for e^{cos x} down to round-off; with the electronic heat capacity included, C_p of Cu at 298 K is only −0.6% from experiment |
| [week02](week02/) | The V-shaped error of finite differences and the optimal step; bulk modulus of Cu | Every finite-difference error equals the exact truncation series plus round-off, and the round-off stays inside the textbook bound; the complex step has no round-off arm (zero error for h ≤ 10⁻⁸ in this run); the optimal step for the Debye U(T), 3×10⁻⁴ K, is set by its characteristic scale of 63.5 K; B of Cu is 139.63 GPa, and with 10⁻⁵ eV of noise in the energy the best strain is about 1.2% |
| [week03](week03/) | Tridiagonal and conjugate-gradient solvers; explicit vs implicit time stepping; the stiff Robertson reaction | The Thomas solution of 1D Poisson matches the exact discrete error formula, with the round-off minimum at h ≈ 1.5×10⁻⁵; CG iterations grow ∝ m (about 3(m + 1)), and error/h² is predicted to 5 digits by the error equation; a 40-digit rerun shows that the 10³⁷ of forward Euler is amplified truncation error, not round-off; the Robertson reference solution matches the literature to 10 digits, and BDF at default tolerances reports success while returning y₁ = −2×10⁶ |
| [week04](week04/) | Explicit diffusion (FTCS) and its stability limit; carburizing of steel | With the corner c₀⁰ = Cₛ the numerical solution is the exact one half a step later, which keeps FTCS second order even at r = 1/6; with the mean corner the slope is 4.000; r = 0.51 blows up after 187 steps, and the measured growth converges to the von Neumann factor of the fixed-end grid; as r → 0 the error approaches that of the method of lines solved exactly in time; a 1.0 mm case at 925 °C takes 6.02 h, and the boost–diffuse run matches the superposition solution within one step (6.373 h) |
| [week05](week05/) | Implicit diffusion (BTCS, Crank–Nicolson); concentration-dependent D(c) and the Boltzmann–Matano method; carbon in austenite | Against the method-of-lines solution BTCS has slope 1.000 and CN with a Rannacher start 2.000; plain CN with Δt ∝ Δx does not converge, because the start-up sawtooth left at T tends to e^{−T/(Dλ²)} on every grid; CN + Picard in face-flux form conserves the amount to 10⁻¹³ and matches the Boltzmann similarity solution; Boltzmann–Matano recovers D(c) to 0.1% at Δx = 0.025 but scatters by 20% with 0.01 wt% of analysis noise; with D(C) a 1.0 mm case at 925 °C takes 6.448 h, 0.04% from a constant D at 0.7 wt% |
| [week06](week06/) | ADI in two dimensions; ghost-point boundaries; convection–diffusion and the numerical diffusion of upwinding; quenching and solidification | A manufactured solution that is exact in space measures ADI's time order alone (2.001); a one-sided Robin boundary makes the whole solution first order and 84 times worse than a ghost point; a 50 mm steel bar quenched in oil reaches 550 °C at the centre after 51.0 s; central differences oscillate for cell Péclet numbers above 2, and upwinding adds exactly (uΔx/2)(1 − C) of diffusion, measured from the variance to round-off; the solidification boundary layer matches the Smith–Tiller–Rutter solution at second order |
| [week07](week07/) | Finite volumes and conservation; material interfaces and the time lag; Deal–Grove oxidation on a moving grid; two-step boron diffusion on a stretched grid | The non-conservative form Dc″ + D′c′ is second order and still drifts by 5.868×10⁻³ of the total (N = 10), exactly as its left null vector predicts, while finite volumes keep the total to 2.7×10⁻¹²; harmonic faces are exact with the interface on a face, arithmetic ones overestimate the flux by 10.63%; the numerical time lag equals the grid's own Σh_jc_j(1 − c_j)/F_h, so its one-layer error is exactly h²/12; after 10 h of dry oxidation at 1000 °C a moving grid in the growing oxide differs by −0.043ε μm (10⁻⁷ μm) from the Deal–Grove equation solved with the same time steps, which is the quasi-steady error; after the drive-in, with constant D, the junction is at 1.437251 μm, and in the maximum error of the profile 150 stretched cells equal 2040 uniform ones |
| [week08](week08/) | Finite elements: weak form, assembly, convergence orders; interfaces, Robin ends and mass matrices; P1 triangles in scikit-fem; Joule heating of a copper line | With the load integrated exactly, 1D linear elements are exact at the nodes and their L² and H¹ errors equal those of interpolation (slopes 2 and 1); two Gauss points leave h⁴ at the nodes and the finite-difference load h fᵢ leaves h²; consistent and lumped mass matrices err by +1.29% and −1.28% at N = 8 and their average by −0.010%; P1 triangles on a structured mesh give the five-point Laplacian, so the two methods differ only in the right-hand side; the copper line heats by 4.485 K (46% of the 1D estimate), with the order set by the corner of the copper (4/3 for a perfect conductor, 1.3386 here), and the reaction at the bottom equals the generated heat to round-off |
| [week09](week09/) | Practical check I, both options: reaction–diffusion in a CVD trench (Thiele modulus, a 2D finite-element check, filling and the void); boron drive-in under a growing oxide (moving interface with segregation, a similarity solution, the complete process) | The trench profile converges at order 1.99 to the cosh solution and the moving-interface scheme at order 2.00 to the similarity solution, both conserving to round-off; the 2D sidewall differs from the 1D model by the first-order estimate; the void fraction converges at first order to the value of a second solver, while the closing time depends on the threshold; under 1 h of dry oxidation at 1100 °C, starting from 25 nm of boron-free oxide as the assignment sets it, the oxide takes 64% of the boron and the junction is 21.7 nm shallower than in N₂ |
| [week10](week10/) | Statistical mechanics checks; the regular solution, chemical potentials and the spinodal; the common tangent by convex hull and Newton; asymmetric solutions; InGaN and Au–Ni | Stirling's error is predicted by the next term of the series to a ratio 1.000000 at N = 10⁶, and the heat capacity equals the energy variance; the tangent intercepts equal RT ln(xγ) to 10⁻¹² J/mol and T_c = Ω/2R; the convex hull is only good to one sampling step, and Newton started from it converges quadratically to machine precision; an asymmetric term L₁ = −5 kJ/mol raises T_c by 139 K, located three ways to 10⁻⁸; for InGaN T_c = 1231 °C and x = 0.25 lies inside the spinodal at growth temperature; Au–Ni fitted to its critical point alone dissolves far too much Ni in Au at low temperature |
| [week11](week11/) | CALPHAD: Gibbs energies written from TDB files, Redlich–Kister, magnetism and sublattices; tie lines, eutectic and miscibility gap by hull, Newton and fsolve; Cu–Ni, Pb–Sn, Cu–Mg | The hand-written Gibbs energies of Cu–Ni and Pb–Sn agree with pycalphad to 10⁻¹¹–10⁻⁹ J/mol and the tie lines with its equilibria to 10⁻⁹ (program verification); against experiment the ends of the Cu–Ni tie line at 1250 °C are 0.7 and 2.2 wt% off and the Pb–Sn eutectic is 1.59 K low, which a shift of 117 J/mol in one parameter removes (model validation); the Laves phase Cu₂Mg carries both antisite defects and returns as stable above 2836 K, an extrapolation artefact |
| [week12](week12/) | Phase field I: the Cahn–Hilliard equation by explicit differences; linear stability, continuous and discrete; the explicit stability limit; interfaces, coarsening and the regular solution | Measured growth rates equal the exact rate of the linearised difference equation to 10⁻¹³ and the fastest mode is k_max = √(−f″/2κ); the growth-rate error is first order in time and second order in space, but fourth order at k_max; the explicit limit, close to Δx⁴/8 on fine grids, is bracketed by runs before and after phase separation, where f″ = 2 gives a safe bound; relaxed interfaces converge to 2σ at second order, and the regular solution's plateaus sit at week 10's binodal |

Each week's README lists the tasks, the key results, a validation table (each value next to an independent check where there is one) and where the results differ from the course's reference solution.

## Repository layout

```text
Computational-Materials-Science/
├── environment.yml          # conda environment "cms"
├── web/                     # interactive page (GitHub Pages) and its check against the weekly modules
└── weekNN/                  # one folder per week, all with the same structure
    ├── README.md            # tasks, key results, validation table, figures
    └── work/
        ├── *.py             # modules
        ├── test_*.py        # pytest suite
        ├── labNN.ipynb      # executed notebook: every number and figure
        ├── labNN.html       # the same notebook as a web page
        ├── results/         # stored results of the long runs (weeks 9 and 12)
        └── figures/
```

Later weeks import earlier weeks' code (week02 reuses the Simpson rule and Debye C_V of week01), so clone the whole repository.

## Quick start

```bash
git clone https://github.com/Shuruyue/Computational-Materials-Science.git
cd Computational-Materials-Science
conda env create -f environment.yml   # once
conda activate cms
cd week01/work                        # or any other week
pytest -q                             # automated tests
jupyter lab lab01.ipynb               # Run All reproduces every number and figure
```

To read the results without running anything, open `lab*.ipynb` on GitHub (outputs included), or download `lab*.html` and open it in a browser.

## Tests

| Week | Tests | What they check besides the assignment's acceptance criteria |
|---|---|---|
| week01 | 40 | exact error formulas for sin x, √x and e^{cos x}; Debye limits up to u⁶ |
| week02 | 88 | every finite-difference error against its exact truncation series and the round-off bound; series solutions of the Debye U(T) |
| week03 | 70 | exact discrete solutions (Poisson, CVD, DST); exact Hilbert inverse; 40-digit reruns of the time steppers |
| week04 | 48 | the residual of the diffusion equation against its exact truncation error; the hand table of the lecture notes; exact scale invariance; r = ½ against the coarse r = ¼ grid; the method-of-lines limit; superposition for the two-stage process |
| week05 | 42 | the hand tables against exact rational elimination; one step multiplies a sine mode by exactly g; slopes 1 and 2 against the method of lines; Picard's error ratio against g′(c*); the similarity solution and its identities; conservation and the Matano plane; Boltzmann–Matano on erfc against 1 + Δx²/8; the constant-D two-stage run against superposition |
| week06 | 40 | one ADI step against a sine mode times g and against 2D CN plus the cross term; manufactured sources; series roots, orthogonality and the Robin condition; the exact discrete solutions of the steady schemes; the exact numerical diffusion of upwinding; the residual of the ghost row at the interface; Smith–Tiller–Rutter |
| week07 | 33 | Thomas against solve_banded and its row-excess form against exact rational arithmetic; exercise 8.1 by hand; conservation and the boundary-flux balance on random grids; the FD-N column sums in closed form and the left null vector; 10601/2424 and the errors of both face means as exact fractions; the time lag against Σh_jc_j(1 − c_j)/F_h; Deal–Grove against brentq; the oxygen budget and M-independence of the moving grid; the two-step integral against an image-method convolution |
| week08 | 23 | Thomas against solve_banded; the hand assembly; Gauss rules and the interpolation bound; the weak form with a Robin term; sin πxᵢ as an exact eigenvector of K and of the three mass matrices; nodal exactness and equality with the interpolation errors; load-rule orders; the P1 formula for any triangle; the five-point stencil from scikit-fem; reaction = heat; the order of the copper corner from its eigenvalue equation and the extrapolation |
| week09 | 32 | the Task 0 values of both options; second order against the cosh solution and conservation of the opening flux; the row-excess Thomas against solve_banded; a second void solver, which also shows that the void depends on φ₀ only; the 2D inflow equals the wall reaction; the closed form with a reacting floor; a uniform profile stays uniform; the N₂ drive-in against Smith and week 7's finite volumes; second order against the similarity solution; the start from bare silicon; the stored runs read back and dropped when the code changes |
| week10 | 17 | Stirling against gammaln and its next term; the two-level heat capacity three ways; enumeration against the transfer matrix; analytic G′, G″, G‴ against differences; μ as intercepts and activities; spinodal three ways; hull within one sampling step and Newton's quadratic convergence; the tangent or an error from any start; the critical point three ways and the inverse problem; equal μ in both phases |
| week11 | 19 | SGTE reference states and melting points; RK and magnetic terms; the hand-written G against pycalphad in every temperature range (and ΔR·T·ln 2 for the other gas constant); the complex-step G′; tie lines against pycalphad's equilibrium; the right tie line or an error from any start, between two phases and inside one; the miscibility gap and its critical point; the eutectic and its sensitivity; Cu₂Mg site fractions, the Cu–Mg invariants and the Laves revival |
| week12 | 32 | one step multiplies a mode by exactly 1 + ΔtR_d; mass conserved by a step; g(π/Δx) = −1 at Δt_c; the discrete μ of the exact tanh at second order; σ = 2√2/3; the u and c forms of f′; the binodal and σ of the regular solution; R_d peaks at R_max; second order off the peak, fourth at k_max; the cubic remainder against the square of the amplitude; stability on both sides of Δt_c, also about a non-uniform state; F decreasing; the relaxed interface energy at second order |

## Reproducibility

Results set by truncation error (orders, exact error formulas, closed forms, physical values, the 40-digit reruns) reproduce on other machines: the notebooks executed again on Linux print the same values, apart from the last digits of a few entries in the eight-digit tables (such as fitted orders and the errors of SciPy's adaptive solvers). Results set by round-off depend on the NumPy / LAPACK build and the CPU, and are quoted as the values of this run: the left arm of each V, the complex-step error of 0 (one unit in the last place on other builds), the D₀ round-off slope (−1.009 in this run, −1.038 on another build), the error of the Hilbert solve at n = 12 (24% in this run; 28% and 70% on other builds), and in weeks 5–12 the conservation errors and differences quoted as round-off. The tests check these only against their bounds, so that they pass on other builds as well. The notebooks were run with Python 3.12 from conda-forge ([environment.yml](environment.yml)), except the pytest cell of week 3: it was executed again with Python 3.12.3 on Linux after the 70th test was added, and no other cell was. CI runs the tests and the page check on Linux and Windows with Python 3.12 and 3.14 on every push.

## Not included

The course handouts, textbook page lists, assignment statements, reference solutions and starter code, as well as the textbooks and papers, stay local. The notebooks sometimes compare with the course's reference solution, called "05"; it is not part of this repository.

## License

[MIT](LICENSE)
