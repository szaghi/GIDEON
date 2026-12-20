# V&V Executive Ledger

GIDEON's Verification & Validation documentation is organized around two orthogonal separations so every measurement can
be audited at first glance ([Methodology & V&V Scope](./methodology)):

1. **Oracle provenance — External `AMOS` Oracles vs Internal Suite:**
   - **[V&V: AMOS Oracles](./amos) (`AM1`, `AM2`)** cross-verify GIDEON's 1-D/3-D explicit, finite-volume deconvolution,
     viscous face, compact Padé, flux-form dissipation, and filtering kernels against an independent multi-physics
     reference library ([AMOS](https://github.com/szaghi/AMOS)) and time-stepper ([SELAH](https://github.com/szaghi/SELAH)).
   - **[V&V: Internal Suite](./orders) (`A1`–`A5`)** verifies all 332 explicit kernels, 40 3-D operators, and 29 compact
     operators on standalone analytical waveforms, polynomials, Fourier modes, and discontinuity-coupled lines.
2. **V&V epistemology — Code Verification vs Solution Verification vs Validation vs Contracts:**
   - **Code Verification** measures exact discretization error $E(h) = \|u_h - u_{\mathrm{exact}}\|$, multi-grid
     least-squares order $\hat{p} \pm \sigma_{\hat{p}}$, asymptotic consistency $R_{\mathrm{asymp}} \to 1$, and clearance
     above the measurement floor $U_{\mathrm{ref}} + U_{\mathrm{ro}}(h)$.
   - **Solution Verification** withholds $u_{\mathrm{exact}}$ and quantifies fine-grid discretization uncertainty via
     Roache's 4-grid Grid Convergence Index $\mathrm{GCI}_{21}$ ($F_s = 1.25$).
   - **Physical Validation** (comparing continuum closures and boundary conditions against experimental uncertainty
     $U_{\mathrm{exp}}$) belongs to full PDE solvers (`ADAM`), never to pure stencil operators ([scope matrix](./methodology)).
   - **[Software Contracts & Regression](/regression/) (`C1`–`C8`, `R1`–`R3`)** enforce exact rational rows, mirrors,
     `IEEE NaN` dispatch guards, frozen-reference equivalence, host-vs-GPU bit parity, golden baselines, and 100 %
     mutation kill rate.

## Quantitative Order & Uncertainty Dashboard

Every point and number below is generated programmatically by `scripts/run_report.sh` (`vv_metrics.py`, `make_tables.py`,
`make_figures.py`):

![Executive V&V ledger comparing observed minus design order and uncertainty across AMOS external oracles and internal verification families, alongside finest errors and Roache GCI against measurement floors](/verification/vv-ledger.png)

<!--@include: ./_tables/vv-ledger.md-->

<div class="gideon-casts">
<figure class="gideon-cast" style="--ar: 2.25">
<video class="light-only" autoplay loop muted playsinline poster="/verification/casts/advection-light.png" aria-label="Linear advection of a wave packet, centred and upwind first derivatives"><source src="/verification/casts/advection-light.webm" type="video/webm"><source src="/verification/casts/advection-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline poster="/verification/casts/advection-dark.png" aria-label="Linear advection of a wave packet, centred and upwind first derivatives"><source src="/verification/casts/advection-dark.webm" type="video/webm"><source src="/verification/casts/advection-dark.mp4" type="video/mp4"></video>
<figcaption>A wave packet advected over two periods, 128 cells, by GIDEON's compiled first derivatives: the centred kernels disperse (c2 lags behind the exact packet, c4 nearly keeps up), the upwind one dissipates. Quantified by both Code Verification and Solution Verification (Roache GCI) in <a href="./spectral">Case A3</a>.</figcaption>
</figure>
</div>

## What a user of the kernels should know

- **The orders of every wide kernel (`c8`–`c12`, `p6`–`p10`) are observable in quadruple precision (`R16P`) only.** In
  double precision the $O(\varepsilon/h^n)$ round-off floor overtakes truncation before the pre-asymptotic regime ends;
  `R16P` resolves all 332 1-D kernels ([A1](./orders)), all 29 compact operators ([A4](./lines)), and all 20 3-D
  vector-calculus operators on `AMOS` fields ([AM1](./amos-3d)).
- **3-D linear finite-volume derivatives commute with volume averaging, whereas point values and nonlinear convective
  fluxes stall at $O(h^2)$ without 3-D deconvolution.** Tensor-product deconvolution (`gideon_fv_point_c` /
  `gideon_fd_average_c`) restores full $O(h^4)$, $O(h^6)$, and $O(h^8)$ accuracy ([AM1](./amos-3d)).
- **Directional compact curls cut 3-D Maxwell dispersion error by an order of magnitude while keeping
  $\nabla_h\cdot\mathbf{B}$ at machine round-off**, and curvature-dialled `gideon_fv_face_diss_c6` + compact
  `gideon_fd_filter_p6` cuts $82\,\%$ of Gibbs total-variation overshoot on coarse visco-resistive MHD shocks
  ([AM2](./amos-maxwell)).
- **Only the one- and two-cell upwind first derivatives are stable standalone advection operators.** From three cells on,
  fully one-sided first derivatives amplify a band of wavenumbers ([A3](./spectral)); use upwind-biased face splits
  ([C7](./split)) or nonlinear WENO/TENO reconstructions instead.
- **Centred rows do not dissipate** (zero imaginary modified wavenumber to round-off, [A3](./spectral)), and **FV
  centred cell-average derivatives share the exact weights of FD node derivatives** ([C1](./rows)).
- **ADAM's left-side upwind face value and first derivative are defective for two or more cells** and flip upwind naming
  above `d1`; GIDEON fixes both and is bitwise equal wherever ADAM is sound ([C5](./adam)).
- **Run-time order dispatch returns an `IEEE NaN` on invalid orders** ([C4](./dispatch)), **masked compact rows preserve
  full compact order away from jumps** ([A5](./coupling)), and **fused algebraic `AMOS + GIDEON` GPU kernels are
  100 % bitwise identical (`16384 / 16384`) to the host under `--varset nofma`** ([AM1](./amos-3d), [C6](./device)).

## V&V Catalog by Pillar

### 1. External-Oracle Verification (`AMOS`)

<div class="gideon-gallery gideon-catalog">

[![AMOS 3-D R16P convergence and FV deconvolution](/verification/amos-3d.png)<strong>AM1 3-D Vector Calculus & FV Deconvolution</strong><span>20/20 3-D R16P orders on 38-digit AMOS NS/MHD/EM fields, 1-D & 3-D FV deconvolution, Clenshaw supersonic BL, dual-GPU parity</span><em>AMOS · Code VV</em>](./amos-3d)

[![AMOS 3-D Whistler Maxwell and Becker shock](/verification/amos-maxwell.png)<strong>AM2 3-D Maxwell, Dissipation & Shocks</strong><span>SELAH-stepped 3-D Whistler Maxwell explicit vs compact curls, round-off div B involution, split advection, Becker MHD shock Roache GCI</span><em>AMOS · Code & Solution VV</em>](./amos-maxwell)

</div>

### 2. Internal Code & Solution Verification

<div class="gideon-gallery gideon-catalog">

[![Orders of accuracy](/verification/orders.png)<strong>A1 1-D Orders & Round-off Floors</strong><span>all 332 kernels across R4P, R8P, R16P with multi-grid uncertainty and arithmetic floor budgets</span><em>Internal · Code VV</em>](./orders)

[<strong>A2 3-D Polynomial Exactness</strong><span>gradient, divergence, curl, Laplacian, FD and FV, orders 2–10, exact on anisotropic grids</span><em>Internal · Exactness</em>](./operators-3d)

[![Spectral properties](/verification/spectral-upwind.png)<strong>A3 Spectral & Wave-Packet Advection</strong><span>modified wavenumbers of 1-D derivatives plus Code & Solution Verification (Roache GCI) on an advected wave packet</span><em>Internal · Code & Solution VV</em>](./spectral)

[<strong>A4 Compact Operators</strong><span>29 Padé derivatives, face operators, and filters: 100-digit rows, R16P plateau orders & uncertainties, Fourier symbols, GPU line solves</span><em>Internal · Code VV</em>](./lines)

[<strong>A5 Compact-WENO Step Coupling</strong><span>masked tridiagonal solves across a discontinuity: bitwise jump values, exact conservation, R16P orders away from the jump</span><em>Internal · Code VV</em>](./coupling)

</div>

### 3. Software Contracts & Regression

<div class="gideon-gallery gideon-catalog">

[![The windows](/guide/windows-upwind.png)<strong>C1 Rational Rows (100-digit)</strong><span>every row derived in exact rationals, its order at 100 digits, ADAM's tables cross-checked, mirrors proven</span><em>contract</em>](./rows)

[<strong>C2 Exactness & Leading Error</strong><span>every compiled kernel exact on monomials up to degree K, matching the derived rational error on K+1</span><em>contract</em>](./exactness)

[<strong>C3 Mirrors & Symmetries</strong><span>left side = mirrored right side, odd data to zero, power-of-two scalings: bitwise</span><em>contract</em>](./properties)

[<strong>C4 Run-Time Dispatch & NaN Guard</strong><span>every dispatcher calls its kernel bitwise; invalid order returns IEEE NaN</span><em>contract</em>](./dispatch)

[![Equivalence with ADAM](/verification/adam.png)<strong>C5 Frozen-Reference Equivalence</strong><span>ADAM's FDV operators compiled verbatim: 329 bitwise matches, defects A–F reproduced</span><em>contract</em>](./adam)

[<strong>C6 Host vs GPU Parity</strong><span>every kernel in OpenACC and OpenMP-target GPU loops against the host</span><em>contract</em>](./device)

[<strong>C7 Upwind–Central Split</strong><span>every biased face value = centred + one face difference, proven in rationals and compiled</span><em>contract</em>](./split)

[<strong>C8 Tridiagonal & Pentadiagonal Solvers</strong><span>bounded, periodic, and masked line solvers against dense Gaussian elimination and on the GPU</span><em>contract</em>](./solvers)

[![Mutation testing](/regression/mutation.png)<strong>R1–R3 Golden Baselines, Mutation & CI</strong><span>pinned R4P/R8P/R16P golden files, 100 % planted-defect kill rate, multi-compiler CI matrix</span><em>regression</em>](/regression/)

</div>

## Programs and reproducibility

```bash
fobis build --mode tests-gnu && bash scripts/run_tests.sh                 # fast 18-program suite (R8P)
fobis build --mode tests-gnu-r16 && bash scripts/run_tests.sh --exe-dir exe-r16
CUDA_VISIBLE_DEVICES=0 bash scripts/run_report.sh --gpu                   # full CSV data, tables, figures, casts
python3 scripts/gen_gideon.py --check                                     # C1: exact rational rows
```

| Program | Pillar | Page | Builds |
|---|---|---|---|
| `gideon_test_amos` | AMOS Oracles | [AM1 3-D Vector Calculus & Deconvolution](./amos-3d), [AMOS Overview](./amos) | `R4P`, `R8P`, `R16P`, `OpenACC`, `OpenMP target`, `fpm` |
| `gideon_vv_amos` | AMOS Oracles | [AM2 3-D Maxwell, Dissipation & Shocks](./amos-maxwell), [AMOS Overview](./amos) | `R4P`, `R8P`, `OpenACC`, `fpm` |
| `gideon_test_order` | Internal Suite | [A1 1-D Orders & Round-off Floors](./orders) | every |
| `gideon_test_operators_3d` | Internal Suite | [A2 3-D Polynomial Exactness](./operators-3d) | every |
| `gideon_test_spectral`, `gideon_vv_advection` | Internal Suite | [A3 Spectral & Wave-Packet Advection](./spectral) | every (`gideon_vv_advection`: `R4P`, `R8P`, `OpenACC`) |
| `gideon_test_lines` | Internal Suite | [A4 Compact Operators](./lines) | every (on GPU with `OpenACC`) |
| `gideon_test_coupling` | Internal Suite | [A5 Compact-WENO Step Coupling](./coupling) | every (on GPU with `OpenACC`) |
| `scripts/gen_gideon.py --check` | Contracts | [C1 Rational Rows](./rows), [C7 Split](./split) | Python 3, exact rationals |
| `gideon_test_tables` | Contracts | [C2 Exactness & Leading Error](./exactness) | every |
| `gideon_test_properties` | Contracts | [C3 Mirrors & Symmetries](./properties) | every |
| `gideon_test_dispatch` | Contracts | [C4 Run-Time Dispatch](./dispatch) | every |
| `gideon_test_adam` | Contracts | [C5 Frozen-Reference Equivalence](./adam) | `R8P` only |
| `gideon_test_device` | Contracts | [C6 Host vs GPU Parity](./device) | every (on GPU with `OpenACC`) |
| `gideon_test_split` | Contracts | [C7 Upwind–Central Split](./split) | every |
| `gideon_test_solvers` | Contracts | [C8 Line Solvers](./solvers) | every (on GPU with `OpenACC`) |
| `gideon_test_golden`, `gideon_test_lines_golden` | Regression | [R1 Golden Baselines](/regression/golden) | every (one golden file per kind) |
| `gideon_test_kinds` | Contracts | kinds re-exported through `use gideon` | every |

## From the data to the pages

| Script | Reads | Writes / Role |
|---|---|---|
| `vv_metrics.py` | multi-grid `(h, e, floor)` and 4-grid `(h, delta_43, delta_32, delta_21)` series | dual-regime Code-Verification ($\hat{p} \pm \sigma_{\hat{p}}$, $R_{\mathrm{asymp}}$, $U_{\mathrm{floor}}$) and Solution-Verification (Roache $\mathrm{GCI}_{21}$) estimators |
| `make_tables.py` | `rows.json`, test outputs and CSVs, golden files, `notes/mutation-run-*.txt`, `notes/bench-data` | `docs/verification/_tables/*.md`, `docs/regression/_tables/*.md` |
| `make_figures.py` | the same + `figure_theme.py` + `gideon_palette.py` | light and `-dark` PNGs in `docs/public/{guide,verification,regression}` |
| `make_animations.py` | `advection-frames-*.dat` | `docs/public/verification/casts` (WebM, MP4, posters) |
| `make_cookbook_tables.py` | `src/lib/*.F90` (`--check`: exits 1 if stale) | cookbook & [API overview](/api/) (`docs/ford.md`) tables |

Documentation integrity is enforced in CI by `scripts/check_docs.py` (every public symbol, module, test program,
example, `fobos` mode, script, figure, redirect, sidebar link, and `gideon_*` identifier) and `scripts/check_landing.py`,
while `scripts/run_examples.sh` compiles and checks every tutorial and cookbook program.
