# A6 & A7 AMOS verification

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A6 | Accuracy & Contract | A + C | CPU (`gfortran` `R4P`, `R8P`, `R16P`; `nvfortran`; `ifx`; `fpm`); GPU (`OpenACC`, `OpenMP target`) | yes (`amos-3d.png`) | `gideon_test_amos` |
| A7 | Accuracy | A | CPU (`gfortran` `R4P`, `R8P`; `nvfortran`; `ifx`; `fpm`); GPU (`OpenACC`) | yes (`amos-maxwell.png`) | `gideon_vv_amos` |

## Case and scope

GIDEON's internal verification cases (C1–C8, A1–A5) measure every stencil row against monomials, trigonometric waveforms,
and GIDEON's own exact rational tables. Cases **A6** (`gideon_test_amos`) and **A7** (`gideon_vv_amos`) cross-verify
GIDEON's 1-D/3-D explicit, finite-volume deconvolution, viscous face, compact Padé, dissipation, and filtering operators
against an independent multi-physics verification library ([AMOS](https://github.com/szaghi/AMOS)) and time-integrator
([SELAH](https://github.com/szaghi/SELAH)):

- **A6 (`gideon_test_amos`)** — no `SELAH` dependency, so it compiles in `R4P`, `R8P`, and quadruple precision (`R16P`),
  resolving the asymptotic convergence orders of all twenty 3-D `gideon_fd_{gradient,divergence,curl,laplacian}_c{2..10}`
  operators, all ten 1-D deconvolution operators (`gideon_fv_point_c{4..12}`, `gideon_fd_average_c{4..12}`), and twelve
  periodic compact operators (`gideon_fd_{d1,d2,face_d1}_p{4..10}`) down to $10^{-33}$ on 38-digit `AMOS` Navier–Stokes,
  GLM-MHD, and PEC-cavity electromagnetic fields. It also isolates the 3-D finite-volume transverse-averaging $O(h^2)$
  ceiling versus tensor-product deconvolution, verifies Clenshaw compressible boundary-layer (`amos_ode_bl`) and
  visco-resistive MHD (`amos_ode_mhd`) derivatives, and runs 2048-point fused `AMOS + GIDEON` device loops under both
  OpenACC (`tests-nvf-oac`, bitwise `0` differing bits with `--varset nofma`) and mandatory OpenMP GPU target offload
  (`tests-nvf-omp`, `OMP_TARGET_OFFLOAD=MANDATORY`).
- **A7 (`gideon_vv_amos`)** — couples GIDEON's 3-D explicit and directional compact curls, flux-form dissipation, and
  explicit/compact Nyquist filters to `SELAH` (`SCHEME_RK4`, `FORM_BUTCHER`, `st%stage_time(ks)`) on 3-D oblique periodic
  Whistler Maxwell evolution (`amos_pic_whistler_state`), driven 3-D PEC-cavity magnetostatic curl balance
  (`amos_em_pec_cavity_coil_abj`), smooth periodic MHD advection, and coarse Mach-2.5 visco-resistive Becker MHD shock
  profiles (`AMOS_MHD_BECKER_MF2P5_POW`).

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| 3-D analytical fields (A6) | 38-digit curved-IB Navier–Stokes MMS (`amos_mms_ns_ib_primitive_grads`), divergence-cleaning MHD (`amos_mms_mhd_magnetic`), and PEC-cavity coil fields (`amos_em_pec_cavity_coil_abj`) on anisotropic steps $(h, 0.85h, 1.15h)$ | [`gideon_test_amos.F90`](https://github.com/szaghi/GIDEON/blob/main/src/tests/gideon_test_amos.F90) |
| Discrete 3-D identities (A6) | $\nabla_h\cdot(\nabla_h\times\mathbf{A}) = 0$ and $\nabla_h\times(\nabla_h T) = \mathbf{0}$ to round-off across `R4P`, `R8P`, `R16P` | |
| 3-D FV deconvolution (A6) | Exact 3-D volume averages via 6-point Gauss–Legendre tensor quadrature: linear cell-average commutativity $O(h^p)$ vs point-value and nonlinear $\overline{u\nabla T}$ transverse $O(h^2)$ saturation, restored to $O(h^p)$ ($p = 4, 6, 8$) by 3-D tensor-product `gideon_fv_point_c` / `gideon_fd_average_c` | |
| Clenshaw BL & MHD (A6) | Supersonic boundary layers ($M_\infty = 2.0$ Sutherland adiabatic, $M_\infty = 4.0$ power-law isothermal: `gideon_fd_face_d1_c6`, wall `gideon_fd_face_ur{4,6}`, Dorodnitsyn–Howarth wall shear/heat-flux scaling) and tearing/Becker MHD sheets (`gideon_fd_d1_p6` + `gideon_tri_bounded_masked` vs `gideon_fd_d1_c6`) | |
| Dual-GPU offload (A6) | 2048-thread fused algebraic Clenshaw + GIDEON kernel (`gideon_fd_d1_c8`, `gideon_fd_d2_c6`, `gideon_fv_point_c8`, `gideon_fd_face_diss_c6`, `gideon_fd_filter_c6`, `gideon_fd_d1_p6` + `gideon_tri_bounded_masked`) and 3-D MMS + pentadiagonal `gideon_fd_d1_p8` kernel under OpenACC and OpenMP target | |
| 3-D Whistler Maxwell (A7) | Cold-plasma Whistler eigenmode (`AMOS_PIC_COLD_WHISTLER`) rotated to wave normal $\mathbf{e}_3 = (2, 3, 6)/7$ on $[0, 3)\times[0, 2)\times[0, 1)$, stepped by `SELAH` `SCHEME_RK4` ($\Delta t \propto h^2$) with explicit `gideon_fd_curl_c{2,4,6,8}` and directional compact `gideon_fd_d1_p{4,6,8}` (`gideon_tri_periodic_const`, `gideon_penta_periodic_const`) | [`gideon_vv_amos.F90`](https://github.com/szaghi/GIDEON/blob/main/src/tests/gideon_vv_amos.F90) |
| Dissipation, filters & Becker shock (A7) | Upwind–central split advection (`gideon_fv_face_c{4,6,8}` + `FV_BDISS_S{1,2,3}` $\times$ `gideon_fv_face_diss_c{4,6,8}` = `gideon_fv_face_bl{3,5,7}`), explicit/compact Nyquist filters (`gideon_fd_filter_c{2,4,6,8}`, `gideon_fd_filter_p{2,4,6,8}`, $\alpha_f = 0.45$), and $N = 80$ Mach-2.5 Becker MHD shock-pair capture | |

## Program

```bash
./exe/gideon_test_amos                              # A6, double precision
./exe-r16/gideon_test_amos                          # A6, quadruple precision (resolves c10, c12, p10)
fobis build --mode tests-nvf-oac --varset nofma && ./exe/gideon_test_amos
fobis build --mode tests-nvf-omp && OMP_TARGET_OFFLOAD=MANDATORY ./exe/gideon_test_amos
./exe/gideon_vv_amos                                # A7, 3-D Maxwell + Becker MHD shock evolution
```

## Results

### Case A6 — 3-D `R16P` orders, 3-D FV deconvolution, and dual-GPU offload

![3-D curl convergence in R8P and R16P on the AMOS PEC-cavity field, and 3-D finite-volume transverse O(h^2) saturation versus tensor-product deconvolution](/verification/amos-3d.png)

<!--@include: ./_tables/amos-3d.md-->

### Case A7 — 3-D Whistler Maxwell evolution, discrete $\nabla\cdot\mathbf{B}$ involution, and Becker MHD shock capture

![3-D oblique Whistler Maxwell convergence comparing explicit and directional compact curls, and coarse Mach-2.5 Becker MHD shock-pair capture](/verification/amos-maxwell.png)

<!--@include: ./_tables/amos-maxwell.md-->

## Findings

- **Quadruple precision (`R16P`) resolves every 3-D order up to `c10`, every 1-D deconvolution kernel up to `c12`, and
  every periodic compact derivative up to `p10` on independent 38-digit `AMOS` fields.** In double precision (`R8P`),
  the $O(\varepsilon/h)$ and $O(\varepsilon/h^2)$ derivative round-off floors cap 3-D asymptotic plateaus at 9 of 20
  operators (`c2`–`c6`); switching to `R16P` (`./exe-r16/gideon_test_amos`) resolves all **20 / 20** 3-D operators,
  **10 / 10** deconvolution kernels, and **12 / 12** periodic compact operators down to $10^{-33}$.
- **Linear 3-D finite-volume differentiation commutes with cell averaging, whereas point evaluation and nonlinear fluxes
  hit the $O(h^2)$ transverse ceiling.** Because $\mathcal{A}_x\mathcal{A}_y\mathcal{A}_z$ commutes with
  $\partial_x, \partial_y, \partial_z$, `gideon_fv_gradient_c{4,6,8}` applied directly to true 3-D volume averages
  $\bar{T}$ matches the cell-averaged gradient $\overline{\nabla T}$ at full design order $O(h^p)$. Comparing directly
  against the point gradient $\nabla T(\mathbf{x}_0)$ or forming nonlinear convective cell averages $\overline{u\nabla T}$
  as $\bar{u}\,D^{\mathrm{FV}}(\bar{T})$ stalls at $O(h^2)$ ($\overline{fg} - \bar{f}\bar{g} = \frac{h^2}{12}\nabla f\cdot\nabla g + O(h^4)$);
  3-D tensor-product deconvolution (`gideon_fv_point_c{4,6,8}`) and re-averaging (`gideon_fd_average_c{4,6}`) restore the
  full $O(h^4)$, $O(h^6)$, and $O(h^8)$ rates.
- **Fused algebraic `AMOS` Clenshaw + GIDEON explicit, deconvolution, dissipation, filter, and tridiagonal compact line
  kernels are bitwise identical (`16384 / 16384`, `0` differing bits) between host and GPU under `--varset nofma`.**
  Under default FMA, both OpenACC (`tests-nvf-oac`) and mandatory OpenMP GPU target offload (`tests-nvf-omp`,
  `on_device = T`) agree with the host within $1.7\cdot 10^{-16}$.
- **Directional compact curls cut 3-D Maxwell dispersion error by more than an order of magnitude while preserving
  $\nabla_h\cdot\mathbf{B}$ to machine round-off.** On the 3-D oblique Whistler wave at $N = 16$, directional compact
  `gideon_fd_d1_p6` reduces the $L_\infty$ field error by $14.3\times$ relative to explicit `gideon_fd_curl_c6` (and
  `gideon_fd_d1_p8` by $65\times$ relative to `gideon_fd_curl_c8`), while discrete $\nabla_h\cdot\mathbf{B}$ drift
  remains at $O(10^{-15})$ across every explicit and compact scheme because the discrete divergence and curl share the
  same commuting directional derivative operators.
- **Curvature-dialled flux-form dissipation plus a compact Padé filter cuts $82\,\%$ of Gibbs total-variation overshoot
  on a coarse visco-resistive MHD shock while conserving mass to round-off.** On an 80-cell Mach-2.5 Becker shock pair,
  pure central `gideon_fv_face_c6` develops dispersive ringing; activating `gideon_fv_face_diss_c6` via a local second-difference
  sensor together with periodic `gideon_fd_filter_p6` ($\alpha_f = 0.46$) suppresses $82\,\%$ of the total-variation
  overshoot with monotone discrete $L_2$ energy and exact telescoping mass conservation.
