# AM1 3-D Vector Calculus, FV Deconvolution & Clenshaw BL/MHD

| ID | Pillar | Regime | Oracle | Backends | Program |
|---|---|---|---|---|---|
| AM1 | AMOS Oracles | Code Verification + GPU Contract | `AMOS` 38-digit NS/MHD/EM MMS & Chebyshev Clenshaw BL/MHD | CPU (`gfortran` `R4P`, `R8P`, `R16P`; `nvfortran`; `ifx`; `fpm`); GPU (`OpenACC`, `OpenMP target`) | `gideon_test_amos` |

## Case and scope

Case **AM1** (`gideon_test_amos`, no `SELAH` dependency so it builds in `R4P`, `R8P`, and quadruple precision `R16P`)
evaluates GIDEON's 3-D vector-calculus operators, 1-D/3-D finite-volume deconvolution kernels, viscous boundary-layer
stencils, and compact Padé operators against independent `AMOS` analytical and semi-analytical solutions:

1. **3-D vector calculus (`20` operators, `c2..c10`):** asymptotic order $\hat{p} \pm \sigma_{\hat{p}}$ and consistency
   ratio $R_{\mathrm{asymp}}$ of `gideon_fd_{gradient,divergence,curl,laplacian}_c{2..10}` across `R8P` and `R16P` on
   anisotropic steps $(h, 0.85h, 1.15h)$, plus discrete vector identities $\nabla_h\cdot(\nabla_h\times\mathbf{A}) = 0$
   and $\nabla_h\times(\nabla_h T) = \mathbf{0}$ across `R4P`, `R8P`, `R16P`.
2. **1-D (`c4..c12`) & 3-D finite-volume deconvolution:** exact 6-point Gauss–Legendre 3-D volume averages on
   `amos_mms_ns_ib_primitive_grads`, separating linear cell-average commutativity ($O(h^p)$ against $\overline{\nabla T}$)
   from the $O(h^2)$ transverse ceiling on point values $\nabla T(\mathbf{x}_0)$ and nonlinear convective cell averages
   $\overline{u\nabla T}$, and verifying full $O(h^p)$ restoration ($p = 4, 6, 8$) via 3-D tensor-product
   `gideon_fv_point_c` / `gideon_fd_average_c`.
3. **Periodic compact (`p4..p10`) & Clenshaw supersonic boundary-layer / MHD sheets:** 12 periodic Padé operators
   (`gideon_fd_{d1,d2,face_d1}_p{4..10}` + `gideon_line_solvers`) in `R16P`, compressible similarity boundary layers
   ($M_\infty = 2.0$ Sutherland adiabatic, $M_\infty = 4.0$ power-law isothermal; $U_{\mathrm{ref}} = 2.0\cdot 10^{-14}$)
   with `gideon_fd_face_d1_c6` and wall extrapolations `gideon_fd_face_ur{4,6}`, and bounded compact `gideon_fd_d1_p6`
   (`gideon_tri_bounded_masked`) vs `gideon_fd_d1_c6` across resistive tearing and Becker MHD shock layers.
4. **Fused `AMOS + GIDEON` dual-GPU offload (`N = 2048`):** OpenACC (`tests-nvf-oac`, `16384 / 16384` bitwise identical
   with `--varset nofma`) and mandatory OpenMP GPU target offload (`OMP_TARGET_OFFLOAD=MANDATORY` `tests-nvf-omp`,
   `on_device = T`).

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| 3-D fields & steps | `amos_mms_ns_ib_primitive_grads` (gradient, Laplacian), `amos_mms_mhd_magnetic` (divergence), `amos_em_pec_cavity_coil_abj` (curl); $(h, 0.85h, 1.15h)$, 11 dyadic halvings ($r = 2$); $U_{\mathrm{ref}} = 0$ in `R16P` | [`gideon_test_amos.F90`](https://github.com/szaghi/GIDEON/blob/main/src/tests/gideon_test_amos.F90) |
| 3-D FV deconvolution | 6-pt Gauss–Legendre tensor volume averages ($O(h^{12})$ exact); 4 dyadic grids $h \in [0.005, 0.04]$; 3-axis `gideon_fv_point_c{4,6,8}` and `gideon_fd_average_c{4,6}` | |
| Clenshaw BL & MHD | `AMOS_BL_M2P0_SUTH_ADI`, `AMOS_BL_M4P0_POW_ISO` (`amos_ode_bl_similarity`, `amos_ode_bl_wall_metadata`, $d\eta/d\zeta\rvert_0 = 1/g_w$); `AMOS_MHD_TEARING_S100_GUIDE`, `AMOS_MHD_BECKER_MF2P2_SUTH`; $U_{\mathrm{ref}} = 2.0\cdot 10^{-14}$ | |
| Dual-GPU kernels | `fused_alg_gideon` (`gideon_fd_d1_c8`, `gideon_fd_d2_c6`, `gideon_fv_point_c8`, `gideon_fd_face_diss_c6`, `gideon_fd_filter_c6`, `gideon_fd_d1_p6` + `gideon_tri_bounded_masked`) and `fused_3d_gideon` (3-D `c6` operators + pentadiagonal `gideon_fd_d1_p8` + `gideon_penta_periodic_const`) | |

## Program

```bash
./exe/gideon_test_amos
./exe-r16/gideon_test_amos
GIDEON_REPORT_DIR=exe/report/r128 ./exe-r16/gideon_test_amos
```

## Quantitative Measurements & Uncertainties

![3-D curl convergence in R8P and R16P on the AMOS PEC-cavity field, and 3-D finite-volume transverse O(h^2) saturation versus tensor-product deconvolution](/verification/amos-3d.png)

<!--@include: ./_tables/amos-3d.md-->

## Findings

- **`R16P` resolves 20 / 20 3-D operators (`c2`–`c10`), 10 / 10 deconvolution kernels (`c4`–`c12`), and 12 / 12 periodic
  compact operators (`p4`–`p10`) with $\sigma_{\hat{p}} \le 0.01$ and $R_{\mathrm{asymp}} \in [0.99, 1.01]$.** In `R8P`,
  $U_{\mathrm{ro}}(h) \propto \varepsilon/h^n$ caps 3-D asymptotic plateaus at 9 of 20 operators; `R16P` pushes errors
  cleanly down to $4.6\cdot 10^{-31}$.
- **Linear 3-D FV differentiation commutes with cell averaging, whereas point gradients and nonlinear convective fluxes
  require 3-D deconvolution above $O(h^2)$.** Raw `gideon_fv_gradient_c{4,6,8}` matches $\overline{\nabla T}$ at full
  design order ($\hat{p} = 4.00, 6.00, 8.00$) because $\mathcal{A}_x\mathcal{A}_y\mathcal{A}_z$ commutes with
  $\nabla$, while comparing against $\nabla T(\mathbf{x}_0)$ or forming $\bar{u}\,D^{\mathrm{FV}}(\bar{T})$ stalls at
  $\hat{p} = 2.00$ ($\overline{fg} - \bar{f}\bar{g} = \tfrac{h^2}{12}\nabla f\cdot\nabla g + O(h^4)$); 3-D
  deconvolution restores $\hat{p} = 4.00, 6.00, 7.98$.
- **Clenshaw ODE tables saturate cleanly at their stated $U_{\mathrm{ref}} = 2.0\cdot 10^{-14}$ Chebyshev floor.** On
  both $M_\infty = 2.0$ and $M_\infty = 4.0$ supersonic boundary layers, `gideon_fd_face_ur4` and `gideon_fd_face_d1_c6`
  achieve $\hat{p} = 4.00$ and $\hat{p} = 5.99$ above $U_{\mathrm{ref}}/h$ without artificial tuning.
- **Host and GPU agree bit-for-bit (`16384 / 16384`, `0` differing bits) under `--varset nofma`** on the fused algebraic
  `AMOS + GIDEON` kernel, and within $1.7\cdot 10^{-16}$ under default FMA across both OpenACC and mandatory OpenMP GPU
  target offload (`on_device = T`).
