# AM2 3-D Maxwell, Split Dissipation & Becker MHD Shock

| ID | Pillar | Regime | Oracle | Backends | Program |
|---|---|---|---|---|---|
| AM2 | AMOS Oracles | Code Verification + Solution Verification (Roache GCI) | `AMOS` Whistler EM, PEC-cavity coil, GLM-MHD & Mach-2.5 Becker shock + `SELAH` RK4 | CPU (`gfortran` `R4P`, `R8P`; `nvfortran`; `ifx`; `fpm`); GPU (`OpenACC`) | `gideon_vv_amos` |

## Case and scope

Case **AM2** (`gideon_vv_amos`) couples GIDEON's 3-D explicit and directional compact curls, flux-form dissipation, and
explicit/compact Nyquist filters to `SELAH` (`SCHEME_RK4`, `FORM_BUTCHER`, exact stage time `t + st%stage_time(ks)*dt`),
demonstrating **both** Code Verification (known exact PDE states) and Solution Verification (Roache's 4-grid Grid
Convergence Index $\mathrm{GCI}_{21}$ on shock-capturing advection):

1. **Code Verification — 3-D oblique Whistler Maxwell evolution (`4` grids, $N \in \{10, 12, 16, 24\}$):** cold-plasma
   Whistler eigenmode (`amos_pic_whistler_state`) rotated to oblique wave normal $\mathbf{e}_3 = (2, 3, 6)/7$ on the
   anisotropic periodic box $[0, 3)\times[0, 2)\times[0, 1)$, comparing explicit `gideon_fd_curl_c{2,4,6,8}` against
   directional compact `gideon_fd_d1_p{4,6,8}` (`gideon_tri_periodic_const`, `gideon_penta_periodic_const`) and verifying
   discrete magnetic divergence involution $\partial_t(\nabla_h\cdot\mathbf{B}) = 0$ to machine round-off.
2. **Code Verification — Driven 3-D PEC-cavity balance, upwind–central split advection & Nyquist filters (`3` dyadic
   grids, $r = 2$):** steady curl equilibrium $\nabla\times\mathbf{B} = \mu_0\mathbf{J}$ (`amos_em_pec_cavity_coil_abj`,
   `c2, c4, c6`), smooth advection with unit sensor $\sigma = 1$ (`gideon_fv_face_c{4,6,8}` + `FV_BDISS_S{1,2,3}`
   $\times$ `gideon_fv_face_diss_c{4,6,8}` = `gideon_fv_face_bl{3,5,7}`), and one-pass Nyquist removal + smooth order
   preservation of `gideon_fd_filter_{c,p}{2,4,6,8}` ($\alpha_f = 0.45$).
3. **Solution Verification (Roache 1998 GCI) — Mach-2.5 visco-resistive Becker MHD shock-pair capture ($N \in \{40, 80, 160, 320\}$,
   $r = 2$):** advects a sharp Mach-2.5 Becker tangential-$B_y$ shock pair (`AMOS_MHD_BECKER_MF2P5_POW`) with
   curvature-dialled `gideon_fv_face_diss_c6` + periodic `gideon_fd_filter_p6` ($\alpha_f = 0.46$), measures $82\,\%$
   Gibbs total-variation overshoot reduction at $N = 80$, and computes the reference-free 4-grid self-convergence order
   $\hat{p}_{\mathrm{sol}} \pm \sigma_{\hat{p}}$, non-tautological $R_{\mathrm{asymp}}$, and Roache uncertainty
   $\mathrm{GCI}_{21}$ ($F_s = 1.25$), audited *a posteriori* against exact `AMOS` quadrature $E_{\mathrm{true}}(320)$.

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| 3-D Whistler Maxwell | `AMOS_PIC_COLD_WHISTLER`, $L = (3, 2, 1)$, $\mathbf{e}_3 = (2, 3, 6)/7$, $\lambda = 6/7 \implies \mathbf{k} = (2\pi/3, \pi, 2\pi)$; `SELAH` `SCHEME_RK4` with $\Delta t \propto h^2$ ($O(\Delta t^4) = O(h^8)$) to $T = 0.04$ | [`gideon_vv_amos.F90`](https://github.com/szaghi/GIDEON/blob/main/src/tests/gideon_vv_amos.F90) |
| Driven PEC cavity | `AMOS_CAVITY_COIL_GAUSSIAN`, anisotropic steps $(h, 0.95h, 1.05h)$, $h \in \{0.024, 0.012, 0.006\}$ ($r = 2$) | |
| Split & filters | `AMOS_MHD_MMS_GLM_TELEGRAPH` periodic $B_x$ slice, $N \in \{32, 64, 128\}$ ($r = 2$); $\Delta t \propto h^2$ on smooth split advection | |
| Becker shock GCI | `AMOS_MHD_BECKER_MF2P5_POW` ($U_{\mathrm{ref}} = 2.0\cdot 10^{-14}$), $N \in \{40, 80, 160, 320\}$ ($r = 2$, $\mathrm{CFL} = 0.20$, $T = 0.25$); exact 2-to-1 cell-average restriction $\Delta_{43}, \Delta_{32}, \Delta_{21}$ in $L_1$ | |

## Program

```bash
./exe/gideon_vv_amos                                # fast suite (< 0.8 s)
GIDEON_REPORT_DIR=exe/report/r64 ./exe/gideon_vv_amos
```

## Quantitative Measurements & Uncertainties

![3-D oblique Whistler Maxwell convergence comparing explicit and directional compact curls, and coarse Mach-2.5 Becker MHD shock-pair capture](/verification/amos-maxwell.png)

<!--@include: ./_tables/amos-maxwell.md-->

## Findings

- **Directional compact curls reduce 3-D Maxwell $L_\infty$ error by $14.3\times$ (`p6` vs `c6`) and $65\times$ (`p8` vs
  `c8`) at $N = 16$ while preserving $\nabla_h\cdot\mathbf{B}$ to $2.1\cdot 10^{-15}$.** Across $N = 10 \dots 24$, all
  seven explicit and compact curls remain squarely in the asymptotic regime ($R_{\mathrm{asymp}} \in [0.98, 1.02]$,
  $\sigma_{\hat{p}} \le 0.03$).
- **Upwind–central split advection (`bl3`, `bl5`, `bl7`) and explicit/compact Nyquist filters (`c2`–`c8`, `p2`–`p8`)
  recover their exact formal orders on 3-grid refinement with $R_{\mathrm{asymp}} = 1.000 \pm 0.004$.** At
  $\alpha_f = 0.45$, compact filters `gideon_fd_filter_p{2..8}` remove the odd–even Nyquist mode in a single pass while
  perturbing smooth waves $18.8\times$ less than explicit `gideon_fd_filter_c{2..8}` of the same order.
- **Reference-free Solution Verification (Roache's $\mathrm{GCI}_{21}$) reliably brackets the true shock-capturing
  discretization error.** On the steep Mach-2.5 Becker shock pair ($N = 40 \to 80 \to 160 \to 320$), curvature-dialled
  `gideon_fv_face_diss_c6` + `gideon_fd_filter_p6` cuts $82\,\%$ of central `c6`'s Gibbs total-variation overshoot while
  conserving mass to round-off, and Roache's 4-grid uncertainty $\mathrm{GCI}_{21}$ conservatively bounds the *a
  posteriori* `AMOS` $L_1$ error ($\mathrm{GCI}_{21} / E_{\mathrm{true}} > 1$).
