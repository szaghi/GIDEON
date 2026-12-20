# AMOS External-Oracle Verification Suite

[AMOS](https://github.com/szaghi/AMOS) (*Analytical, Manufactured and Orthogonal Solutions*) supplies GIDEON with
external, independently verified multi-physics reference solutions that share zero code or derivation logic with
GIDEON's stencil generator. All `AMOS` tests live in two dedicated test programs (`src/tests/gideon_test_amos.F90` and
`src/tests/gideon_vv_amos.F90`), wired strictly as test-only dependencies so `libgideon.a` remains pure `PENF` (`0`
`amos_` objects).

## Cases in the `AMOS` pillar

<div class="gideon-gallery gideon-catalog">

[![AM1 3-D curl convergence and 3-D FV deconvolution](/verification/amos-3d.png)<strong>AM1 3-D Vector Calculus, FV Deconvolution & Clenshaw BL/MHD</strong><span>20/20 3-D R16P orders on 38-digit AMOS NS/MHD/EM fields, 1-D c4..c12 & 3-D FV deconvolution, Clenshaw M=2,4 BL, dual-GPU OpenACC + OpenMP target</span><em>Code VV · GPU contract</em>](./amos-3d)

[![AM2 3-D Whistler Maxwell and Becker MHD shock](/verification/amos-maxwell.png)<strong>AM2 3-D Maxwell, Split Dissipation & Becker MHD Shock</strong><span>SELAH-stepped 3-D oblique Whistler Maxwell explicit vs compact curls, round-off div B involution, split advection, Nyquist filters, Becker shock Roache GCI</span><em>Code & Solution VV</em>](./amos-maxwell)

</div>

## Oracle provenance, reference floors & build matrices

Every `AMOS` oracle carries an explicit reference uncertainty floor $U_{\mathrm{ref}}$ that enters the total measurement
floor $U_{\mathrm{floor}}(h) = U_{\mathrm{ref}} + U_{\mathrm{ro}}(h)$ ([Methodology](./methodology)):

<!--@include: ./_tables/amos-overview.md-->

## Reproducing the `AMOS` suite

```bash
# AM1: static/3-D operators, R16P orders, Clenshaw BL/MHD, and dual-GPU parity
fobis build --mode tests-gnu && ./exe/gideon_test_amos
fobis build --mode tests-gnu-r16 && ./exe-r16/gideon_test_amos
fobis build --mode tests-nvf-oac --varset nofma && ./exe/gideon_test_amos
fobis build --mode tests-nvf-omp && OMP_TARGET_OFFLOAD=MANDATORY ./exe/gideon_test_amos

# AM2: SELAH-stepped 3-D Maxwell curl/involution, split dissipation, Nyquist filters & Becker shock GCI
fobis build --mode tests-gnu && ./exe/gideon_vv_amos

# Regenerate all AMOS CSVs, quantitative tables, and light/dark figures
CUDA_VISIBLE_DEVICES=0 bash scripts/run_report.sh --gpu --skip-animations
```
