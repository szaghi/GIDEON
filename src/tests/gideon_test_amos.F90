!< GIDEON verification (A6): 1-D/3-D R4P/R8P/R16P orders, 3-D FV deconvolution, Clenshaw BL/MHD, and dual-GPU offload with AMOS.
module gideon_test_amos_kernels
!< Pure device-callable (`!$acc routine seq` + `!$omp declare target`) fused AMOS + GIDEON kernels for A6.
use penf,   only : I4P, R_P
use gideon, only : FD_D1_P6_LEFT, FD_D1_P8_LEFT, &
                   gideon_fd_d1_c8, gideon_fd_d2_c6, gideon_fv_point_c8, &
                   gideon_fd_face_diss_c6, gideon_fd_filter_c6, &
                   gideon_fd_d1_p6, gideon_fd_d1_p8, &
                   gideon_tri_bounded_masked, gideon_penta_periodic_const, &
                   gideon_fd_gradient_c6, gideon_fd_divergence_c6, &
                   gideon_fd_curl_c6, gideon_fd_laplacian_c6
use amos,   only : AMOS_MHD_MMS_GLM_TELEGRAPH, AMOS_WALL_ADIABATIC, &
                   amos_params_t, amos_default_params, &
                   amos_clenshaw_eval_piecewise, amos_clenshaw_cell_avg_1d, &
                   amos_mms_ns_ib_primitive, amos_mms_mhd_magnetic
implicit none
private
public :: N_ALG_OUT, N_3D_OUT
public :: fused_alg_gideon, fused_3d_gideon

integer(I4P), parameter :: N_ALG_OUT = 8_I4P
integer(I4P), parameter :: N_3D_OUT  = 9_I4P
integer(I4P), parameter :: NL_DEV    = 12_I4P

! 4-panel degree-9 purely algebraic Chebyshev table on [-1, 1] (zero transcendentals -> bitwise host/GPU under nofma)
integer(I4P), parameter :: ALG_NP = 4_I4P
integer(I4P), parameter :: ALG_NC = 10_I4P
real(R_P), parameter :: ALG_KNOTS(ALG_NP + 1_I4P) = [-1.0_R_P, -0.45_R_P, 0.05_R_P, 0.55_R_P, 1.0_R_P]
real(R_P), parameter :: ALG_COEFF(ALG_NC, ALG_NP) = reshape([ &
   0.85_R_P,  0.31_R_P, -0.14_R_P,  0.07_R_P, -0.03_R_P,  0.012_R_P, -0.005_R_P,  0.002_R_P, -0.0008_R_P, 0.0003_R_P, &
   1.02_R_P, -0.27_R_P,  0.18_R_P, -0.06_R_P,  0.025_R_P, -0.011_R_P, 0.004_R_P, -0.0015_R_P, 0.0006_R_P, -0.0002_R_P, &
   0.74_R_P,  0.22_R_P,  0.11_R_P, -0.05_R_P,  0.019_R_P,  0.008_R_P, -0.003_R_P, 0.0011_R_P, -0.0004_R_P, 0.0001_R_P, &
   0.93_R_P, -0.19_R_P, -0.09_R_P,  0.04_R_P, -0.016_R_P,  0.007_R_P, -0.002_R_P, 0.0009_R_P, -0.0003_R_P, 0.0001_R_P], &
   [ALG_NC, ALG_NP])
!$acc declare copyin(ALG_KNOTS, ALG_COEFF)
!$omp declare target(ALG_KNOTS, ALG_COEFF)

contains
   pure subroutine fused_alg_gideon(idx, n_tot, out_vec)
   !< Purely algebraic Clenshaw + GIDEON explicit, deconvolution, dissipation, filter, and tridiagonal compact kernel.
   integer(I4P), intent(in)  :: idx, n_tot
   real(R_P),    intent(out) :: out_vec(N_ALG_OUT)
   type(amos_params_t)       :: par
   real(R_P)                 :: x0, ds, q(-4:4), qa(-3:3), ql(0:NL_DEV+1), rhs(NL_DEV), wk(NL_DEV)
   logical                   :: msk(NL_DEV)
   real(R_P)                 :: d1, d2, pt, diss, flt
   integer(I4P)              :: m, i
   !$acc routine seq
   !$omp declare target

   par = amos_default_params()
   ds  = 0.03125_R_P * par%lx
   x0  = -0.65_R_P + 1.30_R_P * (real(idx - 1_I4P, R_P) / real(max(n_tot - 1_I4P, 1_I4P), R_P))
   do m = -4_I4P, 4_I4P
      q(m) = amos_clenshaw_eval_piecewise(x=x0 + real(m, R_P) * ds, n_panels=ALG_NP, n_coeff=ALG_NC, &
                                          knots=ALG_KNOTS, coeff=ALG_COEFF)
   enddo
   do m = -3_I4P, 3_I4P
      qa(m) = amos_clenshaw_cell_avg_1d(xc=x0 + real(m, R_P) * ds, dx=ds, n_panels=ALG_NP, n_coeff=ALG_NC, &
                                        knots=ALG_KNOTS, coeff=ALG_COEFF)
   enddo
   call gideon_fd_d1_c8(q(-4:4), ds, d1)
   call gideon_fd_d2_c6(q(-3:3), ds, d2)
   call gideon_fv_point_c8(qa(-3:3), pt)
   call gideon_fd_face_diss_c6(q(-2:3), diss)
   call gideon_fd_filter_c6(q(-3:3), flt)

   do i = 0_I4P, NL_DEV + 1_I4P
      ql(i) = amos_clenshaw_eval_piecewise(x=x0 + real(i - 6_I4P, R_P) * (0.5_R_P * ds), &
                                           n_panels=ALG_NP, n_coeff=ALG_NC, knots=ALG_KNOTS, coeff=ALG_COEFF)
   enddo
   do i = 1_I4P, NL_DEV
      msk(i) = .false.
   enddo
   msk(1)      = .true.
   msk(2)      = .true.
   msk(NL_DEV-1) = .true.
   msk(NL_DEV)   = .true.
   rhs(1)      = (ql(2) - ql(0)) / ds
   rhs(2)      = (ql(3) - ql(1)) / ds
   rhs(NL_DEV-1) = (ql(NL_DEV) - ql(NL_DEV-2)) / ds
   rhs(NL_DEV)   = (ql(NL_DEV+1) - ql(NL_DEV-1)) / ds
   do i = 3_I4P, NL_DEV - 2_I4P
      call gideon_fd_d1_p6(ql(i-2:i+2), 0.5_R_P * ds, rhs(i))
   enddo
   call gideon_tri_bounded_masked(NL_DEV, FD_D1_P6_LEFT(1), FD_D1_P6_LEFT(0), FD_D1_P6_LEFT(1), msk, rhs, wk)

   out_vec(1) = d1
   out_vec(2) = d2
   out_vec(3) = pt
   out_vec(4) = diss
   out_vec(5) = flt
   out_vec(6) = rhs(5)
   out_vec(7) = rhs(7)
   out_vec(8) = rhs(9)
   endsubroutine fused_alg_gideon

   pure subroutine fused_3d_gideon(idx, n_tot, out_vec)
   !< Fused 3-D AMOS curved-IB / MHD fields + GIDEON 3-D gradient, divergence, curl, Laplacian, and periodic p8 solve.
   integer(I4P), intent(in)  :: idx, n_tot
   real(R_P),    intent(out) :: out_vec(N_3D_OUT)
   type(amos_params_t)       :: par_ib, par_mhd
   real(R_P)                 :: x0, y0, z0, dxyz(3), h_per, frac
   real(R_P)                 :: tx(-3:3), ty(-3:3), tz(-3:3)
   real(R_P)                 :: bx_x(-3:3), by_y(-3:3), bz_z(-3:3)
   real(R_P)                 :: bx_y(-3:3), bx_z(-3:3), by_x(-3:3), by_z(-3:3), bz_x(-3:3), bz_y(-3:3)
   real(R_P)                 :: pl(NL_DEV), ql(-2:2), rhs(NL_DEV), u1(NL_DEV), u2(NL_DEV), z1(NL_DEV), z2(NL_DEV)
   real(R_P)                 :: grad_t(3), curl_b(3), div_b_num, lap_t
   real(R_P)                 :: rho, u, v, w, p, by, bz, psi, div_ex
   integer(I4P)              :: m, i, ip
   !$acc routine seq
   !$omp declare target

   par_ib         = amos_default_params()
   par_ib%wall_bc = AMOS_WALL_ADIABATIC
   par_ib%geom_a  = 0.35_R_P
   par_ib%geom_b  = 0.28_R_P
   par_ib%geom_c  = 0.24_R_P

   par_mhd         = amos_default_params()
   par_mhd%mode_id = AMOS_MHD_MMS_GLM_TELEGRAPH

   frac    = real(idx - 1_I4P, R_P) / real(max(n_tot - 1_I4P, 1_I4P), R_P)
   x0      = 0.55_R_P + 0.30_R_P * frac
   y0      = -0.45_R_P + 0.25_R_P * (1.0_R_P - frac)
   z0      = 0.42_R_P + 0.20_R_P * frac
   dxyz(1) = 0.020_R_P
   dxyz(2) = 0.017_R_P
   dxyz(3) = 0.023_R_P

   do m = -3_I4P, 3_I4P
      call amos_mms_ns_ib_primitive(x=x0 + real(m, R_P) * dxyz(1), y=y0, z=z0, t=0.1_R_P, params=par_ib, &
                                    rho=rho, u=u, v=v, w=w, p=p, temp=tx(m))
      call amos_mms_ns_ib_primitive(x=x0, y=y0 + real(m, R_P) * dxyz(2), z=z0, t=0.1_R_P, params=par_ib, &
                                    rho=rho, u=u, v=v, w=w, p=p, temp=ty(m))
      call amos_mms_ns_ib_primitive(x=x0, y=y0, z=z0 + real(m, R_P) * dxyz(3), t=0.1_R_P, params=par_ib, &
                                    rho=rho, u=u, v=v, w=w, p=p, temp=tz(m))

      call amos_mms_mhd_magnetic(x=x0 + real(m, R_P) * dxyz(1), y=y0, z=z0, t=0.1_R_P, params=par_mhd, &
                                 bx=bx_x(m), by=by_x(m), bz=bz_x(m), psi=psi, div_b=div_ex)
      call amos_mms_mhd_magnetic(x=x0, y=y0 + real(m, R_P) * dxyz(2), z=z0, t=0.1_R_P, params=par_mhd, &
                                 bx=bx_y(m), by=by_y(m), bz=bz_y(m), psi=psi, div_b=div_ex)
      call amos_mms_mhd_magnetic(x=x0, y=y0, z=z0 + real(m, R_P) * dxyz(3), t=0.1_R_P, params=par_mhd, &
                                 bx=bx_z(m), by=by_z(m), bz=bz_z(m), psi=psi, div_b=div_ex)
   enddo

   call gideon_fd_gradient_c6(tx, ty, tz, dxyz, grad_t)
   call gideon_fd_laplacian_c6(tx, ty, tz, dxyz, lap_t)
   call gideon_fd_divergence_c6(bx_x, by_y, bz_z, dxyz, div_b_num)
   call gideon_fd_curl_c6(by_x, bz_x, bx_y, bz_y, bx_z, by_z, dxyz, curl_b)

   h_per = par_mhd%lx / real(NL_DEV, R_P)
   do i = 1_I4P, NL_DEV
      call amos_mms_mhd_magnetic(x=x0 + real(i - 1_I4P, R_P) * h_per, y=y0, z=z0, t=0.1_R_P, params=par_mhd, &
                                 bx=pl(i), by=by, bz=bz, psi=psi, div_b=div_ex)
   enddo
   do i = 1_I4P, NL_DEV
      do m = -2_I4P, 2_I4P
         ip = 1_I4P + modulo(i - 1_I4P + m, NL_DEV)
         ql(m) = pl(ip)
      enddo
      call gideon_fd_d1_p8(ql, h_per, rhs(i))
   enddo
   call gideon_penta_periodic_const(NL_DEV, FD_D1_P8_LEFT(2), FD_D1_P8_LEFT(1), FD_D1_P8_LEFT(0), &
                                    FD_D1_P8_LEFT(1), FD_D1_P8_LEFT(2), rhs, u1, u2, z1, z2)

   out_vec(1:3) = grad_t(1:3)
   out_vec(4)   = lap_t
   out_vec(5)   = div_b_num
   out_vec(6:8) = curl_b(1:3)
   out_vec(9)   = rhs(6)
   endsubroutine fused_3d_gideon
endmodule gideon_test_amos_kernels

program gideon_test_amos
!< GIDEON verification (A6):
!< 1. 3-D vector calculus (`gradient`, `divergence`, `curl`, `laplacian`, orders `2..10`) asymptotic convergence across
!<    `R8P` and `R16P` on 38-digit `AMOS` curved-IB NS, GLM-MHD, and PEC-cavity EM fields + discrete vector identities
!<    `div_h(curl_h A) == 0` and `curl_h(grad_h T) == 0` across `R4P`, `R8P`, `R16P`;
!< 2. 1-D deconvolution (`gideon_fv_point_c{4..12}`, `gideon_fd_average_c{4..12}`) in `R8P`/`R16P`, plus the 3-D FV
!<    transverse-averaging ceiling (`O(h^2)` on raw 3-D cell averages) vs full `O(h^p)` restoration (`p = 4, 6, 8`)
!<    under 3-D tensor-product `gideon_fv_point_c{p}` deconvolution;
!< 3. Multi-scale Clenshaw boundary-layer (`amos_ode_bl`, M = 2.0 & 4.0) and visco-resistive MHD (`amos_ode_mhd`,
!<    tearing & Becker shock) viscous node/face derivatives, wall-shear/heat-flux extrapolations, and periodic/bounded
!<    Padé compact (`p4..p10`) vs explicit resolving power;
!< 4. Fused `AMOS + GIDEON` dual-GPU loops (`N = 2048`) across OpenACC (`nofma` bitwise `0` differing bits, `R8P`,
!<    `R4P`) and mandatory OpenMP GPU target offload (`OMP_TARGET_OFFLOAD=MANDATORY`).
#if defined(DEV_OMP)
use omp_lib, only : omp_get_num_devices, omp_is_initial_device
#endif
use iso_fortran_env,          only : I1 => int8
use penf,                     only : I4P, R8P, R_P
use gideon
use amos
use gideon_test_amos_kernels, only : N_ALG_OUT, N_3D_OUT, fused_alg_gideon, fused_3d_gideon
implicit none

! 6-point Gauss-Legendre rule on [-1, 1] (exact up to degree 11 -> O(h^12), 38-digit literals for R16P deconvolution)
real(R_P), parameter :: GL6_X(6) = [ &
   -0.93246951420315202781230155449399460913_R_P, &
   -0.66120938646626451366139959501990534701_R_P, &
   -0.23861918608319690863050172168071193542_R_P, &
    0.23861918608319690863050172168071193542_R_P, &
    0.66120938646626451366139959501990534701_R_P, &
    0.93246951420315202781230155449399460913_R_P ]
real(R_P), parameter :: GL6_W(6) = [ &
    0.17132449237917034504029614217273289355_R_P, &
    0.36076157304813860756983351383771611166_R_P, &
    0.46791393457269104738987034398955099479_R_P, &
    0.46791393457269104738987034398955099479_R_P, &
    0.36076157304813860756983351383771611166_R_P, &
    0.17132449237917034504029614217273289355_R_P ]

integer(I4P)    :: checks, fails, measured_3d, unres_3d, measured_dec, unres_dec, measured_cmp, unres_cmp
integer(I4P)    :: gpu_alg_bitwise, gpu_alg_total
real(R_P)       :: gpu_worst_rel
logical         :: report, is_r16, is_r4
character(4096) :: report_dir
integer         :: rlen, ucsv, ios

checks          = 0_I4P
fails           = 0_I4P
measured_3d     = 0_I4P
unres_3d        = 0_I4P
measured_dec    = 0_I4P
unres_dec       = 0_I4P
measured_cmp    = 0_I4P
unres_cmp       = 0_I4P
gpu_alg_bitwise = 0_I4P
gpu_alg_total   = 0_I4P
gpu_worst_rel   = 0.0_R_P

is_r16 = (storage_size(1.0_R_P) >= 100)
is_r4  = (storage_size(1.0_R_P) <= 32)

call get_environment_variable('GIDEON_REPORT_DIR', report_dir, length=rlen)
report = (rlen > 0)
if (report) then
   open(newunit=ucsv, file=trim(report_dir)//'/amos-a6-r'//kind_tag()//'.csv', action='write', status='replace', &
        iostat=ios)
   if (ios /= 0) error stop 'gideon_test_amos: cannot open report CSV'
   write(ucsv, '(A)') 'section,name,order,step_idx,h,error,aux'
endif

call check_3d_orders_and_identities
call check_deconv_and_3d_fv_transverse
call check_clenshaw_bl_mhd_and_compact
call check_dual_gpu_offload

if (report) close(ucsv)

print '(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,ES9.2,A,I0)', &
   'gideon_test_amos: ', checks, ' checks, 3D measured ', measured_3d, '/', measured_3d + unres_3d, &
   ', deconv+compact measured ', measured_dec + measured_cmp, ', GPU alg bitwise ', gpu_alg_bitwise, '/', &
   gpu_alg_total, ', GPU worst rel ', gpu_worst_rel, ', failures ', fails
if (fails > 0_I4P) error stop 'gideon_test_amos: failed'
print '(A)', 'gideon_test_amos: ok'

contains
   function kind_tag() result(tag)
   !< Working precision bit width string: 32, 64, or 128.
   character(:), allocatable :: tag
   character(8)              :: buf
   write(buf, '(I0)') storage_size(1.0_R_P)
   tag = trim(buf)
   endfunction kind_tag

   subroutine find_plateau(nsteps, e, floor_arr, h_arr, h_max, kbest, p1, p2)
   !< Locate finest 3-step resolved asymptotic plateau (|p(k) - p(k+1)| <= 0.25).
   integer(I4P), intent(in)  :: nsteps
   real(R_P),    intent(in)  :: e(nsteps), floor_arr(nsteps), h_arr(nsteps), h_max
   integer(I4P), intent(out) :: kbest
   real(R_P),    intent(out) :: p1, p2
   logical                   :: ok(nsteps)
   real(R_P)                 :: p(nsteps)
   integer(I4P)              :: k

   kbest = 0_I4P
   p1    = 0.0_R_P
   p2    = 0.0_R_P
   p     = 0.0_R_P
   do k = 1_I4P, nsteps
      ok(k) = (e(k) > 10.0_R_P * floor_arr(k)) .and. (h_arr(k) <= h_max)
   enddo
   do k = 1_I4P, nsteps - 1_I4P
      if (ok(k) .and. ok(k + 1_I4P)) then
         p(k) = log(e(k) / e(k + 1_I4P)) / log(2.0_R_P)
      endif
   enddo
   do k = 1_I4P, nsteps - 2_I4P
      if (ok(k) .and. ok(k + 1_I4P) .and. ok(k + 2_I4P)) then
         if (abs(p(k) - p(k + 1_I4P)) <= 0.25_R_P) then
            kbest = k
            p1    = p(k)
            p2    = p(k + 1_I4P)
         endif
      endif
   enddo
   endsubroutine find_plateau

   subroutine check_3d_orders_and_identities
   !< Block 1: 3-D gradient, divergence, curl, Laplacian asymptotic orders (R8P & R16P) + discrete vector identities.
   integer(I4P), parameter :: KMAX = 11_I4P
   integer(I4P), parameter :: ORDERS(5) = [2_I4P, 4_I4P, 6_I4P, 8_I4P, 10_I4P]
   character(*), parameter :: OP_NAMES(4) = ['fd_gradient ', 'fd_divergenc', 'fd_curl     ', 'fd_laplacian']
   type(amos_params_t)     :: par_ib, par_mhd, par_em
   real(R_P), parameter    :: X0 = 0.67_R_P, Y0 = -0.41_R_P, Z0 = 0.53_R_P, T0 = 0.13_R_P
   real(R_P), parameter    :: XE = 0.31_R_P, YE = 0.44_R_P, ZE = 0.37_R_P
   real(R_P)               :: h_arr(KMAX), e_op(KMAX, 4), fl_op(KMAX, 4), dxyz(3), h, p1, p2
   real(R_P)               :: tx(-5:5), ty(-5:5), tz(-5:5)
   real(R_P)               :: bxx(-5:5), byy(-5:5), bzz(-5:5)
   real(R_P)               :: e_by_x(-5:5), e_bz_x(-5:5), e_bx_y(-5:5), e_bz_y(-5:5), e_bx_z(-5:5), e_by_z(-5:5)
   real(R_P)               :: ax_x(-5:5), ax_y(-5:5), ax_z(-5:5)
   real(R_P)               :: rho, u, v, w, pr, temp_ex, du_ex(3, 3), grad_t_ex(3), div_b_ex
   real(R_P)               :: bx, by, bz, psi, a0(3), b0(3), j0(3), av(3), bv(3), jv(3)
   real(R_P)               :: g_num(3), c_num(3), div_num, lap_num, scale_w
   real(R_P)               :: cx_x(-5:5), cy_y(-5:5), cz_z(-5:5), ctmp(3)
   real(R_P)               :: gy_x(-5:5), gz_x(-5:5), gx_y(-5:5), gz_y(-5:5), gx_z(-5:5), gy_z(-5:5), gtmp(3)
   real(R_P)               :: ax_loc(-5:5), ay_loc(-5:5), az_loc(-5:5), ay_x(-5:5), az_x(-5:5), ax_y2(-5:5)
   real(R_P)               :: az_y(-5:5), ax_z2(-5:5), ay_z(-5:5)
   integer(I4P)            :: io, ord, s, k, ksteps, m, n, iop, kbest

   par_ib         = amos_default_params()
   par_ib%wall_bc = AMOS_WALL_ADIABATIC
   par_ib%geom_a  = 0.42_R_P
   par_ib%geom_b  = 0.33_R_P
   par_ib%geom_c  = 0.26_R_P

   par_mhd         = amos_default_params()
   par_mhd%mode_id = AMOS_MHD_MMS_GLM_TELEGRAPH

   par_em         = amos_default_params()
   par_em%mode_id = AMOS_CAVITY_COIL_GAUSSIAN
   par_em%lx      = 1.0_R_P
   par_em%ly      = 1.1_R_P
   par_em%lz      = 0.9_R_P
   par_em%cx      = 0.50_R_P
   par_em%cy      = 0.55_R_P
   par_em%cz      = 0.45_R_P
   par_em%geom_a  = 0.14_R_P
   par_em%geom_c  = 0.14_R_P

   call amos_mms_ns_ib_primitive_grads(x=X0, y=Y0, z=Z0, t=T0, params=par_ib, &
                                       rho=rho, u=u, v=v, w=w, p=pr, temp=temp_ex, du=du_ex, grad_t=grad_t_ex)
   call amos_mms_mhd_magnetic(x=X0, y=Y0, z=Z0, t=T0, params=par_mhd, &
                              bx=bx, by=by, bz=bz, psi=psi, div_b=div_b_ex)
   call amos_em_pec_cavity_coil_abj(x=XE, y=YE, z=ZE, params=par_em, a_vec=a0, b_vec=b0, j_vec=j0)

   do io = 1_I4P, 5_I4P
      ord    = ORDERS(io)
      s      = ord / 2_I4P
      ksteps = 0_I4P
      e_op   = 0.0_R_P
      fl_op  = 0.0_R_P
      h_arr  = 0.0_R_P
      scale_w = real(2_I4P * ord, R_P)

      do k = 1_I4P, KMAX
         h = 0.06_R_P * (0.5_R_P ** (k - 1_I4P))
         if (is_r4 .and. k > 6_I4P) exit
         if ((XE - real(s, R_P) * 1.15_R_P * h <= 0.01_R_P) .or. &
             (ZE + real(s, R_P) * 1.15_R_P * h >= par_em%lz - 0.01_R_P)) cycle
         ksteps     = ksteps + 1_I4P
         h_arr(ksteps) = h
         dxyz       = [h, 0.85_R_P * h, 1.15_R_P * h]

         do m = -s, s
            call amos_mms_ns_ib_primitive(x=X0 + real(m, R_P) * dxyz(1), y=Y0, z=Z0, t=T0, params=par_ib, &
                                          rho=rho, u=u, v=v, w=w, p=pr, temp=tx(m))
            call amos_mms_ns_ib_primitive(x=X0, y=Y0 + real(m, R_P) * dxyz(2), z=Z0, t=T0, params=par_ib, &
                                          rho=rho, u=u, v=v, w=w, p=pr, temp=ty(m))
            call amos_mms_ns_ib_primitive(x=X0, y=Y0, z=Z0 + real(m, R_P) * dxyz(3), t=T0, params=par_ib, &
                                          rho=rho, u=u, v=v, w=w, p=pr, temp=tz(m))

            call amos_mms_mhd_magnetic(x=X0 + real(m, R_P) * dxyz(1), y=Y0, z=Z0, t=T0, params=par_mhd, &
                                       bx=bxx(m), by=by, bz=bz, psi=psi, div_b= rho)
            call amos_mms_mhd_magnetic(x=X0, y=Y0 + real(m, R_P) * dxyz(2), z=Z0, t=T0, params=par_mhd, &
                                       bx=bx, by=byy(m), bz=bz, psi=psi, div_b=rho)
            call amos_mms_mhd_magnetic(x=X0, y=Y0, z=Z0 + real(m, R_P) * dxyz(3), t=T0, params=par_mhd, &
                                       bx=bx, by=by, bz=bzz(m), psi=psi, div_b=rho)

            call amos_em_pec_cavity_coil_abj(x=XE + real(m, R_P) * dxyz(1), y=YE, z=ZE, params=par_em, &
                                             a_vec=av, b_vec=bv, j_vec=jv)
            ax_x(m)   = av(1)
            e_by_x(m) = bv(2)
            e_bz_x(m) = bv(3)
            call amos_em_pec_cavity_coil_abj(x=XE, y=YE + real(m, R_P) * dxyz(2), z=ZE, params=par_em, &
                                             a_vec=av, b_vec=bv, j_vec=jv)
            ax_y(m)   = av(1)
            e_bx_y(m) = bv(1)
            e_bz_y(m) = bv(3)
            call amos_em_pec_cavity_coil_abj(x=XE, y=YE, z=ZE + real(m, R_P) * dxyz(3), params=par_em, &
                                             a_vec=av, b_vec=bv, j_vec=jv)
            ax_z(m)   = av(1)
            e_bx_z(m) = bv(1)
            e_by_z(m) = bv(2)
         enddo

         call gideon_fd_gradient_c(ord, tx(-s:s), ty(-s:s), tz(-s:s), dxyz, g_num)
         call gideon_fd_divergence_c(ord, bxx(-s:s), byy(-s:s), bzz(-s:s), dxyz, div_num)
         call gideon_fd_curl_c(ord, e_by_x(-s:s), e_bz_x(-s:s), e_bx_y(-s:s), e_bz_y(-s:s), &
                               e_bx_z(-s:s), e_by_z(-s:s), dxyz, c_num)
         call gideon_fd_laplacian_c(ord, ax_x(-s:s), ax_y(-s:s), ax_z(-s:s), dxyz, lap_num)

         e_op(ksteps, 1)  = maxval(abs(g_num - grad_t_ex))
         e_op(ksteps, 2)  = abs(div_num - div_b_ex)
         e_op(ksteps, 3)  = maxval(abs(c_num - par_em%mu0_em * j0))
         e_op(ksteps, 4)  = abs(lap_num - (-par_em%mu0_em * j0(1)))

         fl_op(ksteps, 1) = epsilon(1.0_R_P) * (scale_w * maxval(abs(tx(-s:s))) / dxyz(2) + maxval(abs(grad_t_ex)))
         fl_op(ksteps, 2) = epsilon(1.0_R_P) * (3.0_R_P * scale_w / dxyz(2) + abs(div_b_ex))
         fl_op(ksteps, 3) = epsilon(1.0_R_P) * (2.0_R_P * scale_w * maxval(abs(b0)) / dxyz(2) + &
                                                par_em%mu0_em * maxval(abs(j0)))
         fl_op(ksteps, 4) = epsilon(1.0_R_P) * (6.0_R_P * scale_w * maxval(abs(a0)) / (dxyz(2) * dxyz(2)) + &
                                                par_em%mu0_em * abs(j0(1)))
      enddo

      do iop = 1_I4P, 4_I4P
         checks = checks + 1_I4P
         call find_plateau(ksteps, e_op(1:ksteps, iop), fl_op(1:ksteps, iop), h_arr(1:ksteps), &
                           0.08_R_P / real(s, R_P), kbest, p1, p2)
         if (report) then
            do k = 1_I4P, ksteps
               write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
                  '3d_order', trim(OP_NAMES(iop)), ord, k, real(h_arr(k), R8P), &
                  real(e_op(k, iop), R8P), real(fl_op(k, iop), R8P)
            enddo
         endif
         if (kbest == 0_I4P) then
            unres_3d = unres_3d + 1_I4P
            if (is_r16) then
               fails = fails + 1_I4P
               print '(A,A,A,I0)', 'UNRESOLVED IN R16P: 3D ', trim(OP_NAMES(iop)), ' c', ord
            endif
         else
            measured_3d = measured_3d + 1_I4P
            if (min(p1, p2) < real(ord, R_P) - 0.25_R_P) then
               fails = fails + 1_I4P
               print '(A,A,A,I0,A,2F7.3)', '3D ORDER FAIL ', trim(OP_NAMES(iop)), ' c', ord, ': ', p1, p2
            endif
         endif
      enddo

      ! Discrete 3-D vector calculus identities at fixed anisotropic steps (R4P, R8P, R16P):
      ! (a) div_h(curl_h A_mms) == 0, (b) curl_h(grad_h T_ib) == 0
      dxyz = [0.031_R_P, 0.027_R_P, 0.036_R_P]
      do n = -s, s
         ! curl_x at (X0 + n*dx, Y0, Z0), curl_y at (X0, Y0 + n*dy, Z0), curl_z at (X0, Y0, Z0 + n*dz)
         do m = -s, s
            call amos_mms_mhd_vector_potential(X0 + real(n + m, R_P)*dxyz(1), Y0, Z0, T0, par_mhd, &
                                               ax_loc(m), ay_x(m), az_x(m))
            call amos_mms_mhd_vector_potential(X0 + real(n, R_P)*dxyz(1), Y0 + real(m, R_P)*dxyz(2), Z0, T0, par_mhd, &
                                               ax_y2(m), ay_loc(m), az_y(m))
            call amos_mms_mhd_vector_potential(X0 + real(n, R_P)*dxyz(1), Y0, Z0 + real(m, R_P)*dxyz(3), T0, par_mhd, &
                                               ax_z2(m), ay_z(m), az_loc(m))
         enddo
         call gideon_fd_curl_c(ord, ay_x(-s:s), az_x(-s:s), ax_y2(-s:s), az_y(-s:s), ax_z2(-s:s), ay_z(-s:s), dxyz, ctmp)
         cx_x(n) = ctmp(1)

         do m = -s, s
            call amos_mms_mhd_vector_potential(X0 + real(m, R_P)*dxyz(1), Y0 + real(n, R_P)*dxyz(2), Z0, T0, par_mhd, &
                                               ax_loc(m), ay_x(m), az_x(m))
            call amos_mms_mhd_vector_potential(X0, Y0 + real(n + m, R_P)*dxyz(2), Z0, T0, par_mhd, &
                                               ax_y2(m), ay_loc(m), az_y(m))
            call amos_mms_mhd_vector_potential(X0, Y0 + real(n, R_P)*dxyz(2), Z0 + real(m, R_P)*dxyz(3), T0, par_mhd, &
                                               ax_z2(m), ay_z(m), az_loc(m))
         enddo
         call gideon_fd_curl_c(ord, ay_x(-s:s), az_x(-s:s), ax_y2(-s:s), az_y(-s:s), ax_z2(-s:s), ay_z(-s:s), dxyz, ctmp)
         cy_y(n) = ctmp(2)

         do m = -s, s
            call amos_mms_mhd_vector_potential(X0 + real(m, R_P)*dxyz(1), Y0, Z0 + real(n, R_P)*dxyz(3), T0, par_mhd, &
                                               ax_loc(m), ay_x(m), az_x(m))
            call amos_mms_mhd_vector_potential(X0, Y0 + real(m, R_P)*dxyz(2), Z0 + real(n, R_P)*dxyz(3), T0, par_mhd, &
                                               ax_y2(m), ay_loc(m), az_y(m))
            call amos_mms_mhd_vector_potential(X0, Y0, Z0 + real(n + m, R_P)*dxyz(3), T0, par_mhd, &
                                               ax_z2(m), ay_z(m), az_loc(m))
         enddo
         call gideon_fd_curl_c(ord, ay_x(-s:s), az_x(-s:s), ax_y2(-s:s), az_y(-s:s), ax_z2(-s:s), ay_z(-s:s), dxyz, ctmp)
         cz_z(n) = ctmp(3)

         ! grad_y, grad_z along x; grad_x, grad_z along y; grad_x, grad_y along z
         do m = -s, s
            call amos_mms_ns_ib_primitive(X0 + real(n + m, R_P)*dxyz(1), Y0, Z0, T0, par_ib, rho, u, v, w, pr, tx(m))
            call amos_mms_ns_ib_primitive(X0 + real(n, R_P)*dxyz(1), Y0 + real(m, R_P)*dxyz(2), Z0, T0, par_ib, &
                                          rho, u, v, w, pr, ty(m))
            call amos_mms_ns_ib_primitive(X0 + real(n, R_P)*dxyz(1), Y0, Z0 + real(m, R_P)*dxyz(3), T0, par_ib, &
                                          rho, u, v, w, pr, tz(m))
         enddo
         call gideon_fd_gradient_c(ord, tx(-s:s), ty(-s:s), tz(-s:s), dxyz, gtmp)
         gy_x(n) = gtmp(2)
         gz_x(n) = gtmp(3)

         do m = -s, s
            call amos_mms_ns_ib_primitive(X0 + real(m, R_P)*dxyz(1), Y0 + real(n, R_P)*dxyz(2), Z0, T0, par_ib, &
                                          rho, u, v, w, pr, tx(m))
            call amos_mms_ns_ib_primitive(X0, Y0 + real(n + m, R_P)*dxyz(2), Z0, T0, par_ib, rho, u, v, w, pr, ty(m))
            call amos_mms_ns_ib_primitive(X0, Y0 + real(n, R_P)*dxyz(2), Z0 + real(m, R_P)*dxyz(3), T0, par_ib, &
                                          rho, u, v, w, pr, tz(m))
         enddo
         call gideon_fd_gradient_c(ord, tx(-s:s), ty(-s:s), tz(-s:s), dxyz, gtmp)
         gx_y(n) = gtmp(1)
         gz_y(n) = gtmp(3)

         do m = -s, s
            call amos_mms_ns_ib_primitive(X0 + real(m, R_P)*dxyz(1), Y0, Z0 + real(n, R_P)*dxyz(3), T0, par_ib, &
                                          rho, u, v, w, pr, tx(m))
            call amos_mms_ns_ib_primitive(X0, Y0 + real(m, R_P)*dxyz(2), Z0 + real(n, R_P)*dxyz(3), T0, par_ib, &
                                          rho, u, v, w, pr, ty(m))
            call amos_mms_ns_ib_primitive(X0, Y0, Z0 + real(n + m, R_P)*dxyz(3), T0, par_ib, rho, u, v, w, pr, tz(m))
         enddo
         call gideon_fd_gradient_c(ord, tx(-s:s), ty(-s:s), tz(-s:s), dxyz, gtmp)
         gx_z(n) = gtmp(1)
         gy_z(n) = gtmp(2)
      enddo
      call gideon_fd_divergence_c(ord, cx_x(-s:s), cy_y(-s:s), cz_z(-s:s), dxyz, div_num)
      call gideon_fd_curl_c(ord, gy_x(-s:s), gz_x(-s:s), gx_y(-s:s), gz_y(-s:s), gx_z(-s:s), gy_z(-s:s), dxyz, c_num)

      checks = checks + 2_I4P
      if (abs(div_num) > 64.0_R_P * epsilon(1.0_R_P) * real(ord * ord, R_P) / (dxyz(2) * dxyz(2))) then
         fails = fails + 1_I4P
         print '(A,I0,1X,ES12.4)', 'DIV(CURL) FAIL c', ord, div_num
      endif
      if (maxval(abs(c_num)) > 64.0_R_P * epsilon(1.0_R_P) * real(ord * ord, R_P) * abs(temp_ex) / &
          (dxyz(2) * dxyz(2))) then
         fails = fails + 1_I4P
         print '(A,I0,1X,ES12.4)', 'CURL(GRAD) FAIL c', ord, maxval(abs(c_num))
      endif
   enddo
   endsubroutine check_3d_orders_and_identities

   pure function ray_func(s_coord, par_ib) result(val)
   !< Smooth non-periodic 38-digit curved-IB temperature along an oblique 3-D ray.
   real(R_P),           intent(in) :: s_coord
   type(amos_params_t), intent(in) :: par_ib
   real(R_P)                       :: val
   real(R_P)                       :: rho, u, v, w, pr
   call amos_mms_ns_ib_primitive(x=0.62_R_P + 0.6_R_P * s_coord, y=-0.39_R_P - 0.5_R_P * s_coord, &
                                 z=0.51_R_P + 0.62449979983983982058468931209397920994_R_P * s_coord, &
                                 t=0.07_R_P, params=par_ib, rho=rho, u=u, v=v, w=w, p=pr, temp=val)
   endfunction ray_func

   pure function ray_avg_exact(sc, ds, par_ib) result(avg)
   !< 2-subcell Richardson 6-pt Gauss-Legendre 1-D cell average (O(ds^14), exact to R16P round-off for c4..c12).
   real(R_P),           intent(in) :: sc, ds
   type(amos_params_t), intent(in) :: par_ib
   real(R_P)                       :: avg
   real(R_P)                       :: a_full, a_left, a_right, a_two, half_ds
   integer(I4P)                    :: q
   a_full  = 0.0_R_P
   a_left  = 0.0_R_P
   a_right = 0.0_R_P
   half_ds = 0.5_R_P * ds
   do q = 1_I4P, 6_I4P
      a_full  = a_full  + GL6_W(q) * ray_func(sc + 0.5_R_P * ds * GL6_X(q), par_ib)
      a_left  = a_left  + GL6_W(q) * ray_func((sc - 0.25_R_P * ds) + 0.25_R_P * ds * GL6_X(q), par_ib)
      a_right = a_right + GL6_W(q) * ray_func((sc + 0.25_R_P * ds) + 0.25_R_P * ds * GL6_X(q), par_ib)
   enddo
   a_full = 0.5_R_P * a_full
   a_two  = 0.25_R_P * (a_left + a_right)
   avg    = (4096.0_R_P * a_two - a_full) / 4095.0_R_P
   endfunction ray_avg_exact

   pure subroutine cell_avg_3d_gl6_ib(xc, yc, zc, dxyz, par_ib, t_avg, u_avg, grad_avg, ugradt_avg)
   !< 216-node 6-pt tensor Gauss-Legendre 3-D volume cell average of T, u, grad(T), and nonlinear u * grad(T).
   real(R_P),           intent(in)  :: xc, yc, zc, dxyz(3)
   type(amos_params_t), intent(in)  :: par_ib
   real(R_P),           intent(out) :: t_avg, u_avg, grad_avg(3), ugradt_avg(3)
   real(R_P)                        :: xq, yq, zq, w3, rho, u, v, w, pr, tp, du(3, 3), gt(3)
   integer(I4P)                     :: ix, iy, iz
   t_avg      = 0.0_R_P
   u_avg      = 0.0_R_P
   grad_avg   = 0.0_R_P
   ugradt_avg = 0.0_R_P
   do iz = 1_I4P, 6_I4P
      zq = zc + 0.5_R_P * dxyz(3) * GL6_X(iz)
      do iy = 1_I4P, 6_I4P
         yq = yc + 0.5_R_P * dxyz(2) * GL6_X(iy)
         do ix = 1_I4P, 6_I4P
            xq = xc + 0.5_R_P * dxyz(1) * GL6_X(ix)
            w3 = 0.125_R_P * GL6_W(ix) * GL6_W(iy) * GL6_W(iz)
            call amos_mms_ns_ib_primitive_grads(x=xq, y=yq, z=zq, t=0.11_R_P, params=par_ib, &
                                                rho=rho, u=u, v=v, w=w, p=pr, temp=tp, du=du, grad_t=gt)
            t_avg      = t_avg      + w3 * tp
            u_avg      = u_avg      + w3 * u
            grad_avg   = grad_avg   + w3 * gt
            ugradt_avg = ugradt_avg + w3 * (u * gt)
         enddo
      enddo
   enddo
   endsubroutine cell_avg_3d_gl6_ib

   pure subroutine deconv_1d(ord, s_half, q_in, v_out)
   !< Dispatch 1-D FV->FD point deconvolution `gideon_fv_point_c{4..12}`.
   integer(I4P), intent(in)  :: ord, s_half
   real(R_P),    intent(in)  :: q_in(-s_half:s_half)
   real(R_P),    intent(out) :: v_out
   select case (ord)
   case (4_I4P)  ; call gideon_fv_point_c4(q_in(-1:1), v_out)
   case (6_I4P)  ; call gideon_fv_point_c6(q_in(-2:2), v_out)
   case (8_I4P)  ; call gideon_fv_point_c8(q_in(-3:3), v_out)
   case (10_I4P) ; call gideon_fv_point_c10(q_in(-4:4), v_out)
   case (12_I4P) ; call gideon_fv_point_c12(q_in(-5:5), v_out)
   case default  ; v_out = 0.0_R_P
   endselect
   endsubroutine deconv_1d

   pure subroutine avg_1d(ord, s_half, q_in, v_out)
   !< Dispatch 1-D FD->FV cell averaging `gideon_fd_average_c{4..12}`.
   integer(I4P), intent(in)  :: ord, s_half
   real(R_P),    intent(in)  :: q_in(-s_half:s_half)
   real(R_P),    intent(out) :: v_out
   select case (ord)
   case (4_I4P)  ; call gideon_fd_average_c4(q_in(-1:1), v_out)
   case (6_I4P)  ; call gideon_fd_average_c6(q_in(-2:2), v_out)
   case (8_I4P)  ; call gideon_fd_average_c8(q_in(-3:3), v_out)
   case (10_I4P) ; call gideon_fd_average_c10(q_in(-4:4), v_out)
   case (12_I4P) ; call gideon_fd_average_c12(q_in(-5:5), v_out)
   case default  ; v_out = 0.0_R_P
   endselect
   endsubroutine avg_1d

   subroutine check_deconv_and_3d_fv_transverse
   !< Block 2: 1-D deconvolution orders `c4..c12` + 3-D FV linear commutativity vs nonlinear-product `O(h^2)` ceiling
   !< and full `O(h^p)` restoration under 3-D tensor-product deconvolution (`p = 4, 6, 8`).
   integer(I4P), parameter :: KMAX = 10_I4P
   integer(I4P), parameter :: DEC_ORD(5) = [4_I4P, 6_I4P, 8_I4P, 10_I4P, 12_I4P]
   integer(I4P), parameter :: FV3_ORD(3) = [4_I4P, 6_I4P, 8_I4P]
   integer(I4P), parameter :: K3 = 4_I4P
   type(amos_params_t)     :: par_ib
   real(R_P)               :: h_arr(KMAX), e_pt(KMAX), e_av(KMAX), fl_arr(KMAX), qa(-5:5), qp(-5:5)
   real(R_P)               :: h, v_num, v_ex_pt, v_ex_av, p1, p2, dxyz(3)
   real(R_P)               :: cube(-8:8, -8:8, -8:8), ucube(-8:8, -8:8, -8:8)
   real(R_P)               :: yz_pt(-8:8, -8:8, -8:8), z_pt(-8:8, -8:8, -8:8)
   real(R_P)               :: pt3(-5:5, -5:5, -5:5), upt3(-3:3, -3:3, -3:3)
   real(R_P)               :: qf_pt(-4:4, -4:4, -4:4, 3), qf_x(-4:4, -4:4, 3), qf_xy(-4:4, 3)
   real(R_P)               :: g_raw(3), g_dec(3), qf_raw(3), qf_dec(3), g_ex_pt(3), g_ex_avg(3), qf_ex_avg(3)
   real(R_P)               :: g_dummy(3), qf_dummy(3), t_ex, rho, u, v, w, pr, du(3, 3)
   real(R_P)               :: bx1(-8:8), by1(-8:8), bz1(-8:8)
   real(R_P)               :: e_lin_avg(K3), e_raw_pt(K3), e_dec_pt(K3), e_nl_raw(K3), e_nl_dec(K3)
   real(R_P)               :: p_lin, p_raw, p_dec, p_nl_raw, p_nl_dec
   integer(I4P)            :: io, ord, s, sd, wh, wh2, k, ksteps, kbest, m, ix, iy, iz, c, ip_l

   par_ib         = amos_default_params()
   par_ib%wall_bc = AMOS_WALL_ADIABATIC
   par_ib%geom_a  = 0.40_R_P
   par_ib%geom_b  = 0.32_R_P
   par_ib%geom_c  = 0.27_R_P
   v_ex_pt        = ray_func(0.0_R_P, par_ib)

   ! 2A: 1-D gideon_fv_point_c{4..12} and gideon_fd_average_c{4..12}
   do io = 1_I4P, 5_I4P
      ord    = DEC_ORD(io)
      s      = (ord - 2_I4P) / 2_I4P
      ksteps = 0_I4P
      do k = 1_I4P, KMAX
         h = 0.08_R_P * (0.5_R_P ** (k - 1_I4P))
         if (is_r4 .and. k > 6_I4P) exit
         ksteps         = ksteps + 1_I4P
         h_arr(ksteps)  = h
         do m = -s, s
            qa(m) = ray_avg_exact(real(m, R_P) * h, h, par_ib)
            qp(m) = ray_func(real(m, R_P) * h, par_ib)
         enddo
         v_ex_av        = qa(0)
         call deconv_1d(ord, s, qa(-s:s), v_num)
         e_pt(ksteps)   = abs(v_num - v_ex_pt)
         call avg_1d(ord, s, qp(-s:s), v_num)
         e_av(ksteps)   = abs(v_num - v_ex_av)
         fl_arr(ksteps) = 4.0_R_P * epsilon(1.0_R_P) * abs(v_ex_pt) * real(s + 1_I4P, R_P)
      enddo

      if (report) then
         do k = 1_I4P, ksteps
            write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
               '1d_deconv', 'fv_point_c', ord, k, real(h_arr(k), R8P), real(e_pt(k), R8P), real(fl_arr(k), R8P)
            write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
               '1d_deconv', 'fd_average_c', ord, k, real(h_arr(k), R8P), real(e_av(k), R8P), real(fl_arr(k), R8P)
         enddo
      endif

      checks = checks + 2_I4P
      call find_plateau(ksteps, e_pt(1:ksteps), fl_arr(1:ksteps), h_arr(1:ksteps), 0.10_R_P, kbest, p1, p2)
      if (kbest == 0_I4P) then
         unres_dec = unres_dec + 1_I4P
         if (is_r16) then
            fails = fails + 1_I4P
            print '(A,I0)', 'UNRESOLVED IN R16P: fv_point_c', ord
         endif
      else
         measured_dec = measured_dec + 1_I4P
         if (min(p1, p2) < real(ord, R_P) - 0.25_R_P) then
            fails = fails + 1_I4P
            print '(A,I0,A,2F7.3)', 'DECONV ORDER FAIL fv_point_c', ord, ': ', p1, p2
         endif
      endif

      call find_plateau(ksteps, e_av(1:ksteps), fl_arr(1:ksteps), h_arr(1:ksteps), 0.10_R_P, kbest, p1, p2)
      if (kbest == 0_I4P) then
         unres_dec = unres_dec + 1_I4P
         if (is_r16) then
            fails = fails + 1_I4P
            print '(A,I0)', 'UNRESOLVED IN R16P: fd_average_c', ord
         endif
      else
         measured_dec = measured_dec + 1_I4P
         if (min(p1, p2) < real(ord, R_P) - 0.25_R_P) then
            fails = fails + 1_I4P
            print '(A,I0,A,2F7.3)', 'DECONV ORDER FAIL fd_average_c', ord, ': ', p1, p2
         endif
      endif
   enddo

   ! 2B: 3-D FV linear commutativity vs point/nonlinear-flux O(h^2) ceiling & 3-D tensor deconvolution O(h^p)
   if (.not. is_r4) then
      call amos_mms_ns_ib_primitive_grads(x=0.66_R_P, y=-0.42_R_P, z=0.52_R_P, t=0.11_R_P, params=par_ib, &
                                          rho=rho, u=u, v=v, w=w, p=pr, temp=t_ex, du=du, grad_t=g_ex_pt)
      do io = 1_I4P, 3_I4P
         ord = FV3_ORD(io)
         s   = ord / 2_I4P
         sd  = (ord - 2_I4P) / 2_I4P
         wh  = s + sd
         wh2 = merge(s + 2_I4P * sd, wh, ord <= 6_I4P)
         do k = 1_I4P, K3
            h     = 0.040_R_P * (0.5_R_P ** (k - 1_I4P))
            dxyz  = [h, 0.90_R_P * h, 1.10_R_P * h]
            cube  = 0.0_R_P
            ucube = 0.0_R_P
            ! Evaluate true 3-D volume cell averages on the cross-shaped union of cells needed to deconvolve:
            ! (i) the 3 axes (-s:s, 0, 0), (0, -s:s, 0), (0, 0, -s:s) for ord = 4, 6, 8;
            ! (ii) the (-s-sd:s+sd) axis wings (requiring +/- (s + 2*sd)) for nonlinear flux re-averaging on ord = 4, 6.
            do iz = -wh2, wh2
               do iy = -wh2, wh2
                  do ix = -wh2, wh2
                     if ((ord <= 6_I4P .and. ( &
                           (abs(iy) <= 2_I4P * sd .and. abs(iz) <= 2_I4P * sd) .or. &
                           (abs(ix) <= 2_I4P * sd .and. abs(iz) <= 2_I4P * sd) .or. &
                           (abs(ix) <= 2_I4P * sd .and. abs(iy) <= 2_I4P * sd))) .or. &
                         (abs(ix) <= wh .and. abs(iy) <= sd .and. abs(iz) <= sd) .or. &
                         (abs(iy) <= wh .and. abs(ix) <= sd .and. abs(iz) <= sd) .or. &
                         (abs(iz) <= wh .and. abs(ix) <= sd .and. abs(iy) <= sd)) then
                        call cell_avg_3d_gl6_ib(0.66_R_P + real(ix, R_P)*dxyz(1), &
                                                -0.42_R_P + real(iy, R_P)*dxyz(2), &
                                                0.52_R_P + real(iz, R_P)*dxyz(3), dxyz, par_ib, &
                                                cube(ix, iy, iz), ucube(ix, iy, iz), g_dummy, qf_dummy)
                        if (ix == 0_I4P .and. iy == 0_I4P .and. iz == 0_I4P) then
                           g_ex_avg  = g_dummy
                           qf_ex_avg = qf_dummy
                        endif
                     endif
                  enddo
               enddo
            enddo

            ! 1) Raw directional 3-D FV gradient on true 3-D cell averages:
            !    - equals the 3-D cell-averaged gradient <grad T> to O(h^p) by linear commutativity of A_x A_y A_z;
            !    - differs from point grad T(x0) at O(h^2);
            !    - nonlinear convective product <u> * fv_gradient(<T>) differs from <u grad T> at O(h^2).
            do m = -s, s
               bx1(m) = cube(m, 0, 0)
               by1(m) = cube(0, m, 0)
               bz1(m) = cube(0, 0, m)
            enddo
            call gideon_fv_gradient_c(ord, bx1(-s:s), by1(-s:s), bz1(-s:s), dxyz, g_raw)
            e_lin_avg(k) = maxval(abs(g_raw - g_ex_avg))
            e_raw_pt(k)  = maxval(abs(g_raw - g_ex_pt))
            qf_raw       = ucube(0, 0, 0) * g_raw
            e_nl_raw(k)  = maxval(abs(qf_raw - qf_ex_avg))

            ! 2) 3-D tensor-product deconvolution along the 3 axes of cell (0,0,0) -> O(h^p) point gradient:
            yz_pt = 0.0_R_P
            z_pt  = 0.0_R_P
            pt3   = 0.0_R_P
            do ix = -wh, wh
               do iy = -sd, sd
                  do m = -sd, sd
                     bz1(m) = cube(ix, iy, m)
                  enddo
                  call deconv_1d(ord, sd, bz1(-sd:sd), yz_pt(ix, iy, 0))
               enddo
               do m = -sd, sd
                  by1(m) = yz_pt(ix, m, 0)
               enddo
               call deconv_1d(ord, sd, by1(-sd:sd), z_pt(ix, 0, 0))
            enddo
            do ix = -s, s
               call deconv_1d(ord, sd, z_pt(ix-sd:ix+sd, 0, 0), pt3(ix, 0, 0))
            enddo
            do iy = -wh, wh
               do ix = -sd, sd
                  do m = -sd, sd
                     bz1(m) = cube(ix, iy, m)
                  enddo
                  call deconv_1d(ord, sd, bz1(-sd:sd), yz_pt(ix, iy, 0))
               enddo
               call deconv_1d(ord, sd, yz_pt(-sd:sd, iy, 0), z_pt(0, iy, 0))
            enddo
            do iy = -s, s
               do m = -sd, sd
                  by1(m) = z_pt(0, iy + m, 0)
               enddo
               call deconv_1d(ord, sd, by1(-sd:sd), pt3(0, iy, 0))
            enddo
            do iz = -wh, wh
               do iy = -sd, sd
                  call deconv_1d(ord, sd, cube(-sd:sd, iy, iz), yz_pt(0, iy, iz))
               enddo
               do m = -sd, sd
                  by1(m) = yz_pt(0, m, iz)
               enddo
               call deconv_1d(ord, sd, by1(-sd:sd), z_pt(0, 0, iz))
            enddo
            do iz = -s, s
               do m = -sd, sd
                  bz1(m) = z_pt(0, 0, iz + m)
               enddo
               call deconv_1d(ord, sd, bz1(-sd:sd), pt3(0, 0, iz))
            enddo
            do m = -s, s
               bx1(m) = pt3(m, 0, 0)
               by1(m) = pt3(0, m, 0)
               bz1(m) = pt3(0, 0, m)
            enddo
            call gideon_fd_gradient_c(ord, bx1(-s:s), by1(-s:s), bz1(-s:s), dxyz, g_dec)
            e_dec_pt(k) = maxval(abs(g_dec - g_ex_pt))

            ! 3) Nonlinear cell-averaged product <u grad T> via 3-D deconvolution -> pointwise product -> 3-D re-average:
            if (ord <= 6_I4P) then
               upt3 = 0.0_R_P
               do iz = -wh, wh
                  do iy = -wh, wh
                     do ix = -wh, wh
                        if ((abs(iy) <= sd .and. abs(iz) <= sd) .or. &
                            (abs(ix) <= sd .and. abs(iz) <= sd) .or. &
                            (abs(ix) <= sd .and. abs(iy) <= sd)) then
                           do m = -sd, sd
                              do c = -sd, sd
                                 do ip_l = -sd, sd
                                    bz1(ip_l) = cube(ix + c, iy + m, iz + ip_l)
                                 enddo
                                 call deconv_1d(ord, sd, bz1(-sd:sd), yz_pt(c, m, 0))
                              enddo
                              do c = -sd, sd
                                 by1(c) = yz_pt(c, m, 0)
                              enddo
                              call deconv_1d(ord, sd, by1(-sd:sd), z_pt(0, m, 0))
                           enddo
                           do m = -sd, sd
                              by1(m) = z_pt(0, m, 0)
                           enddo
                           call deconv_1d(ord, sd, by1(-sd:sd), pt3(ix, iy, iz))
                        endif
                        if (abs(ix) <= sd .and. abs(iy) <= sd .and. abs(iz) <= sd) then
                           do m = -sd, sd
                              do c = -sd, sd
                                 do ip_l = -sd, sd
                                    bz1(ip_l) = ucube(ix + c, iy + m, iz + ip_l)
                                 enddo
                                 call deconv_1d(ord, sd, bz1(-sd:sd), yz_pt(c, m, 0))
                              enddo
                              do c = -sd, sd
                                 by1(c) = yz_pt(c, m, 0)
                              enddo
                              call deconv_1d(ord, sd, by1(-sd:sd), z_pt(0, m, 0))
                           enddo
                           do m = -sd, sd
                              by1(m) = z_pt(0, m, 0)
                           enddo
                           call deconv_1d(ord, sd, by1(-sd:sd), upt3(ix, iy, iz))
                        endif
                     enddo
                  enddo
               enddo
               do iz = -sd, sd
                  do iy = -sd, sd
                     do ix = -sd, sd
                        do m = -s, s
                           bx1(m) = pt3(ix + m, iy, iz)
                           by1(m) = pt3(ix, iy + m, iz)
                           bz1(m) = pt3(ix, iy, iz + m)
                        enddo
                        call gideon_fd_gradient_c(ord, bx1(-s:s), by1(-s:s), bz1(-s:s), dxyz, g_dec)
                        qf_pt(ix, iy, iz, 1:3) = upt3(ix, iy, iz) * g_dec(1:3)
                     enddo
                  enddo
               enddo
               do c = 1_I4P, 3_I4P
                  do iz = -sd, sd
                     do iy = -sd, sd
                        call avg_1d(ord, sd, qf_pt(-sd:sd, iy, iz, c), qf_x(iy, iz, c))
                     enddo
                     call avg_1d(ord, sd, qf_x(-sd:sd, iz, c), qf_xy(iz, c))
                  enddo
                  call avg_1d(ord, sd, qf_xy(-sd:sd, c), qf_dec(c))
               enddo
               e_nl_dec(k) = maxval(abs(qf_dec - qf_ex_avg))
            else
               e_nl_dec(k) = e_dec_pt(k)
            endif

            if (report) then
               write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
                  '3d_fv_lin', 'fv_gradient_c', ord, k, real(h, R8P), real(e_lin_avg(k), R8P), &
                  real(24.0_R_P * epsilon(1.0_R_P) / h, R8P)
               write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
                  '3d_fv_deconv', 'fv_gradient_pt', ord, k, real(h, R8P), real(e_raw_pt(k), R8P), real(e_dec_pt(k), R8P)
               if (ord <= 6_I4P) then
                  write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
                     '3d_fv_nlflux', 'nl_conv_flux', ord, k, real(h, R8P), real(e_nl_raw(k), R8P), real(e_nl_dec(k), R8P)
               endif
            endif
         enddo

         p_raw = log(e_raw_pt(K3 - 1_I4P) / e_raw_pt(K3)) / log(2.0_R_P)
         checks = checks + 1_I4P
         if (p_raw < 1.85_R_P .or. p_raw > 2.15_R_P) then
            fails = fails + 1_I4P
            print '(A,I0,A,F7.3)', '3D FV RAW POINT ORDER NOT ~2 (c', ord, '): ', p_raw
         endif
         if (ord <= 6_I4P .or. is_r16) then
            p_lin = log(e_lin_avg(K3 - 1_I4P) / e_lin_avg(K3)) / log(2.0_R_P)
            p_dec = log(e_dec_pt(K3 - 1_I4P) / e_dec_pt(K3)) / log(2.0_R_P)
            checks = checks + 2_I4P
            if (p_lin < real(ord, R_P) - 0.25_R_P) then
               fails = fails + 1_I4P
               print '(A,I0,A,F7.3)', '3D FV LINEAR CELL-AVG COMMUTATIVITY ORDER FAIL c', ord, ': ', p_lin
            endif
            if (p_dec < real(ord, R_P) - 0.25_R_P) then
               fails = fails + 1_I4P
               print '(A,I0,A,F7.3)', '3D FV DECONVOLVED POINT ORDER FAIL c', ord, ': ', p_dec
            endif
         else
            ! In R8P at h = 0.005, c8 has already reached the ~eps/h round-off plateau (~1e-12)
            checks = checks + 2_I4P
            if (e_lin_avg(K3) > 5.0e-11_R_P .or. e_dec_pt(K3) > 5.0e-11_R_P) then
               fails = fails + 1_I4P
               print '(A,2ES12.4)', '3D FV C8 R8P FLOOR EXCEEDED: ', e_lin_avg(K3), e_dec_pt(K3)
            endif
         endif
         if (ord <= 6_I4P) then
            checks   = checks + 2_I4P
            p_nl_raw = log(e_nl_raw(K3 - 1_I4P) / e_nl_raw(K3)) / log(2.0_R_P)
            if (ord == 6_I4P .and. (.not. is_r16)) then
               p_nl_dec = log(e_nl_dec(2) / e_nl_dec(3)) / log(2.0_R_P)
            else
               p_nl_dec = log(e_nl_dec(K3 - 1_I4P) / e_nl_dec(K3)) / log(2.0_R_P)
            endif
            if (p_nl_raw < 1.85_R_P .or. p_nl_raw > 2.15_R_P) then
               fails = fails + 1_I4P
               print '(A,I0,A,F7.3)', '3D FV NONLINEAR FLUX RAW ORDER NOT ~2 (c', ord, '): ', p_nl_raw
            endif
            if (p_nl_dec < real(ord, R_P) - 0.25_R_P) then
               fails = fails + 1_I4P
               print '(A,I0,A,F7.3)', '3D FV NONLINEAR FLUX DECONVOLVED ORDER FAIL c', ord, ': ', p_nl_dec
            endif
         endif
      enddo
   endif
   endsubroutine check_deconv_and_3d_fv_transverse

   pure subroutine periodic_wave(x, val, d1, d2)
   !< Exact analytical x-derivatives of `amos_mms_mhd_magnetic` Bx along y = 0.21, z = -0.17, t = 0.05 on [0, 1).
   real(R_P), intent(in)  :: x
   real(R_P), intent(out) :: val, d1, d2
   real(R_P), parameter   :: Y0 = 0.21_R_P, Z0 = -0.17_R_P, T0 = 0.05_R_P, AMP = 0.1_R_P
   real(R_P)              :: k2, tm1, tm2, tm4, tm5, tm6, tm7, tm9, tm10, tm11, tm12, tm14
   k2   = 2.0_R_P * AMOS_PI
   tm1  = 2.0_R_P * x
   tm2  = 2.0_R_P * T0
   tm4  = 2.0_R_P * Y0
   tm5  = tm4 - tm2
   tm6  = AMOS_PI * (tm1 + tm5)
   tm7  = AMOS_PI * tm1
   tm9  = 2.0_R_P * Z0
   tm10 = tm2 + tm9
   tm11 = AMOS_PI * tm10
   tm12 = AMOS_PI * tm4
   tm14 = AMOS_PI * (tm1 + tm2)
   val = (AMP / 210.0_R_P) * (-63.0_R_P * sin(AMOS_PI * (tm5 + tm9)) &
                              - 70.0_R_P * sin(tm12) * sin(tm14) &
                              + 63.0_R_P * sin(tm6) &
                              + 90.0_R_P * sin(tm11) * sin(tm7))
   d1  = (AMP * k2 / 210.0_R_P) * (-70.0_R_P * sin(tm12) * cos(tm14) &
                                   + 63.0_R_P * cos(tm6) &
                                   + 90.0_R_P * sin(tm11) * cos(tm7))
   d2  = -(AMP * k2 * k2 / 210.0_R_P) * (-70.0_R_P * sin(tm12) * sin(tm14) &
                                         + 63.0_R_P * sin(tm6) &
                                         + 90.0_R_P * sin(tm11) * sin(tm7))
   endsubroutine periodic_wave

   subroutine check_clenshaw_bl_mhd_and_compact
   !< Block 3: Periodic compact `p4..p10` orders (R8P/R16P), Clenshaw BL viscous/wall operators, and bounded compact.
   integer(I4P), parameter :: KPER = 9_I4P
   integer(I4P), parameter :: P_ORDS(4) = [4_I4P, 6_I4P, 8_I4P, 10_I4P]
   character(*), parameter :: P_NAMES(3) = ['fd_d1_p     ', 'fd_d2_p     ', 'fd_face_d1_p']
   type(amos_params_t)     :: par_mhd
   real(R_P)               :: eps_tbl, h_arr(KPER), e_cmp(KPER, 3), fl_cmp(KPER, 3), h, p1, p2
   real(R_P), allocatable  :: u_line(:), ex1(:), ex2(:), exf(:), rhs(:), w1(:), w2(:), z1(:), z2(:)
   real(R_P)               :: qw(-3:3), qf(-2:3), bx, by, bz, psi, div_b, err_p6_coarse, err_c6_coarse, d_exp
   real(R_P)               :: mach_m, pr_m, fpp_w, g_w, gp_w, du_dz0_ex, dg_dz0_ex
   real(R_P)               :: uz(1:6), gz(1:6), u_ext, g_ext, u_c(-4:4), g_c(-4:4), du_ref, dg_ref
   real(R_P)               :: e_bl_u(4), e_bl_g(4), e_wall(3), h_bl, z0, v_nd
   real(R_P)               :: xi_line(0:66), bt_line(0:66), dbt_ex(65), rhs_b(65), wb(65)
   logical                 :: msk_b(65)
   real(R_P)               :: rho, u, v, w, pr, tp, err_b_p6, err_b_c6
   integer(I4P)            :: io, ord, k, n, i, m, ip, iop, kbest, ksteps, mode_bl, nb

   eps_tbl         = max(epsilon(1.0_R_P), real(epsilon(1.0_R8P), R_P))
   par_mhd         = amos_default_params()
   par_mhd%mode_id = AMOS_MHD_MMS_GLM_TELEGRAPH

   ! Verify periodic_wave matches amos_mms_mhd_magnetic identically
   call periodic_wave(0.37_R_P, u, d_exp, p1)
   call amos_mms_mhd_magnetic(0.37_R_P, 0.21_R_P, -0.17_R_P, 0.05_R_P, par_mhd, bx, by, bz, psi, div_b)
   checks = checks + 1_I4P
   if (abs(u - bx) > 16.0_R_P * epsilon(1.0_R_P)) then
      fails = fails + 1_I4P
      print '(A,ES12.4)', 'PERIODIC WAVE MISMATCH ', abs(u - bx)
   endif

   ! 3A: Periodic compact fd_d1_p{4..10}, fd_d2_p{4..10}, fd_face_d1_p{4..10}
   err_p6_coarse = 0.0_R_P
   err_c6_coarse = 0.0_R_P
   do io = 1_I4P, 4_I4P
      ord    = P_ORDS(io)
      ksteps = 0_I4P
      do k = 1_I4P, KPER
         n = 8_I4P * (2_I4P ** (k - 1_I4P))
         if (is_r4 .and. k > 5_I4P) exit
         ksteps        = ksteps + 1_I4P
         h             = 1.0_R_P / real(n, R_P)
         h_arr(ksteps) = h
         allocate(u_line(n), ex1(n), ex2(n), exf(n), rhs(n), w1(n), w2(n), z1(n), z2(n))
         do i = 1_I4P, n
            call periodic_wave(0.13_R_P + real(i - 1_I4P, R_P) * h, u_line(i), ex1(i), ex2(i))
            call periodic_wave(0.13_R_P + (real(i - 1_I4P, R_P) + 0.5_R_P) * h, u, exf(i), p2)
         enddo

         ! Compact d1
         do i = 1_I4P, n
            do m = -3_I4P, 3_I4P
               ip    = 1_I4P + modulo(i - 1_I4P + m, n)
               qw(m) = u_line(ip)
            enddo
            select case (ord)
            case (4_I4P)  ; call gideon_fd_d1_p4(qw(-1:1), h, rhs(i))
            case (6_I4P)  ; call gideon_fd_d1_p6(qw(-2:2), h, rhs(i))
            case (8_I4P)  ; call gideon_fd_d1_p8(qw(-2:2), h, rhs(i))
            case (10_I4P) ; call gideon_fd_d1_p10(qw(-3:3), h, rhs(i))
            endselect
         enddo
         select case (ord)
         case (4_I4P)
            call gideon_tri_periodic_const(n, FD_D1_P4_LEFT(1), FD_D1_P4_LEFT(0), FD_D1_P4_LEFT(1), rhs, w1, z1)
         case (6_I4P)
            call gideon_tri_periodic_const(n, FD_D1_P6_LEFT(1), FD_D1_P6_LEFT(0), FD_D1_P6_LEFT(1), rhs, w1, z1)
         case (8_I4P)
            call gideon_penta_periodic_const(n, FD_D1_P8_LEFT(2), FD_D1_P8_LEFT(1), FD_D1_P8_LEFT(0), &
                                             FD_D1_P8_LEFT(1), FD_D1_P8_LEFT(2), rhs, w1, w2, z1, z2)
         case (10_I4P)
            call gideon_penta_periodic_const(n, FD_D1_P10_LEFT(2), FD_D1_P10_LEFT(1), FD_D1_P10_LEFT(0), &
                                             FD_D1_P10_LEFT(1), FD_D1_P10_LEFT(2), rhs, w1, w2, z1, z2)
         endselect
         e_cmp(ksteps, 1) = maxval(abs(rhs - ex1))
         if (ord == 6_I4P .and. n == 16_I4P) then
            err_p6_coarse = e_cmp(ksteps, 1)
            err_c6_coarse = 0.0_R_P
            do i = 1_I4P, n
               do m = -3_I4P, 3_I4P
                  ip    = 1_I4P + modulo(i - 1_I4P + m, n)
                  qw(m) = u_line(ip)
               enddo
               call gideon_fd_d1_c6(qw(-3:3), h, d_exp)
               err_c6_coarse = max(err_c6_coarse, abs(d_exp - ex1(i)))
            enddo
         endif

         ! Compact d2
         do i = 1_I4P, n
            do m = -3_I4P, 3_I4P
               ip    = 1_I4P + modulo(i - 1_I4P + m, n)
               qw(m) = u_line(ip)
            enddo
            select case (ord)
            case (4_I4P)  ; call gideon_fd_d2_p4(qw(-1:1), h, rhs(i))
            case (6_I4P)  ; call gideon_fd_d2_p6(qw(-2:2), h, rhs(i))
            case (8_I4P)  ; call gideon_fd_d2_p8(qw(-2:2), h, rhs(i))
            case (10_I4P) ; call gideon_fd_d2_p10(qw(-3:3), h, rhs(i))
            endselect
         enddo
         select case (ord)
         case (4_I4P)
            call gideon_tri_periodic_const(n, FD_D2_P4_LEFT(1), FD_D2_P4_LEFT(0), FD_D2_P4_LEFT(1), rhs, w1, z1)
         case (6_I4P)
            call gideon_tri_periodic_const(n, FD_D2_P6_LEFT(1), FD_D2_P6_LEFT(0), FD_D2_P6_LEFT(1), rhs, w1, z1)
         case (8_I4P)
            call gideon_penta_periodic_const(n, FD_D2_P8_LEFT(2), FD_D2_P8_LEFT(1), FD_D2_P8_LEFT(0), &
                                             FD_D2_P8_LEFT(1), FD_D2_P8_LEFT(2), rhs, w1, w2, z1, z2)
         case (10_I4P)
            call gideon_penta_periodic_const(n, FD_D2_P10_LEFT(2), FD_D2_P10_LEFT(1), FD_D2_P10_LEFT(0), &
                                             FD_D2_P10_LEFT(1), FD_D2_P10_LEFT(2), rhs, w1, w2, z1, z2)
         endselect
         e_cmp(ksteps, 2) = maxval(abs(rhs - ex2))

         ! Compact staggered face d1
         do i = 1_I4P, n
            do m = -2_I4P, 3_I4P
               ip    = 1_I4P + modulo(i - 1_I4P + m, n)
               qf(m) = u_line(ip)
            enddo
            select case (ord)
            case (4_I4P)  ; call gideon_fd_face_d1_p4(qf(0:1), h, rhs(i))
            case (6_I4P)  ; call gideon_fd_face_d1_p6(qf(-1:2), h, rhs(i))
            case (8_I4P)  ; call gideon_fd_face_d1_p8(qf(-1:2), h, rhs(i))
            case (10_I4P) ; call gideon_fd_face_d1_p10(qf(-2:3), h, rhs(i))
            endselect
         enddo
         select case (ord)
         case (4_I4P)
            call gideon_tri_periodic_const(n, FD_FACE_D1_P4_LEFT(1), FD_FACE_D1_P4_LEFT(0), FD_FACE_D1_P4_LEFT(1), &
                                           rhs, w1, z1)
         case (6_I4P)
            call gideon_tri_periodic_const(n, FD_FACE_D1_P6_LEFT(1), FD_FACE_D1_P6_LEFT(0), FD_FACE_D1_P6_LEFT(1), &
                                           rhs, w1, z1)
         case (8_I4P)
            call gideon_penta_periodic_const(n, FD_FACE_D1_P8_LEFT(2), FD_FACE_D1_P8_LEFT(1), FD_FACE_D1_P8_LEFT(0), &
                                             FD_FACE_D1_P8_LEFT(1), FD_FACE_D1_P8_LEFT(2), rhs, w1, w2, z1, z2)
         case (10_I4P)
            call gideon_penta_periodic_const(n, FD_FACE_D1_P10_LEFT(2), FD_FACE_D1_P10_LEFT(1), &
                                             FD_FACE_D1_P10_LEFT(0), FD_FACE_D1_P10_LEFT(1), &
                                             FD_FACE_D1_P10_LEFT(2), rhs, w1, w2, z1, z2)
         endselect
         e_cmp(ksteps, 3) = maxval(abs(rhs - exf))

         fl_cmp(ksteps, 1) = 40.0_R_P * epsilon(1.0_R_P) * maxval(abs(u_line)) / h
         fl_cmp(ksteps, 2) = 40.0_R_P * epsilon(1.0_R_P) * maxval(abs(u_line)) / (h * h)
         fl_cmp(ksteps, 3) = 40.0_R_P * epsilon(1.0_R_P) * maxval(abs(u_line)) / h
         deallocate(u_line, ex1, ex2, exf, rhs, w1, w2, z1, z2)
      enddo

      do iop = 1_I4P, 3_I4P
         if (report) then
            do k = 1_I4P, ksteps
               write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
                  '1d_compact', trim(P_NAMES(iop)), ord, k, real(h_arr(k), R8P), &
                  real(e_cmp(k, iop), R8P), real(fl_cmp(k, iop), R8P)
            enddo
         endif
         checks = checks + 1_I4P
         call find_plateau(ksteps, e_cmp(1:ksteps, iop), fl_cmp(1:ksteps, iop), h_arr(1:ksteps), &
                           0.08_R_P, kbest, p1, p2)
         if (kbest == 0_I4P) then
            unres_cmp = unres_cmp + 1_I4P
            if (is_r16) then
               fails = fails + 1_I4P
               print '(A,A,I0)', 'UNRESOLVED IN R16P: compact ', trim(P_NAMES(iop)), ord
            endif
         else
            measured_cmp = measured_cmp + 1_I4P
            if (min(p1, p2) < real(ord, R_P) - 0.25_R_P) then
               fails = fails + 1_I4P
               print '(A,A,I0,A,2F7.3)', 'COMPACT ORDER FAIL ', trim(P_NAMES(iop)), ord, ': ', p1, p2
            endif
         endif
      enddo
   enddo

   checks = checks + 1_I4P
   if (err_p6_coarse * 2.5_R_P >= err_c6_coarse) then
      fails = fails + 1_I4P
      print '(A,2ES12.4)', 'COMPACT P6 NOT >2.5X SHARPER THAN EXPLICIT C6 AT N=16: ', err_p6_coarse, err_c6_coarse
   endif

   ! 3B: Compressible boundary-layer Clenshaw profiles (M = 2.0 Sutherland adiabatic & M = 4.0 power-law isothermal)
   do iop = 1_I4P, 2_I4P
      mode_bl = merge(AMOS_BL_M2P0_SUTH_ADI, AMOS_BL_M4P0_POW_ISO, iop == 1_I4P)
      call amos_ode_bl_wall_metadata(mode_id=mode_bl, mach_inf=mach_m, prandtl=pr_m, &
                                     fpp_wall=fpp_w, g_wall=g_w, gp_wall=gp_w)
      du_dz0_ex = fpp_w / g_w
      dg_dz0_ex = gp_w / g_w

      ! Wall-extrapolation (`gideon_fd_face_ur4` / `ur6`) & high-order wall shear recovery at zeta = 0
      do k = 1_I4P, 3_I4P
         h_bl = 0.04_R_P * (0.5_R_P ** (k - 1_I4P))
         do m = 1_I4P, 6_I4P
            call amos_ode_bl_similarity(mode_id=mode_bl, zeta=(real(m, R_P) - 0.5_R_P) * h_bl, &
                                        u_nd=uz(m), g_nd=gz(m), v_nd=v_nd)
         enddo
         call gideon_fd_face_ur4(uz(1:4), u_ext)
         call gideon_fd_face_ur4(gz(1:4), g_ext)
         e_wall(k) = max(abs(u_ext), abs(g_ext - g_w))
         if (report) then
            write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
               'clenshaw_bl', trim(merge('bl_m2_wall_ur4', 'bl_m4_wall_ur4', iop == 1_I4P)), 4_I4P, k, &
               real(h_bl, R8P), real(e_wall(k), R8P), real(2.0e-14_R8P + 8.0_R8P * real(eps_tbl, R8P), R8P)
         endif
      enddo
      checks = checks + 1_I4P
      if (.not. is_r4) then
         p1 = log(e_wall(1) / e_wall(2)) / log(2.0_R_P)
         if (p1 < 3.75_R_P .and. e_wall(2) > 50.0_R_P * eps_tbl) then
            fails = fails + 1_I4P
            print '(A,I0,A,F7.3)', 'WALL EXTRAP ORDER FAIL mode ', mode_bl, ': ', p1
         endif
      endif
      call gideon_fd_face_ur6(uz(1:6), u_ext)
      call gideon_fd_face_ur6(gz(1:6), g_ext)
      checks = checks + 1_I4P
      if (max(abs(u_ext), abs(g_ext - g_w)) > max(5.0e-9_R_P, 200.0_R_P * eps_tbl)) then
         fails = fails + 1_I4P
         print '(A,2ES12.4)', 'WALL EXTRAP UR6 ACCURACY FAIL ', abs(u_ext), abs(g_ext - g_w)
      endif

      ! Interior viscous face derivative (`gideon_fd_face_d1_c6`) at panel-3 midpoint (r = 1.5)
      z0   = merge(1.273_R_P, 1.383_R_P, iop == 1_I4P)
      h_bl = 0.008_R_P
      do m = -4_I4P, 4_I4P
         call amos_ode_bl_similarity(mode_id=mode_bl, zeta=z0 + real(m, R_P) * h_bl, &
                                     u_nd=u_c(m), g_nd=g_c(m), v_nd=v_nd)
      enddo
      call gideon_fd_d1_c8(u_c(-4:4), h_bl, du_ref)
      call gideon_fd_d1_c8(g_c(-4:4), h_bl, dg_ref)

      do k = 1_I4P, 4_I4P
         h_bl = 0.120_R_P * ((2.0_R_P / 3.0_R_P) ** (k - 1_I4P))
         do m = -2_I4P, 3_I4P
            call amos_ode_bl_similarity(mode_id=mode_bl, zeta=z0 + (real(m, R_P) - 0.5_R_P) * h_bl, &
                                        u_nd=qf(m), g_nd=qw(m), v_nd=v_nd)
         enddo
         call gideon_fd_face_d1_c6(qf(-2:3), h_bl, p1)
         call gideon_fd_face_d1_c6(qw(-2:3), h_bl, p2)
         e_bl_u(k) = abs(p1 - du_ref)
         e_bl_g(k) = abs(p2 - dg_ref)
         if (report) then
            write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
               'clenshaw_bl', trim(merge('bl_m2_face_d1_c6', 'bl_m4_face_d1_c6', iop == 1_I4P)), 6_I4P, k, &
               real(h_bl, R8P), real(max(e_bl_u(k), e_bl_g(k)), R8P), &
               real((2.0e-14_R8P + 8.0_R8P * real(eps_tbl, R8P)) / real(h_bl, R8P), R8P)
         endif
      enddo
      checks = checks + 1_I4P
      if (.not. is_r4) then
         p1 = log(e_bl_u(1) / e_bl_u(2)) / log(1.5_R_P)
         p2 = log(e_bl_g(1) / e_bl_g(2)) / log(1.5_R_P)
         if (p1 < 5.65_R_P .or. p2 < 5.65_R_P) then
            fails = fails + 1_I4P
            print '(A,I0,A,2F7.3)', 'BL FACE_D1_C6 ORDER FAIL mode ', mode_bl, ': ', p1, p2
         endif
      endif

      ! Wall-shear recovery against exact Dorodnitsyn-Howarth `f''_w / g_w` and `g'_w / g_w` via mirrored/antisymmetric
      ! odd extension across zeta = 0 (no-slip u(-z) = -u(z)) or 4-pt right-sided FD at zeta = 0:
      h_bl = 0.005_R_P
      do m = 1_I4P, 4_I4P
         call amos_ode_bl_similarity(mode_id=mode_bl, zeta=real(m, R_P) * h_bl, &
                                     u_nd=uz(m), g_nd=gz(m), v_nd=v_nd)
      enddo
      ! 4th-order one-sided node derivative at zeta = 0: (-25 f0 + 48 f1 - 36 f2 + 16 f3 - 3 f4)/(12 h)
      p1 = (48.0_R_P * uz(1) - 36.0_R_P * uz(2) + 16.0_R_P * uz(3) - 3.0_R_P * uz(4)) / (12.0_R_P * h_bl)
      p2 = (-25.0_R_P * g_w + 48.0_R_P * gz(1) - 36.0_R_P * gz(2) + 16.0_R_P * gz(3) - 3.0_R_P * gz(4)) / &
           (12.0_R_P * h_bl)
      checks = checks + 1_I4P
      if (abs(p1 - du_dz0_ex) > max(2.0e-7_R_P, 800.0_R_P * eps_tbl / h_bl) .or. &
          abs(p2 - dg_dz0_ex) > max(2.0e-7_R_P, 800.0_R_P * eps_tbl / h_bl)) then
         fails = fails + 1_I4P
         print '(A,I0,2ES12.4)', 'BL WALL SHEAR/HEAT METADATA MISMATCH mode ', mode_bl, &
            abs(p1 - du_dz0_ex), abs(p2 - dg_dz0_ex)
      endif
   enddo

   ! 3C: Bounded compact `gideon_fd_d1_p6` vs explicit `gideon_fd_d1_c6` across resistive tearing & Becker MHD shock
   do iop = 1_I4P, 2_I4P
      par_mhd         = amos_default_params()
      par_mhd%mode_id = merge(AMOS_MHD_TEARING_S100_GUIDE, AMOS_MHD_BECKER_MF2P2_SUTH, iop == 1_I4P)
      par_mhd%amp     = 0.05_R_P
      nb              = 41_I4P
      h_bl            = merge(4.0_R_P, 2.0_R_P, iop == 1_I4P) / real(nb - 1_I4P, R_P)
      do i = 0_I4P, nb + 1_I4P
         xi_line(i) = -0.5_R_P * real(nb - 1_I4P, R_P) * h_bl + real(i - 1_I4P, R_P) * h_bl
         call amos_ode_mhd_primitive(x=xi_line(i), y=0.15_R_P, z=0.0_R_P, t=0.0_R_P, params=par_mhd, &
                                     rho=rho, u=u, v=v, w=w, p=pr, temp=tp, bx=bx, by=bt_line(i), bz=bz)
      enddo
      ! Reference derivative at fine step h_ref = h_bl / 16 via c8
      do i = 1_I4P, nb
         do m = -4_I4P, 4_I4P
            call amos_ode_mhd_primitive(x=xi_line(i) + real(m, R_P) * (h_bl / 16.0_R_P), y=0.15_R_P, z=0.0_R_P, &
                                        t=0.0_R_P, params=par_mhd, rho=rho, u=u, v=v, w=w, p=pr, temp=tp, &
                                        bx=bx, by=u_c(m), bz=bz)
         enddo
         call gideon_fd_d1_c8(u_c(-4:4), h_bl / 16.0_R_P, dbt_ex(i))
      enddo

      msk_b = .false.
      msk_b(1:3)       = .true.
      msk_b(nb-2 : nb) = .true.
      rhs_b(1:3)       = dbt_ex(1:3)
      rhs_b(nb-2 : nb) = dbt_ex(nb-2 : nb)
      err_b_c6         = 0.0_R_P
      do i = 4_I4P, nb - 3_I4P
         call gideon_fd_d1_p6(bt_line(i-2:i+2), h_bl, rhs_b(i))
         call gideon_fd_d1_c6(bt_line(i-3:i+3), h_bl, d_exp)
         err_b_c6 = max(err_b_c6, abs(d_exp - dbt_ex(i)))
      enddo
      call gideon_tri_bounded_masked(nb, FD_D1_P6_LEFT(1), FD_D1_P6_LEFT(0), FD_D1_P6_LEFT(1), &
                                     msk_b(1:nb), rhs_b(1:nb), wb(1:nb))
      err_b_p6 = maxval(abs(rhs_b(4:nb-3) - dbt_ex(4:nb-3)))
      checks   = checks + 1_I4P
      if (.not. is_r4) then
         if (err_b_p6 >= err_b_c6) then
            fails = fails + 1_I4P
            print '(A,I0,2ES12.4)', 'BOUNDED COMPACT P6 NOT BETTER THAN C6 ON MHD PROFILE ', iop, err_b_p6, err_b_c6
         endif
      endif
      if (report) then
         write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
            'mhd_compact', trim(merge('tearing_s100', 'becker_mf2p2', iop == 1_I4P)), 6_I4P, nb, &
            real(h_bl, R8P), real(err_b_p6, R8P), real(err_b_c6, R8P)
      endif
   enddo
   endsubroutine check_clenshaw_bl_mhd_and_compact

   subroutine check_dual_gpu_offload
   !< Block 4: Fused AMOS + GIDEON dual-GPU loops (OpenACC & mandatory OpenMP target offload).
   integer(I4P), parameter :: NP = 2048_I4P
   real(R_P), parameter    :: ALG_SCALE(N_ALG_OUT) = [ &
      1.0_R_P / 0.03125_R_P, 4.0_R_P / (0.03125_R_P * 0.03125_R_P), 1.0_R_P, 32.0_R_P, 1.0_R_P, &
      2.0_R_P / 0.015625_R_P, 2.0_R_P / 0.015625_R_P, 2.0_R_P / 0.015625_R_P ]
   real(R_P), parameter    :: M3_SCALE(N_3D_OUT) = [ &
      2.0_R_P / 0.017_R_P, 2.0_R_P / 0.017_R_P, 2.0_R_P / 0.017_R_P, 12.0_R_P / (0.017_R_P * 0.017_R_P), &
      6.0_R_P / 0.017_R_P, 4.0_R_P / 0.017_R_P, 4.0_R_P / 0.017_R_P, 4.0_R_P / 0.017_R_P, 12.0_R_P ]
   real(R_P), allocatable  :: alg_h(:, :), alg_d(:, :), m3_h(:, :), m3_d(:, :)
   real(R_P)               :: scale_v, rel_err
   integer(I4P)            :: i, c, diff_bits
#if defined(DEV_OMP)
   integer(I4P)            :: ndev, on_host_flag
#endif

   allocate(alg_h(N_ALG_OUT, NP), alg_d(N_ALG_OUT, NP), m3_h(N_3D_OUT, NP), m3_d(N_3D_OUT, NP))
   do i = 1_I4P, NP
      call fused_alg_gideon(i, NP, alg_h(:, i))
      call fused_3d_gideon(i, NP, m3_h(:, i))
   enddo
   alg_d = 0.0_R_P
   m3_d  = 0.0_R_P

#if defined(_OPENACC)
   !$acc data create(alg_d, m3_d)
   !$acc parallel loop gang vector present(alg_d)
   do i = 1_I4P, NP
      call fused_alg_gideon(i, NP, alg_d(:, i))
   enddo
   !$acc parallel loop gang vector present(m3_d)
   do i = 1_I4P, NP
      call fused_3d_gideon(i, NP, m3_d(:, i))
   enddo
   !$acc update host(alg_d, m3_d)
   !$acc end data
   print '(A)', 'gideon_test_amos: GPU path = OpenACC device'
#elif defined(DEV_OMP)
   ndev         = omp_get_num_devices()
   on_host_flag = 1_I4P
   !$omp target teams distribute parallel do map(from: alg_d) map(tofrom: on_host_flag)
   do i = 1_I4P, NP
      if (i == 1_I4P) then
         if (.not. omp_is_initial_device()) on_host_flag = 0_I4P
      endif
      call fused_alg_gideon(i, NP, alg_d(:, i))
   enddo
   !$omp target teams distribute parallel do map(from: m3_d)
   do i = 1_I4P, NP
      call fused_3d_gideon(i, NP, m3_d(:, i))
   enddo
   checks = checks + 1_I4P
   if (ndev < 1_I4P .or. on_host_flag /= 0_I4P) then
      fails = fails + 1_I4P
      print '(A,2(1X,I0))', 'OMP TARGET DID NOT RUN ON GPU: ndev, on_host =', ndev, on_host_flag
   endif
   print '(A,I0,A,L1)', 'gideon_test_amos: GPU path = OpenMP target, devices = ', ndev, &
                        ', on_device = ', (on_host_flag == 0_I4P)
#else
   do i = 1_I4P, NP
      call fused_alg_gideon(i, NP, alg_d(:, i))
      call fused_3d_gideon(i, NP, m3_d(:, i))
   enddo
   print '(A)', 'gideon_test_amos: GPU path = host fallback'
#endif

   diff_bits     = 0_I4P
   gpu_alg_total = NP * N_ALG_OUT
   gpu_worst_rel = 0.0_R_P

   do i = 1_I4P, NP
      do c = 1_I4P, N_ALG_OUT
         if (same_bits(alg_d(c, i), alg_h(c, i))) then
            gpu_alg_bitwise = gpu_alg_bitwise + 1_I4P
         else
            diff_bits = diff_bits + 1_I4P
         endif
         scale_v       = max(abs(alg_h(c, i)), ALG_SCALE(c))
         rel_err       = abs(alg_d(c, i) - alg_h(c, i)) / scale_v
         gpu_worst_rel = max(gpu_worst_rel, rel_err)
         if (rel_err > 64.0_R_P * epsilon(1.0_R_P)) fails = fails + 1_I4P
      enddo
      do c = 1_I4P, N_3D_OUT
         scale_v       = max(abs(m3_h(c, i)), M3_SCALE(c))
         rel_err       = abs(m3_d(c, i) - m3_h(c, i)) / scale_v
         gpu_worst_rel = max(gpu_worst_rel, rel_err)
         if (rel_err > 64.0_R_P * epsilon(1.0_R_P)) fails = fails + 1_I4P
      enddo
   enddo

   checks = checks + 2_I4P
#if defined(_OPENACC) && defined(GIDEON_NOFMA)
   if (diff_bits /= 0_I4P) then
      fails = fails + 1_I4P
      print '(A,I0)', 'OPENACC NOFMA ALGEBRAIC DIFF_BITS /= 0: ', diff_bits
   endif
#endif
#if !defined(_OPENACC) && !defined(DEV_OMP)
   if (diff_bits /= 0_I4P) then
      fails = fails + 1_I4P
      print '(A,I0)', 'HOST FALLBACK DIFF_BITS /= 0: ', diff_bits
   endif
#endif
   deallocate(alg_h, alg_d, m3_h, m3_d)
   endsubroutine check_dual_gpu_offload

   pure function same_bits(a, b) result(eq)
   !< Exact IEEE bit-pattern comparison across R4P, R8P, and R16P with matched transfer byte length.
   real(R_P), intent(in) :: a, b
   logical               :: eq
   integer(I1)           :: ba(storage_size(1.0_R_P) / 8), bb(storage_size(1.0_R_P) / 8)
   ba = transfer(a, ba)
   bb = transfer(b, bb)
   eq = all(ba == bb)
   endfunction same_bits
endprogram gideon_test_amos
