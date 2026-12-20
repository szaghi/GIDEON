!< GIDEON verification (A7): 3-D Maxwell curl / divergence involution & sensor-dialled dissipation/filter PDE evolution with SELAH and AMOS.
program gideon_vv_amos
!< GIDEON verification (A7):
!< 1. 3-D oblique periodic Whistler Maxwell evolution (`amos_pic_whistler_state` on anisotropic box `[0,3)x[0,2)x[0,1)`
!<    with wave normal `e3 = (2,3,6)/7` so `(kx,ky,kz) = (2*pi/Lx, 2*pi/Ly, 2*pi/Lz)`) and 3-D driven PEC-cavity
!<    magnetostatic curl balance (`amos_em_pec_cavity_coil_abj`), stepped in time by SELAH (`SCHEME_RK4`, `FORM_BUTCHER`
!<    using `st%stage_time(ks)`):
!<    - verifies spatial convergence orders of explicit `gideon_fd_curl_c{2,4,6,8}` and directional compact
!<      `gideon_fd_d1_p{4,6,8}` (`gideon_tri_periodic_const`, `gideon_penta_periodic_const`),
!<    - verifies compact `p4`/`p6` accuracy advantage (`> 2.5x`) over explicit `c4`/`c6` at equal grid size,
!<    - verifies discrete magnetic divergence involution `max|div_h B(T) - div_h B(0)| <= 500 * eps * B_scale / h_min`;
!< 2. Conservative flux-form dissipation (`gideon_fv_face_diss_c{2,4,6,8}`, upwind-central split `FV_BDISS_S*`) and
!<    explicit/compact filtering (`gideon_fd_filter_c{2..10}`, `gideon_fd_filter_p{2..10}`, `alpha_f = 0.45`) on
!<    SELAH-advected smooth `AMOS` MHD waves and coarse Mach-2.5 visco-resistive Becker MHD shock profiles
!<    (`AMOS_MHD_BECKER_MF2P5_POW`): mass conservation to round-off, monotone L2 energy, one-pass Nyquist annihilation
!<    with smooth-order preservation, and >60% dispersive Gibbs TV overshoot reduction on coarse shocks.
use penf,  only : I4P, R8P, R_P
use gideon
use amos
use selah, only : stepper, box, box_interior, SCHEME_RK4, FORM_BUTCHER
implicit none

integer(I4P)    :: checks, fails
real(R_P)       :: worst_divb_drift, maxwell_p6_ratio, becker_tv_reduction
logical         :: report, is_r4
character(4096) :: report_dir
integer         :: rlen, ucsv, uprf, ios

checks              = 0_I4P
fails               = 0_I4P
worst_divb_drift    = 0.0_R_P
maxwell_p6_ratio    = 0.0_R_P
becker_tv_reduction = 0.0_R_P
is_r4               = (storage_size(1.0_R_P) <= 32)

call get_environment_variable('GIDEON_REPORT_DIR', report_dir, length=rlen)
report = (rlen > 0)
if (report) then
   open(newunit=ucsv, file=trim(report_dir)//'/amos-a7-r'//kind_tag()//'.csv', action='write', status='replace', &
        iostat=ios)
   if (ios /= 0) error stop 'gideon_vv_amos: cannot open report CSV'
   write(ucsv, '(A)') 'section,scheme,order,n,h,err_linf,divb_drift,floor'
   open(newunit=uprf, file=trim(report_dir)//'/amos-becker-r'//kind_tag()//'.csv', action='write', status='replace', &
        iostat=ios)
   if (ios /= 0) error stop 'gideon_vv_amos: cannot open Becker profile CSV'
   write(uprf, '(A)') 'x,exact,central_c6,dialled_diss_p6'
endif

call check_3d_maxwell_curl_and_involution
call check_pec_cavity_driven_balance
call check_dissipation_filters_and_becker

if (report) then
   close(ucsv)
   close(uprf)
endif

print '(A,I0,A,ES9.2,A,F6.2,A,F6.2,A,I0)', &
   'gideon_vv_amos: ', checks, ' checks, max divB drift/scale ', worst_divb_drift, &
   ', c6/p6 error ratio ', maxwell_p6_ratio, ', Becker TV overshoot cut ', becker_tv_reduction, ', failures ', fails
if (fails > 0_I4P) error stop 'gideon_vv_amos: failed'
print '(A)', 'gideon_vv_amos: ok'

contains
   function kind_tag() result(tag)
   !< Working precision bit width string: 32 or 64.
   character(:), allocatable :: tag
   character(8)              :: buf
   write(buf, '(I0)') storage_size(1.0_R_P)
   tag = trim(buf)
   endfunction kind_tag

   pure subroutine whistler_params(par)
   !< Configure 3-D oblique Whistler wave with `e3 = (2, 3, 6)/7` periodic on `[0, 3) x [0, 2) x [0, 1)`.
   type(amos_params_t), intent(out) :: par
   par           = amos_default_params()
   par%mode_id   = AMOS_PIC_COLD_WHISTLER
   par%lx        = 6.0_R_P / 7.0_R_P
   par%cx        = 0.0_R_P
   par%cy        = 0.0_R_P
   par%cz        = 0.0_R_P
   par%alpha_rot = atan2(3.0_R_P, 2.0_R_P)
   par%beta_rot  = acos(6.0_R_P / 7.0_R_P)
   par%eps0      = 1.0_R_P
   par%mu0_em    = 1.0_R_P
   par%q_charge  = -1.0_R_P
   par%m_mass    = 1.0_R_P
   par%omega_ce  = 1.6_R_P
   par%omega_pe  = 0.7_R_P
   par%amp       = 0.15_R_P
   endsubroutine whistler_params

   subroutine maxwell_curl_explicit(ord, n, dxyz, f, curl_f)
   !< Periodic 3-D explicit curl `gideon_fd_curl_c{2,4,6,8}` over `f(1:3, 1:n, 1:n, 1:n)`.
   integer(I4P), intent(in)  :: ord, n
   real(R_P),    intent(in)  :: dxyz(3), f(1:, 1:, 1:, 1:)
   real(R_P),    intent(out) :: curl_f(3, n, n, n)
   real(R_P)                 :: fy_x(-4:4), fz_x(-4:4), fx_y(-4:4), fz_y(-4:4), fx_z(-4:4), fy_z(-4:4)
   integer(I4P)              :: s, ix, iy, iz, m, ip

   s = ord / 2_I4P
   do iz = 1_I4P, n
      do iy = 1_I4P, n
         do ix = 1_I4P, n
            do m = -s, s
               ip      = 1_I4P + modulo(ix - 1_I4P + m, n)
               fy_x(m) = f(2, ip, iy, iz)
               fz_x(m) = f(3, ip, iy, iz)
               ip      = 1_I4P + modulo(iy - 1_I4P + m, n)
               fx_y(m) = f(1, ix, ip, iz)
               fz_y(m) = f(3, ix, ip, iz)
               ip      = 1_I4P + modulo(iz - 1_I4P + m, n)
               fx_z(m) = f(1, ix, iy, ip)
               fy_z(m) = f(2, ix, iy, ip)
            enddo
            call gideon_fd_curl_c(ord, fy_x(-s:s), fz_x(-s:s), fx_y(-s:s), fz_y(-s:s), fx_z(-s:s), fy_z(-s:s), &
                                  dxyz, curl_f(1:3, ix, iy, iz))
         enddo
      enddo
   enddo
   endsubroutine maxwell_curl_explicit

   subroutine maxwell_div_explicit(ord, n, dxyz, b, div_b)
   !< Periodic 3-D explicit divergence `gideon_fd_divergence_c{2,4,6,8}` over `b(1:3, 1:n, 1:n, 1:n)`.
   integer(I4P), intent(in)  :: ord, n
   real(R_P),    intent(in)  :: dxyz(3), b(1:, 1:, 1:, 1:)
   real(R_P),    intent(out) :: div_b(n, n, n)
   real(R_P)                 :: bx_x(-4:4), by_y(-4:4), bz_z(-4:4)
   integer(I4P)              :: s, ix, iy, iz, m, ip

   s = ord / 2_I4P
   do iz = 1_I4P, n
      do iy = 1_I4P, n
         do ix = 1_I4P, n
            do m = -s, s
               ip      = 1_I4P + modulo(ix - 1_I4P + m, n)
               bx_x(m) = b(1, ip, iy, iz)
               ip      = 1_I4P + modulo(iy - 1_I4P + m, n)
               by_y(m) = b(2, ix, ip, iz)
               ip      = 1_I4P + modulo(iz - 1_I4P + m, n)
               bz_z(m) = b(3, ix, iy, ip)
            enddo
            call gideon_fd_divergence_c(ord, bx_x(-s:s), by_y(-s:s), bz_z(-s:s), dxyz, div_b(ix, iy, iz))
         enddo
      enddo
   enddo
   endsubroutine maxwell_div_explicit

   subroutine compact_d1_line(ord, n, ds, u_in, du_out)
   !< Periodic 1-D compact first derivative `gideon_fd_d1_p{4,6,8}` + `gideon_line_solvers`.
   integer(I4P), intent(in)  :: ord, n
   real(R_P),    intent(in)  :: ds, u_in(n)
   real(R_P),    intent(out) :: du_out(n)
   real(R_P)                 :: qw(-2:2), w1(n), w2(n), z1(n), z2(n)
   integer(I4P)              :: i, m, ip

   do i = 1_I4P, n
      do m = -2_I4P, 2_I4P
         ip    = 1_I4P + modulo(i - 1_I4P + m, n)
         qw(m) = u_in(ip)
      enddo
      select case (ord)
      case (4_I4P) ; call gideon_fd_d1_p4(qw(-1:1), ds, du_out(i))
      case (6_I4P) ; call gideon_fd_d1_p6(qw(-2:2), ds, du_out(i))
      case (8_I4P) ; call gideon_fd_d1_p8(qw(-2:2), ds, du_out(i))
      endselect
   enddo
   select case (ord)
   case (4_I4P)
      call gideon_tri_periodic_const(n, FD_D1_P4_LEFT(1), FD_D1_P4_LEFT(0), FD_D1_P4_LEFT(1), du_out, w1, z1)
   case (6_I4P)
      call gideon_tri_periodic_const(n, FD_D1_P6_LEFT(1), FD_D1_P6_LEFT(0), FD_D1_P6_LEFT(1), du_out, w1, z1)
   case (8_I4P)
      call gideon_penta_periodic_const(n, FD_D1_P8_LEFT(2), FD_D1_P8_LEFT(1), FD_D1_P8_LEFT(0), &
                                       FD_D1_P8_LEFT(1), FD_D1_P8_LEFT(2), du_out, w1, w2, z1, z2)
   endselect
   endsubroutine compact_d1_line

   subroutine maxwell_curl_compact(ord, n, dxyz, f, curl_f)
   !< Periodic 3-D directional compact curl using `gideon_fd_d1_p{4,6,8}` line solves along x, y, z.
   integer(I4P), intent(in)  :: ord, n
   real(R_P),    intent(in)  :: dxyz(3), f(1:, 1:, 1:, 1:)
   real(R_P),    intent(out) :: curl_f(3, n, n, n)
   real(R_P)                 :: u1(n), u2(n), d1(n), d2(n)
   integer(I4P)              :: ix, iy, iz

   curl_f = 0.0_R_P
   ! x-lines: d(fy)/dx -> curl_z (+), d(fz)/dx -> curl_y (-)
   do iz = 1_I4P, n
      do iy = 1_I4P, n
         u1 = f(2, 1:n, iy, iz)
         u2 = f(3, 1:n, iy, iz)
         call compact_d1_line(ord, n, dxyz(1), u1, d1)
         call compact_d1_line(ord, n, dxyz(1), u2, d2)
         do ix = 1_I4P, n
            curl_f(3, ix, iy, iz) = curl_f(3, ix, iy, iz) + d1(ix)
            curl_f(2, ix, iy, iz) = curl_f(2, ix, iy, iz) - d2(ix)
         enddo
      enddo
   enddo
   ! y-lines: d(fx)/dy -> curl_z (-), d(fz)/dy -> curl_x (+)
   do iz = 1_I4P, n
      do ix = 1_I4P, n
         do iy = 1_I4P, n
            u1(iy) = f(1, ix, iy, iz)
            u2(iy) = f(3, ix, iy, iz)
         enddo
         call compact_d1_line(ord, n, dxyz(2), u1, d1)
         call compact_d1_line(ord, n, dxyz(2), u2, d2)
         do iy = 1_I4P, n
            curl_f(3, ix, iy, iz) = curl_f(3, ix, iy, iz) - d1(iy)
            curl_f(1, ix, iy, iz) = curl_f(1, ix, iy, iz) + d2(iy)
         enddo
      enddo
   enddo
   ! z-lines: d(fx)/dz -> curl_y (+), d(fy)/dz -> curl_x (-)
   do iy = 1_I4P, n
      do ix = 1_I4P, n
         do iz = 1_I4P, n
            u1(iz) = f(1, ix, iy, iz)
            u2(iz) = f(2, ix, iy, iz)
         enddo
         call compact_d1_line(ord, n, dxyz(3), u1, d1)
         call compact_d1_line(ord, n, dxyz(3), u2, d2)
         do iz = 1_I4P, n
            curl_f(2, ix, iy, iz) = curl_f(2, ix, iy, iz) + d1(iz)
            curl_f(1, ix, iy, iz) = curl_f(1, ix, iy, iz) - d2(iz)
         enddo
      enddo
   enddo
   endsubroutine maxwell_curl_compact

   subroutine maxwell_div_compact(ord, n, dxyz, b, div_b)
   !< Periodic 3-D directional compact divergence matching `maxwell_curl_compact`.
   integer(I4P), intent(in)  :: ord, n
   real(R_P),    intent(in)  :: dxyz(3), b(1:, 1:, 1:, 1:)
   real(R_P),    intent(out) :: div_b(n, n, n)
   real(R_P)                 :: u1(n), d1(n)
   integer(I4P)              :: ix, iy, iz

   div_b = 0.0_R_P
   do iz = 1_I4P, n
      do iy = 1_I4P, n
         u1 = b(1, 1:n, iy, iz)
         call compact_d1_line(ord, n, dxyz(1), u1, d1)
         div_b(1:n, iy, iz) = div_b(1:n, iy, iz) + d1(1:n)
      enddo
   enddo
   do iz = 1_I4P, n
      do ix = 1_I4P, n
         do iy = 1_I4P, n
            u1(iy) = b(2, ix, iy, iz)
         enddo
         call compact_d1_line(ord, n, dxyz(2), u1, d1)
         do iy = 1_I4P, n
            div_b(ix, iy, iz) = div_b(ix, iy, iz) + d1(iy)
         enddo
      enddo
   enddo
   do iy = 1_I4P, n
      do ix = 1_I4P, n
         do iz = 1_I4P, n
            u1(iz) = b(3, ix, iy, iz)
         enddo
         call compact_d1_line(ord, n, dxyz(3), u1, d1)
         do iz = 1_I4P, n
            div_b(ix, iy, iz) = div_b(ix, iy, iz) + d1(iz)
         enddo
      enddo
   enddo
   endsubroutine maxwell_div_compact

   subroutine run_whistler_case(is_compact, ord, n, par, err_linf, divb_rel_drift)
   !< Evolve 3-D oblique Whistler Maxwell PDE on `n^3` over `[0,3)x[0,2)x[0,1)` with SELAH `SCHEME_RK4`.
   logical,             intent(in)  :: is_compact
   integer(I4P),        intent(in)  :: ord, n
   type(amos_params_t), intent(in)  :: par
   real(R_P),           intent(out) :: err_linf, divb_rel_drift
   real(R_P), parameter             :: LX_BOX = 3.0_R_P, LY_BOX = 2.0_R_P, LZ_BOX = 1.0_R_P, T_END = 0.04_R_P
   real(R_P), allocatable, target   :: q(:, :, :, :)
   real(R_P), allocatable           :: curl_d(:, :, :, :), curl_b(:, :, :, :), div0(:, :, :), div1(:, :, :)
   real(R_P), pointer               :: qs(:, :, :, :), rhs(:, :, :, :)
   type(stepper)                    :: st
   type(box)                        :: bx
   real(R_P)                        :: dxyz(3), dt, t_now, t_stg, x, y, z, b_scale
   real(R_P)                        :: q_ex(AMOS_NV_MAXWELL), j_vec(3), v_vec(3)
   integer(I4P)                     :: nsteps, step, ks, ix, iy, iz

   dxyz   = [LX_BOX / real(n, R_P), LY_BOX / real(n, R_P), LZ_BOX / real(n, R_P)]
   ! Scale dt ~ h^2 (using real division!) so RK4 temporal O(dt^4) = O(h^8) stays well below spatial truncation up to p8
   nsteps = max(4_I4P, nint(8.0_R_P * ((real(n, R_P) / 8.0_R_P) ** 2)))
   dt     = T_END / real(nsteps, R_P)

   allocate(q(6, n, n, n), curl_d(3, n, n, n), curl_b(3, n, n, n), div0(n, n, n), div1(n, n, n))
   do iz = 1_I4P, n
      z = real(iz - 1_I4P, R_P) * dxyz(3)
      do iy = 1_I4P, n
         y = real(iy - 1_I4P, R_P) * dxyz(2)
         do ix = 1_I4P, n
            x = real(ix - 1_I4P, R_P) * dxyz(1)
            call amos_pic_whistler_state(x, y, z, 0.0_R_P, par, q(1:6, ix, iy, iz), j_vec, v_vec)
         enddo
      enddo
   enddo
   b_scale = maxval(abs(q(4:6, :, :, :)))
   if (is_compact) then
      call maxwell_div_compact(ord, n, dxyz, q(4:6, :, :, :), div0)
   else
      call maxwell_div_explicit(ord, n, dxyz, q(4:6, :, :, :), div0)
   endif

   bx = box_interior(lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=[6_I4P, n, n, n], ngc=0_I4P, components=.true.)
   call st%initialize(SCHEME_RK4, FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=[6_I4P, n, n, n], &
                      components=.true.)

   t_now = 0.0_R_P
   do step = 1_I4P, nsteps
      call st%begin_step(bx, q)
      do ks = 1_I4P, st%stages()
         call st%begin_stage(ks, bx, dt, q)
         if (st%stage_state_is_q(ks)) then
            qs => q
         else
            call st%stage_state_view(qs)
         endif
         call st%rhs_register_view(rhs)
         t_stg = t_now + st%stage_time(ks) * dt
         if (is_compact) then
            call maxwell_curl_compact(ord, n, dxyz, qs(1:3, :, :, :), curl_d)
            call maxwell_curl_compact(ord, n, dxyz, qs(4:6, :, :, :), curl_b)
         else
            call maxwell_curl_explicit(ord, n, dxyz, qs(1:3, :, :, :), curl_d)
            call maxwell_curl_explicit(ord, n, dxyz, qs(4:6, :, :, :), curl_b)
         endif
         do iz = 1_I4P, n
            z = real(iz - 1_I4P, R_P) * dxyz(3)
            do iy = 1_I4P, n
               y = real(iy - 1_I4P, R_P) * dxyz(2)
               do ix = 1_I4P, n
                  x = real(ix - 1_I4P, R_P) * dxyz(1)
                  call amos_pic_whistler_state(x, y, z, t_stg, par, q_ex, j_vec, v_vec)
                  rhs(1:3, ix, iy, iz) = (1.0_R_P / par%mu0_em) * curl_b(1:3, ix, iy, iz) - j_vec(1:3)
                  rhs(4:6, ix, iy, iz) = -(1.0_R_P / par%eps0) * curl_d(1:3, ix, iy, iz)
               enddo
            enddo
         enddo
         call st%end_stage(ks, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
      t_now = real(step, R_P) * dt
   enddo
   call st%destroy

   if (is_compact) then
      call maxwell_div_compact(ord, n, dxyz, q(4:6, :, :, :), div1)
   else
      call maxwell_div_explicit(ord, n, dxyz, q(4:6, :, :, :), div1)
   endif
   divb_rel_drift = maxval(abs(div1 - div0)) / (b_scale / dxyz(3))

   err_linf = 0.0_R_P
   do iz = 1_I4P, n
      z = real(iz - 1_I4P, R_P) * dxyz(3)
      do iy = 1_I4P, n
         y = real(iy - 1_I4P, R_P) * dxyz(2)
         do ix = 1_I4P, n
            x = real(ix - 1_I4P, R_P) * dxyz(1)
            call amos_pic_whistler_state(x, y, z, t_now, par, q_ex, j_vec, v_vec)
            err_linf = max(err_linf, maxval(abs(q(1:6, ix, iy, iz) - q_ex(1:6))))
         enddo
      enddo
   enddo
   deallocate(q, curl_d, curl_b, div0, div1)
   endsubroutine run_whistler_case

   subroutine check_3d_maxwell_curl_and_involution
   !< Part 1A: 3-D Whistler Maxwell convergence (`c2..c8`, `p4..p8`), compact vs explicit ratio, and divB involution.
   integer(I4P), parameter :: EXP_ORDS(4) = [2_I4P, 4_I4P, 6_I4P, 8_I4P]
   integer(I4P), parameter :: CMP_ORDS(3) = [4_I4P, 6_I4P, 8_I4P]
   integer(I4P), parameter :: N_REP(4)    = [10_I4P, 12_I4P, 16_I4P, 24_I4P]
   integer(I4P), parameter :: N_QCK(2)    = [10_I4P, 16_I4P]
   type(amos_params_t)     :: par
   real(R_P)               :: e_run(4), d_run(4), p_obs, err_c4, err_p4, err_c6, err_p6
   integer(I4P)            :: ng, io, ord, ig, n_cur
   character(16)           :: sname

   call whistler_params(par)
   ng     = merge(4_I4P, 2_I4P, report)
   err_c4 = 0.0_R_P ; err_p4 = 0.0_R_P
   err_c6 = 0.0_R_P ; err_p6 = 0.0_R_P

   ! Explicit fd_curl_c{2,4,6,8}
   do io = 1_I4P, 4_I4P
      ord = EXP_ORDS(io)
      write(sname, '(A,I0)') 'fd_curl_c', ord
      do ig = 1_I4P, ng
         if (report) then
            n_cur = N_REP(ig)
         else
            n_cur = N_QCK(ig)
         endif
         call run_whistler_case(.false., ord, n_cur, par, e_run(ig), d_run(ig))
         worst_divb_drift = max(worst_divb_drift, d_run(ig))
         if (n_cur == 16_I4P .and. ord == 4_I4P) err_c4 = e_run(ig)
         if (n_cur == 16_I4P .and. ord == 6_I4P) err_c6 = e_run(ig)
         if (report) then
            write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
               'maxwell3d', trim(sname), ord, n_cur, real(1.0_R_P / real(n_cur, R_P), R8P), &
               real(e_run(ig), R8P), real(d_run(ig), R8P), real(32.0_R_P * epsilon(1.0_R_P) * real(n_cur, R_P), R8P)
         endif
         checks = checks + 1_I4P
         if (d_run(ig) > 500.0_R_P * epsilon(1.0_R_P)) then
            fails = fails + 1_I4P
            print '(A,A,1X,ES12.4)', 'MAXWELL DIVB DRIFT FAIL ', trim(sname), d_run(ig)
         endif
      enddo
      if (report) then
         p_obs = log(e_run(ng - 1_I4P) / e_run(ng)) / log(real(N_REP(ng), R_P) / real(N_REP(ng - 1_I4P), R_P))
      else
         p_obs = log(e_run(1) / e_run(2)) / log(real(N_QCK(2), R_P) / real(N_QCK(1), R_P))
      endif
      if ((.not. is_r4) .or. ord <= 4_I4P) then
         checks = checks + 1_I4P
         if (p_obs < real(ord, R_P) - 0.25_R_P) then
            fails = fails + 1_I4P
            print '(A,A,A,F7.3)', 'MAXWELL ORDER FAIL ', trim(sname), ': ', p_obs
         endif
      endif
   enddo

   ! Directional compact fd_d1_p{4,6,8}
   do io = 1_I4P, 3_I4P
      ord = CMP_ORDS(io)
      write(sname, '(A,I0)') 'fd_curl_p', ord
      do ig = 1_I4P, ng
         if (report) then
            n_cur = N_REP(ig)
         else
            n_cur = N_QCK(ig)
         endif
         call run_whistler_case(.true., ord, n_cur, par, e_run(ig), d_run(ig))
         worst_divb_drift = max(worst_divb_drift, d_run(ig))
         if (n_cur == 16_I4P .and. ord == 4_I4P) err_p4 = e_run(ig)
         if (n_cur == 16_I4P .and. ord == 6_I4P) err_p6 = e_run(ig)
         if (report) then
            write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
               'maxwell3d', trim(sname), ord, n_cur, real(1.0_R_P / real(n_cur, R_P), R8P), &
               real(e_run(ig), R8P), real(d_run(ig), R8P), real(64.0_R_P * epsilon(1.0_R_P) * real(n_cur, R_P), R8P)
         endif
         checks = checks + 1_I4P
         if (d_run(ig) > 500.0_R_P * epsilon(1.0_R_P)) then
            fails = fails + 1_I4P
            print '(A,A,1X,ES12.4)', 'MAXWELL COMPACT DIVB DRIFT FAIL ', trim(sname), d_run(ig)
         endif
      enddo
      if ((.not. is_r4) .or. ord <= 4_I4P) then
         if (report .and. ord == 8_I4P .and. (.not. is_r4)) then
            ! At N = 24, p8 error (~1e-13) approaches R8P round-off; measure on N = 12 -> 16
            p_obs = log(e_run(2) / e_run(3)) / log(16.0_R_P / 12.0_R_P)
         elseif (report) then
            p_obs = log(e_run(ng - 1_I4P) / e_run(ng)) / log(real(N_REP(ng), R_P) / real(N_REP(ng - 1_I4P), R_P))
         else
            p_obs = log(e_run(1) / e_run(2)) / log(real(N_QCK(2), R_P) / real(N_QCK(1), R_P))
         endif
         checks = checks + 1_I4P
         if (p_obs < real(ord, R_P) - 0.25_R_P) then
            fails = fails + 1_I4P
            print '(A,A,A,F7.3)', 'MAXWELL COMPACT ORDER FAIL ', trim(sname), ': ', p_obs
         endif
      endif
   enddo

   maxwell_p6_ratio = err_c6 / max(err_p6, tiny(1.0_R_P))
   if (.not. is_r4) then
      checks = checks + 2_I4P
      if (err_c4 < 2.5_R_P * err_p4) then
         fails = fails + 1_I4P
         print '(A,2ES12.4)', 'COMPACT P4 NOT >2.5X BETTER THAN C4: ', err_p4, err_c4
      endif
      if (err_c6 < 2.5_R_P * err_p6) then
         fails = fails + 1_I4P
         print '(A,2ES12.4)', 'COMPACT P6 NOT >2.5X BETTER THAN C6: ', err_p6, err_c6
      endif
   endif
   endsubroutine check_3d_maxwell_curl_and_involution

   subroutine check_pec_cavity_driven_balance
   !< Part 1B: Driven 3-D PEC-cavity magnetostatic equilibrium (`curl B = mu0 J`, stepped by SELAH `SCHEME_RK4`).
   integer(I4P), parameter        :: ORDS(3) = [2_I4P, 4_I4P, 6_I4P]
   integer(I4P), parameter        :: N_SUB = 6_I4P
   type(amos_params_t)            :: par
   real(R_P), target              :: q(6, N_SUB, N_SUB, N_SUB)
   real(R_P)                      :: q0(6, N_SUB, N_SUB, N_SUB), j_src(3, N_SUB, N_SUB, N_SUB)
   real(R_P), allocatable         :: b_ext(:, :, :, :)
   real(R_P), pointer             :: qs(:, :, :, :), rhs(:, :, :, :)
   type(stepper)                  :: st
   type(box)                      :: bx
   real(R_P)                      :: h, dt, dxyz(3), x0, y0, z0, x, y, z, a_v(3), b_v(3), j_v(3), c_b(3), c_d(3)
   real(R_P)                      :: by_x(-3:3), bz_x(-3:3), bx_y(-3:3), bz_y(-3:3), bx_z(-3:3), by_z(-3:3)
   real(R_P)                      :: dy_x(-3:3), dz_x(-3:3), dx_y(-3:3), dz_y(-3:3), dx_z(-3:3), dy_z(-3:3)
   real(R_P)                      :: e_cav(3), p_obs
   integer(I4P)                   :: io, ord, s, ig, ng_cav, ix, iy, iz, m, ks

   par         = amos_default_params()
   par%mode_id = AMOS_CAVITY_COIL_GAUSSIAN
   par%lx      = 1.0_R_P
   par%ly      = 1.0_R_P
   par%lz      = 1.0_R_P
   par%cx      = 0.5_R_P
   par%cy      = 0.5_R_P
   par%cz      = 0.5_R_P
   par%geom_a  = 0.16_R_P
   par%geom_c  = 0.16_R_P
   x0          = 0.28_R_P
   y0          = 0.31_R_P
   z0          = 0.29_R_P
   allocate(b_ext(3, -3:N_SUB+4, -3:N_SUB+4, -3:N_SUB+4))

   bx = box_interior(lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=[6_I4P, N_SUB, N_SUB, N_SUB], ngc=0_I4P, components=.true.)
   call st%initialize(SCHEME_RK4, FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=[6_I4P, N_SUB, N_SUB, N_SUB], &
                      components=.true.)

   ng_cav = merge(3_I4P, 2_I4P, report)
   do io = 1_I4P, 3_I4P
      ord = ORDS(io)
      s   = ord / 2_I4P
      do ig = 1_I4P, ng_cav
         h    = 0.024_R_P * (0.5_R_P ** (ig - 1_I4P))
         dxyz = [h, 0.95_R_P * h, 1.05_R_P * h]
         dt   = 0.004_R_P
         b_ext = 0.0_R_P
         do iz = 1_I4P - s, N_SUB + s
            z = z0 + real(iz - 1_I4P, R_P) * dxyz(3)
            do iy = 1_I4P - s, N_SUB + s
               y = y0 + real(iy - 1_I4P, R_P) * dxyz(2)
               do ix = 1_I4P - s, N_SUB + s
                  x = x0 + real(ix - 1_I4P, R_P) * dxyz(1)
                  call amos_em_pec_cavity_coil_abj(x, y, z, par, a_v, b_v, j_v)
                  b_ext(1:3, ix, iy, iz) = b_v(1:3)
                  if (ix >= 1_I4P .and. ix <= N_SUB .and. &
                      iy >= 1_I4P .and. iy <= N_SUB .and. &
                      iz >= 1_I4P .and. iz <= N_SUB) then
                     call amos_em_pec_cavity_coil_state(x, y, z, par, q0(1:6, ix, iy, iz))
                     j_src(1:3, ix, iy, iz) = j_v(1:3)
                  endif
               enddo
            enddo
         enddo
         q = q0
         call st%begin_step(bx, q)
         do ks = 1_I4P, st%stages()
            call st%begin_stage(ks, bx, dt, q)
            if (st%stage_state_is_q(ks)) then
               qs => q
            else
               call st%stage_state_view(qs)
            endif
            call st%rhs_register_view(rhs)
            b_ext(1:3, 1:N_SUB, 1:N_SUB, 1:N_SUB) = qs(4:6, 1:N_SUB, 1:N_SUB, 1:N_SUB)
            do iz = 1_I4P, N_SUB
               do iy = 1_I4P, N_SUB
                  do ix = 1_I4P, N_SUB
                     do m = -s, s
                        by_x(m) = b_ext(2, ix + m, iy, iz)
                        bz_x(m) = b_ext(3, ix + m, iy, iz)
                        bx_y(m) = b_ext(1, ix, iy + m, iz)
                        bz_y(m) = b_ext(3, ix, iy + m, iz)
                        bx_z(m) = b_ext(1, ix, iy, iz + m)
                        by_z(m) = b_ext(2, ix, iy, iz + m)
                        dy_x(m) = 0.0_R_P ; dz_x(m) = 0.0_R_P
                        dx_y(m) = 0.0_R_P ; dz_y(m) = 0.0_R_P
                        dx_z(m) = 0.0_R_P ; dy_z(m) = 0.0_R_P
                     enddo
                     if (ix - s >= 1_I4P .and. ix + s <= N_SUB .and. &
                         iy - s >= 1_I4P .and. iy + s <= N_SUB .and. &
                         iz - s >= 1_I4P .and. iz + s <= N_SUB) then
                        do m = -s, s
                           dy_x(m) = qs(2, ix + m, iy, iz)
                           dz_x(m) = qs(3, ix + m, iy, iz)
                           dx_y(m) = qs(1, ix, iy + m, iz)
                           dz_y(m) = qs(3, ix, iy + m, iz)
                           dx_z(m) = qs(1, ix, iy, iz + m)
                           dy_z(m) = qs(2, ix, iy, iz + m)
                        enddo
                     endif
                     call gideon_fd_curl_c(ord, by_x(-s:s), bz_x(-s:s), bx_y(-s:s), bz_y(-s:s), &
                                           bx_z(-s:s), by_z(-s:s), dxyz, c_b)
                     call gideon_fd_curl_c(ord, dy_x(-s:s), dz_x(-s:s), dx_y(-s:s), dz_y(-s:s), &
                                           dx_z(-s:s), dy_z(-s:s), dxyz, c_d)
                     rhs(1:3, ix, iy, iz) = (1.0_R_P / par%mu0_em) * c_b - j_src(1:3, ix, iy, iz)
                     rhs(4:6, ix, iy, iz) = -(1.0_R_P / par%eps0) * c_d
                  enddo
               enddo
            enddo
            call st%end_stage(ks, bx, dt, q)
         enddo
         call st%finish_step(bx, dt, q)
         e_cav(ig) = maxval(abs(q - q0)) / dt
         if (report) then
            write(ucsv, '(A,",",A,I0,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
               'pec_cavity', 'fd_curl_c', ord, ord, N_SUB * (2_I4P ** (ig - 1_I4P)), real(h, R8P), &
               real(e_cav(ig), R8P), 0.0_R8P, real(16.0_R_P * epsilon(1.0_R_P) / h, R8P)
         endif
      enddo
      if ((.not. is_r4) .or. ord <= 2_I4P) then
         p_obs  = log(e_cav(1) / e_cav(2)) / log(2.0_R_P)
         checks = checks + 1_I4P
         if (p_obs < real(ord, R_P) - 0.25_R_P) then
            fails = fails + 1_I4P
            print '(A,I0,A,F7.3)', 'PEC CAVITY DRIVEN CURL ORDER FAIL c', ord, ': ', p_obs
         endif
      endif
   enddo
   call st%destroy
   deallocate(b_ext)
   endsubroutine check_pec_cavity_driven_balance

   pure function smooth_mhd_bx(x, par) result(val)
   !< Periodic smooth `amos_mms_mhd_magnetic` Bx along y = 0.23, z = -0.19, t = 0.0.
   real(R_P),           intent(in) :: x
   type(amos_params_t), intent(in) :: par
   real(R_P)                       :: val
   real(R_P)                       :: by, bz, psi, div_b
   call amos_mms_mhd_magnetic(x, 0.23_R_P, -0.19_R_P, 0.0_R_P, par, val, by, bz, psi, div_b)
   endfunction smooth_mhd_bx

   pure function becker_pair_profile(x, par) result(val)
   !< Periodic Mach-2.5 Becker MHD shock-pair tangential B_y profile on [0, 1) (sharp shock at x=0.28, smooth return).
   real(R_P),           intent(in) :: x
   type(amos_params_t), intent(in) :: par
   real(R_P)                       :: val
   real(R_P)                       :: xp, xi1, xi2, rho, u, v, w, pr, tp, bx, by1, by2, bz, b_l, b_r
   xp  = x - floor(x)
   xi1 = (xp - 0.28_R_P) * 44.0_R_P
   xi2 = (0.72_R_P - xp) * 10.0_R_P
   call amos_ode_mhd_primitive(-20.0_R_P, 0.0_R_P, 0.0_R_P, 0.0_R_P, par, rho, u, v, w, pr, tp, bx, b_l, bz)
   call amos_ode_mhd_primitive( 20.0_R_P, 0.0_R_P, 0.0_R_P, 0.0_R_P, par, rho, u, v, w, pr, tp, bx, b_r, bz)
   call amos_ode_mhd_primitive(xi1, 0.0_R_P, 0.0_R_P, 0.0_R_P, par, rho, u, v, w, pr, tp, bx, by1, bz)
   call amos_ode_mhd_primitive(xi2, 0.0_R_P, 0.0_R_P, 0.0_R_P, par, rho, u, v, w, pr, tp, bx, by2, bz)
   val = b_l + (by1 - b_l) * (by2 - b_l) / max(b_r - b_l, 1.0e-12_R_P)
   endfunction becker_pair_profile

   subroutine advect_1d_diss(n, c_ord, sigma_mode, use_p6_filter, t_end, u0, u_end, mass_ok, energy_ok)
   !< Advect cell averages `u_t + u_x = 0` on `[0, 1)` with SELAH `SCHEME_RK4`, `gideon_fv_face_c` + dialled
   !< `gideon_fv_face_diss_c`, and optional periodic compact filter `gideon_fd_filter_p6` (`alpha_f = 0.48`).
   integer(I4P), intent(in)  :: n, c_ord, sigma_mode
   logical,      intent(in)  :: use_p6_filter
   real(R_P),    intent(in)  :: t_end, u0(n)
   real(R_P),    intent(out) :: u_end(n)
   logical,      intent(out) :: mass_ok, energy_ok
   real(R_P), target         :: u(n)
   real(R_P), pointer        :: us(:), rhs(:)
   type(stepper)             :: st
   type(box)                 :: bx
   real(R_P)                 :: h, dt, mass0, en_prev, en_now, flx(0:n), fc, fd, bdiss, sig, d2l, d2r, scale_u
   real(R_P)                 :: qw(-5:5), rf(n), wf(n), zf(n)
   integer(I4P)              :: nsteps, step, ks, i, m, ip

   h       = 1.0_R_P / real(n, R_P)
   if (sigma_mode == 1_I4P) then
      ! Scale dt ~ h^2 so RK4 O(dt^4) = O(h^8) stays well below bl7 O(h^7) spatial truncation
      nsteps = max(6_I4P, nint(t_end / (2.0_R_P * h * h)))
   else
      nsteps = max(4_I4P, nint(t_end / (0.20_R_P * h)))
   endif
   dt      = t_end / real(nsteps, R_P)
   u       = u0
   mass0   = sum(u0)
   en_prev = sum(u0 * u0)
   scale_u = max(maxval(abs(u0)) - minval(abs(u0)), 1.0e-12_R_P)
   mass_ok   = .true.
   energy_ok = .true.

   select case (c_ord)
   case (4_I4P) ; bdiss = FV_BDISS_S1
   case (6_I4P) ; bdiss = FV_BDISS_S2
   case (8_I4P) ; bdiss = FV_BDISS_S3
   case default ; bdiss = 0.0_R_P
   endselect

   bx = box_interior(lb=[1_I4P], ub=[n], ngc=0_I4P, components=.false.)
   call st%initialize(SCHEME_RK4, FORM_BUTCHER, lb=[1_I4P], ub=[n], components=.false.)

   do step = 1_I4P, nsteps
      call st%begin_step(bx, u)
      do ks = 1_I4P, st%stages()
         call st%begin_stage(ks, bx, dt, u)
         if (st%stage_state_is_q(ks)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(rhs)

         do i = 0_I4P, n
            do m = -4_I4P, 5_I4P
               ip    = 1_I4P + modulo(i - 1_I4P + m, n)
               qw(m) = us(ip)
            enddo
            call gideon_fv_face_c(c_ord, qw(1 - c_ord/2 : c_ord/2), fc)
            select case (c_ord)
            case (4_I4P) ; call gideon_fv_face_diss_c4(qw(-1:2), fd)
            case (6_I4P) ; call gideon_fv_face_diss_c6(qw(-2:3), fd)
            case (8_I4P) ; call gideon_fv_face_diss_c8(qw(-3:4), fd)
            case default ; fd = 0.0_R_P
            endselect
            if (sigma_mode == 0_I4P) then
               sig = 0.0_R_P
            elseif (sigma_mode == 1_I4P) then
               sig = 1.0_R_P
            else
               ! Smooth local curvature sensor in [0, 1] activating flux-form dissipation near steep shock layers
               d2l = abs(qw(1) - 2.0_R_P * qw(0) + qw(-1))
               d2r = abs(qw(2) - 2.0_R_P * qw(1) + qw(0))
               sig = min(1.0_R_P, 8.0_R_P * max(d2l, d2r) / scale_u)
            endif
            flx(i) = fc + sig * bdiss * fd
         enddo
         do i = 1_I4P, n
            rhs(i) = -(flx(i) - flx(i - 1_I4P)) / h
         enddo
         call st%end_stage(ks, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)

      if (use_p6_filter) then
         do i = 1_I4P, n
            do m = -3_I4P, 3_I4P
               ip    = 1_I4P + modulo(i - 1_I4P + m, n)
               qw(m) = u(ip)
            enddo
            call gideon_fd_filter_p6(qw(-3:3), 0.46_R_P, rf(i))
         enddo
         call gideon_tri_periodic_const(n, 0.46_R_P, 1.0_R_P, 0.46_R_P, rf, wf, zf)
         u = rf
      endif

      en_now = sum(u * u)
      if (en_now > en_prev * (1.0_R_P + 1.0e3_R_P * epsilon(1.0_R_P))) energy_ok = .false.
      en_prev = en_now
      if (abs(sum(u) - mass0) > 1.0e3_R_P * epsilon(1.0_R_P) * sum(abs(u0))) mass_ok = .false.
   enddo
   call st%destroy
   u_end = u
   endsubroutine advect_1d_diss

   pure function total_variation_periodic(n, u) result(tv)
   !< Periodic discrete total variation `sum_i |u(i+1) - u(i)|`.
   integer(I4P), intent(in) :: n
   real(R_P),    intent(in) :: u(n)
   real(R_P)                :: tv
   integer(I4P)             :: i, ip
   tv = 0.0_R_P
   do i = 1_I4P, n
      ip = 1_I4P + modulo(i, n)
      tv = tv + abs(u(ip) - u(i))
   enddo
   endfunction total_variation_periodic

   subroutine check_dissipation_filters_and_becker
   !< Part 2: Upwind-central split dissipation orders, explicit/compact Nyquist filters, and Becker shock capture.
   integer(I4P), parameter :: C_ORDS(3) = [4_I4P, 6_I4P, 8_I4P]
   integer(I4P), parameter :: F_ORDS(4) = [2_I4P, 4_I4P, 6_I4P, 8_I4P]
   integer(I4P), parameter :: NBK = 80_I4P
   type(amos_params_t)     :: par_mhd, par_bkr
   real(R_P), allocatable  :: u0(:), u1(:), ex(:), wf_loc(:), zf_loc(:), ub_prev(:)
   real(R_P)               :: e_adv(3), h, xc, p_obs, af, delta_l1, err_l1
   real(R_P)               :: unyq(64), f_exp(64), f_cmp(64), qw(-5:5), w1(64), z1(64)
   real(R_P)               :: e_fexp(3), e_fcmp(3), err_fexp6, err_fcmp6
   real(R_P)               :: ub0(NBK), ub_ex(NBK), ub_c6(NBK), ub_hyb(NBK), tv0, tv_c6, tv_hyb
   logical                 :: m_ok, e_ok
   integer(I4P)            :: io, ord, ig, ng_1d, n, n_prev, i, q, m, ip, s

   par_mhd         = amos_default_params()
   par_mhd%mode_id = AMOS_MHD_MMS_GLM_TELEGRAPH

   ng_1d = merge(3_I4P, 2_I4P, report)
   ! 2A: Smooth periodic AMOS advection with sigma = 1 (bl3, bl5, bl7 = c4/c6/c8 + bdiss * face_diss)
   do io = 1_I4P, 3_I4P
      ord = C_ORDS(io)
      do ig = 1_I4P, ng_1d
         n = 32_I4P * (2_I4P ** (ig - 1_I4P))
         h = 1.0_R_P / real(n, R_P)
         allocate(u0(n), u1(n), ex(n))
         do i = 1_I4P, n
            xc    = (real(i, R_P) - 0.5_R_P) * h
            u0(i) = 0.0_R_P
            ex(i) = 0.0_R_P
            do q = 1_I4P, 4_I4P
               u0(i) = u0(i) + amos_gl4_weight(q) * smooth_mhd_bx(amos_gl4_point(xc, h, q), par_mhd)
               ex(i) = ex(i) + amos_gl4_weight(q) * smooth_mhd_bx(amos_gl4_point(xc, h, q) - 0.15_R_P, par_mhd)
            enddo
         enddo
         call advect_1d_diss(n, ord, 1_I4P, .false., 0.15_R_P, u0, u1, m_ok, e_ok)
         e_adv(ig) = maxval(abs(u1 - ex))
         if (report) then
            write(ucsv, '(A,",",A,I0,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
               'upwind_split', 'fv_face_bl', ord - 1_I4P, ord - 1_I4P, n, real(h, R8P), real(e_adv(ig), R8P), &
               0.0_R8P, real(32.0_R_P * epsilon(1.0_R_P) / h, R8P)
         endif
         checks    = checks + 2_I4P
         if (.not. m_ok) then
            fails = fails + 1_I4P
            print '(A,I0)', 'DISSIPATION MASS NOT CONSERVED c', ord
         endif
         if (.not. e_ok) then
            fails = fails + 1_I4P
            print '(A,I0)', 'DISSIPATION ENERGY GREW c', ord
         endif
         deallocate(u0, u1, ex)
      enddo
      if ((.not. is_r4) .or. ord <= 4_I4P) then
         p_obs  = log(e_adv(1) / e_adv(2)) / log(2.0_R_P)
         checks = checks + 1_I4P
         ! With sigma = 1, c_{2s} + FV_BDISS * diss_{2s} is the upwind-biased bl_{2s-1} of design order (ord - 1)
         if (p_obs < real(ord - 1_I4P, R_P) - 0.25_R_P) then
            fails = fails + 1_I4P
            print '(A,I0,A,F7.3)', 'UPWIND-SPLIT DISSIPATION ORDER FAIL bl', ord - 1_I4P, ': ', p_obs
         endif
      endif
   enddo

   ! 2B: Explicit (`gideon_fd_filter_c{2..8}`) & Compact (`gideon_fd_filter_p{2..8}`, af = 0.45) Nyquist + orders
   af        = 0.45_R_P
   err_fexp6 = 0.0_R_P
   err_fcmp6 = 0.0_R_P
   do i = 1_I4P, 64_I4P
      unyq(i) = 1.5_R_P + 0.25_R_P * merge(1.0_R_P, -1.0_R_P, mod(i, 2_I4P) == 0_I4P)
   enddo
   do io = 1_I4P, 4_I4P
      ord = F_ORDS(io)
      s   = ord / 2_I4P
      do i = 1_I4P, 64_I4P
         do m = -s, s
            ip    = 1_I4P + modulo(i - 1_I4P + m, 64_I4P)
            qw(m) = unyq(ip)
         enddo
         call gideon_fd_filter_c(ord, qw(-s:s), f_exp(i))
         select case (ord)
         case (2_I4P) ; call gideon_fd_filter_p2(qw(-1:1), af, f_cmp(i))
         case (4_I4P) ; call gideon_fd_filter_p4(qw(-2:2), af, f_cmp(i))
         case (6_I4P) ; call gideon_fd_filter_p6(qw(-3:3), af, f_cmp(i))
         case (8_I4P) ; call gideon_fd_filter_p8(qw(-4:4), af, f_cmp(i))
         endselect
      enddo
      call gideon_tri_periodic_const(64_I4P, af, 1.0_R_P, af, f_cmp, w1, z1)
      checks = checks + 2_I4P
      if (maxval(abs(f_exp - 1.5_R_P)) > 64.0_R_P * epsilon(1.0_R_P)) then
         fails = fails + 1_I4P
         print '(A,I0)', 'EXPLICIT FILTER NYQUIST REMOVAL FAIL c', ord
      endif
      if (maxval(abs(f_cmp - 1.5_R_P)) > 128.0_R_P * epsilon(1.0_R_P)) then
         fails = fails + 1_I4P
         print '(A,I0)', 'COMPACT FILTER NYQUIST REMOVAL FAIL p', ord
      endif

      ! Smooth order preservation on AMOS periodic magnetic wave
      do ig = 1_I4P, ng_1d
         n = 32_I4P * (2_I4P ** (ig - 1_I4P))
         h = 1.0_R_P / real(n, R_P)
         allocate(u0(n), u1(n), ex(n))
         do i = 1_I4P, n
            u0(i) = smooth_mhd_bx(real(i - 1_I4P, R_P) * h, par_mhd)
         enddo
         do i = 1_I4P, n
            do m = -s, s
               ip    = 1_I4P + modulo(i - 1_I4P + m, n)
               qw(m) = u0(ip)
            enddo
            call gideon_fd_filter_c(ord, qw(-s:s), u1(i))
            select case (ord)
            case (2_I4P) ; call gideon_fd_filter_p2(qw(-1:1), af, ex(i))
            case (4_I4P) ; call gideon_fd_filter_p4(qw(-2:2), af, ex(i))
            case (6_I4P) ; call gideon_fd_filter_p6(qw(-3:3), af, ex(i))
            case (8_I4P) ; call gideon_fd_filter_p8(qw(-4:4), af, ex(i))
            endselect
         enddo
         allocate(wf_loc(n), zf_loc(n))
         call gideon_tri_periodic_const(n, af, 1.0_R_P, af, ex, wf_loc, zf_loc)
         deallocate(wf_loc, zf_loc)
         e_fexp(ig) = maxval(abs(u1 - u0))
         e_fcmp(ig) = maxval(abs(ex - u0))
         if (report) then
            write(ucsv, '(A,",",A,I0,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
               'filter', 'fd_filter_c', ord, ord, n, real(h, R8P), real(e_fexp(ig), R8P), 0.0_R8P, &
               real(16.0_R_P * epsilon(1.0_R_P), R8P)
            write(ucsv, '(A,",",A,I0,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
               'filter', 'fd_filter_p', ord, ord, n, real(h, R8P), real(e_fcmp(ig), R8P), 0.0_R8P, &
               real(32.0_R_P * epsilon(1.0_R_P), R8P)
         endif
         if (ord == 6_I4P .and. ig == 1_I4P) then
            err_fexp6 = e_fexp(1)
            err_fcmp6 = e_fcmp(1)
         endif
         deallocate(u0, u1, ex)
      enddo
      if ((.not. is_r4) .or. ord <= 4_I4P) then
         checks = checks + 1_I4P
         p_obs  = log(e_fexp(1) / e_fexp(2)) / log(2.0_R_P)
         if (p_obs < real(ord, R_P) - 0.25_R_P) then
            fails = fails + 1_I4P
            print '(A,I0,A,F7.3)', 'EXPLICIT FILTER ORDER FAIL c', ord, ': ', p_obs
         endif
      endif
      if ((.not. is_r4) .or. ord <= 2_I4P) then
         checks = checks + 1_I4P
         p_obs  = log(e_fcmp(1) / e_fcmp(2)) / log(2.0_R_P)
         if (p_obs < real(ord, R_P) - 0.25_R_P) then
            fails = fails + 1_I4P
            print '(A,I0,A,F7.3)', 'COMPACT FILTER ORDER FAIL p', ord, ': ', p_obs
         endif
      endif
   enddo
   if (.not. is_r4) then
      checks = checks + 1_I4P
      if (err_fexp6 < 3.0_R_P * err_fcmp6) then
         fails = fails + 1_I4P
         print '(A,2ES12.4)', 'COMPACT FILTER P6 NOT >3X LESS INTRUSIVE THAN EXPLICIT C6: ', err_fcmp6, err_fexp6
      endif
   endif

   ! 2C: Coarse Mach-2.5 visco-resistive Becker MHD shock-pair advection (central c6 vs dialled diss_c6 + filter_p6)
   par_bkr         = amos_default_params()
   par_bkr%mode_id = AMOS_MHD_BECKER_MF2P5_POW
   h               = 1.0_R_P / real(NBK, R_P)
   do i = 1_I4P, NBK
      xc        = (real(i, R_P) - 0.5_R_P) * h
      ub0(i)    = 0.0_R_P
      ub_ex(i)  = 0.0_R_P
      do q = 1_I4P, 4_I4P
         ub0(i)   = ub0(i)   + amos_gl4_weight(q) * becker_pair_profile(amos_gl4_point(xc, h, q), par_bkr)
         ub_ex(i) = ub_ex(i) + amos_gl4_weight(q) * becker_pair_profile(amos_gl4_point(xc, h, q) - 0.25_R_P, par_bkr)
      enddo
   enddo
   tv0 = total_variation_periodic(NBK, ub0)
   call advect_1d_diss(NBK, 6_I4P, 0_I4P, .false., 0.25_R_P, ub0, ub_c6, m_ok, e_ok)
   checks = checks + 1_I4P
   if (.not. m_ok) fails = fails + 1_I4P
   call advect_1d_diss(NBK, 6_I4P, 2_I4P, .true.,  0.25_R_P, ub0, ub_hyb, m_ok, e_ok)
   checks = checks + 2_I4P
   if (.not. m_ok .or. .not. e_ok) then
      fails = fails + 1_I4P
      print '(A,2L2)', 'BECKER DIALLED DISSIPATION MASS/ENERGY FAIL: ', m_ok, e_ok
   endif
   tv_c6  = total_variation_periodic(NBK, ub_c6)
   tv_hyb = total_variation_periodic(NBK, ub_hyb)
   becker_tv_reduction = (max(tv_c6 - tv0, 0.0_R_P) - max(tv_hyb - tv0, 0.0_R_P)) / max(tv_c6 - tv0, 1.0e-12_R_P)
   checks = checks + 2_I4P
   if (tv_c6 <= 1.15_R_P * tv0) then
      fails = fails + 1_I4P
      print '(A,2ES12.4)', 'CENTRAL C6 DID NOT EXHIBIT GIBBS OVERSHOOT ON COARSE BECKER SHOCK: ', tv_c6, tv0
   endif
   if (becker_tv_reduction < 0.60_R_P) then
      fails = fails + 1_I4P
      print '(A,F7.3)', 'DIALLED DISSIPATION + P6 FILTER CUT <60% OF GIBBS TV OVERSHOOT: ', becker_tv_reduction
   endif

   if (report) then
      do i = 1_I4P, NBK
         xc = (real(i, R_P) - 0.5_R_P) * h
         write(uprf, '(ES16.8E4,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
            real(xc, R8P), real(ub_ex(i), R8P), real(ub_c6(i), R8P), real(ub_hyb(i), R8P)
      enddo
      ! 2D: 4-grid Solution-Verification sweep (N = 40, 80, 160, 320, r = 2) on Becker shock-pair advection (L1 norm)
      do ig = 1_I4P, 4_I4P
         n = 40_I4P * (2_I4P ** (ig - 1_I4P))
         h = 1.0_R_P / real(n, R_P)
         allocate(u0(n), u1(n), ex(n))
         do i = 1_I4P, n
            xc    = (real(i, R_P) - 0.5_R_P) * h
            u0(i) = 0.0_R_P
            ex(i) = 0.0_R_P
            do q = 1_I4P, 4_I4P
               u0(i) = u0(i) + amos_gl4_weight(q) * becker_pair_profile(amos_gl4_point(xc, h, q), par_bkr)
               ex(i) = ex(i) + amos_gl4_weight(q) * becker_pair_profile(amos_gl4_point(xc, h, q) - 0.25_R_P, par_bkr)
            enddo
         enddo
         call advect_1d_diss(n, 6_I4P, 2_I4P, .true., 0.25_R_P, u0, u1, m_ok, e_ok)
         err_l1   = sum(abs(u1 - ex)) / real(n, R_P)
         delta_l1 = 0.0_R_P
         if (ig > 1_I4P) then
            n_prev = n / 2_I4P
            do i = 1_I4P, n_prev
               delta_l1 = delta_l1 + abs(0.5_R_P * (u1(2_I4P * i - 1_I4P) + u1(2_I4P * i)) - ub_prev(i))
            enddo
            delta_l1 = delta_l1 / real(n_prev, R_P)
            deallocate(ub_prev)
         endif
         allocate(ub_prev(n))
         ub_prev = u1
         write(ucsv, '(A,",",A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
            'becker_solvv', 'fv_face_c6', 1_I4P, n, real(h, R8P), real(err_l1, R8P), real(delta_l1, R8P), &
            real(2.0e-14_R8P + 32.0_R8P * real(epsilon(1.0_R_P), R8P), R8P)
         deallocate(u0, u1, ex)
      enddo
      if (allocated(ub_prev)) deallocate(ub_prev)
   endif
   endsubroutine check_dissipation_filters_and_becker
endprogram gideon_vv_amos
