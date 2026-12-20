!< GIDEON verification (A3): linear advection of a wave packet with centred and upwind first derivatives.
program gideon_vv_advection
!< GIDEON verification (A3): linear advection of a wave packet with centred and upwind first derivatives.
!<
!< u_t + u_x = 0 on the periodic [0, 1), N = 128 cells, cell averages advanced by RK4 at CFL 0.25 for two periods (the
!< time integrator is SELAH's: the stepper with SCHEME_RK4 in the Butcher form, on the rank-1 field; GIDEON is the
!< source of the space operators, SELAH of the time operators, SELAH issue #2),
!< the derivative du/dx averaged over each cell given by a GIDEON kernel: gideon_fv_d1_c2 and gideon_fv_d1_c4
!< (centred), gideon_fv_d1_ul2 (upwind for this flow, the stencil on the left side). The packet
!< u0 = exp(-((x - 1/2)/0.07)^2) sin(16 pi x) has its carrier at xi = k h = pi/8: there the centred kernels disperse
!< (the packet travels at their group velocity, below 1) and do not dissipate, the upwind one dissipates (its
!< modified wavenumber, A3). The exact solution is u0(x - t), averaged over the cells by 5-point Gauss-Legendre
!< quadrature, as the initial data.
!<
!< Frozen bounds (written before the run): the cell averages' sum (the mass) is kept within 1e3 eps sum|u0| by every
!< kernel (flux form); the discrete energy sum u^2 never grows (RK4 at CFL 0.25 inside the stability region of all
!< three); after two periods the upwind kernel has lost at least half of the energy and the fourth-order centred one
!< has a smaller error than the second-order one.
!<
!< Report mode (scripts/run_report.sh): with GIDEON_REPORT_DIR set, the frames of the animation are written to
!< advection-frames-<kernel>.dat there: the first line the cell centres, then per frame t, u(1:N), exact(1:N). The
!< animation of the documentation (docs/scripts/make_animations.py) is drawn from them: GIDEON's compiled kernels,
!< not a re-implementation.
use penf, only : I4P, R8P, R_P
use gideon
use selah, only : stepper, box, box_interior, SCHEME_RK4, FORM_BUTCHER
implicit none
integer(I4P), parameter :: N = 128, G = 5, NK = 3, PERIODS = 2, EVERY = 8
real(R_P),    parameter :: CFL = 0.25_R_P, H = 1._R_P/N, DT = CFL*H
real(R_P),    parameter :: X0 = 0.5_R_P, SIGMA = 0.07_R_P
real(R_P),    parameter :: PI = 3.14159265358979323846264338327950288_R_P
character(*), parameter :: NAMES(NK) = ['fv_d1_c2 ', 'fv_d1_c4 ', 'fv_d1_ul2']
real(R_P), target  :: u(N)
real(R_P)          :: u0(N), ex(N), xc(N)
real(R_P), pointer :: us(:), r(:)
type(stepper)      :: st
type(box)          :: bx
real(R_P)    :: mass0, energy0, energy, energy_prev, err(NK), energy_end(NK), t
integer(I4P) :: kk, step, nsteps, i, fails, uf, k
character(4096) :: report_dir
integer      :: rlen
logical      :: report

call get_environment_variable('GIDEON_REPORT_DIR', report_dir, length=rlen)
report = rlen > 0
fails = 0
do i=1, N
   xc(i) = (i - 0.5_R_P)*H
enddo
call averages(0._R_P, u0)
mass0 = sum(u0) ; energy0 = sum(u0**2)
nsteps = nint(PERIODS/DT)
! the field u(1:N) with no ghost cells (the residual wraps the indices): its box is the whole field
bx = box_interior(lb=[1_I4P], ub=[N], ngc=0_I4P, components=.false.)
call st%initialize(SCHEME_RK4, FORM_BUTCHER, lb=[1_I4P], ub=[N], components=.false.)
do kk=1, NK
   u = u0
   energy_prev = energy0
   t = 0._R_P
   if (report) then
      open(newunit=uf, file=trim(report_dir)//'/advection-frames-'//trim(NAMES(kk))//'.dat', action='write', &
           status='replace')
      write(uf, '(*(1X,ES24.16E3))') real(xc, R8P)
      write(uf, '(*(1X,ES24.16E3))') real(t, R8P), real(u, R8P), real(u0, R8P)
   endif
   do step=1, nsteps
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, DT, u)
         if (st%stage_state_is_q(k)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         call rhs(kk, us, r)
         call st%end_stage(k, bx, DT, u)
      enddo
      call st%finish_step(bx, DT, u)
      t = step*DT
      energy = sum(u**2)
      if (energy > energy_prev*(1 + 1.e3_R_P*epsilon(1._R_P))) then
         fails = fails + 1
         print '(A,A,A,I0)', 'ENERGY GROWS ', trim(NAMES(kk)), ' at step ', step
         exit
      endif
      energy_prev = energy
      if (abs(sum(u) - mass0) > 1.e3_R_P*epsilon(1._R_P)*sum(abs(u0))) then
         fails = fails + 1
         print '(A,A,A,I0)', 'MASS NOT KEPT ', trim(NAMES(kk)), ' at step ', step
         exit
      endif
      if (report .and. mod(step, EVERY) == 0) then
         call averages(t, ex)
         write(uf, '(*(1X,ES24.16E3))') real(t, R8P), real(u, R8P), real(ex, R8P)
      endif
   enddo
   if (report) close(uf)
   call averages(t, ex)
   err(kk) = maxval(abs(u - ex))
   energy_end(kk) = sum(u**2)/energy0
   print '(A,A,A,F6.3,A,ES10.3,A,F7.4)', 'gideon_vv_advection: ', NAMES(kk), ' t = ', t, ', max error ', err(kk), &
                                         ', energy kept ', energy_end(kk)
enddo
if (energy_end(3) > 0.5_R_P) then
   fails = fails + 1
   print '(A)', 'UPWIND DOES NOT DISSIPATE'
endif
if (err(2) >= err(1)) then
   fails = fails + 1
   print '(A)', 'FOURTH ORDER NOT BETTER THAN SECOND'
endif
call st%destroy
if (report) call write_advection_vv_csv
if (fails > 0) error stop 'gideon_vv_advection: failed'
print '(A)', 'gideon_vv_advection: ok'
contains
   function kind_tag() result(tag)
   !< The bits of the working kind, the suffix of the report files: 32 or 64.
   character(:), allocatable :: tag
   character(8)              :: buf
   write(buf, '(I0)') storage_size(1._R_P)
   tag = trim(buf)
   endfunction kind_tag

   subroutine write_advection_vv_csv
   !< Multi-grid (N = 256, 512, 1024, 2048, r = 2) Code-Verification + Solution-Verification (Roache GCI) sweep for report.
   integer(I4P), parameter        :: N_SWEEP(4) = [256_I4P, 512_I4P, 1024_I4P, 2048_I4P]
   integer(I4P), parameter        :: DES_ORD(3) = [2_I4P, 4_I4P, 2_I4P]
   real(R_P), allocatable, target :: ug(:)
   real(R_P), allocatable         :: ug_ex(:), ug_prev(:), wg(:)
   real(R_P), pointer             :: ugs(:), rg(:)
   type(stepper)                  :: stg
   type(box)                      :: bxg
   real(R_P)                      :: hg, dtg, tg, dval, err_inf, err_l1, delta_l1, a_l, b_l
   integer(I4P)                   :: ik, ig, ng, ng_prev, nst, ist, iks, j, q, ucsv, ios
   real(R_P), parameter :: XQ(5) = [-0.9061798459386639927976268782993929651_R_P, &
                                    -0.5384693101056830910363144207002088049_R_P, &
                                     0._R_P, &
                                     0.5384693101056830910363144207002088049_R_P, &
                                     0.9061798459386639927976268782993929651_R_P]
   real(R_P), parameter :: WQ(5) = [0.2369268850561890875142640407199173626_R_P, &
                                    0.4786286704993664680412915148356381929_R_P, &
                                    0.5688888888888888888888888888888888889_R_P, &
                                    0.4786286704993664680412915148356381929_R_P, &
                                    0.2369268850561890875142640407199173626_R_P]

   open(newunit=ucsv, file=trim(report_dir)//'/advection-vv-r'//kind_tag()//'.csv', action='write', status='replace', &
        iostat=ios)
   if (ios /= 0) error stop 'gideon_vv_advection: cannot write advection-vv CSV'
   write(ucsv, '(A)') 'kernel,design,n,h,err_linf,err_l1,delta_sol_l1,floor'

   do ik = 1_I4P, NK
      do ig = 1_I4P, 4_I4P
         ng  = N_SWEEP(ig)
         hg  = 1._R_P / real(ng, R_P)
         dtg = CFL * hg
         nst = nint(real(PERIODS, R_P) / dtg)
         dtg = real(PERIODS, R_P) / real(nst, R_P)
         allocate(ug(ng), ug_ex(ng), wg(1-G:ng+G))
         do j = 1_I4P, ng
            a_l = (j - 1_I4P) * hg ; b_l = j * hg
            ug(j) = 0._R_P ; ug_ex(j) = 0._R_P
            do q = 1_I4P, 5_I4P
               ug(j)    = ug(j)    + WQ(q) * u_exact(0.5_R_P * (a_l + b_l) + 0.5_R_P * (b_l - a_l) * XQ(q))
               ug_ex(j) = ug_ex(j) + WQ(q) * u_exact(0.5_R_P * (a_l + b_l) + 0.5_R_P * (b_l - a_l) * XQ(q) &
                                                     - real(PERIODS, R_P))
            enddo
            ug(j)    = 0.5_R_P * ug(j)
            ug_ex(j) = 0.5_R_P * ug_ex(j)
         enddo
         bxg = box_interior(lb=[1_I4P], ub=[ng], ngc=0_I4P, components=.false.)
         call stg%initialize(SCHEME_RK4, FORM_BUTCHER, lb=[1_I4P], ub=[ng], components=.false.)
         do ist = 1_I4P, nst
            call stg%begin_step(bxg, ug)
            do iks = 1_I4P, stg%stages()
               call stg%begin_stage(iks, bxg, dtg, ug)
               if (stg%stage_state_is_q(iks)) then
                  ugs => ug
               else
                  call stg%stage_state_view(ugs)
               endif
               call stg%rhs_register_view(rg)
               wg(1:ng)      = ugs
               wg(1-G:0)     = ugs(ng-G+1:ng)
               wg(ng+1:ng+G) = ugs(1:G)
               do j = 1_I4P, ng
                  select case (ik)
                  case (1_I4P) ; call gideon_fv_d1_c2(wg(j-1:j+1), hg, dval)
                  case (2_I4P) ; call gideon_fv_d1_c4(wg(j-2:j+2), hg, dval)
                  case (3_I4P) ; call gideon_fv_d1_ul2(wg(j-2:j), hg, dval)
                  endselect
                  rg(j) = -dval
               enddo
               call stg%end_stage(iks, bxg, dtg, ug)
            enddo
            call stg%finish_step(bxg, dtg, ug)
            tg = ist * dtg
         enddo
         call stg%destroy
         err_inf  = maxval(abs(ug - ug_ex))
         err_l1   = sum(abs(ug - ug_ex)) / real(ng, R_P)
         delta_l1 = 0._R_P
         if (ig > 1_I4P) then
            ng_prev = ng / 2_I4P
            do j = 1_I4P, ng_prev
               delta_l1 = delta_l1 + abs(0.5_R_P * (ug(2_I4P * j - 1_I4P) + ug(2_I4P * j)) - ug_prev(j))
            enddo
            delta_l1 = delta_l1 / real(ng_prev, R_P)
            deallocate(ug_prev)
         endif
         allocate(ug_prev(ng))
         ug_prev = ug
         write(ucsv, '(A,",",I0,",",I0,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4,",",ES16.8E4)') &
            trim(NAMES(ik)), DES_ORD(ik), ng, real(hg, R8P), real(err_inf, R8P), real(err_l1, R8P), &
            real(delta_l1, R8P), real(64._R_P * epsilon(1._R_P) / hg, R8P)
         deallocate(ug, ug_ex, wg)
      enddo
      if (allocated(ug_prev)) deallocate(ug_prev)
   enddo
   close(ucsv)
   endsubroutine write_advection_vv_csv

   subroutine rhs(kk, v, dvdt)
   !< -du/dx averaged over every cell, periodic, by kernel kk.
   integer(I4P), intent(in)  :: kk
   real(R_P),    intent(in)  :: v(N)
   real(R_P),    intent(out) :: dvdt(N)
   real(R_P)                 :: w(1-G:N+G), d
   integer(I4P)              :: j
   w(1:N) = v
   w(1-G:0) = v(N-G+1:N)
   w(N+1:N+G) = v(1:G)
   do j=1, N
      select case(kk)
      case(1) ; call gideon_fv_d1_c2(w(j-1:j+1), H, d)
      case(2) ; call gideon_fv_d1_c4(w(j-2:j+2), H, d)
      case(3) ; call gideon_fv_d1_ul2(w(j-2:j), H, d)
      endselect
      dvdt(j) = -d
   enddo
   endsubroutine rhs

   pure function u_exact(x) result(v)
   !< The packet, periodic.
   real(R_P), intent(in) :: x
   real(R_P)             :: v, y
   y = x - floor(x)
   v = exp(-((y - X0)/SIGMA)**2)*sin(16*PI*y)
   endfunction u_exact

   subroutine averages(tt, v)
   !< Cell averages of u0(x - tt), 5-point Gauss-Legendre per cell.
   real(R_P), intent(in)  :: tt
   real(R_P), intent(out) :: v(N)
   real(R_P), parameter   :: GX(5) = [-0.906179845938663992797626878299392965_R_P, &
                                      -0.538469310105683091036314420700208805_R_P, 0._R_P, &
                                       0.538469310105683091036314420700208805_R_P, &
                                       0.906179845938663992797626878299392965_R_P]
   real(R_P), parameter   :: GW(5) = [0.236926885056189087514264040719917363_R_P, &
                                      0.478628670499366468041291514835638192_R_P, &
                                      0.568888888888888888888888888888888889_R_P, &
                                      0.478628670499366468041291514835638192_R_P, &
                                      0.236926885056189087514264040719917363_R_P]
   integer(I4P)           :: j, m
   do j=1, N
      v(j) = 0._R_P
      do m=1, 5
         v(j) = v(j) + GW(m)*u_exact(xc(j) + 0.5_R_P*H*GX(m) - tt)
      enddo
      v(j) = 0.5_R_P*v(j)
   enddo
   endsubroutine averages
endprogram gideon_vv_advection
