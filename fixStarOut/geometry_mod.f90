module geometry_mod
  use parameters, only: dp, pi, tupi, hg, zero, one, two, half, nx, ny, npts, xshift, yshift, xmin, ymin, mu, cpi, scc, vco, ylength, ymid
  use grid_types
  use simulation_utils, only: velocityFCN
  use small_solver_mod
  implicit none
  private
  public :: update_geometry_wrapper, getCorrection, compute_correction_on_grid, valatIBpt, evalCx, evalmpoly, apply_fresh_cleared_correction, apply_full_correction

contains

  ! Wrapper to be called by LagrangianGrid%update_geometry or directly
  subroutine update_geometry_wrapper(lag_grid, eul_grid, dt, isel)
    type(LagrangianGrid), intent(inout) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    real(dp), intent(in) :: dt
    integer, intent(in) :: isel
    
    ! 1. Compute smooth representation (BdyQuadParametric)
    call compute_boundary_poly(lag_grid)
    
    ! 2. Tagging
    call tag_grid(lag_grid, eul_grid, isel)
    
    ! 3. Compute geometric links (part of getGeometry)
    call compute_grid_links(lag_grid, eul_grid, isel)
    
  end subroutine update_geometry_wrapper

  subroutine compute_boundary_poly(lag_grid)
    type(LagrangianGrid), intent(inout) :: lag_grid
    
    integer :: k, kprev, knext, idx, idx_next, idx_prev, il
    real(dp) :: s(lag_grid%npts + 1), s0, s1, s2, ds
    real(dp) :: x0, x1, x2, y0, y1, y2
    real(dp) :: tp1, tp2, tmp
    real(dp) :: mA(3,3), AF(3,3), rhs(3), sol(3), mR(3), mC(3), work(12)
    real(dp) :: rcond, ferr(1), berr(1), pc(3), rx(3), ry(3), pA(3,3), xx(3)
    integer :: ipiv(3), info, iwork(3)
    character(1) :: equed
    
    ! External LAPACK routine
    ! External LAPACK routine removed
    
    s(1:lag_grid%npts) = scc(1:lag_grid%npts)
    s(lag_grid%npts+1) = tupi + s(1)
    
    ! Loop over points
    do k = 1, lag_grid%npts
        kprev = merge(lag_grid%npts, k-1, k == 1)
        knext = merge(1, k+1, k == lag_grid%npts)
        
        s0 = s(kprev)
        s1 = s(k)
        s2 = s(knext)
        
        if (k == 1) then
            s0 = s0 - tupi
        else if (k == lag_grid%npts) then
            s2 = tupi
        endif
        
        x0 = lag_grid%x(knext); x1 = lag_grid%x(k); x2 = lag_grid%x(kprev)
        y0 = lag_grid%y(knext); y1 = lag_grid%y(k); y2 = lag_grid%y(kprev)
        
        lag_grid%mk(1, k) = s(k)
        
        ! Setup matrix for x coefficients
        mA(1,1)=1.0_dp; mA(1,2)=s0; mA(1,3)=s0*s0
        mA(2,1)=1.0_dp; mA(2,2)=s1; mA(2,3)=s1*s1
        mA(3,1)=1.0_dp; mA(3,2)=s2; mA(3,3)=s2*s2
        
        rx(1)=x2; rx(2)=x1; rx(3)=x0
        
        ! Solve for x coefficients using solve_linear_system
        pc = rx
        pA = mA
        call solve_linear_system(3, pA, pc, xx, rcond, info)
        
        if (info /= 0) then
            print *, "solve_linear_system failed in compute_boundary_poly (x) at k=", k
            stop
        endif
        
        lag_grid%mk(2:4, k) = xx(1:3)
        
        ! Solve for y coefficients
        ry(1)=y2; ry(2)=y1; ry(3)=y0
        pc = ry
        pA = mA
        call solve_linear_system(3, pA, pc, xx, rcond, info)
                    
        if (info /= 0) then
            print *, "solve_linear_system failed in compute_boundary_poly (y) at k=", k
            stop
        endif
        
        lag_grid%mk(5:7, k) = xx(1:3)
        
        ! Compute Normal
        if ( k == 1) then
            tp1 =  lag_grid%mk(3, k) ! s=0
            tp2 =  lag_grid%mk(6, k) ! s=0
        else
            tp1 =  2._dp*lag_grid%mk(4, k)*lag_grid%mk(1, k)+lag_grid%mk(3, k)
            tp2 =  2._dp*lag_grid%mk(7, k)*lag_grid%mk(1, k)+lag_grid%mk(6, k)
        endif
        tmp = sqrt(tp1*tp1+tp2*tp2)
        if (tmp < 1.0e-14_dp) then
            print *, 'Error: Zero tangent vector at boundary point k=', k
            print *, 'tp1=', tp1, ' tp2=', tp2
            stop 'Degenerate geometry in compute_boundary_poly'
        endif
        ! Outward normal for Forward (CCW) parametrization: (dy, -dx) -> (tp2, -tp1)
        lag_grid%normal(k, 1) = tp2/tmp
        lag_grid%normal(k, 2) = -tp1/tmp
    enddo

  end subroutine compute_boundary_poly

  subroutine tag_grid(lag_grid, eul_grid, isel)
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    integer, intent(in) :: isel
    
    integer :: i, j, k, nx_local, ny_local, js, kk, idx
    real(dp) :: x, y, dx, dy, dist_sq, min_dist, tmp, tp1, xt, yt
    logical :: alll, al(1) ! Assuming nib=1
    
    nx_local = eul_grid%nx_grid
    ny_local = eul_grid%ny_grid
    dx = eul_grid%dx
    dy = eul_grid%dy
    
    ! Initialize
    eul_grid%id = 0
    eul_grid%idf = 0
    eul_grid%kaic = -1
    
    do j = 1, ny_local
        do i = 1, nx_local
            ! Optimization: Check if neighbors were tagged in previous step
            ! oid stores previous id (0 or 1/-1?)
            ! In original code: oid stores id (0 or 1)
            ! kdf stores idf (-1 or 1)
            ! If isel != -1, use previous info to skip
            
!            js = abs(eul_grid%oid(i, j)) + abs(eul_grid%oid(i-1, j)) + &
!                 abs(eul_grid%oid(i+1, j)) + abs(eul_grid%oid(i, j-1)) + &
!                 abs(eul_grid%oid(i, j+1))
                 
!            if ((isel /= -1) .and. (js == 0)) then
!                eul_grid%idf(i, j) = eul_grid%chkerc(i, j) ! kdf in original
!                cycle ! goto 678 equivalent
!            endif
            
            x = eul_grid%x_min + (i - xshift) * dx
            y = eul_grid%y_min + (j - yshift) * dy
            
            ! Find closest IB point
            min_dist = 1.0e10_dp
            kk = 1
            do k = 1, lag_grid%npts
                dist_sq = (x - lag_grid%x(k))**2 + (y - lag_grid%y(k))**2
                if (dist_sq <= min_dist) then
                    min_dist = dist_sq
                    kk = k
                endif
            enddo
            
            eul_grid%dmapc(i, j) = sqrt(min_dist)
            eul_grid%kaic(i, j) = kk
            
            ! Check inside/outside using normal
            xt = lag_grid%x(kk)
            yt = lag_grid%y(kk)
            tmp = (x - xt)*lag_grid%normal(kk, 1) + (y - yt)*lag_grid%normal(kk, 2)
            
            if (tmp < zero) then
                al(1) = .true.
            else
                al(1) = .false.
            endif
            
            if (al(1)) then
                eul_grid%idf(i, j) = 1
            else
                eul_grid%idf(i, j) = -1
            endif
            
        enddo
    enddo
    
    ! Identify irregular points (interface)
    ! id = 0 if all neighbors have same idf
    ! id = idf if neighbors differ
    do j = 1, ny_local
        do i = 1, nx_local
            js = abs(eul_grid%idf(i, j) - eul_grid%idf(i+1, j)) + &
                 abs(eul_grid%idf(i, j) - eul_grid%idf(i-1, j)) + &
                 abs(eul_grid%idf(i, j) - eul_grid%idf(i, j+1)) + &
                 abs(eul_grid%idf(i, j) - eul_grid%idf(i, j-1))
                 
            if (js == 0) then
                eul_grid%id(i, j) = 0
            else
                eul_grid%id(i, j) = eul_grid%idf(i, j)
            endif
        enddo
    enddo
    
    ! Set kaic to -1 for regular points (id == 0)
    do j = 1, ny_local
        do i = 1, nx_local
            if (eul_grid%id(i, j) == 0) then
                eul_grid%kaic(i, j) = -1
            endif
        enddo
    enddo
    
    ! Boundary correction (first layer 0)
    eul_grid%id(1, :) = 0
    eul_grid%id(nx_local, :) = 0
    eul_grid%id(:, 1) = 0
    eul_grid%id(:, ny_local) = 0
    
    ! Update history arrays
    if (isel == -1) then
        eul_grid%chkero = eul_grid%idf
        eul_grid%chkerc = eul_grid%idf
        eul_grid%oid = eul_grid%id
        eul_grid%qid = eul_grid%id
        
        eul_grid%kaio = eul_grid%kaic
        eul_grid%dmapo = eul_grid%dmapc
    else
        eul_grid%chkero = eul_grid%chkerc
        eul_grid%chkerc = eul_grid%idf
        eul_grid%oid = eul_grid%qid
        eul_grid%qid = eul_grid%id
        
        eul_grid%kaio = eul_grid%kaic
        eul_grid%dmapo = eul_grid%dmapc
    endif
    
    ! Freshly cleared tag
    if (isel /= -1) then
        eul_grid%idn = -eul_grid%chkero + eul_grid%chkerc
    else
        eul_grid%idn = 0
    endif

  end subroutine tag_grid

  subroutine compute_grid_links(lag_grid, eul_grid, isel)
    type(LagrangianGrid), intent(inout) :: lag_grid
    type(EulerianGrid), intent(in) :: eul_grid
    integer, intent(in) :: isel
    
    integer :: k, i, j, im, jm, ik, jk
    real(dp) :: x, y, tx, ty, tdis, tmp, x_c, y_c, x_im, y_jm
    integer :: ico(3,2)
    
    ! Offsets for checking neighbors (0,1), (1,0), (1,1)
    ico(1,1)=0; ico(1,2)=1
    ico(2,1)=1; ico(2,2)=0
    ico(3,1)=1; ico(3,2)=1
    
    do k = 1, lag_grid%npts
        x = lag_grid%x(k)
        y = lag_grid%y(k)
        
        ! 1. Find cell index (i, j) closest to (x, y)
        ! Initial guess: cell containing the point
        i = int((x - eul_grid%x_min) / eul_grid%dx + xshift)
        j = int((y - eul_grid%y_min) / eul_grid%dy + yshift)
        
        ! Calculate cell center coordinates
        x_c = eul_grid%x_min + (real(i, dp) - xshift) * eul_grid%dx
        y_c = eul_grid%y_min + (real(j, dp) - yshift) * eul_grid%dy
        
        tx = x - x_c
        ty = y - y_c
        tdis = tx*tx + ty*ty
        
        jk = 0
        do ik = 1, 3
            im = i + ico(ik, 1)
            jm = j + ico(ik, 2)
            
            x_im = eul_grid%x_min + (real(im, dp) - xshift) * eul_grid%dx
            y_jm = eul_grid%y_min + (real(jm, dp) - yshift) * eul_grid%dy
            
            tmp = (x - x_im)**2 + (y - y_jm)**2
            if (tmp < tdis) then
                tdis = tmp
                jk = ik
            endif
        enddo
        
        if (jk > 0) then
            i = i + ico(jk, 1)
            j = j + ico(jk, 2)
            ! Update tx, ty relative to new closest point
            x_c = eul_grid%x_min + (real(i, dp) - xshift) * eul_grid%dx
            y_c = eul_grid%y_min + (real(j, dp) - yshift) * eul_grid%dy
            tx = x - x_c
            ty = y - y_c
        endif
        
        ! Store center of stencil
        lag_grid%plinkij(k, 1) = i
        lag_grid%plinkij(k, 2) = j
        
        ! 2. Find "corner" point (im, jm)
        ! Initial guess based on quadrant
        im = i + int(sign(1.0_dp, tx))
        jm = j + int(sign(1.0_dp, ty))
        
        ! Check if corner is on the same side of interface
        ! idf stores side (+1 or -1)
        ! We want corner to be on the OPPOSITE side if possible? 
        ! Original code logic:
        ! if (idf(i,j)*idf(im,jm) > 0) then ... try to find opposite side ... endif
        
        if (eul_grid%idf(i, j) * eul_grid%idf(im, jm) > 0) then
            if (abs(tx) > abs(ty)) then
                im = i + int(sign(1.0_dp, tx))
                jm = j - int(sign(1.0_dp, ty))
            else
                im = i - int(sign(1.0_dp, tx))
                jm = j + int(sign(1.0_dp, ty))
            endif
        endif
        
        ! Warning if still on same side (original code prints this)
        if (eul_grid%idf(i, j) * eul_grid%idf(im, jm) > 0) then
             print *, 'corner point is on same side!', isel, k
        endif
        
        lag_grid%plinkij(k, 3) = im
        lag_grid%plinkij(k, 4) = jm
        
    enddo
  end subroutine compute_grid_links

  !-----------------------------------------------------------------------------
  ! Ported Routines for Correction Function
  !-----------------------------------------------------------------------------

  function evalmpoly(s, n, mk, idir, icase, info) result(val)
    integer, intent(in) :: n, idir, icase
    real(dp), intent(in) :: s, mk(7, n)
    integer, intent(out) :: info
    real(dp) :: val
    
    integer :: k
    real(dp) :: ds, s_local, s0, s1, s2
    real(dp) :: c0, c1, c2
    
    info = 0
    ds = tupi / real(n, dp)
    
    ! Find segment k
    ! Assuming mk(1,k) stores s(k) and they are ordered
    ! Simple search
    k = int(s / ds) + 1
    if (k > n) k = n
    if (k < 1) k = 1
    
    ! Adjust k if s is out of [mk(1,k), mk(1,k+1)] due to periodicity or rounding
    ! For now rely on uniform grid mapping
    
    ! mk(1,k) is s_k
    ! mk(2,k), mk(3,k), mk(4,k) are coeffs for x: c0 + c1*s + c2*s^2 ?
    ! No, BdyQuadParametric solves for c0, c1, c2 such that x = c0 + c1*s + c2*s^2
    ! mk(2:4) -> x coeffs
    ! mk(5:7) -> y coeffs
    
    if (idir == 0) then ! x component
        c0 = mk(2, k)
        c1 = mk(3, k)
        c2 = mk(4, k)
    else ! y component
        c0 = mk(5, k)
        c1 = mk(6, k)
        c2 = mk(7, k)
    endif
    
    if (icase == 0) then ! Value
        val = c0 + c1*s + c2*s*s
    elseif (icase == 1) then ! 1st Derivative
        val = c1 + 2.0_dp*c2*s
    elseif (icase == 2) then ! 2nd Derivative
        val = 2.0_dp*c2
    else
        val = 0.0_dp
        info = 1
    endif
    
  end function evalmpoly

  function evalCx(cxcoef, i, x0, center) result(val)
     real(dp), dimension(npts,6), intent(in) :: cxcoef
     integer, intent(in) :: i
     real(dp), dimension(2), intent(in) :: x0, center
     real(dp) :: val
     
     real(dp) :: dx, dy, coe(6)
     
     coe = cxcoef(i, :)
     dx = (x0(1) - center(1))
     dy = (x0(2) - center(2))
     
     ! C(x) = r1 + r2*dx + r3*dy + r4*0.5*dx^2 + r5*0.5*dy^2 + r6*dx*dy
     val = coe(1) + coe(2)*dx + coe(3)*dy + 0.5_dp*dx*dx*coe(4) + &
           0.5_dp*dy*dy*coe(5) + dx*dy*coe(6)
  end function evalCx

  subroutine solve2DCauchy(coef, bdy1, phi_bdy1, bdy2, bdy2_nv, psi_bdy2, bdy_pde, rs_pde, xpos, cxn, dt, time, kappa, vx_pde, vy_pde, steady_state)
      real(dp), dimension(6), intent(out) :: coef
      real(dp), dimension(3,2), intent(in) :: bdy1
      real(dp), dimension(2,2), intent(in) :: bdy2, bdy2_nv
      real(dp), dimension(2), intent(in) :: bdy_pde, psi_bdy2, xpos
      real(dp), dimension(3), intent(in) :: phi_bdy1
      real(dp), intent(in) :: rs_pde, cxn, dt, time, kappa
      real(dp), intent(in) :: vx_pde, vy_pde
      logical, intent(in), optional :: steady_state
      
      real(dp) :: mA(6,6), AF(6,6), rA(6), mR(6), mC(6), xx(6), rcond, &
              ferr(1), berr(1), work(24), dx, dy, vx, vy, nx_val, ny_val, h2
      integer :: iwork(6), ipiv(6), info, i, m
      character(1) :: equed
      
      h2 = hg*hg
      
      ! Setup Matrix mA and RHS rA
      ! Rows 1-3: Value at bdy1 points
      do m = 1, 3
        i = m
        dx = (bdy1(i,1)-xpos(1))/hg
        dy = (bdy1(i,2)-xpos(2))/hg
        mA(i,1) = one
        mA(i,2) = dx
        mA(i,3) = dy
        mA(i,4) = half*dx*dx
        mA(i,5) = half*dy*dy
        mA(i,6) = dx*dy
        rA(i) = phi_bdy1(i) ! Correction matches jump [u] on interface
      enddo
      
      ! Rows 4-5: Normal derivative at bdy2 points
      do m = 1,2
        i = m+3
        dx = (bdy2(m,1) - xpos(1))/hg
        dy = (bdy2(m,2) - xpos(2))/hg
        nx_val = bdy2_nv(m,1)
        ny_val = bdy2_nv(m,2)
        mA(i,1) = zero
        mA(i,2) = nx_val
        mA(i,3) = ny_val
        mA(i,4) = dx*nx_val
        mA(i,5) = dy*ny_val
        mA(i,6) = dy*nx_val+dx*ny_val
        rA(i) = psi_bdy2(m)*hg
      enddo
      
      ! Row 6: PDE at bdy_pde -\Delta u + v.grad u + kappa u = f
      i = 6
      vx = vx_pde
      vy = vy_pde
      dx = (bdy_pde(1)-xpos(1))/hg
      dy = (bdy_pde(2)-xpos(2))/hg
      
! now solve for PDE \partial C/\partial t -Lap u + v.grad u + kappa u = f

      if (.not. present(steady_state) .or. .not. steady_state) then
          mA(i,1) = (kappa+1.0_dp/dt)*h2
          mA(i,2) = vx*hg + (kappa+1.0_dp/dt)*h2*dx
          mA(i,3) = vy*hg + (kappa+1.0_dp/dt)*h2*dy
          mA(i,4) = vx*hg*dx + (kappa+1.0_dp/dt)*0.5_dp*h2*dx*dx - one
          mA(i,5) = vy*hg*dy + (kappa+1.0_dp/dt)*0.5_dp*h2*dy*dy - one
          mA(i,6) = vx*hg*dy + vy*hg*dx + (kappa+1.0_dp/dt)*dx*dy*h2
      else
          mA(i,1) = h2 * kappa ! no h2/dt the time dependent term is on the RHS, this is stationary case
          mA(i,2) = vx*hg + h2*kappa*dx ! stationary
          mA(i,3) = vy*hg + h2*kappa*dy ! stationary
          mA(i,4) = -one + vx*hg*dx + h2*kappa*0.5_dp*dx*dx ! stationary
          mA(i,5) = -one + vy*hg*dy + h2*kappa*0.5_dp*dy*dy ! stationary
          mA(i,6) = vx*hg*dy + vy*hg*dx + h2*kappa*dx*dy
          ! RHS for PDE: F + Cxn/dt for dynamic case
          ! rs_pde passed in is fjmp(i) which is F_jump.
          ! cxn is passed.
      endif
      
      if (present(steady_state) .and. steady_state) then
          rA(i) = rs_pde*h2
      else
          ! Time-dependent case: add C^n/dt term to RHS
          ! cxn is the previous correction evaluated at current point
          rA(i) = rs_pde*h2 + cxn*h2/dt
      endif
      
      ! Solve
      call solve_linear_system(6, mA, rA, xx, rcond, info)
                  
      if (info /= 0) then
          stop
      endif
      
      if (rcond < 1.0e-12_dp) then
          print *, 'Warning: solve2DCauchy matrix ill-conditioned. rcond=', rcond
      endif
      
      coef = xx
      coef(2:3) = coef(2:3)/hg
      coef(4:6) = coef(4:6)/h2
      
  end subroutine solve2DCauchy

  subroutine getCorrection(lag_grid, phi, psi, fjmp, dt, time, Cxcoef, Cxcoefo, kappa, pde_velocity_zero, steady_state)
    type(LagrangianGrid), intent(in) :: lag_grid
    real(dp), intent(in) :: phi(lag_grid%npts), psi(lag_grid%npts), fjmp(lag_grid%npts)
    real(dp), intent(in) :: dt, time, kappa
    real(dp), intent(out) :: Cxcoef(lag_grid%npts,6) ! (npts, 6)
    real(dp), intent(in), optional :: Cxcoefo(lag_grid%npts,6) ! (npts, 6)
    logical, intent(in), optional :: pde_velocity_zero
    logical, intent(in), optional :: steady_state
    
    integer :: i, im, ip, info
    real(dp) :: sm, sp, so, sm1, sp1, ds, spar, tmp
    real(dp) :: mA(3,3), pA(3,3), AF(3,3), rA(3), xx(3), mR(3), mC(3), &
            rcond, ferr(1), berr(1), work(12)
    real(dp) :: bdy1_pt(3,2), bdy2_pt(2,2), bdy2_nv(2,2), bdy_pde(2)
    real(dp) :: phi_val(3), psi_val(2), cxn, xt(2), t1, t2
    real(dp) :: vx_pde, vy_pde
    integer :: ipiv(3), iwork(3)
    character(1) :: equed
    
    ds = tupi / real(lag_grid%npts, dp)
    spar = 0.10_dp
    
    do i = 1, lag_grid%npts
        so = scc(i)
        
        ! Determine neighbors and s-values
        if (i == 1) then
            im = lag_grid%npts
            ip = 2
            sm = scc(im)-tupi
            sp = scc(ip)
        elseif (i == lag_grid%npts) then
            im = lag_grid%npts - 1
            ip = 1
            sm = scc(im)
            sp = tupi
        else
            im = i - 1
            ip = i + 1
            sm = scc(im)
            sp = scc(ip)
        endif
        
        ! Collocation points for correction value (bdy1)
        sm1 = so - spar*ds
        sp1 = so + spar*ds
        
        bdy1_pt(1,1) = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 0, 0, info)
        bdy1_pt(1,2) = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 1, 0, info)
        
        bdy1_pt(2,1) = evalmpoly(so, lag_grid%npts, lag_grid%mk, 0, 0, info)
        bdy1_pt(2,2) = evalmpoly(so, lag_grid%npts, lag_grid%mk, 1, 0, info)
        
        bdy1_pt(3,1) = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 0, 0, info)
        bdy1_pt(3,2) = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 1, 0, info)
        
        ! Collocation points for normal derivative (bdy2)
        sm1 = so - spar*ds
        sp1 = so + spar*ds
        
        bdy2_pt(1,1) = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 0, 0, info)
        bdy2_pt(1,2) = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 1, 0, info)
        t1 = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 0, 1, info) ! x'
        t2 = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 1, 1, info) ! y'
        ! Convert to Normal (y', -x') normalized
        tmp = sqrt(t1**2._dp + t2**2._dp)
        if (tmp < 1.0e-14_dp) then
            print *, 'Warning: Zero tangent at correction point i=', i, ' sm1=', sm1
            tmp = 1.0_dp  ! Fallback to avoid crash
            stop 'Degenerate geometry in getCorrection'
        endif
        bdy2_nv(1,1) = t2 / tmp
        bdy2_nv(1,2) = -t1 / tmp
        
        bdy2_pt(2,1) = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 0, 0, info)
        bdy2_pt(2,2) = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 1, 0, info)
        t1 = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 0, 1, info) ! x'
        t2 = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 1, 1, info) ! y'
        ! Convert to Normal (y', -x') normalized
        tmp = sqrt(t1**2._dp + t2**2._dp)
        if (tmp < 1.0e-14_dp) then
            print *, 'Warning: Zero tangent at correction point i=', i, ' sp1=', sp1
            tmp = 1.0_dp  ! Fallback to avoid crash
            stop 'Degenerate geometry in getCorrection'
        endif
        bdy2_nv(2,1) = t2 / tmp
        bdy2_nv(2,2) =-t1 / tmp
        
        ! Interpolate psi
        mA(:,1) = one
        mA(1,2) = sm; mA(1,3) = sm*sm
        mA(2,2) = so; mA(2,3) = so*so
        mA(3,2) = sp; mA(3,3) = sp*sp
        
        rA(1) = psi(im); rA(2) = psi(i); rA(3) = psi(ip)
        pA = mA
        
        call solve_linear_system(3, pA, rA, xx, rcond, info)
            
        if (info /= 0) then
            print *, ' getCorrection failed (psi) at i=', i
            stop
        endif
        
        psi_val(1) = xx(1) + xx(2)*sm1 + xx(3)*sm1*sm1
        psi_val(2) = xx(1) + xx(2)*sp1 + xx(3)*sp1*sp1
        
        ! Interpolate phi
        rA(1) = phi(im); rA(2) = phi(i); rA(3) = phi(ip)
        pA = mA
        
        call solve_linear_system(3, pA, rA, xx, rcond, info)
            
        if (info /= 0) then
            print *, ' getCorrection failed (phi) at i=', i
            stop
        endif
        
        phi_val(1) = xx(1) + xx(2)*sm1 + xx(3)*sm1*sm1
        phi_val(2) = xx(1) + xx(2)*so  + xx(3)*so*so
        phi_val(3) = xx(1) + xx(2)*sp1 + xx(3)*sp1*sp1
        
        ! Setup bdy_pde and cxn
        bdy_pde(1) = bdy1_pt(2,1)
        bdy_pde(2) = bdy1_pt(2,2)
        
        cxn = 0.0_dp
        if (present(Cxcoefo)) then
             xt(1) = lag_grid%x_old(i) ! Using old x
             xt(2) = lag_grid%y_old(i)
             ! Evaluate previous correction at current location
             ! Note: evalCx expects coefficients, index, target point, and center
             ! Here center is xt (lag_grid%x(i), lag_grid%y(i))
             ! bdy_pde is the target point
             cxn = evalCx(Cxcoefo, i, bdy_pde, xt)
        endif
        
        if (present(pde_velocity_zero) .and. pde_velocity_zero) then
            vx_pde = 0.0_dp
            vy_pde = 0.0_dp
        else
            call velocityFCN(vx_pde, bdy_pde(1), bdy_pde(2), time, 0, vco, ylength, ymid)
            call velocityFCN(vy_pde, bdy_pde(1), bdy_pde(2), time, 1, vco, ylength, ymid)
        endif

        call solve2DCauchy(Cxcoef(i,:), bdy1_pt, phi_val, bdy2_pt, bdy2_nv, psi_val, bdy_pde, &
                fjmp(i), bdy_pde, cxn, dt, time, kappa, vx_pde, vy_pde, steady_state)
        
        ! DEBUG: Print info for point 400 (top of circle, y nonzero)
!        if (i == 400) then
!            print '(1x, A)', "  DEBUG getCorrection (i=1):"
!            print '(1x, A, 3F10.4)', "    phi_val(1:3)=", phi_val
!            print '(1x, A, 2F10.4)', "    psi_val(1:2)=", psi_val
!            print '(1x, A, F10.4)', "    fjmp=", fjmp(i)
!            print '(1x, A, 6F10.4)', "    Cxcoef=", Cxcoef(i,:)
!            print '(1x, A, 2F10.4)', "    center (x,y)=", bdy_pde(1), bdy_pde(2)
!        endif
                
    enddo
    return
  end subroutine getCorrection

  subroutine compute_correction_on_grid(lag_grid, eul_grid, Cxcoef)
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    real(dp), intent(in) :: Cxcoef(lag_grid%npts,6)
    
    integer :: i, j, k
    real(dp) :: x, y, xt(2), center(2)
    
    eul_grid%crc = 0.0_dp
    
    ! Loop over Eulerian grid
    do j = 1, eul_grid%ny_grid
        do i = 1, eul_grid%nx_grid
            ! Only compute correction for irregular cells: id = +1 (interior irregular) or id = -1 (exterior irregular)
            if (eul_grid%id(i,j) == 1 .or. eul_grid%id(i,j) == -1) then
                k = eul_grid%kaic(i, j)
                if (k > 0 .and. k <= lag_grid%npts) then
                    xt(1) = eul_grid%x_min + (real(i, dp) - xshift) * eul_grid%dx
                    xt(2) = eul_grid%y_min + (real(j, dp) - yshift) * eul_grid%dy
                    center(1) = lag_grid%x(k)
                    center(2) = lag_grid%y(k)
                    eul_grid%crc(i, j) = evalCx(Cxcoef, k, xt, center)
                else 
                    print *, 'Warning: Invalid kaic at i=', i, ' j=', j, ' kaic=', eul_grid%kaic(i, j)
                    stop
                endif
            endif
        enddo
    enddo
  end subroutine compute_correction_on_grid

  subroutine apply_fresh_cleared_correction(lag_grid, eul_grid, Cxcoefo, field, iside, steady_state, dt)
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(in) :: eul_grid
    real(dp), intent(in) :: Cxcoefo(lag_grid%npts, 6)
    real(dp), intent(inout) :: field(eul_grid%nx_grid, eul_grid%ny_grid)
    integer, intent(in) :: iside
    logical, intent(in) :: steady_state
    real(dp), intent(in) :: dt
    
    integer :: i, j, k
    real(dp) :: xt(2), center(2), corr
    
    ! Loop over Eulerian grid
    do j = 1, eul_grid%ny_grid
        do i = 1, eul_grid%nx_grid
            ! Check for freshly cleared points
            ! idn = 2 (solid -> fluid) or -2 (fluid -> solid)?
            ! Assuming idn != 0 means status change.
            ! We only care about solid -> fluid (freshly cleared).
            ! Let's assume abs(idn) == 2 implies change.
            ! We need to know which one is "new fluid".
            ! If chkerc (current) is fluid (say 1) and chkero (old) was solid (-1), then idn = -(-1) + 1 = 2.
            ! So idn = 2 is freshly cleared.
            
            !if (abs(eul_grid%idn(i,j)) == 2) then
            if ((eul_grid%idn(i,j)) == 2*iside) then
                k = eul_grid%kaic(i, j) ! Closest point
                if (k > 0 .and. k <= lag_grid%npts) then
                    xt(1) = eul_grid%x_min + (real(i, dp) - xshift) * eul_grid%dx
                    xt(2) = eul_grid%y_min + (real(j, dp) - yshift) * eul_grid%dy
                    center(1) = lag_grid%x_old(k) ! this is for the old correction function in Cxcoefo
                    center(2) = lag_grid%y_old(k) ! this assume old and new pts are not far away from each other
                    
                    ! Compute correction using OLD correction function quadratic polynomial coefficients
                    corr = evalCx(Cxcoefo, k, xt, center)
                    
                    ! Add correction to the field (e.g. LHS modification for time derivative)
                    ! Modification is iside * corr / dt
                    if (.not. steady_state) then 
                         field(i, j) = field(i, j) + real(iside, dp) * corr / dt
                    endif
                endif
            endif
        enddo
    enddo
  end subroutine apply_fresh_cleared_correction

  subroutine apply_full_correction(lag_grid, eul_grid, Cxcoef, Cxcoefo, iside, steady_state, dt)
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    real(dp), intent(in) :: Cxcoef(lag_grid%npts, 6)
    real(dp), intent(in), optional :: Cxcoefo(lag_grid%npts, 6)
    integer, intent(in), optional :: iside
    logical, intent(in), optional :: steady_state
    real(dp), intent(in), optional :: dt
    
    integer :: iside_val
    logical :: steady_val
    real(dp) :: dt_val

    if (present(iside)) then
       iside_val = iside
    else
       iside_val = -1 ! Default standard
    endif

    if (present(steady_state)) then
        steady_val = steady_state
    else
        steady_val = .true.
    endif
    
    if (present(dt)) then
        dt_val = dt
    else
        dt_val = 1.0_dp
    endif
    
    ! 1. Compute correction at irregular points (current geometry)
    !    This populates eul_grid%crc
    call compute_correction_on_grid(lag_grid, eul_grid, Cxcoef)
    
    ! NOTE: Freshly cleared correction is NOT applied here.
    ! It should be applied to f_grid (RHS) in compute_H, not to crc.
    
  end subroutine apply_full_correction

  subroutine valatIBpt(avec, ib, cxcoef, lag_grid, eul_grid, cfield, iside)
    real(dp), dimension(6), intent(out) :: avec
    integer, intent(in) :: ib, iside
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(in) :: eul_grid
    real(dp), dimension(lag_grid%npts, 6), intent(in) :: cxcoef
    real(dp), dimension(-1:eul_grid%nx_grid+1, -1:eul_grid%ny_grid+1), intent(in) :: cfield
    
    real(dp) :: x0, y0, xt, yt
    integer :: i, j, m, cor(6,2)
    real(dp) :: mA(6,6), AF(6,6), rA(6), mR(6), mC(6), xx(6), rcond, &
            ferr(1), berr(1), work(24), dx, dy
    integer :: iwork(6), ipiv(6), info
    character(1) :: equed
    
    real(dp) :: hl, hg2
    real(dp) :: x_center, y_center, tx, ty
    integer :: i_center, j_center, i_corner, j_corner
    
    ! Candidate points array (up to 9 candidates: 5-point stencil + 4 corners)
    integer :: cand_i(9), cand_j(9)
    integer :: n_cand, n_selected
    logical :: is_duplicate
    integer :: p
    
    x0 = lag_grid%x(ib)
    y0 = lag_grid%y(ib)
    
    hl = eul_grid%dx
    hg2 = hl*hl
    
    ! =========================================================================
    ! STEP 1: Find cell center closest to IB point 
    ! =========================================================================
    i_center = nint((x0 - eul_grid%x_min) / hl + 0.5_dp)
    j_center = nint((y0 - eul_grid%y_min) / hl + 0.5_dp)
    
    ! Clamp to valid range (ensure at least 1 cell from boundary for stencil)
    i_center = max(2, min(i_center, eul_grid%nx_grid - 1))
    j_center = max(2, min(j_center, eul_grid%ny_grid - 1))
    
    ! Cell center coordinates
    x_center = eul_grid%x_min + (real(i_center, dp) - 0.5_dp) * hl
    y_center = eul_grid%y_min + (real(j_center, dp) - 0.5_dp) * hl
    
    ! Offset from cell center
    tx = x0 - x_center
    ty = y0 - y_center
    
    ! =========================================================================
    ! STEP 2: Ensure center is on the same side as iside
    ! If not, pick the closest neighbor that IS on the same side
    ! =========================================================================
    if (eul_grid%idf(i_center, j_center) /= iside) then
        ! Try the 4 neighbors to find one on the same side
        block
            integer :: di(4), dj(4), best_k
            real(dp) :: best_dist, dist
            
            ! Prioritize shift in the direction of the IB point offset
            if (abs(tx) > abs(ty)) then
                di = [int(sign(1.0_dp, tx)), 0, -int(sign(1.0_dp, tx)), 0]
                dj = [0, int(sign(1.0_dp, ty)), 0, -int(sign(1.0_dp, ty))]
            else
                di = [0, int(sign(1.0_dp, tx)), 0, -int(sign(1.0_dp, tx))]
                dj = [int(sign(1.0_dp, ty)), 0, -int(sign(1.0_dp, ty)), 0]
            endif
            
            best_k = 0
            best_dist = 1.0e30_dp
            do p = 1, 4
                i = i_center + di(p)
                j = j_center + dj(p)
                if (i >= 2 .and. i <= eul_grid%nx_grid-1 .and. &
                    j >= 2 .and. j <= eul_grid%ny_grid-1) then
                    if (eul_grid%idf(i,j) == iside) then
                        xt = eul_grid%x_min + (real(i, dp) - 0.5_dp) * hl
                        yt = eul_grid%y_min + (real(j, dp) - 0.5_dp) * hl
                        dist = (x0 - xt)**2 + (y0 - yt)**2
                        if (dist < best_dist) then
                            best_dist = dist
                            best_k = p
                        endif
                    endif
                endif
            enddo
            
            if (best_k > 0) then
                i_center = i_center + di(best_k)
                j_center = j_center + dj(best_k)
                x_center = eul_grid%x_min + (real(i_center, dp) - 0.5_dp) * hl
                y_center = eul_grid%y_min + (real(j_center, dp) - 0.5_dp) * hl
                tx = x0 - x_center
                ty = y0 - y_center
            endif
        end block
    endif
    
    ! =========================================================================
    ! STEP 3: Determine the diagonal corner (for 6th point)
    ! =========================================================================
    if (tx >= 0.0_dp) then
        i_corner = i_center + 1
    else
        i_corner = i_center - 1
    endif
    if (ty >= 0.0_dp) then
        j_corner = j_center + 1
    else
        j_corner = j_center - 1
    endif
    
    ! =========================================================================
    ! STEP 4: Build standard 5-point stencil
    ! =========================================================================
    ! Point 5: Center (now guaranteed to be on same side as iside if possible)
    cor(5,1) = i_center
    cor(5,2) = j_center
    
    ! Point 1: +y arm
    cor(1,1) = i_center
    cor(1,2) = j_center + 1
    
    ! Point 2: +x arm
    cor(2,1) = i_center + 1
    cor(2,2) = j_center
    
    ! Point 3: -y arm
    cor(3,1) = i_center
    cor(3,2) = j_center - 1
    
    ! Point 4: -x arm
    cor(4,1) = i_center - 1
    cor(4,2) = j_center
    
    ! Point 6: Diagonal corner (closest corner based on IB point quadrant)
    cor(6,1) = i_corner
    cor(6,2) = j_corner
    
    ! =========================================================================
    ! STEP 4: Validate each stencil point and replace invalid ones
    ! Acceptance criterion: (idf == iside, same side) OR (abs(id) == 1, irregular)
    ! =========================================================================
    block
        ! The 4 corners of the 3x3 grid (excluding center and arms)
        integer :: corners_i(4), corners_j(4)
        logical :: point_valid
        logical :: found_replacement
        integer :: search_dir
        
        ! Define the 4 corners of the 3x3 grid
        corners_i(1) = i_center - 1; corners_j(1) = j_center - 1
        corners_i(2) = i_center + 1; corners_j(2) = j_center - 1
        corners_i(3) = i_center - 1; corners_j(3) = j_center + 1
        corners_i(4) = i_center + 1; corners_j(4) = j_center + 1
        
        ! Validate and fix each of the 6 points in order
        do m = 1, 6
            i = cor(m,1); j = cor(m,2)
            
            ! Clamp to valid range first
            if (i < 1) i = 1
            if (i > eul_grid%nx_grid) i = eul_grid%nx_grid
            if (j < 1) j = 1
            if (j > eul_grid%ny_grid) j = eul_grid%ny_grid
            cor(m,1) = i; cor(m,2) = j
            
            ! Check point validity: (idf == iside) OR (abs(id) == 1)
            point_valid = (eul_grid%idf(i,j) == iside) .or. (abs(eul_grid%id(i,j)) == 1)
            
            ! Also check for duplicate with already-set points (1 to m-1)
            if (point_valid .and. m > 1) then
                do p = 1, m-1
                    if (cor(p,1) == i .and. cor(p,2) == j) then
                        point_valid = .false.
                        exit
                    endif
                enddo
            endif
            
            if (.not. point_valid) then
                ! Need to replace this point - try corners first
                found_replacement = .false.
                do p = 1, 4
                    i = corners_i(p); j = corners_j(p)
                    
                    ! Check bounds
                    if (i < 1 .or. i > eul_grid%nx_grid .or. &
                        j < 1 .or. j > eul_grid%ny_grid) cycle
                    
                    ! Check validity: (idf == iside) OR (abs(id) == 1)
                    if (.not. ((eul_grid%idf(i,j) == iside) .or. (abs(eul_grid%id(i,j)) == 1))) cycle
                    
                    ! Check not already used (only check 1 to m-1)
                    is_duplicate = .false.
                    do n_cand = 1, m-1
                        if (cor(n_cand,1) == i .and. cor(n_cand,2) == j) then
                            is_duplicate = .true.
                            exit
                        endif
                    enddo
                    
                    if (.not. is_duplicate) then
                        cor(m,1) = i
                        cor(m,2) = j
                        found_replacement = .true.
                        exit
                    endif
                enddo
                
                ! If no corner worked, try shifting from current point
                if (.not. found_replacement) then
                    do search_dir = 1, 8
                        select case (search_dir)
                        case (1); i = cor(m,1); j = cor(m,2) + 1
                        case (2); i = cor(m,1) + 1; j = cor(m,2)
                        case (3); i = cor(m,1); j = cor(m,2) - 1
                        case (4); i = cor(m,1) - 1; j = cor(m,2)
                        case (5); i = cor(m,1) + 1; j = cor(m,2) + 1
                        case (6); i = cor(m,1) + 1; j = cor(m,2) - 1
                        case (7); i = cor(m,1) - 1; j = cor(m,2) + 1
                        case (8); i = cor(m,1) - 1; j = cor(m,2) - 1
                        end select
                        
                        if (i < 1 .or. i > eul_grid%nx_grid .or. &
                            j < 1 .or. j > eul_grid%ny_grid) cycle
                        
                        if (.not. ((eul_grid%idf(i,j) == iside) .or. (abs(eul_grid%id(i,j)) == 1))) cycle
                        
                        is_duplicate = .false.
                        do n_cand = 1, m-1
                            if (cor(n_cand,1) == i .and. cor(n_cand,2) == j) then
                                is_duplicate = .true.
                                exit
                            endif
                        enddo
                        
                        if (.not. is_duplicate) then
                            cor(m,1) = i
                            cor(m,2) = j
                            found_replacement = .true.
                            exit
                        endif
                    enddo
                endif
            endif
        enddo
    end block
    
    ! =========================================================================
    ! STEP 5: Final check for duplicates and resolve
    ! =========================================================================
    block
        logical :: has_dup
        integer :: iter, p1, p2, shift_dir
        
        do iter = 1, 10
            has_dup = .false.
            outer: do p1 = 1, 5
                do p2 = p1 + 1, 6
                    if (cor(p1,1) == cor(p2,1) .and. cor(p1,2) == cor(p2,2)) then
                        has_dup = .true.
                        
                        ! Shift p2 to a nearby unique point
                        ! Try: up, right, down, left
                        do shift_dir = 1, 4
                            select case (shift_dir)
                            case (1)
                                i = cor(p2,1); j = cor(p2,2) + 1
                            case (2)
                                i = cor(p2,1) + 1; j = cor(p2,2)
                            case (3)
                                i = cor(p2,1); j = cor(p2,2) - 1
                            case (4)
                                i = cor(p2,1) - 1; j = cor(p2,2)
                            end select
                            
                            ! Check bounds and validity
                            if (i >= 1 .and. i <= eul_grid%nx_grid .and. &
                                j >= 1 .and. j <= eul_grid%ny_grid) then
                                ! Check validity criterion
                                if ((eul_grid%idf(i,j) == iside) .or. (abs(eul_grid%id(i,j)) == 1)) then
                                    ! Check not duplicate
                                    is_duplicate = .false.
                                    do p = 1, 6
                                        if (p /= p2 .and. cor(p,1) == i .and. cor(p,2) == j) then
                                            is_duplicate = .true.
                                            exit
                                        endif
                                    enddo
                                    
                                    if (.not. is_duplicate) then
                                        cor(p2,1) = i
                                        cor(p2,2) = j
                                        exit
                                    endif
                                endif
                            endif
                        enddo
                        
                        exit outer
                    endif
                enddo
            enddo outer
            
            if (.not. has_dup) exit
        enddo
    end block
    
    ! =========================================================================
    ! STEP 6: Build interpolation matrix and RHS
    ! =========================================================================
    do m = 1, 6
        i = cor(m,1); j = cor(m,2)
        
        ! Calculate cell center
        xt = eul_grid%x_min + (real(i, dp) - 0.5_dp) * hl
        yt = eul_grid%y_min + (real(j, dp) - 0.5_dp) * hl
        
        dx = xt - x0
        dy = yt - y0
        
        mA(m,1) = one
        mA(m,2) = dx
        mA(m,3) = dy
        mA(m,4) = half*dx*dx
        mA(m,5) = half*dy*dy
        mA(m,6) = dx*dy
        
        ! Set RHS based on point type:
        ! - Same side (idf == iside): use field value directly
        ! - Irregular on same side (id == iside): use field value directly
        ! - Irregular on opposite side (id == -iside): apply correction
        if (eul_grid%idf(i,j) == iside) then
            ! Same side (regular or irregular) - use field value directly
            rA(m) = cfield(i,j)
        elseif (abs(eul_grid%id(i,j)) == 1 .and. eul_grid%id(i,j) == -iside) then
            ! Opposite side irregular - apply correction
            rA(m) = cfield(i,j) + real(iside, dp) * evalCx(cxcoef, ib, [xt, yt], [x0, y0])
        else
            ! Fallback: point is on wrong side but near domain boundary
            ! Use field value with correction anyway (may introduce small error)
            rA(m) = cfield(i,j) + real(iside, dp) * evalCx(cxcoef, ib, [xt, yt], [x0, y0])
            ! Only warn once per IB point
            if (m == 1) then
                print *, '  WARNING valatIBpt ib=', ib, ' iside=', iside, &
                        ' using fallback at (', i, ',', j, ') idf=', eul_grid%idf(i,j)
            endif
!            stop
        endif
    enddo
    
    ! DEBUG: Print stencil info for first few IB points
!    if (ib <= 2) then
!        print *, 'DEBUG valatIBpt ib=', ib, ' iside=', iside, ' x0=', x0, ' y0=', y0
!        do m = 1, 6
!            i = cor(m,1); j = cor(m,2)
!            xt = eul_grid%x_min + (real(i, dp) - 0.5_dp) * hl
!            yt = eul_grid%y_min + (real(j, dp) - 0.5_dp) * hl
!            print *, '  Point ', m, ': (', i, ',', j, ') at (', xt, ',', yt, ')'
!            print *, '    idf=', eul_grid%idf(i,j), ' id=', eul_grid%id(i,j), ' field=', cfield(i,j), ' rA=', rA(m)
!        enddo
!    endif
    
    ! Solve system
    call solve_linear_system(6, mA, rA, xx, rcond, info)
            
    if (info /= 0) then
        ! Matrix is singular or ill-conditioned (duplicate points near boundary)
        ! Fallback: return simple interpolation at IB point
        print *, 'WARNING: valatIBpt solve_linear_system failed (info=', info, ') ib=', ib, &
                ' - using field value at closest point'
        
        ! Use field value at center point (cor(5,:)) as fallback
        i = cor(5,1); j = cor(5,2)
        xt = eul_grid%x_min + (real(i, dp) - 0.5_dp) * hl
        yt = eul_grid%y_min + (real(j, dp) - 0.5_dp) * hl
        
        ! Set output: value at center, zero gradient
        avec(1) = cfield(i,j)
        avec(2) = 0.0_dp  ! du/dx
        avec(3) = 0.0_dp  ! du/dy
        avec(4) = 0.0_dp  ! d2u/dx2
        avec(5) = 0.0_dp  ! d2u/dy2
        avec(6) = 0.0_dp  ! d2u/dxdy
        return
        stop
    endif
    
    avec = xx
    
  end subroutine valatIBpt

end module geometry_mod
