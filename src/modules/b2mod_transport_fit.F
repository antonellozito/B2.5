      module b2mod_transport_fit
!**************************************************************************
!*     Anomalous transport coefficients changed during the run until the  *
!*     radial gradients at a midplane match the experimental ones         *
!*     Inputfile: b2.experiment.inputfile                                 *
!**************************************************************************
      use b2mod_types
      use b2mod_constants
     & , only : ev
      use b2mod_b2cmpa
     & , only : is_neutral, zn, am, zamin
      use b2mod_user_namelist
     & , only : nromp, nomp, omp, icsepomp, omp_pos, ft_omp,
     &          nimp, imp, icsepimp, imp_pos, ft_imp
      use b2mod_input_profile
     & , only : nkind_data, nkind_coeff, nd_ip => ndata,
     &          td_ip => tdata, as_ip => addspec, region_flags,
     &          no_pflux, no_div, transport_ip_time_switch
      use b2mod_switches
      use b2us_geo
      use b2us_map
      use b2us_plasma
      use b2mod_subsys
      use b2mod_dimensions
      implicit none
      private
      public :: init_transport_fit, set_transport_fit,
     &  update_transport_fit, write_transport_fit,
     &  convert_experiment_input, dealloc_transport_fit

      integer, parameter :: nquant=4, nexp=1000, nsave=20, nss=DEF_NSD
      real (kind=R8), parameter :: big=1.0e30_R8

*   ..one fitted profile
      type fit_data
        integer :: iq, is, kind, mid ! quantity, species, type of coefficient, midplane
        integer :: is1, is2          ! species whose coefficient is changed
        integer :: np                ! number of cells in the midplane list
        integer :: nstep             ! time steps since the last change
        logical :: started, stopped
        real (kind=R8) :: cmin, cmax ! limits of the coefficient
        real (kind=R8) :: signv      ! 1 if a positive pinch is directed outwards, else -1
        real (kind=R8) :: time       ! time since the last change
        real (kind=R8) :: drift      ! time with the whole profile pushed the same way
        real (kind=R8) :: best       ! lowest mean mismatch
        integer, allocatable :: cv(:)  ! (np) cells of the midplane list
        integer, allocatable :: jcv(:) ! (nCv) point of the list used for each cell, 0 if not applied
        integer, allocatable :: state(:) ! (np) state of the face between points j and j+1
        logical, allocatable :: lface(:) ! (np) face inside the fitted range
        real (kind=R8), allocatable, dimension(:) ::
     &   r, coef, dd,                ! (np) position, coefficient, D of the pinch formula
     &   tg, g, x, dens, share,      ! (np) at the faces: target and calculated gradient, drive, density, part of the sequence
     &   glast                       ! (np) calculated gradient of the last change
      end type fit_data
      type (fit_data), allocatable, save :: fit(:)
      integer, save :: nfit = 0

*   ..namelists
      integer, save :: ndata(1,nquant,0:nss), coeff(nquant,0:nss),
     & midplane(nquant,0:nss), fit_steps
      real (kind=R8), save :: tdata(2,nexp,nquant,0:nss)
      logical, save, dimension(nquant,0:nss) ::
     & apply_div, apply_pfr, fit_level
      real (kind=R8), save, dimension(nquant,0:nss) ::
     & fit_time, fit_start, fit_rmin, fit_rmax, coeff_min, coeff_max,
     & fit_tol
      real (kind=R8), save :: fit_amax, fit_facmax, fit_dvmax,
     & fit_gradmin, fit_specmin, fit_driftfrac, fit_drifttime
      namelist /experiment/ ndata, tdata, coeff, midplane,
     & apply_div, apply_pfr, fit_time, fit_start, fit_rmin, fit_rmax,
     & coeff_min, coeff_max, fit_tol, fit_level, fit_steps, fit_amax,
     & fit_facmax, fit_dvmax, fit_gradmin, fit_specmin, fit_driftfrac,
     & fit_drifttime

      integer, save :: saved_fit(5,nsave)
      real (kind=R8), save :: saved_data(5,nromp,nsave)
      namelist /transport_fit/ saved_fit, saved_data

      contains

      subroutine read_experiment_input
      implicit none
      character*256 filename
      logical file_ok

      ndata = 0
      tdata = 0.0_R8
      coeff = 1
      midplane = 1
      apply_div = .false.
      apply_pfr = .false.
      fit_time = 5.0e-3_R8
      fit_start = 0.0_R8
      fit_rmin = -big
      fit_rmax = big
      coeff_min = -big
      coeff_max = big
      fit_tol = 0.02_R8
      fit_level = .true.
      fit_steps = 1
      fit_amax = 0.2_R8
      fit_facmax = 2.0_R8
      fit_dvmax = 20.0_R8
      fit_gradmin = 0.005_R8
      fit_specmin = 0.5_R8
      fit_driftfrac = 0.8_R8
      fit_drifttime = 10.0_R8
      filename = 'b2.experiment.inputfile'
      call find_file(filename,file_ok)
      call xertst(file_ok, 'No '//trim(filename))
      open(99,file=filename)
      write(*,*) 'Reading namelist experiment from ',trim(filename)
#ifdef USE_MPI
      read(99,experiment,err=999)
#else
      read(99,experiment)
#endif
      write(*,*) 'Read namelist experiment from ',trim(filename)
      close(99)
      return
#ifdef USE_MPI
  999 call xerrab ('Error while reading EXPERIMENT namelist!')
#endif
      end subroutine read_experiment_input

*-----------------------------------------------------------------------

      subroutine init_transport_fit(nCv, ns, switch, mpg)
*     Reads and tests the input, prepares the fitted profiles
      implicit none
      integer, intent (in) :: nCv, ns
      type (switches), intent (in) :: switch
      type (mapping), intent (in) :: mpg
      integer i, k, iq, is

      if (nfit.gt.0) return
      call subini ('init_transport_fit')
      call read_experiment_input
      call xertst(fit_steps.ge.1, 'faulty input FIT_STEPS')
      call xertst(fit_amax.gt.0.0_R8.and.fit_amax.le.1.0_R8,
     & 'faulty input FIT_AMAX')
      call xertst(fit_facmax.gt.1.0_R8, 'faulty input FIT_FACMAX')
      call xertst(fit_dvmax.gt.0.0_R8, 'faulty input FIT_DVMAX')
      call xertst(fit_gradmin.ge.0.0_R8.and.fit_gradmin.lt.1.0_R8,
     & 'faulty input FIT_GRADMIN')
      call xertst(fit_specmin.ge.0.0_R8.and.fit_specmin.lt.1.0_R8,
     & 'faulty input FIT_SPECMIN')
      call xertst(fit_driftfrac.ge.0.5_R8.and.
     & fit_driftfrac.le.1.0_R8, 'faulty input FIT_DRIFTFRAC')
      call xertst(fit_drifttime.ge.0.0_R8,
     & 'faulty input FIT_DRIFTTIME')
      k = count(ndata(1,:,0:ns-1).gt.0)
      call xertst(k.gt.0.and.k.eq.count(ndata.ne.0).and.k.le.nsave,
     & 'faulty input NDATA in b2.experiment.inputfile')
      write(*,'(1x,a,i6,1p,7(1x,e9.2))')
     & 'transport_fit: steps, amax, facmax, dvmax, gradmin, specmin, '//
     & 'driftfrac, drifttime = ', fit_steps, fit_amax, fit_facmax,
     & fit_dvmax, fit_gradmin, fit_specmin, fit_driftfrac,
     & fit_drifttime
      allocate(fit(k))
      do iq = 1, nquant
        do is = 0, ns-1
          if (ndata(1,iq,is).eq.0) cycle
          nfit = nfit + 1
          call init_profile(fit(nfit), iq, is, nCv, ns, switch, mpg)
          do i = 1, nfit-1
            call xertst(fit(i)%is1.ne.fit(nfit)%is1.or.
     &       max(iq,fit(i)%iq).gt.2.and.fit(i)%iq.ne.iq,
     &       'Two experimental profiles for the same coefficient')
          enddo
        enddo
      enddo
      call read_saved_fit
      call subend ()
      return
      end subroutine init_transport_fit

*-----------------------------------------------------------------------

      subroutine init_profile(f, iq, is, nCv, ns, switch, mpg)
      implicit none
      type (fit_data), intent (inout) :: f
      integer, intent (in) :: iq, is, nCv, ns
      type (switches), intent (in) :: switch
      type (mapping), intent (in) :: mpg
      integer n, np, j, ic, iFt, iCv, iCn, iFc, iir, icsep
      real (kind=R8) :: rmin, rmax
      real (kind=R8), allocatable :: t(:)

      n = ndata(1,iq,is)
      write(*,'(1x,a,i2,a,i4,a,i5,a)') 'transport_fit: quantity ', iq,
     & ', species ', is, ', ', n, ' experimental points'
      call xertst(n.ge.2.and.n.le.nexp,
     & 'faulty input NDATA in b2.experiment.inputfile')
      call xertst(all(abs(tdata(:,1:n,iq,is)).lt.big),
     & 'faulty input TDATA in b2.experiment.inputfile')
      call xertst(all(tdata(1,2:n,iq,is).gt.tdata(1,1:n-1,iq,is)),
     & 'Positions TDATA(1,:) of b2.experiment.inputfile not increasing')
      call xertst(fit_time(iq,is).gt.0.0_R8, 'faulty input FIT_TIME')
      call xertst(fit_tol(iq,is).ge.0.0_R8, 'faulty input FIT_TOL')
      f%iq = iq
      f%is = is
      f%mid = midplane(iq,is)
      call xertst(f%mid.eq.1.or.f%mid.eq.2, 'faulty input MIDPLANE')

*   ..species and type of the coefficient
      if (iq.le.2) then
        f%kind = coeff(iq,is)
        call xertst(f%kind.eq.1.or.f%kind.eq.2.or.f%kind.eq.6,
     &   'faulty input COEFF in b2.experiment.inputfile')
        call xertst(.not.is_neutral(is),
     &   'Neutral species given in b2.experiment.inputfile')
        f%is1 = is
        do while (f%is1.gt.0)
          if (.not.same_sequence(f%is1-1,f%is1)) exit
          f%is1 = f%is1-1
        enddo
        f%is2 = is
        do while (f%is2.lt.ns-1)
          if (.not.same_sequence(f%is2,f%is2+1)) exit
          f%is2 = f%is2+1
        enddo
        call xertst(f%kind.ne.6.or.
     &   any(mpg%cvOnClosedSurface(1:mpg%nCi)),
     &   'Pinch velocity can only be fitted with closed flux surfaces')
      else
        f%kind = iq
        f%is1 = 0
        f%is2 = merge(ns-1,0,iq.eq.3)
      endif
      if (switch%b2tqna_transport_inputfile.eq.1)
     & call xertst(maxval(td_ip(3,:,:,:)).le.0.0_R8.and.
     &  transport_ip_time_switch.le.0.0_R8,
     &  'b2.experiment.inputfile cannot be used with ELMs or changes '//
     &  'in time in b2.transport.inputfile')
      f%cmin = merge(-50.0_R8,0.01_R8,f%kind.eq.6)
      f%cmax = merge(50.0_R8,10.0_R8,f%kind.eq.6)
      if (coeff_min(iq,is).gt.-big) f%cmin = coeff_min(iq,is)
      if (coeff_max(iq,is).lt.big) f%cmax = coeff_max(iq,is)
      call xertst(f%cmin.lt.f%cmax.and.
     & (f%cmin.gt.0.0_R8.or.f%kind.eq.6),
     & 'faulty inputs COEFF_MIN, COEFF_MAX')

*   ..midplane list
      np = merge(nomp,nimp,f%mid.eq.1)
      icsep = merge(icsepomp,icsepimp,f%mid.eq.1)
      call xertst(np.gt.2.and.icsep.gt.1.and.icsep.le.np,
     & 'No cells or no separatrix in the midplane list, check '//
     & 'rzomp, rzimp in b2.user.parameters')
      f%np = np
      allocate(f%cv(np), f%jcv(nCv), f%state(np), f%lface(np),
     & f%r(np), f%coef(np), f%dd(np), f%tg(np), f%g(np), f%x(np),
     & f%dens(np), f%share(np), f%glast(np), t(np))
      if (f%mid.eq.1) then
        f%cv = omp(1:np)
        f%r = omp_pos(1:np)
      else
        f%cv = imp(1:np)
        f%r = imp_pos(1:np)
      endif
      f%r = f%r - (f%r(icsep)+f%r(icsep-1))/2.0_R8

*   ..cells where the coefficient is applied, as in transport_input
      call xertst(.not.apply_div(iq,is).or.mpg%isClassicalGrid.eq.1,
     & 'APPLY_DIV should be false for non-classical vessel mode grids')
      f%jcv = 0
      do iFt = 1, mpg%nFt
        j = merge(ft_omp(iFt),ft_imp(iFt),f%mid.eq.1)
        if (j.eq.0) j = np
        do ic = mpg%ftCvP(iFt,1), mpg%ftCvP(iFt,1)+mpg%ftCvP(iFt,2)-1
          iCv = mpg%ftCv(ic)
          if (applied(iCv)) f%jcv(iCv) = j
        enddo
      enddo
      do iCv = mpg%nCi+1, mpg%nCv
        iFc = mpg%cvFc(mpg%cvFcP(iCv,1))
        iCn = min(mpg%fcCv(iFc,1),mpg%fcCv(iFc,2))
        iir = mpg%cvReg(iCn)
        if (iir.eq.1.or.iir.eq.5) then
          j = 1
        elseif (iir.eq.2.or.iir.eq.6) then
          j = np
        else
          cycle
        endif
        if (applied(iCn)) f%jcv(iCv) = j
      enddo

*   ..target gradients
      call profile_at(n, tdata(1,1:n,iq,is), tdata(2,1:n,iq,is), np,
     & f%r, t)
      rmin = max(fit_rmin(iq,is),tdata(1,1,iq,is))
      rmax = min(fit_rmax(iq,is),tdata(1,n,iq,is))
      f%tg = 0.0_R8
      f%lface = .false.
      do j = 1, np-1
        if (f%r(j+1)-f%r(j).le.1.0e-9_R8) cycle
        f%tg(j) = (t(j+1)-t(j))/(f%r(j+1)-f%r(j))
        f%lface(j) = f%r(j).ge.rmin.and.f%r(j+1).le.rmax.and.
     &   max(f%cv(j),f%cv(j+1)).le.mpg%nCi.and.
     &   min(f%jcv(f%cv(j)),f%jcv(f%cv(j+1))).gt.0
      enddo
      deallocate(t)
      call xertst(any(f%lface),
     & 'No midplane cells in the range of the experimental profile')
      f%state = merge(0,1,f%lface)
      f%coef = 0.0_R8
      f%dd = 0.0_R8
      f%glast = 0.0_R8
      f%best = big
      f%drift = 0.0_R8
      f%started = .false.
      f%stopped = .false.
      call reset_sums(f)
      write(*,'(1x,a,i2,2(a,i4),a,1p,2(1x,e9.2),a,i4,a)')
     & 'transport_fit: coefficient ', f%kind, ' of species ', f%is1,
     & ' to ', f%is2, ', limits', f%cmin, f%cmax, ', ',
     & count(f%lface), ' faces of the midplane fitted'
      return

      contains

      logical function same_sequence(ia, ib)
*     true if ib is the next ion stage after the ion ia
      implicit none
      integer, intent (in) :: ia, ib
      same_sequence = .not.is_neutral(ia).and..not.is_neutral(ib).and.
     & nint(zn(ia)).eq.nint(zn(ib)).and.
     & nint(am(ia)).eq.nint(am(ib)).and.zamin(ia).lt.zamin(ib)
      return
      end function same_sequence

      logical function applied(iC)
      implicit none
      integer, intent (in) :: iC
      logical lpfr, ldiv
      lpfr = mpg%ftReg(mpg%cvFt(iC)).eq.3
      ldiv = mod(mpg%cvReg(iC)-1,4)+1.ge.3
      applied = .not.ldiv.or.apply_div(iq,is)
      if (lpfr) applied = apply_pfr(iq,is)
      return
      end function applied

      end subroutine init_profile

*-----------------------------------------------------------------------

      subroutine profile_at(n, x, f, m, px, pf)
*     Values at px of the profile f(x), constant outside its range
      implicit none
      integer, intent (in) :: n, m
      real (kind=R8), intent (in) :: x(n), f(n), px(m)
      real (kind=R8), intent (out) :: pf(m)
      real (kind=R8) :: d(n), p(m)
      integer ifail
      external E01BEF, E01BFF

      ifail = 0
      p = min(max(px,x(1)),x(n))
      call E01BEF(n,x,f,d,ifail)
      call E01BFF(n,x,f,d,m,p,pf,ifail)
      return
      end subroutine profile_at

*-----------------------------------------------------------------------

      subroutine reset_sums(f)
      implicit none
      type (fit_data), intent (inout) :: f

      f%nstep = 0
      f%time = 0.0_R8
      f%g = 0.0_R8
      f%x = 0.0_R8
      f%dens = 0.0_R8
      f%share = 0.0_R8
      return
      end subroutine reset_sums

*-----------------------------------------------------------------------

      subroutine set_transport_fit(nCv, ns, switch, geo, mpg, pl, dv,
     &  rt, hcib, dna0, dpa0, vla0, hce0)
*     Overwrites the fitted coefficients (called by b2tqna)
      implicit none
      integer, intent (in) :: nCv, ns
      type (switches), intent (in) :: switch
      type (geometry), intent (in) :: geo
      type (mapping), intent (in) :: mpg
      type (B2Plasma), intent (in) :: pl
      type (B2Derivatives), intent (in) :: dv
      type (B2Rates), intent (in) :: rt
      real (kind=R8), intent (inout) ::
     &  hcib(nCv,0:ns-1), dna0(nCv,0:ns-1), dpa0(nCv,0:ns-1),
     &  vla0(nCv,0:1,0:ns-1), hce0(nCv)
      integer i, j, is, iCv
      real (kind=R8) :: c, cmin, cmax, n, w, p
      logical ldiff

      call init_transport_fit(nCv, ns, switch, mpg)
      do i = 1, nfit
        fit(i)%signv = geo%signmf*
     &   sign(1.0_R8,geo%cvEb(fit(i)%cv(fit(i)%np/2),2))
*     ..present coefficients at the midplane: start values, D of the pinch
        ldiff = .false.
        do j = 1, fit(i)%np
          iCv = fit(i)%cv(j)
          w = 0.0_R8
          p = 0.0_R8
          fit(i)%dd(j) = 0.0_R8
          cmin = big
          cmax = -big
          do is = fit(i)%is1, fit(i)%is2
            if (is_neutral(is).and.fit(i)%kind.ne.4) cycle
            n = max(pl%na(iCv,is),1.0_R8)
            select case (fit(i)%kind)
            case (1)
              c = dna0(iCv,is)
            case (2)
              c = dpa0(iCv,is)*(rt%rza(iCv,is)*pl%te(iCv)+pl%ti(iCv))
            case (3)
              c = hcib(iCv,is)/n
            case (4)
              c = hce0(iCv)/dv%ne(iCv)
            case default
              c = vla0(iCv,1,is)
              fit(i)%dd(j) = fit(i)%dd(j)+n*(dna0(iCv,is)+dpa0(iCv,is)*
     &         (rt%rza(iCv,is)*pl%te(iCv)+pl%ti(iCv)))
            end select
            w = w+n
            p = p+n*c
            cmin = min(cmin,c)
            cmax = max(cmax,c)
          enddo
          fit(i)%dd(j) = fit(i)%dd(j)/w
          if (.not.fit(i)%started) then
            fit(i)%coef(j) = min(max(p/w,fit(i)%cmin),fit(i)%cmax)
            ldiff = ldiff.or.
     &       cmax-cmin.gt.1.0e-6_R8*max(abs(cmin),abs(cmax))
          endif
        enddo
        fit(i)%started = .true.
        if (ldiff) write(*,'(1x,2a,i2,a)') 'transport_fit: different ',
     &   'start values of coefficient ', fit(i)%kind,
     &   ' for the species, their mean is used'
*     ..overwrite the coefficients
        do iCv = 1, nCv
          j = fit(i)%jcv(iCv)
          if (j.eq.0) cycle
          c = fit(i)%coef(j)
          do is = fit(i)%is1, fit(i)%is2
            if (is_neutral(is).and.fit(i)%kind.ne.4) cycle
            select case (fit(i)%kind)
            case (1)
              dna0(iCv,is) = c
            case (2)
              dpa0(iCv,is) = c/
     &         (rt%rza(iCv,is)*pl%te(iCv)+pl%ti(iCv))
            case (3)
              hcib(iCv,is) = c*pl%na(iCv,is)
            case (4)
              hce0(iCv) = c*dv%ne(iCv)
            case default
              vla0(iCv,1,is) = c
            end select
          enddo
        enddo
      enddo
      return
      end subroutine set_transport_fit

*-----------------------------------------------------------------------

      subroutine update_transport_fit(ns, pl, rt, tim, dt)
*     Changes the coefficients after a time step
      implicit none
      integer, intent (in) :: ns
      type (B2Plasma), intent (in) :: pl
      type (B2Rates), intent (in) :: rt
      real (kind=R8), intent (in) :: tim, dt
      integer i

      do i = 1, nfit
        if (fit(i)%stopped.or..not.fit(i)%started.or.
     &   tim.lt.fit_start(fit(i)%iq,fit(i)%is)) cycle
        call add_gradients(fit(i), ns, pl, rt, dt)
        if (fit(i)%nstep.ge.fit_steps) call change_coefficient(fit(i))
      enddo
      return
      end subroutine update_transport_fit

*-----------------------------------------------------------------------

      subroutine add_gradients(f, ns, pl, rt, dt)
*     Adds the calculated gradients of a time step to their mean
      implicit none
      type (fit_data), intent (inout) :: f
      integer, intent (in) :: ns
      type (B2Plasma), intent (in) :: pl
      type (B2Rates), intent (in) :: rt
      real (kind=R8), intent (in) :: dt
      integer j, is, iCv, iCw
      real (kind=R8) :: dr, w,
     & q(f%np),                      ! fitted quantity
     & qk(f%np),                     ! part of it from the species changed
     & qs(f%np)                      ! density to which qk is compared

      do j = 1, f%np
        iCv = f%cv(j)
        select case (f%iq)
        case (1)
          q(j) = sum(rt%rza(iCv,0:ns-1)*pl%na(iCv,0:ns-1))
          qk(j) = sum(rt%rza(iCv,f%is1:f%is2)*pl%na(iCv,f%is1:f%is2))
          qs(j) = q(j)
        case (2)
          q(j) = pl%na(iCv,f%is)
          qk(j) = q(j)
          qs(j) = sum(pl%na(iCv,f%is1:f%is2))
        case (3)
          q(j) = pl%ti(iCv)/ev
          qk(j) = q(j)
          qs(j) = q(j)
        case default
          q(j) = pl%te(iCv)/ev
          qk(j) = q(j)
          qs(j) = q(j)
        end select
      enddo
      do j = 1, f%np-1
        if (.not.f%lface(j)) cycle
        dr = f%r(j+1)-f%r(j)
        f%g(j) = f%g(j)+dt*(q(j+1)-q(j))/dr
        f%x(j) = f%x(j)+dt*(qk(j+1)-qk(j))/dr
        f%dens(j) = f%dens(j)+dt*0.5_R8*(qk(j)+qk(j+1))
        f%share(j) = f%share(j)+
     &   dt*min(qk(j)/qs(j),qk(j+1)/qs(j+1))
        if (f%kind.ne.2) cycle
*     ..temperature part of the drive of the pressure-driven diffusion
        iCv = f%cv(j)
        iCw = f%cv(j+1)
        do is = f%is1, f%is2
          if (f%iq.eq.2.and.is.ne.f%is) cycle
          w = 0.5_R8*(pl%na(iCv,is)+pl%na(iCw,is))
          if (f%iq.eq.1) w = 0.5_R8*(rt%rza(iCv,is)*pl%na(iCv,is)+
     &                               rt%rza(iCw,is)*pl%na(iCw,is))
          f%x(j) = f%x(j)+dt*w/dr*
     &     log((rt%rza(iCw,is)*pl%te(iCw)+pl%ti(iCw))/
     &         (rt%rza(iCv,is)*pl%te(iCv)+pl%ti(iCv)))
        enddo
      enddo
      f%time = f%time+dt
      f%nstep = f%nstep+1
      return
      end subroutine add_gradients

*-----------------------------------------------------------------------

      subroutine change_coefficient(f)
*     Changes the coefficient by a part of the correction which would
*     bring the calculated gradients to the experimental ones
      implicit none
      type (fit_data), intent (inout) :: f
      integer j, n, nup, ndown, nheld, nlim
      real (kind=R8) :: a, fac, scale, xmax, tgmax, emean, emax, s1, s2,
     & c, tol
      real (kind=R8) :: e(f%np), xt(f%np), err(f%np)
      logical lpinch

      if (f%time.le.0.0_R8) then
        call reset_sums(f)
        return
      endif
      n = f%np-1
      tol = fit_tol(f%iq,f%is)
      lpinch = f%kind.eq.6
      f%g = f%g/f%time
      f%x = f%x/f%time
      f%dens = f%dens/f%time
      f%share = f%share/f%time
      f%glast = f%g

*   ..target of the drive: the parts not changed keep their value
      xt = f%x+f%tg-f%g
      xmax = 0.0_R8
      tgmax = 0.0_R8
      do j = 1, n
        if (.not.f%lface(j).or..not.abs(xt(j)).lt.big) cycle
        xmax = max(xmax,abs(xt(j)))
        tgmax = max(tgmax,abs(f%tg(j)))
      enddo

*   ..points which can be used
      do j = 1, n
        if (.not.f%lface(j)) then
          f%state(j) = 1
        elseif (.not.(abs(f%x(j)).lt.big.and.abs(xt(j)).lt.big.and.
     &   f%dens(j).gt.0.0_R8)) then
          f%state(j) = 5
        elseif (f%share(j).lt.fit_specmin) then
          f%state(j) = 4
        elseif (abs(xt(j)).le.fit_gradmin*xmax.and..not.lpinch) then
          f%state(j) = 3
        elseif (f%x(j)*xt(j).le.0.0_R8.and..not.lpinch) then
          f%state(j) = 2
        else
          f%state(j) = 0
        endif
      enddo
      nheld = count(f%state(1:n).gt.1)
      if (.not.any(f%state(1:n).eq.0).or.tgmax.le.0.0_R8) then
        write(*,'(1x,a,i2,a,i4,a)') 'transport_fit: quantity ', f%iq,
     &   ', species ', f%is, ', no point can be used, no change'
        call reset_sums(f)
        return
      endif

*   ..correction at the faces; without FIT_LEVEL its common part is removed
      e = 0.0_R8
      s1 = 0.0_R8
      s2 = 0.0_R8
      do j = 1, n
        if (f%state(j).ne.0) cycle
        if (lpinch) then
          s1 = s1+f%g(j)*(f%r(j+1)-f%r(j))
          s2 = s2+f%tg(j)*(f%r(j+1)-f%r(j))
        else
          if (abs(f%x(j)).ge.fit_facmax*abs(xt(j))) then
            e(j) = log(fit_facmax)
          elseif (abs(xt(j)).ge.fit_facmax*abs(f%x(j))) then
            e(j) = -log(fit_facmax)
          else
            e(j) = log(f%x(j)/xt(j))
          endif
          s1 = s1+e(j)*abs(f%tg(j))*(f%r(j+1)-f%r(j))
          s2 = s2+abs(f%tg(j))*(f%r(j+1)-f%r(j))
        endif
      enddo
      scale = merge(1.0_R8,0.0_R8,lpinch)
      if (.not.fit_level(f%iq,f%is)) then
        if (.not.lpinch) then
          if (s2.gt.0.0_R8) scale = s1/s2
        elseif (s1*s2.gt.0.0_R8) then
          if (abs(s1).lt.fit_facmax*abs(s2).and.
     &        abs(s2).lt.fit_facmax*abs(s1)) scale = s1/s2
        endif
      endif
      emean = 0.0_R8
      emax = 0.0_R8
      nup = 0
      ndown = 0
      do j = 1, n
        if (f%state(j).ne.0) cycle
        if (lpinch) then
          c = scale*f%tg(j)-f%g(j)
          e(j) = min(max(0.5_R8*(f%dd(j)+f%dd(j+1))*c/f%dens(j),
     &     -fit_dvmax),fit_dvmax)*f%signv
        else
          c = f%tg(j)-f%g(j)
          e(j) = e(j)-scale
        endif
        err(j) = abs(c)/max(abs(f%tg(j)),fit_gradmin*tgmax,1.0e-30_R8)
        emean = emean+err(j)
        emax = max(emax,err(j))
        if (merge(err(j),abs(e(j)),lpinch).lt.tol) e(j) = 0.0_R8
        if (e(j).gt.0.0_R8) nup = nup+1
        if (e(j).lt.0.0_R8) ndown = ndown+1
      enddo
      emean = emean/count(f%state(1:n).eq.0)
      call fill_held(n, f%state, e)

*   ..change at the cells: mean of the two faces
      a = min(f%time/fit_time(f%iq,f%is),fit_amax)
      nlim = 0
      do j = 1, f%np
        fac = a*0.5_R8*(e(max(j-1,1))+e(min(j,n)))
        c = f%coef(j)*exp(fac)
        if (lpinch) c = f%coef(j)+fac
        if (abs(c).lt.big) f%coef(j) = min(max(c,f%cmin),f%cmax)
        if (f%coef(j).le.f%cmin.or.f%coef(j).ge.f%cmax) nlim = nlim+1
      enddo
      write(*,'(1x,a,i2,a,i4,a,1p,2(1x,e9.2),3(a,i4))')
     & 'transport_fit: quantity ', f%iq, ', species ', f%is,
     & ', mismatch mean, max', emean, emax, ', fitted ',
     & count(f%state(1:n).eq.0), ', held ', nheld, ', at limits ', nlim

*   ..stop if the whole profile is pushed the same way without gain
      if (emean.lt.0.9_R8*f%best) then
        f%best = emean
        f%drift = 0.0_R8
      elseif (max(nup,ndown).le.
     &        fit_driftfrac*count(f%state(1:n).eq.0)) then
        f%drift = 0.0_R8
      else
        f%drift = f%drift+f%time
      endif
      if (fit_drifttime.gt.0.0_R8.and.
     & f%drift.gt.fit_drifttime*fit_time(f%iq,f%is)) then
        f%stopped = .true.
        write(*,'(1x,a,i2,a,i4,a/1x,a)') 'transport_fit: quantity ',
     &   f%iq, ', species ', f%is, ' WARNING: coefficient not '//
     &   'changed any more in this run,', 'its whole profile was '//
     &   'pushed the same way without a better match. Check the '//
     &   'fluxes and boundary conditions, or use FIT_LEVEL=.false.'
      endif
      call reset_sums(f)
      return
      end subroutine change_coefficient

*-----------------------------------------------------------------------

      subroutine fill_held(n, state, e)
*     Points not used follow the nearest points used
      implicit none
      integer, intent (in) :: n, state(n)
      real (kind=R8), intent (inout) :: e(n)
      integer j, j1, j2

      j1 = 0
      do j = 1, n
        if (state(j).eq.0) then
          j1 = j
          cycle
        endif
        j2 = j
        do while (j2.lt.n.and.state(j2).ne.0)
          j2 = j2+1
        enddo
        if (state(j2).ne.0) then
          e(j) = e(j1)
        elseif (j1.eq.0) then
          e(j) = e(j2)
        else
          e(j) = e(j1)+(e(j2)-e(j1))*real(j-j1,R8)/real(j2-j1,R8)
        endif
      enddo
      return
      end subroutine fill_held

*-----------------------------------------------------------------------

      subroutine read_saved_fit
*     Start values from the end of an earlier run
      implicit none
      character*256 filename
      logical file_ok
      integer i, k, np, ios

      saved_fit = 0
      saved_data = 0.0_R8
      filename = 'b2.transport_fit_save.parameters'
      call find_file(filename,file_ok)
      if (file_ok) then
        open(99,file=filename,iostat=ios)
        if (ios.eq.0) read(99,transport_fit,iostat=ios)
        close(99)
        if (ios.ne.0) then
          write(*,*) 'transport_fit: '//trim(filename)//
     &     ' cannot be read, it is not used'
          saved_fit = 0
        endif
      endif
      do i = 1, nfit
        do k = 1, nsave
          np = saved_fit(5,k)
          if (np.lt.2.or.np.gt.nromp.or.
     &     any(saved_fit(1:4,k).ne.saved_key(fit(i)))) cycle
          if (.not.all(abs(saved_data(1:2,1:np,k)).lt.big).or..not.
     &     all(saved_data(1,2:np,k).gt.saved_data(1,1:np-1,k))) cycle
          call profile_at(np, saved_data(1,1:np,k),
     &     saved_data(2,1:np,k), fit(i)%np, fit(i)%r, fit(i)%coef)
          fit(i)%coef = min(max(fit(i)%coef,fit(i)%cmin),fit(i)%cmax)
          fit(i)%started = .true.
        enddo
        if (fit(i)%started) then
          write(*,'(1x,a,i2,2a)') 'transport_fit: coefficient ',
     &     fit(i)%kind, ' continued from ', trim(filename)
        else
          write(*,'(1x,a,i2,a)') 'transport_fit: coefficient ',
     &     fit(i)%kind, ' starts from the other transport inputs'
        endif
      enddo
      return
      end subroutine read_saved_fit

*-----------------------------------------------------------------------

      function saved_key(f)
*     Type of coefficient, midplane, charge and mass of the sequence
      implicit none
      type (fit_data), intent (in) :: f
      integer :: saved_key(4)

      saved_key = (/ f%kind, f%mid, 0, 0 /)
      if (f%iq.le.2) saved_key(3:4) =
     & (/ nint(zn(f%is)), nint(am(f%is)) /)
      return
      end function saved_key

*-----------------------------------------------------------------------

      subroutine write_transport_fit(nwrite, edition, ns, switch)
*     Saves the coefficients for the next run
      implicit none
      integer, intent (in) :: nwrite, ns
      character*4, intent (in) :: edition
      type (switches), intent (in) :: switch
      integer i, j, k, ios, key(5)
      character*256 filename

      if (nfit.eq.0) return
      filename = 'b2.transport_fit_save.parameters'
      if (edition.ne.'    ') filename = trim(filename)//'.'//edition
      open(nwrite,file=filename,iostat=ios)
      if (ios.ne.0) then
        write(*,*) 'transport_fit: cannot write '//trim(filename)
        return
      endif
      write(nwrite,'(a)') '&TRANSPORT_FIT'
      do i = 1, nfit
        if (.not.fit(i)%started) cycle
        k = 0
        do j = 1, fit(i)%np
          if (.not.new_position(fit(i),j)) cycle
          k = k+1
          write(nwrite,'(1x,a,i4,a,i3,a,1p,4(1x,e23.16,a),i2,a)')
     &     'SAVED_DATA(1,', k, ',', i, ')=', fit(i)%r(j), ',',
     &     fit(i)%coef(j), ',', fit(i)%glast(j), ',', fit(i)%tg(j),
     &     ',', fit(i)%state(j), ','
        enddo
        key(1:4) = saved_key(fit(i))
        key(5) = k
        write(nwrite,'(1x,a,i3,a,5(i5,a))') 'SAVED_FIT(1,', i, ')=',
     &   (key(j), ',', j=1,5)
      enddo
      write(nwrite,'(a)') '/'
      close(nwrite)
      write(*,*) 'Saved ',trim(filename)
      call write_fitted_input(nwrite, ns, switch)
      return
      end subroutine write_transport_fit

*-----------------------------------------------------------------------

      logical function new_position(f, j)
*     true if the point j is not at the place of the point before
      implicit none
      type (fit_data), intent (in) :: f
      integer, intent (in) :: j

      new_position = j.eq.1
      if (j.gt.1) new_position = f%r(j)-f%r(j-1).gt.1.0e-9_R8
      return
      end function new_position

*-----------------------------------------------------------------------

      subroutine write_fitted_input(nwrite, ns, switch)
*     Writes b2.transport.inputfile.fit: the present profiles of
*     b2.transport.inputfile, with those of the fitted coefficients
      implicit none
      integer, intent (in) :: nwrite, ns
      type (switches), intent (in) :: switch
      integer i, j, k, m, is, js, kc, ios, owner(0:ns-1)
      logical lnodiv, lnopfr

      open(nwrite,file='b2.transport.inputfile.fit',iostat=ios)
      if (ios.ne.0) then
        write(*,*) 'transport_fit: cannot write '//
     &   'b2.transport.inputfile.fit'
        return
      endif
      lnodiv = .not.apply_div(fit(1)%iq,fit(1)%is)
      lnopfr = .not.apply_pfr(fit(1)%iq,fit(1)%is)
      if (switch%b2tqna_transport_inputfile.eq.1) then
        lnodiv = no_div
        lnopfr = no_pflux
      endif
      write(nwrite,'(a)') '&TRANSPORT'
      write(nwrite,'(1x,2(a,l1),a)') 'NO_DIV=', lnodiv,
     & ', NO_PFLUX=', lnopfr, ','
      do kc = 1, nkind_coeff
*     ..profile used by each species: -1 none, js that of species js in
*       b2.transport.inputfile, ns+i the fitted profile i
        owner = -1
        if (switch%b2tqna_transport_inputfile.eq.1) then
          do js = 0, ns-1
            if (.not.any(nd_ip(1:nkind_data,kc,js).gt.0)) cycle
            if (kc.eq.4.or.kc.ge.8) then
              owner(0) = js
              cycle
            endif
            owner(js) = js
            do i = 1, ns
              is = as_ip(i,kc,js)
              if (is.ge.0.and.is.lt.ns) owner(is) = js
            enddo
          enddo
        endif
        do i = 1, nfit
          if (fit(i)%kind.ne.kc.or..not.fit(i)%started) cycle
          do is = fit(i)%is1, fit(i)%is2
            if (.not.is_neutral(is).or.kc.eq.4) owner(is) = ns+i
          enddo
        enddo
*     ..write each profile with the first of its species
        do is = 0, ns-1
          js = owner(is)
          if (js.lt.0) cycle
          if (is.gt.0) then
            if (any(owner(0:is-1).eq.js)) cycle
          endif
          k = 0
          do j = is+1, ns-1
            if (owner(j).ne.js) cycle
            k = k+1
            write(nwrite,'(1x,4(a,i3),a)') 'ADDSPEC(', k, ',', kc,
     &       ',', is, ')= ', j, ','
          enddo
          k = 0
          if (js.lt.ns) then
            do m = 1, nkind_data
              if (nd_ip(m,kc,js).gt.0) k = nd_ip(m,kc,js)
            enddo
            do j = 1, k
              call write_point(j, td_ip(1,j,kc,js), td_ip(2,j,kc,js))
            enddo
          else
            call write_fitted_profile(fit(js-ns))
          endif
          write(nwrite,'(1x,3(a,i3),a)') 'NDATA(1,', kc, ',', is,
     &     ')= ', k, ','
        enddo
        k = 0
        do i = 1, nfit
          if (fit(i)%kind.eq.kc) k = i
        enddo
        if (switch%b2tqna_transport_inputfile.eq.1.and.k.eq.0) then
          do i = 1, size(region_flags,1)
            if (.not.region_flags(i,kc)) write(nwrite,'(1x,2(a,i3),a)')
     &       'REGION_FLAGS(', i, ',', kc, ')=F,'
          enddo
        endif
      enddo
      write(nwrite,'(a)') '/'
      close(nwrite)
      do i = 1, nfit
        if ((lnodiv.eqv.apply_div(fit(i)%iq,fit(i)%is)).or.
     &      (lnopfr.eqv.apply_pfr(fit(i)%iq,fit(i)%is)).or.
     &      lnodiv.and..not.lnopfr)
     &   write(*,'(1x,a,i2,a)') 'transport_fit: NO_DIV or NO_PFLUX '//
     &   'of b2.transport.inputfile.fit differ from APPLY_DIV or '//
     &   'APPLY_PFR for coefficient ', fit(i)%kind,
     &   ', which will differ in the divertor or private flux region'
      enddo
      return

      contains

      subroutine write_fitted_profile(f)
*     Fitted coefficient at the outer midplane cells
      implicit none
      type (fit_data), intent (in) :: f
      integer j, jj
      real (kind=R8) :: r, rlast

      rlast = -big
      do j = 1, nomp
        jj = f%jcv(omp(j))
        r = omp_pos(j)-(omp_pos(icsepomp)+omp_pos(icsepomp-1))/2.0_R8
        if (jj.eq.0.or.r-rlast.le.1.0e-9_R8) cycle
        k = k+1
        rlast = r
        call write_point(k, r, f%coef(jj))
      enddo
      return
      end subroutine write_fitted_profile

      subroutine write_point(j, r, c)
      implicit none
      integer, intent (in) :: j
      real (kind=R8), intent (in) :: r, c

      write(nwrite,'(1x,3(a,i3),a,1p,2(1x,e23.16,a))') 'TDATA(1,', j,
     & ',', kc, ',', is, ')=', r, ',', c, ','
      return
      end subroutine write_point

      end subroutine write_fitted_input

*-----------------------------------------------------------------------

      subroutine convert_experiment_input(filename, ns, is1)
*     Writes b2.experiment.inputfile for a new list of species
*     (called by b2ytdr), is1 are the new indices of the species
      implicit none
      character*(*), intent (in) :: filename
      integer, intent (in) :: ns, is1(0:ns-1)
      integer iq, is, js, i

      call read_experiment_input
      open(99,file=filename)
      write(99,'(a)') '&EXPERIMENT'
      do iq = 1, nquant
        do is = 0, ns-1
          js = is
          if (iq.le.2) js = is1(is)
          if (ndata(1,iq,is).le.0.or.js.lt.0) cycle
          write(99,'(1x,a,i1,a,i3,a,i5,a)') 'NDATA(1,', iq, ',', js,
     &     ')= ', ndata(1,iq,is), ','
          do i = 1, ndata(1,iq,is)
            write(99,'(1x,a,i4,a,i1,a,i3,a,1p,2(1x,e15.8,a))')
     &       'TDATA(1,', i, ',', iq, ',', js, ')=',
     &       tdata(1,i,iq,is), ',', tdata(2,i,iq,is), ','
          enddo
          write(99,'(1x,2(a,i1,a,i3,a,i2),a)')
     &     'COEFF(', iq, ',', js, ')= ', coeff(iq,is),
     &     ', MIDPLANE(', iq, ',', js, ')= ', midplane(iq,is), ','
          write(99,'(1x,3(a,i1,a,i3,a,l1),a)')
     &     'APPLY_DIV(', iq, ',', js, ')= ', apply_div(iq,is),
     &     ', APPLY_PFR(', iq, ',', js, ')= ', apply_pfr(iq,is),
     &     ', FIT_LEVEL(', iq, ',', js, ')= ', fit_level(iq,is), ','
          call write_real('FIT_TIME', fit_time(iq,is))
          call write_real('FIT_START', fit_start(iq,is))
          call write_real('FIT_RMIN', fit_rmin(iq,is))
          call write_real('FIT_RMAX', fit_rmax(iq,is))
          call write_real('COEFF_MIN', coeff_min(iq,is))
          call write_real('COEFF_MAX', coeff_max(iq,is))
          call write_real('FIT_TOL', fit_tol(iq,is))
        enddo
      enddo
      write(99,'(1x,a,i6,a)') 'FIT_STEPS= ', fit_steps, ','
      write(99,'(1x,1p,7(a,e11.4),a)')
     & 'FIT_AMAX= ', fit_amax, ', FIT_FACMAX= ', fit_facmax,
     & ', FIT_DVMAX= ', fit_dvmax, ', FIT_GRADMIN= ', fit_gradmin,
     & ', FIT_SPECMIN= ', fit_specmin, ', FIT_DRIFTFRAC= ',
     & fit_driftfrac, ', FIT_DRIFTTIME= ', fit_drifttime, ','
      write(99,'(a)') '/'
      close(99)
      return

      contains

      subroutine write_real(name, val)
      implicit none
      character*(*), intent (in) :: name
      real (kind=R8), intent (in) :: val

      write(99,'(1x,2a,i1,a,i3,a,1p,e15.8,a)') name, '(', iq, ',', js,
     & ')= ', val, ','
      return
      end subroutine write_real

      end subroutine convert_experiment_input

*-----------------------------------------------------------------------

      subroutine dealloc_transport_fit
      implicit none

      if (allocated(fit)) deallocate(fit)
      nfit = 0
      return
      end subroutine dealloc_transport_fit

      end module b2mod_transport_fit
