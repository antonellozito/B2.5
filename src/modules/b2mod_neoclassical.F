      module b2mod_neoclassical
      use b2mod_types
      use b2mod_b2cmpa
      use b2mod_ranges
      use b2mod_version
      implicit none

c     max. number of ionisation stages
      integer, save :: nzdecl

c     if true, the coefficients are calculated at the next call
      logical, save :: newneo = .true.
c     last time step in which newneo was set by b2mndt
      integer, save :: neo_itim = -1
      integer, save :: nsl
      integer, allocatable, save ::
     *  ncl(:), isort(:,:)
      real (kind=R8), allocatable, save ::
     *  m(:), zsp(:,:),
     *  theta(:),
     *  bav_(:), b2av_(:), bi2a_(:), rbt_(:),
     *  bgradp_(:), dpsidr_(:), rnq_(:),
     *  fc_(:), gclass_(:), fm_(:,:),
     *  r2i_(:), rho_(:)
      real (kind=R8), allocatable, save ::
     *  dd(:,:,:), vvn(:,:,:),
     *  chi(:,:,:), vwt(:,:,:)

      real (kind=R8), save ::
     *   bav, b2av, bi2a, rbt, bgradp, dpsidr, rnq, fc, gclass,
     &   r2i
      real (kind=R8), save :: fm(nmaxgr), cosbl(nmaxgr),
     &   cosb2(nmaxgr), sinbl(nmaxgr), sinb2(nmaxgr)

c     species to which the particle coefficients are applied
      logical, save :: neo_ns_set(0:nsdecl)

c     closed flux tubes, from the core boundary outwards (0 stands for
c     the guard cells there): number, indices, reference cell and its
c     radial width, sum of cvHx*B/Bpol
      integer, save :: neo_ntubes
      integer, allocatable, save :: neo_tube(:), neo_cvref(:)
      real (kind=R8), allocatable, save :: neo_width(:), neo_conn(:)
c     position in this list of each cell (-1 for open flux surfaces),
c     its flux expansion with respect to the reference cell
      integer, allocatable, save :: neo_ring(:)
      real (kind=R8), allocatable, save :: neo_expansion(:)
c     flux surfaces, from the inner one of the guard cells (0) and of each
c     flux tube to the outer one of the last flux tube (neo_ntubes+1):
c     range of the pairs of cells facing each other there, their indices,
c     interpolation coefficients and weights
      integer, allocatable, save :: neo_sfP(:,:), neo_sfCv(:,:)
      real (kind=R8), allocatable, save :: neo_sfCf(:,:), neo_sfWt(:)

      contains

      subroutine alloc_b2mod_neoclassical(mpg,nsd,mmxd)
      use b2us_map
      implicit none
      type(mapping), intent(in) :: mpg
      integer, intent(in) :: nsd, mmxd
      integer nzd

      nzdecl=nint(maxval(zn(0:nsd-1)))+1
      nzd=nzdecl
      allocate(ncl(0:nsd))
      allocate(isort(0:nsd,0:nzd-1))
      allocate(m(0:nsd))
      allocate(zsp(0:nsd,0:nzd-1))
      allocate(theta(mpg%nCv))
      allocate(bav_(mpg%nFt))
      allocate(b2av_(mpg%nFt))
      allocate(bi2a_(mpg%nFt))
      allocate(rbt_(mpg%nFt))
      allocate(bgradp_(mpg%nFt))
      allocate(dpsidr_(mpg%nFt))
      allocate(rnq_(mpg%nFt))
      allocate(fc_(mpg%nFt))
      allocate(gclass_(mpg%nFt))
      allocate(fm_(1:mmxd,mpg%nFt))
      allocate(r2i_(mpg%nFt))
      allocate(rho_(mpg%nFt))
c     (0 stands for the guard cells at the core boundary)
      allocate(dd(0:nsd,0:nzd-1,0:mpg%nFt))
      allocate(vvn(0:nsd,0:nzd-1,0:mpg%nFt))
      allocate(chi(0:nsd,0:nzd-1,0:mpg%nFt))
      allocate(vwt(0:nsd,0:nzd-1,0:mpg%nFt))

      end subroutine alloc_b2mod_neoclassical

      subroutine dealloc_b2mod_neoclassical

      if (.not.allocated(ncl)) return
      deallocate(ncl)
      deallocate(isort)
      deallocate(m)
      deallocate(zsp)
      deallocate(theta)
      deallocate(bav_)
      deallocate(b2av_)
      deallocate(bi2a_)
      deallocate(rbt_)
      deallocate(bgradp_)
      deallocate(dpsidr_)
      deallocate(rnq_)
      deallocate(fc_)
      deallocate(gclass_)
      deallocate(fm_)
      deallocate(r2i_)
      deallocate(rho_)
      deallocate(dd)
      deallocate(vvn)
      deallocate(chi)
      deallocate(vwt)
      newneo=.true.
      if (.not.allocated(neo_tube)) return
      deallocate(neo_tube)
      deallocate(neo_cvref)
      deallocate(neo_width)
      deallocate(neo_conn)
      deallocate(neo_ring)
      deallocate(neo_expansion)
      deallocate(neo_sfP)
      deallocate(neo_sfCv)
      deallocate(neo_sfCf)
      deallocate(neo_sfWt)

      return
      end subroutine dealloc_b2mod_neoclassical

      subroutine read_b2mod_neoclassical_namelist

      namelist /neoclassical_transport/ neo_ns_set
      character*256 filename
      logical :: file_ok

*   ..default: all species
      neo_ns_set=.true.

      filename='b2.neoclassical_transport.parameters'
      call find_file(filename,file_ok)
      if(file_ok) then
        open(99,file=filename)
        write(*,*) 'Reading namelist neoclassical_transport'
#ifdef USE_MPI
        read(99,neoclassical_transport,err=999)
#else
        read(99,neoclassical_transport)
#endif
        close(99)
        write(*,*) 'Read namelist neoclassical_transport'
        write(*,neoclassical_transport)
      else
        write(*,*) 'No b2.neoclassical_transport.parameters file found'
      endif
      return
#ifdef USE_MPI
  999 call xerrab
     . ('Error while reading NEOCLASSICAL_TRANSPORT namelist!')
#endif
      end subroutine read_b2mod_neoclassical_namelist

      subroutine set_neo_species(ns)
      use b2mod_constants
     & , only : mp, me
      implicit none
      integer, intent(in) :: ns
      logical :: listed(0:ns-1), same(0:ns-1)
      integer :: is, isf

*   This routine sorts the charged species into elements (nsl) and
*   charge states (ncl), in order of mass and charge, and adds the
*   electrons as the last element
      if (any(zamin(0:ns-1).ne.zamax(0:ns-1))) write(6,*) 'Warning: '//
     . 'neoclassical transport model may not be accurate '//
     . 'for bundled charge states!'
      nsl=0
      ncl=0
      isort=0
      zsp=0.0_R8
      listed=is_neutral(0:ns-1)
      do while (.not.all(listed))
        isf=minloc(am(0:ns-1),1,.not.listed)-1
        same=.not.listed.and.abs(am(0:ns-1)-am(isf)).lt.0.5_R8.and.
     &       abs(zn(0:ns-1)-zn(isf)).lt.0.5_R8
        do while (any(same))
          is=minloc(zamin(0:ns-1)+zamax(0:ns-1),1,same)-1
          isort(nsl,ncl(nsl))=is
          ncl(nsl)=ncl(nsl)+1
          same(is)=.false.
          listed(is)=.true.
        enddo
        m(nsl)=am(isort(nsl,0))*mp
        nsl=nsl+1
      enddo
      ncl(nsl)=1
      m(nsl)=me
      zsp(nsl,0)=-1.0_R8
      nsl=nsl+1

      return
      end subroutine set_neo_species

      subroutine set_neo_geometry(mpg,gm)
      use b2us_map
      use b2us_geo
      use b2mod_constants
     & , only : pi
      use b2mod_user_namelist
     & , only : omp, ft_omp
      implicit none
      type(mapping), intent(in) :: mpg
      type(geometry), intent(in) :: gm
*     nints=number of intervals for integration
      integer, parameter :: nints=10
      integer :: tubes(mpg%nFt), cvInn(mpg%nCv), cvOut(mpg%nCv)
      integer :: iCv, iCn, iFt, iref, i, i1, j, k, l, n, np
      real (kind=R8), allocatable :: hxf(:)
      real (kind=R8) :: quant(mpg%nCv), blogb(mpg%nCv), hthet(mpg%nCv),
     &                  bmax, c1, c2, hxs, ilp, lambda, wsum

*   This routine sets the closed flux tubes, the pairs of cells and the
*   weights for the averages over their flux surfaces, and the
*   geometric parameters of the inner flux surface of each flux tube
      call closed_tubes(mpg,gm,neo_ntubes,tubes,cvInn,cvOut)
      call xertst(neo_ntubes.ge.2,
     . 'neoclassical transport model needs closed flux surfaces')
      n=neo_ntubes
      allocate(neo_tube(0:n))
      allocate(neo_cvref(0:n))
      allocate(neo_width(0:n))
      allocate(neo_conn(n))
      allocate(neo_ring(mpg%nCv))
      allocate(neo_expansion(mpg%nCv))
      neo_tube(0)=0
      neo_tube(1:n)=tubes(1:n)

*   ..cells and reference cell (at the outer midplane) of each tube
      neo_ring=-1
      do j=1,n
        iFt=neo_tube(j)
        iref=0
        if (ft_omp(iFt).gt.0) iref=omp(ft_omp(iFt))
        if (iref.eq.0) iref=mpg%ftCv(mpg%ftCvP(iFt,1))
        do i=mpg%ftCvP(iFt,1),mpg%ftCvP(iFt,1)+mpg%ftCvP(iFt,2)-1
          iCv=mpg%ftCv(i)
          neo_ring(iCv)=j
          if (j.eq.1 .and. cvInn(iCv).gt.0) neo_ring(cvInn(iCv))=0
          if (ft_omp(iFt).eq.0 .and. gm%cvX(iCv).gt.gm%cvX(iref))
     &     iref=iCv
        enddo
        neo_cvref(j)=iref
      enddo
      iref=cvInn(neo_cvref(1))
      if (iref.eq.0) iref=maxloc(gm%cvX,1,neo_ring.eq.0)
      neo_cvref(0)=iref
      do j=0,n
        iref=neo_cvref(j)
        neo_width(j)=gm%cvSz(iref)/poloidal_length(mpg,gm,iref)
      enddo
      neo_expansion=0.0_R8
      do iCv=1,mpg%nCv
        if (neo_ring(iCv).lt.0) cycle
        iref=neo_cvref(neo_ring(iCv))
        if (mpg%isClassicalGrid.eq.1) then
          neo_expansion(iCv)=gm%cvSz(iCv)/
     &     (poloidal_length(mpg,gm,iCv)*neo_width(neo_ring(iCv)))
        else
          neo_expansion(iCv)=gm%cvX(iref)*gm%cvBb(iref,0)/
     &     (gm%cvX(iCv)*gm%cvBb(iCv,0))
        endif
      enddo

*   ..flux surfaces
      np=mpg%ftCvP(neo_tube(1),2)+mpg%ftCvP(neo_tube(n),2)
      do j=1,n
        np=np+mpg%ftCvP(neo_tube(j),2)
      enddo
      allocate(neo_sfP(0:n+1,2))
      allocate(neo_sfCv(np,2))
      allocate(neo_sfCf(np,2))
      allocate(neo_sfWt(np))
      np=0
      do k=0,n+1
        neo_sfP(k,1)=np+1
        iFt=neo_tube(min(max(k,1),n))
        l=mpg%ftCvP(iFt,2)
        allocate(hxf(l))
        do i=1,l
          iCv=mpg%ftCv(mpg%ftCvP(iFt,1)+i-1)
          iCn=cvInn(iCv)
          if (k.eq.n+1) then
            iCn=iCv
            iCv=cvOut(iCv)
          endif
          np=np+1
          neo_sfCv(np,1)=iCn
          neo_sfCv(np,2)=iCv
          if (min(iCn,iCv).eq.0) then
            hxf(i)=poloidal_length(mpg,gm,max(iCn,iCv))
            cycle
          endif
          c2=gm%cvVol(iCn)/(gm%cvVol(iCn)+gm%cvVol(iCv))
*       ..extrapolate to the inner side of the guard cells
          if (k.eq.0) c2=-c2
          neo_sfCf(np,1)=1.0_R8-c2
          neo_sfCf(np,2)=c2
          hxf(i)=(1.0_R8-c2)*poloidal_length(mpg,gm,iCn)+
     &     c2*poloidal_length(mpg,gm,iCv)
        enddo
*     ..weights: smoothed poloidal length over poloidal field; the
*       cells without neighbour are left out
        np=neo_sfP(k,1)-1
        wsum=0.0_R8
        do i=1,l
          i1=neo_sfP(k,1)+i-1
          if (min(neo_sfCv(i1,1),neo_sfCv(i1,2)).eq.0) cycle
          np=np+1
          neo_sfCv(np,:)=neo_sfCv(i1,:)
          neo_sfCf(np,:)=neo_sfCf(i1,:)
          hxs=0.5_R8*((hxf(modulo(i-2,l)+1)+hxf(modulo(i,l)+1))/
     &     2.0_R8+hxf(i))
          neo_sfWt(np)=hxs/(neo_sfCf(np,1)*gm%cvBb(neo_sfCv(np,1),0)+
     &                      neo_sfCf(np,2)*gm%cvBb(neo_sfCv(np,2),0))
          wsum=wsum+neo_sfWt(np)
        enddo
        neo_sfP(k,2)=np-neo_sfP(k,1)+1
        neo_sfWt(neo_sfP(k,1):np)=neo_sfWt(neo_sfP(k,1):np)/wsum
        deallocate(hxf)
      enddo

*   ..geometric parameters
      theta=0.0_R8
      do j=1,n
        iFt=neo_tube(j)
        iref=neo_cvref(j)
        call poloidal_angle(mpg,gm,iFt,iref,cvInn,theta)
        l=mpg%ftCvP(iFt,2)
        allocate(hxf(l))
        call surface_lengths(mpg,gm,iFt,cvInn,hxf)
        ilp=0.0_R8
        bmax=0.0_R8
        neo_conn(j)=0.0_R8
        do i=1,l
          iCv=mpg%ftCv(mpg%ftCvP(iFt,1)+i-1)
          ilp=ilp+hxf(i)/gm%cvBb(iCv,0)
          bmax=max(bmax,gm%cvBb(iCv,3))
          neo_conn(j)=neo_conn(j)+
     &     gm%cvHx(iCv)*gm%cvBb(iCv,3)/gm%cvBb(iCv,0)
        enddo
        deallocate(hxf)
        bav_(iFt)=surface_average(j,gm%cvBb(:,3))
        quant=gm%cvBb(:,3)**2
        b2av_(iFt)=surface_average(j,quant)
        quant=1.0_R8/gm%cvBb(:,3)**2
        bi2a_(iFt)=surface_average(j,quant)
        quant=gm%cvBb(:,2)*gm%cvX
        rbt_(iFt)=surface_average(j,quant)
        bgradp_(iFt)=2.0_R8*pi/(bav_(iFt)*ilp)
        dpsidr_(iFt)=gm%cvBb(iref,0)*gm%cvX(iref)
        rnq_(iFt)=neo_conn(j)/(2.0_R8*pi)
        quant=(gm%cvX*gm%cvBb(:,0)/gm%cvBb(:,3))**2
        gclass_(iFt)=surface_average(j,quant)
        quant=1.0_R8/gm%cvX**2
        r2i_(iFt)=surface_average(j,quant)
        rho_(iFt)=gm%cvX(iref)

*     ..fraction of circulating particles
        fc_(iFt)=0.0_R8
        do i=1,nints
          lambda=real(i,R8)/real(nints,R8)
          quant=sqrt(max(0.0_R8,1.0_R8-lambda*gm%cvBb(:,3)/bmax))
          c1=1.0_R8
          if (i.eq.nints) c1=0.5_R8
          fc_(iFt)=fc_(iFt)+c1*lambda/surface_average(j,quant)
        enddo
        fc_(iFt)=0.75_R8*b2av_(iFt)/bmax**2*fc_(iFt)/real(nints,R8)

*     ..poloidal harmonics of the magnetic field: the averages of
*       B*cos(m*theta) and B*sin(m*theta) are zero, they are taken out
*       here to avoid their numerical errors on uneven cells
        blogb=gm%cvBb(:,3)*log(gm%cvBb(:,3))
        blogb=blogb-gm%cvBb(:,3)*surface_average(j,blogb)/bav_(iFt)
        quant=gm%cvBb(:,3)*(gm%cvBb(:,3)-b2av_(iFt)/bav_(iFt))
        do i=1,mmx
          hthet=cos(real(i,R8)*theta)
          cosbl(i)=surface_average(j,blogb,hthet)
          cosb2(i)=surface_average(j,quant,hthet)
          hthet=sin(real(i,R8)*theta)
          sinbl(i)=surface_average(j,blogb,hthet)
          sinb2(i)=surface_average(j,quant,hthet)
          fm_(i,iFt)=2.0_R8*(real(i,R8)*bgradp_(iFt))**2/
     &     (b2av_(iFt)*bav_(iFt))*
     &     (cosb2(i)*cosbl(i)+sinb2(i)*sinbl(i))
        enddo
      enddo

      return
      end subroutine set_neo_geometry

      function surface_average(k,quant,factor)
      implicit none
      integer, intent(in) :: k
      real (kind=R8), intent(in) :: quant(:)
      real (kind=R8), intent(in), optional :: factor(:)
      real (kind=R8) :: surface_average
      integer :: i
      real (kind=R8) :: qface

*   Average of a cell quantity over the flux surface k; the optional
*   factor is taken in the cells of the flux tube k
      surface_average=0.0_R8
      do i=neo_sfP(k,1),neo_sfP(k,1)+neo_sfP(k,2)-1
        qface=neo_sfCf(i,1)*quant(neo_sfCv(i,1))+
     &        neo_sfCf(i,2)*quant(neo_sfCv(i,2))
        if (present(factor)) qface=qface*factor(neo_sfCv(i,2))
        surface_average=surface_average+neo_sfWt(i)*qface
      enddo

      return
      end function surface_average

      end module b2mod_neoclassical
