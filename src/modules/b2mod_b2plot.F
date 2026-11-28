      module b2mod_b2plot

      use b2mod_types
      use b2mod_layer
     . , only : ntrack
      use b2mod_dimensions
      implicit none

      real (kind=R8), allocatable, save ::
     *  work(:,:,:),
     *  wrkc(:),
     *  wrkcs(:,:),
     *  wrkf(:),
     *  wrkfs(:,:),
     *  wrkv(:),
     *  vxa(:,:),
     *  vya(:,:),
     *  vza(:,:),
     *  vxm(:,:),
     *  vym(:,:),
     *  vzm(:,:),
     *  vxi(:,:),
     *  vyi(:,:),
     *  vzi(:,:),
     *  arrowx(:,:),
     *  arrowy(:,:),
     *  earrowx(:,:),
     *  earrowy(:,:),
     *  p1(:,:),
     *  p2(:,:),
     *  xx(:,:),
     *  yy(:,:),
     *  nh(:),
     *  zeff(:),
     *  uutraj(:,:),
     *  vvtraj(:,:),
     *  targetx(:,:),
     *  targety(:,:),
     *  targetr(:,:),
     *  targetz(:,:),
     *  wwrk(:),
     *  wrk_hlp(:),
     *  ewrk_hlp(:),
     *  wwrk_hlp(:),
     *  twrk_hlp(:)

      real (kind=R8), save ::
     *  pp1(2,2*DEF_NLIM+4*DEF_NYD),
     *  pp2(2,2*DEF_NLIM+4*DEF_NYD)

      integer, allocatable, save ::
     *  ind_hlp(:), indt_hlp(:), eind_hlp(:), b2_fnmti(:)

      integer, allocatable, save ::
     *  cvIx(:), cvIy(:), fcxIx(:), fcxIy(:), fcyIx(:), fcyIy(:),
     *  vxIx(:), vxIy(:)

      real (kind=R8), allocatable, save ::
     *  dsimp(:), dsomp(:), wdimp(:), wdomp(:)

      real (kind=R8), allocatable, save ::
     *  eirene_stack(:,:,:),
     *  triangle_area(:),
     *  triangle_vol(:),
     *  wall_stack(:,:,:),
     *  wall_flux(:,:),
     *  wall_area(:),
     *  incident_energy(:,:),
     *  implant_depth(:,:),
     *  wall_heatflux(:),
     *  wall_temp(:),
     *  target_stack(:,:,:)

      logical, allocatable, save ::
     *  ic_active(:)

      integer wklng
      parameter (wklng=10)
c     least number of columns of the wall stack (the positions along a
c     tile of the wall heat labels)
      integer nwcol
      parameter (nwcol=65)

#ifndef PSR
      character*40, allocatable, save ::
     *  textplel2(:,:),
     *  textwk(:,:),
     *  textwwk(:,:)
      character*19, allocatable, save ::
     *  textpl(:),
     *  textplel(:),
     *  textsp(:),
     *  textewk(:,:),
     *  textbl(:),
     *  textni(:),
     *  textcomponents(:),
     *  text0123(:),
     *  textwl(:),
     *  textcorner(:),
     *  texttrack(:),
     *  texttargsp(:)    
#else
      character*40, save ::
     *  textplel2(0:DEF_NPLS,0:DEF_NPLS),
     *  textwk(0:(DEF_NSD+1)*(DEF_NSD+1),wklng),
     *  textwwk(0:max(DEF_NSD-1+DEF_NATM+DEF_NMOL+DEF_NION,nwcol-1),
     *  wklng)
      character*19, save ::
     *  textpl(0:DEF_NPLS-1),
     *  textplel(0:DEF_NPLS),
     *  textsp(0:DEF_NATM-1),
     *  textwl(0:DEF_NSD-1+DEF_NATM+DEF_NMOL+DEF_NION),
     *  textewk(0:max(DEF_NATM,DEF_NMOL,DEF_NION)-1,wklng),
     *  textbl(0:0),
     *  textni(0:1),
     *  textcomponents(0:3),
     *  text0123(0:3),
     *  textcorner(0:3),
     *  texttrack(0:ntrack),
     *  texttargsp(ntrack)
#endif

      integer npart
c typeofplot=1 physical domain only, =2 computational domain only, =3 both
      parameter(npart=100000)

      real (kind=R8), save ::
     * arrowl,earrowl,arroww,
     * sepwidth,lwidth,wwidth,owidth,vwidth,ewidth,zwidth
      integer, save ::
     * nidim,linlog,wlinlog,tlinlog,trglinlog
      integer, save ::
     *  ndim(2,wklng),nedim(2,wklng),nwdim(2,wklng),
     *  typeofplot,iwrk,iewrk,iwwrk,itwrk,movie_skip,average,
     *  ixref,iyref
cank 960511
      integer, save ::
     *  nlimi,nstsi,natmi,nmoli,nioni,nphoti,nlim1,nsts1
cank
c EIRENE wall (eirene_wall.F): the strata of fort.44, the number of
c elements and, for each, its resolved segment of fort.44 and its EIRENE
c surface (zero when it has none), and the element of each additional
c surface (additional surfaces with the same ends share one element);
c the stratum of the next EIRENE wall quantity (wstrat, zero: all)
      integer, save :: nstrai_eir = 1, n_ewall = 0, ew_stratum = 0
      integer, allocatable, save :: ew_res(:), ew_srf(:), ew_add(:)
      integer, save ::
     *  mcol,scol,vcol,ocol,ecol,fcol,acol,zcol,y_transform_l,
     *  dcol,wcol,tcol,hcol,gcol,bcol,xcol,lfsz,expsymbol

      logical, save ::
     *  writing_to_file,color_set,use_compile,
     *  plot_vs_full_psi,plot_vs_norm_psi,plot_vs_root_psi,plot_vs_rmaj,
     *  set_resignore_regions_to_zero,plotting_wall,map_to_midplane,
     *  xparallel,plotting_sep,bold,expline,ratio

      character*256, save ::
     *  graphlabel(wklng),
     *  eirene_label(wklng), wall_label(wklng), target_label(wklng)
      character*256, save ::
     *  solpstop,moviename,expfile,wallfile
      character*80, save ::
     *  b2version
      character*10, save ::
     *  linefmt

      integer, save :: nsw

      integer, save :: neo_ic

      contains

      elemental real (kind=R8) function minfin (a, b)
      implicit none
*     min(a,b) of the finite ones (NaN in the b2fplasma of an error left
*     out); a when neither is finite
      real (kind=R8), intent(in) :: a, b
      if (.not.(abs(b).le.huge(b))) then
        minfin = a
      else if (.not.(abs(a).le.huge(a))) then
        minfin = b
      else
        minfin = min(a, b)
      endif
      end function minfin

      elemental real (kind=R8) function maxfin (a, b)
      implicit none
*     max(a,b) of the finite ones, as minfin
      real (kind=R8), intent(in) :: a, b
      if (.not.(abs(b).le.huge(b))) then
        maxfin = a
      else if (.not.(abs(a).le.huge(a))) then
        maxfin = b
      else
        maxfin = max(a, b)
      endif
      end function maxfin

      elemental real (kind=R8) function clipfin (x, lo, hi)
      implicit none
*     min(hi,max(lo,x)); x when it is not finite (NaN of an error: no
*     line drawn to it)
      real (kind=R8), intent(in) :: x, lo, hi
      if (abs(x).le.huge(x)) then
        clipfin = min(hi, max(lo, x))
      else
        clipfin = x
      endif
      end function clipfin

      elemental real (kind=R4) function clip4 (x)
      implicit none
*     x in single precision, limited to +-1.0e30; NaN kept (NaN of an
*     error: no value)
      real (kind=R8), intent(in) :: x
      if (x.ne.x) then
        clip4 = real(x, R4)
      else
        clip4 = real(min(1.0e30_R8, max(-1.0e30_R8, x)), R4)
      endif
      end function clip4

      subroutine alloc_b2mod_b2plot(nCv,nFc,nVx,nsd,ns_ext,wklngd,
     1 natmd,nmold,niond,nlim)
      implicit none
      integer nCv,nFc,nVx
      integer nsd,ns_ext,wklngd,natmd,nmold,niond,nlim
      integer nsw

      nsw=max(nsd+3,(nsd+1)*(nsd+1)-1,ns_ext)

c     one slot more than the stack: operations use the one above the
c     top as scratch
      allocate(work(1:nCv,0:nsw,1:wklngd+1))
      allocate(wrkc(1:nCv))
      allocate(wrkcs(1:nCv,0:max(2,max(nsd,ns_ext)-1)))
      allocate(wrkf(1:nFc))
      allocate(wrkfs(1:nFc,0:nsd-1))
      allocate(wrkv(1:nVx))
      allocate(wrk_hlp(1:nCv))
      allocate(ind_hlp(1:nCv))
      allocate(arrowx(1:nCv,0:nsw))
      allocate(arrowy(1:nCv,0:nsw))
      allocate(p1(2,nlim))
      allocate(p2(2,nlim))
      allocate(xx(1:nCv,2))
      allocate(yy(1:nCv,2))
      allocate(nh(1:nCv))
      allocate(zeff(1:nCv))
      allocate(uutraj(1:nCv,0:nsd-1))
      allocate(vvtraj(1:nCv,0:nsd-1))
      allocate(cvIx(1:nCv))
      allocate(cvIy(1:nCv))
      allocate(fcxIx(1:nFc))
      allocate(fcxIy(1:nFc))
      allocate(fcyIx(1:nFc))
      allocate(fcyIy(1:nFc))
      allocate(vxIx(1:nVx))
      allocate(vxIy(1:nVx))
      allocate(b2_fnmti(1:nFc))
      allocate(ic_active(1:nCv))
#ifndef PSR
      allocate(textpl(0:nsd-1))
      allocate(textplel(0:nsd))
      allocate(textplel2(0:nsd,0:nsd))
      allocate(textsp(0:max(1,natmd)-1))
      allocate(textwl(0:nsd-1+natmd+nmold+niond))
      allocate(textwk(0:nsw,wklngd))
      allocate(textewk(0:max(1,natmd,nmold,niond)-1,wklngd))
      allocate(textwwk(0:max(nsd-1+natmd+nmold+niond,nwcol-1),
     .  wklngd))
      allocate(textbl(0:0))
      allocate(textni(0:1))
      allocate(textcomponents(0:3))
      allocate(text0123(0:3))
      allocate(textcorner(0:3))
      allocate(texttrack(0:ntrack))
      allocate(texttargsp(ntrack))
#else
      call xertst(natmd .le.DEF_NATM,
     . 'increase size of DEF_NATM in b2mod_dimensions')
      call xertst(nmold .le.DEF_NMOL,
     . 'increase size of DEF_NMOL in b2mod_dimensions')
      call xertst(niond .le.DEF_NION,
     . 'increase size of DEF_NION in b2mod_dimensions')
      call xertst(nsd   .le.DEF_NPLS,
     . 'increase size of DEF_NPLS in b2mod_dimensions')
      call xertst(wklngd.le.wklng,
     . 'increase size of textwk array')
#endif
      ratio = .true.

      return
      end subroutine alloc_b2mod_b2plot

      subroutine alloc_b2mod_b2plot_eirene(natmd,nmold,niond,
     .  ntrii,wklngd)
      implicit none
      integer natmd,nmold,niond,ntrii,wklngd

      allocate(eirene_stack(ntrii,0:max(1,natmd,nmold,niond)-1,
     1  wklngd+1))
      allocate(triangle_area(ntrii))
      allocate(triangle_vol(ntrii))
      allocate(vxa(max(1,natmd),ntrii))
      allocate(vya(max(1,natmd),ntrii))
      allocate(vza(max(1,natmd),ntrii))
      allocate(vxm(max(1,nmold),ntrii))
      allocate(vym(max(1,nmold),ntrii))
      allocate(vzm(max(1,nmold),ntrii))
      allocate(vxi(max(1,niond),ntrii))
      allocate(vyi(max(1,niond),ntrii))
      allocate(vzi(max(1,niond),ntrii))
      allocate(earrowx(ntrii,0:max(1,natmd,nmold,niond)-1))
      allocate(earrowy(ntrii,0:max(1,natmd,nmold,niond)-1))
      allocate(ewrk_hlp(ntrii))
      allocate(eind_hlp(ntrii))

      return
      end subroutine alloc_b2mod_b2plot_eirene

      subroutine alloc_b2mod_b2plot_wall(nsd,natmd,nmold,niond,
     .  nwall,ndepth,wklngd)
      implicit none
      integer nsd,natmd,nmold,niond,nwall,ndepth,wklngd

      allocate(wwrk_hlp(1:nwall))
      allocate(twrk_hlp(1:nwall*ndepth))
      allocate(indt_hlp(1:nwall*ndepth))
      allocate(wall_stack(1:nwall,0:max(nsd-1+natmd+nmold+niond,
     1  nwcol-1),1:wklngd+1))
      allocate(wall_flux(1:nwall,0:nsd-1+natmd+nmold+niond))
      allocate(wall_area(1:nwall))
      allocate(incident_energy(1:nwall,0:nsd-1+natmd+nmold+niond))
      allocate(implant_depth(1:nwall,0:nsd-1))
      implant_depth = 0.0_R8
      allocate(wall_heatflux(1:nwall))
      allocate(wall_temp(1:nwall))
      allocate(targetx(1:nwall,2))
      allocate(targety(1:ndepth,2))
      allocate(targetr(1:nwall,1:ndepth))
      allocate(targetz(1:nwall,1:ndepth))
      allocate(wwrk(1:nwall+ndepth))
      allocate(target_stack(1:nwall,1:ndepth,wklngd))

      return
      end subroutine alloc_b2mod_b2plot_wall

      subroutine dealloc_b2mod_b2plot
      implicit none

      if (.not.allocated(work)) return
      deallocate(work)
      deallocate(wrkc)
      deallocate(wrkcs)
      deallocate(wrkf)
      deallocate(wrkfs)
      deallocate(wrkv)
      deallocate(wrk_hlp)
      deallocate(ind_hlp)
      deallocate(arrowx)
      deallocate(arrowy)
      deallocate(p1)
      deallocate(p2)
      deallocate(xx)
      deallocate(yy)     
      deallocate(nh)
      deallocate(zeff)
      deallocate(uutraj)
      deallocate(vvtraj)
      deallocate(cvIx)
      deallocate(cvIy)
      deallocate(fcxIx)
      deallocate(fcxIy)
      deallocate(fcyIx)
      deallocate(fcyIy)
      deallocate(vxIx)
      deallocate(vxIy)
      deallocate(b2_fnmti)
      deallocate(ic_active)
#ifndef PSR
      deallocate(textpl)
      deallocate(textplel)
      deallocate(textplel2)
      deallocate(textsp)
      deallocate(textwl)
      deallocate(textwk)
      deallocate(textewk)
      deallocate(textwwk)
      deallocate(textbl)
      deallocate(textni)
      deallocate(textcomponents)
      deallocate(text0123)
      deallocate(textcorner)
      deallocate(texttrack)
      deallocate(texttargsp)
#endif

      return
      end subroutine dealloc_b2mod_b2plot

      subroutine dealloc_b2mod_b2plot_eirene
      implicit none

      if (.not.allocated(eirene_stack)) return
      deallocate(eirene_stack)
      deallocate(triangle_area)
      deallocate(triangle_vol)
      deallocate(vxa)
      deallocate(vya)
      deallocate(vza)
      deallocate(vxm)
      deallocate(vym)
      deallocate(vzm)
      deallocate(vxi)
      deallocate(vyi)
      deallocate(vzi)
      deallocate(earrowx)
      deallocate(earrowy)
      deallocate(ewrk_hlp)
      deallocate(eind_hlp)

      return
      end subroutine dealloc_b2mod_b2plot_eirene

      subroutine dealloc_b2mod_b2plot_wall
      implicit none

      if (.not.allocated(wwrk_hlp)) return
      deallocate(wwrk_hlp)
      deallocate(twrk_hlp)
      deallocate(indt_hlp)
      deallocate(wall_stack)
      deallocate(wall_flux)
      deallocate(wall_area)
      deallocate(incident_energy)
      if (allocated(implant_depth)) deallocate(implant_depth)
      deallocate(wall_heatflux)
      deallocate(wall_temp)
      deallocate(targetx)
      deallocate(targety)
      deallocate(targetr)
      deallocate(targetz)
      deallocate(wwrk)
      deallocate(target_stack)

      return
      end subroutine dealloc_b2mod_b2plot_wall

      subroutine read_b2mod_b2plot(nread)
      implicit none
      integer nread
      external xertst

      call xertst(0.lt.nread, 'faulty input nread')

      return
      end subroutine read_b2mod_b2plot

      subroutine write_b2mod_b2plot(nwrite)
      implicit none
      integer nwrite
      external xertst

      call xertst(0.lt.nwrite, 'faulty input nwrite')

      return
      end subroutine write_b2mod_b2plot

      end module b2mod_b2plot
