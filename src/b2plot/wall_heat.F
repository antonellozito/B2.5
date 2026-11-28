c======================================================================
c*** Wall heat: the plate temperatures of the B2.5 wall elements under
c*** the loads of the final state, with the plate model of B2.5
c*** (material data of read_b2mod_wall, heatdiff1D, heatdiff1D_steady,
c*** the tiles of wall_tiles.F). The wall of the model is the contour of
c*** the B2.5 grid, every boundary face (where the grid ends in vacuum
c*** too), so that all the power reaching it is accounted for there:
c*** the plasma energy flux of the faces (wall_heatflux), the radiation
c*** of the B2.5 cells and of param.dg (b2pwrdwl, as wallrad), the
c*** neutrals of EIRENE (ewldt - ewldrp on the B2.5 elements). The
c*** material of an element: that of the wall model of the run, else of
c*** its EIRENE surface if a wall (reflecting or semi-transparent), else
c*** (no surface, or a transparent one) of the first wall along its
c*** outward normal; elements with a material are computed (class 1),
c*** the others not (class 0). Options and element data are exchanged
c*** with a text file (wall_heat_write, wall_heat_read).
c======================================================================
      subroutine wall_heat_init(ns)
      use b2mod_types
      use b2mod_subsys
      use b2mod_wall
      use b2mod_b2plot, only : n_ewall, ew_srf
      use b2mod_b2plot_wall_heat
      use b2us_data, only : mpg, geo
#ifdef B25_EIRENE
      use eirmod_parmmod, only : nlim
      use eirmod_wneutrals, only : isrftype
#endif
      implicit none
      integer, intent(in) :: ns
      integer, parameter :: msurf = 4096
      integer n, e, k, iFc, iCv, nstd, nadd, nray, nnone, nl
      integer std_iliin(msurf), add_iliin(msurf), std_z(msurf),
     .  add_z(msurf), add_wall(msurf)
      integer, allocatable :: ez(:)
      real (kind=R8) :: std_a(msurf), add_a(msurf), std_t(msurf),
     .  add_t(msurf), add_p(4,msurf), std_tr(2,msurf), add_tr(2,msurf),
     .  thick
      real (kind=R8), allocatable :: ea(:), et(:)
      logical ok
      character*6 wall_heat_material
      external eirene_wall_init, eirene_surfaces, wall_along_normals,
     .  wall_heat_material, wall_heat_materials, ipgetr
      if (wh_n.gt.0) return
      call subini ('wall_heat_init')
      call eirene_wall_init
      n = nbnd
      call alloc_b2mod_b2plot_wall_heat(n)
      nl = 0
#ifdef B25_EIRENE
      nl = nlim
#endif
c*** EIRENE surface of each element and its type, the B2.5 face
      do e = 1, n
        wh_face(e) = imapfc(e)
        if (n_ewall.gt.0) wh_srf(e) = ew_srf(e)
#ifdef B25_EIRENE
        if (wh_srf(e).gt.0 .and. allocated(isrftype)) then
          if (wh_srf(e).le.size(isrftype))
     .      wh_kind(e) = isrftype(wh_srf(e))
        end if
#endif
      end do
c*** material (Z) of the EIRENE surface of each element:
c*** its own surface when that is a wall of the EIRENE input (reflecting,
c*** or semi-transparent as given by TRANSP also with ILIIN <= 0), else
c*** (no surface, or a transparent one) the first wall along the outward
c*** normal of the face (as wall_yields_eirene)
      allocate(ez(n), ea(n), et(n))
      ez = 0
      ea = 0.0_R8
      et = 0.0_R8
      call eirene_surfaces(msurf,nstd,std_iliin,std_z,std_a,std_t,
     .  std_tr,nadd,add_iliin,add_z,add_a,add_t,add_tr,add_p,ok)
      if (ok) then
        do e = 1, n
          k = wh_srf(e)
          if (k.gt.nl .and. k-nl.le.nstd) then
            if (.not.is_wall(std_iliin(k-nl),std_tr(1,k-nl))) cycle
            ez(e) = std_z(k-nl)
            ea(e) = std_a(k-nl)
            et(e) = std_t(k-nl)
          else if (k.ge.1 .and. k.le.min(nl,nadd)) then
            if (.not.is_wall(add_iliin(k),add_tr(1,k))) cycle
            ez(e) = add_z(k)
            ea(e) = add_a(k)
            et(e) = add_t(k)
          end if
        end do
        do k = 1, nadd
          add_wall(k) = merge(1, 0, is_wall(add_iliin(k),add_tr(1,k)))
        end do
        call wall_along_normals(nbnd,r1,z1,r2,z2,ez,ea,et,nadd,
     .    add_wall,add_z,add_a,add_t,add_p,nray,nnone)
      end if
c*** element data: the material and the tiles of the wall model of the
c*** run for its elements when the run has one (b2.wall_save.parameters),
c*** else the material of the EIRENE surface; thickness PLATE_THICKNESS,
c*** else b2stbr_plate_thick, else 1 cm; for every element the backplate
c*** at 300 K, cooled inertially (cond_coef)
      thick = plate_thick
      call ipgetr ('b2stbr_plate_thick', thick)
      if (thick.le.0.0_R8) thick = 0.01_R8
      do e = 1, n
        if (.not.wh_namelist) then
          surface_material_name(e) = wall_heat_material(ez(e))
          bulk_material_name(e) = surface_material_name(e)
          coating_thickness(e) = 0.0_R8
        end if
        if (plate_thickness(e).le.0.0_R8) plate_thickness(e) = thick
        backplate_temp(e) = 300.0_R8
        inertial_cooling(e) = .true.
        backplate_conductance(e) = -1.0_R8
        wh_class(e) = merge(1, 0, len_trim(bulk_material_name(e)).gt.0)
      end do
      deallocate(ez, ea, et)
      call wall_heat_materials
c*** ions at the faces: the charged species with the largest particle
c*** flux to the face, its mass and charge, the ion temperature there
      do e = 1, n
        iFc = wh_face(e)
        iCv = min(mpg%fcCv(iFc,1),mpg%fcCv(iFc,2))
        if (iCv.lt.1) cycle
        call face_ions(e,iFc)
      end do
      call subend ()
      return
      contains

c A wall of the EIRENE input: reflecting (ILIIN > 0) or semi-transparent
c (a transparency TRANSP given, also with ILIIN <= 0), and not
c transparent from both sides
      logical function is_wall(iliin,tr)
      integer, intent(in) :: iliin
      real (kind=R8), intent(in) :: tr(2)
      is_wall = (iliin.gt.0 .or. maxval(tr).gt.0.0_R8) .and.
     .  minval(tr).lt.1.0_R8
      return
      end function is_wall

      subroutine face_ions(e,iFc)
      use b2mod_constants, only : ev
      use b2mod_b2cmpa, only : is_neutral, am
      use b2us_data, only : state
      integer, intent(in) :: e, iFc
      integer is, ibest, c1, c2
      real (kind=R8) :: h1, h2, f, fbest
      c1 = mpg%fcCv(iFc,1)
      c2 = mpg%fcCv(iFc,2)
      h1 = geo%fcHc(iFc,1)
      h2 = geo%fcHc(iFc,2)
      wh_ti(e) = (state%pl%ti(c1)*h2+state%pl%ti(c2)*h1)/(h1+h2)/ev
      ibest = -1
      fbest = -1.0_R8
      do is = 0, ns-1
        if (is_neutral(is)) cycle
        f = abs(state%dv%fna(iFc,0,is)+state%dv%fna(iFc,1,is))
        if (f.gt.fbest) then
          fbest = f
          ibest = is
        end if
      end do
      if (ibest.lt.0) return
      wh_am(e) = am(ibest)
      wh_zi(e) = (state%rt%rza(c1,ibest)*h2+state%rt%rza(c2,ibest)*h1)/
     .  (h1+h2)
      end subroutine face_ions

      end subroutine wall_heat_init

c======================================================================
c*** Material file (Bulk_properties, Surface_properties of the B2.5
c*** database) of the element of atomic number z; blank: none
c======================================================================
      function wall_heat_material(z)
      implicit none
      integer, intent(in) :: z
      character*6 wall_heat_material
      select case (z)
      case (4)
        wall_heat_material = 'Be'
      case (6)
        wall_heat_material = 'C'
      case (13)
        wall_heat_material = 'Al'
      case (22)
        wall_heat_material = 'Ti'
      case (24, 26, 28)
        wall_heat_material = 'SS'
      case (29)
        wall_heat_material = 'Cu'
      case (42)
        wall_heat_material = 'Mo'
      case (74)
        wall_heat_material = 'W'
      case default
        wall_heat_material = ' '
      end select
      return
      end function wall_heat_material

c======================================================================
c*** Material data of the elements (read_b2mod_wall) and their depth
c*** points as get_wall_data makes them (wall_depth_grid,
c*** NDEPTH_NML points, 41 if fewer than 2), but those of the run for the
c*** B2.5 elements with mixed layers (the sputtering models) as long as
c*** their thickness is that of the run
c======================================================================
      subroutine wall_heat_materials
      use b2mod_types
      use b2mod_wall
      use b2mod_b2plot_wall_heat
      implicit none
      integer e, nsave, nd, hd_linlog
      real (kind=R8) :: hd_ratio
      external wall_depth_grid, ipgeti, ipgetr
      if (wh_n.le.0) return
      if (allocated(matsurf_nzconstituents))
     .  deallocate(matsurf_nzconstituents, matsurf_nrelconstituents,
     .    matsurf_relconstituents)
      call read_b2mod_wall(ntargsp)
      nd = wall_heat_nd()
      hd_linlog = 1
      call ipgeti('heatdiff1D_linlog', hd_linlog)
      hd_ratio = 100.0_R8
      if (hd_linlog.eq.2) call ipgetr('heatdiff1D_ratio', hd_ratio)
      nsave = ndepth_nml
      ndepth_nml = nd
      do e = 1, wh_n
        if (nsave.ge.2) then
          if ((layer_depth(e).gt.0.0_R8 .or.
     .        layer_thickness(e).ne.0.0_R8) .and.
     .        target_depth(e,nd).eq.plate_thickness(e)) cycle
        end if
        call wall_depth_grid(e,hd_linlog,hd_ratio)
        target_depth(e,nd) = plate_thickness(e)
      end do
      ndepth_nml = nsave
      return
      contains
      integer function wall_heat_nd()
      wall_heat_nd = ndepth_nml
      if (wall_heat_nd.lt.2) wall_heat_nd = 41
      end function wall_heat_nd
      end subroutine wall_heat_materials

c======================================================================
c*** Loads of the elements (W/m2): plasma, radiation, neutrals, total;
c*** the electron part of the plasma energy flux; and the summary
c*** powers (W)
c======================================================================
      subroutine wall_heat_loads(ns)
      use b2mod_types
      use b2mod_subsys
      use b2mod_constants, only : pi
      use b2mod_wall
      use b2mod_b2plot, only : n_ewall, wall_heatflux
      use b2mod_b2plot_wall_heat
      use b2mod_b2plot_wall_loading, only : nadsrc, add_rad
      use b2us_data, only : mpg, geo, state
      implicit none
      integer, intent(in) :: ns
      integer e, n, nz, igrp, iFc, iCv, isgn
      real (kind=R8), allocatable :: ps(:), q(:), wt(:,:)
      real (kind=R8) :: a
      logical ex
      character*256 ufile
      external b2pwinp, b2pwrdsrc, b2pwrdwl, find_file,
     .  eirene_wall_field, wall_heat_init
      if (wh_loads) return
      call wall_heat_init(ns)
      call subini ('wall_heat_loads')
      n = wh_n
      wh_load = 0.0_R8
      wh_qe = 0.0_R8
      wh_sum = 0.0_R8
c*** radiation: wallrad (the B2.5 cells and param.dg)
      allocate(ps(mpg%nCi), q(n))
      call b2pwrdwl(n,r1,z1,r2,z2,q)
      wh_load(1:n,2) = q(1:n)
      call b2pwrdsrc(0,ps)
      wh_sum(1) = sum(ps)
      ufile = 'param.dg'
      call find_file(ufile,ex)
      if (ex) then
        call b2pwinp
        if (nadsrc.gt.0 .and. add_rad.gt.0.0_R8)
     .    wh_sum(6) = 1.0e6_R8*add_rad
      end if
      wh_sum(1) = wh_sum(1)+wh_sum(6)
c*** plasma, the electron energy flux apart
      do e = 1, n
        iFc = wh_face(e)
        iCv = max(mpg%fcCv(iFc,1),mpg%fcCv(iFc,2))
        isgn = merge(1,-1,mpg%fcCv(iFc,2).eq.iCv)
        wh_load(e,1) = wall_heatflux(e)
        wh_qe(e) = isgn*(state%dv%fhe(iFc,0)+state%dv%fhe(iFc,1))/
     .    geo%fcS(iFc)
      end do
c*** neutrals: the net energy load of EIRENE less the energy of the
c*** recycled ions (as walldep)
      if (n_ewall.gt.0) then
        allocate(wt(nwall,0:ns+64))
        call eirene_wall_field('ewldt',wt,nz,igrp,ns)
        if (nz.gt.0) wh_load(1:n,3) = wt(1:n,0)
        call eirene_wall_field('ewldrp',wt,nz,igrp,ns)
        if (nz.gt.0) wh_load(1:n,3) = wh_load(1:n,3)-wt(1:n,0)
        deallocate(wt)
      end if
c*** totals; the powers on the wall (toroidal areas)
      do e = 1, n
        wh_load(e,4) = wh_load(e,1)+wh_load(e,2)+wh_load(e,3)
        a = pi*(r1(e)+r2(e))*sqrt((r2(e)-r1(e))**2+(z2(e)-z1(e))**2)
        wh_sum(2) = wh_sum(2)+wh_load(e,2)*a
        wh_sum(3) = wh_sum(3)+wh_load(e,1)*a
        wh_sum(4) = wh_sum(4)+wh_load(e,3)*a
      end do
      deallocate(ps, q)
c*** plasma power into the grid through the core boundary
      call core_power(wh_sum(5))
      wh_loads = .true.
      call subend ()
      return
      contains

c the energy flux fht through the faces between a core cell and a guard
c cell, into the grid
      subroutine core_power(p)
      real (kind=R8), intent(out) :: p
      integer f, c1, c2
      p = 0.0_R8
      do f = 1, mpg%nFc
        c1 = mpg%fcCv(f,1)
        c2 = mpg%fcCv(f,2)
        if (c1.lt.1 .or. c2.lt.1) cycle
        if (c1.gt.mpg%nCi .and. c2.le.mpg%nCi) then
          if (mpg%cvReg(c2).eq.1)
     .      p = p+state%dv%fht(f,0)+state%dv%fht(f,1)
        else if (c2.gt.mpg%nCi .and. c1.le.mpg%nCi) then
          if (mpg%cvReg(c1).eq.1)
     .      p = p-state%dv%fht(f,0)-state%dv%fht(f,1)
        end if
      end do
      end subroutine core_power

      end subroutine wall_heat_loads

c======================================================================
c*** Planck radiance (W m-2 sr-1) of a black body at temperature t (K)
c*** between the wavelengths l1 and l2 (micrometres): 16 panels of
c*** 8-point Gauss-Legendre
c======================================================================
      function wall_heat_planck(t,l1,l2)
      use b2mod_types
#ifdef CONSTANTS_PROVIDED
      use b2mod_constants, only : c, KBolt, const_h
#else
      use b2mod_constants, only : c, KBolt
#endif
      implicit none
#     include "emissivity.constants"
      real (kind=R8), intent(in) :: t, l1, l2
      real (kind=R8) :: wall_heat_planck
      integer ip, k
      real (kind=R8) :: xg(8), wg(8), a, b, h, x, lam, s, arg
      data xg /-0.960289856497536_R8, -0.796666477413627_R8,
     .  -0.525532409916329_R8, -0.183434642495650_R8,
     .  0.183434642495650_R8, 0.525532409916329_R8,
     .  0.796666477413627_R8, 0.960289856497536_R8/
      data wg /0.101228536290376_R8, 0.222381034453374_R8,
     .  0.313706645877887_R8, 0.362683783378362_R8,
     .  0.362683783378362_R8, 0.313706645877887_R8,
     .  0.222381034453374_R8, 0.101228536290376_R8/
      wall_heat_planck = 0.0_R8
      if (t.le.0.0_R8 .or. l2.le.l1 .or. l1.le.0.0_R8) return
      a = l1*1.0e-6_R8
      b = l2*1.0e-6_R8
      h = (b-a)/16.0_R8
      s = 0.0_R8
      do ip = 1, 16
        do k = 1, 8
          x = a+h*(real(ip,R8)-0.5_R8+0.5_R8*xg(k))
          lam = x
          arg = const_h*c/(lam*KBolt*t)
          if (arg.lt.700.0_R8) s = s+0.5_R8*h*wg(k)*
     .      2.0_R8*const_h*c**2/lam**5/(exp(arg)-1.0_R8)
        end do
      end do
      wall_heat_planck = s
      return
      end function wall_heat_planck

c======================================================================
c*** Temperatures of the thermal walls for the options (stale results
c*** only): steady, or the load held for wh_hold seconds from wh_tstart
c*** then wh_cool seconds without load; one wall element at a time, the
c*** tiles of the elements with TILE_SECTORS > 0 in two dimensions
c======================================================================
      subroutine wall_heat_solve(ns)
      use b2mod_types
      use b2mod_subsys
      use b2mod_constants, only : pi
      use b2mod_wall
      use b2mod_b2plot_wall_heat
      use b2mod_b2cmfs, only : isymm
      use b2us_data, only : mpg, geo
      implicit none
      integer, intent(in) :: ns
      integer e, k, nd, nsave, nx, nfall, info, kh
      integer, allocatable :: kpk(:)
      real (kind=R8) :: q, torl, width, t0, rn, zn, br, bz, bphi, tp,
     .  tlen, depth, vz(4), vy(4), u, w, dt, em, rr, zz
      real (kind=R8), allocatable :: tp1(:), xg(:), qt(:), ql(:),
     .  qr(:), qz(:), t2(:,:), pw(:)
      real (kind=R8) :: wall_heat_planck, layer_emissivity
      integer tile_nx
      external wall_heat_planck, layer_emissivity, tile_nx,
     .  heatdiff1D, heatdiff1D_steady, tile_loads, tile_shape,
     .  tile2d_steady, tile2d_transient, wall_heat_loads, ipgetr
      if (.not.wh_stale) return
      call wall_heat_loads(ns)
      call subini ('wall_heat_solve')
      nd = ndepth_nml
      if (nd.lt.2) nd = 41
      nsave = ndepth_nml
      ndepth_nml = nd
      width = 1.0_R8
      call ipgetr('b2agmt_1d_width', width)
      nx = tile_nx()
      allocate(tp1(nd), xg(nx), qt(nx), ql(nd), qr(nd),
     .  qz(max(nx,nd)), t2(nx,nd), pw(5), kpk(1))
      wh_tsurf = 0.0_R8
      wh_tmean = 0.0_R8
      wh_ir = 0.0_R8
      wh_irmean = 0.0_R8
      wh_ttor = 0.0_R8
      wh_irtor = 0.0_R8
      wh_hist = 0.0_R8
      wh_parts = 0.0_R8
      wh_dir = 1.0_R8
      wh_upeak = 0.0_R8
      do e = 1, wh_n
        wh_emis(e) = nan()
        if (wh_class(e).ne.1) then
          wh_tsurf(e) = nan()
          wh_tmean(e) = nan()
          wh_ir(e) = nan()
          wh_irmean(e) = nan()
          wh_ttor(e,:) = nan()
          wh_irtor(e,:) = nan()
          wh_hist(e,:) = nan()
          wh_upeak(e) = nan()
          wh_parts(e,:) = 0.0_R8
          wh_parts(e,2) = wh_load(e,4)
          cycle
        end if
        q = wh_load(e,4)
        t0 = wh_tstart
        if (t0.le.0.0_R8) t0 = backplate_temp(e)
        em = matsurf_blackbody_emiss(e)
        if (layer_depth(e).gt.0.0_R8) em = layer_emissivity(e)
        wh_emis(e) = em
        if (tile_sectors(e).le.0) then
c*** one dimension: the depth profile
          tp1 = 0.0_R8
          if (wh_mode.eq.0) then
            call heatdiff1D_steady(e,ns,q,tp1,0)
            wh_hist(e,:) = tp1(1)
          else
            tp1 = t0
            wh_hist(e,1) = t0
            if (wh_hold.le.0.0_R8) call results1d
            dt = (wh_hold+wh_cool)/real(wh_nhist-1,R8)
            do kh = 2, wh_nhist
              call step1d(real(kh-2,R8)*dt, dt)
              wh_hist(e,kh) = tp1(1)
            end do
          end if
          if (wh_mode.eq.0 .or. wh_show.ne.0 .or. wh_cool.le.0.0_R8)
     .      call results1d
          wh_parts(e,2) = q
          wh_upeak(e) = 0.5_R8
        else
c*** tiles: the loads split over the tile, conduction in two dimensions
          if (isymm.eq.0) then
            torl = width
          else if (isymm.eq.1 .or. isymm.eq.2) then
            torl = pi*(r1(e)+r2(e))
          else
            torl = pi*(z1(e)+z2(e))
          end if
          call field_at(e,rn,zn,br,bz,bphi)
          call tile_loads(e,torl,rn,zn,br,bz,bphi,wh_qe(e),
     .      wh_load(e,1)-wh_qe(e),wh_load(e,2)+wh_load(e,3),wh_ti(e),
     .      wh_am(e),wh_zi(e),merge(wh_nsamp,0,wh_gyro.ne.0.and.
     .      wh_zi(e).gt.0.0_R8.and.wh_ti(e).gt.0.0_R8),nx,xg,qt,ql,qr,
     .      pw,nfall,info)
          call tile_shape(e,torl,vz,vy,tp,tlen,depth)
          wh_parts(e,1:4) = pw(1:4)/tp
          wh_dir(e) = direction(rn,zn,br,bz,bphi)
          t2 = 0.0_R8
          if (wh_mode.eq.0) then
            call tile2d_steady(e,ns,nx,xg,qt,ql,qr,t2,0)
            wh_hist(e,:) = maxval(t2(:,1))
          else
            t2 = t0
            wh_hist(e,1) = t0
            if (wh_hold.le.0.0_R8) call tile_results
            dt = (wh_hold+wh_cool)/real(wh_nhist-1,R8)
            do kh = 2, wh_nhist
              call step2d(real(kh-2,R8)*dt, dt)
              wh_hist(e,kh) = maxval(t2(:,1))
            end do
          end if
          if (wh_mode.eq.0 .or. wh_show.ne.0 .or. wh_cool.le.0.0_R8)
     .      call tile_results
        end if
        wh_ir(e) = em*wall_heat_planck(wh_tsurf(e),wh_lam1,wh_lam2)
        do k = 1, wh_ntor
          wh_irtor(e,k) = em*wall_heat_planck(wh_ttor(e,k),wh_lam1,
     .      wh_lam2)
        end do
        if (tile_sectors(e).le.0) wh_irmean(e) = wh_ir(e)
      end do
      deallocate(tp1, xg, qt, ql, qr, qz, t2, pw, kpk)
      ndepth_nml = nsave
      wh_stale = .false.
      call subend ()
      return
      contains

      real (kind=R8) function nan()
      use, intrinsic :: ieee_arithmetic
      nan = ieee_value(1.0_R8, ieee_quiet_nan)
      end function nan

c the 1D transient from time ta over dt: the load until wh_hold, none
c after (the part of the step before wh_hold with the load)
      subroutine step1d(ta,dt)
      real (kind=R8), intent(in) :: ta, dt
      real (kind=R8) :: tb, t1
      tb = ta+dt
      t1 = min(tb, max(ta, wh_hold))
      if (t1.gt.ta) then
        call heatdiff1D(e,ns,q,t1-ta,tp1,0)
        if (t1.eq.wh_hold .and. wh_show.eq.0) call results1d
      end if
      if (tb.gt.t1) call heatdiff1D(e,ns,0.0_R8,tb-t1,tp1,0)
      end subroutine step1d

      subroutine results1d
      wh_tsurf(e) = tp1(1)
      wh_tmean(e) = tp1(1)
      wh_ttor(e,:) = tp1(1)
      end subroutine results1d

      subroutine step2d(ta,dt)
      real (kind=R8), intent(in) :: ta, dt
      real (kind=R8) :: tb, t1
      tb = ta+dt
      t1 = min(tb, max(ta, wh_hold))
      if (t1.gt.ta) then
        call tile2d_transient(e,ns,nx,xg,qt,ql,qr,t1-ta,t2,0)
        if (t1.eq.wh_hold .and. wh_show.eq.0) call tile_results
      end if
      qz = 0.0_R8
      if (tb.gt.t1) call tile2d_transient(e,ns,nx,xg,qz(1:nx),
     .  qz(1:nd),qz(1:nd),tb-t1,t2,0)
      end subroutine step2d

c results of the tile: hottest point of the top, the means of the
c temperature and of the IR radiance over the top (by the node widths),
c the period sampled at wh_ntor positions (the top along it, the gap:
c the leading corner of the next tile)
      subroutine tile_results
      integer ii, ip
      real (kind=R8) :: sw, st, si, xx, ff
      ip = maxloc(t2(:,1),1)
      wh_tsurf(e) = t2(ip,1)
      sw = 0.0_R8
      st = 0.0_R8
      si = 0.0_R8
      do ii = 1, nx
        if (ii.eq.1) then
          w = 0.5_R8*(xg(2)-xg(1))
        else if (ii.eq.nx) then
          w = 0.5_R8*(xg(nx)-xg(nx-1))
        else
          w = 0.5_R8*(xg(ii+1)-xg(ii-1))
        end if
        sw = sw+w
        st = st+w*t2(ii,1)
        si = si+w*em*wall_heat_planck(t2(ii,1),wh_lam1,wh_lam2)
      end do
      wh_tmean(e) = st/sw
      wh_irmean(e) = si/sw
      wh_upeak(e) = xg(ip)*cos(tile_tilt(e)*pi/180.0_R8)/tp
      do k = 1, wh_ntor
        u = (real(k,R8)-0.5_R8)/real(wh_ntor,R8)
        xx = u*tp/cos(tile_tilt(e)*pi/180.0_R8)
        if (xx.gt.xg(nx)) then
          wh_ttor(e,k) = t2(1,1)
          cycle
        end if
        do ii = 1, nx-1
          if (xg(ii+1).ge.xx) exit
        end do
        ii = min(ii,nx-1)
        ff = (xx-xg(ii))/max(xg(ii+1)-xg(ii),1.0e-300_R8)
        wh_ttor(e,k) = t2(ii,1)+ff*(t2(ii+1,1)-t2(ii,1))
      end do
      end subroutine tile_results

c normal of element ee into the plasma and the field at its face (R,
c phi anticlockwise seen from above, Z); no field off the B2.5 faces
      subroutine field_at(ee,rn,zn,br,bz,bphi)
      integer, intent(in) :: ee
      real (kind=R8), intent(out) :: rn, zn, br, bz, bphi
      integer iFc, iCv
      real (kind=R8) :: el
      el = sqrt((r2(ee)-r1(ee))**2+(z2(ee)-z1(ee))**2)
      rn = (z2(ee)-z1(ee))/max(el,1.0e-300_R8)
      zn = -(r2(ee)-r1(ee))/max(el,1.0e-300_R8)
      br = 0.0_R8
      bz = 0.0_R8
      bphi = 1.0_R8
      iFc = wh_face(ee)
      if (iFc.le.0) return
      iCv = min(mpg%fcCv(iFc,1),mpg%fcCv(iFc,2))
      rr = geo%cvX(iCv)-0.5_R8*(r1(ee)+r2(ee))
      zz = geo%cvY(iCv)-0.5_R8*(z1(ee)+z2(ee))
      if (rr*rn+zz*zn.lt.0.0_R8) then
        rn = -rn
        zn = -zn
      end if
      br = geo%fcEb(iFc,0)
      bz = geo%fcEb(iFc,1)
      bphi = -geo%fcEb(iFc,2)
      end subroutine field_at

c toroidal direction (+1 anticlockwise seen from above) of the motion
c along the field into the element
      real (kind=R8) function direction(rn,zn,br,bz,bphi)
      real (kind=R8), intent(in) :: rn, zn, br, bz, bphi
      real (kind=R8) :: bn
      bn = br*rn+bz*zn
      direction = sign(1.0_R8,-sign(1.0_R8,bn)*bphi)
      end function direction

      end subroutine wall_heat_solve

c======================================================================
c*** The options and the element data in the file fname (wall_heat_read
c*** reads it back), and after a computation the summary: a title line,
c*** the options, the elements, one line each (index, EIRENE surface,
c*** its type, class, material, thickness (m), backplate temperature
c*** (K), contact conductance (W m-2 K-1, negative: cond_coef),
c*** inertial cooling (0/1), tile sectors, tilt (deg), gap (m)), then
c*** summary lines
c======================================================================
      subroutine wall_heat_write(fname,ns)
      use b2mod_types
      use b2mod_wall
      use b2mod_b2plot_wall_heat
      implicit none
      character*(*), intent(in) :: fname
      integer, intent(in) :: ns
      integer e, lu, ip
      real (kind=R8) :: tp
      external wall_heat_init
      parameter (lu = 96)
      call wall_heat_init(ns)
      if (wh_loads) wh_sum(7) = thermal()
      open(lu,file=trim(fname),status='replace',action='write')
      write(lu,'(a)') 'b2plot wall heat 1'
      write(lu,'(a)') 'mode show hold tstart cool lambda1 lambda2 '//
     .  'gyro nsamp'
      write(lu,'(2i3,1p,5e16.8,i3,i9)') wh_mode, wh_show, wh_hold,
     .  wh_tstart, wh_cool, wh_lam1, wh_lam2, wh_gyro, wh_nsamp
      write(lu,'(a,i8)') 'elements', wh_n
      write(lu,'(a)') 'i surface type class material thickness '//
     .  'tback conductance inertial sectors tilt gap'
      do e = 1, wh_n
        write(lu,'(i6,i6,i4,i3,1x,a6,1p,3e16.8,i3,i7,2e16.8)') e,
     .    wh_srf(e), wh_kind(e), wh_class(e),
     .    merge(bulk_material_name(e),'none  ',
     .      len_trim(bulk_material_name(e)).gt.0),
     .    plate_thickness(e), backplate_temp(e),
     .    backplate_conductance(e), merge(1,0,inertial_cooling(e)),
     .    tile_sectors(e), tile_tilt(e), tile_gap(e)
      end do
      if (wh_loads) then
        write(lu,'(a)') 'summary radiation_emitted '//
     .    'radiation_wall plasma_wall neutrals_wall core_input '//
     .    'param_dg computed_walls'
        write(lu,'(1p,7e18.10)') wh_sum
      end if
      if (.not.wh_stale) then
        ip = maxloc(wh_tsurf,1,mask=wh_class.eq.1)
        tp = 0.0_R8
        if (ip.gt.0) tp = wh_tsurf(ip)
        write(lu,'(a)') 'peak temperature element position'
        write(lu,'(1p,e18.10,i8,e18.10)') tp, ip,
     .    merge(wh_upeak(max(ip,1)),0.0_R8,ip.gt.0)
      end if
      close(lu)
      return
      contains

c power (W) on the computed elements (class 1, by the classes now), on
c their toroidal areas
      real (kind=R8) function thermal()
      use b2mod_constants, only : pi
      integer k
      real (kind=R8) :: a
      thermal = 0.0_R8
      do k = 1, wh_n
        if (wh_class(k).ne.1) cycle
        a = pi*(r1(k)+r2(k))*sqrt((r2(k)-r1(k))**2+(z2(k)-z1(k))**2)
        thermal = thermal+wh_load(k,4)*a
      end do
      end function thermal

      end subroutine wall_heat_write

c======================================================================
c*** Options and element data from the file fname (as wall_heat_write
c*** writes it); the results become stale, the materials are read again
c*** when they changed
c======================================================================
      subroutine wall_heat_read(fname,ns)
      use b2mod_types
      use b2mod_wall
      use b2mod_b2plot_wall_heat
      implicit none
      character*(*), intent(in) :: fname
      integer, intent(in) :: ns
      integer e, lu, ios, n, i, isrf, ik, icl, inr, isec
      real (kind=R8) :: th, tb, hc, ti, gp
      character*6 mat
      character*256 line
      logical changed
      external wall_heat_init, wall_heat_materials, xertst
      parameter (lu = 96)
      call wall_heat_init(ns)
      open(lu,file=trim(fname),status='old',action='read',iostat=ios)
      if (ios.ne.0) then
        write(*,*) 'wall heat: cannot read ',trim(fname)
        return
      end if
      read(lu,'(a)') line
      read(lu,'(a)') line
      read(lu,*,iostat=ios) wh_mode, wh_show, wh_hold, wh_tstart,
     .  wh_cool, wh_lam1, wh_lam2, wh_gyro, wh_nsamp
      call xertst(ios.eq.0,'wall heat: faulty options line')
      read(lu,'(a)') line
      read(line(9:),*) n
      call xertst(n.eq.wh_n,'wall heat: wrong number of elements')
      read(lu,'(a)') line
      changed = .false.
      do i = 1, n
        read(lu,*,iostat=ios) e, isrf, ik, icl, mat, th, tb, hc, inr,
     .    isec, ti, gp
        call xertst(ios.eq.0 .and. e.ge.1 .and. e.le.wh_n,
     .    'wall heat: faulty element line')
        if (mat.eq.'none') mat = ' '
        if (mat.ne.bulk_material_name(e)) changed = .true.
        bulk_material_name(e) = mat
        surface_material_name(e) = mat
        plate_thickness(e) = th
        backplate_temp(e) = tb
        backplate_conductance(e) = hc
        inertial_cooling(e) = inr.ne.0
        tile_sectors(e) = isec
        tile_tilt(e) = ti
        tile_gap(e) = gp
        wh_class(e) = merge(1, 0, len_trim(mat).gt.0)
      end do
      close(lu)
      call wall_heat_materials
      if (changed) write(*,*) 'wall heat: material data read again'
      wh_stale = .true.
      return
      end subroutine wall_heat_read

c======================================================================
c*** The wall heat quantity key on the elements: w(1:wh_n,0:nz-1) with
c*** the texts of its columns
c======================================================================
      subroutine wall_heat_field(key,ns,w,nw,mz,nz,text)
      use b2mod_types
      use b2mod_wall, only : tile_sectors
      use b2mod_b2plot_wall_heat
      implicit none
      character*(*), intent(in) :: key
      integer, intent(in) :: ns, nw, mz
      real (kind=R8), intent(out) :: w(nw,0:mz-1)
      integer, intent(out) :: nz
      character*(*), intent(out) :: text(0:mz-1)
      integer k, n
      external wall_heat_loads, wall_heat_solve
      nz = 1
      text(0) = ' '
      select case (key)
      case ('wthload','wthlpl','wthlrad','wthlneu','wthclass')
        call wall_heat_loads(ns)
      case default
        call wall_heat_solve(ns)
      end select
      n = wh_n
      w = 0.0_R8
      select case (key)
      case ('wthload')
        w(1:n,0) = wh_load(1:n,4)
      case ('wthlpl')
        w(1:n,0) = wh_load(1:n,1)
      case ('wthlrad')
        w(1:n,0) = wh_load(1:n,2)
      case ('wthlneu')
        w(1:n,0) = wh_load(1:n,3)
      case ('wthclass')
        w(1:n,0) = real(wh_class(1:n),R8)
      case ('wthsurf')
        w(1:n,0) = wh_tsurf(1:n)
      case ('wthmean')
        w(1:n,0) = wh_tmean(1:n)
      case ('wthir')
        w(1:n,0) = wh_ir(1:n)
      case ('wthirmn')
        w(1:n,0) = wh_irmean(1:n)
      case ('wthdir')
        w(1:n,0) = wh_dir(1:n)
      case ('wthupk')
        w(1:n,0) = wh_upeak(1:n)
      case ('wthsect')
        w(1:n,0) = real(tile_sectors(1:n),R8)
      case ('wthemis')
        w(1:n,0) = wh_emis(1:n)
      case ('wthtor','wthirtor')
        nz = min(wh_ntor,mz)
        do k = 1, nz
          if (key.eq.'wthtor') then
            w(1:n,k-1) = wh_ttor(1:n,k)
          else
            w(1:n,k-1) = wh_irtor(1:n,k)
          end if
          write(text(k-1),'(f6.4)') (real(k,R8)-0.5_R8)/real(wh_ntor,R8)
        end do
      case ('wthhist')
        nz = min(wh_nhist,mz)
        do k = 1, nz
          w(1:n,k-1) = wh_hist(1:n,k)
          write(text(k-1),'(1p,e10.3)') real(k-1,R8)*
     .      merge(wh_hold+wh_cool,0.0_R8,wh_mode.ne.0)/
     .      real(wh_nhist-1,R8)
        end do
      case ('wthparts')
        nz = min(4,mz)
        w(1:n,0:nz-1) = wh_parts(1:n,1:nz)
        text(0) = ' leading side'
        text(1) = ' top'
        text(2) = ' trailing side'
        text(3) = ' floor of the gap'
      end select
      return
      end subroutine wall_heat_field
