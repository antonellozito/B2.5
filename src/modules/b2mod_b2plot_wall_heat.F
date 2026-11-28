      module b2mod_b2plot_wall_heat
c Wall heat of b2plot (wall_heat.F): the plate temperatures of the
c wall elements under the loads of the final state, their options and
c their results.
      use b2mod_types
      implicit none

c positions along a tile period (the along-tile labels), times of the
c history
      integer wh_ntor, wh_nhist
      parameter (wh_ntor=64, wh_nhist=21)

c options: mode 0 steady, 1 the load held for hold seconds from the
c temperature tstart (300 K; 0: the backplate temperature), then a
c cool-down of cool seconds without load; show 0 the temperatures at
c the end of the load, 1 at the end of the cool-down; the IR band
c lambda1 .. lambda2 (micrometres); gyro 1: the ions of the tiles on
c their orbits (nsamp orbits per element), 0 on the field lines
      integer, save :: wh_mode = 0, wh_show = 0, wh_gyro = 1,
     .  wh_nsamp = 16384
      real (kind=R8), save :: wh_hold = 5.0_R8, wh_tstart = 300.0_R8,
     .  wh_cool = 0.0_R8, wh_lam1 = 3.0_R8, wh_lam2 = 5.0_R8

c elements (the B2.5 wall elements): n (0: not set up), wall namelist
c of the run found; their EIRENE surface and its type (ILIIN; 1 for an
c element without one), class (1 computed: with a material, 0 not)
      integer, save :: wh_n = 0
      logical, save :: wh_namelist = .false.
      integer, allocatable, save :: wh_srf(:), wh_kind(:), wh_class(:)
c B2.5 face of the element (0 none)
      integer, allocatable, save :: wh_face(:)

c loads (W/m2): plasma, radiation, neutrals, total; plasma split for
c the tiles: electrons along the field; ion temperature (eV), mass
c (proton masses) and charge of the ions at the face
      real (kind=R8), allocatable, save :: wh_load(:,:), wh_qe(:),
     .  wh_ti(:), wh_am(:), wh_zi(:)
      logical, save :: wh_loads = .false.

c results (stale: options or elements changed since): surface
c temperature (the hottest point of a tile), mean over the top, IR
c radiance (W m-2 sr-1) of the hottest point and mean over the top,
c along the tile period (temperature and
c radiance), history of the hottest surface temperature, parts of the
c tile loads (W/m2 of the element: leading side, top, trailing side,
c floor of the gap), toroidal direction of the tile coordinate (+1
c anticlockwise seen from above), position of the hottest point along
c the period (0 .. 1), emissivity of the surface
      logical, save :: wh_stale = .true.
      real (kind=R8), allocatable, save :: wh_tsurf(:), wh_tmean(:),
     .  wh_ir(:), wh_irmean(:), wh_ttor(:,:),
     .  wh_irtor(:,:), wh_hist(:,:), wh_parts(:,:), wh_dir(:),
     .  wh_upeak(:), wh_emis(:)

c summary (W): radiation emitted (the B2.5 cells and param.dg), on the
c wall; plasma power on the wall; neutral power on the wall (net);
c plasma power into the grid through the core boundary; the additional
c core radiation (param.dg); the total power on the computed elements
c (set by wall_heat_write)
      real (kind=R8), save :: wh_sum(7) = 0.0_R8

      contains

      subroutine alloc_b2mod_b2plot_wall_heat(n)
      integer, intent(in) :: n
      call dealloc_b2mod_b2plot_wall_heat
      allocate(wh_srf(n), wh_kind(n), wh_class(n),
     .  wh_face(n), wh_load(n,4), wh_qe(n), wh_ti(n),
     .  wh_am(n), wh_zi(n), wh_tsurf(n), wh_tmean(n), wh_ir(n),
     .  wh_irmean(n), wh_ttor(n,wh_ntor),
     .  wh_irtor(n,wh_ntor), wh_hist(n,wh_nhist), wh_parts(n,4),
     .  wh_dir(n), wh_upeak(n), wh_emis(n))
      wh_srf = 0
      wh_kind = 1
      wh_class = 0
      wh_face = 0
      wh_load = 0.0_R8
      wh_qe = 0.0_R8
      wh_ti = 0.0_R8
      wh_am = 0.0_R8
      wh_zi = 0.0_R8
      wh_n = n
      wh_loads = .false.
      wh_stale = .true.
      return
      end subroutine alloc_b2mod_b2plot_wall_heat

      subroutine dealloc_b2mod_b2plot_wall_heat
      if (.not.allocated(wh_srf)) return
      deallocate(wh_srf, wh_kind, wh_class, wh_face,
     .  wh_load, wh_qe, wh_ti, wh_am, wh_zi, wh_tsurf, wh_tmean,
     .  wh_ir, wh_irmean, wh_ttor, wh_irtor, wh_hist,
     .  wh_parts, wh_dir, wh_upeak, wh_emis)
      wh_n = 0
      return
      end subroutine dealloc_b2mod_b2plot_wall_heat

      end module b2mod_b2plot_wall_heat
