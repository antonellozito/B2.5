c GUI data commands guigeom, guifield, guiefld, guivect, guievect,
c guifgeom, guiface and guitface: raw grid, overlays, fields, face
c arrays and target faces for solpsviewer (inactive without)

c Grid, X-points, overlays and EIRENE mesh (GEOMETRY, OVERLAY, TRIMESH)
      subroutine gui_send_geometry
      use b2mod_types
      use b2us_data
      use b2mod_b2plot
      use b2mod_graphics
      use b2mod_b2plot_py
#ifdef B25_EIRENE
      use eirmod_ctrig
#endif
      implicit none
      integer, allocatable :: cells(:), cnv(:), vl(:), creg(:),
     . cix(:), ciy(:)
      real (kind=R4), allocatable :: buf(:)
      real (kind=R4) :: gwin(4)
      real (kind=R8) :: psisep
      integer :: iCv, k, ncell, nlist, ityp
      logical :: ylog, drawn
      external gui_cell_polygon, pltvessel, pltsptrix, pltoutline,
     . gui_send_structure, gui_send_psimap

      if (.not.b2py_active) return
      ncell = count(mpg%cvReg(1:mpg%nCv).ne.0)
      allocate(cells(ncell), cnv(ncell), creg(ncell), cix(ncell),
     . ciy(ncell))
      allocate(vl(sum(max(mpg%cvFcP(1:mpg%nCv,2),2))+1))
      allocate(buf(max(mpg%nVx,ncell)))
      k = 0
      nlist = 0
      do iCv = 1, mpg%nCv
        if (mpg%cvReg(iCv).eq.0) cycle
        k = k+1
        cells(k) = iCv
        call gui_cell_polygon(iCv,cnv(k),vl(nlist+1))
        nlist = nlist+cnv(k)
        creg(k) = mpg%cvReg(iCv)
        cix(k) = -1
        ciy(k) = -1
        if (mpg%isClassicalGrid.eq.1.and.allocated(cvIx)) then
          cix(k) = cvIx(iCv)
          ciy(k) = cvIy(iCv)
        end if
      end do
      psisep = 0.0_R8
      if (mpg%iFssep.gt.0) psisep = geo%fsPsi(mpg%iFssep)

      call b2py_begin(70)
      call b2py_put_i4(mpg%nCv)
      call b2py_put_i4(mpg%nVx)
      call b2py_put_i4(mpg%isClassicalGrid)
      buf(1:mpg%nVx) = real(geo%vxX(1:mpg%nVx),R4)
      call b2py_put_r4v(mpg%nVx,buf)
      buf(1:mpg%nVx) = real(geo%vxY(1:mpg%nVx),R4)
      call b2py_put_r4v(mpg%nVx,buf)
c Normalised poloidal flux as in the psi profiles of b2plot (fy.F)
      call b2py_put_i4(merge(1,0,psisep.ne.0.0_R8))
      buf(1:mpg%nVx) = 0.0_R4
      if (psisep.ne.0.0_R8) buf(1:mpg%nVx) =
     . real(geo%vxFpsi(1:mpg%nVx)/psisep,R4)
      call b2py_put_r4v(mpg%nVx,buf)
      call b2py_put_i4(ncell)
      call b2py_put_i4v(ncell,cells)
      call b2py_put_i4v(ncell,cnv)
      call b2py_put_i4(nlist)
      call b2py_put_i4v(nlist,vl)
      buf(1:ncell) = real(geo%cvX(cells),R4)
      call b2py_put_r4v(ncell,buf)
      buf(1:ncell) = real(geo%cvY(cells),R4)
      call b2py_put_r4v(ncell,buf)
      call b2py_put_i4v(ncell,creg)
      call b2py_put_i4v(ncell,cix)
      call b2py_put_i4v(ncell,ciy)
      call b2py_put_i4(mpg%nXpt)
      do k = 1, mpg%nXpt
        call b2py_put_r4(real(geo%vxX(mpg%Xpt(k)),R4))
        call b2py_put_r4(real(geo%vxY(mpg%Xpt(k)),R4))
      end do
      call b2py_end

c Overlays drawn by the b2plot routines, without the window clipping
      gwin = (/ xlo, xhi, ylo, yhi /)
      ylog = logy
      ityp = typeofplot
      drawn = b2py_drawn
      xlo = -1.0e30_R4
      xhi = 1.0e30_R4
      ylo = -1.0e30_R4
      yhi = 1.0e30_R4
      logy = .false.
      typeofplot = 1
      call gui_overlay_begin(1,'Device structure')
      call pltvessel
      call gui_overlay_end
      call gui_overlay_begin(2,'Separatrices')
      call pltsptrix(.true.)
      call gui_overlay_end
      call gui_overlay_begin(3,'Grid boundary')
      call pltoutline(.true.)
      call gui_overlay_end
      call gui_send_structure
      call gui_send_wall
      call gui_send_chords
      call gui_send_targets
      xlo = gwin(1)
      xhi = gwin(2)
      ylo = gwin(3)
      yhi = gwin(4)
      logy = ylog
      typeofplot = ityp
      b2py_drawn = drawn

      call gui_send_psimap
#ifdef B25_EIRENE
      if (ntrii.gt.0.and.allocated(xtrian)) then
        deallocate(buf)
        allocate(buf(nrknot))
        call b2py_begin(73)
        call b2py_put_i4(nrknot)
        buf(1:nrknot) = real(xtrian(1:nrknot),R4)
        call b2py_put_r4v(nrknot,buf)
        buf(1:nrknot) = real(ytrian(1:nrknot),R4)
        call b2py_put_r4v(nrknot,buf)
        call b2py_put_i4(ntrii)
        call b2py_put_i4v(3*ntrii,necke)
        call b2py_end
      end if
#endif
      call b2py_flush
      deallocate(cells, cnv, creg, cix, ciy, vl, buf)
      return
      end subroutine gui_send_geometry

c Vertices of cell iCv in boundary order, chained along its faces
      subroutine gui_cell_polygon(iCv,nv,vl)
      use b2us_data
      implicit none
      integer, intent(in) :: iCv
      integer, intent(out) :: nv, vl(*)
      integer :: nf, i, j, iFc, inext
      logical :: used(mpg%cvFcP(iCv,2)), found

      nf = mpg%cvFcP(iCv,2)
      nv = 0
      if (nf.lt.1) return
      iFc = mpg%cvFc(mpg%cvFcP(iCv,1))
      vl(1) = mpg%fcVx(iFc,1)
      vl(2) = mpg%fcVx(iFc,2)
      nv = 2
      used = .false.
      used(1) = .true.
      do j = 2, nf
        found = .false.
        do i = 2, nf
          if (used(i)) cycle
          iFc = mpg%cvFc(mpg%cvFcP(iCv,1)+i-1)
          if (mpg%fcVx(iFc,1).eq.vl(nv)) then
            inext = mpg%fcVx(iFc,2)
          else if (mpg%fcVx(iFc,2).eq.vl(nv)) then
            inext = mpg%fcVx(iFc,1)
          else
            cycle
          end if
          used(i) = .true.
          found = .true.
          if (inext.ne.vl(1)) then
            nv = nv+1
            vl(nv) = inext
          end if
          exit
        end do
        if (.not.found) exit
      end do
      return
      end subroutine gui_cell_polygon

c Top matrix stack field with its values at the vertices (FIELD)
      subroutine gui_send_field
      use b2mod_types
      use b2us_data
      use b2mod_b2plot
      use b2mod_b2plot_py
      implicit none
      real (kind=R8), allocatable :: fvx(:)
      real (kind=R4), allocatable :: buf(:)
      integer :: iz, nz
      external intvertex

      if (.not.b2py_active.or.iwrk.lt.1) return
      nz = ndim(2,iwrk)
      allocate(fvx(mpg%nVx), buf(max(mpg%nCv,mpg%nVx)))
      call b2py_begin(74)
      call b2py_put_str(graphlabel(iwrk))
      call b2py_put_i4(1)
      call b2py_put_i4(mpg%nCv)
      call b2py_put_i4(nz)
      do iz = 0, nz-1
        call b2py_put_str(textwk(iz,iwrk))
      end do
      do iz = 0, nz-1
        buf(1:mpg%nCv) = clip4(
     .   work(1:mpg%nCv,iz,iwrk))
        call b2py_put_r4v(mpg%nCv,buf)
      end do
      call b2py_put_i4(mpg%nVx)
      do iz = 0, nz-1
        call intvertex(mpg%nCv,mpg%nVx,mpg,geo%vxVol,work(1,iz,iwrk),
     .   fvx)
        buf(1:mpg%nVx) = clip4(fvx)
        call b2py_put_r4v(mpg%nVx,buf)
      end do
      call b2py_end
      call b2py_flush
      deallocate(fvx, buf)
      return
      end subroutine gui_send_field

c Top EIRENE stack field on the triangles (FIELD)
      subroutine gui_send_efield
      use b2mod_types
      use b2mod_b2plot
      use b2mod_b2plot_py
      implicit none
#ifdef B25_EIRENE
      real (kind=R4), allocatable :: buf(:)
      integer :: iz, n, nz

      if (.not.b2py_active.or.iewrk.lt.1) return
      n = nedim(1,iewrk)
      nz = nedim(2,iewrk)
      allocate(buf(n))
      call b2py_begin(74)
      call b2py_put_str(eirene_label(iewrk))
      call b2py_put_i4(2)
      call b2py_put_i4(n)
      call b2py_put_i4(nz)
      do iz = 0, nz-1
        call b2py_put_str(textewk(iz,iewrk))
      end do
      do iz = 0, nz-1
        buf(1:n) = clip4(
     .   eirene_stack(1:n,iz,iewrk))
        call b2py_put_r4v(n,buf)
      end do
      call b2py_put_i4(0)
      call b2py_end
      call b2py_flush
      deallocate(buf)
#endif
      return
      end subroutine gui_send_efield

c Top two matrix stack fields (poloidal below, radial on top) as an
c (R,Z) vector at the cell centres and at the vertices (VECTOR)
      subroutine gui_send_vector
      use b2mod_types
      use b2us_data
      use b2mod_b2plot
      use b2mod_b2plot_py
      implicit none
      real (kind=R8), allocatable :: vr(:,:), vz(:,:), fvx(:)
      real (kind=R4), allocatable :: buf(:)
      integer :: iCv, iz, nz, ip, ir
      external arrow_rz, intvertex

      if (.not.b2py_active.or.iwrk.lt.2) return
      ip = iwrk-1
      ir = iwrk
      nz = min(ndim(2,ip),ndim(2,ir))
      allocate(vr(mpg%nCv,0:nz-1), vz(mpg%nCv,0:nz-1), fvx(mpg%nVx))
      allocate(buf(max(mpg%nCv,mpg%nVx)))
      vr = 0.0_R8
      vz = 0.0_R8
      do iz = 0, nz-1
        do iCv = 1, mpg%nCi
          call arrow_rz(iCv,work(iCv,iz,ip),work(iCv,iz,ir),
     .     vr(iCv,iz),vz(iCv,iz))
        end do
      end do
      call b2py_begin(75)
      call b2py_put_str(graphlabel(ip))
      call b2py_put_str(graphlabel(ir))
      call b2py_put_i4(1)
      call b2py_put_i4(mpg%nCv)
      call b2py_put_i4(nz)
      do iz = 0, nz-1
        call b2py_put_str(textwk(iz,ip))
      end do
      do iz = 0, nz-1
        buf(1:mpg%nCv) = clip4(
     .   vr(:,iz))
        call b2py_put_r4v(mpg%nCv,buf)
      end do
      do iz = 0, nz-1
        buf(1:mpg%nCv) = clip4(
     .   vz(:,iz))
        call b2py_put_r4v(mpg%nCv,buf)
      end do
      call b2py_put_i4(mpg%nVx)
      do iz = 0, nz-1
        call intvertex(mpg%nCv,mpg%nVx,mpg,geo%vxVol,vr(1,iz),fvx)
        buf(1:mpg%nVx) = clip4(fvx)
        call b2py_put_r4v(mpg%nVx,buf)
      end do
      do iz = 0, nz-1
        call intvertex(mpg%nCv,mpg%nVx,mpg,geo%vxVol,vz(1,iz),fvx)
        buf(1:mpg%nVx) = clip4(fvx)
        call b2py_put_r4v(mpg%nVx,buf)
      end do
      call b2py_end
      call b2py_flush
      deallocate(vr, vz, fvx, buf)
      return
      end subroutine gui_send_vector

c Top two EIRENE stack fields (R component below, Z on top) at the
c triangle centroids, as plot_trig_arrows draws them (VECTOR)
      subroutine gui_send_evector
      use b2mod_types
      use b2mod_b2plot
      use b2mod_b2plot_py
      implicit none
#ifdef B25_EIRENE
      real (kind=R4), allocatable :: buf(:)
      integer :: iz, n, nz, ip, ir

      if (.not.b2py_active.or.iewrk.lt.2) return
      ip = iewrk-1
      ir = iewrk
      n = nedim(1,ip)
      nz = min(nedim(2,ip),nedim(2,ir))
      allocate(buf(n))
      call b2py_begin(75)
      call b2py_put_str(eirene_label(ip))
      call b2py_put_str(eirene_label(ir))
      call b2py_put_i4(2)
      call b2py_put_i4(n)
      call b2py_put_i4(nz)
      do iz = 0, nz-1
        call b2py_put_str(textewk(iz,ip))
      end do
      do iz = 0, nz-1
        buf(1:n) = clip4(
     .   eirene_stack(1:n,iz,ip))
        call b2py_put_r4v(n,buf)
      end do
      do iz = 0, nz-1
        buf(1:n) = clip4(
     .   eirene_stack(1:n,iz,ir))
        call b2py_put_r4v(n,buf)
      end do
      call b2py_put_i4(0)
      call b2py_end
      call b2py_flush
      deallocate(buf)
#endif
      return
      end subroutine gui_send_evector

c Open a text input file found by find_file (ok false if absent)
      subroutine gui_open_text(name,iu,ok)
      implicit none
      character*(*), intent(in) :: name
      integer, intent(out) :: iu
      logical, intent(out) :: ok
      character*256 filename
      integer ios
#ifdef LEGACYCOMP
      integer newunit
      external newunit
#endif
      external find_file

      filename = name
      call find_file(filename,ok)
      if (.not.ok) return
#ifndef LEGACYCOMP
      open(newunit=iu,file=trim(filename),status='old',action='read',
     . iostat=ios)
#else
      iu = newunit()
      open(unit=iu,file=trim(filename),status='old',action='read',
     . iostat=ios)
#endif
      ok = ios.eq.0
      return
      end subroutine gui_open_text

c Skip lines of unit iu up to and including the first containing key
      subroutine gui_skip_to(iu,key,ios)
      implicit none
      integer, intent(in) :: iu
      character*(*), intent(in) :: key
      integer, intent(out) :: ios
      character*256 line

      ios = 0
      do while (ios.eq.0)
        read(iu,'(a)',iostat=ios) line
        if (ios.eq.0.and.index(line,key).gt.0) return
      end do
      return
      end subroutine gui_skip_to

c Device structure from structure.dat (one polyline per structure) as
c the overlay of role 4; nothing if the file is absent
      subroutine gui_send_structure
      use b2mod_types
      use b2mod_b2plot_py
      implicit none
      real (kind=R4), allocatable :: x(:), y(:)
      integer :: iu, ios, nstr, nel, n, i, k
      logical :: ok
      external gui_open_text, gui_skip_to

      call gui_open_text('structure.dat',iu,ok)
      if (.not.ok) return
      read(iu,*,iostat=ios) nstr
      if (ios.eq.0) call gui_skip_to(iu,'$structures',ios)
      if (ios.ne.0) then
        call b2py_message(2,'structure.dat: no $structures section')
        close(iu)
        return
      end if
      call gui_overlay_begin(4,'Device structure')
      do k = 1, nstr
        call gui_skip_to(iu,'Structure',ios)
        if (ios.eq.0) read(iu,*,iostat=ios) nel
        if (ios.ne.0) exit
        n = abs(nel)
        allocate(x(n), y(n))
        read(iu,*,iostat=ios) (x(i),y(i),i=1,n)
        if (ios.eq.0.and.n.ge.2) then
          call b2py_begin(41)
          call b2py_put_i4(n)
          call b2py_put_r4v(n,x)
          call b2py_put_r4v(n,y)
          call b2py_end
        end if
        deallocate(x, y)
        if (ios.ne.0) exit
      end do
      call gui_overlay_end
      if (ios.ne.0) call b2py_message(2,'structure.dat: read error')
      close(iu)
      return
      end subroutine gui_send_structure

c Normalised poloidal flux on the box of rzpsi.dat (PSIMAP):
c (psi - psi_O)/(psi_S - psi_O), with psi_O at the O-point (extremum of
c psi in the box of the separatrix, refined by a Newton step) and psi_S
c at the primary X-point (or a separatrix vertex without X-point)
      subroutine gui_send_psimap
      use b2mod_types
      use b2us_data
      use b2mod_b2plot_py
      implicit none
      real (kind=R8), allocatable :: r(:), z(:), psi(:,:)
      real (kind=R4), allocatable :: buf(:)
      real (kind=R8) :: xmin, xmax, ymin, ymax, best, gr, gz, hrr, hzz,
     . hrz, det, du, dv, rs, zs, po, ps, ro, zo, tr, tz
      integer :: iu, ios, nr, nz, i, j, k, ib, jb, iFs, iFc, iVx, n
      logical :: ok
      external gui_open_text, gui_skip_to

      call gui_open_text('rzpsi.dat',iu,ok)
      if (.not.ok) return
      read(iu,*,iostat=ios) nr, nz
      if (ios.ne.0.or.nr.lt.3.or.nz.lt.3) then
        call b2py_message(2,'rzpsi.dat: bad dimensions')
        close(iu)
        return
      end if
      allocate(r(nr), z(nz), psi(nr,nz))
      call gui_skip_to(iu,'nr=',ios)
      if (ios.eq.0) read(iu,*,iostat=ios) (r(i),i=1,nr)
      if (ios.eq.0) call gui_skip_to(iu,'nz=',ios)
      if (ios.eq.0) read(iu,*,iostat=ios) (z(j),j=1,nz)
      if (ios.eq.0) call gui_skip_to(iu,'$psi',ios)
      if (ios.eq.0) read(iu,*,iostat=ios) ((psi(i,j),i=1,nr),j=1,nz)
      close(iu)
      if (ios.ne.0) then
        call b2py_message(2,'rzpsi.dat: read error')
        deallocate(r, z, psi)
        return
      end if
c Separatrix surface and its point used for psi_S
      if (mpg%nXpt.gt.0) then
        k = 1
        if (allocated(mpg%isPrimaryXpt)) then
          if (size(mpg%isPrimaryXpt).ge.mpg%nXpt) then
            do i = mpg%nXpt, 1, -1
              if (mpg%isPrimaryXpt(i).ne.0) k = i
            end do
          end if
        end if
        iVx = mpg%Xpt(k)
        iFs = mpg%vxFs(iVx)
      else
        iFs = mpg%iFssep
        iVx = 0
      end if
      if (iFs.le.0) then
        deallocate(r, z, psi)
        return
      end if
      xmin = huge(1.0_R8)
      xmax = -huge(1.0_R8)
      ymin = huge(1.0_R8)
      ymax = -huge(1.0_R8)
      do n = 1, mpg%fsFcP(iFs,2)
        iFc = mpg%fsFc(mpg%fsFcP(iFs,1)+n-1)
        do k = 1, 2
          xmin = min(xmin,geo%vxX(mpg%fcVx(iFc,k)))
          xmax = max(xmax,geo%vxX(mpg%fcVx(iFc,k)))
          ymin = min(ymin,geo%vxY(mpg%fcVx(iFc,k)))
          ymax = max(ymax,geo%vxY(mpg%fcVx(iFc,k)))
        end do
        if (iVx.eq.0) iVx = mpg%fcVx(iFc,1)
      end do
c O-point: positive Hessian determinant and smallest gradient
      best = huge(1.0_R8)
      ib = 0
      jb = 0
      do j = 2, nz-1
        do i = 2, nr-1
          if (r(i).lt.xmin.or.r(i).gt.xmax.or.
     .        z(j).lt.ymin.or.z(j).gt.ymax) cycle
          call gui_psi_derivs(nr,nz,r,z,psi,i,j,gr,gz,hrr,hzz,hrz)
          det = hrr*hzz-hrz**2
          if (det.gt.0.0_R8.and.gr**2+gz**2.lt.best) then
            best = gr**2+gz**2
            ib = i
            jb = j
          end if
        end do
      end do
      if (ib.eq.0) then
        call b2py_message(2,'rzpsi.dat: no O-point found')
        deallocate(r, z, psi)
        return
      end if
      call gui_psi_derivs(nr,nz,r,z,psi,ib,jb,gr,gz,hrr,hzz,hrz)
      det = hrr*hzz-hrz**2
      du = -(hzz*gr-hrz*gz)/det
      dv = -(hrr*gz-hrz*gr)/det
      du = max(-(r(ib+1)-r(ib-1))/2.0_R8,
     . min((r(ib+1)-r(ib-1))/2.0_R8,du))
      dv = max(-(z(jb+1)-z(jb-1))/2.0_R8,
     . min((z(jb+1)-z(jb-1))/2.0_R8,dv))
      ro = r(ib)+du
      zo = z(jb)+dv
      po = psi(ib,jb)+gr*du+gz*dv
     . +0.5_R8*(hrr*du**2+2.0_R8*hrz*du*dv+hzz*dv**2)
c psi_S by bilinear interpolation at the separatrix point
      rs = geo%vxX(iVx)
      zs = geo%vxY(iVx)
      i = 1
      do while (i.lt.nr-1.and.r(i+1).lt.rs)
        i = i+1
      end do
      j = 1
      do while (j.lt.nz-1.and.z(j+1).lt.zs)
        j = j+1
      end do
      tr = (rs-r(i))/(r(i+1)-r(i))
      tz = (zs-z(j))/(z(j+1)-z(j))
      ps = (1.0_R8-tr)*(1.0_R8-tz)*psi(i,j)+tr*(1.0_R8-tz)*psi(i+1,j)
     . +(1.0_R8-tr)*tz*psi(i,j+1)+tr*tz*psi(i+1,j+1)
      if (ps.eq.po) then
        deallocate(r, z, psi)
        return
      end if
      allocate(buf(max(nr,nz,nr*nz)))
      call b2py_begin(77)
      call b2py_put_i4(nr)
      call b2py_put_i4(nz)
      buf(1:nr) = real(r,R4)
      call b2py_put_r4v(nr,buf)
      buf(1:nz) = real(z,R4)
      call b2py_put_r4v(nz,buf)
      buf(1:nr*nz) = real(reshape((psi-po)/(ps-po),(/nr*nz/)),R4)
      call b2py_put_r4v(nr*nz,buf)
      call b2py_put_r4(real(ro,R4))
      call b2py_put_r4(real(zo,R4))
      call b2py_put_r4(real(rs,R4))
      call b2py_put_r4(real(zs,R4))
      call b2py_end
      deallocate(r, z, psi, buf)
      return
      end subroutine gui_send_psimap

c Central differences of psi at node (i,j) of the rzpsi.dat grid
      subroutine gui_psi_derivs(nr,nz,r,z,psi,i,j,gr,gz,hrr,hzz,hrz)
      use b2mod_types
      implicit none
      integer, intent(in) :: nr, nz, i, j
      real (kind=R8), intent(in) :: r(nr), z(nz), psi(nr,nz)
      real (kind=R8), intent(out) :: gr, gz, hrr, hzz, hrz
      real (kind=R8) :: hr, hz

      hr = 0.5_R8*(r(i+1)-r(i-1))
      hz = 0.5_R8*(z(j+1)-z(j-1))
      gr = (psi(i+1,j)-psi(i-1,j))/(2.0_R8*hr)
      gz = (psi(i,j+1)-psi(i,j-1))/(2.0_R8*hz)
      hrr = (psi(i+1,j)-2.0_R8*psi(i,j)+psi(i-1,j))/hr**2
      hzz = (psi(i,j+1)-2.0_R8*psi(i,j)+psi(i,j-1))/hz**2
      hrz = (psi(i+1,j+1)-psi(i+1,j-1)-psi(i-1,j+1)+psi(i-1,j-1))
     . /(4.0_R8*hr*hz)
      return
      end subroutine gui_psi_derivs

c Contour levels set by clvs, clvd, clvn or clvp (kind 1) or by their
c Eirene versions (kind 2), for the GUI (LEVELS)
      subroutine gui_send_levels(kind)
      use b2mod_types
      use b2mod_graphics
      use b2mod_b2plot_py
      implicit none
      integer, intent(in) :: kind

      if (.not.b2py_active) return
      call b2py_begin(78)
      call b2py_put_i4(kind)
      if (kind.eq.1) then
        call b2py_put_i4(nofcls)
        call b2py_put_r4v(nofcls,clval)
      else
        call b2py_put_i4(nofecls)
        call b2py_put_r4v(nofecls,eclval)
      end if
      call b2py_end
      return
      end subroutine gui_send_levels

c Wall elements of b2plot (init_wall_elements, and those of the EIRENE
c wall after them), one LINE each in element order, as OVERLAY role 5:
c the segments of the guiwfld values
      subroutine gui_send_wall
      use b2mod_types
      use b2mod_wall, only : r1, r2, z1, z2, nbnd
      use b2mod_b2plot, only : n_ewall
      use b2mod_b2plot_py
      implicit none
      integer :: i
      external eirene_wall_init
      if (.not.allocated(r1)) return
c with EIRENE, the elements of the EIRENE wall (the B2.5 wall elements
c first): the B2.5 wall fields take the first nbnd ones
      call eirene_wall_init
      call gui_overlay_begin(5,'Wall elements')
      do i = 1, min(max(nbnd,n_ewall),size(r1))
        call b2py_begin(40)
        call b2py_put_r4(real(r1(i),R4))
        call b2py_put_r4(real(z1(i),R4))
        call b2py_put_r4(real(r2(i),R4))
        call b2py_put_r4(real(z2(i),R4))
        call b2py_end
      end do
      call gui_overlay_end
      return
      end subroutine gui_send_wall

c Top of the wall stack as FIELD at the wall elements (location 3)
      subroutine gui_send_wfield
      use b2mod_types
      use b2mod_b2plot
      use b2mod_b2plot_py
      implicit none
      real (kind=R4), allocatable :: buf(:)
      integer :: is, n, nz
      if (.not.b2py_active.or.iwwrk.lt.1) return
      n = nwdim(1,iwwrk)
      nz = nwdim(2,iwwrk)
      allocate(buf(n))
      call b2py_begin(74)
      call b2py_put_str(wall_label(iwwrk))
      call b2py_put_i4(3)
      call b2py_put_i4(n)
      call b2py_put_i4(nz)
      do is = 0, nz-1
        call b2py_put_str(textwwk(is,iwwrk))
      end do
      do is = 0, nz-1
        buf = clip4(
     .   wall_stack(1:n,is,iwwrk))
        call b2py_put_r4v(n,buf)
      end do
      call b2py_put_i4(0)
      call b2py_end
      call b2py_flush
      deallocate(buf)
      return
      end subroutine gui_send_wfield

c Faces of the B2.5 grid (FACEGEOM): the two vertices and the two cells
c of each face, its area, its projected area factors (fcQalf) and label
      subroutine gui_send_fgeom
      use b2mod_types
      use b2us_data
      use b2mod_b2plot_py
      implicit none
      real (kind=R4), allocatable :: buf(:)
      integer :: k

      if (.not.b2py_active) return
      allocate(buf(mpg%nFc))
      call b2py_begin(81)
      call b2py_put_i4(mpg%nFc)
      do k = 1, 2
        call b2py_put_i4v(mpg%nFc,mpg%fcVx(1:mpg%nFc,k))
      end do
      do k = 1, 2
        call b2py_put_i4v(mpg%nFc,mpg%fcCv(1:mpg%nFc,k))
      end do
      buf = real(geo%fcS(1:mpg%nFc),R4)
      call b2py_put_r4v(mpg%nFc,buf)
      do k = 0, 1
        buf = real(geo%fcQalf(1:mpg%nFc,k),R4)
        call b2py_put_r4v(mpg%nFc,buf)
      end do
      call b2py_put_i4v(mpg%nFc,mpg%fcLbl(1:mpg%nFc))
      call b2py_end
      call b2py_flush
      deallocate(buf)
      return
      end subroutine gui_send_fgeom

c A face array of the plasma state (FACEFIELD), both components on every
c face as B2.5 keeps it (through the face, not per area); nothing for a
c name it does not know. fni is the particle flux of all species and
c ft3d the total energy flux, both as b2time sums them on the targets
c (fo3d*, ft3d*) but without the orientation of the target faces:
c ft3d is fht-fhj+fhi of the external species and, for each external
c species, its fa times its potential, kinetic and thermal energy (pt,
c ua, ta of the cells taken to the face as there)
      subroutine gui_send_face(name)
      use b2mod_types
      use b2us_data
      use b2mod_constants
      use b2mod_b2plot
      use b2mod_b2plot_py
      implicit none
      character*(*), intent(in) :: name
      real (kind=R8), allocatable :: f(:,:,:), ptf(:,:), taf(:,:),
     . uaf(:,:)
      real (kind=R4), allocatable :: buf(:)
      integer :: is, k, nz, nse
      external intface1

      if (.not.b2py_active) return
      select case (trim(name))
      case ('fna','fmo','fna_32','fna_52','fhm','fhp')
        nz = state%ns
      case ('fne','fhe','fhi','fht','fch','fhj','fhn','fni','ft3d')
        nz = 1
      case default
        call b2py_message(2,'guiface: no face array '//trim(name))
        return
      end select
      allocate(f(mpg%nFc,0:1,0:nz-1), buf(mpg%nFc))
      select case (trim(name))
      case ('fna')
        f = state%dv%fna
      case ('fmo')
        f = state%dv%fmo
      case ('fna_32')
        f = state%dv%fna_32
      case ('fna_52')
        f = state%dv%fna_52
      case ('fhm')
        f = state%dv%fhm
      case ('fhp')
        f = state%dv%fhp
      case ('fne')
        f(:,:,0) = state%dv%fne
      case ('fhe')
        f(:,:,0) = state%dv%fhe
      case ('fhi')
        f(:,:,0) = state%dv%fhi
      case ('fht')
        f(:,:,0) = state%dv%fht
      case ('fch')
        f(:,:,0) = state%dv%fch
      case ('fhj')
        f(:,:,0) = state%dv%fhj
      case ('fhn')
        f(:,:,0) = state%dv%fhn
      case ('fni')
        f(:,:,0) = sum(state%dv%fna,dim=3)
      case ('ft3d')
        f(:,:,0) = state%dv%fht-state%dv%fhj
        if (allocated(state_ext%fhi)) f(:,:,0) = f(:,:,0)+state_ext%fhi
        nse = 0
        if (allocated(state_ext%fa)) nse = state_ext%ns
        if (nse.gt.0) then
          allocate(ptf(mpg%nFc,0:nse-1), taf(mpg%nFc,0:nse-1),
     .     uaf(mpg%nFc,0:nse-1))
          call intface1(mpg%nCv,mpg%nFc,nse-1,mpg%fcCv,geo%fcVol,
     .     state_ext%pt,ptf)
          call intface1(mpg%nCv,mpg%nFc,nse-1,mpg%fcCv,geo%fcVol,
     .     state_ext%ta,taf)
          call intface1(mpg%nCv,mpg%nFc,nse-1,mpg%fcCv,geo%fcVol,
     .     state_ext%ua,uaf)
          do is = 0, nse-1
            do k = 0, 1
              f(:,k,0) = f(:,k,0)+(ptf(:,is)*ev+
     .         (0.5_R8*state_ext%am(is)*mp*uaf(:,is)**2+taf(:,is))*
     .         (1.0_R8-switch%BoRiS))*state_ext%fa(:,k,is)
            end do
          end do
          deallocate(ptf, taf, uaf)
        end if
      end select
      call b2py_begin(82)
      call b2py_put_str(trim(name))
      call b2py_put_i4(mpg%nFc)
      call b2py_put_i4(nz)
      do is = 0, nz-1
        if (nz.eq.1) then
          call b2py_put_str(' ')
        else
          call b2py_put_str(textpl(is))
        end if
      end do
      do is = 0, nz-1
        do k = 0, 1
          buf = clip4(f(1:mpg%nFc,k,is))
          call b2py_put_r4v(mpg%nFc,buf)
        end do
      end do
      call b2py_end
      call b2py_flush
      deallocate(f, buf)
      return
      end subroutine gui_send_face

c The target faces as b2time lists them (TARGETFACES): for each target
c of the grid map, its name in b2time (l, tl, tr, r; blank for one
c b2time does not write) and, along it, the faces (fclist), their
c orientation (divFcOr), the cell taken for the cell values (cvlist, by
c b2mwti_target_offset), the inner cell (cnlist, 0 for none), the
c distance from the strike point along the target (ds), the face area
c (dsT) and its projection across the field (dsP)
      subroutine gui_send_tfaces
      use b2mod_types
      use b2us_data
      use b2mod_b2plot_py
      implicit none
      character*2, allocatable :: tname(:)
      integer, allocatable :: tlist(:), nlist(:), fc(:), orient(:),
     . cv(:), cn(:)
      real (kind=R8), allocatable :: ds(:)
      real (kind=R4), allocatable :: buf(:), dst(:), dsp(:)
      real (kind=R8) :: sl
      integer :: ntgt, n, ntot, i, j, k, l, iFc, iCv1, iCv2, isep,
     . offset
      external ipgeti

      if (.not.b2py_active) return
      ntgt = 0
      if (allocated(mpg%divFcP).and.allocated(mpg%divFc))
     . ntgt = size(mpg%divFcP,1)
      offset = 1
      call ipgeti('b2mwti_target_offset',offset)
      n = 0
      ntot = 0
      do i = 1, ntgt
        if (mpg%divFcP(i,2).le.0) cycle
        n = n+1
        ntot = ntot+mpg%divFcP(i,2)
      end do
      allocate(tname(n), tlist(n), nlist(n), fc(ntot), orient(ntot),
     . cv(ntot), cn(ntot), ds(ntot), buf(ntot), dst(ntot), dsp(ntot))
      k = 0
      l = 0
      do i = 1, ntgt
        if (mpg%divFcP(i,2).le.0) cycle
        k = k+1
        tlist(k) = i
        nlist(k) = mpg%divFcP(i,2)
        tname(k) = ' '
        if (i.eq.1) then
          tname(k) = 'l'
        else if (i.eq.ntgt) then
          tname(k) = 'r'
        else if (i.eq.3) then
          tname(k) = 'tr'
        else if (i.eq.2.and.ntgt.ge.4) then
          tname(k) = 'tl'
        end if
        sl = 0.0_R8
        do j = 1, nlist(k)
          iFc = mpg%divFc(mpg%divFcP(i,1)+j-1)
          fc(l+j) = iFc
          orient(l+j) = nint(mpg%divFcOr(mpg%divFcP(i,1)+j-1))
          iCv1 = mpg%fcCv(iFc,1)
          iCv2 = mpg%fcCv(iFc,2)
          if ((iCv1.le.mpg%nCi.and.offset.eq.1).or.
     .        (iCv1.gt.mpg%nCi.and.offset.eq.0)) then
            cv(l+j) = iCv1
          else
            cv(l+j) = iCv2
          end if
          cn(l+j) = 0
          if (iCv1.le.mpg%nCi) cn(l+j) = iCv1
          if (iCv2.le.mpg%nCi) cn(l+j) = iCv2
          if (j.eq.1) then
            sl = 0.5_R8*geo%fcHt(iFc)
          else
            sl = sl+0.5_R8*(geo%fcHt(fc(l+j-1))+geo%fcHt(iFc))
          end if
          ds(l+j) = sl
          dst(l+j) = real(geo%fcS(iFc),R4)
          dsp(l+j) = real(geo%fcS(iFc)*abs(geo%fcQalf(iFc,0)),R4)
        end do
c ds from the strike point: the middle of the faces isep and isep+1
        isep = 0
        if (allocated(mpg%ifdiv)) then
          if (size(mpg%ifdiv).ge.i) isep = mpg%ifdiv(i)-1
        end if
        if (isep.ge.1.and.isep.lt.nlist(k)) then
          sl = 0.5_R8*(ds(l+isep)+ds(l+isep+1))
          ds(l+1:l+nlist(k)) = ds(l+1:l+nlist(k))-sl
        end if
        l = l+nlist(k)
      end do
      call b2py_begin(83)
      call b2py_put_i4(n)
      call b2py_put_i4v(n,tlist)
      do k = 1, n
        call b2py_put_str(trim(tname(k)))
      end do
      call b2py_put_i4v(n,nlist)
      call b2py_put_i4(ntot)
      call b2py_put_i4v(ntot,fc)
      call b2py_put_i4v(ntot,orient)
      call b2py_put_i4v(ntot,cv)
      call b2py_put_i4v(ntot,cn)
      buf = real(ds,R4)
      call b2py_put_r4v(ntot,buf)
      call b2py_put_r4v(ntot,dst)
      call b2py_put_r4v(ntot,dsp)
      call b2py_end
      call b2py_flush
      deallocate(tname, tlist, nlist, fc, orient, cv, cn, ds, buf, dst,
     . dsp)
      return
      end subroutine gui_send_tfaces

c Chord sets of the run (*.chords, read as for b2chords.nc) as OVERLAY
c role 6, one per set named by its label, each chord sampled in (R, Z)
      subroutine gui_send_chords
      use b2mod_types
      use b2mod_chords, only : read_chord_files
      use b2mod_b2plot_py
      implicit none
      integer, parameter :: np = 33
      character*80, allocatable :: setname(:), setlabel(:)
      integer, allocatable :: setnp(:), cset(:), cnum(:)
      real (kind=R8), allocatable :: cxyz(:,:,:), cval(:)
      real (kind=R8) :: p(3), t
      real (kind=R4) :: r(np), z(np)
      integer :: nset, nch, iset, k, i
      call read_chord_files(nset, setname, setlabel, setnp, nch,
     . cset, cnum, cxyz, cval)
      do iset = 1, nset
        call gui_overlay_begin(6,trim(setlabel(iset)))
        do k = 1, nch
          if (cset(k).ne.iset) cycle
          do i = 1, np
            t = real(i-1,R8)/real(np-1,R8)
            p = cxyz(1:3,1,k)+t*(cxyz(1:3,2,k)-cxyz(1:3,1,k))
            r(i) = real(sqrt(p(1)**2+p(2)**2),R4)
            z(i) = real(p(3),R4)
          end do
          call b2py_begin(41)
          call b2py_put_i4(np)
          call b2py_put_r4v(np,r)
          call b2py_put_r4v(np,z)
          call b2py_end
        end do
        call gui_overlay_end
      end do
      if (allocated(setname)) deallocate(setname, setlabel, setnp)
      if (allocated(cset)) deallocate(cset, cnum, cxyz, cval)
      return
      end subroutine gui_send_chords

c Divertor targets of the grid map as OVERLAY role 8, one per target
c named by its number (one line per face); targets counted as by the
c other b2plot routines, maxval of strDiv
      subroutine gui_send_targets
      use b2mod_types
      use b2us_data
      use b2mod_b2plot_py
      implicit none
      character*8 :: name
      integer :: id, i, iFc
      if (.not.(allocated(mpg%strDiv).and.allocated(mpg%divFcP).and.
     .    allocated(mpg%divFc))) return
      if (size(mpg%strDiv).eq.0) return
      do id = 1, min(maxval(mpg%strDiv),size(mpg%divFcP,1))
        if (mpg%divFcP(id,2).le.0) cycle
        write(name,'(i0)') id
        call gui_overlay_begin(8,trim(name))
        do i = 1, mpg%divFcP(id,2)
          iFc = mpg%divFc(mpg%divFcP(id,1)+i-1)
          call b2py_begin(40)
          call b2py_put_r4(real(geo%vxX(mpg%fcVx(iFc,1)),R4))
          call b2py_put_r4(real(geo%vxY(mpg%fcVx(iFc,1)),R4))
          call b2py_put_r4(real(geo%vxX(mpg%fcVx(iFc,2)),R4))
          call b2py_put_r4(real(geo%vxY(mpg%fcVx(iFc,2)),R4))
          call b2py_end
        end do
        call gui_overlay_end
      end do
      return
      end subroutine gui_send_targets
