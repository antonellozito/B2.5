      subroutine rlcomp
      use b2mod_types
      use b2mod_subsys
      use b2mod_rdload
      implicit none
c
c======================================================================
c*** Computation of the radiation loads.
c*** Returns the total radiation power coming to each of the specified
c*** wall segments, with shadowing, in toroidal geometry (rad3d): each
c*** source is a ring around the symmetry axis, each segment a surface
c*** of revolution.
c***
c*** Input:
c***  xysrc   R and Z coordinates of the sources
c***  ssrcm   their power (W)
c***  xp,yp   coordinates of the boundary polygon P
c***  nbndry  number of points in shadowing structure S
c***  lbnd    indices of the S segments (assumed closed) in P
c***  ntrg    number of segments representing the radiation target T
c***  ltrg    their indices in P (must belong to S!)
c***
c*** Output
c***  radld   radiation power coming to the segments of T
c***  ttsrc   the total power radiated from the sources
c***  tttrg   the total power coming to T
c======================================================================
      integer i, j, k
      integer, allocatable :: kt(:)
      real (kind=R8), allocatable :: es(:,:)
      intrinsic mod
      external rad3d, xerrab
c======================================================================
      call subini ('rlcomp')
      allocate(es(4,max(1,nbndry)), kt(max(1,ntrg)))
      do k=1,nbndry
        i=lbnd(k)
        j=lbnd(mod(k,nbndry)+1)
        es(1,k)=xp(i)
        es(2,k)=yp(i)
        es(3,k)=xp(j)
        es(4,k)=yp(j)
      end do
      do j=1,ntrg
        kt(j)=0
        do k=1,nbndry
          if(lbnd(k) .eq. ltrg(j)) then
            kt(j)=k
            exit
          end if
        end do
        if(kt(j) .eq. 0) then
          write(*,*) 'Error in rlcomp: target not in structure',
     ,      j,ltrg(j)
          call xerrab ('Target not in structure')
        end if
      end do
      call rad3d(nsrc,xysrc,ssrcm,nbndry,es,ntrg,kt,radld)
      ttsrc=sum(ssrcm(1:nsrc))
      tttrg=sum(radld(1:ntrg))
      deallocate(es, kt)
      call subend ()
      return
      end subroutine rlcomp
c
c======================================================================
c*** Radiation power reaching wall segments in toroidal geometry: one
c*** column of sources, the shares of all of them kept (rad3dm).
c======================================================================
      subroutine rad3d(ns,xys,ps,ne,es,nt,kt,pw)
      use b2mod_types
      implicit none
      integer, intent(in) :: ns, ne, nt, kt(nt)
      real (kind=R8), intent(in) :: xys(2,ns), ps(ns), es(4,ne)
      real (kind=R8), intent(out) :: pw(nt)
      external rad3dm
      call rad3dm(ns,ns,xys,ps,1,ne,es,nt,kt,pw)
      return
      end subroutine rad3d
c
c======================================================================
c*** Radiation power reaching wall segments in toroidal geometry, for nc
c*** columns of source powers at once.
c*** Source i, of power ps(i,c), is a ring of radius xys(1,i) at height
c*** xys(2,i) radiating isotropically. Segment k of the wall contour,
c*** from (es(1,k),es(2,k)) to (es(3,k),es(4,k)) in (R,Z), is a surface
c*** of revolution. Target j is segment kt(j); the power reaching it is
c***   pw(j,c) = sum_i ps(i,c) f(i,j),
c***   f(i,j) = 1/(4 pi^2) int dA int_0^pi |cos|/d^2 dphi
c*** (the share of the power of ring i reaching target j) over the
c*** points of the ring seen from the target point, with phi the
c*** toroidal angle between the two points, d their distance and cos the
c*** angle of the line to the segment normal. A point of the ring is
c*** seen when the straight line between them crosses no segment (the
c*** target segment included, away from the point): along the line (t
c*** from 0 at the ring to 1 at the wall point) its height does not
c*** depend on phi and R(t)**2 = (1-t)**2 rs**2 + t**2 rw**2 +
c*** 2 t (1-t) rs rw cos(phi), so each segment hides the phi where cos(phi)
c*** lies between the extremes of a rational function of t over its
c*** heights; the visible phi, the rest, are integrated in
c*** u = asinh(phi/wd), wd the distance of the two circles in their
c*** plane over sqrt(rs rw) (dense where the ring is closest, the far
c*** side of the ring as well resolved), with 8 Gauss-Legendre points in
c*** panels of at most du in u.
c*** Along the target (length L): a source nearer to it than cnear L
c*** has points of its own, s = s0 + d tan(a) (s0 its foot on the
c*** segment, d its distance: dense at the foot), 8 Gauss-Legendre
c*** points in panels of at most da in a; the sources from cnear L to
c*** cfar L share 2 Gauss-Legendre points in each of 3 L/dmin parts
c*** (dmin the distance of the nearest of them); the further ones share
c*** 2 points. Where the visible part of the ring changes along the
c*** target (a shadow edge on it), the parts (panels) are doubled until
c*** two more doublings change the result by less than tol (shares).
c*** Times (b2plot, a single null run of 7200 cells): about 12 s for the
c*** 300 B2.5 wall elements, the later calls a product.
c*** The shares f of the first ncell sources (the cells) are kept, and
c*** used again while the geometry is the same (the sources 1..ncell,
c*** the segments, the targets): a call then costs a product. The other
c*** sources (e.g. those of param.dg, a few) are computed at each call,
c*** with 4 times the points along the target.
c======================================================================
      subroutine rad3dm(ns,ncell,xys,ps,nc,ne,es,nt,kt,pw)
      use b2mod_types
      use b2mod_constants, only : pi
      use b2mod_subsys
      implicit none
      integer, intent(in) :: ns, ncell, nc, ne, nt, kt(nt)
      real (kind=R8), intent(in) :: xys(2,ns), ps(ns,nc), es(4,ne)
      real (kind=R8), intent(out) :: pw(nt,nc)
      real (kind=R8) :: cnear, cfar, du, da, tol, teps, tend
      integer nprb
      parameter (cnear=0.5_R8, cfar=3.0_R8, du=1.5_R8, da=0.3_R8,
     .  tol=3.0e-4_R8, nprb=48)
      parameter (teps=1.0e-9_R8, tend=1.0_R8-1.0e-7_R8)
      integer nkeep
      parameter (nkeep=3)
      type rad3d_shares
        integer :: mcell=-1, mseg=-1, mtrg=-1, used=0
        integer, allocatable :: kt(:)
        real (kind=R8), allocatable :: xy(:,:), es(:,:), f(:,:)
      end type rad3d_shares
      type(rad3d_shares), save :: keep(nkeep)
      integer, save :: ncalls=0
      integer i, j, k, ic, nm, ks
      integer, allocatable :: lk(:), tier(:), lst(:)
      integer :: lp(nprb)
      real (kind=R8), allocatable :: sd(:), sf(:), erl(:), erh(:),
     .  ezl(:), ezh(:), ha(:), hb(:), fx(:), pv(:)
      real (kind=R8) :: pq(nprb)
      real (kind=R8) :: ra, za, rb, zb, el, xn, zn, rw, zw, rs, zs, dz,
     .  wd, zl, zh, rh
      real (kind=R8) :: xg(8), wg(8)
      logical same
      data xg /-0.960289856497536_R8, -0.796666477413627_R8,
     .  -0.525532409916329_R8, -0.183434642495650_R8,
     .  0.183434642495650_R8, 0.525532409916329_R8,
     .  0.796666477413627_R8, 0.960289856497536_R8/
      data wg /0.101228536290376_R8, 0.222381034453374_R8,
     .  0.313706645877887_R8, 0.362683783378362_R8,
     .  0.362683783378362_R8, 0.313706645877887_R8,
     .  0.222381034453374_R8, 0.101228536290376_R8/
      intrinsic abs, atan, cos, sin, tan, sqrt, min, max, log, exp,
     .  acos, ceiling, real, any, all, matmul, transpose, allocated
c======================================================================
      call subini ('rad3d')
      pw(1:nt,1:nc)=0.0_R8
      if(ns.le.0 .or. nt.le.0) then
        call subend ()
        return
      end if
      ncalls=ncalls+1
      allocate(sd(ns), sf(ns), tier(ns), lst(ns), pv(ns), lk(ne),
     .  erl(ne), erh(ne), ezl(ne), ezh(ne), ha(ne+1), hb(ne+1), fx(ns))
      do k=1,ne
        erl(k)=min(es(1,k),es(3,k))
        erh(k)=max(es(1,k),es(3,k))
        ezl(k)=min(es(2,k),es(4,k))
        ezh(k)=max(es(2,k),es(4,k))
      end do
c
c*** The shares of the cells: kept ones if the geometry is the same,
c*** else computed into the slot used longest ago
c
      nm=max(0,min(ncell,ns))
      ks=0
      if(nm.gt.0) then
        do ic=1,nkeep
          if(keep(ic)%mcell.ne.nm .or. keep(ic)%mseg.ne.ne .or.
     .       keep(ic)%mtrg.ne.nt) cycle
          same=all(keep(ic)%kt.eq.kt(1:nt))
          if(same) same=all(keep(ic)%es.eq.es(1:4,1:ne))
          if(same) same=all(keep(ic)%xy.eq.xys(1:2,1:nm))
          if(same) then
            ks=ic
            exit
          end if
        end do
        if(ks.eq.0) then
          ks=1
          do ic=2,nkeep
            if(keep(ic)%used.lt.keep(ks)%used) ks=ic
          end do
          if(allocated(keep(ks)%f)) deallocate(keep(ks)%f,
     .      keep(ks)%xy, keep(ks)%es, keep(ks)%kt)
          allocate(keep(ks)%f(nm,nt), keep(ks)%xy(2,nm),
     .      keep(ks)%es(4,ne), keep(ks)%kt(nt))
          keep(ks)%mcell=nm
          keep(ks)%mseg=ne
          keep(ks)%mtrg=nt
          keep(ks)%kt=kt(1:nt)
          keep(ks)%es=es(1:4,1:ne)
          keep(ks)%xy=xys(1:2,1:nm)
          do j=1,nt
            call shares(1,nm,j,keep(ks)%f(1:nm,j),1)
          end do
        end if
        keep(ks)%used=ncalls
        pw(1:nt,1:nc)=matmul(transpose(keep(ks)%f),ps(1:nm,1:nc))
      end if
c
c*** The other sources
c
      if(ns.gt.nm) then
        do j=1,nt
          call shares(nm+1,ns,j,fx(nm+1:ns),4)
          do i=nm+1,ns
            if(fx(i).ne.0.0_R8) pw(j,1:nc)=pw(j,1:nc)+ps(i,1:nc)*fx(i)
          end do
        end do
      end if
      deallocate(sd, sf, tier, lst, pv, lk, erl, erh, ezl, ezh, ha, hb,
     .  fx)
      call subend ()
      return

      contains

c The shares f(i1:i2) of the power of the sources i1 .. i2 reaching
c target j. The middle and far tiers: 2 Gauss-Legendre points in each
c of nsub parts, nsub the base (3 L/dmin; 1) times m, m doubled from mf
c while the sum over a sample of their sources (at most nprb, evenly
c through them) changes by more than tol with twice or four times the
c parts (a shadow edge on the target; two and four points can agree
c by chance), or by more than tol times a tenth of the mean share of a
c target (targets receiving little not refined for their own sake);
c the near tier likewise, source by source, with the panels
      subroutine shares(i1,i2,j,f,mf)
      integer, intent(in) :: i1, i2, j, mf
      real (kind=R8), intent(out) :: f(i1:i2)
      integer i, k, m, it, nb, nl, np, kp, step, nmid
      real (kind=R8) :: dmin, a1, a2, a4, fl
      f=0.0_R8
      k=kt(j)
      ra=es(1,k)
      za=es(2,k)
      rb=es(3,k)
      zb=es(4,k)
      el=sqrt((rb-ra)**2+(zb-za)**2)
      if(el.le.0.0_R8) return
      xn=(zb-za)/el
      zn=-(rb-ra)/el
c each source in its tier by its distance to the segment
      nmid=0
      dmin=huge(1.0_R8)
      do i=i1,i2
        call foot(xys(1,i),xys(2,i),sd(i),sf(i))
        if(xys(1,i).le.0.0_R8) then
          tier(i)=0
        else if(sd(i).lt.cnear*el) then
          tier(i)=1
        else if(sd(i).lt.cfar*el) then
          tier(i)=2
          nmid=nmid+1
          dmin=min(dmin,sd(i))
        else
          tier(i)=3
        end if
      end do
c the middle and far tiers: points shared
      do it=2,3
        nl=0
        do i=i1,i2
          if(tier(i).ne.it) cycle
          nl=nl+1
          lst(nl)=i
        end do
        if(nl.eq.0) cycle
        if(it.eq.2) then
          nb=max(1,ceiling(3.0_R8*el/dmin))
        else
          nb=1
        end if
        step=max(1,nl/nprb)
        np=0
        do kp=1,nl,step
          if(np.ge.nprb) exit
          np=np+1
          lp(np)=lst(kp)
        end do
        m=mf
        fl=0.1_R8*real(np,R8)/real(nl,R8)*real(i2-i1+1,R8)/real(nt,R8)
        call tpts(nb*m,np,lp,pq)
        a1=sum(pq(1:np))
        call tpts(2*nb*m,np,lp,pq)
        a2=sum(pq(1:np))
        call tpts(4*nb*m,np,lp,pq)
        a4=sum(pq(1:np))
        do while((abs(a2-a1).gt.tol*max(abs(a4),fl) .or.
     .            abs(a4-a2).gt.tol*max(abs(a4),fl)) .and. m.lt.32*mf)
          m=2*m
          a1=a2
          a2=a4
          call tpts(4*nb*m,np,lp,pq)
          a4=sum(pq(1:np))
        end do
        call tpts(nb*m,nl,lst,pv)
        do kp=1,nl
          f(lst(kp))=pv(kp)
        end do
      end do
c the near tier: each source with points of its own, dense at its foot
      do i=i1,i2
        if(tier(i).ne.1) cycle
        m=mf
        a1=near(i,m)
        a2=near(i,2*m)
        a4=near(i,4*m)
        do while((abs(a2-a1).gt.tol*abs(a4) .or.
     .            abs(a4-a2).gt.tol*abs(a4)) .and. m.lt.32*mf)
          m=2*m
          a1=a2
          a2=a4
          a4=near(i,4*m)
        end do
        f(i)=a4
      end do
      end subroutine shares

c The shares out(1:n) of the sources lx(1:n) at points shared: 2
c Gauss-Legendre points in each of nsub parts of the target
      subroutine tpts(nsub,n,lx,out)
      integer, intent(in) :: nsub, n, lx(n)
      real (kind=R8), intent(out) :: out(n)
      integer isub, kk
      real (kind=R8) :: t, w
      out(1:n)=0.0_R8
      w=el/(4.0_R8*pi*real(nsub,R8))
      do isub=1,2*nsub
        t=(real((isub+1)/2,R8)-0.5_R8+real(2*mod(isub,2)-1,R8)*
     .    0.5_R8/sqrt(3.0_R8))/real(nsub,R8)
        rw=ra+t*(rb-ra)
        zw=za+t*(zb-za)
        if(rw.le.0.0_R8) cycle
        do kk=1,n
          out(kk)=out(kk)+ring(xys(1,lx(kk)),xys(2,lx(kk)))*rw*w
        end do
      end do
      end subroutine tpts

c The share of source i near the target with points of its own,
c s = s0 + d tan(a) on both sides of its foot s0, mm times the panels
c of at most da
      real (kind=R8) function near(i,mm)
      integer, intent(in) :: i, mm
      integer side, npan, ip, kg
      real (kind=R8) :: s0, dd, aa, ab, hp, a, t
      near=0.0_R8
      s0=sf(i)*el
      dd=max(sd(i),1.0e-9_R8*el)
      do side=1,2
        if(side.eq.1) then
          aa=atan(-s0/dd)
          ab=0.0_R8
        else
          aa=0.0_R8
          ab=atan((el-s0)/dd)
        end if
        if(ab.le.aa) cycle
        npan=mm*max(1,ceiling((ab-aa)/da))
        hp=(ab-aa)/real(npan,R8)
        do ip=1,npan
          do kg=1,8
            a=aa+hp*(real(ip,R8)-0.5_R8+0.5_R8*xg(kg))
            t=(s0+dd*tan(a))/el
            rw=ra+t*(rb-ra)
            zw=za+t*(zb-za)
            if(rw.le.0.0_R8) cycle
            near=near+ring(xys(1,i),xys(2,i))*rw*0.5_R8*hp*wg(kg)*
     .        dd/cos(a)**2
          end do
        end do
      end do
      near=near/(2.0_R8*pi)
      end function near

c Distance dist of (r,z) to the target segment and its foot ff (0 .. 1
c along it)
      subroutine foot(r,z,dist,ff)
      real (kind=R8), intent(in) :: r, z
      real (kind=R8), intent(out) :: dist, ff
      ff=((r-ra)*(rb-ra)+(z-za)*(zb-za))/(el*el)
      ff=max(0.0_R8,min(1.0_R8,ff))
      dist=sqrt((r-ra-ff*(rb-ra))**2+(z-za-ff*(zb-za))**2)
      end subroutine foot

c asinh of x >= 0
      real (kind=R8) function ash(x)
      real (kind=R8), intent(in) :: x
      ash=log(x+sqrt(x*x+1.0_R8))
      end function ash

c int_0^pi |cos|/d**2 dphi over the visible points of the ring (r,z)
c from the wall point (rw,zw): the stretches of cos(phi) hidden by the
c segments, sorted from cos(phi) = 1 down, their union; the visible
c rest integrated in u
      real (kind=R8) function ring(r,z)
      real (kind=R8), intent(in) :: r, z
      integer ii, kk, mm, nk, nh
      real (kind=R8) :: ca, cb, cur
      ring=0.0_R8
      rs=r
      zs=z
      dz=zw-zs
      wd=min(pi,max(1.0e-5_R8,sqrt(((rs-rw)**2+dz*dz)/(rs*rw))))
c Segments that may cross the line: within its range of Z, below its
c largest R; the target segment too (a line may cross its surface of
c revolution elsewhere; its end on the target point is left out)
      zl=min(zs,zw)
      zh=max(zs,zw)
      rh=max(rs,rw)
      nk=0
      do kk=1,ne
        if(ezh(kk).lt.zl .or. ezl(kk).gt.zh .or.
     .     erl(kk).gt.rh) cycle
        nk=nk+1
        lk(nk)=kk
      end do
      nh=0
      do ii=1,nk
        kk=lk(ii)
        call hidden(es(1,kk),es(2,kk),es(3,kk),es(4,kk),ca,cb)
        if(cb.le.ca) cycle
c sorted by cb from the largest
        nh=nh+1
        mm=nh
        do while (mm.gt.1)
          if(hb(mm-1).ge.cb) exit
          ha(mm)=ha(mm-1)
          hb(mm)=hb(mm-1)
          mm=mm-1
        end do
        ha(mm)=ca
        hb(mm)=cb
      end do
      cur=1.0_R8
      do mm=1,nh
        if(hb(mm).lt.cur) ring=ring+stretch(cur,hb(mm))
        cur=min(cur,ha(mm))
        if(cur.le.-1.0_R8) return
      end do
      ring=ring+stretch(cur,-1.0_R8)
      end function ring

c The stretch of cos(phi), ca .. cb within -1 .. 1, hidden by the
c segment from (r1,z1) to (r2,z2) on the line from the ring (rs, zs) to
c the wall point (rw, zw): the heights of the line are within those of
c the segment for its parameter t in tl .. tu (0 < t < 1, away from
c the ends); there the R of the line equals Rseg(t) of the segment when
c cos(phi) = c(t) = (Rseg(t)**2 - (1-t)**2 rs**2 - t**2 rw**2) /
c (2 t (1-t) rs rw), so the segment hides the cos between the extremes
c of c over tl .. tu (at the ends or where its derivative, a quadratic,
c vanishes); cb <= ca: none
      subroutine hidden(r1,z1,r2,z2,ca,cb)
      real (kind=R8), intent(in) :: r1, z1, r2, z2
      real (kind=R8), intent(out) :: ca, cb
      real (kind=R8) :: tl, tu, al, be, n0, n1, n2, d1, a0, a1, a2,
     .  disc, q, cmin, cmax, c, u1, u2, dze
      ca=1.0_R8
      cb=0.0_R8
      dze=z2-z1
      d1=2.0_R8*rs*rw
      if(abs(dz).gt.1.0e-12_R8) then
        if(abs(dze).gt.1.0e-12_R8) then
c R of the segment along the line: al + be t
          u1=(z1-zs)/dz
          u2=(z2-zs)/dz
          tl=max(teps,min(u1,u2))
          tu=min(tend,max(u1,u2))
          if(tu.le.tl) return
          be=(r2-r1)/dze*dz
          al=r1+(r2-r1)/dze*(zs-z1)
        else
c a plane annulus: crossed at one t, R between its ends
          u1=(z1-zs)/dz
          if(u1.le.teps .or. u1.ge.tend) return
          q=(1.0_R8-u1)**2*rs*rs+u1*u1*rw*rw
          c=d1*u1*(1.0_R8-u1)
          cmin=(min(r1,r2)**2-q)/c
          cmax=(max(r1,r2)**2-q)/c
          call clip(cmin,cmax,ca,cb)
          return
        end if
      else
c a horizontal line: the segment crossed at its height zs
        if(abs(dze).le.1.0e-12_R8) return
        if(zs.lt.min(z1,z2) .or. zs.gt.max(z1,z2)) return
        tl=teps
        tu=tend
        be=0.0_R8
        al=r1+(r2-r1)/dze*(zs-z1)
      end if
c c(t) = (n0 + n1 t + n2 t**2) / (d1 (t - t**2)), its derivative zero
c where a2 t**2 + a1 t + a0 = 0
      n0=al*al-rs*rs
      n1=2.0_R8*al*be+2.0_R8*rs*rs
      n2=be*be-rs*rs-rw*rw
      a2=n2*d1+n1*d1
      a1=2.0_R8*n0*d1
      a0=-n0*d1
      cmin=min(cfun(tl,al,be,d1),cfun(tu,al,be,d1))
      cmax=max(cfun(tl,al,be,d1),cfun(tu,al,be,d1))
      if(abs(a2).gt.1.0e-30_R8*(abs(a1)+abs(a0)+1.0e-300_R8)) then
        disc=a1*a1-4.0_R8*a2*a0
        if(disc.ge.0.0_R8) then
          q=-0.5_R8*(a1+sign(sqrt(disc),a1))
          u1=q/a2
          u2=a0/q
          if(q.eq.0.0_R8) u2=u1
          if(u1.gt.tl .and. u1.lt.tu) then
            c=cfun(u1,al,be,d1)
            cmin=min(cmin,c)
            cmax=max(cmax,c)
          end if
          if(u2.gt.tl .and. u2.lt.tu) then
            c=cfun(u2,al,be,d1)
            cmin=min(cmin,c)
            cmax=max(cmax,c)
          end if
        end if
      else if(a1.ne.0.0_R8) then
        u1=-a0/a1
        if(u1.gt.tl .and. u1.lt.tu) then
          c=cfun(u1,al,be,d1)
          cmin=min(cmin,c)
          cmax=max(cmax,c)
        end if
      end if
      call clip(cmin,cmax,ca,cb)
      return
      end subroutine hidden

c c(t) of hidden: the cos(phi) at which the line meets the R al + be t
      real (kind=R8) function cfun(t,al,be,d1)
      real (kind=R8), intent(in) :: t, al, be, d1
      cfun=((al+be*t)**2-(1.0_R8-t)**2*rs*rs-t*t*rw*rw)/
     .  (d1*t*(1.0_R8-t))
      end function cfun

c The hidden stretch cmin .. cmax of cos(phi) within -1 .. 1; cb <= ca:
c none
      subroutine clip(cmin,cmax,ca,cb)
      real (kind=R8), intent(in) :: cmin, cmax
      real (kind=R8), intent(out) :: ca, cb
      ca=1.0_R8
      cb=0.0_R8
      if(cmax.lt.-1.0_R8 .or. cmin.gt.1.0_R8) return
      ca=max(-1.0_R8,cmin)
      cb=min(1.0_R8,cmax)
      end subroutine clip

c Integral of cs/d2 dphi over the visible phi with cos(phi) from c1 down
c to c2, in u = asinh(phi/wd) (dphi = wd cosh(u) du): panels of at most
c du, 8 Gauss-Legendre points each; cs the |cos| of the line to the
c segment normal, d2 its length squared
      real (kind=R8) function stretch(c1,c2)
      real (kind=R8), intent(in) :: c1, c2
      integer jp, jg, np
      real (kind=R8) :: u1, u2, hh, u, phi, vx, vy, vz, d2, cs, eu
      stretch=0.0_R8
      u1=ash(acos(c1)/wd)
      u2=ash(acos(c2)/wd)
      if(u2.le.u1) return
      np=max(1,ceiling((u2-u1)/du))
      hh=(u2-u1)/real(np,R8)
      vz=zs-zw
      do jp=1,np
        do jg=1,8
          u=u1+hh*(real(jp,R8)-0.5_R8+0.5_R8*xg(jg))
          eu=exp(u)
          phi=0.5_R8*wd*(eu-1.0_R8/eu)
          vx=rs*cos(phi)-rw
          vy=rs*sin(phi)
          d2=vx*vx+vy*vy+vz*vz
          cs=abs(vx*xn+vz*zn)/sqrt(d2)
          stretch=stretch+0.5_R8*hh*wg(jg)*cs/d2*0.5_R8*wd*
     .      (eu+1.0_R8/eu)
        end do
      end do
      end function stretch

      end subroutine rad3dm
