      subroutine b2live (ended, itim, tim, dtim, tally, nCv, nFc, ns,
     &                   geo, mpg, state, state_ext, switch)
#if ( defined(SOLPS_LIVE) && !defined(FIXED_POINT) )
      use b2mod_types
      use b2mod_constants
      use b2mod_subsys
      use b2mod_switches
      use b2mod_tallies
      use b2mod_diag
      use b2us_geo
      use b2us_map
      use b2us_plasma
      use b2us_io
      use b2mod_live
      implicit none
      logical, intent(in) :: ended
      integer, intent(in) :: itim, tally, nCv, nFc, ns
      real (kind=R8), intent(in) :: tim, dtim
      type (geometry), intent(in) :: geo
      type (mapping), intent(in) :: mpg
      type (B2State), intent(inout) :: state
      type (B2StateExt), intent(in) :: state_ext
      type (switches), intent(in) :: switch
*     ------------------------------------------------------------------
*     B2LIVE copies the results of the time step itim into the memory
*     shared with solpsviewer, when it follows the run and a new copy is
*     due (see b2mod_live): the contents of b2fplasma and b2fstate, the
*     corrections of b2ftrack, the arrays of fort.44 and fort.46 (eir:,
*     same names and order) and the tallies of b2tallies.nc (tal:).
*     ended: the run has come to its end, the connection is closed.
*     ------------------------------------------------------------------
      integer is
      real (kind=R8), allocatable :: w1(:), w2(:,:)
      external tallies, live_eirene
*     ------------------------------------------------------------------
      call live_connect
      if (.not.live_on) return
      if (.not.ended) then
        if (.not.live_due(itim)) return
      endif
      call subini ('b2live')
      call live_start
      call write_b2fstate (live_unit, nCv, nFc, ns, state)
      call write_b2fplasma (live_unit, nCv, nFc, ns, state)
*   ..the corrections of the step (b2ftrack has them)
      call live_put (nCv*ns, state%dv%corpa, 'corpa')
      call live_put (nCv*ns, state%dv%corua, 'corua')
      call live_put (nCv, state%dv%corut, 'corut')
      call live_put (nCv, state%dv%corte, 'corte')
      call live_put (nCv, state%dv%corti, 'corti')
      call live_put (nCv, state%dv%corpo, 'corpo')
#ifdef B25_EIRENE
      if (switch%use_eirene.ne.0) call live_eirene
#endif
*   ..the first call of tallies, which prepares them, is the one of the
*     first time step
      if (tally.gt.0) then
        live_sums = .true.
        call tallies (ns,tim,mpg,geo,state,state_ext,switch)
        live_sums = .false.
        allocate (w1(0:mpg%nnreg(0)), w2(0:mpg%nnreg(0),0:ns-1))
        call live_put (size(rsanareg),rsanareg,'tal:rsanareg')
        call live_put (size(rsahireg),rsahireg,'tal:rsahireg')
        call live_put (size(rsamoreg),rsamoreg,'tal:rsamoreg')
        call live_put (size(rranareg),rranareg,'tal:rranareg')
        call live_put (size(rrahireg),rrahireg,'tal:rrahireg')
        call live_put (size(rramoreg),rramoreg,'tal:rramoreg')
        call live_put (size(rqahereg),rqahereg,'tal:rqahereg')
        call live_put (size(rqradreg),rqradreg,'tal:rqradreg')
        call live_put (size(rqbrmreg),rqbrmreg,'tal:rqbrmreg')
        call live_put (size(rcxnareg),rcxnareg,'tal:rcxnareg')
        call live_put (size(rcxhireg),rcxhireg,'tal:rcxhireg')
        call live_put (size(rcxmoreg),rcxmoreg,'tal:rcxmoreg')
        call live_put (size(fnareg),fnareg,'tal:fnareg')
        call live_put (size(fhireg),fhireg,'tal:fhireg')
        call live_put (size(fhereg),fhereg,'tal:fhereg')
        call live_put (size(fhpreg),fhpreg,'tal:fhpreg')
        call live_put (size(fhmreg),fhmreg,'tal:fhmreg')
        call live_put (size(fchreg),fchreg,'tal:fchreg')
        call live_put (size(fhtreg),fhtreg,'tal:fhtreg')
        call live_put (size(fhjreg),fhjreg,'tal:fhjreg')
        call live_put (size(qconvireg),qconvireg,'tal:qconvireg')
        call live_put (size(qconvereg),qconvereg,'tal:qconvereg')
        call live_put (size(b2stbr_sna_reg),b2stbr_sna_reg,
     &                 'tal:b2stbr_sna_reg')
        call live_put (size(b2stbr_smo_reg),b2stbr_smo_reg,
     &                 'tal:b2stbr_smo_reg')
        call live_put (size(b2stbr_sne_reg),b2stbr_sne_reg,
     &                 'tal:b2stbr_sne_reg')
        call live_put (size(b2stbr_she_reg),b2stbr_she_reg,
     &                 'tal:b2stbr_she_reg')
        call live_put (size(b2stbr_shi_reg),b2stbr_shi_reg,
     &                 'tal:b2stbr_shi_reg')
        call live_put (size(b2stbr_sch_reg),b2stbr_sch_reg,
     &                 'tal:b2stbr_sch_reg')
        call live_put (size(b2stbc_sna_reg),b2stbc_sna_reg,
     &                 'tal:b2stbc_sna_reg')
        call live_put (size(b2stbc_smo_reg),b2stbc_smo_reg,
     &                 'tal:b2stbc_smo_reg')
        call live_put (size(b2stbc_sne_reg),b2stbc_sne_reg,
     &                 'tal:b2stbc_sne_reg')
        call live_put (size(b2stbc_she_reg),b2stbc_she_reg,
     &                 'tal:b2stbc_she_reg')
        call live_put (size(b2stbc_shi_reg),b2stbc_shi_reg,
     &                 'tal:b2stbc_shi_reg')
        call live_put (size(b2stbc_sch_reg),b2stbc_sch_reg,
     &                 'tal:b2stbc_sch_reg')
        call live_put (size(b2stbm_sna_reg),b2stbm_sna_reg,
     &                 'tal:b2stbm_sna_reg')
        call live_put (size(b2stbm_smo_reg),b2stbm_smo_reg,
     &                 'tal:b2stbm_smo_reg')
        call live_put (size(b2stbm_sne_reg),b2stbm_sne_reg,
     &                 'tal:b2stbm_sne_reg')
        call live_put (size(b2stbm_she_reg),b2stbm_she_reg,
     &                 'tal:b2stbm_she_reg')
        call live_put (size(b2stbm_shi_reg),b2stbm_shi_reg,
     &                 'tal:b2stbm_shi_reg')
        call live_put (size(b2stbm_sch_reg),b2stbm_sch_reg,
     &                 'tal:b2stbm_sch_reg')
        call live_put (size(b2sext_sna_reg),b2sext_sna_reg,
     &                 'tal:b2sext_sna_reg')
        call live_put (size(b2sext_smo_reg),b2sext_smo_reg,
     &                 'tal:b2sext_smo_reg')
        call live_put (size(b2sext_sne_reg),b2sext_sne_reg,
     &                 'tal:b2sext_sne_reg')
        call live_put (size(b2sext_she_reg),b2sext_she_reg,
     &                 'tal:b2sext_she_reg')
        call live_put (size(b2sext_shi_reg),b2sext_shi_reg,
     &                 'tal:b2sext_shi_reg')
        call live_put (size(b2sext_sch_reg),b2sext_sch_reg,
     &                 'tal:b2sext_sch_reg')
        do is = 0, ns-1
          w2(:,is) = nareg(:,is)/volreg(:)
        enddo
        call live_put (size(w2),w2,'tal:nareg')
        w1 = tereg/nereg/qe
        call live_put (size(w1),w1,'tal:tereg')
        w1 = nereg/volreg
        call live_put (size(w1),w1,'tal:nereg')
        w1 = ne2reg/volreg
        call live_put (size(w1),w1,'tal:ne2reg')
        w1 = tireg/nireg/qe
        call live_put (size(w1),w1,'tal:tireg')
        w1 = nireg/volreg
        call live_put (size(w1),w1,'tal:nireg')
        w1 = poreg/volreg
        call live_put (size(w1),w1,'tal:poreg')
        call live_put (size(volreg),volreg,'tal:volreg')
        call live_put (size(b2bremreg),b2bremreg,'tal:b2bremreg')
        call live_put (size(b2radreg),b2radreg,'tal:b2radreg')
        call live_put (size(b2qie),b2qie,'tal:b2qie')
        call live_put (size(b2divue),b2divue,'tal:b2divue')
        call live_put (size(b2divua),b2divua,'tal:b2divua')
        call live_put (size(b2exbe),b2exbe,'tal:b2exbe')
        call live_put (size(b2exba),b2exba,'tal:b2exba')
        call live_put (size(b2visa),b2visa,'tal:b2visa')
        call live_put (size(b2joule),b2joule,'tal:b2joule')
        call live_put (size(b2fraa),b2fraa,'tal:b2fraa')
        call live_put (size(b2str),b2str,'tal:b2str')
        call live_put (size(b2wrong1),b2wrong1,'tal:b2wrong1')
        call live_put (size(b2wrong2),b2wrong2,'tal:b2wrong2')
        call live_put (size(b2wrong3),b2wrong3,'tal:b2wrong3')
        call live_put (size(b2she),b2she,'tal:b2she')
        call live_put (size(b2shi),b2shi,'tal:b2shi')
        call live_put (size(b2she0),b2she0,'tal:b2she0')
        call live_put (size(b2shi0),b2shi0,'tal:b2shi0')
        call live_put (size(resco_reg),resco_reg,'tal:resco_reg')
        call live_put (size(resmo_reg),resmo_reg,'tal:resmo_reg')
        call live_put (size(reshe_reg),reshe_reg,'tal:reshe_reg')
        call live_put (size(reshi_reg),reshi_reg,'tal:reshi_reg')
        call live_put (size(resmt_reg),resmt_reg,'tal:resmt_reg')
        call live_put (size(respo_reg),respo_reg,'tal:respo_reg')
        call live_put (size(rdneureg),rdneureg,'tal:rdneureg')
        deallocate (w1, w2)
      endif
      call live_stop (itim, tim, dtim)
      if (ended) call live_disconnect (.true.)
      call subend ()
      return
#endif
      end subroutine b2live

#if ( defined(SOLPS_LIVE) && defined(B25_EIRENE) && !defined(FIXED_POINT) )
      subroutine live_eirene
      use b2mod_types
      use b2mod_live
      use eirmod_parmmod
      use eirmod_comusr
      use eirmod_cestim
      use eirmod_clgin
      use eirmod_cadgeo
      use eirmod_clogau
      use eirmod_comsou
      use eirmod_ccoupl
      use eirmod_eirbra
     & , only : ncvtot
      use eirmod_wneutrals
      implicit none
*     ------------------------------------------------------------------
*     LIVE_EIRENE copies the results of the last call of Eirene into the
*     memory shared with solpsviewer, in the order and with the names of
*     fort.44 and fort.46 (see write_f44). Names, geometry and types of
*     the surfaces do not change and are left to those files.
*     ------------------------------------------------------------------
      integer k, n, nsp, nel, off, j0
      character*32 title
*     ------------------------------------------------------------------
      if (.not.allocated(dab2)) return
*   ..on the cells of B2.5
      call put_cells ('dab2',dab2,natmi)
      call put_cells ('tab2',tab2,natmi)
      call put_cells ('dmb2',dmb2,nmoli)
      call put_cells ('tmb2',tmb2,nmoli)
      call put_cells ('dib2',dib2,nioni)
      call put_cells ('tib2',tib2,nioni)
      call put_cells ('rfluxa',rfluxa,natmi)
      call put_cells ('rfluxm',rfluxm,nmoli)
      call put_cells ('pfluxa',pfluxa,natmi)
      call put_cells ('pfluxm',pfluxm,nmoli)
      call put_cells ('refluxa',refluxa,natmi)
      call put_cells ('refluxm',refluxm,nmoli)
      call put_cells ('pefluxa',pefluxa,natmi)
      call put_cells ('pefluxm',pefluxm,nmoli)
      call put_cells ('emiss',emiss,1)
      call put_cells ('emissmol',emissmol,1)
      call put_cells ('srcml',srcml,nmoli)
      call put_cells ('edissml',edissml,nmoli)
      call put_cells ('eneutrad',eneutrad,natmi)
      call put_cells ('emolrad',emolrad,nmoli)
      call put_cells ('eionrad',eionrad,nioni)
      call put_cells ('erecrad',erecrad,nfla)
      do k = 0, nstrai
        if (k.gt.0 .and. nstrai.le.1) exit
        call put_surf ('wldnek',wldnek(1,k),1)
        call put_surf ('wldnep',wldnep(1,k),1)
        call put_surf ('wldna',wldna(1,1,k),natmi)
        call put_surf ('ewlda',ewlda(1,1,k),natmi)
        if (nmoli.gt.0) call put_surf ('wldnm',wldnm(1,1,k),nmoli)
        if (nmoli.gt.0) call put_surf ('ewldm',ewldm(1,1,k),nmoli)
        call put_surf ('wldra',wldra(1,1,k),natmi)
        if (nmoli.gt.0) call put_surf ('wldrm',wldrm(1,1,k),nmoli)
        call put_surf ('wldpp',wldpp(1,1,k),nfla)
        call put_surf ('wldpa',wldpa(1,1,k),natmi)
        if (nmoli.gt.0) call put_surf ('wldpm',wldpm(1,1,k),nmoli)
        call put_surf ('wldpeb',wldpeb(1,k),1)
        call put_surf ('wldspt',wldspt(1,k),1)
        call put_surf ('wldspta',wldspta(1,1,k),natmi)
        if (nmoli.gt.0)
     &    call put_surf ('wldsptm',wldsptm(1,1,k),nmoli)
      enddo
*   ..resolved on the surfaces, and the fields by stratum
      if (.not.nlwrmsh) return
      call put_species ('wlabsrp',wlabsrp,size(wlabsrp,1))
      call put_species ('wlpump',wlpump,size(wlpump,1))
      if (allocated(wldna_res)) then
        call live_put (size(wldna_res),wldna_res,'eir:wldna_res')
        call live_put (size(wldnm_res),wldnm_res,'eir:wldnm_res')
        call live_put (size(ewlda_res),ewlda_res,'eir:ewlda_res')
        call live_put (size(ewldm_res),ewldm_res,'eir:ewldm_res')
        call live_put (size(ewldea_res),ewldea_res,'eir:ewldea_res')
        call live_put (size(ewldem_res),ewldem_res,'eir:ewldem_res')
        call live_put (size(ewldrp_res),ewldrp_res,'eir:ewldrp_res')
        call live_put (size(ewldmr_res),ewldmr_res,'eir:ewldmr_res')
        call live_put (size(wldspt_res),wldspt_res,'eir:wldspt_res')
        call live_put (size(wldspta_res),wldspta_res,'eir:wldspta_res')
        call live_put (size(wldsptm_res),wldsptm_res,'eir:wldsptm_res')
        call live_put (size(ewldt_res),ewldt_res,'eir:ewldt_res')
        j0 = 0
        call put_res ('A',natmi)
        call put_res ('M',nmoli)
        call put_res ('I',nioni)
        call put_res ('P',nfla)
      endif
      if (allocated(wlstra)) then
        do k = 0, nstrai
          do n = 1, nwlstra
            if (k.eq.0 .and. (n.lt.nwlstra_new .or.
     &          n.gt.nwlstra_res+3)) cycle
            call wlstra_field (n, nsp, nel, off)
            if (nsp*nel.eq.0) cycle
            title = wlstra_name(n)
            if (k.gt.0 .and. index(title,'(').gt.0) then
              write (title,'(2a,i0,a)') trim(title),',',k,')'
            else if (k.gt.0 .or. n.gt.nwlstra_res) then
              write (title,'(2a,i0,a)') trim(title),'(',k,')'
            endif
            if (n.le.nwlstra_res) then
              call live_put (nsp*nel,wlstra(off+1,k),'eir:'//title)
            else
              call put_species (title,wlstra(off+1,k),nsp)
            endif
          enddo
        enddo
      endif
*   ..on the triangles
      if (lpdena) call put_triangles ('pdena',pdena,natmi)
      if (lpdenm) call put_triangles ('pdenm',pdenm,nmoli)
      if (lpdeni) call put_triangles ('pdeni',pdeni,nioni)
      if (ledena) call put_triangles ('edena',edena,natmi)
      if (ledenm) call put_triangles ('edenm',edenm,nmoli)
      if (ledeni) call put_triangles ('edeni',edeni,nioni)
      if (lvxdena) call put_triangles ('vxdena',vxdena,natmi)
      if (lvxdenm) call put_triangles ('vxdenm',vxdenm,nmoli)
      if (lvxdeni) call put_triangles ('vxdeni',vxdeni,nioni)
      if (lvydena) call put_triangles ('vydena',vydena,natmi)
      if (lvydenm) call put_triangles ('vydenm',vydenm,nmoli)
      if (lvydeni) call put_triangles ('vydeni',vydeni,nioni)
      if (lvzdena) call put_triangles ('vzdena',vzdena,natmi)
      if (lvzdenm) call put_triangles ('vzdenm',vzdenm,nmoli)
      if (lvzdeni) call put_triangles ('vzdeni',vzdeni,nioni)
      return

      contains

      subroutine put_cells (name, a, m)
*     m species on the cells of B2.5
      character*(*), intent(in) :: name
      integer, intent(in) :: m
      real (kind=R8), intent(in) :: a(*)
      call live_put (ncvp*m,a,'eir:'//name)
      end subroutine put_cells

      subroutine put_surf (name, a, m)
*     m species on the surfaces, stratum k: the additional surfaces,
*     then the non-default standard ones
      character*(*), intent(in) :: name
      integer, intent(in) :: m
      real (kind=R8), intent(in) :: a(nlimps,*)
      real (kind=R8) :: w(nlimi+nstsi,m)
      character*32 full
      w(1:nlimi,:) = a(1:nlimi,1:m)
      w(nlimi+1:,:) = a(nlim+1:nlim+nstsi,1:m)
      write (full,'(3a,i0,a)') 'eir:',name,'(',k,')'
      call live_put (size(w),w,full)
      end subroutine put_surf

      subroutine put_species (name, a, m)
*     the same with the species first; without a name of its own for the
*     species one array for each kind, as in fort.44
      character*(*), intent(in) :: name
      integer, intent(in) :: m
      real (kind=R8), intent(in) :: a(m,*)
      real (kind=R8) :: w(m,nlimi+nstsi)
      integer :: i, j, num(4)
      w(:,1:nlimi) = a(:,1:nlimi)
      w(:,nlimi+1:) = a(:,nlim+1:nlim+nstsi)
      if (name.ne.'wlabsrp' .and. name.ne.'wlpump') then
        call live_put (size(w),w,'eir:'//name)
        return
      endif
      num = (/ natmi, nmoli, nioni, nfla /)
      j = 0
      do i = 1, 4
        call live_put (num(i)*(nlimi+nstsi),w(j+1:j+num(i),:),
     &                 'eir:'//name//'('//'AMIP'(i:i)//')')
        j = j+num(i)
      enddo
      end subroutine put_species

      subroutine put_res (kind, m)
*     wlpump_res of m species
      character*1, intent(in) :: kind
      integer, intent(in) :: m
      call live_put (m*size(wlpump_res,2),wlpump_res(j0+1:j0+m,:),
     &               'eir:wlpump_res('//kind//')')
      j0 = j0+m
      end subroutine put_res

      subroutine put_triangles (name, a, m)
*     m species on the triangles
      character*(*), intent(in) :: name
      integer, intent(in) :: m
      real (kind=R8), intent(in) :: a(:,:)
      real (kind=R8), allocatable :: w(:,:)
      integer i, j
      if (m.le.0) return
      allocate (w(ncvtot,m))
      do j = 1, m
        do i = 1, ncvtot
          w(i,j) = a(j,i)
        enddo
      enddo
      call live_put (size(w),w,'eir:'//name)
      deallocate (w)
      end subroutine put_triangles

      end subroutine live_eirene
#endif
