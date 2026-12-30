*-----------------------------------------------------------------------
*.specification

      subroutine b2tqna (nCv, nFc, nVx, ns, nscx, nscxmax, iscx, ismain,
     &   switch, geo, mpg, pl, dv, rt, st_ext, dna0, dpa0, vla0, vma0,
     &   vsa0, hci0, hcn0, hcib, hce0, sig0, alf0, hvi0, hve0, dkt0,
     &   dzt0, dna_ExB, hce_ExB, hci_ExB)
      use b2mod_types
      use b2mod_math
      use b2mod_transport_namelist
      use b2mod_input_profile
      use b2mod_constants
      use b2mod_time
      use b2mod_b2cmpa
      use b2mod_b2cmpt
      use b2mod_b2cmpb
      use b2mod_user_namelist
     , , only : omp, ft_omp
      use b2mod_switches
      use b2us_geo
      use b2us_map
      use b2us_plasma
      use b2mod_ad
     & , only : ncall_b2tqna
#ifndef FIXED_POINT
      use b2mod_transport_fit
     & , only : set_transport_fit
#endif
#ifndef NAGFOR
! csc The following are not necessary for computation but are needed
!     for adjoint AD to avoid side-effect variables
      use b2mod_ad
     & , only : my_out_folder,
#ifdef DBG
     &          my_out_sf,                                              !srv 27.06.21
#endif
     &          ncall_transp_keps
#endif
      use b2mod_subsys
      implicit none
*   ..input arguments (unchanged on exit)
      integer, intent (in) :: nCv, nFc, nVx, ns,
     *  nscx, nscxmax, iscx(0:nscxmax-1), ismain
      type (switches), intent (inout) :: switch
      type (geometry), intent (in) :: geo
      type (mapping), intent (in) :: mpg
      type (B2Plasma), intent (in) :: pl
      type (B2Derivatives), intent (inout) :: dv
      type (B2Rates), intent (in) :: rt
      type (B2StateExt), intent (in) :: st_ext
*   ..output arguments (unspecified on entry)
      real (kind=R8) ::
     *  dna0(nCv,0:ns-1), dpa0(nCv,0:ns-1),
     &  vla0(nCv,0:1,0:ns-1), vsa0(nCv,0:ns-1),
     &  hci0(nCv), hcn0(nCv), hcib(nCv,0:ns-1),
     &  vma0(nCv,0:1,0:ns-1)                              !srv 15.12.05
      real (kind=R8) ::
     *  hce0(nCv), sig0(nCv), alf0(nCv),
     &  hvi0(nCv,0:1), hve0(nCv,0:1), dkt0(nCv), dzt0(nCv),
     &  dna_ExB(nCv), hce_ExB(nCv), hci_ExB(nCv)
*   ..workspace arguments (unspecified on entry and on exit)
      real (kind=R8) ::
     *  wrk0(nCv)
*-----------------------------------------------------------------------
*.documentation
*
*  1. purpose
*
*     B2TQNA computes the anomalous contributions to the transport
*     coefficients.
*
*
*  3. description (see also routine b2cdca)
*
*     This routine computes the anomalous contributions to the following
*     transport coefficients.
*     - dna: particle transport coefficients for grad(na).
*     - dpa: particle transport coefficients for grad(pa).
*     - vla: anomalous velocity.
*     - vma: anomalous velocity in parallel momentum balance equation. !srv 15.12.05
*     - vsa: viscosity.
*     - hci: atom thermal conductivity.
*     - hce: electron thermal conductivity.
*     - sig: electrical conductivity.
*     - alf: thermo-electric coefficient.
*     - hvi0: all atom thermal strange velocity.
*     - hve0: electron thermal strange velocity.
*     These coefficients occur in the equations as indicated below.
*     Particle transport.
*       fnax(is) = -dna0(is)*(d/dx)na(is)-dpa0(is)*(d/dx)pa(is)+
*         vla0*na(is)
*       fnay(is) = -dna0(is)*(d/dy)na(is)-dpa0(is)*(d/dy)pa(is)+
*         vla0*na(is)
*     Parallel momentum transport.
*       momx(is) = na(is)*up(is)*vma0 - vsa0(is)*(d/dx)up(is)     !srv 15.12.05
*       momy(is) = na(is)*up(is)*vma0 - vsa0(is)*(d/dy)up(is)     !srv 15.12.05
*     Atom heat flux.
*       fhix = -hci0*(d/dx)ti+hvi0*na*ti
*       fhiy = -hci0*(d/dy)ti+hvi0*na*ti
*     Electron heat flux.
*       fhex = alf0*te*ehx-hce0*(d/dx)te+hve0*ne*te
*       fhey = alf0*te*ehy-hce0*(d/dy)te+hve0*ne*te
*     Electric current.
*       fchx = sig0*ehx-alf0*(d/dx)te
*       fchy = sig0*ehy-alf0*(d/dy)te
*     Here, ehx and ehy are the components of the modified electric
*     field: ehx = -(d/dx)po+(1/(qe*ne))*(d/dx)(ne*te),
*     ehy = -(d/dy)po+(1/(ne*te))*(d/dy)(ne*te). See Balescu /1/.
*     The particle and parallel momentum transport is a property of
*     each atomic species, the other transport laws involve summation
*     over all species.
*
*
*-----------------------------------------------------------------------
*.declarations

*   ..local variables
      integer iCv, iFt, is, ic, k
      logical lpfr, ldivc
      character chns*3                                            !srv 10.11.09
      real (kind=R8) ::
     *  df0, dfvsb, dfhcb, dfhce, dfsig, dfalf,
     1  dcx, dion, vcx, lcx, lion, din, dnn,
     1  poloidal_scale_factor, signx, signy
      real (kind=R8) ::
     *  min_df0_tmp, max_df0_tmp, tav
      integer elm_count
      logical catch_up
*   ..procedures
      intrinsic sqrt
      external xertst, sfill, ipgeti, ipgetr
*   ..initialisation
*-----------------------------------------------------------------------
*.computation
* ..preliminaries
*   ..subprogram start-up calls
      call subini ('b2tqna')
*   ..set internal parameters on first call
      if (ncall_b2tqna.eq.0) then
        if(switch%b2tqna_transport_namelist.eq.1) then
          call write_b2mod_transport_namelist
          if(transport_time_mod.gt.0.0_R8) then
            elm_count=int(tim/transport_time_mod)
          else
            elm_count=0
          endif
          if(transport_time_mod.gt.0.0_R8) then
            catch_up=transport_time_switch.gt.0.0_R8.and.
     .       mod(tim,transport_time_mod).ge.transport_time_switch
          else if (transport_time_switch.gt.0.0_R8) then
            catch_up=tim.ge.transport_time_switch
          else
            catch_up=.false.
          end if
          do while(catch_up)
            write(*,*) 'b2tqna: catching up ...'
            call read_b2mod_transport_namelist
            call write_b2mod_transport_namelist
            if(transport_time_mod.gt.0.0_R8) then
              catch_up=transport_time_switch.gt.0.0_R8.and.
     1         mod(tim,transport_time_mod).ge.transport_time_switch
            else if (transport_time_switch.gt.0.0_R8) then
              catch_up=tim.ge.transport_time_switch
            else
              catch_up=.false.
            endif
          enddo
        endif
        if(switch%b2tqna_ballooning.ne.0.0_R8.and.
     &     switch%b2tqna_bb_ref.eq.0.0_R8) then
          switch%b2tqna_bb_ref=sum(geo%cvBb(:,3))/real(nCv,R8)
          write(*,*) 'b2tqna: bb_ref set to ',switch%b2tqna_bb_ref
        endif
      else
        if(switch%b2tqna_transport_namelist.eq.1) then
          if(transport_time_mod.gt.0.0_R8) then
            write(*,*) 'ELM: ',tim,mod(tim,transport_time_mod),
     1       transport_time_switch,int(tim/transport_time_mod),elm_count
            catch_up=
     1      (mod(tim,transport_time_mod).ge.transport_time_switch.and.
     1       transport_time_switch.gt.0.0_R8).or.
     2       int(tim/transport_time_mod).gt.elm_count
          else if (transport_time_switch.gt.0.0_R8) then
            catch_up=tim.ge.transport_time_switch
            if(catch_up) write(*,'(a,a)')
     .       'Switching to next transport namelist file ',
     .        trim(transport_filename)
          else
            catch_up=.false.
          end if
          if(catch_up) then
            if(transport_time_mod.gt.0.0_R8)
     >       elm_count=int(tim/transport_time_mod)
            call read_b2mod_transport_namelist
            call write_b2mod_transport_namelist
          endif
        endif
      endif
*   ..test nCv, nFc, ns
      call xertst (0.lt.nCv.and.0.lt.nFc, 'faulty argument nCv, nFc')
      call xertst (1.le.ns, 'faulty argument ns')
*   ..extensive tests on first few calls
      if (ncall_b2tqna.lt.3) then
*    ..test bb
       call b2xvsg (nFc, geo%fcBb(1,3), 1, 'bb3', '.gt.')
*    ..test state
       call b2xvsg (nCv*ns, pl%na, 1, 'na', '.gt.')
       call b2xvsg (nCv, pl%te, 1, 'te', '.gt.')
       call b2xvsg (nCv, pl%ti, 1, 'ti', '.gt.')
       call b2xvsg (nCv*2, dv%ni, 1, 'ni', '.gt.')
       call b2xvsg (nCv, dv%ne, 1, 'ne', '.gt.')
       call b2xvsg (nCv, dv%ne2, 1, 'ne2', '.gt.')
      endif

*   ..compute auxiliary wrk0
      wrk0 = sqrt(pl%ti/mp)
      if(switch%b2tqna_transport_namelist.eq.1) then
        do is = 0, ns-1
          if(.not.is_neutral(is)) then
* dna
            call transform_transport(flag_dna,parm_dna(is),cfdna(:,is))
* dpa
            call transform_transport(flag_dpa,parm_dpa(is),cfdpa(:,is))
* vla
            call transform_transport(flag_vla,parm_vla(is),cfvla(:,is))
* vsa
            call transform_transport(flag_vsa,parm_vsa(is),cfvsa(:,is))
* hci
            call transform_transport(flag_hci,parm_hci(is),cfhci(:,is))
          endif
        enddo
* hce
        call transform_transport(flag_hce,parm_hce,cfhce)
* sig
        call transform_transport(flag_sig,parm_sig,cfsig)
* alf
        call transform_transport(flag_alf,parm_alf,cfalf)
      endif
#ifdef PAR_OPT
      cfhce(0)   = par_opt_phys(1)                               !srv 05.04.09
      cfhci(0,1) = par_opt_phys(2)                               !srv 05.04.09
      cfdna(0,1) = par_opt_phys(3)
      cfvsa(0,1) = cfdna(0,1)                                    !srv 22.07.10
#endif
* ..compute anomalous transport coefficients
*   ..compute dna0, dpa0, vla0, vma0, vsa0, hci0
*     (initialise hci0 to 0)
      call sfill (nCv, 0.0_R8, hci0, 1)
      call sfill (nCv, 0.0_R8, hcn0, 1)
      call sfill (nCv*ns, 0.0_R8, dna0, 1)
      call sfill (nCv*ns, 0.0_R8, dpa0, 1)
      call sfill (nCv*ns*2, 0.0_R8, vla0, 1)
      call sfill (nCv*ns, 0.0_R8, vsa0, 1)
      call sfill (nCv*ns, 0.0_R8, hcib, 1)
      call sfill (nCv*ns*2, 0.0_R8, vma0, 1)
      call sfill (nCv, 0.0_R8, hce0, 1)
      call sfill (nCv, 0.0_R8, sig0, 1)
      call sfill (nCv, 0.0_R8, alf0, 1)
      call sfill (nCv*2, 0.0_R8, hvi0, 1)
      call sfill (nCv*2, 0.0_R8, hve0, 1)
      call sfill (nCv, 0.0_R8, dkt0, 1)
      call sfill (nCv, 0.0_R8, dzt0, 1)
      call sfill (nCv, 0.0_R8, dna_ExB, 1)
      call sfill (nCv, 0.0_R8, hce_ExB, 1)
      call sfill (nCv, 0.0_R8, hci_ExB, 1)
      do is = 0, ns-1
        k=-1
        max_df0_tmp=0.0_R8
        min_df0_tmp=1.0e30_R8
        if (is_neutral(is).and.nint(zn(is)).eq.1) then
          k=0
          do while (iscx(k).ne.is .and. k.lt.nscx)
            k = k+1
          enddo
          call xertst (k.lt.nscx, 'CX species index not found!')
        endif
        do iCv = 1, nCv
          iFt = mpg%cvFt(iCv)
*      ..compute auxiliary quantity df0
          if (cfdf0(2,is).eq.0.0_R8) then
            df0 = cfdf0(0,is)+cfdf0(1,is)/
     &       ((dv%ni(iCv,0)+st_ext%ni(iCv,0))/1.0e20_R8)
          else
            df0 = cfdf0(0,is)+cfdf0(1,is)/
     &       ((dv%ni(iCv,0)+st_ext%ni(iCv,0))/1.0e20_R8)+
     &       (cfdf0(2,is)/sqrt(am(is)))*wrk0(iCv)/
     &       (cfdf0(3,is)*(dv%ni(iCv,0)+st_ext%ni(iCv,0))+
     &        cfdf0(4,is)*dv%ne(iCv))
          endif
          if(switch%b2tqna_new_df0.eq.1) then
            if(is_neutral(is)) then
              dcx=0.0_R8
              vcx=0.0_R8
              lcx=1.0e30_R8
              if (k.ge.0) then
                tav = (pl%ti(iCv)+pl%tn(iCv))/2.0_R8
                do ic = 0, ns-1
                  dcx = dcx + expu(rt%rlcx(iCv,0,ic,k) +
     &             rt%rlcx(iCv,1,ic,k)*log(tav/(am(is)*ev)))
                  vcx = vcx +
     &             pl%na(iCv,ic) * expu(rt%rlcx(iCv,0,ic,k) +
     &             rt%rlcx(iCv,1,ic,k)*log(tav/(am(is)*ev)))
                enddo
                lcx=wrk0(iCv)/sqrt(am(is))/vcx
              end if
              dion=expu(
     2         rt%rlsa(iCv,0,is)+
     3         rt%rlsa(iCv,1,is)*log(pl%te(iCv)/ev))
              if (dion.gt.0.0_R8) then
                lion=wrk0(iCv)/sqrt(am(is))/dv%ne(iCv)/dion
              else
                lion=1.0e30_R8
              endif
              if (vcx.eq.0.0_R8 .and. dion.eq.0.0_R8) then
                din=1.0e30_R8
              else
                din=(wrk0(iCv)/sqrt(am(is)))**2/
     1           (vcx+dion*dv%ne(iCv))
              endif
c             if(lcx.gt.lion) then
c               din=lion*wrk0(iCv)/sqrt(am(is))
c             else
c               din=sqrt(lcx*lion)*wrk0(iCv)/sqrt(am(is))
c             endif
c-wrong(Bonnin,Owen)                dnn=1.0_R8/na(iCv,is)/2.0e-19_R8
c$$$              dnn=(wrk0(iCv)/sqrt(am(is)))/
c$$$     1         (na(iCv,is)/switch%neutral_sources_rescale)/2.0e-19_R8
cxpb Corrected for dimensionality
              dnn=1.0_R8/(pl%na(iCv,is)/
     &          switch%neutral_sources_rescale)/2.0e-19_R8
              if (switch%b2tqna_diagno.gt.1) then
                write(*,*) 'new_df0',
     1           iCv,is,lcx,lion,din,dnn,addup(din,dnn),df0
              else if (addup(din,dnn)/df0.gt.100.0_R8
     &         .and. switch%b2tqna_diagno.eq.1) then
                write(*,*) 'new_df0:problem',
     1           iCv,is,lcx,lion,din,dnn,addup(din,dnn),df0
              endif
              df0=addup(din,dnn)
            endif
          endif
          min_df0_tmp=min(min_df0_tmp,df0)
          max_df0_tmp=max(max_df0_tmp,df0)
          if(is_neutral(is)) df0=max(switch%b2tqna_min_df0,
     &                           min(switch%b2tqna_max_df0,df0))
*      ..compute dna0, dpa0, vla0, vma0
          dna0(iCv,is) = cfdna(0,is)+
     &     cfdna(1,is)/(max(1.0e-50_R8,dv%ne(iCv))/1.0e20_R8)+    ! dpc changed na(iCv,is) to ne(iCv)
     &     cfdna(2,is)*df0+
     &     cfdna(3,is)*6.25e-2_R8*pl%te(iCv)/ev/geo%cvBb(iCv,3)
          if(cfdna(7,is).ne.0.0_R8.and.ft_omp(iFt).ne.0)
     &     dna0(iCv,is) = dna0(iCv,is)*
     &      cfdna(7,is)*(geo%cvHy(iCv)/geo%cvHy(omp(ft_omp(iFt))))**2
          dpa0(iCv,is) =
     &     (1.0_R8/(rt%rza(iCv,is)*pl%te(iCv)+pl%ti(iCv)))*
     &     (cfdpa(0,is)+cfdpa(1,is)/
     &     (max(1.0e-50_R8,dv%ne(iCv))/1.0e20_R8)+    ! dpc changed na(iCv,is) to ne(iCv)
     &      cfdpa(2,is)*df0+
     &      cfdpa(3,is)*6.25e-2_R8*pl%te(iCv)/ev/geo%cvBb(iCv,3))
          if(cfdpa(7,is).ne.0.0_R8.and.ft_omp(iFt).ne.0)
     &     dpa0(iCv,is) = dpa0(iCv,is)*
     &      cfdpa(7,is)*(geo%cvHy(iCv)/geo%cvHy(omp(ft_omp(iFt))))**2
          vla0(iCv,0,is) = 0.0_R8
          vla0(iCv,1,is) = cfvla(0,is)+
     &     cfvla(1,is)/(max(1.0e-50_R8,dv%ne(iCv))/1.0e20_R8)+    ! dpc changed na(iCv,is) to ne(iCv)
     &     cfvla(2,is)*df0+
     &     cfvla(3,is)*6.25e-2_R8*pl%te(iCv)/ev/geo%cvBb(iCv,3)
          if(cfvla(7,is).ne.0.0_R8.and.ft_omp(iFt).ne.0)
     &     vla0(iCv,1,is) = vla0(iCv,1,is)*
     &      cfvla(7,is)*geo%cvHy(iCv)/geo%cvHy(omp(ft_omp(iFt)))
          if(.not.is_neutral(is)) then                             !srv 15.12.05 {
            vma0(iCv,0,is) = 0.0_R8
            vma0(iCv,1,is) = 0.0_R8
          else
            vma0(iCv,0,is) = 0.0_R8
!           vma0(iCv,1,is) = cfvma(0,is)
            vma0(iCv,1,is) = switch%b2tqna_cfvma                   !srv 15.12.05 }
          endif
*      ..compute dfvsb and dfhcb
*        (dfvsb and dfhcb specify effective diffusivities, of
*         dimension m**2/s, for the anomalous transport coefficients
*         vsa0 and hci0)
          dfvsb = cfvsa(0,is)+
     &     cfvsa(1,is)/(max(1.0e-50_R8,dv%ne(iCv))/1.0e20_R8)+    ! dpc changed na(iCv,is) to ne(iCv)
     &     cfvsa(2,is)*df0+
     &     cfvsa(3,is)*6.25e-2_R8*pl%te(iCv)/ev/geo%cvBb(iCv,3)
          if(cfvsa(7,is).ne.0.0_R8.and.ft_omp(iFt).ne.0)
     &     dfvsb = dfvsb*
     &      cfvsa(7,is)*(geo%cvHy(iCv)/geo%cvHy(omp(ft_omp(iFt))))**2
          dfhcb = cfhci(0,is)+
     &     cfhci(1,is)/(max(1.0e-50_R8,dv%ne(iCv))/1.0e20_R8)+    ! dpc changed na(iCv,is) to ne(iCv)
     &     cfhci(2,is)*df0+
     &     cfhci(3,is)*6.25e-2_R8*pl%te(iCv)/ev/geo%cvBb(iCv,3)
          if(cfhci(7,is).ne.0.0_R8.and.ft_omp(iFt).ne.0)
     &     dfhcb = dfhcb*
     &      cfhci(7,is)*(geo%cvHy(iCv)/geo%cvHy(omp(ft_omp(iFt))))**2
*      ..compute vsa0, hcib
          vsa0(iCv,is) = dfvsb*mp*am(is)*pl%na(iCv,is)
          hcib(iCv,is) = dfhcb*pl%na(iCv,is)
*      ..compute hvi0
          hvi0(iCv,0) = 0.0_R8
          hvi0(iCv,1) = 0.0_R8
        enddo
        write(*,'(a,i3,1p,2g14.7)') 'is,min_df0,max_df0 ',
     .   is, min_df0_tmp, max_df0_tmp
      enddo
*   ..compute hci0, hcn0
      do is = 0, ns-1
*     ..compute hci0
        if (switch%tn_style.eq.0) then              !! default combined ion-neutral, add neutral contribution to "total" hci0
          hci0 = hci0 + hcib(:,is)
        elseif (switch%tn_style.eq.1) then
         if (.not.is_neutral(is)) then
          hci0 = hci0 + hcib(:,is)
         endif
        else
         if (.not.is_neutral(is).or.nint(zn(is)).ne.1) then
          hci0 = hci0 + hcib(:,is)
         endif
        endif
*     ..compute hcn0
        if (is_neutral(is).and.nint(zn(is)).eq.1) then
          hcn0 = hcn0 + hcib(:,is)
        endif
      enddo
*   ..compute hce0, sig0, alf0
      do iCv = 1, nCv
        iFt = mpg%cvFt(iCv)
*     ..compute dfhce, dfsig, dfalf
*       (dfhce, dfsig, and dfalf specify effective diffusivity,
*        dimension m**2/s, for the anomalous transport coefficients
*        hce0, sig0, and alf0)
        dfhce = cfhce(0)+cfhce(1)/(dv%ne(iCv)/1.0e20_R8)+
     1   cfhce(3)*6.25e-2_R8*pl%te(iCv)/ev/geo%cvBb(iCv,3)
        if(cfhce(7).ne.0.0_R8.and.ft_omp(iFt).ne.0)
     &   dfhce=dfhce*
     &    cfhce(7)*(geo%cvhy(iCv)/geo%cvHy(omp(ft_omp(iFt))))**2
        dfsig = cfsig(0)+cfsig(1)/(dv%ne(iCv)/1.0e20_R8)+
     1   cfsig(3)*6.25e-2_R8*pl%te(iCv)/ev/geo%cvBb(iCv,3) !WG_TODO+
!WG_TODO     2    cfsig(4)*exp(-cfsig(5)*(lengthy(iCv)/lengthy(ix,ny))**2) !srv 26.11.04
        if(cfsig(7).ne.0.0_R8.and.ft_omp(iFt).ne.0)
     &   dfsig=dfsig*
     &    cfsig(7)*(geo%cvHy(iCv)/geo%cvHy(omp(ft_omp(iFt))))**2
        dfalf = cfalf(0)+cfalf(1)/(dv%ne(iCv)/1.0e20_R8)+
     1   cfalf(3)*6.25e-2_R8*pl%te(iCv)/ev/geo%cvBb(iCv,3)
        if(cfalf(7).ne.0.0_R8.and.ft_omp(iFt).ne.0)
     &   dfalf=dfalf*
     &    cfalf(7)*(geo%cvHy(iCv)/geo%cvHy(omp(ft_omp(iFt))))**2
*     ..compute hce0, sig0, alf0
        hce0(iCv) = dfhce*dv%ne(iCv)
        if(switch%model_sig.eq.0) then                !srv 02.12.04 {
          sig0(iCv) = dfsig*qe*dv%ne(iCv)
        else
!         sig0(iCv) = dfsig*qe*(cbsna(0,1,1)/abs(cbsna(1,1,1))) ! use constant density as core region
          sig0(iCv) = dfsig*qe*dv%ne(omp(1))  !srv 10.06.09 ! use constant density as core region
        endif                                  !srv 02.12.04 }
        alf0(iCv) = dfalf*dv%ne(iCv)*sqrt(qe/pl%te(iCv))
      enddo

      if(switch%b2tqna_transport_inputfile.eq.1) then
        call transport_input(nCv, ns, geo, mpg, pl, dv, rt, hcib,
     &   dna0, dpa0, vla0, vsa0, hci0, hce0, sig0, alf0, ncall_b2tqna)
      endif
#ifndef FIXED_POINT
      if(switch%b2tqna_experiment_inputfile.eq.1)
     & call set_transport_fit(nCv, ns, switch, mpg, pl, dv, rt, hcib,
     &   dna0, dpa0, vla0, hce0)
#endif
      if(switch%b2tqna_transport_inputfile.eq.1.or.
     &   switch%b2tqna_experiment_inputfile.eq.1) then
*     ..recompute hci0, hcn0
        hci0 = 0.0_R8
        hcn0 = 0.0_R8
        do is = 0, ns-1
*       ..re-compute hci0
          if (switch%tn_style.eq.0) then              !! default combined ion-neutral, add neutral contribution to "total" hci0
            hci0 = hci0 + hcib(:,is)
          elseif (switch%tn_style.eq.1) then
            if (.not.is_neutral(is))then
              hci0 = hci0 + hcib(:,is)
            endif
          else
            if (.not.is_neutral(is).or.nint(zn(is)).ne.1) then
              hci0 = hci0 + hcib(:,is)
            endif
          endif
*       ..re-compute hcn0
          if (is_neutral(is).and.nint(zn(is)).eq.1) then
            hcn0 = hcn0 + hcib(:,is)
          endif
        enddo
      endif

      if(switch%b2tqna_iout.ne.0) then                               !srv 10.11.09 {
        do is = 0, ns-1
          write (chns,'(i3.3)') is
          call my_out_us(70,nCv,0,dna0(1,is),'b2tqna_in_dna0'//chns)
          call my_out_us(70,nCv,0,dpa0(1,is),'b2tqna_in_dpa0'//chns)
          wrk0=vsa0(:,is)
          call my_out_us(70,nCv,0,wrk0,'b2tqna_in_vsa0'//chns)
          call my_out_us(70,nCv,0,vla0(1,0,is),
     &                                 'b2tqna_in_vla0_th'//chns)
          call my_out_us(70,nCv,0,vla0(1,1,is),
     &                                 'b2tqna_in_vla0_r'//chns)
          wrk0=hcib(:,is)
          call my_out_us(70,nCv,0,wrk0,'b2tqna_in_hcib'//chns)
        enddo
        call my_out_us(70,nCv,0,hci0,'b2tqna_in_hci0')
        wrk0=hce0
        call my_out_us(70,nCv,0,wrk0,'b2tqna_in_hce0')
        call my_out_us(70,nCv,0,sig0,'b2tqna_in_sig0')
        call my_out_us(70,nCv,0,alf0,'b2tqna_in_alf0')
      endif                                                           !srv 10.11.09 }

c User transport options
      if (switch%user_transport.eq.0) then
        !! the default transport model calculated above is used. Nothing to do.
      elseif(switch%user_transport.eq.6) then                         !srv 13.06.08
        call set_transport_srv(geo,mpg,ns,nCv,switch,dna0,hcib,
     &    vsa0, vla0, hce0, sig0, alf0, hci0)
      elseif(switch%user_transport.eq.8) then
        call set_transport_neo(nCv, ns, switch, geo, mpg, pl, dv, rt,
     &    dna0, vla0, hci0, hcib, hce0, hvi0, hve0)
      else
        call xerrab('transport model undefined or not yet converted')
      endif
#ifdef WG_TODO
      if(user_transport.eq.0) then
c do nothing
      elseif(user_transport.eq.1) then
        call set_transport(nx, ny, ns, bb, na, te, ti, ni, ne, ne2,
     &  hy, qz, dna0, dpa0, vla0, vsa0, hci0, hcib, hce0, sig0, alf0,
     &  wrk0)
      elseif(user_transport.eq.2) then
        call set_transport_swy(nx, ny, ns,
     &   dna0, dpa0, vla0, vsa0, hci0, hcib, hce0, sig0, alf0)
      elseif(user_transport.eq.3) then
        call set_transport_eta(nx, ny, ns, bb, na, te, ti, ni, ne, ne2,
     &   hy, dna0, dpa0, vla0, vsa0, hci0, hcib, hce0, sig0, alf0)
      elseif(user_transport.eq.4) then
        call set_transport_xpb(nx, ny, ns, bb, na, ne, te, ti, ni,
     &   hx, hy, qz, dna0, vla0)
c mw added transport
      elseif(user_transport.eq.5) then
        call set_transport_mw(nx, ny, ns, ne, jsep, jxa,
     &   dna0, vla0, hci0, hcib, hce0)
c mw end
!! FIXME: in routines below, remove hvi0, hve0 ???
      elseif(user_transport.eq.7) then
        call set_transport_disruption(nx, ny, ns,
     1   dna0, dpa0, vla0, vsa0, hci0, hcib, hce0, sig0, alf0,
     2   na, ne, te, ti, crx, hy1)
c ank added blobby transport
!! FIXME: Was user_transport.eq.6 in 4.x, 5.0/5.1
      elseif(user_transport.eq.9) then
        call set_transport_blob(nx, ny, ns, jsep, jxa, vla0)
      else
        write(*,*) 'user_transport = ',
     &       switch%user_transport,' not coded'
        call xerrab ('user_transport value not coded')
      endif
#endif
*   ..the velocities above are positive in clockwise direction and
*     outwards from the core: convert them to the internal directions,
*     along the poloidal field and normal to it (only defined with
*     respect to a core)
      if (any(mpg%cvOnClosedSurface(1:mpg%nCi))) then
        do iCv = 1, nCv
          signx = geo%signmf
          signy = geo%signmf*sign(1.0_R8,geo%cvEb(iCv,2))
          vla0(iCv,0,:) = signx*vla0(iCv,0,:)
          vla0(iCv,1,:) = signy*vla0(iCv,1,:)
          vma0(iCv,0,:) = signx*vma0(iCv,0,:)
          vma0(iCv,1,:) = signy*vma0(iCv,1,:)
          hvi0(iCv,0) = signx*hvi0(iCv,0)
          hvi0(iCv,1) = signy*hvi0(iCv,1)
          hve0(iCv,0) = signx*hve0(iCv,0)
          hve0(iCv,1) = signy*hve0(iCv,1)
        enddo
      endif
c sc  implementation of turbulence closure models 29.11.2018-23/9/2020
      if(switch%transport_keps.ne.0) then
        call set_transport_keps(
     &    nCv, nFc, nVx, ns, ismain, switch, geo, mpg,
     &    pl, dv, rt, dna0, vsa0, hce0, hci0, hcib, sig0, alf0,
     &    dkt0, dzt0, dna_ExB,
     &    hce_ExB, hci_ExB)
      endif

      if(switch%transport_afn.ne.0) then
        call set_transport_afn(nCv,
     &   ns, nscx, iscx, switch,
     &   pl, dv, rt,
     &   dna0, dpa0, vla0, vma0, vsa0, hci0, hcn0, hcib)
      endif

cdpc
      if(switch%b2tqna_ballooning.ne.0.0_R8) then
        do iCv = 1, nCv
          poloidal_scale_factor=
     1     (switch%b2tqna_bb_ref/geo%cvBb(iCv,3))**
     1      switch%b2tqna_ballooning*
     1      switch%b2tqna_ballooning_rescale
          do is = 0, ns-1
            if(.not.is_neutral(is)) then
              dna0(iCv,is)=dna0(iCv,is)*poloidal_scale_factor
              dpa0(iCv,is)=dpa0(iCv,is)*poloidal_scale_factor
              vla0(iCv,:,is)=vla0(iCv,:,is)*poloidal_scale_factor
              vsa0(iCv,is)=vsa0(iCv,is)*poloidal_scale_factor
              hci0(iCv)=hci0(iCv)+
     1         hcib(iCv,is)*(poloidal_scale_factor-1.0_R8)
              hcib(iCv,is)=hcib(iCv,is)*poloidal_scale_factor
            endif
          enddo
          hce0(iCv)=hce0(iCv)*poloidal_scale_factor
          if (switch%b2tqna_ballooning_sig.ne.0)  then
            sig0(iCv)=sig0(iCv)*poloidal_scale_factor
            alf0(iCv)=alf0(iCv)*poloidal_scale_factor
          endif
        enddo
      endif
      if(switch%b2tqna_pfr_rescale.ne.1.0_R8.and.
     &   mpg%geometryID.ge.3.and.mpg%geometryID.le.7) then
        do iCv = 1, nCv
            call is_pfr_cell(mpg, iCv, lpfr)
            if(lpfr) then
              do is=0,ns-1
                if(.not.is_neutral(is)) then
                  dna0(iCv,is)=dna0(iCv,is)*switch%b2tqna_pfr_rescale
                  dpa0(iCv,is)=dpa0(iCv,is)*switch%b2tqna_pfr_rescale
                  vla0(iCv,:,is)=vla0(iCv,:,is)*
     1             switch%b2tqna_pfr_rescale
                  vsa0(iCv,is)=vsa0(iCv,is)*switch%b2tqna_pfr_rescale
                  hci0(iCv)=hci0(iCv)+
     1             hcib(iCv,is)*(switch%b2tqna_pfr_rescale-1.0_R8)
                  hcib(iCv,is)=hcib(iCv,is)*switch%b2tqna_pfr_rescale
                endif
              enddo
              hce0(iCv)=hce0(iCv)*switch%b2tqna_pfr_rescale
              sig0(iCv)=sig0(iCv)*switch%b2tqna_pfr_rescale
              alf0(iCv)=alf0(iCv)*switch%b2tqna_pfr_rescale
            endif
        enddo
      endif
      if(switch%b2tqna_divsol_rescale.ne.1.0_R8.and.
     &   mpg%geometryID.ge.3.and.mpg%geometryID.le.7) then
        do iCv = 1, nCv
            call is_divertor_cell(mpg, iCv, ldivc)
            call is_pfr_cell(mpg, iCv, lpfr)
            if(ldivc.and..not.lpfr) then
              do is=0,ns-1
                if(.not.is_neutral(is)) then
                  dna0(iCv,is)=dna0(iCv,is)*switch%b2tqna_divsol_rescale
                  dpa0(iCv,is)=dpa0(iCv,is)*switch%b2tqna_divsol_rescale
                  vla0(iCv,:,is)=vla0(iCv,:,is)*
     1             switch%b2tqna_divsol_rescale
                  vsa0(iCv,is)=vsa0(iCv,is)*switch%b2tqna_divsol_rescale
                  hci0(iCv)=hci0(iCv)+
     1             hcib(iCv,is)*(switch%b2tqna_divsol_rescale-1.0_R8)
                  hcib(iCv,is)=hcib(iCv,is)*switch%b2tqna_divsol_rescale
                endif
              enddo
              hce0(iCv)=hce0(iCv)*switch%b2tqna_divsol_rescale
              sig0(iCv)=sig0(iCv)*switch%b2tqna_divsol_rescale
              alf0(iCv)=alf0(iCv)*switch%b2tqna_divsol_rescale
            endif
        enddo
      endif
      if(switch%b2tqna_limit_coeff.ne.0) then
        do is=0,ns-1
          if(.not.is_neutral(is)) then
            dna0(:,is) = max(dna0(:,is),switch%dna_min)
            vsa0(:,is) = max(vsa0(:,is),switch%vsa_min*
     &        am(is)*mp*pl%na(:,is))
            hci0 = hci0 - hcib(:,is) + max(hcib(:,is),switch%hci_min*
     &        pl%na(:,is))
            hcib(:,is) = max(hcib(:,is),switch%hci_min*pl%na(:,is))
          endif
        enddo
        hce0 = max(hce0,switch%hce_min*dv%ne)
      endif
      if(switch%iout_b2wdat.eq.4) then                                 !srv 10.11.09 {
        do is = 0,ns-1
          write (chns,'(i3.3)') is
          call my_out_us(70,nCv,0,dna0(1,is),'b2tqna_dna0'//chns)
          call my_out_us(70,nCv,0,dpa0(1,is),'b2tqna_dpa0'//chns)
          wrk0 = vsa0(:,is)/(mp*am(is)*pl%na(:,is))
          call my_out_us(70,nCv,0,wrk0,'b2tqna_vsa0'//chns)
!          call my_out_us(70,nCv,0,vla0(1,0,is),'b2tqna_vla0x'//chns)
          call my_out_us(70,nCv,0,vla0(1,1,is),'b2tqna_vla0y'//chns)
          wrk0 = hcib(:,is)/pl%na(:,is)
          call my_out_us(70,nCv,0,wrk0,'b2tqna_hcib'//chns)
        enddo
!        call my_out_us(70,nCv,0,hci0,'b2tqna_in_hci0')
        wrk0=hce0/dv%ne
        call my_out_us(70,nCv,0,wrk0,'b2tqna_hce0')
        call my_out_us(70,nCv,0,sig0,'b2tqna_sig0')
        call my_out_us(70,nCv,0,alf0,'b2tqna_alf0')
      endif                                                           !srv 10.11.09 }
cdpc
* ..return
      ncall_b2tqna = ncall_b2tqna+1
      call subend ()
      return

*-----------------------------------------------------------------------
*.end b2tqna

      end subroutine b2tqna

      subroutine set_transport_srv(geo,mpg,ns,nCv,switch,dna0,hcib,
     & vsa0,vla0,hce0,sig0,alf0,hci0)

      use b2mod_types
      use b2us_map
      use b2mod_switches
      use b2us_geo
      use b2mod_b2cmpa
     , , only : is_neutral
      use b2mod_user_namelist
     , , only : ft_ds_omp, ft_ds_imp
      implicit none
      integer, intent (in) :: nCv, ns
      type (mapping), intent (in) :: mpg
      type (switches), intent (inout) :: switch
      type (geometry), intent (in) :: geo
      logical :: cond

      real (kind=R8) ::
     *  dna0(nCv,0:ns-1), vsa0(nCv,0:ns-1),
     &  hcib(nCv,0:ns-1), hce0(nCv), vla0(nCv,0:1,0:ns-1),
     &  sig0(nCv), alf0(nCv), hci0(nCv)

      integer :: iFt, is, iCv, iCv2, iFc

      do iCv=1,nCv
        if (iCv .le. mpg%nCi) then
          iFt = mpg%cvFt(iCv)
          iCv2 = iCv
        else
          iFc = mpg%cvFc(mpg%cvFcP(iCv,1))
          iCv2 = min(mpg%fcCv(iFc,1),mpg%fcCv(iFc,2))
          iFt = mpg%cvFt(iCv2)
        endif
        if (mod(mpg%cvReg(iCv),4).eq.3 .or.
     &      mod(mpg%cvReg(iCv),4).eq.0) then                            ! special case for divertor regions
          do is=1,ns-1
            if (is_neutral(is)) cycle
            cond = (ft_ds_omp(iFt).le.switch%lfs_sol_width .and.        ! div SOL LFS
     &              ft_ds_omp(iFt).ge.0.0_R8) .or.
     &             (ft_ds_imp(iFt).le.switch%hfs_sol_width .and.        ! div SOL HFS
     &              ft_ds_imp(iFt).ge.0.0_R8) .or.
     &              mpg%ftReg(iFt).eq.3                                 ! PFR
            if (switch%na_alfa4.gt.0.0_R8) then
              dna0(iCv,is) = dna0(iCv,is)*switch%na_alfa4
            else if (cond) then
              dna0(iCv,is) = dna0(iCv,is)*switch%na_alfa2
            else
              dna0(iCv,is) = dna0(iCv,is)*switch%na_alfa3
            endif
            if (switch%vsa_alfa4.gt.0.0_R8) then
              vsa0(iCv,is) = vsa0(iCv,is)*switch%vsa_alfa4
            else if (cond) then
              vsa0(iCv,is) = vsa0(iCv,is)*switch%vsa_alfa2
            else
              vsa0(iCv,is) = vsa0(iCv,is)*switch%vsa_alfa3
            endif
            if (switch%ti_alfa4.gt.0.0_R8) then
              hcib(iCv,is) = hcib(iCv,is)*switch%ti_alfa4
            else if (cond) then
              hcib(iCv,is) = hcib(iCv,is)*switch%ti_alfa2
            else
              hcib(iCv,is) = hcib(iCv,is)*switch%ti_alfa3
            endif
            if (switch%vla_alfa4.gt.0.0_R8) then
              vla0(iCv,1,is) = vla0(iCv,1,is)*switch%vla_alfa4
            else if (cond) then
              vla0(iCv,1,is) = vla0(iCv,1,is)*switch%vla_alfa2
            else
              vla0(iCv,1,is) = vla0(iCv,1,is)*switch%vla_alfa3
            endif
          enddo
          if (switch%te_alfa4.gt.0.0_R8) then
            hce0(iCv) = hce0(iCv)*switch%te_alfa4
          else if (cond) then
            hce0(iCv) = hce0(iCv)*switch%te_alfa2
          else
            hce0(iCv) = hce0(iCv)*switch%te_alfa3
          endif
        elseif (ft_ds_omp(iFt).le.-switch%bar_width .and.               ! do nothing in core outside barrier
     &    ft_ds_omp(iFt).le.0.0_R8 .and.
     &    mpg%cvOnClosedSurface(iCv2)) then
        elseif (ft_ds_omp(iFt).gt.-switch%bar_width .and.               ! transport barrier
     &    ft_ds_omp(iFt).le.0.0_R8 .and.
     &    mpg%cvOnClosedSurface(iCv2)) then
          do is=1,ns-1
            if (is_neutral(is)) cycle
            dna0(iCv,is) = dna0(iCv,is)*switch%na_alfa1
            vsa0(iCv,is) = vsa0(iCv,is)*switch%vsa_alfa1
            hcib(iCv,is) = hcib(iCv,is)*switch%ti_alfa1
            vla0(iCv,1,is) = vla0(iCv,1,is)*switch%vla_alfa1
          enddo
          hce0(iCv) = hce0(iCv)*switch%te_alfa1
        elseif((ft_ds_omp(iFt).le.switch%lfs_sol_width .and.            ! inner SOL LFS
     &          ft_ds_omp(iFt).ge.0.0_R8) .or.
     &         (ft_ds_imp(iFt).le.switch%hfs_sol_width .and.            ! inner SOL HFS
     &          ft_ds_imp(iFt).ge.0.0_R8)) then
          do is=1,ns-1
            if (is_neutral(is)) cycle
            dna0(iCv,is) = dna0(iCv,is)*switch%na_alfa2
            vsa0(iCv,is) = vsa0(iCv,is)*switch%vsa_alfa2
            hcib(iCv,is) = hcib(iCv,is)*switch%ti_alfa2
            vla0(iCv,1,is) = vla0(iCv,1,is)*switch%vla_alfa2
          enddo
          hce0(iCv) = hce0(iCv)*switch%te_alfa2
        elseif((ft_ds_omp(iFt).gt.switch%lfs_sol_width .and.            ! outer SOL LFS
     &          ft_ds_omp(iFt).gt.0.0_R8) .or.
     &         (ft_ds_imp(iFt).gt.switch%hfs_sol_width .and.            ! outer SOL HFS
     &          ft_ds_imp(iFt).gt.0.0_R8)) then

          do is=1,ns-1
            if (is_neutral(is)) cycle
            dna0(iCv,is) = dna0(iCv,is)*switch%na_alfa3
            vsa0(iCv,is) = vsa0(iCv,is)*switch%vsa_alfa3
            hcib(iCv,is) = hcib(iCv,is)*switch%ti_alfa3
            vla0(iCv,1,is) = vla0(iCv,1,is)*switch%vla_alfa3
          enddo
          hce0(iCv) = hce0(iCv)*switch%te_alfa3
        elseif (ft_ds_omp(iFt).eq.-999.0_R8 .and.                       ! assume that only far SOL is left
     &    ft_ds_imp(iFt).eq.-999.0_R8) then
          do is=1,ns-1
            if (is_neutral(is)) cycle
            dna0(iCv,is) = dna0(iCv,is)*switch%na_alfa3
            vsa0(iCv,is) = vsa0(iCv,is)*switch%vsa_alfa3
            hcib(iCv,is) = hcib(iCv,is)*switch%ti_alfa3
            vla0(iCv,1,is) = vla0(iCv,1,is)*switch%vla_alfa3
          enddo
          hce0(iCv) = hce0(iCv)*switch%te_alfa3
        else
          write(*, '(a,1i6,1i4,2es12.3,a)') 'b2tqna: iCv,iFt,ds_o,imp=',
     &     iCv,iFt,ft_ds_omp(iFt),ft_ds_imp(iFt),' was not detected!'
        endif
        ! special treatment for sig0 and al0
        if (ft_ds_omp(iFt).gt.-switch%sig_bar_width .and.               ! transport barrier
     &    ft_ds_omp(iFt).le.0.0_R8 .and.
     &    mpg%cvOnClosedSurface(iCv2)) then
          sig0(iCv) = sig0(iCv)*switch%sig_alfa1
          alf0(iCv) = alf0(iCv)*switch%sig_alfa1
        elseif(((ft_ds_omp(iFt).le.switch%sig_sol_width .and.            ! inner SOL LFS
     &          ft_ds_omp(iFt).ge.0.0_R8) .or.
     &         (ft_ds_imp(iFt).le.switch%sig_sol_width .and.             ! inner SOL HFS
     &          ft_ds_imp(iFt).ge.0.0_R8)) .and.
     &          mod(mpg%cvReg(iCv),4).eq.2) then
          sig0(iCv) = sig0(iCv)*switch%sig_alfa2
          alf0(iCv) = alf0(iCv)*switch%sig_alfa2
        endif
      enddo

      hci0 = 0.0_R8
      do is=1,ns-1
        hci0 = hci0 + hcib(:,is)
      enddo

      end subroutine set_transport_srv

#ifdef WG_TODO
      subroutine set_transport(nx, ny, ns, bb, na, te, ti, ni, ne, ne2,
     &  hy, qz, dna0, dpa0, vla0, vsa0, hci0, hcib, hce0, sig0, alf0,
     &  wrk0)
      use b2mod_types
      use b2mod_indirect
      use b2mod_constants
      use b2mod_b2cmpa
      use b2mod_b2cmpt
      use b2mod_subsys
      implicit none
*   ..input arguments (unchanged on exit)
      integer nx, ny, ns
      real (kind=R8) ::
     *  bb(-1:nx,-1:ny,0:3), na(-1:nx,-1:ny,0:ns-1),
     &  te(-1:nx,-1:ny), ti(-1:nx,-1:ny), ni(-1:nx,-1:ny,0:1),
     &  ne(-1:nx,-1:ny), ne2(-1:nx,-1:ny), hy(-1:nx,-1:ny),
     &  qz(-1:nx,-1:ny,0:1)
*   ..output arguments (unspecified on entry)
      real (kind=R8) ::
     *  dna0(-1:nx,-1:ny,0:ns-1), dpa0(-1:nx,-1:ny,0:ns-1),
     &  vla0(-1:nx,-1:ny,0:1,0:ns-1), vsa0(-1:nx,-1:ny,0:ns-1),
     &  hci0(-1:nx,-1:ny), hcib(-1:nx,-1:ny,0:ns-1)
      real (kind=R8) ::
     *  hce0(-1:nx,-1:ny), sig0(-1:nx,-1:ny), alf0(-1:nx,-1:ny)
*   ..workspace arguments (unspecified on entry and on exit)
      real (kind=R8) ::
     *  wrk0(-1:nx,-1:ny)
*   ..common blocks
*   ..local variables
      integer ncall, n2, ix, iy, is, ixref, iyref
      real (kind=R8) ::
     *  local_te_gradient, required_te_gradient,
     1  d_old, d_new, scaling_factor, ratio
      save ncall, ixref, iyref, required_te_gradient,
     1  d_old, ratio
*   ..procedures
      real (kind=R8) ::
     *  hy1
      external ipgeti, ipgetr, xertst, b2xvsg
      hy1(ix,iy)=hy(ix,iy)*qz(ix,iy,1)
*   ..initialisation
      data ncall/0/, required_te_gradient/5.0e4_R8/

*   ..subprogram start-up calls
      call subini ('set_transport')
      if (ncall.eq.0) then
        if(nnreg(0).eq.4) then
          if (LSN) then
            ixref=rightcut(1)-(rightcut(1)-leftcut(1))/4
          else
            ixref=leftcut(1)+(rightcut(1)-leftcut(1))/4
          endif
          iyref=2*topcut(1)/3
        elseif(nnreg(0).eq.5) then
          ixref=leftcut(1)+(rightcut(1)-leftcut(1))/2
          iyref=2*topcut(1)/3
        elseif(nnreg(0).eq.7) then
          ixref=rightcut(1)-(rightcut(1)-leftcut(1))/4
          iyref=2*topcut(1)/3
        elseif(nnreg(0).eq.8) then
          ixref=(rightcut(1)+rightcut(2))/2
          iyref=2*min(topcut(1),topcut(2))/3
        elseif(nnreg(0).eq.2) then
          ixref=nx/2
          iyref=2*topcut(1)/3
        else
          ixref=nx/2
          iyref=ny/2
        endif
        iyref = icsepomp-1
        call ipgeti ('set_transport_ixref', ixref)
        call xertst (-1.le.ixref.and.ixref.le.nx,
     1   'faulty argument set_transport_ixref')
        call ipgeti ('set_transport_iyref', iyref)
        call xertst (1.le.iyref.and.iyref.le.nomp,
     1   'faulty argument set_transport_iyref')
        d_old=hce0(ixref,iyref)/ne(ixref,iyref)
        ratio=dna0(ixref,iyref,1)/d_old
        write(*,*) 'ratio ',ratio
        call ipgetr ('set_transport_required_te_gradient',
     1   required_te_gradient)
      endif
*   ..set n2
      n2 = (nx+2)*(ny+2)
*   ..test nx, ny, ns
      call xertst (0.le.nx.and.0.le.ny, 'faulty argument nx, ny')
      call xertst (1.le.ns, 'faulty argument ns')
*   ..extensive tests on first few calls
      if (ncall.lt.3) then
*    ..test bb
       call b2xvsg (n2, bb(-1,-1,3), 1, 'bb3', '.gt.')
*    ..test state
       call b2xvsg (n2*ns, na, 1, 'na', '.gt.')
       call b2xvsg (n2, te, 1, 'te', '.gt.')
       call b2xvsg (n2, ti, 1, 'ti', '.gt.')
       call b2xvsg (n2*2, ni, 1, 'ni', '.gt.')
       call b2xvsg (n2, ne, 1, 'ne', '.gt.')
       call b2xvsg (n2, ne2, 1, 'ne2', '.gt.')
      endif

*   ..main
      local_te_gradient=(te(ixref,iyref-1)-te(ixref,iyref+1))/ev/
     1 (0.5_R8*hy1(ixref,iyref-1)+hy1(ixref,iyref)+
     2  0.5_R8*hy1(ixref,iyref+1))
      scaling_factor=local_te_gradient/required_te_gradient
      scaling_factor=min(2.0_R8,max(0.5_R8,scaling_factor))
      d_new=d_old*scaling_factor
      d_new=min(100.0_R8,max(0.01_R8,d_new))
      write(*,*) 'd_old,d_new ',d_old,d_new
      do iy=-1,ny
        do ix=-1,nx
          hce0(ix,iy)=d_new*ne(ix,iy)
cdpc     hci0(ix,iy)=d_new  ! cxpb *ni(ix,iy,0) ?
cxpb     hcib(ix,iy,is)=d_new*na(in,is)
        enddo
      enddo
      do is=0,ns-1
        if(.not.is_neutral(is)) then
          do iy=-1,ny
            do ix=-1,nx
              dna0(ix,iy,is)=d_new*ratio
            enddo
          enddo
        endif
      enddo
      d_old=d_new
*   ..return
      ncall = ncall+1
      call subend ()
      return
      end subroutine set_transport

      subroutine set_transport_swy(nx, ny, ns,
     & dna0, dpa0, vla0, vsa0, hci0, hcib, hce0, sig0, alf0)
      use b2mod_types
      use b2mod_rates
      use b2mod_transport_namelist
      use b2mod_input_profile
      use b2mod_constants
      use b2mod_time
      use b2mod_b2cmpt
      use b2mod_subsys
      implicit none
*   ..input arguments (unchanged on exit)
      integer nx, ny, ns
*   ..in/out arguments
      real (kind=R8) ::
     *   dna0(-1:nx,-1:ny,0:ns-1), dpa0(-1:nx,-1:ny,0:ns-1),
     &   vla0(-1:nx,-1:ny,0:1,0:ns-1), vsa0(-1:nx,-1:ny,0:ns-1),
     &   hci0(-1:nx,-1:ny), hcib(-1:nx,-1:ny,0:ns-1)
      real (kind=R8) ::
     *   hce0(-1:nx,-1:ny), sig0(-1:nx,-1:ny), alf0(-1:nx,-1:ny)
*   ..local variables
      integer ncall, ix, iy, is
      integer iy1, iy2, ix1, ix2, elm_on, elm_bal, elm_ix1, elm_ix2    !swy
      real (kind=R8) ::                                                !swy
     *     fac0_dna0, fac1_dna0, fac2_dna0,                            !swy
     1     fac0_hce0, fac1_hce0, fac2_hce0,                            !swy
     2     fac0_vla0, fac1_vla0, fac2_vla0,                            !swy
     3     elm_t1, elm_t2, elm_fac0, elm_fac1, elm_fac2                !swy
      save ncall,
     *     fac0_dna0, fac1_dna0, fac2_dna0,
     1     fac0_hce0, fac1_hce0, fac2_hce0,
     2     fac0_vla0, fac1_vla0, fac2_vla0,
     3     elm_t1, elm_t2, elm_fac0, elm_fac1, elm_fac2
*   ..initialisation
      data ncall/0/,
     2 fac0_dna0/1.0_R8/, fac1_dna0/1.0_R8/, fac2_dna0/1.0_R8/,        !swy
     4 fac0_hce0/1.0_R8/, fac1_hce0/1.0_R8/, fac2_hce0/1.0_R8/,        !swy
     5 fac0_vla0/1.0_R8/, fac1_vla0/1.0_R8/, fac2_vla0/1.0_R8/ ,       !swy
     6 elm_on/0/, elm_t1/-1.0_R8/, elm_t2/-1.0_R8/,                    !swy
     7 elm_fac0/1.0_R8/, elm_fac1/1.0_R8/, elm_fac2/1.0_R8/,           !swy
     8 elm_bal/0/, elm_ix1/-1/, elm_ix2/-1/                            !swy

* ..preliminaries
*   ..subprogram start-up calls
      call subini ('set_transport_swy')
*   ..set internal parameters on first call
      if (ncall.eq.0) then
        call ipgeti ('b2tqna_iy1', iy1)
        call ipgeti ('b2tqna_iy2', iy2)
        call ipgetr ('b2tqna_fac0_dna0', fac0_dna0)
        call ipgetr ('b2tqna_fac1_dna0', fac1_dna0)
        call ipgetr ('b2tqna_fac2_dna0', fac2_dna0)
        call ipgetr ('b2tqna_fac0_hce0', fac0_hce0)
        call ipgetr ('b2tqna_fac1_hce0', fac1_hce0)
        call ipgetr ('b2tqna_fac2_hce0', fac2_hce0)
        call ipgetr ('b2tqna_fac0_vla0', fac0_vla0)
        call ipgetr ('b2tqna_fac1_vla0', fac1_vla0)
        call ipgetr ('b2tqna_fac2_vla0', fac2_vla0)
        call ipgeti ('b2tqna_ix1', ix1)
        call ipgeti ('b2tqna_ix2', ix2)

        call ipgeti ('b2tqna_elm_on', elm_on)
        call ipgetr ('b2tqna_elm_t1', elm_t1)
        call ipgetr ('b2tqna_elm_t2', elm_t2)
        call ipgetr ('b2tqna_elm_fac0', elm_fac0)
        call ipgetr ('b2tqna_elm_fac1', elm_fac1)
        call ipgetr ('b2tqna_elm_fac2', elm_fac2)

        call ipgeti ('b2tqna_elm_bal', elm_bal)
        call ipgeti ('b2tqna_elm_ix1', elm_ix1)
        call ipgeti ('b2tqna_elm_ix2', elm_ix2)

      endif

*--------setting transport coefficients factor
      do iy=-1, ny
        do ix=ix1, ix2
          if(iy.ge.-1.and.iy.lt.iy1) then
            dna0(ix,iy,:)=fac0_dna0 * dna0(ix,iy,:)
            hce0(ix,iy)=fac0_hce0 * hce0(ix,iy)
            hcib(ix,iy,:)=fac0_hce0 * hcib(ix,iy,:)
            vla0(ix,iy,:,:)=fac0_vla0 * vla0(ix,iy,:,:)
          endif
          if(iy.ge.iy1.and.iy.le.iy2) then
            dna0(ix,iy,:)=fac1_dna0 * dna0(ix,iy,:)
            hce0(ix,iy)=fac1_hce0 * hce0(ix,iy)
            hcib(ix,iy,:)=fac1_hce0 * hcib(ix,iy,:)
            vla0(ix,iy,:,:)=fac1_vla0 * vla0(ix,iy,:,:)
          endif
          if(iy.gt.iy2.and.iy.le.ny) then
            dna0(ix,iy,:)=fac2_dna0 * dna0(ix,iy,:)
            hce0(ix,iy)=fac2_hce0 * hce0(ix,iy)
            hcib(ix,iy,:)=fac2_hce0 * hcib(ix,iy,:)
            vla0(ix,iy,:,:)=fac2_vla0 * vla0(ix,iy,:,:)
          endif
        enddo !end ix loop
      enddo !end iy loop
      do ix=-1,nx
        do iy=-1,ny
          hci0(ix,iy)=0.0_R8
          do is=0,ns-1
            if (switch%tn_style.eq.0.or.
     &         (switch%tn_style.eq.1.and..not.is_neutral(is)).or.
     &         (switch%tn_style.eq.2.and.
     &         (.not.is_neutrals(is).or.nint(zn(is)).ne.1)))
     >       hci0(ix,iy)=hci0(ix,iy)+hcib(ix,iy,is)
          enddo
        enddo
      enddo

*-------applying ELM characteristics
      if(elm_on.eq.1) then
        write(*,*) 'DURING ELM', 'time', tim
        if(tim.ge.elm_t1.and.tim.le.elm_t2) then
          if(elm_bal.ne.1) then
            elm_ix1=ix1
            elm_ix2=ix2
          endif
          do iy=-1, ny
            do ix=elm_ix1, elm_ix2
              if(iy.ge.-1.and.iy.lt.iy1) then
                dna0(ix,iy,:)=elm_fac0 * dna0(ix,iy,:)
                hce0(ix,iy)=elm_fac0 * hce0(ix,iy)
                hcib(ix,iy,:)=elm_fac0 * hcib(ix,iy,:)
              endif
              if(iy.ge.iy1.and.iy.le.iy2) then
                dna0(ix,iy,:)=elm_fac1 * dna0(ix,iy,:)
                hce0(ix,iy)=elm_fac1 * hce0(ix,iy)
                hcib(ix,iy,:)=elm_fac1 * hcib(ix,iy,:)
              endif
              if(iy.gt.iy2.and.iy.le.ny) then
                dna0(ix,iy,:)=elm_fac2 * dna0(ix,iy,:)
                hce0(ix,iy)=elm_fac2 * hce0(ix,iy)
                hcib(ix,iy,:)=elm_fac2 * hcib(ix,iy,:)
              endif
            enddo !end ix loop
          enddo !end iy loop
          do ix=-1,nx
            do iy=-1,ny
              hci0(ix,iy)=0.0_R8
              do is=0,ns-1
                if (switch%tn_style.eq.0.or.
     &             (switch%tn_style.eq.1.and..not.is_neutral(is)).or.
     &             (switch%tn_style.eq.2.and.
     &             (.not.is_neutral(is).or.nint(zn(is)).ne.1)))
     >           hci0(ix,iy)=hci0(ix,iy)+hcib(ix,iy,is)
              enddo
            enddo
          enddo
        endif
      endif

* ..return
      ncall = ncall+1
      call subend ()
      return

      end subroutine set_transport_swy

      subroutine set_transport_eta(nx, ny, ns, bb, na,
     1  te, ti, ni, ne, ne2, hy,
     &  dna0, dpa0, vla0, vsa0, hci0, hcib, hce0, sig0, alf0)
      use b2mod_types
      use b2mod_indirect
      use b2mod_constants
      use b2mod_transport_models
      use b2mod_b2cmpa
      use b2mod_b2cmpt
      use b2mod_subsys
      implicit none
*   ..input arguments (unchanged on exit)
      integer nx, ny, ns
      real (kind=R8) ::
     *   bb(-1:nx,-1:ny,0:3), na(-1:nx,-1:ny,0:ns-1),
     &  te(-1:nx,-1:ny), ti(-1:nx,-1:ny), ni(-1:nx,-1:ny,0:1),
     &  ne(-1:nx,-1:ny), ne2(-1:nx,-1:ny), hy(-1:nx,-1:ny)
*   ..output arguments (unspecified on entry)
      real (kind=R8) ::
     *   dna0(-1:nx,-1:ny,0:ns-1), dpa0(-1:nx,-1:ny,0:ns-1),
     &  vla0(-1:nx,-1:ny,0:1,0:ns-1), vsa0(-1:nx,-1:ny,0:ns-1),
     &  hci0(-1:nx,-1:ny), hcib(-1:nx,-1:ny,0:ns-1)
      real (kind=R8) ::
     *   hce0(-1:nx,-1:ny), sig0(-1:nx,-1:ny), alf0(-1:nx,-1:ny)
*   ..common blocks
*   ..local variables
      integer ncall, n2, ix, iy, ixref, iyref
      real (kind=R8) ::
     *   eta, current_eta, eta_floor, eta_ceiling, eta_alpha
      logical models_found
      save ncall, ixref, iyref, eta, eta_floor, eta_ceiling, eta_alpha
*   ..procedures
      external ipgeti, ipgetr, xertst, b2xvsg
*   ..initialisation
      data ncall/0/, eta /2.0_R8/,
     1 eta_floor/0.1_R8/, eta_ceiling/10.0_R8/, eta_alpha/0.5_R8/

*   ..subprogram start-up calls
      call subini ('set_transport_eta')
      if (ncall.eq.0) then
        call alloc_b2mod_transport_models(mpg%nFs,ns)
        call read_b2mod_transport_models(99,'    ',models_found)
        if(nnreg(0).eq.4) then
          if(LSN) then
            ixref=rightcut(1)-(rightcut(1)-leftcut(1))/4
          else
            ixref=leftcut(1)+(rightcut(1)-leftcut(1))/4
          endif
          iyref=2*topcut(1)/3
        elseif(nnreg(0).eq.5) then
          ixref=leftcut(1)+(rightcut(1)-leftcut(1))/2
          iyref=2*topcut(1)/3
        elseif(nnreg(0).eq.7) then
          ixref=rightcut(1)-(rightcut(1)-leftcut(1))/4
          iyref=2*topcut(1)/3
        elseif(nnreg(0).eq.8) then
          ixref=(rightcut(1)+rightcut(2))/2
          iyref=2*min(topcut(1),topcut(2))/3
        elseif(nnreg(0).eq.2) then
          ixref=nx/2
          iyref=2*topcut(1)/3
        else
          ixref=nx/2
          iyref=ny/2
        endif
        iyref = icsepomp-1
        call ipgeti ('set_transport_ixref', ixref)
        call xertst (-1.le.ixref.and.ixref.le.nx,
     1   'faulty argument set_transport_ixref')
        call ipgeti ('set_transport_iyref', iyref)
        call xertst (1.le.iyref.and.iyref.le.nomp,
     1   'faulty argument set_transport_iyref')
        write(*,*) 'set_transport_eta: ixref, iyref = ',ixref, iyref
        call ipgetr ('set_transport_eta',
     1   eta)
        call ipgetr ('set_transport_eta_floor',
     1   eta_floor)
        call ipgetr ('set_transport_eta_ceiling',
     1   eta_ceiling)
        call ipgetr ('set_transport_eta_alpha',
     1   eta_alpha)
        call xertst (0.0_R8.le.eta_alpha.and.eta_alpha.le.1.0_R8,
     1   'faulty argument set_transport_eta_alpha')
      endif
*   ..set n2
      n2 = (nx+2)*(ny+2)
*   ..test nx, ny, ns
      call xertst (0.le.nx.and.0.le.ny, 'faulty argument nx, ny')
      call xertst (1.le.ns, 'faulty argument ns')
*   ..extensive tests on first few calls
      if (ncall.lt.3) then
*    ..test bb
       call b2xvsg (n2, bb(-1,-1,3), 1, 'bb3', '.gt.')
*    ..test state
       call b2xvsg (n2*ns, na, 1, 'na', '.gt.')
       call b2xvsg (n2, te, 1, 'te', '.gt.')
       call b2xvsg (n2, ti, 1, 'ti', '.gt.')
       call b2xvsg (n2*2, ni, 1, 'ni', '.gt.')
       call b2xvsg (n2, ne, 1, 'ne', '.gt.')
       call b2xvsg (n2, ne2, 1, 'ne2', '.gt.')
      endif

*   ..main
      do iy=-0,ny-1
        current_eta=
     1   ((te(ixref,iy-1)-te(ixref,iy+1))/
     2    (te(ixref,iy-1)+te(ixref,iy+1)))/
     3   ((ne(ixref,iy-1)-ne(ixref,iy+1))/
     4    (ne(ixref,iy-1)+ne(ixref,iy+1)))
        eta_hce_mult(iy)=eta_hce_mult(iy)**(1.0_R8-eta_alpha)*
     1   (min(eta_ceiling,
     2   max(eta_floor,eta_hce_mult(iy)*current_eta/eta)))**eta_alpha
        write(*,*) 'set_transport_eta ',
     1   iy,eta,current_eta,eta_hce_mult(iy)
      enddo

      do iy=-1,ny
        do ix=-1,nx
          if(on_closed_surface(ix,iy) .or.
     .       mod(region(ix,iy,0),4).eq.2) then
            hce0(ix,iy)=hce0(ix,iy)*eta_hce_mult(iy)
          endif
        enddo
      enddo
*   ..return
      ncall = ncall+1
      call subend ()
      return
      end subroutine set_transport_eta

      subroutine set_transport_xpb(nx, ny, ns,
     & bb, na, ne, te, ti, ni, hx, hy, qz, dna0, vla0)
      use b2mod_types
      use b2mod_rates
      use b2mod_indirect
      use b2mod_constants
      use b2mod_geo
     & , only : crx
      use b2mod_b2cmpa
      use b2mod_subsys
      implicit none
*   ..input arguments (unchanged on exit)
      integer nx, ny, ns
      real (kind=R8) ::
     *  bb(-1:nx,-1:ny,0:3), na(-1:nx,-1:ny,0:ns-1), ne(-1:nx,-1:ny),
     &  te(-1:nx,-1:ny), ti(-1:nx,-1:ny), ni(-1:nx,-1:ny,0:1),
     &  hx(-1:nx,-1:ny), hy(-1:nx,-1:ny), qz(-1:nx,-1:ny,0:1)
*   ..input/output arguments (changed on exit)
      real (kind=R8) ::
     *  dna0(-1:nx,-1:ny,0:ns-1),
     &  vla0(-1:nx,-1:ny,0:1,0:ns-1)
*   ..common blocks
*   ..local variables
      integer, save :: ncall, n2, ix, iy, is, ir, jxi, jxa, jsep
      real (kind=R8), save ::
     *  alpha,
     *  wb, seglen, perimeter, L_perp
      real (kind=R8) ::
     *  pe(-1:nx,-1:ny), pri(-1:nx,-1:ny), pp(-1:nx,-1:ny),
     *  coss(-1:nx,-1:ny), R, width(-1:nx), rzb(-1:nx,-1:ny)
*   ..procedures
      real (kind=R8) ::
     *  hy1
      external ipgetr, xertst, xerrab
      external b2xvsg, b2xppe, b2xppb
      intrinsic sin, log, max, min
      hy1(ix,iy)=hy(ix,iy)*qz(ix,iy,1)
*   ..initialisation
      data ncall/0/, alpha/1.0_R8/

cxpb
cxpb  Apply a space-varying pinch velocity according to
cxpb  V. Naulin, Phys. Rev. E 71, 015402(R), (2005).
cxpb  The poloidal coordinate is made to run from X-point
cxpb  to X-point in order to avoid strong discontinuities
cxpb  at the divertor throats, so that the cos(s) factor
cxpb  vanishes there.
cxpb  The model is applied inside the separatrix and an
cxpb  effective diffusion coefficient is used outside.
cxpb

*   ..subprogram start-up calls
      call subini ('set_transport_xpb')
*   ..test nx, ny, ns
      call xertst (0.le.nx.and.0.le.ny, 'faulty argument nx, ny')
      call xertst (1.le.ns, 'faulty argument ns')
*   ..set n2
      n2 = (nx+2)*(ny+2)
*   ..extensive tests on first few calls
      if (ncall.lt.3) then
*    ..test bb
       call b2xvsg (n2, bb(-1,-1,3), 1, 'bb3', '.gt.')
*    ..test state
       call b2xvsg (n2, hx, 1, 'hx', '.gt.')
       call b2xvsg (n2*ns, na, 1, 'na', '.gt.')
       call b2xvsg (n2*2, ni, 1, 'ni', '.gt.')
       call b2xvsg (n2, ne, 1, 'ne', '.gt.')
       call b2xvsg (n2, te, 1, 'te', '.gt.')
       call b2xvsg (n2, ti, 1, 'ti', '.gt.')
       call b2xvsg (n2*ns, dna0, 1, 'dna0', '.ge.')
      endif

*    ..initial set-up
      if (ncall.eq.0) then
        write(*,*) 'Using set_transport_xpb'
        call ipgetr ('set_transport_alpha', alpha)
        call get_jsep(nx,ny,jxi,jxa,jsep)
      endif
*   ..compute plasma pressure from charged species only
      call b2xppe (nx, ny, ne, te, pe)
      rzb = 0.0_R8
      call b2xppb (nx, ny, rzb, ni(-1,-1,1), te, ti, pri)
      pp = pe + pri      ! plasma pressure
*   ..compute geometrical quantities
      coss = 0.0_R8
      L_perp = 0.0_R8
      width = 0.0_R8
      perimeter = 0.0_R8
      R = 0.0_R8
      ir = 0
      do ix = -1, nx
        if (on_closed_surface(ix,0)) then
          ir = ir + 1
          perimeter = perimeter + hx(ix,0)
          R = R + 0.5_R8*(crx(ix,0,0)+crx(ix,0,1))*hx(ix,0)
          width(ix) = 0.5_R8 * hy1(ix,0)
          do iy = 0, jsep
            width(ix) = width(ix) + 0.5_R8 * (hy1(ix,iy-1)+hy1(ix,iy))
          end do
          width(ix) = width(ix) + 0.5_R8 * hy1(ix,jsep)
          if (pp(ix,0).gt.pp(ix,jsep)) then
            L_perp = L_perp + width(ix) / log(pp(ix,0)/pp(ix,jsep))
          else
            L_perp = L_perp + width(ix)
          endif
        end if
      end do
      R = R / perimeter
      L_perp = L_perp / ir
cxpb  Compute cos(s) factor
      if (nnreg(0).eq.8) then
         do iy = -1, jsep
cxpb  Compute inner SOL part (coss > 0 by convention)
            coss(leftcut(1),iy) = 0.5_R8 * hx(leftcut(1),iy)/
     1         (sqrt(bb(leftcut(1),iy,0)**2+bb(leftcut(1),iy,1)**2)/
     2          bb(leftcut(1),iy,3))
            do ix = leftcut(1)+1, leftcut(2)-1
              coss(ix,iy) = coss(ix-1,iy) + 0.5_R8 * hx(ix-1,iy)/
     1         (sqrt(bb(ix-1,iy,0)**2+bb(ix-1,iy,1)**2)/bb(ix-1,iy,3))
     2         + 0.5_R8 * hx(ix,iy)/
     3         (sqrt(bb(ix,iy,0)**2+bb(ix,iy,1)**2)/bb(ix,iy,3))
            end do
            seglen = coss(leftcut(2)-1,iy)
     .       + 0.5_R8 * hx(leftcut(2)-1,iy)/
     1       (sqrt(bb(leftcut(2)-1,iy,0)**2+bb(leftcut(2)-1,iy,1)**2)/
     2       bb(leftcut(2)-1,iy,3))
            coss(leftcut(1):leftcut(2)-1,iy) =
     .       sin(pi*coss(leftcut(1):leftcut(2)-1,iy)/seglen)
cxpb  Compute outer SOL part (coss < 0 by convention)
            coss(rightcut(2),iy) = 0.5_R8 * hx(rightcut(2),iy)/
     1         (sqrt(bb(rightcut(2),iy,0)**2+bb(rightcut(2),iy,1)**2)/
     2          bb(rightcut(2),iy,3))
            do ix = rightcut(2)+1, rightcut(1)-1
              coss(ix,iy) = coss(ix-1,iy) + 0.5_R8 * hx(ix-1,iy)/
     1         (sqrt(bb(ix-1,iy,0)**2+bb(ix-1,iy,1)**2)/bb(ix-1,iy,3))
     2         + 0.5_R8 * hx(ix,iy)/
     3         (sqrt(bb(ix,iy,0)**2+bb(ix,iy,1)**2)/bb(ix,iy,3))
            end do
            seglen = coss(rightcut(1)-1,iy) +
     1       0.5_R8 * hx(rightcut(1)-1,iy)/
     1       (sqrt(bb(rightcut(1)-1,iy,0)**2+bb(rightcut(1)-1,iy,1)**2)/
     2       bb(rightcut(1)-1,iy,3))
            coss(rightcut(2):rightcut(1)-1,iy) =
     .       -sin(pi*coss(rightcut(2):rightcut(1)-1,iy)/seglen)
         end do
      else if (nnreg(0).eq.4 .or. nnreg(0).eq.7) then
cxpb  Compute cos(s) factor
         do iy = -1, jsep
            coss(leftcut(1),iy) = 0.5_R8 * hx(leftcut(1),iy)/
     1         (sqrt(bb(leftcut(1),iy,0)**2+bb(leftcut(1),iy,1)**2)/
     2          bb(leftcut(1),iy,3))
            do ix=leftcut(1)+1,rightcut(1)-1
              coss(ix,iy) = coss(ix-1,iy) + 0.5_R8 * hx(ix-1,iy)/
     1         (sqrt(bb(ix-1,iy,0)**2+bb(ix-1,iy,1)**2)/bb(ix-1,iy,3))
     2         + 0.5_R8 * hx(ix,iy)/
     3         (sqrt(bb(ix,iy,0)**2+bb(ix,iy,1)**2)/bb(ix,iy,3))
            end do
            seglen = coss(rightcut(1)-1,iy) +
     1       0.5_R8 * hx(rightcut(1)-1,iy)/
     1       (sqrt(bb(rightcut(1)-1,iy,0)**2+bb(rightcut(1)-1,iy,1)**2)/
     2       bb(rightcut(1)-1,iy,3))
            coss(leftcut(1):rightcut(1)-1,iy) =
     .       sin(2.0_R8*pi*coss(leftcut(1):rightcut(1)-1,iy)/seglen)
         end do
      else
         call xerrab
     .     ('Invalid number of regions : Case not yet coded!')
      end if
*   ..computation
      wb = 2.0_R8 * L_perp / R
      do is = 0, ns-1
        if (.not.is_neutral(is)) then
          do ix = -1, nx
            do iy = -1, jsep
              vla0(ix,iy,1,is) = -alpha*wb*coss(ix,iy)*dna0(ix,iy,is)/
     .         (sqrt(am(is)*mp*te(ix,iy))/qe/bb(ix,iy,3))  ! conversion factor rho_s
            enddo
            do iy = jsep+1, ny
              vla0(ix,iy,1,is) = 0.0_R8
              dna0(ix,iy,is) = max(switch%b2tqna_min_df0,
     .         min(switch%b2tqna_max_df0,
     .         dna0(ix,jsep,is)+vla0(ix,jsep,1,is)*hy1(ix,jsep)))
            enddo
          enddo
        endif
      enddo
*   ..return
      ncall = ncall+1
      call subend ()
      return
      end subroutine set_transport_xpb

c mw Added routine set_transport_mw
c idea: include radial velocity profile for ions between the top
c of the machine and the X-point along the low field side
c under development

      subroutine set_transport_mw(nx, ny, ns, ne, jsep, jxa,
     & dna0, vla0, hci0, hcib, hce0)
      use b2mod_types
      use b2mod_transport_namelist
      use b2mod_input_profile
      use b2mod_constants
      use b2mod_time
      use b2mod_b2cmpa
      use b2mod_b2cmpt
      use b2mod_subsys
      implicit none
*   ..input arguments (unchanged on exit)
      integer nx, ny, ns, jsep, jxa
*   ..inout arguments
      real (kind=R8) ::
     *   dna0(-1:nx,-1:ny,0:ns-1),
     &   vla0(-1:nx,-1:ny,0:1,0:ns-1),
     &   hci0(-1:nx,-1:ny), hcib(-1:nx,-1:ny,0:ns-1),
     &   ne(-1:nx,-1:ny)
      real (kind=R8) ::
     *   hce0(-1:nx,-1:ny)
*   ..common blocks
      integer ncall, ix, iy, is, xtop, xbottom
      integer mw_interpol, mw_jxa, mw_jsep                           !mw
      real (kind=R8) ::                                              !mw
     *     vsep, vwall,                                              !mw
c     *     vtop, vox,
     &     mw_flux, mw_alpha, mw_flux_wall, vold, mw_fluxalpha       !mw
       save ncall,
     *     vsep, vwall,                                              !mw
c     *     vtop, vox,
     &     mw_interpol, mw_flux, mw_alpha, mw_flux_wall              !mw
      data ncall/0/,
     * vsep/0.0_R8/, vwall/0.0_R8/,                                  !mw
c     * vtop/0.0_R8/, vox/0.0_R8/,                                    !mw
     & mw_flux/0.0_R8/, mw_alpha/1.0_R8/,mw_fluxalpha/0.0_R8/,       !mw
     & mw_interpol/0/, mw_flux_wall/0.0_R8/,                         !mw
     & vold/0.0_R8/                                                  !mw
* ..preliminaries
*   ..subprogram start-up calls
      call subini ('set_transport_mw')
*   ..set internal parameters on first call
      if (ncall.eq.0) then
        call ipgeti ('b2tqna_mw_ix1', xtop)
        call ipgeti ('b2tqna_mw_ix2', xbottom)
        call ipgetr ('b2tqna_mw_vsep', vsep)
        call ipgetr ('b2tqna_mw_vwall', vwall)
        call ipgetr ('b2tqna_mw_flux', mw_flux)
        mw_flux_wall = mw_flux
        call ipgetr ('b2tqna_mw_flux_wall', mw_flux_wall)
        call ipgetr ('b2tqna_mw_alpha', mw_alpha)
c        call ipgetr ('b2tqna_mw_vtop', vtop)
c        call ipgetr ('b2tqna_mw_voxpoint', vox)
        call ipgeti ('b2tqna_mw_interpol', mw_interpol)
        mw_jxa = jxa !pre set value for mw_jxa = standard ix for midplane
        call ipgeti ('b2tqna_mw_jxa', mw_jxa)
        mw_jsep = jsep
        call ipgeti ('b2tqna_mw_jsep', mw_jsep)
        call ipgetr ('b2tqna_mw_fluxalpha', mw_fluxalpha)
      endif

*--------setting diffusive and convective transport coefficients

      do iy=-1, ny
        do ix=-1, nx
c         inside separatrix
          if(ix.ge.xtop.and.ix.le.xbottom) then
c         in the transition zone
          if(iy.ge.-1.and.iy.le.mw_jsep) then
            dna0(ix,iy,:)=dna0(ix,iy,:)
            hce0(ix,iy)=hce0(ix,iy)
            hcib(ix,iy,:)=hcib(ix,iy,:)
            vla0(ix,iy,0,:) = vla0(ix,iy,0,:)
            vla0(ix,iy,1,1) = vsep
            if (mw_interpol.ge.3) then
              vla0(ix,iy,1,1) = mw_flux * mw_alpha / ne(ix,iy)
            endif
          endif
c         in the SOL
          if(iy.gt.mw_jsep.and.iy.le.ny) then
            dna0(ix,iy,:)=dna0(ix,iy,:)
            hce0(ix,iy)=hce0(ix,iy)
            hcib(ix,iy,:)=hcib(ix,iy,:)
            vla0(ix,iy,0,:) = vla0(ix,iy,0,:)
            if(mw_interpol.eq.0) then !default value
              vla0(ix,iy,1,1) = (vwall-vsep)/(ny-(mw_jsep+1))*
     &         (iy-(mw_jsep+1))+vsep
            elseif(mw_interpol.eq.1.and.ix.le.mw_jxa) then !sin poloidal
              vla0(ix,iy,1,1)=(((vwall-vsep)/(ny-(mw_jsep+1))*
     &         (iy-(mw_jsep+1)))+vsep)*
     &         sin(pi/2.0_R8*(ix-xtop)/(mw_jxa-xtop))
            elseif(mw_interpol.eq.1.and.mw_jxa.lt.ix) then !sin poloidal
              vla0(ix,iy,1,1)=(((vwall-vsep)/(ny-(mw_jsep+1))*
     &         (iy-(mw_jsep+1)))+vsep)*sin(pi/2.0_R8*(ix-xbottom)/
     &         (mw_jxa-xbottom))
            elseif(mw_interpol.eq.2) then !sin radial
              vla0(ix,iy,1,1) = (vwall-vsep)*sin(pi/2.0_R8*(iy-mw_jsep)/
     &         (ny-mw_jsep))+vsep
            elseif(mw_interpol.eq.3) then
              vla0(ix,iy,1,1) = mw_flux / ne(ix,iy)
            elseif(mw_interpol.eq.4.and.ix.le.mw_jxa) then !sin poloidal
              vla0(ix,iy,1,1) = mw_flux / ne(ix,iy)*
     &         sin(pi/2.0_R8*(ix-xtop)/(mw_jxa-xtop))
            elseif(mw_interpol.eq.4.and.mw_jxa.lt.ix) then !sin poloidal
              vla0(ix,iy,1,1) = mw_flux / ne(ix,iy)*
     &         sin(pi/2.0_R8*(ix-xbottom)/(mw_jxa-xbottom))
            elseif(mw_interpol.eq.5.and.ix.le.mw_jxa) then
              if(topiy(ix,iy).le.ny) then
                if(ne(ix,iy) < ne(topix(ix,iy),topiy(ix,iy))) then
                  vla0(ix,iy,1,1) =
     &             0.9_R8*vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)
                else
                  vla0(ix,iy,1,1) = mw_flux / ne(ix,iy)*
     &             sin(pi/2.0_R8*(ix-xtop)/(mw_jxa-xtop))
                endif
              else
                if(ne(ix,iy).gt.ne(bottomix(ix,iy),bottomiy(ix,iy)))
     >           then
                  vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) =
     &             0.9_R8*vla0(ix,iy,1,1)
                  vla0(ix,iy,1,1) =
     &             vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)
                else
                  vla0(ix,iy,1,1) = mw_flux_wall / ne(ix,iy)*
     &             sin(pi/2.0_R8*(ix-xtop)/(mw_jxa-xtop))
                endif
              endif
            elseif(mw_interpol.eq.5.and.mw_jxa.lt.ix) then
              if(topiy(ix,iy).le.ny) then
                if(ne(bottomix(ix,iy),bottomiy(ix,iy)).le.ne(ix,iy))
     >           then
                  vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) =
     &             0.9_R8*vla0(ix,iy,1,1)
                else
                  vla0(ix,iy,1,1) = mw_flux / ne(ix,iy)*
     &             sin(pi/2.0_R8*(ix-xbottom)/(mw_jxa-xbottom))
                endif
              else
                if(ne(ix,iy).gt.ne(bottomix(ix,iy),bottomiy(ix,iy)))
     >           then
                  vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) =
     &             0.9_R8*vla0(ix,iy,1,1)
                  vla0(ix,iy,1,1) =
     &             vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)
                else
                  vla0(ix,iy,1,1) = mw_flux_wall / ne(ix,iy)*
     &             sin(pi/2.0_R8*(ix-xbottom)/(mw_jxa-xbottom))
                endif
              endif
            elseif(mw_interpol.eq.6.and.ix.le.mw_jxa) then
              if(topiy(ix,iy).le.ny) then
                if(ne(bottomix(ix,iy),bottomiy(ix,iy)).le.ne(ix,iy))
     >           then
                  vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) =
     &             0.9_R8*vla0(ix,iy,1,1)
                else
                  vla0(ix,iy,1,1) = mw_flux / ne(ix,iy)
                endif
              else
                vla0(ix,iy,1,1) = mw_flux_wall / ne(ix,iy)
              endif
            elseif(mw_interpol.eq.6.and.mw_jxa.lt.ix) then
              if(topiy(ix,iy).le.ny) then
                if(ne(ix,iy).lt.ne(topix(ix,iy),topiy(ix,iy))) then
                  vla0(ix,iy,1,1) =
     &             0.9_R8*vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)
                else
                  vla0(ix,iy,1,1) = mw_flux / ne(ix,iy)
                endif
              else
                vla0(ix,iy,1,1) = mw_flux_wall / ne(ix,iy)
              endif
c MW working
            elseif(mw_interpol.eq.7.and.ix.le.mw_jxa) then
              if(topiy(ix,iy).le.ny) then
                if(ne(ix,iy).lt.ne(topix(ix,iy),topiy(ix,iy))) then
                  vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) =
     &             0.9_R8*vla0(ix,iy,1,1)
                  vla0(ix,iy,1,1) =
     &             vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)*
     &             ne(bottomix(ix,iy),bottomiy(ix,iy))/ne(ix,iy)
                else
                  vla0(ix,iy,1,1) = mw_flux / ne(ix,iy)
                endif
              else
                if(ne(bottomix(ix,iy),bottomiy(ix,iy)).le.ne(ix,iy))
     >           then
                  vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) =
     &             0.9_R8*vla0(ix,iy,1,1)
                  vla0(ix,iy,1,1) =
     &             vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)*
     &             ne(bottomix(ix,iy),bottomiy(ix,iy))/ne(ix,iy)
                else
                  vla0(ix,iy,1,1) = mw_flux_wall / ne(ix,iy)
                endif
              endif
            elseif(mw_interpol.eq.7.and.mw_jxa.lt.ix) then
              if(topiy(ix,iy).le.ny) then
                if(ne(ix,iy).le.ne(topix(ix,iy),topiy(ix,iy))) then
                  vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) =
     &             0.9_R8*vla0(ix,iy,1,1)
                  vla0(ix,iy,1,1) =
     &             vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)*
     &             ne(bottomix(ix,iy),bottomiy(ix,iy))/ne(ix,iy)
                else
                  vla0(ix,iy,1,1) = mw_flux / ne(ix,iy)
                endif
              else
                if(ne(bottomix(ix,iy),bottomiy(ix,iy)).le.ne(ix,iy))
     >           then
                  vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) =
     &             0.9_R8*vla0(ix,iy,1,1)
                  vla0(ix,iy,1,1) =
     &             vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)*
     &             ne(bottomix(ix,iy),bottomiy(ix,iy))/ne(ix,iy)
                else
                  vla0(ix,iy,1,1) = mw_flux_wall / ne(ix,iy)
                endif
              endif
c MW working end
c MW working 2
            elseif(mw_interpol.eq.8) then
              if(topiy(ix,iy).le.ny) then
                if(ne(ix,iy).le.ne(topix(ix,iy),topiy(ix,iy))) then
                   vold = vla0(ix,iy,1,1)
                   vla0(ix,iy,1,1) = vold - vold * 0.5_R8 * mw_fluxalpha
                 if(vla0(ix,iy,1,1).lt.0.0_R8) then
                   vla0(ix,iy,1,1) = 0.0_R8
                 endif
                else
                  vla0(ix,iy,1,1) = (mw_flux / ne(ix,iy) -
     &            vla0(ix,iy,1,1)) * mw_fluxalpha + vla0(ix,iy,1,1)
                endif
              else
                if(ne(bottomix(ix,iy),bottomiy(ix,iy)).le.ne(ix,iy))
     >           then
                  vold = vla0(ix,iy,1,1)
                  vla0(ix,iy,1,1) = vold - vold * 0.5_R8 * mw_fluxalpha
                  if(vla0(ix,iy,1,1).lt.0.0_R8) then
                    vla0(ix,iy,1,1) = 0.0_R8
                  endif
                else
                  vla0(ix,iy,1,1) = (mw_flux_wall / ne(ix,iy) -
     &            vla0(ix,iy,1,1)) * mw_fluxalpha + vla0(ix,iy,1,1)
                endif
              endif
c MW working end 2
c MW working 3
c MW same as int8 + mw_flux also for cells at mw_jsep - transport
c through separatrix
C This is the one really used...
            elseif(mw_interpol.eq.9) then
              if(topiy(ix,iy).le.ny) then
                if(ne(ix,iy).le.ne(topix(ix,iy),topiy(ix,iy))) then
                   vold = vla0(ix,iy,1,1)
                   vla0(ix,iy,1,1) = vold - vold * 0.5_R8 * mw_fluxalpha
                  if(vla0(ix,iy,1,1).lt.0.0_R8) then
                    vla0(ix,iy,1,1) = 0.0_R8
                  endif
                else
                  vla0(ix,iy,1,1) = (mw_flux / ne(ix,iy) -
     &            vla0(ix,iy,1,1)) * mw_fluxalpha + vla0(ix,iy,1,1)
                endif
                if(iy.eq.mw_jsep+1) then
                  if(ne(bottomix(ix,iy),bottomiy(ix,iy)).le.ne(ix,iy))
     &             then
                    vold = vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)
                    vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) =
     &               vold - vold * 0.5_R8 * mw_fluxalpha
                    if(vla0(bottomix(ix,iy),
     &                      bottomiy(ix,iy),1,1).lt.0.0_R8) then
                      vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) = 0.0_R8
                    endif
                  else
                    vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1) =
     &              (mw_flux / ne(bottomix(ix,iy),bottomiy(ix,iy)) -
     &               vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)) *
     &               mw_fluxalpha +
     &               vla0(bottomix(ix,iy),bottomiy(ix,iy),1,1)
                  endif
                endif
              else
                if(ne(bottomix(ix,iy),bottomiy(ix,iy)).le.ne(ix,iy))
     >           then
                  vold = vla0(ix,iy,1,1)
                  vla0(ix,iy,1,1) = vold - vold * mw_fluxalpha
                  if(vla0(ix,iy,1,1).lt.0.0_R8) then
                    vla0(ix,iy,1,1) = 0.0_R8
                  endif
                else
                  vla0(ix,iy,1,1) = (mw_flux_wall / ne(ix,iy) -
     &            vla0(ix,iy,1,1)) * mw_fluxalpha + vla0(ix,iy,1,1)
                endif
              endif
c MW working end 3
            else
              write(*,*) 'mw_interpol = ',mw_interpol,' not coded'
              call xerrab ('mw_interpol value not coded')
            endif
          endif
          else
            dna0(ix,iy,:)=dna0(ix,iy,:)
            hce0(ix,iy)=hce0(ix,iy)
            hcib(ix,iy,:)=hcib(ix,iy,:)
            vla0(ix,iy,:,:) = vla0(ix,iy,:,:)
          endif
        enddo !end ix loop
      enddo !end iy loop
      do ix=-1,nx
        do iy=-1,ny
          hci0(ix,iy)=0.0_R8
          do is=0,ns-1
            if (switch%tn_style.eq.0.or.
     &         (switch%tn_style.eq.1.and..not.is_neutral(is)).or.
     &         (switch%tn_style.eq.2.and.
     &         (.not.is_neutral(is).or.nint(zn(is)).ne.1)))
     >       hci0(ix,iy)=hci0(ix,iy)+hcib(ix,iy,is)
          enddo
        enddo
      enddo

* ..return
      ncall = ncall+1
      call subend ()
      return

      end subroutine set_transport_mw

      subroutine set_transport_blob(nx, ny, ns, jsep, jxa, vla0)
      use b2mod_types
      use b2mod_geo
      use b2mod_b2cmpa
      use b2mod_indirect
      use b2mod_transport_namelist
      use b2mod_subsys
      implicit none
*   ..input arguments (unchanged on exit)
      integer nx, ny, ns, jsep, jxa
*   ..output arguments
      real (kind=R8) ::
     &   vla0(-1:nx,-1:ny,0:1,0:ns-1)
*   ..local variables
      integer ncall
      integer ix, iy, is, ibegin, iend
      real (kind=R8) :: dx(-1:nx), dy(-1:ny), p_p(-1:nx), p_r(-1:ny)
      real (kind=R8) :: dbegin, dend, fac
*   ..procedures
      real (kind=R8) :: hy1
      intrinsic sqrt, max
      external xerrab
*   ..initialisation
      save ncall, ibegin, iend
      data ncall /0/
*   ..statement functions
      hy1(ix,iy)=hy(ix,iy)*qz(ix,iy,1)

c*** "Blobby" convection following S. Krasheninnikov
c*** Here we assume the power radial profile of the outward velocity,
c*** starting from zero at the separatrix and reaching the specified
c*** value at the grid edge. The poloidal profile is of a bell shape
c*** determined by two powers: (1-x**n1)**n2.

* ..preliminaries
*   ..subprogram start-up calls
      call subini ('set_transport_blob')
      if (ncall.eq.0) then
        if (nnreg(0).eq.2.or.nnreg(0).eq.5) then
          ibegin=-1
          iend=nx
        else if (nnreg(0).eq.4) then
          ibegin=leftcut(1)
          iend=rightcut(1)-1
        else if (nnreg(0).eq.7) then
          ibegin=leftcut(1)
          iend=rightcut(1)-1
        else if (nnreg(0).eq.8) then
          ibegin=leftcut(2)
          iend=rightcut(1)-1
        else
          call xerrab('Unexpected geometry for blobby transport!')
        endif
      endif

c*** We compute the radial distance away from the separatrix
      dy(jsep+1)=0.5_R8*hy1(jxa,jsep+1)
      do iy=jsep+2,ny
        dy(iy)=dy(iy-1)+0.5_R8*(hy1(jxa,iy-1)+hy1(jxa,iy))
      enddo
c*** Calculate the radial profile as a function of the cell index
      do iy=jsep+1,ny
        p_r(iy)=dy(iy)/dy(ny)
      enddo

c*** We compute the poloidal distance away from the midplane
      dx(jxa)=0.0_R8
      do ix=jxa-1,ibegin,-1
        dx(ix)=dx(ix+1)+0.5_R8*(hx(ix+1,jsep+1)+hx(ix,jsep+1))
      enddo
      dbegin=dx(ibegin)+0.5_R8*hx(ibegin,jsep+1)
      do ix=jxa+1,iend
        dx(ix)=dx(ix-1)+0.5_R8*(hx(ix-1,jsep+1)+hx(ix,jsep+1))
      enddo
      dend=dx(iend)+0.5_R8*hx(iend,jsep+1)
c*** Calculate the poloidal profile as a function of the cell index
      do ix=ibegin,jxa-1
        p_p(ix)=dx(ix)/dbegin
      enddo
      p_p(jxa)=0.0_R8
      do ix=jxa+1,iend
        p_p(ix)=dx(ix)/dend
      enddo

c*** Combine the profiles
c*** We only apply this in the outer SOL region
      do is=0, ns-1
        if (.not.is_neutral(is)) then
          do ix=ibegin, iend
            fac=max(0.0_R8,(1.0_R8-p_p(ix)**pw1_cnv(is))**pw2_cnv(is))*
     .       vout_cnv(is)
            do iy=jsep+1, ny
              vla0(ix,iy,1,is)=fac*p_r(iy)**pw0_cnv(is)
            end do
          end do
        end if
      end do

* ..return
      ncall = ncall+1
      call subend ()
      return

      end subroutine set_transport_blob

      subroutine set_transport_disruption(nx, ny, ns,
     & dna0, dpa0, vla0, vsa0, hci0, hcib, hce0, sig0, alf0,
     & na, ne, te, ti, crx, hy1)
      use b2mod_types
      use b2mod_rates
      use b2mod_transport_namelist
      use b2mod_input_profile
      use b2mod_constants
      use b2mod_time
      use b2mod_b2cmpt
      use b2mod_transport_disruption
      use b2mod_subsys
      implicit none
*   ..input arguments (unchanged on exit)
      integer nx, ny, ns
      real (kind=R8) ::
     *   te(-1:nx,-1:ny), crx(-1:nx,-1:ny,0:3),
     *   ti(-1:nx,-1:ny), hy1(-1:nx,-1:ny)
*   ..in/out arguments
      real (kind=R8) ::
     *   dna0(-1:nx,-1:ny,0:ns-1), dpa0(-1:nx,-1:ny,0:ns-1),
     &   vla0(-1:nx,-1:ny,0:1,0:ns-1), vsa0(-1:nx,-1:ny,0:ns-1),
     &   hci0(-1:nx,-1:ny), hcib(-1:nx,-1:ny,0:ns-1)
      real (kind=R8) :: dfhce, dfhcb
      real (kind=R8) :: ne(-1:nx,-1:ny), na(-1:nx,-1:ny,0:ns-1)
      real (kind=R8) ::
     *   hce0(-1:nx,-1:ny), sig0(-1:nx,-1:ny), alf0(-1:nx,-1:ny)
*   ..local variables
      integer ncall, ix, iy, is, ixref, iyref
      integer get_quenching
      real (kind=R8):: get_time_quenching
      save ncall, ixref, iyref
*   ..initialisation
      data ncall/0/

*   ..procedures
      external ipgeti, ipgetr, xertst
* ..preliminaries
*   ..subprogram start-up calls
      call subini ('set_transport_disruption')
*   ..set internal parameters on first call
      if (ncall.eq.0) then
        call alloc_b2mod_transport_disruption(mpg)
        if(nnreg(0).eq.4) then
          if (LSN) then
            ixref=rightcut(1)-(rightcut(1)-leftcut(1))/4
          else
            ixref=leftcut(1)+(rightcut(1)-leftcut(1))/4
          endif
          iyref=2*topcut(1)/3
        elseif(nnreg(0).eq.5) then
          ixref=leftcut(1)+(rightcut(1)-leftcut(1))/2
          iyref=2*topcut(1)/3
        elseif(nnreg(0).eq.7) then
          ixref=rightcut(1)-(rightcut(1)-leftcut(1))/4
          iyref=2*topcut(1)/3
        elseif(nnreg(0).eq.8) then
          ixref=(rightcut(1)+rightcut(2))/2
          iyref=2*min(topcut(1),topcut(2))/3
        elseif(nnreg(0).eq.2) then
          ixref=nx/2
          iyref=2*topcut(1)/3
        else
          ixref=nx/2
          iyref=ny/2
        endif
        iyref = icsepomp-1
        call ipgeti ('set_transport_ixref', ixref)
        call xertst (-1.le.ixref.and.ixref.le.nx,
     1   'faulty argument set_transport_ixref')
        call ipgeti ('set_transport_iyref', iyref)
        call xertst (1.le.iyref.and.iyref.le.nomp,
     1   'faulty argument set_transport_iyref')

        quenching = 0
        time_quenching = 0._R8
        call ipgeti ('b2tqna_quenching', get_quenching)
        call ipgetr ('b2tqna_time_quenching', get_time_quenching)
        quenching = get_quenching
        time_quenching = get_time_quenching

        write(*,*) 'Quenching: ', quenching

*   ..calculate profile f_quench(ix,iy) for chi_e, chi_i, and Dn_i   !cjk
*         f_quench=1
*         i.e. constant profile
        if (quenching .eq. 1) then
          do iy=-1,ny
*         ..flux surface label
            rho_(iy) = (crx(ixref,iy,0)+crx(ixref,iy,2))/2._R8
            do ix=-1,nx
              f_quench(ix,iy)=1._R8
            enddo
          enddo
        endif

      endif

*   ..strongly enhanced perpendicular heat and particle transport for  !cjk
*       plasma disruption (quenching=1, time > time_quenching)
*
*       chi_e=1000*f_quench*ne_ref/ne*Te^5/2*geometry_factor
*       chi_i=1000/sqrt(mi/me)*f_quench*ni_ref/ni*Ti^5/2*geometry_factor
*       Dn_i=1000/sqrt(mi/me)*f_quench*Ti^5/2*geometry_factor
*
*       i.e. kappa_perp,e and kappa_perp,i independent of ne and ni

      if (quenching .eq. 1) then
         if (tim .ge. time_quenching) then
           do ix=-1,nx
             do iy=-1,ny
               dfhce=1.e3_R8*f_quench(ix,iy)*(ne(ixref,iyref)/
     *               ne(ix,iy))*(te(ix,iy)/(1.e3_R8*ev))**2.5_R8*
     *               (hy1(ix,iy)/hy1(ixref,iy))**2
               do is=0, ns-1
*          charged ions only
                 if (.not. is_neutral(is)) then
                   dfhcb=1.e3_R8*f_quench(ix,iy)/sqrt(am(is)*mp/me)*
     *                   (na(ixref,iyref,is)/na(ix,iy,is))*
     *                   (ti(ix,iy)/(1.e3_R8*ev))**2.5_R8*
     *                   (hy1(ix,iy)/hy1(ixref,iy))**2
                   hcib(ix,iy,is)=hcib(ix,iy,is)+dfhcb*na(ix,iy,is)
                   hci0(ix,iy)=hci0(ix,iy)+dfhcb*na(ix,iy,is)
                   dna0(ix,iy,is)=dna0(ix,iy,is)+1.e3_R8*
     *                   f_quench(ix,iy)/sqrt(am(is)*mp/me)*
     *                   (ti(ix,iy)/(1.e3_R8*ev))**2.5_R8*
     *                   (hy1(ix,iy)/hy1(ixref,iy))**2
                 endif
               enddo
               hce0(ix,iy)=hce0(ix,iy)+dfhce*ne(ix,iy)
             enddo
           enddo
         endif
      endif

* ..return
      ncall = ncall+1
      call subend ()
      return

      end subroutine set_transport_disruption

      subroutine set_profile(fnm, n, coord, fun)                        !srv 01.03.07 {
      use b2mod_types
      implicit none
      character*(*) fnm
      integer :: n, iy
      real (kind=R8) :: coord(-1:n), fun(-1:n)

      real (kind=R8), allocatable, save :: r(:), f(:), b(:), c(:), d(:)
      integer :: ndat, i
      real (kind=R8) :: t0, t1
      real (kind=R8), external :: dseval

*   ..read data in order to determine ndat
      open(70,file=trim(fnm))
      ndat = 0
      do
        read(70,*,end=10) t0, t1
        ndat = ndat + 1
      enddo
   10 close(70)

      write(*,"(/' The length of file ',a,' is ',i4/)") trim(fnm), ndat

      allocate (r(1:ndat), f(1:ndat), b(1:ndat), c(1:ndat), d(1:ndat))

      open(70,file=trim(fnm))
      do iy = 1, ndat
        read(70,*) r(iy), f(iy)
      enddo
      close(70)
      do iy = 1, ndat-1
        call xertst (r(iy).lt. r(iy+1),
     1  'Sequence of coordinates in file '//fnm//' is not monotonic')
      enddo

!            call dcscon (ndat, r, f, ibreak, break, cscoef)
!            write(*,*) ' ibreak = ', ibreak
!            ideriv = 0
!            nintv  = ndat-1
!            call dcs1gd (ideriv, ndat, r, nintv, break, cscoef, pf)
!            do iy = 1,ndat
!             pf(iy-2) = dcsval(r(iy), nintv, break, cscoef)
!             write(*,*) r(iy), pf(iy-2)
!            enddo

!        CALL DSPLINE(NDAT, R, F, B, C, D)
*   ..the simplest linear interpolation
      do i = 1, ndat-1
        b(i) = (f(i+1)-f(i))/(r(i+1)-r(i))
      enddo
      b(ndat) = b(ndat-1)
      c = 0.0_R8
      d = 0.0_R8
      do i = -1, n
        fun(i) = dseval(ndat, coord(i), r, f, b, c, d)
        write(*,*) coord(i), fun(i)
      enddo

      deallocate(r, f, b, c, d)

      end subroutine set_profile                                      !srv 01.03.07 }
#endif

      subroutine set_transport_neo(nCv, ns, switch, geo, mpg, pl, dv,
     &  rt, dna0, vla0, hci0, hcib, hce0, hvi0, hve0)
      use b2mod_types
      use b2mod_constants
     & , only : ev
      use b2mod_b2cmpa
      use b2mod_ranges
      use b2mod_neoclassical
      use b2mod_switches
      use b2mod_transpbgr_namelist
      use b2mod_subsys
      use b2us_geo
      use b2us_map
      use b2us_plasma
      implicit none
*   ..input arguments (unchanged on exit)
      integer, intent(in) :: nCv, ns
      type (switches), intent(in) :: switch
      type (geometry), intent(in) :: geo
      type (mapping), intent(in) :: mpg
      type (B2Plasma), intent(in) :: pl
      type (B2Derivatives), intent(in) :: dv
      type (B2Rates), intent(in) :: rt
*   ..input/output arguments
      real (kind=R8), intent(inout) ::
     &  dna0(nCv,0:ns-1), vla0(nCv,0:1,0:ns-1),
     &  hci0(nCv), hcib(nCv,0:ns-1), hce0(nCv),
     &  hvi0(nCv,0:1), hve0(nCv,0:1)
*-----------------------------------------------------------------------
*.documentation
*
*     SET_TRANSPORT_NEO adds to the anomalous transport coefficients
*     the neoclassical ones calculated by NEOART on closed flux surfaces,
*     assuming the following structure for the particle and heat fluxes
*       gamma(i,j) = - dd(i,j)*grad.n(i,j) + vvn(i,j)*den(i,j)
*       q(i,j) = - den(i,j)*chi(i,j)*grad.T(i) + den(i,j)*vwt(i,j)*T(i)
*     both already including the Ware pinch: therefore no contributions
*     to dpa0, vsa0, sig0, and alf0.
*     On open flux surfaces, the constant background transport given in
*     b2.transpbgr.parameters is added.
*     The coefficients are recalculated when newneo is true (set in
*     b2mndt every b2tqna_neoclassical_time_steps time steps).
*
*-----------------------------------------------------------------------
*   ..local variables
      integer :: iCv, iFt, is, ispecies, istate, j, jstart, jend,
     &           jfirst, jlast, k, kfirst, klast, nt
      real (kind=R8) :: c1, c2, dist, epsn, rho, vfac
      parameter (epsn=1.0e-3_R8)
      real (kind=R8), allocatable ::
     &  t(:), den(:,:), ds(:,:,:), vtn(:,:), kappa(:,:), vw(:,:),
     &  ta(:,:), dena(:,:,:), face(:,:,:,:), cell(:,:,:,:)

*   ..procedures
      external neodv, neochi, xertst

*   ..subprogram start-up calls
      call subini ('set_transport_neo')

*   ..species, geometric parameters and background transport
      if (.not.allocated(neo_tube)) then
        write(*,*) 'NEOART option ', switch%neoclassical_ic,
     &   ' has been used'
        if(switch%neoclassical_ic.eq.0)
     1   write(*,*) '  NEOART: classical'
        if(switch%neoclassical_ic.eq.1)
     1   write(*,*) '  NEOART: banana plateau'
        if(switch%neoclassical_ic.eq.2)
     1   write(*,*) '  NEOART: Pfirsch-Schlueter'
        if(switch%neoclassical_ic.eq.3)
     1   write(*,*) '  NEOART: banana plateau + Pfirsch-Schlueter'
        if(switch%neoclassical_ic.eq.4)
     1   write(*,*) '  NEOART: all'
        call read_b2mod_neoclassical_namelist
        fix_dna=0.0_R8
        fix_hci=0.0_R8
        fix_hce=0.0_R8
        if (switch%b2tqna_transpbgr_namelist.ge.1) then
          call read_b2mod_transpbgr_namelist
          call write_b2mod_transpbgr_namelist
        endif
        call alloc_b2mod_neoclassical(mpg,ns,mmx)
        call set_neo_species(ns)
        call set_neo_geometry(mpg,geo)
      endif

*   ..range of flux tubes to which the coefficients are added
      nt=neo_ntubes
      jstart=max(0,switch%neoclassical_iystart+1)
      jend=nt
      if (switch%neoclassical_iyend.ge.-1)
     & jend=min(nt,switch%neoclassical_iyend+1)

*   ..calculate the neoclassical transport
      if (newneo) then
        dd=0.0_R8
        vvn=0.0_R8
        chi=0.0_R8
        vwt=0.0_R8
        allocate(t(0:ns))
        allocate(den(0:ns,0:nzdecl-1))
        allocate(ds(0:ns,0:nzdecl-1,2))
        allocate(vtn(0:ns,0:nzdecl-1))
        allocate(kappa(0:ns,0:nzdecl-1))
        allocate(vw(0:ns,0:nzdecl-1))
        allocate(ta(0:ns,0:nt+1))
        allocate(dena(0:ns,0:nzdecl-1,0:nt+1))
        allocate(face(0:ns,0:nzdecl-1,4,0:nt))
        allocate(cell(0:ns,0:nzdecl-1,4,0:nt))
        ta=0.0_R8
        dena=0.0_R8
        face=0.0_R8
        cell=0.0_R8

*     ..flux surfaces needed for these flux tubes
        jfirst=max(1,min(jstart,nt-1))
        jlast=min(nt,jend+1)
        if (jstart.eq.0) jlast=min(nt,max(jlast,3))
        if (jstart.gt.jend) jlast=jfirst-1
        kfirst=jfirst-1
        klast=jlast+1

*     ..flux surface averages
*       temperatures in keV, densities in 10^19 m^-3
        do k=kfirst,klast
          ta(0:nsl-2,k)=surface_average(k,pl%ti)/(1.0e3_R8*ev)
          ta(nsl-1,k)=surface_average(k,pl%te)/(1.0e3_R8*ev)
          do ispecies=0,nsl-2
            do istate=0,ncl(ispecies)-1
              is=isort(ispecies,istate)
              dena(ispecies,istate,k)=
     &         surface_average(k,pl%na(:,is))/1.0e19_R8
            enddo
          enddo
          dena(nsl-1,0,k)=surface_average(k,dv%ne)/1.0e19_R8
        enddo

*     ..loop over flux surfaces
        do j=jfirst,jlast
          iFt=neo_tube(j)
          t=ta(:,j)
          den=dena(:,:,j)
          ds=0.0_R8

*       ..thermodynamic forces
          dist=neo_width(j-1)+neo_width(j)
          do ispecies=0,nsl-1
            do istate=0,ncl(ispecies)-1
              ds(ispecies,istate,1)=
     &         (log(dena(ispecies,istate,j+1)*ta(ispecies,j+1))-
     &          log(dena(ispecies,istate,j-1)*ta(ispecies,j-1)))/dist
              ds(ispecies,istate,2)=
     &         (log(ta(ispecies,j+1))-log(ta(ispecies,j-1)))/dist
              if (ispecies.lt.nsl-1) zsp(ispecies,istate)=
     &         surface_average(j,rt%rza(:,isort(ispecies,istate)))
            enddo
          enddo

*       ..recover geometric parameters for the flux surface
          bav=bav_(iFt)
          b2av=b2av_(iFt)
          bi2a=bi2a_(iFt)
          rbt=rbt_(iFt)
          bgradp=bgradp_(iFt)
          dpsidr=dpsidr_(iFt)
          rnq=rnq_(iFt)
          fc=fc_(iFt)
          gclass=gclass_(iFt)
          fm(1:mmx)=fm_(1:mmx,iFt)
          r2i=r2i_(iFt)
          rho=rho_(iFt)

*       ..calculate the diffusion coefficients
          if (switch%neoclassical_dna.eq.1 .or.
     &        switch%neoclassical_vla.eq.1 .or.
     &        switch%neoclassical_output.eq.1) then
            call neodv(ns,nzdecl,nsl,ncl,zsp,switch%neoclassical_ic,m,
     &       t,den,ds,rho,switch%b2tqna_eparr,epsn,
     &       face(:,:,1,j),face(:,:,2,j),vtn)
          endif

*       ..calculate the heat conduction coefficients
          if (switch%neoclassical_hci.eq.1 .or.
     &        switch%neoclassical_hvi.eq.1 .or.
     &        switch%neoclassical_hce.eq.1 .or.
     &        switch%neoclassical_hve.eq.1 .or.
     &        switch%neoclassical_output.eq.1) then
            call neochi(ns,nzdecl,nsl,ncl,zsp,switch%neoclassical_ic,m,
     &       t,den,ds,rho,switch%b2tqna_eparr,epsn,
     &       kappa,face(:,:,3,j),vw)
            do ispecies=0,nsl-1
              do istate=0,ncl(ispecies)-1
                face(ispecies,istate,4,j)=vw(ispecies,istate)/
     &           (den(ispecies,istate)*1.0e19_R8)
              enddo
            enddo
          endif
        enddo

*     ..transport coefficients on cell centers
        do j=max(1,jstart),jend
          if (j.lt.nt) then
            cell(:,:,:,j)=0.5_R8*face(:,:,:,j)+0.5_R8*face(:,:,:,j+1)
          else
            c1=neo_width(nt)/(2.0_R8*neo_width(nt-1))
            cell(:,:,:,nt)=(1.0_R8+c1)*face(:,:,:,nt)-
     &       c1*face(:,:,:,nt-1)
          endif
        enddo

*     ..calculate transport coefficients at inner boundary by
*       a mixture of extrapolation and symmetry
        if (jstart.eq.0 .and. jend.ge.0) then
          if (nt.gt.2) then
            cell(:,:,:,1)=0.5_R8*face(:,:,:,1)+0.5_R8*face(:,:,:,2)
            cell(:,:,:,2)=0.5_R8*face(:,:,:,2)+0.5_R8*face(:,:,:,3)
          endif
          c2=0.5_R8*(neo_width(0)+neo_width(1))/
     &     (neo_width(1)+neo_width(2))
          cell(:,:,:,0)=cell(:,:,:,1)+c2*(cell(:,:,:,1)-cell(:,:,:,2))
          if (jend.lt.1) cell(:,:,:,1)=0.0_R8
          if (jend.lt.2) cell(:,:,:,2)=0.0_R8
        endif

        do j=max(0,jstart),jend
          dd(:,:,neo_tube(j))=cell(:,:,1,j)
          vvn(:,:,neo_tube(j))=cell(:,:,2,j)
          chi(:,:,neo_tube(j))=cell(:,:,3,j)
          vwt(:,:,neo_tube(j))=cell(:,:,4,j)
        enddo
        deallocate(t,den,ds,vtn,kappa,vw,ta,dena,face,cell)
        newneo=.false.
        write(*,*) 'recalculated neoclassical transport coefficients'
#ifndef NO_CDF
        if (switch%neoclassical_output.eq.1) call b2neooutput(ns)
#endif
      endif

*   ..add the neoclassical contribution to the transport coefficients
      do iCv=1,nCv
        j=neo_ring(iCv)
        if (j.ge.jstart .and. j.le.jend) then
          iFt=neo_tube(j)
          vfac=neo_expansion(iCv)
          do ispecies=0,nsl-2
            do istate=0,ncl(ispecies)-1
              is=isort(ispecies,istate)
              if (neo_ns_set(is)) then
                if (switch%neoclassical_dna.eq.1) dna0(iCv,is)=
     &           dna0(iCv,is)+dd(ispecies,istate,iFt)*vfac**2
                if (switch%neoclassical_vla.eq.1) vla0(iCv,1,is)=
     &           vla0(iCv,1,is)+vvn(ispecies,istate,iFt)*vfac
              endif
              if (switch%neoclassical_hci.eq.1) then
                c1=chi(ispecies,istate,iFt)*vfac**2*pl%na(iCv,is)
                hci0(iCv)=hci0(iCv)+c1
                hcib(iCv,is)=hcib(iCv,is)+c1
              endif
*           ..hvi0 is multiplied by this density in b2tfhi
              if (switch%neoclassical_hvi.eq.1) then
                c2=dv%ni(iCv,0)
                if (switch%tn_style.eq.1) c2=dv%ni(iCv,1)
                if (switch%tn_style.eq.2) c2=c2-dv%nn(iCv)
                hvi0(iCv,1)=hvi0(iCv,1)+
     &           vwt(ispecies,istate,iFt)*vfac*pl%na(iCv,is)/c2
              endif
            enddo
          enddo
          if (switch%neoclassical_hce.eq.1) hce0(iCv)=hce0(iCv)+
     &     chi(nsl-1,0,iFt)*vfac**2*dv%ne(iCv)
          if (switch%neoclassical_hve.eq.1) hve0(iCv,1)=
     &     hve0(iCv,1)+vwt(nsl-1,0,iFt)*vfac

*     ..set constant anomalous transport in the SOL and divertor regions
        elseif (j.lt.0) then
          do ispecies=0,nsl-2
            do istate=0,ncl(ispecies)-1
              is=isort(ispecies,istate)
              dna0(iCv,is)=dna0(iCv,is)+fix_dna
              hci0(iCv)=hci0(iCv)+fix_hci*pl%na(iCv,is)
              hcib(iCv,is)=hcib(iCv,is)+fix_hci*pl%na(iCv,is)
            enddo
          enddo
          hce0(iCv)=hce0(iCv)+fix_hce*dv%ne(iCv)
        endif
      enddo

*   ..return
      call subend ()
      return
      end subroutine set_transport_neo

#ifndef NO_CDF
      subroutine b2neooutput(ns)
      use b2mod_types
      use b2mod_cdf
      use b2mod_neoclassical
      use b2mod_time
      use b2mod_user_namelist
     & , only : omp, nomp
      use b2mod_subsys
      implicit none
#     include <netcdf.inc>
      integer, intent(in) :: ns
*-----------------------------------------------------------------------
*.documentation
*
*     B2NEOOUTPUT writes the neoclassical transport coefficients
*     calculated by NEOART, along the outer midplane, to b2neo.nc.
*
*-----------------------------------------------------------------------
      integer, save :: ntstep = 0
      real (kind=R8), save :: tim_last
      character*256, save :: filename = 'b2neo.nc'
      integer :: ncid, iret, i, iFt, is, ispecies, istate
      real (kind=R8) :: tstepn(1), timesa(1)
      real (kind=R8) :: ion(nomp,ns,4), electron(nomp,2)
      character*5 :: rw
      external check_cdf_status

      call subini ('b2neooutput')
      if (nomp.gt.0) then
        if (ntstep.eq.0) then
          call b2crneocdf(filename,nomp,ns)
          ntstep=1
        elseif (tim.ne.tim_last) then
          ntstep=ntstep+1
        endif
        tim_last=tim
        ion=0.0_R8
        electron=0.0_R8
        do i=1,nomp
          if (neo_ring(omp(i)).lt.0) cycle
          iFt=neo_tube(neo_ring(omp(i)))
          do ispecies=0,nsl-2
            do istate=0,ncl(ispecies)-1
              is=isort(ispecies,istate)+1
              ion(i,is,1)=dd(ispecies,istate,iFt)
              ion(i,is,2)=vvn(ispecies,istate,iFt)
              ion(i,is,3)=chi(ispecies,istate,iFt)
              ion(i,is,4)=vwt(ispecies,istate,iFt)
            enddo
          enddo
          electron(i,1)=chi(nsl-1,0,iFt)
          electron(i,2)=vwt(nsl-1,0,iFt)
        enddo

        call rwcdf_settime ('time', ntstep)
        rw='write'
        tstepn(1)=ntstep
        timesa(1)=tim
        iret=nf_open(trim(filename),or(NF_WRITE,NF_SHARE),ncid)
        call check_cdf_status(iret)
        call rwcdf(rw,ncid,'ntstep',(/1/),tstepn,iret)
        call rwcdf(rw,ncid,'timesa',(/1/),timesa,iret)
        call rwcdf(rw,ncid,'dd',(/1,1,1/),ion(:,:,1),iret)
        call rwcdf(rw,ncid,'vvn',(/1,1,1/),ion(:,:,2),iret)
        call rwcdf(rw,ncid,'chi_i',(/1,1,1/),ion(:,:,3),iret)
        call rwcdf(rw,ncid,'vwt_i',(/1,1,1/),ion(:,:,4),iret)
        call rwcdf(rw,ncid,'chi_e',(/1,1/),electron(:,1),iret)
        call rwcdf(rw,ncid,'vwt_e',(/1,1/),electron(:,2),iret)
        iret=nf_close(ncid)
        call check_cdf_status(iret)
      endif
      call subend ()
      return
      end subroutine b2neooutput

      subroutine b2crneocdf(filename,ny,ns)
      implicit none
#     include <netcdf.inc>
      character*(*), intent(in) :: filename
      integer, intent(in) :: ny, ns
*-----------------------------------------------------------------------
*.documentation
*
*     B2CRNEOCDF creates the file b2neo.nc.
*
*-----------------------------------------------------------------------
      integer :: ncid, iret, varid, nydim, nsdim, timedim, dims(1)
      external check_cdf_status

      iret=nf_create(trim(filename),NF_CLOBBER,ncid)
      call check_cdf_status(iret)
      iret=nf_def_dim(ncid,'ny',ny,nydim)
      call check_cdf_status(iret)
      iret=nf_def_dim(ncid,'ns',ns,nsdim)
      call check_cdf_status(iret)
      iret=nf_def_dim(ncid,'time',NF_UNLIMITED,timedim)
      call check_cdf_status(iret)

      dims(1)=0
      iret=nf_def_var(ncid,'ntstep',NF_DOUBLE,0,dims,varid)
      call check_cdf_status(iret)
      call neo_variable('timesa',(/timedim/),'time','s ')
      call neo_variable('dd',(/nydim,nsdim,timedim/),
     & 'particle diffusivity','m^2.s^-1')
      call neo_variable('vvn',(/nydim,nsdim,timedim/),
     & 'radial convective velocity','m.s^-1')
      call neo_variable('chi_i',(/nydim,nsdim,timedim/),
     & 'ion thermal conductivity','m^2.s^-1')
      call neo_variable('vwt_i',(/nydim,nsdim,timedim/),
     & 'radial ion thermal strange velocity','m.s^-1')
      call neo_variable('chi_e',(/nydim,timedim/),
     & 'electron thermal conductivity','m^2.s^-1')
      call neo_variable('vwt_e',(/nydim,timedim/),
     & 'radial electron thermal strange velocity','m.s^-1')

      iret=nf_enddef(ncid)
      call check_cdf_status(iret)
      iret=nf_close(ncid)
      call check_cdf_status(iret)
      return

      contains

      subroutine neo_variable(name,shape,long_name,units)
      character*(*), intent(in) :: name, long_name, units
      integer, intent(in) :: shape(:)
      iret=nf_def_var(ncid,name,NF_DOUBLE,size(shape),shape,varid)
      call check_cdf_status(iret)
      iret=nf_put_att_text(ncid,varid,'long_name',len(long_name),
     & long_name)
      call check_cdf_status(iret)
      iret=nf_put_att_text(ncid,varid,'units',len(units),units)
      call check_cdf_status(iret)
      end subroutine neo_variable

      end subroutine b2crneocdf
#endif

c**************************************************************************************
c*****************     New KU Leuven transport model for neutrals *********************
c**************************************************************************************
      subroutine set_transport_afn(nCv,
     &   ns, nscx, iscx, switch,
     &   pl, dv, rt,
     &   dna0, dpa0, vla0, vma0, vsa0, hci0, hcn0, hcib)
      use b2mod_types
      use b2mod_math
      use b2mod_indirect
      use b2mod_constants
      use b2mod_b2cmpa
      use b2mod_b2cmpt
      use b2mod_rates
      use b2mod_transport_namelist
      use b2mod_switches
      use b2us_plasma
      use b2mod_subsys
      implicit none

*   ..input arguments (unchanged on exit)
      integer nCv, ns, nscx, iscx(0:nscxmax-1)
      type (switches), intent (in) :: switch
      type (B2Plasma), intent (in) :: pl
      type (B2Derivatives), intent (inout) :: dv
      type (B2Rates), intent (in) :: rt
      real (kind=R8) :: t_av, df0
*   ..input/output arguments
      real (kind=R8), intent(inout) ::
     &  hci0(nCv), hcn0(nCv), hcib(nCv,0:ns-1)
*   ..output arguments (unspecified on entry)
      real (kind=R8) ::
     *  dna0(nCv,0:ns-1), dpa0(nCv,0:ns-1),
     &  vla0(nCv,0:1,0:ns-1), vsa0(nCv,0:ns-1),
     &  vma0(nCv,0:1,0:ns-1)                              !srv 15.12.05
*   ..workspace arguments (unspecified on entry and on exit)
      real (kind=R8) ::
     *  wrk0(nCv), vcx, dion, vnn
      integer is, k, ic, iCv

*   ..subprogram start-up calls
      call subini ('set_transport_afn')
      do is = 0, ns-1
        if (is_neutral(is).and.nint(zn(is)).eq.1) then ! only for hydrogenic species

          k=0
          do while (iscx(k).ne.is .and. k.lt.nscx)
            k = k+1
          enddo
          call xertst (k.lt.nscx, 'CX species index not found!')

          wrk0 = sqrt(pl%tn/mp)
          do iCv = 1, nCv
            vcx = 0.0_R8
            do ic = 0, ns-1
              t_av = 0.5_R8*(pl%ti(iCv)+pl%tn(iCv))
              vcx = vcx + pl%na(iCv,ic) *
     &          expu(rt%rlcx(iCv,0,ic,k) +
     &          rt%rlcx(iCv,1,ic,k)*log(t_av/(am(is)*ev)))
            enddo
            dion=expu(
     2        rt%rlsa(iCv,0,is)+
     3        rt%rlsa(iCv,1,is)*log(pl%te(iCv)/ev))
            if (switch%afn_vnn.eq.1) then
*         ..Collision time for n-n collisions (D-D), based on Kotov 2007
              vnn = 1.0e-6_R8*5.2958e-11_R8*(pl%tn(iCv)/KBolt)**0.25_R8*
     &          pl%na(iCv,is)
            else
              vnn = 0.0_R8
            endif
*         ..Total coefficients
            df0=(wrk0(iCv)/sqrt(am(is)))**2/
     1          (vcx+dion*dv%ne(iCv)+vnn)
            ! limit df0
            df0=max(switch%b2tqna_min_df0,
     &          min(switch%b2tqna_max_df0,df0))
            if (switch%afn_vnn_ndiff.eq.1) then
              ! assign fraction to density diffusion (nn-collisions)
              ! based on ratio of ion/neutral collision frequency
              dna0(iCv,is) = df0*
!     &          pl%na(iCv,is)/(pl%na(iCv,is)+dv%ne(iCv))
     &          vnn/(vcx+dion*dv%ne(iCv)+vnn)
              dpa0(iCv,is) = (1.0_R8/pl%tn(iCv))*df0*
!     &          pl%ne(iCv)/(pl%na(iCv,is)+dv%ne(iCv))
     &          (vcx+dion*dv%ne(iCv))/(vcx+dion*dv%ne(iCv)+vnn)
            else
              dpa0(iCv,is) = (1.0_R8/pl%tn(iCv))*df0
            endif
            vsa0(iCv,is) = mp*am(is)*pl%na(iCv,is)*df0
            hcib(iCv,is) = 2.5_R8*pl%na(iCv,is)*df0

          enddo !! end loop over cells

*   ..Check whether dna0, vla0 and vma0 are zero for neutrals or print warning
          if (ANY( dna0(:,is) /= 0.0_R8 ).and.switch%afn_vnn_ndiff.ne.1)
     >     then
            write(*,*) 'Warning: '//
     .       'dna0 is not zero for neutrals'//
     .       'Recommended choice is zero!'
          endif
          if (ANY( vla0(:,:,is) /= 0.0_R8 )) then
            write(*,*) 'Warning: '//
     .       'vla0 is not zero for neutrals'//
     .       'Recommended choice is zero!'
          endif
          if (ANY( vma0(:,:,is) /= 0.0_R8 )) then
            write(*,*) 'Warning: '//
     .       'vma0 is not zero for neutrals'//
     .       'Recommended choice is zero!'
          endif
        endif
      enddo !! end loop over species

*   ..recompute hci0, hcn0
      hci0 = 0.0_R8
      hcn0 = 0.0_R8
      do is = 0, ns-1
*     ..compute hci0
        if (switch%tn_style.eq.0) then
          hci0 = hci0 + hcib(:,is)
        elseif (switch%tn_style.eq.1) then
         if (.not.is_neutral(is))then
          hci0 = hci0 + hcib(:,is)
         endif
        else
         if (.not.is_neutral(is).or.nint(zn(is)).ne.1)then
          hci0 = hci0 + hcib(:,is)
         endif
        endif
*     ..compute hcn0
        if (is_neutral(is).and.nint(zn(is)).eq.1) then
          hcn0 = hcn0 + hcib(:,is)
        endif
      enddo

*   ..return
      call subend ()
      return
      end subroutine set_transport_afn

      subroutine set_transport_keps(
     &     nCv, nFc, nVx, ns, ismain, switch, geo, mpg,
     &     pl, dv, rt, dna0, vsa0, hce0, hci0, hcib, sig0, alf0,
     &     dkt0, dzt0, dna_ExB, hce_ExB, hci_ExB)
      use b2mod_types
      use b2mod_constants
      use b2mod_b2cmpa
      use b2us_geo
      use b2us_map
      use b2us_plasma
      use b2mod_switches
      use b2mod_user_namelist
     , , only : nomp, omp, icsepomp
! csc The following are not necessary for computation but are needed
!     for adjoint AD to avoid side-effect variables
      use b2mod_ad
     & , only : b2tqna_keps_eps, ncall_transp_keps
#ifndef NAGFOR
      use b2mod_ad
     & , only : my_out_folder
#endif
      use b2mod_subsys
      implicit none
*   ..input arguments (unchanged on exit)
      integer, intent (in) :: nCv, nFc, nVx, ns, ismain
      type (switches), intent (inout) :: switch
      type (geometry), intent (in) :: geo
      type (mapping), intent (in) :: mpg
      type (B2Plasma), intent (in) :: pl
      type (B2Derivatives), intent (in) :: dv
      type (B2Rates), intent (in) :: rt
*   ..input/output arguments
      real (kind=R8) :: dna0(nCv,0:ns-1),
     &   vsa0(nCv,0:ns-1),
     &   hci0(nCv), hcib(nCv,0:ns-1),
     &   sig0(nCv), alf0(nCv),
     &   hce0(nCv), dkt0(nCv), dzt0(nCv),
     &   dna_ExB(nCv), hce_ExB(nCv),
     &   hci_ExB(nCv), rhol(nCv)
*   ..local variables
      integer :: is
      real(kind=R8) ::
     1   wrkf(nFc), wrkc(nCv), shear(nCv)

*   ..subprogram start-up calls
      call subini ('set_transport_keps')
      if(ncall_transp_keps.eq.0) then
        if (switch%keps_local.ne.1) then
         call xertst(nomp.gt.0,
     &    'No CVs in omp list, check rzomp in b2.user.parameters')
         call xertst(icsepomp.gt.0,
     &    'Invalid icsepomp value, check rzomp in b2.user.parameters')
        endif
      endif
      hci_ExB = 0.0_R8
      do is = 0, ns-1
        if(.not.is_neutral(is)) then
          if(switch%keps_local.eq.1) then
*   ..compute local Larmor radius
            rhol = am(ismain)*mp*sqrt(2.0_R8*pl%ti/(am(ismain)*mp))/
     &       dabs(rt%rza(:,ismain)*qe*geo%cvBb(:,3))
          else
            rhol = am(ismain)*mp*sqrt(2.0_R8*pl%ti(omp(icsepomp))/
     &            (am(ismain)*mp))/dabs(rt%rza(omp(icsepomp),ismain)*qe*
     &             geo%cvBb(omp(icsepomp),3))
          endif
*       ..compute radial shear of diamagnetic ExB velocity
          wrkf = dv%vaecrb(:,0,ismain)*geo%fcBb(:,3)/geo%fcBb(:,2)
          call intcell(nFc,nCv,mpg,mpg%intcellR,wrkf,wrkc)
          call gradc_div_r(nCv, nFc, nVx, 1, geo, mpg, wrkc, wrkf,
     &      shear)
          if(switch%transport_keps.eq.1) then
*   ..compute D according to KUL, using kt only
cwdk at the moment: assumption that kt is related to main ion species;
cwdk same dna_ExB for all ion species
            dna_ExB = switch%keps_cd*(pl%kt/(am(ismain)*mp))/
     &      (sqrt(pl%kt/(am(ismain)*mp))/rhol + switch%keps_shear*
     &       dabs(shear) + b2tqna_keps_eps)
            dna0(:,is) = (dna_ExB + switch%dna_min)*switch%keps_fac
     &        +(1.0_R8-switch%keps_fac)*dna0(:,is)
          elseif(switch%transport_keps.eq.2) then
*   ..compute D according to KUL, using kt and zt
            dna_ExB = switch%keps_cd*(pl%kt/(am(ismain)*mp))/
     &      (sqrt(pl%zt/(am(ismain)*mp)) + switch%keps_shear*
     &       dabs(shear) + b2tqna_keps_eps)
            dna0(:,is) = (dna_ExB + switch%dna_min)*switch%keps_fac
     &        +(1.0_R8-switch%keps_fac)*dna0(:,is)
          else
            call xerrab ('wrong value transport_keps')
          endif
          if (switch%keps_visc.gt.0.0_R8) then
            vsa0(:,is) = switch%keps_fac*am(is)*mp*pl%na(:,is)*
     &        (switch%keps_visc*dna_ExB + switch%vsa_min) +
     &        (1.0_R8-switch%keps_fac)*vsa0(:,is)
          endif
          if (switch%keps_heat.gt.0.0_R8) then
            hce_ExB = switch%keps_heat*dna_ExB*dv%ne
            hce0 = (switch%keps_heat*dna_ExB + switch%hce_min)*dv%ne*
     &         switch%keps_fac + (1.0_R8-switch%keps_fac)*hce0
          endif
          if (switch%keps_heat_i.gt.0.0_R8) then
            hci_ExB = hci_ExB + switch%keps_heat_i*dna_ExB*pl%na(:,is)
            hcib(:,is) = switch%keps_fac*
     &        (switch%keps_heat_i*dna_ExB + switch%hci_min)*
     &        pl%na(:,is) + (1.0_R8-switch%keps_fac)*hcib(:,is)
          endif
          if (switch%keps_sig.gt.0.0_R8) then
            sig0 = switch%keps_sig*(dna_ExB + switch%dna_min)*qe*
     &         dv%ne(omp(icsepomp))*
     &         switch%keps_fac + (1.0_R8-switch%keps_fac)*sig0
          endif
          if (switch%keps_alf.gt.0.0_R8) then
            alf0 = switch%keps_alf*(dna_ExB + switch%dna_min)*
     &         dv%ne(omp(icsepomp))*sqrt(qe/pl%te)*
     &         switch%keps_fac + (1.0_R8-switch%keps_fac)*alf0
          endif
          dkt0 = switch%keps_dkt*dna0(:,ismain)*pl%na(:,ismain)
          dzt0 = switch%keps_dzt*dna0(:,ismain)*pl%na(:,ismain)
        endif
      enddo
*   ..recompute hci0
      hci0 = 0.0_R8
      do is = 0, ns-1
        if (switch%tn_style.eq.0) then
          hci0 = hci0 + hcib(:,is)
        elseif (switch%tn_style.eq.1) then
         if (.not.is_neutral(is)) then
          hci0 = hci0 + hcib(:,is)
         endif
        else
         if (.not.is_neutral(is).or.nint(zn(is)).ne.1) then
          hci0 = hci0 + hcib(:,is)
         endif
        endif
      enddo

*   ..increase percentage of coefficients from k-eps
      switch%keps_fac = min(switch%keps_fac*switch%keps_inc,1.0_R8)
      if (switch%keps_inc.gt.1.0_R8)
     > write(*,*) 'b2tqna_keps_fac = ',switch%keps_fac

      if (switch%keps_iout.eq.1) then
        call my_out_us(70,nCv,0,rhol,'b2tqna_keps_rhol')
        call my_out_us(70,nCv,0,shear,'b2tqna_keps_shear')
      endif

*   ..return
      ncall_transp_keps = ncall_transp_keps +1
      call subend ()
      return

      end subroutine set_transport_keps
