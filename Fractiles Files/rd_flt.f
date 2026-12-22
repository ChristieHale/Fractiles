
      subroutine Rd_Fault_Data (version, nFltTotal,nFlt0, cumWt_segModel, cumWt_param,
     1           cumWt_width, probAct, nParamVar, AttenType, cumwt_Ftype,
     2           nFtype, nWidth, nSegModel, f_start, f_num, faultFlag, al_Segwt,
     3           clusterSeg )

c     clusterSeg(iFlt) is 1 for a member of a clustered sequence (source
c     type 8, read as type 1) and 0 otherwise.

      implicit none
      include 'fract.h'

      integer nWidth(MAX_FLT), nParamVar(MAX_FLT,MAX_WIDTH), Attentype(MAX_FLT),
     1        nFlt0, nFtype(MAX_FLT), faultflag(MAX_FLT,MAX_SEGMOD,MAX_SEG),
     2        f_start(MAX_FLT), f_num(MAX_FLT), nSegModel(MAX_FLT), nFltTotal,
     3        clusterSeg(MAX_FLT)
      real al_segWt(MAX_FLT), cumWt_segModel(MAX_FLT,MAX_SEGMOD), version,
     1     cumWt_param(MAX_FLT,MAX_WIDTH,MAXPARAM), ProbAct(MAX_FLT),
     2     cumWt_width(MAX_FLT,MAX_WIDTH), cumwt_Ftype(MAX_FLT,MAXPARAM)

        if (version .eq. 45.1) then
          call Rd_Fault_Data_45_1 (nFltTotal,nFlt0, cumWt_segModel, cumWt_param,
     1           cumWt_width, probAct, nParamVar, AttenType, cumwt_Ftype,
     2           nFtype, nWidth, nSegModel, f_start, f_num, faultFlag, al_Segwt,
     3           clusterSeg )
        elseif (version .eq. 45.2 .or. version .eq. 45.3
     1          .or. version .eq. 45.4) then
          call Rd_Fault_Data_45_2 (nFltTotal,nFlt0, cumWt_segModel, cumWt_param,
     1           cumWt_width, probAct, nParamVar, AttenType, cumwt_Ftype,
     2           nFtype, nWidth, nSegModel, f_start, f_num, faultFlag, al_Segwt,
     3           version, clusterSeg )
        else
          write (*,*) 'Incompatible fault file, use Haz45.4, Haz45.3, Haz45.2, or Haz45.1'
          stop 99
        endif

      return
      end

c ----------------------------------------------------------------------

      subroutine Rd_Fault_Data_45_1 (nFltTotal,nFlt0, cumWt_segModel, cumWt_param,
     1           cumWt_width, probAct, nParamVar, AttenType, cumwt_Ftype,
     2           nFtype, nWidth, nSegModel, f_start, f_num, faultFlag, al_Segwt,
     3           clusterSeg )

      implicit none
      include 'fract.h'

      integer nWidth(MAX_FLT), nParamVar(MAX_FLT,MAX_WIDTH), Attentype(MAX_FLT),
     1        nFlt0, nFlt2, nFm, nFtypeModels(MAX_FLT), nFtype1(MAXPARAM),
     2        nThick1(MAX_FLT), iOverRideMag, directflag, synflag,
     3        nSR, nActRAte, nRecInt, n_Dip(MAX_FLT), nRefMag(MAX_WIDTH),
     4        nFtype(MAX_FLT), faultflag(MAX_FLT,MAX_SEGMOD,MAX_SEG)
      integer clusterSeg(MAX_FLT)
      integer f_start(MAX_FLT), f_num(MAX_FLT), nSegModel(MAX_FLT), iWidth, iDip,
     1        iflt, iflt0, iflt2, k, i, iCoor, isourceType, i_bValue, nb1,
     2        iRate, i1, iFM, nRupArea, nRupWidth, iThick, iThick1, nMoRate,
     3        nRate, nMagRecur, n_bValue, ii, ipt, nDownDip, insyn, iRecur,
     4        iDepthModel, nfp, nsyn, nFltTotal, iRefMag
      real segwt(MAX_FLT,MAX_FLT), wt, al_segWt(MAX_FLT), minmag, magstep,
     1     magRecurWt(MAXPARAM), dipWt(MAX_WIDTH), bValueWt(MAXPARAM), minDepth,
     2     cumWt_segModel(MAX_FLT,MAX_SEGMOD), cumWt_param(MAX_FLT,MAX_WIDTH,MAXPARAM),
     3     cumWt_width(MAX_FLT,MAX_WIDTH), cumwt_Ftype(MAX_FLT,MAXPARAM),
     4     x(MAXPARAM), ProbAct(MAX_FLT)
      real ftmodelwt(MAXPARAM), ftype1(MAXPARAM,MAXPARAM), Ftype_wt1(MAXPARAM,MAXPARAM),
     1     rateType1(MAXPARAM), width_wt(MAX_WIDTH), magsyn, rupsyn, jbsyn,
     2     seismosyn, hyposyn, wtsyn, wt_srBranch, wt_recIntBranch, wt_SR(MAXPARAM),
     3     wt_RecInt(MAXPARAM), bValue2(MAXPARAM), actRate(MAXPARAM),
     4     actRateWt(MAXPARAM), wt_MoRate(MAXPARAM), RateWt1(MAXPARAM)
      real faultThickWt(MAX_WIDTH), refMagWt(MAX_WIDTH,MAXPARAM), fZ,
     1     ftype(MAX_FLT,MAXPARAM), ftype_wt(MAX_FLT,MAX_FLT), hxStep, hyStep,
     2     probAct0, sampleStep, dip1, top, fLong, fLat, wt_ActRateBranch,
     3     wt_MoRateBranch, sigArea, sigWidth, sum, attensyn, hwsyn, ftypesyn
      character*80 fName1, fName

C     Input Fault Parameters
      read (10,*) iCoor
      read (10,*) NFLT0

      call CheckDim ( NFLT0, MAX_FLT, 'MAX_FLT' )

      iflt = 0

C.....Loop over each fault in the source file....
      DO iFlt0=1,NFLT0
        read (10,'( a80)') fName1
        read (10,*) probAct0

c       Read number of segmentation models for this fault system
        read (10,*) nSegModel(iFlt0)
        call CheckDim ( nSegModel(iFlt0), MAX_SEGMOD, 'MAX_SEGMOD   ' )
        read (10,*) (segWt(iFlt0,k),k=1,nSegModel(iFlt0))

C       Set up cum wt for segment models for this fault system
        do k=1,nSegModel(iFlt0)
          if ( k .eq. 1) then
            cumWt_segModel(iFlt0,1) = segWt(iFlt0,1)
          else
            cumWt_segModel(iFlt0,k) = segWt(iFlt0,k) + cumWt_segModel(iFlt0,k-1)
          endif
        enddo

c       Read total number of fault segments for this fault system
        read (10,*) nFlt2
        call CheckDim ( nFlt2, MAX_SEG, 'MAX_SEG   ' )
        do i=1, nSegModel(iFlt0)
         read (10,*) (faultFlag(iFlt0,i,k),k=1,nFlt2)
        enddo

c       Set the index for the first fault in this fault system and the number
c       This allows us to find the right fault from the large list
        f_start(iFlt0) = iFlt + 1
        f_num(iFlt0) = nFlt2

C.......Loop over number of individual fault segments....
        do iflt2=1,nflt2

          iFlt = iFlt + 1
          call CheckDim ( iflt, MAX_FLT, 'MAX_FLT   ' )

c         Read past name of this segment
          read(10,'( a80)') fname
          read (10,*) isourceType, attenType(iFlt), sampleStep, directflag, synflag
          clusterSeg(iFlt) = 0
          if ( isourceType .eq. 8 ) then
            write (*,'( 2x,''Flt file error: source type 8 (clustered sequence) needs the 45.4 fault file format'')')
            write (*,'( 2x,''From fault segment: '',a80)') fname
            stop 99
          endif

          write (*,'( 2x,''iFlt'',i5, 2x,a80)') iFlt, fname

c         Read past the synchronous Rupture parameters
          if (synflag .gt. 0) then
            read (10,*) nsyn, attensyn
            do insyn=1,nsyn
              read (10,*) magsyn, rupsyn, jbsyn, seismosyn, hwsyn,ftypesyn, hyposyn, wtsyn
            enddo
          endif

c         Read aleatory segmentation wts
          read (10,*) al_segWt(iFlt)

c         Check for standard fault source or areal source
          if ( isourceType .eq. 1 .or. isourceType .eq. 2) then
            read (10,*) dip1, top
            read(10,*) nfp
            do ipt=1,nfp
              read (10,*) fLong, fLat
            enddo
          endif

c         Check for grid source (w/o depth)
          if ( isourceType .eq. 3 .or. isourceType .eq. 7 ) then
            read (10,*)  dip1, top
c           Read past grid filename...
            read (10,*)
          endif

c         Check for grid source (w/ depth)
          if ( isourceType .eq. 4 ) then
            read (10,*)  dip1
c           Read over grid filename...
            read (10,*)
          endif

c         Check for custom fault source (source types 5 and 6)
          if ( isourceType .eq. 5 .or. isourceType .eq. 6 ) then
            read(10,*) nDownDip, nfp
c........   Only read in the first downdip case - rest is not needed...
            do ipt=1,nfp
              read (10,*) fLong, fLat, fZ
            enddo
          endif

c         Read dip Variation (source types 1 to 4 only, as in HAZ)
          if ( isourceType .lt. 5 ) then
            read (10,*) n_Dip(iflt)
            call CheckDim ( n_Dip(iflt), MAX_WIDTH, 'MAX_WIDTH ' )
            read (10,*) (x(i),i=1,n_Dip(iflt))
            read (10,*) (dipWt(i),i=1,n_Dip(iflt))
          else
            n_Dip(iflt) = 1
            x(1) = 0.
            dipWt(1) = 1.
          endif

c         Read b-values (not for activity rate cases)
          read (10,*) n_bValue
          call CheckDim ( n_bValue, MAXPARAM, 'MAXPARAM    ' )
          if ( n_bValue .gt. 0 ) then
            read (10,*) (x(i),i=1,n_bValue)
            read (10,*) (bValueWt(i),i=1,n_bValue)
          endif

c         Read activity rate - b-value pairs
          read (10,*) nActRate
          call CheckDim ( nActRate, MAXPARAM, 'MAXPARAM    ' )
          if ( nActRate .ne. 0 ) then
            do ii=1,nActRate
              read (10,*) bValue2(ii), actRate(ii), actRateWt(ii)
            enddo
          endif

c         Read weights for rate methods
          read (10,*) wt_srBranch, wt_ActRateBranch, wt_recIntBranch, wt_MoRateBranch
          sum = wt_srBranch + wt_ActRateBranch + wt_recIntBranch + wt_MoRateBranch
          if ( sum .lt. 0.999 .or. sum .gt. 1.001 ) then
              write (*,'( 2x,''rate method weights do not sum to unity for fault, '',a30)') fName
              stop 99
          endif

c         Read slip-rates
          read (10,*) nSR
          call CheckDim ( nSR, MAXPARAM, 'MAXPARAM    ' )
          if ( nSR .gt. 0 ) then
            read (10,*) (x(k),k=1,nSR)
            read (10,*) (wt_sr(k),k=1,nSR)
          endif

c         Read recurrence intervals
          read (10,*) nRecInt
          call CheckDim ( nRecInt, MAXPARAM, 'MAXPARAM    ' )
          if ( nRecInt .gt. 0 ) then
            read (10,*) (x(k),k=1,nRecInt)
            read (10,*) (wt_recInt(k),k=1,nRecInt)
          endif

c         Read moment-rates
          read (10,*) nMoRate
          call CheckDim ( nMoRate, MAXPARAM, 'MAXPARAM    ' )
          if ( nMoRate .gt. 0 ) then
            read (10,*) (x(k),k=1,nMoRate)
            read (10,*) (x(k),k=1,nMoRate)
            read (10,*) (wt_MoRate(k),k=1,nMoRate)
          endif

c         Load into single array called "rate_param"
          nRate = nSR + nActRate + nRecInt + nMoRate
          call CheckDim ( nRate, MAXPARAM, 'MAXPARAM    ' )
          do k=1,nSR
            rateWt1(k) = wt_sr(k)*wt_srbranch
            rateType1(k) = 1
          enddo
          do k=1,nActRate
            rateWt1(k+nSR) = actRateWt(k) * wt_actRateBranch
            rateType1(k+nSR) = 2
          enddo
          do k=1,nRecInt
            rateWt1(k+nSR+nActRate) = wt_recInt(k) *wt_recIntBranch
            rateType1(k+nSR+nActRate) = 3
          enddo
          do k=1,nMoRate
            rateWt1(k+nSR+nActRate+nRecInt) = wt_MoRate(k) *wt_MoRateBranch
            rateType1(k+nSR+nActRate+nRecInt) = 4
          enddo

c         Read Mag recurrence weights (char and exp)
          read (10,*) nMagRecur
          call CheckDim ( nMagRecur, MAXPARAM, 'MAXPARAM    ' )
          read (10,*) (x(i),i=1,nMagRecur)
          read (10,*) (magRecurWt(i),i=1,nMagRecur)

c         Read past corresponding magnitude parameters.
          do iRecur=1,nMagRecur
            read (10,*) x(iRecur), x(iRecur), x(iRecur)
          enddo

c         Read seismogenic thickness (source types 1 to 4 only, as in HAZ)
          if ( isourceType .lt. 5 ) then
            read (10,*) nThick1(iFlt)
            call CheckDim ( nThick1(iFlt), MAX_WIDTH, 'MAX_WIDTH ' )
            read (10,*) (x(i),i=1,nThick1(iFlt))
            read (10,*) (faultThickWt(i),i=1,nThick1(iFlt))
          else
            nThick1(iFlt) = 1
            faultThickWt(1) = 1.
          endif

c         Read depth pdf
          read (10,*) iDepthModel

c         Read Mag method (scaling relations or set values)
          read (10,*) iOverRideMag

c         Read reference mags for each fault thickness
          iThick = 1
          do iThick1=1,nThick1(iFlt)
            read (10,*) nRefMag(iThick)
            call CheckDim ( nRefMag(iThick), MAXPARAM, 'MAXPARAM    ' )
            read (10,*) (x(i),i=1,nRefMag(iThick))
            read (10,*) (refMagWt(iThick,i),i=1,nRefMag(iThick))
            if ( nRefMag(iThick) .ne. 0 ) then
            endif
            iThick = iThick + 1
          enddo

c         Read Past remaining input for this fault
          read (10,*) minMag, magStep, hxStep, hyStep, nRupArea, nRupWidth, minDepth
          read (10,*) (x(k),k=1,2), sigArea
          read (10,*) (x(k),k=1,2), sigWidth

c         Read ftype Models
          read (10,*) nFtypeModels(iFlt)
          call CheckDim ( nFtypeModels(iFlt), MAXPARAM, 'MAXPARAM    ' )
          do iFM=1,nFtypeModels(iFlt)
            read (10,*) ftmodelwt(iFM)
            read (10,*) nFtype1(iFM)
            call CheckDim ( nFtype1(iFM), MAXPARAM, 'MAXPARAM    ' )
            read (10,*) (ftype1(iFM,k),k=1,nFtype1(iFM))
            read (10,*) (ftype_wt1(iFM,k), k=1,nFtype1(iFM))
          enddo

c        Load up Ftype Models and weights.
         nFM = 1
         do iFM=1,nFtypeModels(iFlt)
            do k=1,nFtype1(iFM)
               ftype(iFlt,nFM) = ftype1(iFM,k)
               ftype_wt(iFlt,nFM) = ftype_wt1(iFM,k)*ftmodelwt(iFM)
               nFm = nFm + 1
            enddo
         enddo
         nFm = nFm - 1
         call CheckDim ( nFm, MAXPARAM, 'MAXPARAM    ' )
         nFtype(iFlt) = nFm

c  **** this is not correct, it treats all as epistemic - FIx later
C        Set up Cum Wts for Ftype
c         do iFM=1,nFtypeModels(iFlt)
         do iFM=1,nFm
           if (iFM .eq. 1) then
             cumWt_Ftype(iFlt,iFM) = Ftype_Wt(iFlt,iFM)
           else
             cumWt_Ftype(iFlt,iFM) = cumWt_Ftype(iFlt,iFM-1) + Ftype_Wt(iFlt,iFM)
           endif
         enddo
         write (*,'( i5,10f10.3)') iFlt, (cumWt_Ftype(iFlt,iFM),iFM=1,nFm)

c     Load up parameter variations into large single dimension arrays
         i1 = 0
         do iThick=1,nThick1(iFlt)
           do iDip=1,n_Dip(iFlt)
             i1 = i1 + 1
             call CheckDim ( i1, MAX_WIDTH, 'MAX_WIDTH' )
             width_wt(i1) = faultThickWt(iThick) * dipWt(iDip)

             i = 0

             do iRecur=1,nMagRecur
               do iRate=1,nRate
                 if ( rateType1(iRate) .eq. 2 ) then
                   nb1 = 1
                 else
                   nb1 = n_bvalue
                 endif
                 do i_bValue=1,nb1
                   do iRefMag=1,nRefMag(iThick)
                     i = i + 1
                     call CheckDim ( i, MAXPARAM, 'MAXPARAM' )

c                    Set the weight for this set of parameters
                     if ( rateType1(iRate) .eq. 2 ) then
                       wt = RateWt1(iRate) * magRecurWt(iRecur) * refMagWt(iThick,iRefMag)
                     else
                       wt = RateWt1(iRate) * bValueWt(i_bValue)* magRecurWt(iRecur) * refMagWt(iThick,iRefMag)
                     endif

c             Set cumulative weights for parameter variations
                     if ( i .eq. 1 ) then
                        cumWt_param(iFlt,i1,i) = wt
                     else
                        cumWt_param(iFlt,i1,i) = wt +  cumWt_param(iFlt,i1,i-1)
                     endif

c                   End of Loop over iRefMag
                  enddo
c                 End of Loop over ib_value
                enddo
c               End of Loop over iRate
	      enddo

c             End of Loop over iRecur
	    enddo

            nParamVar(iFlt,i1) = i
            if ( cumwt_param(iFlt,i1,nParamVar(iFlt,i1)) .gt. 0.999 ) then
	      cumwt_param(iFlt,i1,nParamVar(iFlt,i1)) = 1.0
            endif

c         End of Loop over iDip
          enddo

          probAct(iFlt) = probAct0

c         End of Loop over iThick1
         enddo
         nWidth(iflt) = i1

         do iWidth=1,nWidth(iFlt)
            if ( iWidth .eq. 1) then
              cumWt_Width(iFlt,iWidth) = width_wt(iWidth)
            else
              cumWt_Width(iFlt,iWidth) = cumWt_Width(iFlt,iWidth-1) + width_wt(iWidth)
            endif
          enddo

c       End of Loop over iFlt2 - number of segments
        enddo

c     End of Loop over iFlt
      enddo
      nFltTotal = iFlt

      return
      end

c ----------------------------------------------------------------------

      subroutine Rd_Fault_Data_45_2 (nFltTotal,nFlt0, cumWt_segModel, cumWt_param,
     1           cumWt_width, probAct, nParamVar, AttenType, cumwt_Ftype,
     2           nFtype, nWidth, nSegModel, f_start, f_num, faultFlag, al_Segwt,
     3           version, clusterSeg )

c     Reads the 45.2, 45.3, and 45.4 fault file formats. The 45.4 format adds
c     the max distance type (1 or 2) after the source type.

      implicit none
      include 'fract.h'

      integer MaxDistType
      real version

      integer nWidth(MAX_FLT), nParamVar(MAX_FLT,MAX_WIDTH), Attentype(MAX_FLT),
     1        nFlt0, nFlt2, nFm, nFtypeModels(MAX_FLT), nFtype1(MAXPARAM),
     2        nThick1(MAX_FLT), directflag, synflag, nFtype(MAX_FLT),
     3        nSR, nActRAte, nRecInt, n_Dip(MAX_FLT), nRefMag(MAX_WIDTH),
     4        faultflag(MAX_FLT,MAX_SEGMOD,MAX_SEG), nsyn, nFltTotal
      integer clusterSeg(MAX_FLT)
      integer f_start(MAX_FLT), f_num(MAX_FLT), nSegModel(MAX_FLT), iWidth, iDip,
     1        iRefMag, iDepthModel, nfp, ii, ipt, nDownDip, insyn, iRecur,
     2        iflt, iflt0, iflt2, k, i, iCoor, isourceType, i_bValue, nb1,
     3        iRate, i1, iFM, nRupArea, nRupWidth, iThick, iThick1, nMoRate,
     4        nRate, nMagRecur, n_bValue, ivirt, nStrike
      real segwt(MAX_FLT,MAX_FLT), wt, al_segWt(MAX_FLT), minmag, magstep,
     1     magRecurWt(MAXPARAM), dipWt(MAX_WIDTH), bValueWt(MAXPARAM), minDepth,
     2     cumWt_segModel(MAX_FLT,MAX_SEGMOD), cumWt_param(MAX_FLT,MAX_WIDTH,MAXPARAM),
     3     cumWt_width(MAX_FLT,MAX_WIDTH), cumwt_Ftype(MAX_FLT,MAXPARAM),
     4     x(MAXPARAM), ProbAct(MAX_FLT)
      real ftmodelwt(MAXPARAM), ftype1(MAXPARAM,MAXPARAM), Ftype_wt1(MAXPARAM,MAXPARAM),
     1     rateType1(MAXPARAM), width_wt(MAX_WIDTH), magsyn, rupsyn, jbsyn,
     2     seismosyn, hyposyn, wtsyn, wt_srBranch, wt_recIntBranch, wt_SR(MAXPARAM),
     3     wt_RecInt(MAXPARAM), bValue2(MAXPARAM), actRate(MAXPARAM),
     4     actRateWt(MAXPARAM), wt_MoRate(MAXPARAM), RateWt1(MAXPARAM)
      real faultThickWt(MAX_WIDTH), refMagWt(MAX_WIDTH,MAXPARAM), fZ,
     1     ftype(MAX_FLT,MAXPARAM), ftype_wt(MAX_FLT,MAX_FLT), hxStep, hyStep,
     2     probAct0, sampleStep, dip1, top, fLong, fLat, wt_ActRateBranch,
     3     wt_MoRateBranch, sigArea, sigWidth, sum, attensyn, hwsyn, ftypesyn
      character*80 fName1, fName

C     Input Fault Parameters
      read (10,*) iCoor
      read (10,*) NFLT0

      call CheckDim ( NFLT0, MAX_FLT, 'MAX_FLT' )

      iflt = 0

C.....Loop over each fault in the source file....
      DO iFlt0=1,NFLT0
        read (10,'( a80)') fName1
        read (10,*) probAct0

c       Read number of segmentation models for this fault system
        read (10,*) nSegModel(iFlt0)
        call CheckDim ( nSegModel(iFlt0), MAX_SEGMOD, 'MAX_SEGMOD   ' )
        read (10,*) (segWt(iFlt0,k),k=1,nSegModel(iFlt0))

C       Set up cum wt for segment models for this fault system
        do k=1,nSegModel(iFlt0)
          if ( k .eq. 1) then
            cumWt_segModel(iFlt0,1) = segWt(iFlt0,1)
          else
            cumWt_segModel(iFlt0,k) = segWt(iFlt0,k) + cumWt_segModel(iFlt0,k-1)
          endif
        enddo

c       Read total number of fault segments for this fault system
        read (10,*) nFlt2
        call CheckDim ( nFlt2, MAX_SEG, 'MAX_SEG   ' )
        do i=1, nSegModel(iFlt0)
         read (10,*) (faultFlag(iFlt0,i,k),k=1,nFlt2)
        enddo

c       Set the index for the first fault in this fault system and the number
c       This allows us to find the right fault from the large list
        f_start(iFlt0) = iFlt + 1
        f_num(iFlt0) = nFlt2

C.......Loop over number of individual fault segments....
        do iflt2=1,nflt2

          iFlt = iFlt + 1
          call CheckDim ( iflt, MAX_FLT, 'MAX_FLT   ' )

c         Read past name of this segment
          read(10,'( a80)') fname
          if ( version .eq. 45.4 ) then
            read (10,*) isourceType, MaxDistType, attenType(iFlt), sampleStep,
     1                  directflag, synflag
            if ( MaxDistType .ne. 1 .and. MaxDistType .ne. 2 ) then
              write (*,'( 2x,''Flt file error: max distance type must be 1 or 2'')')
              write (*,'( 2x,''From fault segment: '',a80)') fname
              stop 99
            endif
          else
            read (10,*) isourceType, attenType(iFlt), sampleStep, directflag, synflag
          endif

c         Source types 9 and 10 (virtual finite ruptures) are types 3 and 2 with
c         a strike distribution (and edge flags for type 10)
          ivirt = 0
          if ( isourceType .eq. 9 .or. isourceType .eq. 10 ) then
            ivirt = isourceType
            if ( version .ne. 45.4 ) then
              write (*,'( 2x,''Flt file error: source types 9 and 10 need the 45.4 fault file format'')')
              write (*,'( 2x,''From fault segment: '',a80)') fname
              stop 99
            endif
            isourceType = 3
            if ( ivirt .eq. 10 ) isourceType = 2
          endif

c         Source type 8 is a member of a clustered earthquake sequence. Its input
c         is the same as source type 1. In out1, HAZ writes zeros in the members'
c         blocks and the cluster's branch curves after the last member, one set
c         for each segmentation model (see Set_Cluster_Sources).
          clusterSeg(iFlt) = 0
          if ( isourceType .eq. 8 ) then
            clusterSeg(iFlt) = 1
            if ( version .ne. 45.4 ) then
              write (*,'( 2x,''Flt file error: source type 8 (clustered sequence) needs the 45.4 fault file format'')')
              write (*,'( 2x,''From fault segment: '',a80)') fname
              stop 99
            endif
            isourceType = 1
          endif

          write (*,'( 2x,''iFlt'',i5, 2x,a80)') iFlt, fname

c         Read past the synchronous Rupture parameters
          if (synflag .gt. 0) then
            read (10,*) nsyn, attensyn
            do insyn=1,nsyn
              read (10,*) magsyn, rupsyn, jbsyn, seismosyn, hwsyn,ftypesyn, hyposyn, wtsyn
            enddo
          endif

c         Read aleatory segmentation wts
          read (10,*) al_segWt(iFlt)

c         Check for standard fault source or areal source
          if ( isourceType .eq. 1 .or. isourceType .eq. 2) then
            read (10,*) dip1, top
            read(10,*) nfp
            do ipt=1,nfp
              read (10,*) fLong, fLat
            enddo
          endif

c         Check for grid source (w/o depth)
          if ( isourceType .eq. 3 .or. isourceType .eq. 7 ) then
            read (10,*)  dip1, top
c           Read past grid filename...
            read (10,*)
          endif

c         Read past the strikes (none if evenly spaced, nStrike < 0) and edges
          if ( ivirt .gt. 0 ) then
            read (10,*) nStrike
            if ( nStrike .gt. 0 ) then
              read (10,*)
              read (10,*)
            endif
            if ( ivirt .eq. 10 ) read (10,*)
          endif

c         Check for grid source (w/ depth)
          if ( isourceType .eq. 4 ) then
            read (10,*)  dip1
c           Read over grid filename...
            read (10,*)
          endif

c         Check for custom fault source (source types 5 and 6)
          if ( isourceType .eq. 5 .or. isourceType .eq. 6 ) then
            read(10,*) nDownDip, nfp
c........   Only read in the first downdip case - rest is not needed...
            do ipt=1,nfp
              read (10,*) fLong, fLat, fZ
            enddo
          endif

c         Read dip Variation (source types 1 to 4 only, as in HAZ)
          if ( isourceType .lt. 5 ) then
            read (10,*) n_Dip(iflt)
            call CheckDim ( n_Dip(iflt), MAX_WIDTH, 'MAX_WIDTH ' )
            read (10,*) (x(i),i=1,n_Dip(iflt))
            read (10,*) (dipWt(i),i=1,n_Dip(iflt))
          else
            n_Dip(iflt) = 1
            x(1) = 0.
            dipWt(1) = 1.
          endif

c         Read b-values (not for activity rate cases)
          read (10,*) n_bValue
          call CheckDim ( n_bValue, MAXPARAM, 'MAXPARAM    ' )
          if ( n_bValue .gt. 0 ) then
            read (10,*) (x(i),i=1,n_bValue)
            read (10,*) (bValueWt(i),i=1,n_bValue)
          endif

c         Read activity rate - b-value pairs
          read (10,*) nActRate
          call CheckDim ( nActRate, MAXPARAM, 'MAXPARAM    ' )
          if ( nActRate .ne. 0 ) then
            do ii=1,nActRate
              read (10,*) bValue2(ii), actRate(ii), actRateWt(ii)
            enddo
          endif

c         Read weights for rate methods
          read (10,*) wt_srBranch, wt_ActRateBranch, wt_recIntBranch, wt_MoRateBranch
          sum = wt_srBranch + wt_ActRateBranch + wt_recIntBranch + wt_MoRateBranch
          if ( sum .lt. 0.999 .or. sum .gt. 1.001 ) then
              write (*,'( 2x,''rate method weights do not sum to unity for fault, '',a30)') fName
              stop 99
          endif

c         Read slip-rates
          read (10,*) nSR
          call CheckDim ( nSR, MAXPARAM, 'MAXPARAM    ' )
          if ( nSR .gt. 0 ) then
            read (10,*) (x(k),k=1,nSR)
            read (10,*) (wt_sr(k),k=1,nSR)
          endif

c         Read recurrence intervals
          read (10,*) nRecInt
          call CheckDim ( nRecInt, MAXPARAM, 'MAXPARAM    ' )
          if ( nRecInt .gt. 0 ) then
            read (10,*) (x(k),k=1,nRecInt)
            read (10,*) (wt_recInt(k),k=1,nRecInt)
          endif

c         Read moment-rates
          read (10,*) nMoRate
          call CheckDim ( nMoRate, MAXPARAM, 'MAXPARAM    ' )
          if ( nMoRate .gt. 0 ) then
            read (10,*) (x(k),k=1,nMoRate)
            read (10,*) (x(k),k=1,nMoRate)
            read (10,*) (wt_MoRate(k),k=1,nMoRate)
          endif

c         Load into single rate array
          nRate = nSR + nActRate + nRecInt + nMoRate
          call CheckDim ( nRate, MAXPARAM, 'MAXPARAM    ' )
          do k=1,nSR
            rateWt1(k) = wt_sr(k)*wt_srbranch
            rateType1(k) = 1
          enddo
          do k=1,nActRate
            rateWt1(k+nSR) = actRateWt(k) * wt_actRateBranch
            rateType1(k+nSR) = 2
          enddo
          do k=1,nRecInt
            rateWt1(k+nSR+nActRate) = wt_recInt(k) *wt_recIntBranch
            rateType1(k+nSR+nActRate) = 3
          enddo
          do k=1,nMoRate
            rateWt1(k+nSR+nActRate+nRecInt) = wt_MoRate(k) *wt_MoRateBranch
            rateType1(k+nSR+nActRate+nRecInt) = 4
          enddo

c         Read Mag recurrence weights (char and exp)
          read (10,*) nMagRecur
          call CheckDim ( nMagRecur, MAXPARAM, 'MAXPARAM    ' )
          read (10,*) (x(i),i=1,nMagRecur)
          read (10,*) (magRecurWt(i),i=1,nMagRecur)

c         Read past corresponding magnitude parameters.
          do iRecur=1,nMagRecur
            read (10,*) x(iRecur), x(iRecur), x(iRecur)
          enddo

c         Read seismogenic thickness (source types 1 to 4 only, as in HAZ)
          if ( isourceType .lt. 5 ) then
            read (10,*) nThick1(iFlt)
            call CheckDim ( nThick1(iFlt), MAX_WIDTH, 'MAX_WIDTH ' )
            read (10,*) (x(i),i=1,nThick1(iFlt))
            read (10,*) (faultThickWt(i),i=1,nThick1(iFlt))
          else
            nThick1(iFlt) = 1
            faultThickWt(1) = 1.
          endif

c         Read depth pdf
          read (10,*) iDepthModel

c         Read reference mags for each fault thickness
          iThick = 1
          do iThick1=1,nThick1(iFlt)
            read (10,*) nRefMag(iThick)
            call CheckDim ( nRefMag(iThick), MAXPARAM, 'MAXPARAM    ' )
            read (10,*) (x(i),i=1,nRefMag(iThick))
            read (10,*) (refMagWt(iThick,i),i=1,nRefMag(iThick))
            if ( nRefMag(iThick) .ne. 0 ) then
            endif
            iThick = iThick + 1
          enddo

c         Read Past remaining input for this fault
          read (10,*) minMag, magStep, hxStep, hyStep, nRupArea, nRupWidth, minDepth
          read (10,*) (x(k),k=1,2), sigArea
          read (10,*) (x(k),k=1,2), sigWidth

c         Read ftype Models
          read (10,*) nFtypeModels(iFlt)
          call CheckDim ( nFtypeModels(iFlt), MAXPARAM, 'MAXPARAM    ' )
          do iFM=1,nFtypeModels(iFlt)
            read (10,*) ftmodelwt(iFM)
            read (10,*) nFtype1(iFM)
            call CheckDim ( nFtype1(iFM), MAXPARAM, 'MAXPARAM    ' )
            read (10,*) (ftype1(iFM,k),k=1,nFtype1(iFM))
            read (10,*) (ftype_wt1(iFM,k), k=1,nFtype1(iFM))
          enddo

c        Load up Ftype Models and weights.
         nFM = 1
         do iFM=1,nFtypeModels(iFlt)
            do k=1,nFtype1(iFM)
               ftype(iFlt,nFM) = ftype1(iFM,k)
               ftype_wt(iFlt,nFM) = ftype_wt1(iFM,k)*ftmodelwt(iFM)
               nFm = nFm + 1
            enddo
         enddo
         nFm = nFm - 1
         call CheckDim ( nFm, MAXPARAM, 'MAXPARAM    ' )
         nFtype(iFlt) = nFm

c  **** this is not correct, it treats all as epistemic - FIx later
C        Set up Cum Wts for Ftype
c         do iFM=1,nFtypeModels(iFlt)
         do iFM=1,nFm
           if (iFM .eq. 1) then
             cumWt_Ftype(iFlt,iFM) = Ftype_Wt(iFlt,iFM)
           else
             cumWt_Ftype(iFlt,iFM) = cumWt_Ftype(iFlt,iFM-1) + Ftype_Wt(iFlt,iFM)
           endif
         enddo
         write (*,'( i5,10f10.3)') iFlt, (cumWt_Ftype(iFlt,iFM),iFM=1,nFm)

c     Load up parameter variations into large single dimension arrays
         i1 = 0
         do iThick=1,nThick1(iFlt)
           do iDip=1,n_Dip(iFlt)
             i1 = i1 + 1
             call CheckDim ( i1, MAX_WIDTH, 'MAX_WIDTH' )
             width_wt(i1) = faultThickWt(iThick) * dipWt(iDip)

             i = 0

             do iRecur=1,nMagRecur
               do iRate=1,nRate
                 if ( rateType1(iRate) .eq. 2 ) then
                   nb1 = 1
                 else
                   nb1 = n_bvalue
                 endif
                 do i_bValue=1,nb1
                   do iRefMag=1,nRefMag(iThick)
                     i = i + 1
                     call CheckDim ( i, MAXPARAM, 'MAXPARAM' )

c                    Set the weight for this set of parameters
                     if ( rateType1(iRate) .eq. 2 ) then
                       wt = RateWt1(iRate) * magRecurWt(iRecur) * refMagWt(iThick,iRefMag)
                     else
                       wt = RateWt1(iRate) * bValueWt(i_bValue)* magRecurWt(iRecur) * refMagWt(iThick,iRefMag)
                     endif

c             Set cumulative weights for parameter variations
                     if ( i .eq. 1 ) then
                        cumWt_param(iFlt,i1,i) = wt
                     else
                        cumWt_param(iFlt,i1,i) = wt +  cumWt_param(iFlt,i1,i-1)
                     endif

c                   End of Loop over iRefMag
                  enddo
c                 End of Loop over ib_value
                enddo
c               End of Loop over iRate
	      enddo

c             End of Loop over iRecur
	    enddo

            nParamVar(iFlt,i1) = i
            if ( cumwt_param(iFlt,i1,nParamVar(iFlt,i1)) .gt. 0.999 ) then
	      cumwt_param(iFlt,i1,nParamVar(iFlt,i1)) = 1.0
            endif

c         End of Loop over iDip
          enddo

          probAct(iFlt) = probAct0

c         End of Loop over iThick1
         enddo
         nWidth(iflt) = i1

         do iWidth=1,nWidth(iFlt)
            if ( iWidth .eq. 1) then
              cumWt_Width(iFlt,iWidth) = width_wt(iWidth)
            else
              cumWt_Width(iFlt,iWidth) = cumWt_Width(iFlt,iWidth-1) + width_wt(iWidth)
            endif
          enddo

c       End of Loop over iFlt2 - number of segments
        enddo

c     End of Loop over iFlt
      enddo
      nFltTotal = iFlt

      return
      end

c ----------------------------------------------------------------------

      subroutine Set_Cluster_Sources ( nFlt, nFlt0, f_start, f_num, nSegModel,
     1           clusterSeg, nWidth, nParamVar, nFtype, attenType, cumWt_param,
     2           cumWt_width, cumWt_Ftype, al_segwt, clusterSys, vStart,
     3           nFltAll, readOrder )

c     Clustered sequences (source type 8). The members of a cluster are the
c     type 8 segments of a fault system (consecutive segments); the system may
c     also hold ordinary segments, for example an out-of-cluster alternative.
c     In out1, HAZ writes zeros in the members' blocks, then, right after the
c     last member, one set of blocks for each segmentation model s of the
c     fault system, holding the cluster's curve on every branch for that model
c     (zeros for a model with no member). The source number of the set in the
c     block header is nFlt + 1, nFlt + 2, ... in the order the sets are written.
c
c     This routine numbers those sets as extra sources nFlt+1 ... nFltAll,
c     gives them the branches and weights of the cluster's first member (every
c     member has the same branches, matched by index), and sets the order in
c     which out1 holds the blocks. In the sampling, for a fault system with a
c     cluster: draw a segmentation model s, add the curve of source
c     vStart(iFlt0) + s - 1 on one drawn branch, and add the ordinary segments
c     that s includes as usual.

      implicit none
      include 'fract.h'

      integer nFlt, nFlt0, f_start(MAX_FLT), f_num(MAX_FLT), nSegModel(MAX_FLT),
     1        clusterSeg(MAX_FLT), nWidth(MAX_FLT), nParamVar(MAX_FLT,MAX_WIDTH),
     2        nFtype(MAX_FLT), attenType(MAX_FLT), clusterSys(MAX_FLT),
     3        vStart(MAX_FLT), nFltAll, readOrder(MAX_FLT)
      real cumWt_param(MAX_FLT,MAX_WIDTH,MAXPARAM), cumWt_width(MAX_FLT,MAX_WIDTH),
     1     cumWt_Ftype(MAX_FLT,MAXPARAM), al_segwt(MAX_FLT)

      integer iFlt0, iFlt, i1, iSeg, v, nRead, iWidth, i, nClus, iLast

      nFltAll = nFlt
      nRead = 0
      do iFlt0=1,nFlt0
        i1 = f_start(iFlt0)

c       The cluster's members: the type 8 segments (consecutive)
        nClus = 0
        iLast = 0
        do iFlt=f_start(iFlt0),f_start(iFlt0)+f_num(iFlt0)-1
          if ( clusterSeg(iFlt) .eq. 1 ) then
            if ( nClus .gt. 0 .and. iLast .ne. iFlt-1 ) then
              write (*,'( 2x,''Flt file error: the members (source type 8) of a fault system must be consecutive'')')
              stop 99
            endif
            if ( nClus .eq. 0 ) i1 = iFlt
            nClus = nClus + 1
            iLast = iFlt
          endif
        enddo
        clusterSys(iFlt0) = 0
        vStart(iFlt0) = 0
        if ( nClus .gt. 0 ) then
          clusterSys(iFlt0) = 1
          vStart(iFlt0) = nFltAll + 1
        endif

c       Order in out1: the segments, with the cluster's sets after its last member
        do iFlt=f_start(iFlt0),f_start(iFlt0)+f_num(iFlt0)-1
          nRead = nRead + 1
          call CheckDim ( nRead, MAX_FLT, 'MAX_FLT' )
          readOrder(nRead) = iFlt

c         After the last member: one extra source for each segmentation model,
c         with the branches and weights of the first member (i1)
          if ( iFlt .eq. iLast ) then
            do iSeg=1,nSegModel(iFlt0)
              nFltAll = nFltAll + 1
              v = nFltAll
              call CheckDim ( v, MAX_FLT, 'MAX_FLT' )
              nWidth(v) = nWidth(i1)
              nFtype(v) = nFtype(i1)
              attenType(v) = attenType(i1)
              al_segwt(v) = 1.
              do iWidth=1,nWidth(i1)
                nParamVar(v,iWidth) = nParamVar(i1,iWidth)
                cumWt_width(v,iWidth) = cumWt_width(i1,iWidth)
                do i=1,nParamVar(i1,iWidth)
                  cumWt_param(v,iWidth,i) = cumWt_param(i1,iWidth,i)
                enddo
              enddo
              do i=1,nFtype(i1)
                cumWt_Ftype(v,i) = cumWt_Ftype(i1,i)
              enddo
              nRead = nRead + 1
              call CheckDim ( nRead, MAX_FLT, 'MAX_FLT' )
              readOrder(nRead) = v
            enddo
          endif
        enddo
      enddo

      return
      end
