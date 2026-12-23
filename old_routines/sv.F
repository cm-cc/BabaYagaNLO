*-----
* LEPTONIC AND TOP CONTRIBUTION TO VACUUM POLARIZATION
      FUNCTION SUMMA_OLD(AM,Q2,I)
      IMPLICIT REAL*8 (A-H,O-Z)
      REAL*8 NC(9),QF2(9)
      common/ncqf2/nc,qf2
      data nc  /1.d0,1.d0,1.d0,3.d0,
     . 3.d0, !u
     . 3.d0, !d
     . 3.d0, !c
     . 3.d0, !s
     . 3.d0 /!b
      data qf2 /1.d0,1.d0,1.d0,0.44444444444444444444d0,
     . 0.44444444444444444444d0, !u
     . 0.11111111111111111111d0, !d
     . 0.44444444444444444444d0, !c
     . 0.11111111111111111111d0, !s
     . 0.11111111111111111111d0 /!b

* NC AND QF ARE COLOR FACTOR (1 FOR LEPTONS,
* 3 FOR TOP) AND CHARGE
*
      AM2=AM**2
      IF (Q2.GE.0.D0.AND.Q2.LT.(4.D0*AM2)) THEN
         SQ=SQRT(4.D0*AM2/Q2-1.D0)
         SUMMA_OLD=NC(I)*QF2(I)*(-5.D0/9.D0-(4.D0/3.D0)*(AM2/Q2)+
     >        (4.D0/3.D0*(AM2/Q2)**2+1.D0/3.D0*AM2/Q2-1.D0/6.D0)*
     >        4.D0/SQ*ATAN(1.D0/SQ))
        ELSE
           SQ=SQRT(1.D0-4.D0*AM2/Q2)
           ARGLOG=ABS((1.D0-SQ)/(1.D0+SQ))
*
           SUMMA_OLD=NC(I)*QF2(I)*(-5.D0/9.D0-(4.D0/3.D0)*(AM2/Q2)+
     >          (4.D0/3.D0*(AM2/Q2)**2+1.D0/3.D0*AM2/Q2-1.D0/6.D0)*
     >          2.D0/SQ*LOG(ARGLOG))
       ENDIF
*
       RETURN
       END

******
* COMPLEX VACUUM POLARIZATION, T. Teubner & al.
      FUNCTION VPOLChlmnt_BACKUP(Q2)
      implicit double precision (A-H,L,O-Z)
      parameter (np  = 7186)
c      parameter (np=6883)
      parameter (nw  = 1582)

c      parameter (npt = np) ! or
c      parameter (npt = nw) ! or
      parameter (npt = nw+np)

      dimension s(0:np-1)
      dimension st(0:npt-1)
      dimension pres(0:np-1),pre(0:np-1),pim(0:np-1)
      dimension epres(0:np-1),epre(0:np-1),epim(0:np-1),cv(0:np-1)

      dimension iswvperr(3),iswvperrt(6)
      common/iswitchvperror/iswvperr,iswvperrt

      double complex vpolcnsk,vpolchlmnt,deltahad,im,res
      double complex cP,ressp,restm,ctmp
      external vpolcnsk
      common/vpcnsk/s,pres,pre,pim,epres,epre,epim,cv,im,ifirstnsk

      common/rescaledhaderr/scal_err_dhad

      parameter (nres=15)
      double precision AM(nres),GT(nres),GE(nres)
      common/resonancesparams/am,gt,ge
      double precision EAM(nres),EGT(nres),EGE(nres)
      common/resonancesparamserrors/eam,egt,ege

      dimension iresbh(8) ! the indexes of the resonances to be added by hand (Thomas said to include **only** 1-6)
      dimension prest(0:npt-1),pret(0:npt-1),pimt(0:npt-1)
      dimension eprest(0:npt-1),epret(0:npt-1),epimt(0:npt-1)
      common/vpcteubBCK/st,prest,pret,pimt,eprest,epret,epimt,iresbh,
     .     ifirst,imidguess
      data ifirst/0/

      double precision wt(nw)
      common/wtabulation/wt

      double precision wtot(npt)
      integer indexes(npt)
      common/wtotcommon/wtot

      common/tabulationlimits/wmin,wmax,ic

      common/parameters/ame,ammu,convfac,alpha,pi
      common/ecms/ecms,ecmsnom

      integer iloc(1)

*     using vp_hlmnt_v2_1.f, sent by T. Teubner, private communication

      if (ifirst.eq.0) then
***   filling the common by calling vpolcnsk once (I need the array s --> st[eubner])
         vpolchlmnt = vpolcnsk(q2)
****  filling the common wtabulation
         wtot = 0.d0
         call fillwtabcommon
         wmin = wt(1)
         wmax = wt(nw)
         wtot(1:nw)     = wt**2
         wtot(nw+1:npt) = s
         call sort_vector_inverse(wtot,wtot,indexes,npt)
c         do k = 1,npt
c            print*,k,sqrt(wtot(k)),indexes(k)
c         enddo
c         stop
****
c
c I solve for P, so that is the same quantity returned by NSK
c     I also use the same evaluation points as NSK, and then linear
c     interpolation between them
c     1/(1-P) = 1/(1-danr) + res ->
c     1-P = (1-danr)/(1+(1-danr)*res)
c       P = 1 - (1-danr)/(1+(1-danr)*res)
c         = (1+(1-danr)*res - (1-danr))/(1+(1-danr)*res)
c         = ( danr + res - danr*res) / (1 + res- danr*res)

******************
* filling st, from the nsk data or Teubner tabulation points
c         st(0:np-1) = s   ! or
c         do k = 1,nw
c            st(k-1) = wt(k)*wt(k)
c         enddo ! or
         st = wtot
******************
         prest  = 0.d0
         pret   = 0.d0
         pimt   = 0.d0
         eprest = 0.d0
         epret  = 0.d0
         epimt  = 0.d0
         iresbh(1) = 4
         iresbh(2) = 5
         iresbh(3) = 10
         iresbh(4) = 11
         iresbh(5) = 12
         iresbh(6) = 13
         iresbh(7) = 14
         iresbh(8) = 15
         print*,'Evaluating Teubner et al. VP array '
         open(10,file='cfrvp-0-v2-3',status='unknown')

         do k = 0,npt-1
            energy = sqrt(st(k))

c            hlmnt is tabulated up to wmax and from wmin
            if (energy.le.wmax.and.energy.ge.wmin) then
               ressp = 0.d0
               restm = 0.d0
               do i=1,6
                  j = iresbh(i)
                  AMC = AM(J) !- EAM(J)
                  GEC = GE(J) !- EGE(J)
                  GTC = GT(J) !- EGT(J)
                  V   = 3.D0*GEC/AMC / ALPHA
                  restm = restm +
     .                 V * st(k) / ( st(k)-AMC*AMC+im*GTC*AMC )
                  ressp = ressp -
     .                 V * st(k) / (-st(k)-AMC*AMC+im*GTC*AMC )
               enddo

               print*,'HERE, CHECK WHATs done below...'

               nrflag = 1
c               print*,'attenzione'
               call vphlmntv2(energy,
     &              vprehadsp,vprehadtm,vpimhad,vprelepsp,
     &              vpreleptm,vpimlep,
     &              vpretopsp,vpretoptm,nrflag,evprehadsp,
     &              evprehadtm,evpimhad)

c               vprehadsp = vprehadsp - evprehadsp
c               vprehadtm = vprehadtm - evprehadtm
c               vpimhad   = vpimhad -  evpimhad
!     ! space like
               prest(k) = vprehadsp + vprelepsp + vpretopsp
               prest(k) = prest(k)  ! + ressp ! in the space-like always resummed!
c               prest(k) = vprehadsp + ressp
!     ! time like
               nrflag = 0
               call vphlmntv2(energy,
     &        vprehadsp,vprehadtm,vpimhad,vprelepsp,vpreleptm,vpimlep,
     &        vpretopsp,vpretoptm,nrflag,evprehadsp,evprehadtm,evpimhad)

               pret(k)  = vprehadtm + vpreleptm + vpretoptm
               pimt(k)  = vpimhad   + vpimlep

c   this is 1/(1-P)
               ctmp = 1.d0/(1.d0 - pret(k)-im*pimt(k)) + restm ! in the time-like not resummed!
c   ctmp = 1/(1-P) -> 1-P = 1/ctmp  -> P = 1-1/ctmp
               pret(k) = DReal(1.d0-1.d0/ctmp)
               pimt(k) = DImag(1.d0-1.d0/ctmp)

c               write(10,*)energy,pret(k),pimt(k),pre(k),pim(k),
c     .              prest(k),pres(k)
               write(10,*)energy,pret(k),pimt(k),prest(k)

            endif
         enddo
         close(10)
         print*,'done!'
         print*,'stopping line ~420 sv.f'
         stop
*** guessing where to start the binary search....
         k = 0
         aq2 = ecmsnom**2
         do while(aq2.gt.st(k))
            k = k + 1
         enddo
         k = k - 1
         imidguess = k ! this is correct for born s-channel and no energy spread
***************
         ic = 0
         ifirst=1
      endif

c      k   = 0
c      sk  = 0.d0
c      aq2 = abs(q2)
c      do while(aq2.gt.st(k))
c         k = k + 1
c      enddo
c      k = k - 1
******** binary search ****
      aq2     = abs(q2)
      istart  = 0
      ifinish = npt-1
c      imid = (istart + ifinish)/2
      imid = imidguess

c     do while(ifinish.ge.istart)
      do while(.not.(st(imid+1).gt.aq2.and.st(imid).le.aq2))
         if (aq2.gt.st(imid)) then
            istart  = imid + 1
         else
            ifinish = imid - 1
         endif
         imid = (istart + ifinish)/2
      enddo
      k = imid
******************

      if (q2.gt.0.d0) then
         vpre = pret(k)+(pret(k+1)-pret(k))/(st(k+1)-st(k)) * (q2-st(k))
         vpim = pimt(k)+(pimt(k+1)-pimt(k))/(st(k+1)-st(k)) * (q2-st(k))

c         evpre = epret(k)+ (epret(k+1)-epret(k))/(st(k+1)-st(k))*(q2-st(k))
c         evpim = epimt(k)+ (epimt(k+1)-epimt(k))/(st(k+1)-st(k))*(q2-st(k))
      else
         vpre = prest(k) +
     .        (prest(k+1)-prest(k))/(st(k+1)-st(k))*(aq2-st(k))
         vpim = 0.d0

c         evpre=eprest(k)
c     .        +(eprest(k+1)-eprest(k))/(st(k+1)-st(k))*(aq2-st(k))
c         evpim = 0.d0
      endif
*
      VPOLChlmnt = 1.d0/(1.d0  - vpre - im*vpim)
      return
      end

