      subroutine loadrot(idir,vect)
      implicit double precision (a-h,o-z)
      double precision r(3,3),
     >                 vers(3),vect(0:3)
* This subroutine rotates the 4-vector pin in the frame where the z-axis is
* directed along the 4-vector vect(0,1,2,3). The rotated vector is stored
* in pout
* idir =  1 ---> direct rotation matrix
* idir = -1 ---> inverse rotation matrix
      common/loadedrot/r

c      pp(0) = pin(0)
c      pp(1) = pin(1)
c      pp(2) = pin(2)
c      pp(3) = pin(3)
      vmo = 1.d0/sqrt(vect(1)**2+vect(2)**2+vect(3)**2)
      vers(1) = vect(1)*vmo
      vers(2) = vect(2)*vmo
      vers(3) = vect(3)*vmo
      vt   = sqrt(vers(1)**2+vers(2)**2)
      v1ovt = 0.d0
      v2ovt = 1.d0
      if (vt.gt.0.d0) then
         v1ovt = vers(1)/vt
         v2ovt = vers(2)/vt
      endif
      if (idir.eq.(-1)) then !! INVERSE rotation matrix
         r(1,1) =  vers(3)*v1ovt
         r(1,2) = -v2ovt
         r(1,3) =  vers(1)
         r(2,1) =  vers(3)*v2ovt
         r(2,2) =  v1ovt
         r(2,3) =  vers(2)
         r(3,1) = -vt
         r(3,2) =  0.d0
         r(3,3) =  vers(3)
      else ! if (idir.eq.1) !! DIRECT rotation matrix
         r(1,1) =  vers(3)*v1ovt
         r(2,1) = -v2ovt
         r(3,1) =  vers(1)
         r(1,2) =  vers(3)*v2ovt
         r(2,2) =  v1ovt
         r(3,2) =  vers(2)
         r(1,3) = -vt
         r(2,3) =  0.d0
         r(3,3) =  vers(3)
      endif
      return
      end
************************************
      subroutine rotafterload(pin,pout)
      implicit double precision (a-h,o-z)
      double precision pin(0:3),pout(0:3),ptmp(0:3),r(3,3)
      common/loadedrot/r
      ptmp      = pin
      pout(0)   = ptmp(0)
      pout(1:3) = matmul(r,ptmp(1:3))
      return
      end



      subroutine phasespaceStrong2020(p1,p2,p3,p4,qph,nphot,m1,m2,esoft,
     .     cth,w,phsp,ie)
      implicit double precision (a-h,m,o-z)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      dimension ap3(0:3),ap4(0:3),pcollorig(0:3)
      dimension p4guess(0:3),p3guess(0:3)
      dimension dir3(0:3),dir4(0:3),ptmp(0:3),vers(0:3)
      double precision kone(0:3),pcoll(0:3),ptld(0:3),koner(0:3)
      double precision lambda
      logical lcond
      character*2 fs
      common/finalstate/fs
      integer emissionpattern(nphot)
      parameter (pi = 3.1415926535897932384626433832795029d0)
      parameter (imaxph = 40)
      double precision qph(imaxph,0:3),oph(imaxph),wten(nphot)
      double precision csi(1),csi2(2),rnddummy
      common/for_debug/pcoll,denphsp,dir3,dir4,br,bq,onm
      common/various/beta,betafs
      common/channelref/iref
      common/iwide/iwider,ntot
      common/regulators/ich,idummy,regulator1,regulator2,wcoll3,wcoll4
      common/radpattern/nph(4)
      common/idebugging/idebug
      common/idarkon/idarkon
#include "strong2020common.F"
      w      = 1.d0
      phsp   = 1.d0
      npart = nphot + 2
      nvar  = 3*nphot + 2

      ie     = 0
      duepigrechi = (2.d0*pi)**(-nvar)

      iwider = 0
      ntot   = nphot

      do j = 0,3
         do k = 1,imaxph
            qph(k,j) = 0.d0
         enddo
         nph(j+1) = 0
      enddo

      if (p1(0)+p2(0).lt.(m1+m2+nphot*esoft)) then
         phsp = 0.d0
         w    = 0.d0
         ie = 1
         return
      endif
*****************
!! I put this outside in order to raise efficiency
!      call get_cos_fer(rnd(1),c,wcos)
!      cth = c
!      w   = w * wcos
      c = cth
*
      if (nphot.eq.0) then
         mass = p1(0)+p2(0)
         sqla = dsqrt(lambda(mass**2,m1**2,m2**2))
         phsp = phsp * sqla/8.d0/mass**2
         s = dsqrt(1.d0 - c**2)
         call getrnd(csi,1)
         call getphi(csi(1),phi,wph)
         w = w*wph
         sphi = sin(phi)
         cphi = cos(phi)
         p1mod = sqla/2.d0/mass
         p3(0) = dsqrt(p1mod**2 + m1**2)
         p3(1) = p1mod * sphi * s
         p3(2) = p1mod * cphi * s
         p3(3) = p1mod * c
         p4(0) = mass - p3(0)
         p4(1) = - p3(1)
         p4(2) = - p3(2)
         p4(3) = - p3(3)
         phsp = phsp * duepigrechi
         return
      endif
*******************
******************
      lcond = fs.eq.'ee'.or.fs.eq.'mm'.or.fs.eq.'mr'
     +     .or.fs.eq.'pp'.or.fs.eq.'pi'.or.fs.eq.'er'
     +     .or.fs.eq.'pr'

      angle = 30.d0 *pi/180.d0
      angle = 0.d0 *pi/180.d0

      cpmax = cos(angle)
      cpmin = cos(pi - angle)
c the following for ng >= 1


      ncharged = 4
      if (fs.eq.'gg'.or.fs.eq.'pi') ncharged = 2

      ir = 1

! cos(th) of electron already generated...
      sth  = dsqrt(1.d0 - cth**2)
      call getrnd(csi,1)
      call getphi(csi(1),phi,wph)
      w    = w*wph
      sphi = dsin(phi)
      cphi = dcos(phi)
      ir   = ir + 2

      call get_pattern(ncharged,nphot,emissionpattern)
      do k = 1,nphot
         nph(emissionpattern(k)) = nph(emissionpattern(k)) + 1
      enddo
      n1 = nph(1)
      n2 = nph(2)
      n3 = nph(3)
      n4 = nph(4)
      nis = n1 + n2
      nfs = n3 + n4

      ei = p1(0)+p2(0)

      dir3(0) = ei/2d0
      dir3(1) = ei/2d0*betafs*cphi*sth
      dir3(2) = ei/2d0*betafs*sphi*sth
      dir3(3) = ei/2d0*betafs*cth
      dir4(0) = dir3(0)
      pcoll(0) = p1(0)+p2(0)
      ptld(0)  = p1(0)+p2(0)
      vers(0)  = 0.d0
      do k = 1,3
         pcoll(k) = p1(k)+p2(k)
         ptld(k)  = p1(k)+p2(k)
         dir4(k)  = -dir3(k)
         vers(k)  = 0.d0
      enddo

      call getrnd(csi,1)
      iref = 3
      if (csi(1).gt.0.5) iref = 4
      wref = 1.d0
      if (nfs.gt.0) then
         if (n4.eq.0) iref = 3
         if (n3.eq.0) iref = 4
      endif
      w = w*wref
      if (fs.eq.'gg'.or.fs.eq.'pi') iref = 3
****
** PHOTONS GENERATION...
      pflatc  = 0.d0
      pflatc3 = 0.d0
      pflatc4 = 0.d0
      pflate  = 0.d0
      expgg = 0.92d0
      ibich = 1
      emaxgamma = (p1(0)+p2(0))/2.d0
      do k = 1,nphot
         wen = 1.d0
         en  = esoft
         if (fs.eq.'gg') then
            call photon_energy(ibich,pflate,expgg,p1(0),
     .           en,wen)
         endif
         wten(k) = wen
         if (fs.eq.'ee'.or.fs.eq.'mm'.or.fs.eq.'mr'
     .   .or.fs.eq.'pp'.or.fs.eq.'pi'.or.fs.eq.'er'
     >	 .or.fs.eq.'pr')  then
         w = w * wen
         endif
         oph(k) = en
         ir = ir + 1
       enddo

      kgiag = -10*nphot ! this recovers the default

#if defined KLOEI || defined B || defined BES3
      call getrnd(csi2,2)
      ir = ir + 2
      kgiag = 1 + nphot*csi2(1)
      omax = emaxgamma
      omin = esoft
#ifdef KLOEI
      omin = egammamin
#endif
#ifdef BES3
      omin = egammamin1
#endif
#ifdef B
      omin = egammamin
#endif
      an  = log(omax/omin)
      en  = omin*exp(an*csi2(2))
      wen = an*en
      oph(kgiag) = en
      w          = w * wen
!      wten(kgiag) = wen ! not used for ee or mm
#endif

** initial state photons
      if (nis.gt.0) then
         if (n1.gt.0) then
            do k = 1,n1
               iaccendi = 1
               call getrnd(csi2,2)
               pfl = 0.d0
#if defined KLOEI || defined KLOEII || defined B || defined BES3
               pfl = 0.05d0
cc               if (k.eq.kgiag) pfl = 0.2d0
#endif
c               if (k.eq.kgiag) pfl = 0.2d0
c               if (k.ne.kgiag) then
                  call collinear(pfl,csi2(1),csi2(2),p1,vers,wverg)
c               else
c                  call collinearstr2020(csi2(1),csi2(2),p1,vers,wverg)
c               endif
               iaccendi = 0
               ir = ir + 2
               w = w * wverg
****
               if (lcond.and.k.ne.kgiag) then
                  cp = vers(3)/vers(0)
                  if (cp.gt.cpmax.or.cp.lt.cpmin) then
                     call photon_energy_new(ibich,pflate,expgg,
     .                    emaxgamma,esoft,ptld,vers,en,wen)
                  else
                     call photon_energy(ibich,pflate,expgg,
     .                    emaxgamma,en,wen)
                  endif
                  w = w * wen
                  oph(k) = en
               endif
***
               qph(k,0) = oph(k)
               qph(k,1) = oph(k)*vers(1)
               qph(k,2) = oph(k)*vers(2)
               qph(k,3) = oph(k)*vers(3)

               pcoll(0) = pcoll(0) - qph(k,0)
               pcoll(1) = pcoll(1) - qph(k,1)
               pcoll(2) = pcoll(2) - qph(k,2)
               pcoll(3) = pcoll(3) - qph(k,3)
            enddo
         endif
         if (n2.gt.0) then
            do k = 1,n2
               iaccendi = 2
               call getrnd(csi2,2)
               pfl = 0.d0
#if defined KLOEI || defined KLOEII || defined B || defined BES3
               pfl = 0.05d0
ccc               if ((k+n1).eq.kgiag) pfl = 0.2d0
#endif
c               if ((k+n1).eq.kgiag) pfl = 0.2d0
c               if ((k+n1).ne.kgiag) then
                  call collinear(pfl,csi2(1),csi2(2),p2,vers,wverg)
c               else
c                  call collinearstr2020(csi2(1),csi2(2),p2,vers,wverg)
c               endif
               iaccendi  = 0
               ir = ir + 2
               w = w * wverg
****
               if (lcond.and.(k+n1).ne.kgiag) then
                  cp = vers(3)/vers(0)
                  if (cp.gt.cpmax.or.cp.lt.cpmin) then
                     call photon_energy_new(ibich,pflate,expgg,
     .                    emaxgamma,esoft,ptld,vers,en,wen)
                  else
                     call photon_energy(ibich,pflate,expgg,
     .                    emaxgamma,en,wen)
                  endif
                  w = w * wen
                  oph(k+n1) = en
               endif
***
               qph(k+n1,0) = oph(k+n1)
               qph(k+n1,1) = oph(k+n1)*vers(1)
               qph(k+n1,2) = oph(k+n1)*vers(2)
               qph(k+n1,3) = oph(k+n1)*vers(3)

               pcoll(0) = pcoll(0) - qph(k+n1,0)
               pcoll(1) = pcoll(1) - qph(k+n1,1)
               pcoll(2) = pcoll(2) - qph(k+n1,2)
               pcoll(3) = pcoll(3) - qph(k+n1,3)
            enddo
         endif
      endif

      if (lcond.and.
     .   (dot(pcoll,pcoll).lt.(m1+m2)**2.or.pcoll(0).lt.0.d0)) then
         ie = 1
         phsp = 0.d0
         w  = 0.d0
         return
      endif

** final state photons
c      en3guess = dir3(0)
c      en4guess = dir4(0)
      wcoll3 = 1.d0
      wcoll4 = 1.d0
      if (nfs.gt.0) then
         if (iref.eq.3) then
            if (n3.gt.0) then
               do k = 1,n3
                  iaccendi = 3
                  call getrnd(csi2,2)
                  call collinear(pflatc3,csi2(1),csi2(2),dir3,vers,
     .                 wverg)
                  iaccendi = 0
                  ir = ir + 2
                  w = w * wverg
****
                  if (lcond.and.(k+n1+n2).ne.kgiag) then
                     cp = vers(3)/vers(0)
                     if (cp.gt.cpmax.or.cp.lt.cpmin) then
                        call photon_energy_new(ibich,pflate,expgg,
     .                       emaxgamma,esoft,ptld,vers,en,wen)
                     else
                        call photon_energy(ibich,pflate,expgg,
     .                       emaxgamma,en,wen)
                     endif
                     w = w * wen
                     oph(k+n1+n2) = en
                  endif
***
                  wcoll3 = wcoll3 * wverg
                  qph(k+n1+n2,0) = oph(k+n1+n2)
                  qph(k+n1+n2,1) = oph(k+n1+n2)*vers(1)
                  qph(k+n1+n2,2) = oph(k+n1+n2)*vers(2)
                  qph(k+n1+n2,3) = oph(k+n1+n2)*vers(3)

                  pcoll(0) = pcoll(0) - qph(k+n1+n2,0)
                  pcoll(1) = pcoll(1) - qph(k+n1+n2,1)
                  pcoll(2) = pcoll(2) - qph(k+n1+n2,2)
                  pcoll(3) = pcoll(3) - qph(k+n1+n2,3)
c                  en3guess = en3guess - oph(k+n1+n2)
               enddo
            endif
            if (dot(pcoll,pcoll).lt.(m1+m2)**2.or.pcoll(0).lt.0.d0) then
               ie = 1
c               print*,'1 -- '
               phsp = 0.d0
               w  = 0.d0
               return
            endif

            do k = 0,3
               pcoll(k) = pcoll(k) - dir3(k)
               pcollorig(k) = pcoll(k)
            enddo

            pcmodmu = 1.d0/sqrt(tridot(pcoll,pcoll))
            pcoll(0) = dir4(0)
            bcoll    = sqrt(1.d0 - m1**2/pcoll(0)**2)
            pcoll(1) = pcoll(1)*pcmodmu*bcoll*pcoll(0)
            pcoll(2) = pcoll(2)*pcmodmu*bcoll*pcoll(0)
            pcoll(3) = pcoll(3)*pcmodmu*bcoll*pcoll(0)

            if (n4.gt.0) then
               do k = 1,n4
                  iaccendi = 4
                  call getrnd(csi2,2)
                  call collinear(pflatc4,csi2(1),csi2(2),pcoll,vers,
     .                 wverg)
                  iaccendi = 0
                  ir = ir + 2
                  w = w * wverg
****
                  if (lcond.and.(k+n1+n2+n3).ne.kgiag) then
                     cp = vers(3)/vers(0)
                     if (cp.gt.cpmax.or.cp.lt.cpmin) then
                        call photon_energy_new(ibich,pflate,expgg,
     .                       emaxgamma,esoft,ptld,vers,en,wen)
                     else
                        call photon_energy(ibich,pflate,expgg,
     .                       emaxgamma,en,wen)
                     endif
                     w = w * wen
                     oph(k+n1+n2+n3) = en
                  endif
***
                  wcoll4 = wcoll4 * wverg
                  qph(k+n1+n2+n3,0) = oph(k+n1+n2+n3)
                  qph(k+n1+n2+n3,1) = oph(k+n1+n2+n3)*vers(1)
                  qph(k+n1+n2+n3,2) = oph(k+n1+n2+n3)*vers(2)
                  qph(k+n1+n2+n3,3) = oph(k+n1+n2+n3)*vers(3)
               enddo
            endif
         else                   ! if iref = 4
            if (n4.gt.0) then
               do k = 1,n4
                  iaccendi = 4
                  call getrnd(csi2,2)
                  call collinear(pflatc4,csi2(1),csi2(2),dir4,vers,
     .                 wverg)
                  iaccendi = 0
                  ir = ir + 2
                  w = w * wverg
****
                  if (lcond.and.(k+n1+n2+n3).ne.kgiag) then
                     cp = vers(3)/vers(0)
                     if (cp.gt.cpmax.or.cp.lt.cpmin) then
                        call photon_energy_new(ibich,pflate,expgg,
     .                       emaxgamma,esoft,ptld,vers,en,wen)
                     else
                        call photon_energy(ibich,pflate,expgg,
     .                       emaxgamma,en,wen)
                     endif
                     w = w * wen
                     oph(k+n1+n2+n3) = en
                  endif
***
                  wcoll4 = wcoll4 * wverg
                  qph(k+n1+n2+n3,0) = oph(k+n1+n2+n3)
                  qph(k+n1+n2+n3,1) = oph(k+n1+n2+n3)*vers(1)
                  qph(k+n1+n2+n3,2) = oph(k+n1+n2+n3)*vers(2)
                  qph(k+n1+n2+n3,3) = oph(k+n1+n2+n3)*vers(3)

                  pcoll(0) = pcoll(0) - qph(k+n1+n2+n3,0)
                  pcoll(1) = pcoll(1) - qph(k+n1+n2+n3,1)
                  pcoll(2) = pcoll(2) - qph(k+n1+n2+n3,2)
                  pcoll(3) = pcoll(3) - qph(k+n1+n2+n3,3)
c                  en4guess = en4guess - oph(k+n1+n2+n3)
               enddo
            endif
            if (dot(pcoll,pcoll).lt.(m1+m2)**2.or.pcoll(0).lt.0.d0) then
               ie = 1
c               print*,'2 -- '
               phsp = 0.d0
               w  = 0.d0
               return
            endif

            do k = 0,3
               pcoll(k) = pcoll(k) - dir4(k)
               pcollorig(k) = pcoll(k)
            enddo

            pcmodmu = 1.d0/sqrt(tridot(pcoll,pcoll))
            pcoll(0) = dir3(0)
            bcoll    = sqrt(1.d0 - m2**2/pcoll(0)**2)
            pcoll(1) = pcoll(1)*pcmodmu*bcoll*pcoll(0)
            pcoll(2) = pcoll(2)*pcmodmu*bcoll*pcoll(0)
            pcoll(3) = pcoll(3)*pcmodmu*bcoll*pcoll(0)

            if (n3.gt.0) then
               do k = 1,n3
                  iaccendi = 3
                  call getrnd(csi2,2)
                  call collinear(pflatc3,csi2(1),csi2(2),pcoll,vers,
     .                 wverg)
                  iaccendi = 0
                  ir = ir + 2
                  w = w * wverg
****
                  if (lcond.and.(k+n1+n2).ne.kgiag) then
                     cp = vers(3)/vers(0)
                     if (cp.gt.cpmax.or.cp.lt.cpmin) then
                        call photon_energy_new(ibich,pflate,expgg,
     .                       emaxgamma,esoft,ptld,vers,en,wen)
                     else
                        call photon_energy(ibich,pflate,expgg,
     .                       emaxgamma,en,wen)
                     endif
                     w = w * wen
                     oph(k+n1+n2) = en
                  endif
***
                  wcoll3 = wcoll3 * wverg
                  qph(k+n1+n2,0) = oph(k+n1+n2)
                  qph(k+n1+n2,1) = oph(k+n1+n2)*vers(1)
                  qph(k+n1+n2,2) = oph(k+n1+n2)*vers(2)
                  qph(k+n1+n2,3) = oph(k+n1+n2)*vers(3)
               enddo
            endif
         endif
      endif
***********************************
      do j = 0,3
         kone(j) = 0.d0
         do k = 1,nphot
            kone(j) = kone(j) + qph(k,j)
         enddo
         ptmp(j) = p1(j) + p2(j) - kone(j)
      enddo

***** TEST
      if (fs.eq.'gg') then
         koner = kone-qph(nphot,:) ! kone ridotto dell'ultimo fotone

         pk2 = dot(koner,koner)
         br  = koner(0) - pk2/2.d0/ei
         bq  = koner(0) - tridot(koner,vers)

         onm = ei*0.5 - br
         onm = onm/(1.d0 - bq/ei)

         a  = ei*0.5d0 - koner(0) + pk2/ei*0.5d0
         b  = 1.d0  - dot(koner,vers)/ei
         c  = ei - koner(0) + tridot(koner,dir3)/betafs/dir3(0)
         d  = 1.d0 - tridot(vers,dir3)/betafs/dir3(0)

         ep = (ei*a - esoft*c)/(ei*b-esoft*d)

c         ep = ei*0.5d0

         if (.not.(ep.lt.esoft.or.ep.ge.a/b.or.ep.eq.p1(0))) then
c         if (.FALSE.) then
! qui rimpiazza l'ultimo fotone generato, se non si verifica la condizione
! la condizione non dovrebbe presentarsi quasi mai, c'era beta invece di betafs sopra!!
            call photonenergygg(ep,a,b,esoft,en,wen)

            w = w * wen

            if (isnan(en).or.isnan(wen)) then
               print*,'!!!!!!!',ep,en,wen
               print*,'a b c d dir3',a,b,c,d,dir3
            endif
            wwen = 1.d0
            if (nphot.gt.1) then
               do k = 1,nphot-1
                  wwen = wwen * wten(k)
               enddo
            endif
            w = w * wwen

            qph(nphot,0) = en
            qph(nphot,1) = en*vers(1)
            qph(nphot,2) = en*vers(2)
            qph(nphot,3) = en*vers(3)
            do j = 0,3
               kone(j) = koner(j)+qph(nphot,j)
               ptmp(j) = p1(j) + p2(j) - kone(j)
            enddo
         else
!     altrimenti si tiene quello gia' generato e si va avanti
c            print*,'OOOOPS in phasespace ep',ep,a/b,p1(0),
c     .           tridot(vers,dir3)/betafs/dir3(0),d,
c     .           ep-a/b
            do k = 1,nphot
               w = w * wten(k)
            enddo
         endif
      endif
***** TEST

      if (dot(ptmp,ptmp).lt.(m1+m2)**2.or.ptmp(0).lt.0.d0) then
         ie = 1
c         print*,'4 -- '
         phsp = 0.d0
         w  = 0.d0
         return
      endif
      amkone2 = dot(kone,kone)
***
      if (iref.eq.3) then
         vx  = sth*cphi
         vy  = sth*sphi
         vz  = cth
      else
         vx  = -sth*cphi
         vy  = -sth*sphi
         vz  = -cth
      endif
      o   = kone(0)
      ox  = kone(1)
      oy  = kone(2)
      oz  = kone(3)
      odv = ox*vx + oy*vy + oz*vz
      abig = ei**2 - 2.d0 * ei * o + amkone2 + m1**2 - m2**2
      bbig = -2.d0 * (ei - o)
      cbig = -2.d0 * odv
      arg  = abig**2*bbig**2-m1**2*bbig**2*(bbig**2-cbig**2)
      if (arg.lt.0.d0) then
         phsp = 0.d0
         w    = 0.d0
c         print*,'5 -- '
         ie = 2
         return
      endif
      p1mod_1 = abig*cbig + dsqrt(arg)
      p1mod_1 = p1mod_1 / (bbig**2 - cbig**2)
      p1mod_2 = abig*cbig - dsqrt(arg)
      p1mod_2 = p1mod_2 / (bbig**2 - cbig**2)
      p1jac = 1.d0
      if (p1mod_1.gt.0.d0.and.p1mod_2.gt.0.d0) then
         call getrnd(csi,1)
         if (csi(1).lt.0.5) p1mod = p1mod_1
         if (csi(1).ge.0.5) p1mod = p1mod_2
         p1jac = 2.d0
      endif
      if (p1mod_1.gt.0.d0.and.p1mod_2.le.0.d0) then
         p1mod = p1mod_1
      endif
      if (p1mod_1.le.0.d0.and.p1mod_2.gt.0.d0) then
         p1mod = p1mod_2
      endif
      if (p1mod_1.le.0.d0.and.p1mod_2.le.0.d0) then ! bestiale: con gg ci vuole .le.!!
         phsp = 0.d0
         w    = 0.d0
c         print*,'6 -- '
         ie   = 3
         return
      endif
      w = w * p1jac
      p3(0) = dsqrt(p1mod**2 + m1**2)
      p3(1) = p1mod * vx
      p3(2) = p1mod * vy
      p3(3) = p1mod * vz
      p4(0) =  ei - p3(0) - o
      p4(1) = -ox - p3(1)
      p4(2) = -oy - p3(2)
      p4(3) = -oz - p3(3)
***
      if (fs.eq.'gg'.and.(p3(0).lt.esoft.or.p4(0).lt.esoft)) then ! needed!
         phsp = 0.d0
         w    = 0.d0
         ie = 1
         return
      endif
***
!      phasespace!
      prodomega = 1.d0
      do k = 1,nphot
         prodomega = prodomega * qph(k,0)
      enddo
      den = dabs( p4(0)*p1mod + p3(0)*(p1mod + odv) )
      denphsp = den
      phsp = prodomega * p1mod**2 / denphsp
      phsp = phsp*duepigrechi/2.d0**(nphot+2)
      if (iref.eq.4) call exchange_mom(p3,p4)

***********************
! "regulator"... I try only on FINAL STATE (active only for ee and mm...)
      flatconst = 0.d0 !!!
      den       = 0.d0
      if (n3.gt.0.and.n4.gt.0) then
         prodp3 = 1.d0
         prodp4 = 1.d0
         do k = nis+1,nphot
            do i = 0,3
               ptmp(i) = qph(k,i)
            enddo
            p3q = dot(p3,ptmp)
            p4q = dot(p4,ptmp)
            if (k.le.(n1+n2+n3)) then
               prodp3=prodp3*
     .              (1.d0/p3q*p3(0)*ptmp(0))
            endif
            if (k.gt.(n1+n2+n3)) then
               prodp4=prodp4*
     .              (1.d0/p4q*p4(0)*ptmp(0))
            endif
         enddo
         if (iref.eq.3) anum = prodp3
         if (iref.eq.4) anum = prodp4
         regulator1 = anum/(prodp3+prodp4) * 2.d0
         w = w * regulator1
      endif
*******************
* second "regulator"
      den        = 1.d0
      anum       = 1.d0
      iswitch    = 1
      regulator2 = 1.d0
      if (fs.eq.'gg'.or.fs.eq.'pi') iswitch = 0
      if (fs.ne.'gg') then
         if (n1.gt.0) then
            do k = 1,n1
               do i = 0,3
                  ptmp(i) = qph(k,i)
               enddo
               p1q = dot(p1,ptmp)
               p2q = dot(p2,ptmp)
               p3q = dot(p3,ptmp)
               p4q = dot(p4,ptmp)
               den = den * (
     .              1.d0/p1q*p1(0)*ptmp(0)+
     .              1.d0/p2q*p2(0)*ptmp(0)+
     .              iswitch/p3q*p3(0)*ptmp(0)+
     .              iswitch/p4q*p4(0)*ptmp(0))
               anum = anum*(1.d0/p1q*p1(0)*ptmp(0))
            enddo
         endif
         if (n2.gt.0) then
            do k = n1+1,n1+n2
               do i = 0,3
                  ptmp(i) = qph(k,i)
               enddo
               p1q = dot(p1,ptmp)
               p2q = dot(p2,ptmp)
               p3q = dot(p3,ptmp)
               p4q = dot(p4,ptmp)
               den = den * (
     .              1.d0/p1q*p1(0)*ptmp(0)+
     .              1.d0/p2q*p2(0)*ptmp(0)+
     .              iswitch/p3q*p3(0)*ptmp(0)+
     .              iswitch/p4q*p4(0)*ptmp(0))
               anum = anum*(1.d0/p2q*p2(0)*ptmp(0))
            enddo
         endif
         if (n3.gt.0) then
            do k = n1+n2+1,n1+n2+n3
               do i = 0,3
                  ptmp(i) = qph(k,i)
               enddo
               p1q = dot(p1,ptmp)
               p2q = dot(p2,ptmp)
               p3q = dot(p3,ptmp)
               p4q = dot(p4,ptmp)
               den = den * (
     .              1.d0/p1q*p1(0)*ptmp(0)+
     .              1.d0/p2q*p2(0)*ptmp(0)+
     .              iswitch/p3q*p3(0)*ptmp(0)+
     .              iswitch/p4q*p4(0)*ptmp(0))
               anum = anum*(1.d0/p3q*p3(0)*ptmp(0))
            enddo
         endif
         if (n4.gt.0) then
            do k = n1+n2+n3+1,nphot
               do i = 0,3
                  ptmp(i) = qph(k,i)
               enddo
               p1q = dot(p1,ptmp)
               p2q = dot(p2,ptmp)
               p3q = dot(p3,ptmp)
               p4q = dot(p4,ptmp)
               den = den * (
     .              1.d0/p1q*p1(0)*ptmp(0)+
     .              1.d0/p2q*p2(0)*ptmp(0)+
     .              iswitch/p3q*p3(0)*ptmp(0)+
     .              iswitch/p4q*p4(0)*ptmp(0))
               anum = anum*(1.d0/p4q*p4(0)*ptmp(0))
            enddo
         endif
         regulator2 = 1.d0* ncharged**nphot * anum/den
      endif
      w = w * regulator2
!-- extra regulator for gg ------------------------
      if (fs.eq.'gg') then
! I try a more symmetryc regulator ! test
         call regulate_gg(nphot,p1,p2,p3,p4,qph,reg)
         w=w/regulator2*reg
      endif
!-------------------------------------------------
#if defined KLOEI || defined B || defined BES3
! OK for nphot = 2      if (nphot.eq.2) then
!         k2 = 1
!         if (k2.eq.kgiag) k2 = 2
!         if (qph(k2,0).lt.0.02d0) w = w*2
!      endif
      k2 = 0
      if (kgiag.gt.0.and.kgiag.le.nis) then
         do k = 1,nphot
            om    = qph(k,0)
            cg    = qph(k,3)/om
            cgmin = cos(thgthigh)
            cgmax = cos(thgtlow)
            lcond = om.gt.omin!.and.abs(cg).lt.cgmax
            if (lcond) then
               k2 = k2 + 1      ! conta quelli dentr
            endif
         enddo
         w = w * nphot/k2      ! sarebbe nphot!/(nphot-1)!/k2 dove k2 conta quelli dentro
      else
         do k = 1,nphot
            om    = qph(k,0)
            lcond = om.gt.omin
            if (lcond) then
               k2 = k2 + 1      ! conta quelli dentro
            endif
         enddo
         w = w * nphot/k2       ! sarebbe nphot!/(nphot-1)!/k2 dove k2 conta quelli dentro
      endif
#endif
!-------------------------------------------------
      if (isnan(w)) then
         print*,''
         print*,'at the end of phasespace w = ',w
         print*,'wph,wen,wverg,p1jac,regulator1,regulator2,reg,nphot,
     .wten,qph'
         print*,wph,wen,wverg,p1jac,regulator1,regulator2,reg,nphot,
     .        wten(1:nphot)
         print*,qph(1:nphot,:)
         print*,''
      endif
      return
      end

**********************************************************************
********************PHASE SPACE CARLO RADIATIVE PROCESS***************
**********************************************************************
******************************************************************************
      subroutine phasespaceCRF(p1,p2,p3,p4,qph,nphot,m1,m2,
     .     esoft,cth,w,phsp,ie)
! derived from phasespaceStrong2020v2
      implicit double precision (a-h,m,o-z)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),Q(0:3),X(0:3)
      dimension dir3(0:3),dir4(0:3),ptmp(0:3),vers(0:3)
      double precision kone(0:3),pcoll(0:3),ptld(0:3),Kfs(0:3),xi(0:3)
      logical lcond,sol1,sol2,li
      double precision regf(4,nphot)
      character*2 fs
      common/finalstate/fs
      parameter (imaxph = 40)
      integer emissionpattern(nphot),epreg(nphot)
      integer empat(imaxph)
      integer*8 pow4(0:imaxph),j8
      integer pow2(0:imaxph)
      common/emissionpattern/empat
      parameter (pi = 3.1415926535897932384626433832795029d0)
      double precision qph(imaxph,0:3),oph(imaxph),wten(nphot)
      double precision csi(1),csi2(2),rnddummy,qbck(nphot,0:3)
      common/for_debug/pcoll,denphsp,dir3,dir4,br,bq,onm
      common/channelref/iref
      common/iwide/iwider,ntot
      common/regulators/ich,idummy,regulator1,regulator2,wcoll3,wcoll4
      common/radpattern/nph(4)
      common/idebugging/idebug
      common/idarkon/idarkon
      common/phspifirstpows/pow4,pow2,ifirst
      data ifirst /0/
      integer ice(10)
      common/counterv2/ic,ice
      data ic,ice/0,10*0/
      double precision lambda
      external lambda
      real strtm,endtm
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/massainv/amassainvmin,amassainvmax
      double precision prob_q2(20)
      common/q2samplingprobabilities/prob_q2
      common/todistribute/alford

      dimension versarr(nphot,0:3),VV(0:3)
      dimension xap(nphot),yap(nphot)
      common/testq2/tq2
      data tq2/-20d0/

#include "strong2020common.F"

      if (ifirst.eq.0) then
         ifirst = 1
         pow2(0) = 1
         pow4(0) = 1
         do k = 1,imaxph
            pow2(k) = pow2(k-1)*2
            pow4(k) = pow4(k-1)*4
         enddo
      endif

      w     = 1.d0

      iwider = 0
      ntot   = nphot

      qph = 0.d0
      nph = 0

      if (p1(0)+p2(0).lt.(m1+m2+nphot*esoft)) then
         phsp = 0.d0
         w    = 0.d0
         ie = 1
         return
      endif

      phsp  = 1.d0
      npart = nphot + 2
      nvar  = 3*nphot + 2

      ie    = 0
      duepigrechi = (2.d0*pi)**(-nvar)

      alford = -10d0

*****************
!! I put this outside in order to raise efficiency
!      call get_cos_fer(rnd(1),c,wcos)
!      cth = c
!      w   = w * wcos
c      c = cth
! mh, no, reputting it here!!
      call get_cos(fs,nphot,c,wcos)
      cth = c
      w   = w * wcos

*
      if (nphot.eq.0) then
         mass = p1(0)+p2(0)
         sqla = dsqrt(lambda(mass**2,m1**2,m2**2))
         phsp = phsp * sqla/8.d0/mass**2
         s = dsqrt(1.d0 - c**2)
         call getrnd(csi,1)
         call getphi(csi(1),phi,wph)
         w = w*wph
         sphi = sin(phi)
         cphi = cos(phi)
         p1mod = sqla/2.d0/mass
         p3(0) = dsqrt(p1mod**2 + m1**2)
         p3(1) = p1mod * sphi * s
         p3(2) = p1mod * cphi * s
         p3(3) = p1mod * c
         p4(0) = mass - p3(0)
         p4(1) = - p3(1)
         p4(2) = - p3(2)
         p4(3) = - p3(3)
         phsp = phsp * duepigrechi
         return
      endif
*******************
******************

      if (fs.eq.'gg') then
         print*,'this phase space should not be used for ''gg'''
         print*,'Stopping...'
         stop
      endif

* the following for ng >= 1
      ncharged = 4
c      ncharged = 2
      if (fs.eq.'pi') ncharged = 2

! cos(th) of electron already generated...
      sth  = sqrt(1.d0 - cth*cth)
      call getrnd(csi,1)
      call getphi(csi(1),phi,wph)
      w    = w*wph
      sphi = sin(phi)
      cphi = cos(phi)

      call get_pattern(ncharged,nphot,emissionpattern)
      do k = 1,nphot
         nph(emissionpattern(k)) = nph(emissionpattern(k)) + 1
      enddo

      n1 = nph(1)
      n2 = nph(2)
      n3 = nph(3)
      n4 = nph(4)
      nis = n1 + n2
      nfs = n3 + n4

      ei = p1(0)+p2(0)
      s  = dot(p1+p2,p1+p2)

      vers    =  0.d0
      vers(0) =  1.d0
      pcoll   =  p1+p2

c      call getrnd(csi,1)
c      iref = 3
c      if (csi(1).gt.0.5d0) iref = 4
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      iref = 3  ! no need anymore for iref 3 or 4...??
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
c      w = w*wref
c      if (fs.eq.'pi') iref = 3

      if (iref.eq.3) then
         vx = sth*cphi
         vy = sth*sphi
         vz = cth
      else
         vx = -sth*cphi
         vy = -sth*sphi
         vz = -cth
      endif

      dir3(0) =  ei*0.5d0
      bb      =  sqrt(1.d0-m1*m1/dir3(0)/dir3(0))
      dir3(1) =  dir3(0)*bb*vx
      dir3(2) =  dir3(0)*bb*vy
      dir3(3) =  dir3(0)*bb*vz
      dir4    = -dir3
      dir4(0) =  dir3(0)

** PHOTONS GENERATION...
      pflatc  = 0.d0
      pflatc3 = 0.d0
      pflatc4 = 0.d0
      pflate  = 0.d0
      expgg = 0.92d0
      ibich = 1
      emaxgamma = (p1(0)+p2(0))*0.5d0

      xxx = lambda(s,0.d0,(m1+m2)**2)/s
      xxx = 0.5d0*sqrt(xxx)
      emaxgamma = xxx

c      eps  = 2.d0*esoft/sqs
      eps  = esoft/Emaxgamma

      do k = 1,nphot
         wen = 1.d0
         en  = esoft
         wten(k) = wen
         oph(k) = en
      enddo

      kgiag = -10*nphot ! this recovers the default
      klast = -10

      if (nis.gt.0) then
         call getrnd(csi,1)
         ndiff = nis*csi(1)+1
         i = 0
         do k = 1,nphot
            iepk = emissionpattern(k)
            if (iepk.le.2) then
               i = i + 1
               empat(i) = k
            endif
         enddo
         klast = empat(ndiff)
      endif
! if here i put klast = -10 I recover the original phase space
c      klast = -10

*** thi is in a common
      empat = 0
      empat(1:nphot) = emissionpattern
*****

**** phsp = dQ^2*d\Phi(P- > Q + K_initialstate)*d\Phi(Q-> p3 + p4 + K_finalstate)

**** initialization
      Q    = p1 + p2
      kone = 0.d0
      Kfs  = 0.d0
      prodomis = 1.d0
      prodomfs = 1.d0
****
** initial state photons
      do k = 1,nphot
         iepk = emissionpattern(k)
         if (iepk.le.2) then
            IF (k.ne.klast) THEN
               call getrnd(csi2,2)
               pfl = 0.d0
               if (iepk.eq.1) then
                  call collinear(pfl,csi2(1),csi2(2),p1,vers,wverg)
               else
                  call collinear(pfl,csi2(1),csi2(2),p2,vers,wverg)
               endif
               w = w * wverg
               call photon_energyv2(pflate,
     .              emaxgamma,esoft,en,wen)
               w = w * wen
               oph(k) = en
               prodomis  = prodomis*en

               qph(k,:) = oph(k)*vers
               pcoll = pcoll - qph(k,:)
               kone = kone + qph(k,:)
            ELSE
               continue
            ENDIF
         endif
      enddo
      if (
     .     (dot(pcoll,pcoll).lt.(m1+m2)**2.or.pcoll(0).lt.0.d0)) then
         ie = 1
         phsp = 0.d0
         w  = 0.d0
         ice(1) = ice(1) + 1
         return
      endif
      if (klast.gt.0.and.klast.le.nphot) then
! the first part of the phase space dQ^2*d\Phi(P- > Q + K_initialstate)
         iepk = emissionpattern(klast)
         call getrnd(csi2,2)
         pfl = 0.d0
         if (iepk.eq.1) then
            call collinear(pfl,csi2(1),csi2(2),p1,vers,wverg)
         else
            call collinear(pfl,csi2(1),csi2(2),p2,vers,wverg)
         endif

         w = w * wverg

         sqs  = sqrt(s)
         si   = tridot(kone,vers)
         alam = sqs - kone(0) + si
         ro   = dot(p1 + p2 - kone, p1 + p2 - kone)

         q2min = max((m1+m2)**2,ro - sqs*alam)
         q2min = max((m1+m2)**2,ro - 2.d0*Emaxgamma*alam)

         pmodmin  = sqrt(emin*emin - m1*m1)
         bmin     = pmodmin/emin
c     q2mincut = 2.d0*m1*m1+2.d0*emin*emin*(1.d0-bmin*bmin*cos(zmax)) ! bug
c     q2mincut = 2.d0*m1*m1+2.d0*emin*emin*(1.d0+bmin*bmin*cos(zmax)) ! another bug!
         q2mincut = 0.d0
         q2min    = max(q2min,q2mincut,amassainvmin**2)

         q2max = ro - eps*2.d0*Emaxgamma*alam
! i.e.         q2max = ro - esoft*2.d0*alam !

***   for nphot = 1 and the photon is from IS, this should ensure
***   the discriminant below (in the second part of phsp) to be > 0

*****************
         if (q2max.le.q2min) then
!            print*,q2max,q2min,ro,alam
            ie   = 1
            phsp = 0.d0
            w    = 0.d0
            ice(2) = ice(2) + 1
            return
         endif

**************Q2 sampling *********************
         prob_q2    = 1.d0
         sommatutto = sum(prob_q2)
         prob_q2    = prob_q2/sommatutto
!         print*,'QMIN',q2min

         call sampleq2wR(q2max,q2min,ro,sqs,alam,m1,
     .        q2,wq2)

         w = w * wq2

*****************************************************************
         om = (ro-q2)/alam*0.5d0

         oph(klast)   = om
         qph(klast,:) = oph(klast)*vers

         kone  = kone  + qph(klast,:)
         pcoll = pcoll - qph(klast,:)
         Q     = p1 + p2 - kone

         prodomis = prodomis*om

         phsp = phsp *0.5d0/abs(Q(0) + om + si) * prodomis
      endif

      zm2    = dot(Q,Q)
      bboost = sqrt(1d0-zm2/Q(0)/Q(0))

      if ((zm2.lt.(m1+m2)**2.or.Q(0).lt.0.d0)) then
         ie = 1
         phsp = 0.d0
         w  = 0.d0
         ice(3) = ice(3) + 1
         return
      endif

**************** final state photons and Comoving Reference Frame
****  see appendix A of JHEP 06 (2015) 023 and Hto4l for the version here
c      s34k = dot(Q,Q)
c      if (nfs.gt.0) then
c         do k = 1,nphot
c            iepk = emissionpattern(k)
c            if (iepk.gt.2) then
c               call getrnd(csi2,2)
c               pfl = 0.d0
c               if (iepk.eq.3) then
c                  call collinear(pfl,csi2(1),csi2(2),p1,vers,wverg)
c               else
c                  call collinear(pfl,csi2(1),csi2(2),p2,vers,wverg)
c               endif
c               w = w * wvergc
c               emax = s34k-dot(Kfs,Kfs) - 4d0*m1*m1 -4d0*m1*Kfs(0)
c               emax = emax /(4.d0*m1+2.d0*dot(vers,Kfs))
c               call get_egammasoft(esoft,emax,eg,weg)
c               qph(k,:) = eg*vers
c               Kfs = Kfs + eg*vers
c               prodomfs = prodomfs*eg
c               w = w*weg
c            endif
c         enddo
c      endif
********************************************************
c      E3 = (sqrt(s34k+tridot(Kfs,Kfs)) - Kfs(0))*0.5d0
c      if (E3.lt.m1) then
c         ie = 1
c         w  = 0.d0
c         phsp = 0.d0
c         return
c      endif
c      b3 = sqrt(1.d0-m1*m1/E3/E3)
c      p3(0)   =  E3
c      p3(1:2) =  0d0
c      p3(3)   =  b3*E3
c      p4(0)   =  p3(0)
c      p4(1:3) = -p3(1:3)
c      s34 = dot(p3+p4,p3+p4)
c      phsp = phsp * b3 * prodomfs * s34/s34k *0.5d0
c      phsp = phsp/ (1.d0 + Kfs(0)/sqrt(s34))


!! I'M IN THE REFERENCE WHERE p1 and p2 ARE ALWAYS BACK TO BACK
!! check the notes for conventions and ideas
      qm2     = 4.d0*m1*m1
      VV      = 0.d0
      versarr = 0.d0
      yjac    = 1.d0
      if (nfs.gt.0) then
         ymin = eps !* sqrt((1.d0-bboost)/(1.d0+bboost)) ! without sqrt seems slightly better
         call get_yx(zm2,qm2,nfs,nphot,ymin,yap,xap,yjac,wxy,iexy)
         if (iexy.gt.0) then
            ie   = 1
            phsp = 0.d0
            w    = 0.d0
            return
         endif
         w  = w * wxy

******
         ood3mod =  1.d0/sqrt(tridot(dir3,dir3))
         dir3(0) =  sqrt(zm2)*0.5d0
         bb      =  sqrt(1.d0 - m1*m1/dir3(0)/dir3(0))
         dir3(1) =  dir3(0)*bb*dir3(1)*ood3mod
         dir3(2) =  dir3(0)*bb*dir3(2)*ood3mod
         dir3(3) =  dir3(0)*bb*dir3(3)*ood3mod
         dir4    = -dir3
         dir4(0) = -dir4(0)
******

         ksf = 0
         do k = 1,nphot
            iepk = emissionpattern(k)
            if (iepk.ge.3) then
               ksf = ksf + 1
               call getrnd(csi2,2)
               pfl = 0.d0
               if (iepk.eq.3) then
                  call collinear(pfl,csi2(1),csi2(2),dir3,vers,wverg)
               else
                  call collinear(pfl,csi2(1),csi2(2),dir4,vers,wverg)
               endif
               w  = w * wverg
               versarr(ksf,:) = xap(ksf)*vers
               VV             = VV + versarr(ksf,:) ! this is now V in the notes
            endif
         enddo
      endif

      oodensp = 1.d0 /(1.d0 + 0.25d0 * dot(VV,VV) + VV(0))
      sp      = zm2 * oodensp
      if (sp.lt.qm2) then
         ie   = 1
         phsp = 0.d0
         w    = 0.d0
         return
      endif
      sqspm   = sqrt(sp)*0.5d0
      versarr = versarr * sqspm

      Kfs      = 0.d0
      ksf      = 0
      if (nfs.gt.0) then
         do k = 1,nphot
            iepk = emissionpattern(k)
            if (iepk.ge.3) then
               ksf      =  ksf + 1
               qph(k,:) = versarr(ksf,:)
               Kfs      = Kfs + qph(k,:)
               prodomfs = prodomfs * qph(k,0)
            endif
         enddo
      endif

      E1    = sqspm
      b1    = sqrt( (1.d0-m1/E1)*(1.d0+m1/E1) )
      p1mod = E1 * b1
      p3(0) = E1
      p3(1) = p1mod*vx
      p3(2) = p1mod*vy
      p3(3) = p1mod*vz

      p4(0) =  p3(0)
      p4(1) = -p3(1)
      p4(2) = -p3(2)
      p4(3) = -p3(3)

      yjac  = yjac * (1.d0 + VV(0)) !

      phsp = phsp*b1*0.5d0*prodomfs*oodensp*oodensp
      phsp = phsp * sqspm**nfs * yjac

! this is Q in this frame - I boost back where Q is at rest and then in the lab!
      ptld = p3+p4+Kfs
      call new_boost(ptld,p3,p3,1)
      call new_boost(Q,p3,p3,-1)
      call new_boost(ptld,p4,p4,1)
      call new_boost(Q,p4,p4,-1)
      if (nfs.gt.0) then
         do k = 1,nphot
            iepk = emissionpattern(k)
            if (iepk.ge.3) then
               call new_boost(ptld,qph(k,:),qph(k,:),1)
               call new_boost(Q,qph(k,:),qph(k,:),-1)
               if (qph(k,0).lt.esoft) then
                  ie   = 1
                  phsp = 0.d0
                  w    = 0.d0
                  return
               endif
            endif
         enddo
      endif
*************************************************************
** recalculating kone
! not needed...
c     kone = 0.d0
c      do k = 1,nphot
c         kone = kone + qph(k,:)
c      enddo
**************************
c      print*,p3+p4+kone
c      stop

      if (iref.eq.4) call exchange_mom(p3,p4)

      phsp = phsp * duepigrechi*(0.5d0)**npart

***********************
!     "regulator"... I try only on FINAL STATE (active only for ee and mm...)
! this is not needed anymore with CRF techique!!
*******************

*******breaking down the product in the denominator
      iswitch    = 1
      if (ncharged.eq.2) iswitch = 0
      regulator2 = 1.d0
      if (fs.eq.'pi') iswitch = 0
      do k = 1,nphot
         regf(1,k) =     1d0 / dot(p1,qph(k,:))*p1(0)
         regf(2,k) =     1d0 / dot(p2,qph(k,:))*p2(0)
         regf(3,k) = iswitch / dot(p3,qph(k,:))*p3(0)
         regf(4,k) = iswitch / dot(p4,qph(k,:))*p4(0)
      enddo
      anum2 = 1.d0
      Q = p3+p4
      do k = 1,nphot
         if (k.ne.klast) then
            if (emissionpattern(k).le.2) then
               anum2 = anum2*regf(emissionpattern(k),k)
            else
               Q = Q + qph(k,:)
               anum2 = anum2*regf(emissionpattern(k),k)
            endif
         endif
      enddo
      if (klast.gt.0.and.klast.le.nphot) then
         ro    = dot(Q+qph(klast,:),Q+qph(klast,:))
         anum2 = anum2*regf(emissionpattern(klast),klast)
         anum2 = anum2*fregen(qph(klast,0),dot(Q,Q),s,ro,m1)
      endif

*** gemini optimized
!     Initialize the total sum
c         call cpu_time(strtm)
      den3 = 0.d0
! Loop over all 2**nphot combinations using 'i' as a bitmask
      do i = 0, 2**nphot - 1
         cis = 1.d0             ! Default value for cis12 (used if na=0)
         cfs = 1.d0             ! Product term for "Group 1"
         na = 0                 ! Counter for "Group 0" (bit = 0)
         nb = 0                 ! Counter for "Group 1" (bit = 1)
         Q  = p3 + p4           ! Initialize vector sum
         X  = p1 + p2
! Inner loop to partition items based on the bits of 'i'
         do k = 1, nphot
! Efficiently get the (k-1)-th bit of i
            ii = ibits(i, k-1, 1)
            select case (ii)
            case (0)            ! Item k is in "Group 0"
               na = na + 1
c     cis = cis * (regf(1,k) + regf(2,k))
            case (1)            ! Item k is in "Group 1"
               nb = nb + 1
               Q = Q + qph(k,:)
               cfs = cfs * (regf(3,k) + regf(4,k))
            end select
! Store the bit value (0 or 1) for this item
            epreg(k) = ii
         enddo
! Calculate the dot product of the summed vector Q
         q2 = dot(q, q)
! Calculate cis12 term
         if (na.gt.0) then
! "Group 0" is not empty. Use the optimized O(N) calculation.
            cis12_prod  = 1.d0
            cis12_sum_b = 0.d0
! Loop once over all photons to find those in "Group 0"
            do k = 1, nphot
               if (epreg(k).eq.0) then
!     Add to the product P = product(A_k)
                  cis12_prod = cis12_prod * (regf(1,k) + regf(2,k))
!     Add to the sum S_B = sum(B_k)
                  ro = dot(Q+qph(k,:),Q+qph(k,:))
                  cis12_sum_b=cis12_sum_b+fregen(qph(k,0),q2,s,ro,m1)
               endif
            enddo
! cis12 = (P * S_B) / na
            cis12 = (cis12_prod * cis12_sum_b) / dble(na)
         else
! "Group 0" is empty, use the default value
            cis12 = 1.d0
         endif
! Add the contribution from this combination to the total sum
         den3 = den3 + cis12 * cfs
      enddo
      regulator2 = 1.d0* ncharged**nphot * anum2/den3
*********************************
      w = w * regulator2
!-------------------------------------------------
      return
      end

******************************************
!    t and cascade parameterization      !
******************************************
      subroutine phasespace_t_channel(p1,p2,p3,p4,qph,nphot,m1,m2,
     .     esoft,cth,w,phsp,ie)
! derived from phasespaceStrong2020v2
      implicit double precision (a-h,m,o-z)
      parameter (imaxph = 40)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),Q(0:3),X(0:3),p2b(0:3)
      dimension dir3(0:3),dir4(0:3),ptmp(0:3),vers(0:3),p1b(0:3)
      dimension p1br(0:3),p2br(0:3),p3b(0:3),p4b(0:3),p3bp(0:3)
      dimension Qhot(0:3),cons(0:3)
      dimension p_prop(0:3),Qhat(0:3),PI_p(0:3),PI_q(0:3),q_3(0:3)
      dimension PI_pk(imaxph,0:3),PI_qk(imaxph,0:3),q_4(0:3)
      dimension qphp(imaxph,0:3),qphq(imaxph,0:3)
      double precision kone(0:3),pcoll(0:3),ptld(0:3),Kfs(0:3),xi(0:3)
      double precision vector(0:3),pt13(0:3),t13_val
      logical lcond,sol1,sol2,li
      double precision regf(4,nphot)
      character*2 fs
      common/finalstate/fs
      integer emissionpattern(nphot),epreg(nphot)
      integer empat(imaxph)
      real*16 p1q(0:3),q1q(0:3),p2q(0:3),q2q(0:3),qphqq(imaxph,0:3)
      integer*8 pow4(0:imaxph),j8,indp,indq
      integer pow2(0:imaxph),n3pr,n4pr,icut
      common/emissionpattern/empat
      parameter (pi = 3.1415926535897932384626433832795029d0)
      double precision qph(imaxph,0:3),oph(imaxph),wten(nphot)
      double precision csi(1),csi2(2),rnddummy,qbck(nphot,0:3)
      common/for_debug/pcoll,denphsp,dir3,dir4,br,bq,onm
      common/channelref/iref
      common/iwide/iwider,ntot
      common/regulators/ich,idummy,regulator1,regulator2,wcoll3,wcoll4
      common/radpattern/nph(4)
      common/idebugging/idebug
      common/idarkon/idarkon
      common/phspifirstpows/pow4,pow2,ifirst

      logical usev
      data ifirst /0/
      integer ice(10)
      common/counterv2/ic,ice
      data ic,ice/0,10*0/
      double precision lambda,norm0
      external lambda
      real strtm,endtm
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/massainv/amassainvmin,amassainvmax
      double precision prob_q2(20),lim2,lim1
      common/q2samplingprobabilities/prob_q2
      common/todistribute/alford
      common/denreg/den3
      dimension versarr(nphot,0:3),VV(0:3)
      dimension xap(nphot),yap(nphot)
      common/testq2/tq2
      data tq2/-20d0/
      common/checkt/tgen,wtgen,cthq,jacphsp,p1br,p3b,p3bb,denom,cthor
     >     ,phi,phiq,p3bbb,reg,wdir,wene,tmin,tmax
      double precision wdir(2),wene(2)
      double precision jacphsp,p3bb(0:3),p3bbb(0:3)
      common/counterevent/counterpx,badev
      integer counterpx,badev
      common/jacobtr/sqrt_jac
      double precision sqrt_jac
      logical schan,tchan
      double precision fact(0:4),vtmp(0:3)
      integer  idx3(imaxph), idx4(imaxph)
      integer klastc
      common/klastcm/klastc
      integer npri1,npri2
      integer ivarreg, ierrmis
      double precision pisr,pene,pumass,pq2mix,pcasc
      double precision optreg(10)
      double precision Jv(0:3),Qp(0:3)
      double precision vcur1,vcur2,vprev,vnew,va,vb,aL,v2
      double precision Qn,Emx,Eq,Estar
      integer nd1,nd2,ndone,nwarn
      save nwarn
      data nwarn /0/
      double precision tsd13,tsdE,tsm3,tsk(0:3)
      common/tmaxsafe/tsd13,tsdE,tsm3

#include "strong2020common.F"

      if (ifirst.eq.0) then
         ifirst = 1
         pow2(0) = 1
         pow4(0) = 1
         do k = 1,imaxph
            pow2(k) = pow2(k-1)*2
            pow4(k) = pow4(k-1)*4
         enddo
      endif

      call samp_setn(nphot)
      call samp_getopt(pisr,pene)
      call samp_getopt3(pumass,pq2mix,pcasc)
      w     = 1.d0

      iwider = 0
      ntot   = nphot

      qph = 0.d0
      qphp = 0.d0
      qphq = 0.d0
      nph = 0
      m12 = m1**2
      m22 = m2**2

      if (p1(0)+p2(0).lt.(m1+m2+nphot*esoft)) then
         phsp = 0.d0
         w    = 0.d0
         ie = 1
         return
      endif

      phsp  = 1.d0
      npart = nphot + 2
      nvar  = 3*nphot + 2

      ie    = 0
      duepigrechi = (2.d0*pi)**(-nvar)

      alford = -10d0

*****************
!! I put this outside in order to raise efficiency
!      call get_cos_fer(rnd(1),c,wcos)
!      cth = c
!      w   = w * wcos
c      c = cth
! mh, no, reputting it here!!
c$$$      call get_cos(fs,nphot,c,wcos)
c$$$      cth = c
c$$$      w   = w * wcos


!      print*,'beta',p1(3)/p1(0)/8.d0/pi*1d9
      cth = 1.d0

*
      if (nphot.eq.0) then
         call get_cos(fs,nphot,c,wcos)
         cth = c
         w   = w * wcos

         mass = p1(0)+p2(0)
         sqla = dsqrt(lambda(mass**2,m1**2,m2**2))
         phsp = phsp * sqla/8.d0/mass**2
         s = dsqrt(1.d0 - c**2)
         call getrnd(csi,1)
         call getphi(csi(1),phi,wph)
         w = w*wph
         sphi = sin(phi)
         cphi = cos(phi)
         p1mod = sqla/2.d0/mass
         p3(0) = dsqrt(p1mod**2 + m1**2)
         p3(1) = p1mod * sphi * s
         p3(2) = p1mod * cphi * s
         p3(3) = p1mod * c
         p4(0) = mass - p3(0)
         p4(1) = - p3(1)
         p4(2) = - p3(2)
         p4(3) = - p3(3)
         phsp = phsp * duepigrechi
         return
      endif
*******************
******************

      if (fs.eq.'gg') then
         print*,'this phase space should not be used for ''gg'''
         print*,'Stopping...'
         stop
      endif

* the following for ng >= 1
      ncharged = 4
!      ncharged = 2
      if (fs.eq.'pi') ncharged = 2

! cos(th) of electron SET TO 1, in the CRFs it is on the z axis
      sth  = sqrt(1.d0 - cth*cth)
c$$$      call getrnd(csi,1)
c$$$      call getphi(csi(1),phi,wph)
c$$$      w    = w*wph
      phi  = 0.d0               !Also phi=0 in the CRF, we recover rotation after going back to CRF
      sphi = sin(phi)
      cphi = cos(phi)

      call get_pattern(ncharged,nphot,emissionpattern)
      do k = 1,nphot
         nph(emissionpattern(k)) = nph(emissionpattern(k)) + 1
      enddo

      n1 = nph(1)
      n2 = nph(2)
      n3 = nph(3)
      n4 = nph(4)
      nis = n1 + n2
      nfs = n3 + n4

      ei = p1(0)+p2(0)
      s  = dot(p1+p2,p1+p2)

      vers    =  0.d0
      vers(0) =  1.d0
      pcoll   =  p1+p2
c      call getrnd(csi,1)
c      iref = 3
c      if (csi(1).gt.0.5d0) iref = 4
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      iref = 3  ! no need anymore for iref 3 or 4...??
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
c      w = w*wref
c      if (fs.eq.'pi') iref = 3

      if (iref.eq.3) then
         vx = sth*cphi
         vy = sth*sphi
         vz = cth
      else
         vx = -sth*cphi
         vy = -sth*sphi
         vz = -cth
      endif

      dir3(0) =  ei*0.5d0
      bb      =  sqrt(1.d0-m1*m1/dir3(0)/dir3(0))
      dir3(1) =  dir3(0)*bb*vx
      dir3(2) =  dir3(0)*bb*vy
      dir3(3) =  dir3(0)*bb*vz
      dir4    = -dir3
      dir4(0) =  dir3(0)

** PHOTONS GENERATION...
      pflatc  = 0.d0
      pflatc3 = 0.d0
      pflatc4 = 0.d0
      pflate  = 0.d0
      expgg = 0.92d0
      ibich = 1
      emaxgamma = (p1(0)+p2(0))*0.5d0

      xxx = lambda(s,0.d0,(m1+m2)**2)/s
      xxx = 0.5d0*sqrt(xxx)
      emaxgamma = xxx

c      eps  = 2.d0*esoft/sqs
      eps  = esoft/Emaxgamma

      do k = 1,nphot
         wen = 1.d0
         en  = esoft
         wten(k) = wen
         oph(k) = en
      enddo

      kgiag = -10*nphot ! this recovers the default
      klast = -10

      if (nis.gt.0) then
         call getrnd(csi,1)
         ndiff = nis*csi(1)+1
         i = 0
         do k = 1,nphot
            iepk = emissionpattern(k)
            if (iepk.le.2) then
               i = i + 1
               empat(i) = k
            endif
         enddo
         klast = empat(ndiff)
      endif
! if here i put klast = -10 I recover the original phase space
c      klast = -10

*** thi is in a common
      empat = 0
      empat(1:nphot) = emissionpattern
*****

**** phsp = dQ^2*d\Phi(P- > Q + K_initialstate)*d\Phi(Q-> p3 + p4 + K_finalstate)

**** initialization
      Q    = p1 + p2
      kone = 0.d0
      Kfs  = 0.d0
      prodomis = 1.d0
      prodomfs = 1.d0
      p1b     = p1
      p2b     = p2
      npri1 = 0
      npri2 = 0
****
*     * initial state photons
      schan = .false.
      tchan = .false.

      call getrnd(csi,1)
      probs = 1.d0
      probt = 1.d0-probs
      if(csi(1).le.probs) schan =.true.
      if(csi(1).ge.probs) tchan =.true.

      if(schan) then            !Sample the invariant mass of the FS system
         do k = 1,nphot
            iepk = emissionpattern(k)
            if (iepk.le.2) then
               IF (k.ne.klast) THEN
                  call getrnd(csi2,2)
                  pfl = pisr
                  if (iepk.eq.1) then
                     call collinear_nest(pfl,csi2(1),csi2(2),p1,p1b,
     .     npri1,vers,wverg)
                  else
                     call collinear_nest(pfl,csi2(1),csi2(2),p2,p2b,
     .     npri2,vers,wverg)
                  endif
                  w = w * wverg
                  call photon_energyv2(pflate,
     .                 emaxgamma,esoft,en,wen)
                  w = w * wen
                  oph(k) = en
                  prodomis  = prodomis*en

                  qph(k,:) = oph(k)*vers
                  pcoll = pcoll - qph(k,:)
                  kone = kone + qph(k,:)
                  if (iepk.eq.1) then
                     p1b = p1b  - qph(k,:)
                     npri1 = npri1+1
                  else
                     p2b = p2b - qph(k,:)
                     npri2 = npri2+1
                  endif
               ELSE
                  continue
               ENDIF
            endif
         enddo
         if (
     .        (dot(pcoll,pcoll).lt.(m1+m2)**2.or.pcoll(0).lt.0.d0)) then
            ie = 1
            phsp = 0.d0
            w  = 0.d0
            ice(1) = ice(1) + 1
            return
         endif
         if (klast.gt.0.and.klast.le.nphot) then
!     the first part of the phase space dQ^2*d\Phi(P- > Q + K_initialstate)
            iepk = emissionpattern(klast)
            call getrnd(csi2,2)
            pfl = pisr
            Qhot = p1 + p2 - kone
            if (iepk.eq.1) then
               call collinear_nest_last(pfl,csi2(1),csi2(2),p1,p1b,
     .     npri1,Qhot,vers,wverg)
            else
               call collinear_nest_last(pfl,csi2(1),csi2(2),p2,p2b,
     .     npri2,Qhot,vers,wverg)
            endif

            w = w * wverg

            sqs  = sqrt(s)
            si   = tridot(kone,vers)
            alam = sqs - kone(0) + si
            ro   = dot(p1 + p2 - kone, p1 + p2 - kone)

            q2min = max((m1+m2)**2,ro - sqs*alam)
            q2min = max((m1+m2)**2,ro - 2.d0*Emaxgamma*alam)

            pmodmin  = sqrt(emin*emin - m1*m1)
            bmin     = pmodmin/emin
            q2mincut = 0.d0

            q2min    = max(q2min,amassainvmin**2,q2mincut)

            q2max = ro - eps*2.d0*Emaxgamma*alam
!     i.e.         q2max = ro - esoft*2.d0*alam !


*****************
            if (q2max.le.q2min) then
!     print*,q2max,q2min,ro,alam
               ie   = 1
               phsp = 0.d0
               w    = 0.d0
               ice(2) = ice(2) + 1
               return
            endif

**************Q2 sampling *********************
            prob_q2    = 1.d0
            sommatutto = sum(prob_q2)
            prob_q2    = prob_q2/sommatutto
!     print*,'QMIN',q2min

            call sampleq2mix(q2max,q2min,ro,sqs,alam,m1,
     .           q2,wq2)

            w = w * wq2

*****************************************************************
            om = (ro-q2)/alam*0.5d0

            oph(klast)   = om
            qph(klast,:) = oph(klast)*vers

            kone  = kone  + qph(klast,:)
            pcoll = pcoll - qph(klast,:)
            Q     = p1 + p2 - kone

            prodomis = prodomis*om

            phsp = phsp *0.5d0/abs(Q(0) + om + si) * prodomis

            if (iepk.eq.1) then
               p1b = p1b  - qph(klast,:)
            else
               p2b = p2b - qph(klast,:)
            endif

         endif

      elseif(tchan) then        !All photons are sampled, none of the energies is integrated out in order to get the invariant mass
         do k = 1,nphot
            iepk = emissionpattern(k)
            if (iepk.le.2) then
               call getrnd(csi2,2)
               pfl = pisr
               if (iepk.eq.1) then
                  call collinear(pfl,csi2(1),csi2(2),p1,vers,wverg)
               else
                  call collinear(pfl,csi2(1),csi2(2),p2,vers,wverg)
               endif
               wdir(k)=wverg
               w = w * wverg
               call photon_energyv2(pflate,
     .              emaxgamma,esoft,en,wen)
               wene(k) = wen
               w = w * wen
               oph(k) = en
               prodomis  = prodomis*en

               qph(k,:) = oph(k)*vers
               pcoll = pcoll - qph(k,:)
               kone = kone + qph(k,:)
               if (iepk.eq.1) then
                  p1b = p1b  - qph(k,:)
               else
                  p2b = p2b - qph(k,:)
               endif
            ELSE
               continue
            ENDIF

         enddo
         phsp = phsp * prodomis
         Q     = p1 + p2 - kone
      endif

      zm2    = dot(Q,Q)
      bboost = sqrt(1d0-zm2/Q(0)/Q(0))

      if ((zm2.lt.(m1+m2)**2.or.Q(0).lt.0.d0)) then
         ie = 1
         phsp = 0.d0
         w  = 0.d0
         ice(3) = ice(3) + 1
         return
      endif

!     This from the first part of the phase space, dPhi(p1+p2->sum_i=1^nis K_i+PI_p+PI_q) being PI_p=p3+k_3, PI_q= p4+kq
      phsp = phsp * (2.d0*pi)**(-3*nis)*(0.5d0)**(+nis) * (2.d0*pi)**4


!     Now i want to use a cascade parameterization, starting from the RF where Q is at rest
!     I first get the P1+Sum_i k_i^1 (the dressed incoming electron) and Qhat in this RF (at rest)
      call new_boost(Q,p1b,p1br,1)
      call new_boost(Q,Q,Qhat,1)

!     Evaluate esoft boosted
      Qabs   = dsqrt(tridot(Q,Q))
      esoftb = esoft*dsqrt(zm2)/(Q(0)+Qabs)

!     Now i sample the invariant mass of the two dressed outgoing momenta PI_3 and PI_4 following a propagator like structure, M_X^2 \propto 1/(M_X^2-ame^2)

      modQ = dsqrt(tridot(Q,Q))
      epscutb =  2.d0*esoft*(Q(0)-modQ)/zm2

      if(epscutb.ge.1.d0) then
         ie = 1
         phsp = 0.d0
         w  = 0.d0
         return
      endif

      m3kmin2 = m12*((1.d0-epscutb)**(-n3))
      m4kmin2 = m22*((1.d0-epscutb)**(-n4))

      if(n3.eq.0) then
         m3k2 = m12
      else
!     Sample the invariant mass squared m3k2

         m3kmax2 = (dsqrt(zm2)-dsqrt(m22))**2
         call sample_m2(m3kmin2, m3kmax2,m12, m3k2, wm2)
         w = w *wm2*(2.d0*pi)**3 !Here i multiply by 2pi^3 due to \int d M^2
      endif

      if(n4.eq.0) then
         m4k2 = m22
      else
!     Sample the invariant mass squared m4k2
         m4kmax2 = (dsqrt(zm2)-dsqrt(m3k2))**2
         call sample_m2(m4kmin2, m4kmax2, m22,m4k2, wm2)
         w = w *wm2*(2.d0*pi)**3    !Here i multiply by 2pi^3 due to \int d M^2
      endif

      m3k = dsqrt(m3k2)
      m4k = dsqrt(m4k2)

      if(m3k+m4k.ge.dsqrt(zm2)) then
         ie = 1
         phsp = 0.d0
         w    = 0.d0
         return
      endif

!     I set first the PI_3 in this frame (in order to sample cos as 1/t)
      modp3 = dsqrt(lambda(zm2,m3k2,m4k2))/2.d0/dsqrt(zm2)
      Ep3   = dsqrt(modp3**2+m3k2)
      PI_p(0) = Ep3
      PI_p(1) = 0.d0
      PI_p(2) = 0.d0
      PI_p(3) = modp3

      pfl = 0.1d0
c     t_max "safe"
      tsk = p1 - p1b            !K_1 sum of photon momenta on leg 1
      d1  = -2.d0*dot(p1,tsk) + dot(tsk,tsk) ! Mass difference w.r.t me^2 on leg 1
      tsk = p2 - p2b            !K_2 sum of photon momenta on leg 2
      d2  = -2.d0*dot(p2,tsk) + dot(tsk,tsk) ! Mass difference w.r.t me^2 on leg 2
      d3  = m3k2 - m12          ! Mass difference w.r.t me^2 on leg 3
      d4  = m4k2 - m22          ! Mass difference w.r.t me^2 on leg 4
      tsd13 = d1 - d3           ! Mass difference m1^2-m3^2
      tsdE  = (d1 - d2 - d3 + d4)/(2.d0*dsqrt(zm2)) !E1-E3 = (m1^2-m2^2-m3^2+m4^2)/(2*sqrt(Q^2))
      tsm3  = m3k2              ! Mass of the dressed p3 leg
      call get_cos_t(pfl,p1br,PI_p,cth,wcos,1,icut) !I sample everything as 1/(P1-P3)^2 (namely t propagator)


      tgen = (dot(p1br,p1br)+dot(PI_p,PI_p)-2.d0*p1br(0)*PI_p(0)
     >     +2.d0*dsqrt(tridot(p1br,p1br)*tridot(PI_p,PI_p))*cth)
!      tmin = (dot(p1br,p1br)+dot(PI_p,PI_p)-2.d0*p1br(0)*PI_p(0)
!     >     +2.d0*dsqrt(tridot(p1br,p1br)*tridot(PI_p,PI_p)))
!      tmax = (dot(p1br,p1br)+dot(PI_p,PI_p)-2.d0*p1br(0)*PI_p(0)
!     >     -2.d0*dsqrt(tridot(p1br,p1br)*tridot(PI_p,PI_p)))

      wtgen = wcos
      if (icut.gt.0) then
         w = 0.d0
         phsp = 0.d0
         ie = 1
         return
      endif

      w = w*wcos
      call getrnd(csi,1)
      call getphi(csi(1),phi,wph)
      w = w*wph


      call dLips_2(Qhat,cth,phi,PI_p,m3k,PI_q,m4k,phsp_2_34_q,icut)
      if (icut.gt.0) then
         w = 0.d0
         phsp = 0.d0
         ie = 1
         return
      endif
      phsp = phsp * phsp_2_34_q

      if(n3.eq.0) p3 = PI_p
      if(n4.eq.0) p4 = PI_q

!     At this point i have to do a cascade parameterization of every charghed leg
      PI_pk(1,:) = PI_p


      do i=1,n3

         if(i.eq.n3) then
            m3k2 = m12
         else
!     Sample invariant mass m3k, m3k_min = m1 ,m3k_max = dsqrt(dot(PI_pk(i,:),PIpqk(i,:))
            m3kmax2 = dot(PI_pk(i,:),PI_pk(i,:))
            m3kmin2 = m12*((1.d0-epscutb)**(-n3+i))
            call sample_m2(m3kmin2, m3kmax2, m12,m3k2, wm2)
            w = w * wm2*(2.d0*pi)**3
         endif
         m3k = dsqrt(m3k2)

         beta = dsqrt(1.d0-dot(PI_pk(i,:),PI_pk(i,:))/PI_pk(i,0)**2)
         pfl  = pcasc
         mq2 = dot(PI_pk(i,:),PI_pk(i,:))
         u    = mq2 - m3k2      ! m3k2 = massa^2 del residuo di questo passo
         r    = mq2/u
         modq = dsqrt(tridot(PI_pk(i,:),PI_pk(i,:)))
         cmin = (2.d0*r*esoftb - PI_pk(i,0))/modq
         call get_cos_coll(pfl,cmin,beta,cth,wcos,icut)

         if(icut.eq.1) then
            w = 0.d0
            phsp = 0.d0
            ie = 1
            return
         endif


         call getrnd(csi,1)
         call getphi(csi(1),phi,wph)
         w = w *wcos*wph

         call dLips_2(PI_pk(i,:),cth,phi,q_3,0.d0,PI_pk(i+1,:)
     >        ,m3k,phsp_2,icut)

         if (icut.gt.0) then
!            print*,'errore phsp',m3k
            w = 0.d0
            phsp = 0.d0
            ie = 1
            return
         endif

         phsp = phsp * phsp_2
         qphp(i,:) = q_3

         if(i.eq.n3) p3 = PI_pk(i+1,:)
      enddo

!     At this point i have to do a cascade parameterization of every charghed leg
      PI_qk(1,:) = PI_q
      do i=1,n4

         if(i.eq.n4) then
            m4k2= m22
         else
!     Sample invariant mass m4k , m4k_min = me,m4k_max = dsqrt(dot(PI_qk(i,:),PI_qk(i,:))
            m4kmax2 = dot(PI_qk(i,:),PI_qk(i,:))
            m4kmin2 = m22*((1.d0-epscutb)**(-n4+i))
            call sample_m2(m4kmin2, m4kmax2,m22, m4k2, wm2)
            w = w * wm2*(2.d0*pi)**3
         endif
         m4k = dsqrt(m4k2)


         beta = dsqrt(1.d0-dot(PI_qk(i,:),PI_qk(i,:))/PI_qk(i,0)**2)
         pfl  = pcasc
         mq2 = dot(PI_qk(i,:),PI_qk(i,:))
         u    = mq2 - m4k2      ! m3k2 = massa^2 del residuo di questo passo
         r    = mq2/u
         modq = dsqrt(tridot(PI_qk(i,:),PI_qk(i,:)))
         cmin = (2.d0*r*esoftb - PI_qk(i,0))/modq

         call get_cos_coll(pfl,cmin,beta,cth,wcos,icut)

         if(icut.eq.1) then
            w = 0.d0
            phsp = 0.d0
            ie = 1
            return
         endif


         call getrnd(csi,1)
         call getphi(csi(1),phi,wph)
         w = w *wcos*wph

         call dLips_2(PI_qk(i,:),cth,phi,q_4,0.d0,PI_qk(i+1,:)
     >        ,m4k,phsp_2,icut)
         if (icut.gt.0) then
            w = 0.d0
            phsp = 0.d0
            ie = 1
            return
         endif

         phsp = phsp * phsp_2
         qphq(i,:) = q_4

         if(i.eq.n4) p4 = PI_qk(i+1,:)
      enddo


!      print*,'passo'
      call loadrot(-1,p1br)
      call rotafterload(p3,p3)
      call rotafterload(p4,p4)
      do i=1,n3
         call rotafterload(qphp(i,:),qphp(i,:))
      enddo
      do i=1,n4
         call rotafterload(qphq(i,:),qphq(i,:))
      enddo


!     LOOKS EASY, IT MIGHT NOT BE



!     Everything is where Q Is at rest, going back to the lab
      call new_boost(Q,p3,p3,-1)
      call new_boost(Q,p4,p4,-1)
      do i=1,n3
         call new_boost(Q,qphp(i,:),qphp(i,:),-1)
      enddo
      do i=1,n4
         call new_boost(Q,qphq(i,:),qphq(i,:),-1)
      enddo

!     Riempio la matrice qph partendo dalle due matrici

      indp = 1
      indq = 1
      do i=1,nphot
         val = emissionpattern(i)
         if(val.eq.3) then
            qph(i,:)=qphp(indp,:)
            indp=indp+1
         elseif(val.eq.4) then
            qph(i,:)=qphq(indq,:)
            indq=indq+1
         endif
      enddo


      do k = 1,nphot
         if (qph(k,0).lt.esoft) then
            ie   = 1
            phsp = 0.d0
            w    = 0.d0
            return
         endif
      enddo

*******Regulator (for 1gamma this is exactly the standard one)

      iswitch = 1
      if (ncharged.eq.2) iswitch = 0
      if (fs.eq.'pi') iswitch = 0

      if(nphot.le.7) then
         call regulator_mis(p1,p2,p3,p4,qph,imaxph,nphot,
     >        emissionpattern,klast,m1,m2,esoft,phsp*w,regulator2,
     >        ierrmis)
      else
         call regulator_ordF(p1,p2,p3,p4,qph,imaxph,nphot,
     >        emissionpattern,klast,ncharged,iswitch,m1,regulator2)
      endif

!      call cuts(p3,p4,qph,icut,nphot)
      if(ierrmis.ne.0) then
         call regulator_ordF(p1,p2,p3,p4,qph,imaxph,nphot,
     >        emissionpattern,klast,ncharged,iswitch,m1,regulator2)
      endif

      regulator2 = regulator2*factorial(nphot)
      reg = regulator2
      w = w * regulator2

!-------------------------------------------------
      return
      end


c ====================================================================
c  Unordered regulator (fallback of regulator_mis).
c  Toy of a channel c=(sigma,a,j) = (1/|t|) * prod_k 1/(p_leg(k).k_k)
c                                    * fregen(last ISR photon j),
c  where leg(k) in {1,2 (ISR, incoming p1,p2), 3,4 (FSR, p3,p4)} is the
c  leg photon k is assigned to, t = (p3+K3-p1+K1)^2 (K1,K3 = sums of the
c  photons assigned to legs 1 and 3) and j is the last ISR photon.
c  The toy does not depend on the order of the photons on a leg, so the
c  sum over the n! labellings only gives a factor n!:
c     R_c = ncharged**n * T_c / S ,  S = sum_a (1/nis(a)) sum_j T(a,j)
c  (for nis(a)=0 there is no j and no fregen).  With the generation
c  weights alpha_c = 1/(n! ncharged**n nis(a)) one has
c     sum_c alpha_c R_c = 1   (partition of unity, any T>0)
c  and R <= ncharged**n * nis_max.   Returned: regulator2 = R/n!
c  (the caller multiplies by n!).
c  No internal propagators (no differences of nearly equal numbers).
c ====================================================================
      subroutine regulator_ordF(p1,p2,p3,p4,qph,ldq,nphot,
     >     ep,klast,ncharged,iswitch,m1,regulator2)
      implicit none
      integer ldq,nphot,klast,ncharged,iswitch
      integer ep(*)
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(ldq,0:3),m1
      real*8 regulator2
      real*8 dot,fregen
      external dot,fregen
      integer maxph,nm
      parameter (maxph=10,nm=2**maxph)
      integer n,nmask,k,mu,mask,low,rest,b,c,a1,a2,a3,a4,j,kl,l
      integer nis,mn(4),nisg
      real*8 kq(0:3,maxph),Kv(0:3,0:nm-1),Pp(0:3),Qq(0:3),Qk(0:3)
      real*8 pk(4,maxph),E(4,0:nm-1),tinv(0:nm-1),Fj(0:nm-1,maxph)
      real*8 Fs(0:nm-1),fact(0:maxph)
      real*8 s,num,den,term,q2,ro
      real*8 pkmin,tmin
      parameter (pkmin=1.d-60,tmin=1.d-30)

      n = nphot
      if (n.gt.maxph.or.n.lt.1) then
         regulator2 = 1.d0
         do k=2,n
            regulator2 = regulator2/dble(k)
         enddo
         return
      endif
      nmask = 2**n-1
      fact(0) = 1.d0
      do k=1,maxph
         fact(k) = fact(k-1)*k
      enddo
      do mu=0,3
         Qq(mu) = p1(mu)+p2(mu)
      enddo
      s = dot(Qq,Qq)
      do k=1,n
         do mu=0,3
            kq(mu,k) = qph(k,mu)
         enddo
         pk(1,k) = max(abs(dot(p1,kq(0,k))),pkmin)
         pk(2,k) = max(abs(dot(p2,kq(0,k))),pkmin)
         pk(3,k) = max(abs(dot(p3,kq(0,k))),pkmin)
         pk(4,k) = max(abs(dot(p4,kq(0,k))),pkmin)
      enddo
c     subset tables: K(mask), prod_k 1/(p_l.k), 1/|t|
      do mu=0,3
         Kv(mu,0) = 0.d0
         Pp(mu)   = p3(mu)-p1(mu)
      enddo
      tinv(0) = 1.d0/max(abs(dot(Pp,Pp)),tmin)
      do l=1,4
         E(l,0) = 1.d0
      enddo
      do mask=1,nmask
         low  = trailz(mask)+1
         rest = iand(mask,mask-1)
         do mu=0,3
            Kv(mu,mask) = Kv(mu,rest)+kq(mu,low)
            Pp(mu) = p3(mu)-p1(mu)+Kv(mu,mask)
         enddo
         tinv(mask) = 1.d0/max(abs(dot(Pp,Pp)),tmin)
         do l=1,4
            E(l,mask) = E(l,rest)/pk(l,low)
         enddo
      enddo
c     fregen of the last ISR photon j, for every set b of FS photons
c     Fs(b) = (1/nis) sum_{j in c} Fj(b,j),  c = ISR set = complement
      do b=0,nmask
         Fs(b) = 0.d0
         if (iswitch.eq.0.and.b.ne.0) cycle
         c = nmask-b
         if (c.eq.0) cycle
         do mu=0,3
            Qq(mu) = p3(mu)+p4(mu)+Kv(mu,b)
         enddo
         q2 = dot(Qq,Qq)
         do j=1,n
            if (btest(c,j-1)) then
               do mu=0,3
                  Qk(mu) = Qq(mu)+kq(mu,j)
               enddo
               ro = dot(Qk,Qk)
               Fj(b,j) = fregen(kq(0,j),q2,s,ro,m1)
               Fs(b) = Fs(b)+Fj(b,j)
            endif
         enddo
         Fs(b) = Fs(b)/dble(popcnt(c))
      enddo

c     ---------------- numerator: generated channel ----------------
      do l=1,4
         mn(l) = 0
      enddo
      nisg = 0
      do k=1,n
         l = ep(k)
         mn(l) = ibset(mn(l),k-1)
         if (l.le.2) nisg = nisg+1
      enddo
      kl = klast
      if (nisg.gt.0) then
         if (kl.lt.1.or.kl.gt.n) then
            kl = 0
         elseif (ep(kl).gt.2) then
            kl = 0
         endif
         if (kl.eq.0) then
            do k=1,n
               if (ep(k).le.2) kl = k
            enddo
         endif
      else
         kl = 0
      endif
      num = tinv(ior(mn(1),mn(3)))*E(1,mn(1))*E(2,mn(2))*E(3,mn(3))
     >     *E(4,mn(4))
      if (kl.gt.0) num = num*Fj(ior(mn(3),mn(4)),kl)

c     ---------------- denominator: all assignments ----------------
      den = 0.d0
      do b=0,nmask
         if (iswitch.eq.0.and.b.ne.0) cycle
         c   = nmask-b
         nis = popcnt(c)
         a3  = b
 10      continue
         a4 = b-a3
         a1 = c
 20      continue
         a2 = c-a1
         term = tinv(ior(a1,a3))*E(1,a1)*E(2,a2)*E(3,a3)*E(4,a4)
         if (nis.gt.0) term = term*Fs(b)
         den = den+term
         if (a1.ne.0) then
            a1 = iand(a1-1,c)
            goto 20
         endif
         if (a3.ne.0) then
            a3 = iand(a3-1,b)
            goto 10
         endif
      enddo

      if (.not.(den.gt.0.d0.and.num.gt.0.d0)) then
         regulator2 = 1.d0
         do k=2,n
            regulator2 = regulator2/dble(k)
         enddo
         return
      endif
c     R = ncharged**n * num/den ;  returned R/n!
      regulator2 = (dble(ncharged)**n)*num/(den*fact(n))
      end





      subroutine sample_m2(m2min, m2max, me2,m2, wm2)
      implicit none
      real*8 m2min, m2max, me2, umin, m2, wm2, r, u, umax, csi(1)
      real*8 pu,pq,pc,g
      call samp_getopt3(pu,pq,pc)
      call getrnd(csi,1)
      r    = csi(1)
      umin = m2min - me2
      umax = m2max - me2
!      print*,'umax,umin',umax,umin
      if (umax.le.umin) then
         m2 = m2min
         wm2 = 0.d0
         return
      endif
      if (pu.gt.0.d0) then
c        mixture: (1-pu) log-uniform + pu flat in u
         call getrnd(csi,1)
         if (csi(1).lt.pu) then
            call getrnd(csi,1)
            u = umin + (umax-umin)*csi(1)
         else
            u = umin*(umax/umin)**r
         endif
         g = (1.d0-pu)/(u*log(umax/umin)) + pu/(umax-umin)
         m2  = me2 + u
         wm2 = 1.d0/g
         return
      endif
      u   = umin*(umax/umin)**r
      m2  = me2 + u
      wm2 = u*log(umax/umin)

      end
**************************************
      function fregen(om,q2,s,ro,m)
! must be dimensionless
      implicit double precision (a-h,m,o-z)
      double precision an(20)
      common/samplingq2cmnwR/an,amro,gro
      double precision prob_q2(20),pr(20)
      common/q2samplingprobabilities/prob_q2
      character*2 fs
      common/finalstate/fs

      double precision mres(10),gres(10),gresee(10),mres2(10),gres2(10)
      double precision rescale(10)
      common/sampledresonances/mres,gres,mres2,gres2,gresee,pr,rescale,
     .     nres
      double precision vbar(10),vbar2(10)
      common/vvbars/vbar,vbar2
! it must reflect more or less the sampling function in sampleq2wR
      fregen = sqrt(1.d0-4.d0*m*m/q2) / q2 * rescale(1) ! GeV^-2

      if (nres.gt.0) then
         do k = 1,nres
            if (pr(k+1).gt.0.d0) then
               ooden  = 1.d0/denBW(q2,mres2(k),gres2(k))
               fregen = fregen + vbar2(k)*mres2(k)*ooden*rescale(k+1)  ! GeV^-2
            endif
         enddo
      endif
      fregen = fregen / (ro-q2) *om*sqrt(ro)*ro ! ciumbia!
      return
      end
*************************************
      subroutine sampleq2wR(q2max,q2min,ro,sqs,alam,m,q2,w)
      implicit double precision (a-h,m,o-z)
      double precision q2an1
      external q2an1
      integer iffpi
      character*10 what_ffpi
      common/ffpioption/iffpi,what_ffpi
      character*2 fs
      logical lcond
      common/finalstate/fs
      common/ialpharunning/iarun
      double precision prob_q2(20),pr(20)
      common/q2samplingprobabilities/prob_q2
      double precision csi2(2),csi(1)
      double precision an(20),anir(20),anbwq2(20),anbw(20)
      common/samplingq2cmnwRv2/an,anir,anbwq2,anbw,ifirst
      data an,ifirst/20*0.d0,0/

      integer ioffhvp ,inlovp
      common/offhadrVP_nlovp/ioffhvp,inlovp

      double complex ff

      common/warning_ffpi/iffpiwarning,iprintffpiwarn


      double precision mres(10),gres(10),xxx(10),gresee(10)
      double precision mres2(10),gres2(10)
      double precision rescale(10)
      common/sampledresonances/mres,gres,mres2,gres2,gresee,pr,rescale,
     .     nres
      double precision vbar(10),vbar2(10)
      common/vvbars/vbar,vbar2
      data vbar,vbar2/20*0.d0/
      data rescale/10*0.d0/
!      m_om  = 0.78248d0
!      g_om  = 0.00855d0
!      m_phi = 1.01947d0
!      g_phi = 0.00425d0
      data mres/
     .     0.76419892698171199d0, ! rho
     .     0.78278988240778891d0, ! omega
     .     1.0198676384707968d0,  ! phi
     .     3.0969197600196230d0,  ! J/Psi
     .     3.6861561280010915d0,  ! Psi(2S)
     .     9.4603013694067908d0,  ! Y
     .     10.023263041544904d0,  ! Y(2S)
     .     10.355200529202707d0,  ! Y(3S)
     .     -1.d0,
     .     -1.d0
     .     /
      data gres/
     .     0.149d0,  ! rho
     .     8.49d-3,  ! omega
     .     4.266d-3, ! phi
     .     92.9d-6,  ! J/Psi
     .     299.d-6,  ! Psi(2S)
     .     54.02d-6, ! Y
     .     31.98d-6, ! Y(2S)
     .     20.32d-6, ! Y(3S)
     .    -1.d0,
     .    -1.d0
     .     /
      data gresee/
     .     7.04d-6,  ! rho
     .     0.60D-6,  ! omega
     .     1.27D-6,  ! phi
     .     5.55D-6,  ! J/Psi
     .     2.36D-6,  ! Psi(2S)
     .     1.34D-6,  ! Y
     .     0.612D-6, ! Y(2S)
     .     0.443D-6, ! Y(3S)
     .    -1.d0,
     .    -1.d0
     .     /

****
*     if AK = 0
*     samples according sqrt(1-4*m*m/q2) / q2 / (ro - q2) + c*BW(q2)/(ro - q2)
*
*     if AK = 1
*     sqrt(1-4*m*m/q2) / q2 / (ro - q2)  --->
*     ---- > sqrt(1-4*m*m/q2) / q2 / (ro - q2)*[ 1+ (q2-q2min)^2/(ro -q2min)^2 ]
*     which adds AP vertex "feature"
****

      lcond = (fs.eq.'pp'.or.fs.eq.'pi'.or.fs.eq.'pr').and.iffpi.gt.0

      if (ifirst.eq.0) call q2res_setup(lcond)

** genero il primo canale come sqrt(1-a/q2)/q2
*     * ora combino il polo coulombiano e quello soffice. combino quelli
*     * che prima erano i primi due canali e genero secondo sqrt(1-a/q2)/q2/(ro-q2)

      nres = 8*iarun*(1-ioffhvp)

      if (lcond) then
         rescale(1) = 0.d0
         nres = 3
         nres = nres + 5*iarun*(1-ioffhvp) ! re-enabling all resonances for pions
      endif

      nc   = 1 + nres

      if (nres.gt.0) then
         do k = 1,nres
!     IR part
            anir(k) = log((ro - q2min)/(ro-q2max))
!     BW x q2 part
            call BWxQ2sampl(-1,q2max,q2min,mres(k),gres(k),anbwq2k,q2,w)
            anbwq2(k) = anbwq2k
!     "pure" BW part
            anbw(k) = atan((q2max - mres2(k))/gres(k)/mres(k))
            xxx(k)  = atan((q2min - mres2(k))/gres(k)/mres(k))
            anbw(k) = anbw(k) - xxx(k)
            anbw(k) = anbw(k)/gres(k)/mres(k)

            an(1+k) = anir(k) + anbwq2(k) + (ro-2.d0*mres2(k)) * anbw(k)

         enddo
      endif
      a     = 4.d0*m*m

      sqrro = sqrt(1.d0 - a/ro)
      sqrma = sqrt(1.d0 - a/q2max)
      sqrmi = sqrt(1.d0 - a/q2min)
!      an(1) =
!     .     + 2.d0*(ro-a)/ro/ro/sqrro*atanh(sqrma/sqrro)-2.d0/ro*sqrma
!      an(1) = an(1)
!     .     - 2.d0*(ro-a)/ro/ro/sqrro*atanh(sqrmi/sqrro)-2.d0/ro*sqrmi
! or
c      an(1) = sqrro*
c     .     log((sqrro+sqrma)*(sqrro-sqrmi)/(sqrro-sqrma)/(sqrro+sqrmi))
c     .     - 2.d0*(sqrma-sqrmi)
c      an(1) = an(1)/ro

      AK = 0.d0
      Z  = 1.d0/(ro-q2min)

      AA = 2d0*sqrro/ro * (1.d0 + AK)

      BB = AK*Z* (Z*(2.d0*ro + a) - 4d0)

      CC = 1.d0 + AK * Z*Z*q2min**2
      CC = -2.d0/ro*CC

      DD = -AK*Z*Z

      aLkma = funLk(sqrro,sqrma)
      aLkmi = funLk(sqrro,sqrmi)
      aL1ma = funLk(1.d0,sqrma)
      aL1mi = funLk(1.d0,sqrmi)

      an(1) = AA * aLkma + BB*aL1ma + CC*sqrma + DD*q2max*sqrma
      an(1) = an(1) - AA * aLkmi - BB*aL1mi - CC*sqrmi - DD*q2min*sqrmi
c     for AK=0 the same integral without the cancellation of the two
c     atanh (their arguments are 1-O(1e-10)): relative noise ~1e-5
c     on the weight otherwise
      if (AK.eq.0.d0) an(1) = q2an1(ro,q2min,q2max,a,ro-q2max)

c      test=fchg(q2max,ro,q2min,AK,Z,a)-fchg(q2min,ro,q2min,AK,Z,a)
c      print*,(an(1)-test)/an(1)

      an1w  = log(q2max/q2min) + log( (ro-q2min) / (ro-q2max) )
      ccc   = log((ro-q2min)/q2min)

      den = 0.d0
      do k = 1,nc
         if (k.eq.1) then
            pr(k) = an(k) * prob_q2(k)*rescale(k)
         else
            pr(k) = an(k) * prob_q2(k)*rescale(k)
     .           *vbar2(k-1)*mres2(k-1)/denBW(ro,mres2(k-1),gres2(k-1))
         endif
         den   = den + pr(k)
      enddo
      pr(1:nc) = pr(1:nc)/den

      call getrnd(csi,1)
      if (csi(1).lt.pr(1)) then
         irig = 1
         do while (irig.eq.1)
            call getrnd(csi,1)
            rrr = exp(an1w*csi(1) - ccc)
            q2 = ro * rrr / (1.d0 + rrr)

            sqr   = sqrt(1.d0-a/q2)
            ratio = sqr * (1.d0 + AK*Z*Z*(q2-q2min)**2)/(1.d0+AK)

            call getrnd(csi,1)
            if (csi(1).lt.ratio) irig = 0
         enddo
      else
         k = 0
         cumul = pr(1)
         do while (csi(1).gt.cumul)
            k = k + 1
            cumul = cumul + pr(1+k)
         enddo

         amax  = max(0.d0,ro-2.d0*mres2(k))
         pir   = anir(k)
         pbwq2 = anbwq2(k)
         pbw   = anbw(k)* amax
         antot = pir + pbwq2 + pbw
         pir   = pir / antot
         pbwq2 = pbwq2 / antot
         pbw   = pbw / antot

         istop = 0
         do while (istop.eq.0)
            call getrnd(csi,1)
            if (csi(1).lt.pir) then
               call getrnd(csi,1)
               q2 = ro - (ro-q2min)*exp(-anir(k) * csi(1))
            elseif (csi(1).lt.(pir+pbwq2)) then
               call BWxQ2sampl(-1,q2max,q2min,mres(k),gres(k),dull,q2,w)
               call BWxQ2sampl( 1,q2max,q2min,mres(k),gres(k),dull,q2,w)
            else
               call getrnd(csi,1)
               q2 = mres2(k)+gres(k)*mres(k)
     .              *tan(gres(k)*mres(k)*anbw(k)*csi(1)+xxx(k))
            endif
            if (amax.gt.0.d0) then
               istop = 1
            else
               ooden  = 1.d0/denBW(q2,mres2(k),gres2(k))
               fwrong = 1.d0/(ro - q2) + q2*ooden
               ftrue  = fwrong + (ro-2d0*mres2(k))*ooden
               call getrnd(csi,1)
               ratio = ftrue/fwrong
               if (csi(1).lt.ratio) istop = 1
            endif
         enddo
         sqr = sqrt(1.d0-a/q2)
      endif

      APnum = (1.d0 + AK*Z*Z*(q2-q2min)**2)
      w     = 1.d0/an(1) * pr(1) * sqr /q2 /(ro-q2) * APnum

      if (nres.gt.0) then
         do k = 1,nres
            if (pr(k+1).gt.0.d0) then
               ooden = 1.d0/denBW(q2,mres2(k),gres2(k))
               w = w + 1d0/an(1+k)*pr(1+k) * (
     .              1.d0 / (ro - q2) +
     .              ( q2 + ro - 2.d0*mres2(k) )*ooden
     .              )
            endif
         enddo
      endif
      w = 1.d0/w
      return
      end

c     ----------------------------------------------------------------
c     first-call set-up of the resonance tables used by sampleq2wR
c     (statements moved here unchanged from sampleq2wR, so that the
c     regulator can use the same tables before the first ISR event)
      subroutine q2res_setup(lcond)
      implicit double precision (a-h,m,o-z)
      logical lcond
      double precision an(20),anir(20),anbwq2(20),anbw(20)
      common/samplingq2cmnwRv2/an,anir,anbwq2,anbw,ifirst
      double complex ff
      common/warning_ffpi/iffpiwarning,iprintffpiwarn
      double precision mres(10),gres(10),gresee(10)
      double precision mres2(10),gres2(10),pr(20)
      double precision rescale(10)
      common/sampledresonances/mres,gres,mres2,gres2,gresee,pr,rescale,
     .     nres
      double precision vbar(10),vbar2(10)
      common/vvbars/vbar,vbar2

      if (ifirst.eq.0) then

         if (lcond) then
!     from ffpi_strong2020 in ffpi.F
! the default mass and width for the rho seems to be better...
c     mres(1) = 0.77456d0
c     gres(1) = 0.14832d0
            mres(2) = 1.8668d0
            mres(3) = 2.2645d0
            gres(2) = 0.30334d0
            gres(3) = 0.11327d0
         endif

         do k = 1,10
            mres2(k) = mres(k)*mres(k)
            gres2(k) = gres(k)*gres(k)
         enddo

         do k = 1,10
            rescale(k) = 1.d0
            if (k.gt.1) then
               if (gres(k-1).gt.0.d0) then
                  continue
               else
                  rescale(k) = 0.d0
               endif
            endif
         enddo

         alp = 1.d0/137.03599908d0
         do k = 1,10
            vbar(k)  = 0.d0
            if (mres(k).gt.0.d0) vbar(k) = 3.d0*gresee(k)/mres(k)/alp
            vbar2(k) = vbar(k) *vbar(k)
         enddo

         if (lcond) then
            iprintffpiwarn = 0
            call ffpi(mres2(1),ff,ff2)
            vbar2(1) = gres(1)/mres(1)*ff2
            call ffpi(mres2(2),ff,ff2)
            vbar2(2) = gres(2)/mres(2)*(0.0614d0)**2*ff2
            call ffpi(mres2(3),ff,ff2)
            vbar2(3) = gres(3)/mres(3)*(0.0047d0)**2*ff2
            do k = 4,8
               call ffpi(mres2(k),ff,ff2)
               vbar2(k) = 9d0*(gres(k)/mres(k)/alp)**2*ff2
            enddo
            iprintffpiwarn = 1
         endif

         ifirst = 1
      endif

      return
      end

c     number of resonance channels of sampleq2wR (0 = none: pure
c     sqrt(1-a/q2)/q2/(ro-q2) sampling), same rule as in sampleq2wR.
c     rs1 = weight factor of the first channel (rescale(1) there).
      integer function q2res_n(rs1)
      implicit none
      double precision rs1
      integer iffpi
      character*10 what_ffpi
      common/ffpioption/iffpi,what_ffpi
      character*2 fs
      common/finalstate/fs
      integer iarun
      common/ialpharunning/iarun
      integer ioffhvp,inlovp
      common/offhadrVP_nlovp/ioffhvp,inlovp
      double precision an(20),anir(20),anbwq2(20),anbw(20)
      integer ifirst
      common/samplingq2cmnwRv2/an,anir,anbwq2,anbw,ifirst
      logical lcond
      integer n
      lcond = (fs.eq.'pp'.or.fs.eq.'pi'.or.fs.eq.'pr').and.iffpi.gt.0
      n = 8*iarun*(1-ioffhvp)
      rs1 = 1.d0
      if (lcond) then
         rs1 = 0.d0
         n = 3+5*iarun*(1-ioffhvp)
      endif
      if (n.gt.0.and.ifirst.eq.0) call q2res_setup(lcond)
      q2res_n = n
      return
      end

c     1/pdf of the Q^2 sampling of sampleq2wR INCLUDING the resonance
c     channels (nres>0).  The pdf is
c        [ c1 f1(q2) + sum_k ck fk(q2) ] / [ c1 an1 + sum_k ck ank ]
c        f1 = sqrt(1-a4/q2)/q2/(ro-q2)
c        fk = 1/(ro-q2) + (q2+ro-2 Mk^2)/((q2-Mk^2)^2+Mk^2 Gk^2)
c        ck = prob_q2(1+k) rescale(1+k) vbar2(k) Mk^2/denBW(ro)
c     with an1, ank the integrals of f1, fk on [q2min,q2max]
c     (exactly the weight returned by sampleq2wR).
c     an1 is given by the caller, dmax = ro-q2max.
      subroutine q2res_mix(nres,rs1,q2max,q2min,ro,dmax,a4,q2,an1,
     >     wold)
      implicit none
      integer nres,k
      double precision rs1,q2max,q2min,ro,dmax,a4,q2,an1,wold
      double precision prob_q2(20)
      common/q2samplingprobabilities/prob_q2
      double precision mres(10),gres(10),gresee(10)
      double precision mres2(10),gres2(10),pr(20)
      double precision rescale(10)
      integer nresc
      common/sampledresonances/mres,gres,mres2,gres2,gresee,pr,rescale,
     .     nresc
      double precision vbar(10),vbar2(10)
      common/vvbars/vbar,vbar2
      double precision denBW
      external denBW
      double precision den,f,ck,gm,emin,emax,dat,anir,anbwq2,anbw,ank,
     >     p1k,pk
c     prob_q2 is set (uniform) by the generator before each sampling;
c     before the first ISR event it is not set yet: uniform
      p1k = prob_q2(1)
      if (p1k.le.0.d0) p1k = 1.d0
      den = an1*p1k*rs1
      f   = p1k*rs1*sqrt(1.d0-a4/q2)/q2/(ro-q2)
      anir = log((ro-q2min)/dmax)
      do k=1,nres
         pk = prob_q2(1+k)
         if (prob_q2(1).le.0.d0) pk = 1.d0
         ck = pk*rescale(1+k)*vbar2(k)*mres2(k)
     >        /denBW(ro,mres2(k),gres2(k))
         gm   = gres(k)*mres(k)
         emin = (q2min-mres2(k))/gm
         emax = (q2max-mres2(k))/gm
         dat  = atan(emax)-atan(emin)
         anbwq2 = mres(k)/gres(k)*dat
     >        +0.5d0*(log(emax*emax+1.d0)-log(emin*emin+1.d0))
         anbw = dat/gm
         ank  = anir+anbwq2+(ro-2.d0*mres2(k))*anbw
         den  = den+ank*ck
         if (ank*ck.gt.0.d0) f = f+ck*(1.d0/(ro-q2)
     >        +(q2+ro-2.d0*mres2(k))/denBW(q2,mres2(k),gres2(k)))
      enddo
      wold = den/f
      return
      end

c     q2w with the resonance channels when they are active
      real*8 function q2wres(q2max,q2min,ro,m,q2)
      implicit none
      real*8 q2max,q2min,ro,m,q2
      real*8 q2w,rs1,a,an1,wold,q2an1
      integer q2res_n,nres
      external q2w,q2res_n,q2an1
      nres = q2res_n(rs1)
      if (nres.le.0) then
         q2wres = q2w(q2max,q2min,ro,m,q2,0.d0)
         return
      endif
      a = 4.d0*m*m
      an1 = q2an1(ro,q2min,q2max,a,ro-q2max)
      call q2res_mix(nres,rs1,q2max,q2min,ro,ro-q2max,a,q2,an1,wold)
      q2wres = wold
      return
      end

**************************************************************************
      function funLk(k,u)
      implicit none
      double precision funLk,u,k
c      funLK = 0.5d0*log( (k+u) / (k-u) )
      funLK = atanh(u/k)
      return
      end
*********************************************************************
      function denBW(s,m2,g2)
      implicit none
      double precision denBW,s,m2,g2
      denBW = (s-m2)**2 + m2*g2
      return
      end
****************************************************
      subroutine BWxQ2sampl(imode,q2max,q2min,m,g,an,q2,w)
      implicit double precision (a-h,m,o-z)
      double precision csi(1)
!     from Horace, as described in AcerMC 3.5 paper, pag 32-34, hep-ph/0405247
!     It samples as q2 / ( (q2-m**2)**2 + m**2*g**2)

!     imode = -1, returns only the normalization
!     imode /= -1, actually sample

      common/BWxQ2samplingcmn/am2,amag,ooamag,aa,ooaa,emin,emax,F1min,
     .     F2min, d1,d2,ds

      if (imode.eq.-1) then
         am2    = m*m
         amag   = m*g
         ooamag = 1.d0/amag
         aa     = m/g           ! = am2/amag
         ooaa   = g/m           ! = 1.d0/aa

         emin   = (q2min - am2)*ooamag
         emax   = (q2max - am2)*ooamag

         F1min = aa    * atan(emin)
         F2min = 0.5d0 * log(emin*emin+1.d0)

         d1   = aa * atan(emax) - F1min
         d2   = 0.5d0 * log(emax*emax+1.d0) - F2min
         ds   = d1 + d2
         an   = ds
         return
      endif

      istop = 0
      do while (istop.eq.0)
         call getrnd(csi,1)
         if (csi(1).lt.d2/ds) then
            call getrnd(csi,1)  !! puttana eva!
            x =  d2*csi(1) + F2min
            e =  sqrt(exp(2.d0*x)-1.d0)
            istop = 1
         else
            call getrnd(csi,1)
            x = d1 * csi(1) + F1min
            e = tan(x*ooaa)
            if (e.lt.0.d0) then
               r = (aa+e)/aa
               call getrnd(csi,1)
               if (csi(1).ge.r) e = -e
               if ((e.lt.emax).and.(e.gt.emin)) istop = 1
            else
               istop = 1
            endif
         endif
      enddo
      q2 = amag * e + am2
      w  = ds * ((q2-am2)*(q2-am2) + amag*amag )/q2
      return
      end

      subroutine get_yx(s,qm2,n,ntot,ymin,y,x,yjac,w,ie)
! from Hto4l
      implicit double precision (a-h,o-z)
      double precision x(ntot),y(ntot)

!     last notes, 4/6/2015
      ie   = 0
      ymax = 1.d0 - qm2/s
      if (ymin.gt.ymax) then
         w    = 0.d0
         yjac = 0.d0
         x    = 0d0
         y    = 0d0
         ie = 1
         return
      endif
!      ymin = 1d-2
      w    = 1.d0
      yjac = 1.d0
      do k = 1,n
         call get_y(ymin,ymax,yn,wn)
         y(k) = yn
         w    = w * wn
      enddo

      sumy = sum(y(1:n))
      if (sumy.gt.ymax) then
         ie = 1
         w  = 0.d0
         return
      endif
      x    = y    / (1.d0 - sumy)
      yjac = 1.d0 / (1.d0 - sumy)**n

      return
      end
****************************************************
      subroutine get_y(ymin,ymax,y,w)
! From Hto4l
! inspired by AP vertex
      implicit double precision (a-h,o-z)
      double precision rnd(1)
      common/getycmn/a,an0,ifirst
      data ifirst /0/
      if (ifirst.eq.0) then
         a = 2.d0 - 2.d0*ymin +ymin*ymin
         a = a / ymin
         an0   = a*ymin
         ifirst = 0 ! always recalculate because ymin will change...
      endif

      anir = 2.d0 * log(ymax/ymin) - 2.d0 * (ymax-ymin)
     .     + 0.5d0 * (ymax*ymax - ymin*ymin)

      antot = an0 + anir

      ihit = 0
      do while(ihit.eq.0)
         call get_y_wrongAP(ymin,ymax,y,fwrong)
         fy = apfun(ymin,y)
         call getrnd(rnd,1)
         if (rnd(1).le.fy/fwrong) ihit = 1
      enddo

      w = antot/fy
      return
      end
****************************************************
      subroutine get_y_wrongAP(ymin,ymax,y,f)
! From Hto4l
      implicit double precision (a-h,o-z)
      double precision rnd(1)
      a     = 1.d0/ymin
      an0   = a*ymin

      anir  = log(ymax/ymin)
      antot = an0 + anir

      call getrnd(rnd,1)
      csiN = rnd(1) * antot
      if (csiN.le.an0) then
         y = csiN/a
         f = 2.d0*a
      else
         y = ymin * exp(csiN-an0)
         f = 2.d0/y
      endif
      return
      end
****************************************************
****************************************************
      function apfun(ymin,y)
! From Hto4l
      implicit double precision (a-h,o-z)
      common/apfuncmn/a,ifirst
      data ifirst /0/
      if (ifirst.eq.0) then
         a = 2.d0 - 2.d0*ymin +ymin*ymin
         a = a / ymin
         ifirst = 0  ! always recalculate because ymin will change...
      endif
      apfun = a
      if (y.lt.ymin) return
      apfun = 2.d0 - 2.d0*y + y*y
      apfun = apfun/y
      return
      end
****************************************************
***************************************************
      subroutine photon_energyv2(pflat,omax,omin,om,w)
      implicit double precision (a-h,o-z)
      real*8 rnd,csi(1),csib(1)
      character*2 fs
      common/finalstate/fs
      common/epssoft/eps

      double precision omin,anir,anorm,eps
      double precision phh,ylo,yl,yu,gxo,gxh,cs2(1),Lh

      integer ifirst
      data ifirst /0/

      common/ph_en_v2/anir,anorm,epsi,ifirst

      psing = 1.d0 - pflat

      if (ifirst.eq.0) then
        ifirst = 1
!        omin = eps*omax
        anir  = log(omax/omin)
        epsi  = omin/omax
        anorm = -2.d0*log(epsi)-1.5d0+2.d0*epsi-0.5d0*epsi**2
      endif

      call samp_getopt7(phh,ylo)
      if (fs.ne.'er') phh = 0.d0
      if (phh.gt.0.d0) then
c        mixture with a log-in-y (y=1-x) component: hard-photon end
         yl = max(ylo,epsi)
         yu = 1.d0-epsi
         Lh = log(yu/yl)
         call getrnd(cs2,1)
         if (cs2(1).lt.phh) then
            call getrnd(cs2,1)
            y = yl*(yu/yl)**cs2(1)
            x = 1.d0-y
            om = omax*x
         else
            call ap_vertexv2(y,x,epsi)
            om = omax*x
         endif
         gxo = 1.d0/anorm*(1d0 + y**2)/(1.d0-y)
         gxh = 0.d0
         if (y.ge.yl.and.y.le.yu) gxh = 1.d0/(y*Lh)
         w = omax/((1.d0-phh)*gxo+phh*gxh)
         return
      endif

      if (pflat.gt.0.d0) then
         call getrnd(csi,1)
      else
         csi(1) = 0.5
      endif

      if (fs.eq.'ee'.or.fs.eq.'mm'
     +     .or.fs.eq.'pp'.or.fs.eq.'pi'
     + 	   .or.fs.eq.'mr'.or.fs.eq.'pr') then
         if (csi(1).lt.psing) then
            call ap_vertexv2(y,x,epsi)
            om = omax*x
            wi = 1.d0/anorm*(1d0 + y**2)/(1.d0-y)
            w = omax*1.d0/(psing*wi + pflat/(omax-omin))
         else
            call getrnd(csi,1)
            om = (omax - omin)*csi(1) + omin
            x = om/omax
            y = 1.d0 - x
            wsing = 1.d0/anorm*(1+y**2)/(1.d0-y)
            w = 1.d0/(psing*wsing + pflat/(omax-omin))
         endif

      elseif (fs.eq.'gg') then
         print*,'SHOULD NOT GO HERE photon_energyv2! stopping...'
         stop
         a = expgg
         b = -a
         upb = 1.d0 + b
         an = 1.d0/upb*(omax - omin)**upb
         call getrnd(csi,1)
         call getrnd(csib,1)
         if (csi(1).lt.0.5d0) then
            om = omax - (omax-omin)*(1.d0-csib(1))**(1.d0/upb)
            wnf = anir*an*om*(omax-om)**a/(anir*om+an*(omax-om)**a)
            w = wnf  * 2.d0
         else
            om = omin*dexp(anir*csib(1))
            wnf = anir*an*om*(omax-om)**a/(anir*om+an*(omax-om)**a)
            w = wnf * 2.d0
         endif
      endif
      return
      end
***************************************************
      subroutine ap_vertexv2(x,omx,eps)
      implicit double precision (a-h,o-z)
*  x generation according to ap splitting function
*  (1+x^2)/(1-x), 0 <= x <= 1-eps
* added 15/10/2005, modified from babayaga, older releases by CMCC
      double precision r(2)

      integer ifirst
      data ifirst /0/
      save ifirst

      double precision alne
      save alne

      if (ifirst.eq.0) then
        ifirst = 1
        alne = dlog(eps)
      endif

      irigenera = 1
      do while(irigenera.eq.1)
         call getrnd(r,2)
         cx  = r(1)
         omx = dexp(cx*alne)
         x   = 1.d0 - omx
         rx  = r(2)*2.d0/omx
         px  = (1.d0 + x**2)/omx
         if (rx.lt.px) irigenera = 0
      enddo
      return
      end
***
**************************************************************************
      function fun_cos(c,fs)
      implicit none
      character*2 fs
      double precision fun_cos,c,c2,upc2
      double precision antot,an1,an2,fmax,fmin,cminh,cmaxh,an0
      integer ifirst
      common/paramsgetcos/antot,an1,an0,an2,fmax,fmin,cminh,cmaxh,ifirst

      if (c.le.cminh) then
         fun_cos = fmin
         return
      elseif (c.ge.cmaxh) then
         fun_cos = fmax
         return
      endif

      select case (fs)
      case ('ee')
!         c2 = c*c
!         upc2 = (1.d0+c)*(1.d0+c)
!         fun_cos = (1.d0+c2)/2.d0 + (4.d0+upc2)/(1.d0-c)/(1.d0-c)
!     .        - upc2/(1.d0 - c)
!     i.e.
         fun_cos = (c*c + 3d0)**2/(1.d0-c)**2*0.5d0
      case ('mm','mr')
         fun_cos = 1.d0 + c*c
      case ('pp','pi','pr')
         fun_cos = 1.d0 - c*c
      end select
      return
      end

*****************************************************
      subroutine get_cos_t(pflat, p1, p3, cost, w, igen,icut)
      implicit double precision (a-z)
      integer igen,icut,iter
      double precision p1(0:3), p3(0:3)
      double precision cost, w, log_ratio, d_val
      double precision ppow,tzero,Xs,Xd,Xv,den_v
      double precision ppow2,tzero2,Xs2,Xd2,g4
      double precision dot, tridot, pflat, g_tot, g1, g2
      external dot, tridot
      double precision E1, E3, p1_mag, p3_mag, m1_sq, m3_sq
      double precision A, B, B_prime, tmin, tmax, csi(2)

      double precision PI
      parameter (PI = 3.14159265358979323846d0)

      ! Variabili per la determinazione cinematica di C_bound
      double precision z1, sin_th1, y0, R_xz, c_bound

      ! Variabili per Importance Sampling su X in [-c_bound, c_bound]
      double precision Omega, phi0, arg_tan, T_tan
      double precision sqrt_jacob, arg_sin
      common/counterevent/counterpx,badev
      integer counterpx,badev,iagain
      common/jacobtr/sqrt_jacob
      double precision sqrt_cb_rem, I2, I3, I_tot, prob2, prob3
      double precision x0, z0, a_val,b_val,abs_a, w1_prime, w2_prime
      double precision w3_prime, w_sum, beta1, beta2, beta3, p_chan1
      double precision p_chan2, g_flat, g3, g_nonflat,abs_tmax,abs_tmin
      double precision denom_prop,sum_a_b,diff_a_b,sin_th3,denom_tan
      double precision A_phys,B_phys,sum_beta
      common/betai/beta1,beta2,beta3,c_bound
      common/channel/chi
      integer chi,info
      double precision n_ab,p_a,ratio,csi1(2)
      real*16 c_boundq,lim_valq,z0q,x0q,sum_a_bq,diff_a_bq,csiq(2),costq
      real*16 wq,g2q,tminq,tmaxq
      common/c13/cos13
      common/func/funcs
      common/omega/omega
      double precision tsd13,tsdE,tsm3
      common/tmaxsafe/tsd13,tsdE,tsm3


      chi = 0
      badev = 0
      icut  = 0
      call getrnd(csi, 2)

      E1     = p1(0)
      E3     = p3(0)
      p1_mag = dsqrt(tridot(p1, p1))
      p3_mag = dsqrt(tridot(p3, p3))
      m1_sq  = dot(p1, p1)
      m3_sq  = dot(p3, p3)

      c_bound = 1.d0

! 2. Limiti cinematici del canale t = A + B * cost
      tmin = m1_sq + m3_sq - 2.d0 * (E1 * E3 + p1_mag * p3_mag)
!      tmax = m1_sq * (1.d0 - (2.d0 * p3_mag) / (E1 + p1_mag))
!     >     + m3_sq * (1.d0 - (2.d0 * E1)     / (E3 + p3_mag))
c     t_max da t_min*t_max = (m1^2-m3^2)^2 + 4(E1-E3)(m3^2 E1-m1^2 E3),
c     con E1-E3 e m1^2-m3^2 dagli eccessi di massa (common/tmaxsafe/)
      tmax = (tsd13**2 + 4.d0*tsdE*(tsm3*tsdE - E3*tsd13)) /tmin

      abs_tmin = dabs(tmin)
      abs_tmax = dabs(tmax)

      diff_A_B = 0.5d0 * (abs_tmin * (1.d0 - c_bound) + abs_tmax *
     >     (1.d0 + c_bound))
      sum_A_B  = 0.5d0 * (abs_tmin * (1.d0 + c_bound) + abs_tmax *
     >     (1.d0 - c_bound))



      B_prime = 0.5d0 * (sum_A_B - diff_A_B)
      Omega    = dsqrt(diff_A_B * sum_A_B)

      sin_th3 = dsqrt (1.d0 - p3(3)**2/tridot(p3,p3))
      A_abs  = (diff_a_b+sum_a_b)*0.5d0
      B_phys = (sum_a_b-diff_a_b)*0.5d0/c_bound

      if(abs(sin_th3).eq.0.d0) then !If sin_th3=0 allora lo jacobiano di trasformazione fa 1
         log_ratio = dlog(diff_A_B / sum_A_B)
         call samp_getopt2(ppow,tzero)
         call samp_getopt2b(ppow2,tzero2)

         if (csi(1) .le. pflat) then
            cost = c_bound * (-1.d0 + 2.d0 * csi(2))
            arg_sin = c_bound**2 - cost**2
            if (arg_sin .le. 0.d0) then
               sqrt_jacob = 0.d0
            else
               sqrt_jacob = dsqrt(arg_sin)
            endif
         elseif (csi(1) .le. pflat+ppow) then
            Xs = 1.d0/(sum_A_B+tzero)
            Xd = 1.d0/(diff_A_B+tzero)
            Xv = Xs + csi(2)*(Xd-Xs)
            den_v = 1.d0/Xv - tzero
            cost = (den_v - 0.5d0*(sum_A_B+diff_A_B))/
     >           (0.5d0*(diff_A_B-sum_A_B))
            cost = max(-1.d0,min(1.d0,cost))
            arg_sin = c_bound**2 - cost**2
            if (arg_sin .le. 0.d0) then
               sqrt_jacob = 0.d0
            else
               sqrt_jacob = dsqrt(arg_sin)
            endif
         elseif (csi(1) .le. pflat+ppow+ppow2) then
            Xs = 1.d0/(sum_A_B+tzero2)
            Xd = 1.d0/(diff_A_B+tzero2)
            Xv = Xs + csi(2)*(Xd-Xs)
            den_v = 1.d0/Xv - tzero2
            cost = (den_v - 0.5d0*(sum_A_B+diff_A_B))/
     >           (0.5d0*(diff_A_B-sum_A_B))
            cost = max(-1.d0,min(1.d0,cost))
            arg_sin = c_bound**2 - cost**2
            if (arg_sin .le. 0.d0) then
               sqrt_jacob = 0.d0
            else
               sqrt_jacob = dsqrt(arg_sin)
            endif
         else
            D_val = sum_A_B * dexp(csi(2) * log_ratio)
            cost = -c_bound + 2.d0 * c_bound * (D_val - sum_A_B) /
     >           (diff_A_B - sum_A_B)
            if (abs(cost).gt.c_bound*(1.d0+1.d-12)) then
               icut = 1
               w    = 0.d0
               return
            endif
            cost = max(-c_bound,min(c_bound,cost))
            arg_sin = c_bound**2 - cost**2
            sqrt_jacob = dsqrt(arg_sin)

         endif
         g1 = 1.d0 / (2.d0 * c_bound)
         denom_prop = (0.5d0 / c_bound) * ( sum_A_B * (c_bound - cost) +
     >        diff_A_B * (c_bound + cost) )
         g2 = (diff_A_B - sum_A_B) / (2.d0 * c_bound * log_ratio
     >        *denom_prop)

         funcs = 1.d0/denom_prop


!     Densita' totale e peso Monte Carlo
         Xs = 1.d0/(sum_A_B+tzero)
         Xd = 1.d0/(diff_A_B+tzero)
         g3 = (sum_A_B-diff_A_B)/(2.d0*(Xd-Xs))
     >        /(denom_prop+tzero)**2
         Xs2 = 1.d0/(sum_A_B+tzero2)
         Xd2 = 1.d0/(diff_A_B+tzero2)
         g4 = (sum_A_B-diff_A_B)/(2.d0*(Xd2-Xs2))
     >        /(denom_prop+tzero2)**2
         g_tot = pflat * g1 + (1.d0 - pflat-ppow-ppow2) * g2
     >        + ppow*g3 + ppow2*g4
         w     = 1.d0 / g_tot
!         w = 0.d0
      else
!     1st version
         if (csi(1) .le. pflat) then
               cost = c_bound * (-1.d0 + 2.d0 * csi(2))
               arg_sin = c_bound**2 - cost**2
               sqrt_jacob = dsqrt(arg_sin)
               D_minus_cost = c_bound-cost
            else
               phi0 = datan(-dsqrt(sum_A_B / diff_A_B))
               arg_tan = phi0 + 0.5d0 * PI * csi(2)
               abs_A = 0.5d0 * (abs_tmin + abs_tmax)
               T_tan = (Omega * dtan(arg_tan) + B_prime) / abs_A

               cost       = c_bound * (2.d0 * T_tan)
     >              / (1.d0 + T_tan**2)
               sqrt_jacob = c_bound * (1.d0 - T_tan**2) /
     >              (1.d0 + T_tan**2)
            endif

            Z = (2.d0 * dsqrt(2.d0 * c_bound))/(diff_a_b*dsqrt(sum_a_b))

            g1 = 1.d0 / (2.d0 * c_bound)
            denom_prop = (0.5d0 / c_bound) * ( sum_A_B*(c_bound-cost) +
     >           diff_A_B * (c_bound + cost) )
            g2 = Omega / (PI * (denom_prop) * sqrt_jacob)
!            g2 = 1.d0 / (Z * (A_abs - B_phys * cost)**1.5d0 *
!     >           dsqrt(D_minus_cost))
!            print*,'g2,x',g2,cost

!            funcs = 1.d0/(denom_prop*sqrt_jacob)
!     print*,'funcs',funcs/g2,pi/omega,omega,dsqrt(sum_a_b*diff_a_b)

            g_tot = pflat * g1 + (1.d0 - pflat) * (g2)

            w     = 1.d0 / g_tot

         endif
      cos13 = cost

!     2nd version with multichannel, looks the same

!     3d version (newton rhapson)




      return
      end







      subroutine get_cos_coll(pfl,cmin,beta,cth,wcos,icut)
      implicit none
      double precision beta,cth,wcos,pfl,cmin
      integer icut
      double precision c0,r(2),a,L,gflat,glog,g
      double precision pc2,aF,LF,omb,gfw

c     niente punti sopra il taglio: scarta
      if (cmin.gt.1.d0) then
         icut = 1
         wcos = 0.d0
         return
      endif

      c0 = max(cmin,-1.d0)
      call getrnd(r,2)
      call samp_getopt5(pc2)

      a = 1.d0 + beta*c0                 ! 1+beta*c0 > 0
      L = log((1.d0+beta)/a)

      if (pc2.le.0.d0) then
         if (r(1).lt.pfl) then
c        canale piatto in [c0,1]
            cth = c0 + (1.d0-c0)*r(2)
         else
c        canale 1/(1+beta*c) in [c0,1]
            cth = (a*exp(r(2)*L) - 1.d0)/beta
         endif
         gflat = 1.d0/(1.d0-c0)
         glog  = beta/((1.d0+beta*cth)*L)
         g     = pfl*gflat + (1.d0-pfl)*glog
      else
c        third channel 1/(1-beta*c): photon along the boost axis
c        (u-channel / quasi-real Compton pole)
         omb = 1.d0 - beta
         aF  = 1.d0 - beta*c0
         LF  = log(aF/omb)
         if (r(1).lt.pfl) then
            cth = c0 + (1.d0-c0)*r(2)
         elseif (r(1).lt.pfl+pc2) then
            cth = (1.d0 - aF*exp(-r(2)*LF))/beta
         else
            cth = (a*exp(r(2)*L) - 1.d0)/beta
         endif
         cth   = max(c0,min(1.d0,cth))
         gflat = 1.d0/(1.d0-c0)
         glog  = beta/((1.d0+beta*cth)*L)
         gfw   = beta/((1.d0-beta*cth)*LF)
         g     = pfl*gflat + pc2*gfw + (1.d0-pfl-pc2)*glog
      endif

      wcos = 1.d0/g
      return
      end

      subroutine get_cos(fs,nph,c,w)
      implicit double precision (a-h,o-z)
      double precision rnd,csi(1),r(2)
      character*2 fs
      common/coseni/cmax,cmin
      common/enableifirst/ifrstenbld
      double precision anorm, fmax
      integer ifirst,nph
      common/paramsgetcos/antot,an1,an0,an2,fmax,fmin,cminh,cmaxh,ifirst
      common/rescaleminmax/rmin,rmax
      data rmin,rmax /1.d0,1.d0/
      data ifirst /0/

      ilarger = 0
      if (nph.gt.0) ilarger = 1

      cmaxh =  cmax
      cminh =  cmin
c      cmaxh = 0.3d0
c      cminh = -0.3d0

      select case (fs)
      case ('mm','mr')

         rmax = 0.1d0
         rmin = 0.10d0

         fmax  = 1.d0 + cmaxh**2
         fmax  = fmax * rmax
         fmin  = 1.d0 + cminh**2
         fmin  = fmin * rmin
         an1   = fmin * (1.d0 + cminh) * ilarger
         an2   = fmax * (1.d0 - cmaxh) * ilarger
         tetto = 1.d0 + max(cmaxh**2,cminh**2)
         an0   = (cmaxh-cminh) + 1.d0/3.d0*(cmaxh**3-cminh**3)

         antot = an0+an1+an2

         call getrnd(csi,1)
         csi(1) = csi(1) * antot
         if (csi(1).lt.an1) then
            call getrnd(csi,1)
            c = -1d0 + (1.d0+cminh)*csi(1)
         elseif (csi(1).gt.(an0+an1)) then
            call getrnd(csi,1)
            c = cmaxh + (1.d0 - cmaxh)*csi(1)
         else
            iagain = 1
            do while(iagain.eq.1)
               call getrnd(r,2)
               c  = (cmaxh-cminh)*r(1) + cminh
               f  = tetto*r(2)
               fc = (1.d0 + c*c)
               if (f.lt.fc) iagain = 0
            enddo
         endif
         w = antot / fun_cos(c,'mm')

      case ('pp','pi','pr')

         rmax  = 1.d0
         rmin  = 1.d0
         fmax  = 1.d0 - cmaxh**2
         fmax  = fmax * rmax
         fmin  = 1.d0 - cminh**2
         fmin  = fmin * rmin
         tetto = 1.d0
         an1   = fmin * (1.d0 + cminh) * ilarger
         an2   = fmax * (1.d0 - cmaxh) * ilarger
         an0   = cmaxh - cminh - 1.d0/3.d0*(cmaxh**3-cminh**3)

         antot = an0+an1+an2

         call getrnd(csi,1)
         csi(1) = csi(1)*antot
         if (csi(1).lt.an1) then
            call getrnd(csi,1)
            c = -1d0 + (1.d0+cminh)*csi(1)
         elseif (csi(1).gt.(an0+an1)) then
            call getrnd(csi,1)
            c = cmaxh + (1.d0 - cmaxh)*csi(1)
         else
            iagain = 1
            do while(iagain.eq.1)
               call getrnd(r,2)
               c  = (cmaxh-cminh)*r(1) + cminh
               f  = tetto*r(2)
               fc = (1.d0 - c*c)
               if (f.lt.fc) iagain = 0
            enddo
         endif
         w = antot / fun_cos(c,'pp')
      case ('ee')

         rmax = 0.1d0
         rmin = 0.5d0

         fmax  = (cmaxh*cmaxh + 3d0)**2/(1.d0-cmaxh)**2*0.5d0
         fmax  = fmax * rmax
         fmin  = (cminh*cminh + 3d0)**2/(1.d0-cminh)**2*0.5d0
         fmin  = fmin * rmin

         tetto = (max(cminh,cmaxh)**2 + 3d0)**2*0.5d0
         an1   = fmin * (1.d0 + cminh) * ilarger
         an2   = fmax * (1.d0 - cmaxh) * ilarger

         tmax = 1.d0 - cmaxh
         tmin = 1.d0 - cminh
         an0 = !31.d0/6.d0
     .        - 6*tmax + tmax*tmax - tmax**3/6.d0
     .        + 8.d0*(log(tmax) + 1.d0/tmax)
         an0 = an0
     .        ! - 31.d0/6.d0
     .        + 6*tmin - tmin*tmin + tmin**3/6.d0
     .        - 8.d0*(log(tmin) + 1.d0/tmin)

         antot = an0+an1+an2

c         print*,an1/antot,an0/antot,an2/antot

         call getrnd(csi,1)
         csi(1) = csi(1)*antot
         if (csi(1).lt.an1) then
            call getrnd(csi,1)
            c = -1d0 + (1.d0+cminh)*csi(1)
         elseif (csi(1).gt.(an0+an1)) then
            call getrnd(csi,1)
            c = cmaxh + (1.d0 - cmaxh)*csi(1)
         else
            iagain = 1
            do while(iagain.eq.1)
               call getrnd(r,2)
! as 1 / (1-c)**2
               c = ((cmaxh-cminh)*r(1)+(1.d0-cmaxh)*cminh)/
     >              (1.d0-cmaxh+(cmaxh-cminh)*r(1))

               ratio = fun_cos(c,'ee') * (1.d0-c)**2 / tetto

               if (r(2).lt.ratio) iagain = 0
            enddo
         endif
         w = antot / fun_cos(c,'ee')
      case default
         print*,'wrong fs in get_cos. Stopping!',fs
         stop
      end select

      return
      end

***************************************************************************
      !!======================================!!
      !! SAMPLING CHANNELS for e+e- -> X+X- g !!
      !!======================================!!










****************************************************************************

       subroutine dLips_2(Qlab,cth,phi,p1,m1,p2,m2,w,ierr)
************************************************************
!!    Phase space for Q(sqrt(Q2)) -> p1(m1) + p2(m2) decay
!!    Phase-space jacobian computed as
!!    dPhi_2 = 1/2  1/Pi  beta_1/ 8 Pi dcos(th) dphi
!!    input  | Q2: invariant mass squared
!!    output | p1: momentum of particle 1
!!           | m1: mass of particle 1
!!           | p2: momentum of particle 2
!!           | m2: mass of particle 2
!!           |  w: weight of the phase space

!!  Checks: The volume is identical to the analytic one for all masses.
      implicit none
      integer ierr
      real*8 Q2,p1,m1,p2,m2,w,QQ,Qlab(0:3)
      dimension p1(0:3),p2(0:3),QQ(0:3)
      integer i_no_decay
      common/nodecerr/i_no_decay

      real*8 modp2,modp1
      external dot
      real*8 dot,Q
      real*8 epsilon,condition
      real*8 cth,phi,sth
      real*8 lambda
      real*8 tridot
      external tridot
      external lambda
      real*8 pi
      pi=4d0*atan(1d0)
      condition=(m1+m2)**2
      if(ierr.gt.0) THEN
         w=0d0
         return
      endif
      Q2=dot(Qlab,Qlab)
      if(Q2.lt.(m1+m2)**2) then
            w=0d0
            ierr=1
            return
      endif

      Q=sqrt(Q2)
      QQ(0)=Q
      QQ(1)=0d0
      QQ(2)=0d0
      QQ(3)=0d0

      !! In the reference frame where q is AT REST
      !! First decay Q -> p1 + p2
      !! p1^2 = m1^2   on-shell
      !! p2^2 = m2^2   on-shell

      !! dPhi_2 = d^3 p1 d^3 p2 delta(Q-p1-p2) /((2pi)^3 2)^2

      p2(0)=(Q2+m2**2-m1**2)/(2d0*Q)
      modp2=sqrt(abs((p2(0)**2-m2**2)))
      p1(0)=(Q2-m2**2+m1**2)/(2d0*Q)
      modp1=(sqrt(abs(p1(0)**2-m1**2)))

      sth=sqrt(1d0-cth**2)

      !!! I have to apply a rotation
      p1(1)=sth*cos(phi)*modp1
      p1(2)=sth*sin(phi)*modp1
      p1(3)=cth*modp1


      p2(1)=-sth*cos(phi)*modp1
      p2(2)=-sth*sin(phi)*modp1
      p2(3)=-cth*modp1

!     Theta to be intended as trhe angle w.r.t. the \vec{Q}
      if(tridot(QLab,Qlab).ge.1d-14) then
         call loadrot(-1,qlab)
         call rotafterload(p1,p1)
         call rotafterload(p2,p2)
      endif

!     ! I compute the weight of the phase space
      w=sqrt(lambda(Q2,m1**2,m2**2))/Q2
      w=w*1d0/(2d0*((2d0*pi)**3 * 2d0)**2)

      !! I boost the momenta back to the lab frame
      call new_boost(Qlab,p1,p1,-1)
      call new_boost(Qlab,p2,p2,-1)


      return
      end



************************************************************************************
      !!===========================================!!
      !!   Sampling routines for e+e- -> gg e+e-   !!
      !!===========================================!!

      !! This routine samples cos(theta) as 1/(1-beta^2 cos^2(theta))
      !! input  | en: energy of the leg
      !!        | cmin cmax: max and min cos(theta)
      !!        | igen: 0 computes the weight, 1 generates variables
      !! output | cos: sampled cos(theta)
      !!        | wgt: the weight (1-b^2 cos^2)
      !!        | norm: int_cmin^cmax 1/(1-b^2 cos^2) dcos

      !! This routine samples the variable E (energy) as 1/E
      !! input  | emin,emax : min and max energy
      !!        | igen : =0 computes the weight from inputs, =1 generates variables
      !! output | en : sampled energy
      !!        | wgt : weight 1/(1/E)
      !!        | norm : int_emin^emax 1/E
*************************

      !! This routine samples the variable s (energy) as 1/s dimension GeV^2
      !! input  | emin,emax : min and max energy
      !!        | igen : =0 computes the weight from inputs, =1 generates variables
      !! output | en : sampled energy sqrd
      !!        | wgt : weight 1/(1/s)
      !!        | norm : int_emin^emax 1/s

**************************
      !!=========================!!
      !!  Breit-Wigner sampling  !!
      !!=========================!!
      !!  Q2 is generated according BW^2 = 1/[(Q2-M^2)^2 + (G M)^2]
      !!  input  |          M,G: mass and width of Breit-Wigner
      !!         | Q2min, Q2max: generation limits on Q2
      !!         |         igen: 0 normalisation, 1 generation
      !!  output |           Q2: virtuality
      !!         |            w: weight
      !!         |         norm: normalisation


      !!===============================!!
      !!  Massive Propagator sampling  !!
      !!===============================!!
      !!  Q2 is generated as 1/(s - Q2)
      !!  input  |            s: virtuality flowing into the propagator
      !!         | Q2min, Q2max: generation limits on Q2
      !!         |         igen: 0 normalisation, 1 generation
      !!  output |           Q2: virtuality
      !!         |            w: weight
      !!         |         norm: normalisation

      !! This routine samples cos(theta) as 1/(1-beta cos(theta))
      !! input  | en: energy of the leg
      !!        | cmin cmax: max and min cos(theta)
      !!        | igen: 0 computes the weight, 1 generates variables
      !! output | cos: sampled cos(theta)
      !!        | wgt: the weight (1-b cos)
      !!        | norm: int_cmin^cmax 1/(1-b cos) dcos
************************************************************************************

      !!=============================!!
      !!    MULTICHANNEL SAMPLING    !!
      !!=============================!!
      !! This routine implements the multichannel sampling,
      !! for an arbitrary N number of channels

      !! input  | xi    : random number [0,1]
      !!        | C(N)  : vector of N coefficients, relative C of each channel
      !!        | p1,p2 : initial state momenta
      !! output | p3(m3): final state electron
      !!        | p4(m4): final state positron
      !!        | q1,q2 : photons
      !!        | w     : sampled weight
      !!        | phsp  : phasepsace volume with flat jacobians


      !!=================================!!
      !!   i-th CHN for e+e- -> X+X- g   !!
      !!=================================!!

      !!==================================!!
      !!   i-th CHN for e+e- -> X+X- gg   !!
      !!==================================!!

********N_PHOT
      !!==================================!!
      !!   i-th CHN for e+e- -> X+X- (n)g !!
      !!==================================!!

**************SOFT COLLINEAR IS CHANNEL
        !! 2->4 phase space as diagram (A) of the notes
      !!      \/
      !!      *
      !! ----*----*~~~~~~~~
      !!          |
      !!          |
      !! ---------*~~~~~~~~

********************


*************FLAT
        !! 2->4 phase space as diagram (A) of the notes
      !!      \/
      !!      *
      !! ----*----*~~~~~~~~
      !!          |
      !!          |
      !! ---------*~~~~~~~~

********************


      !! 2->4 phase space as diagram (A) of the notes
      !!      \/
      !!      *
      !! ----*----*~~~~~~~~
      !!          |
      !!          |
      !! ---------*~~~~~~~~


      !! This routine samples cos(theta) as 1/(A-B(1-C cos(theta)))
      !! input  | en: energy of the leg
      !!        | cmin cmax: max and min cos(theta)
      !!        | igen: 0 computes the weight, 1 generates variables
      !! output | cos: sampled cos(theta)
      !!        | wgt: the weight (1-b cos)
      !!        | norm: int_cmin^cmax 1/(1-b cos) dcos



      !! this routines rotates the momentum p1
      !! by an angle phi on the plane x-y










********************

      subroutine collinear_nest(pfl,r1,r2,pb,ax,nprior,vers,w)
c     ISR photon direction: mixture of the standard sampling around the
c     beam direction and, if an earlier photon was emitted from the same
c     leg, of a collinear sampling around the recoil axis ax=p-sum(k_prev)
c     (direct sampling of the nested initial-state propagators).
      implicit double precision (a-h,o-z)
      dimension pb(0:3),ax(0:3),vers(0:3)
      real*8 r1,r2,cs(1)
      integer nprior
      common/parameters/ame,ammu,convfac,alpha,pi
      external tridot
      call samp_getopt8(pn)
      if (pn.le.0.d0.or.nprior.le.0) then
         call collinear(pfl,r1,r2,pb,vers,w)
         return
      endif
      axm = dsqrt(tridot(ax,ax))
      if (axm.le.0.d0) then
         call collinear(pfl,r1,r2,pb,vers,w)
         return
      endif
      b1  = dsqrt((1.d0-ame/pb(0))*(1.d0+ame/pb(0)))
      an  = dlog((1.d0+b1)/(1.d0-b1))/b1
c     recoil axis with non-positive energy: its "beta" may exceed 1,
c     use the beta of the external leg
      betl = b1
      if (ax(0).gt.0.d0) betl = min(axm/ax(0),b1)
      anl  = dlog((1.d0+betl)/(1.d0-betl))/betl
      call getrnd(cs,1)
      if (cs(1).lt.pn) then
         phph = 2.d0*pi*r1
         cth = (1.d0-(1.d0+betl)*dexp(-betl*anl*r2))/betl
         sth = dsqrt(dabs((1.d0+cth)*(1.d0-cth)))
         vers(0) = 1.d0
         vers(1) = sth*dsin(phph)
         vers(2) = sth*dcos(phph)
         vers(3) = cth
         call rot(-1,ax,vers,vers)
      else
         call collinear(pfl,r1,r2,pb,vers,wtmp)
      endif
      cthp = tridot(pb,vers)/(b1*pb(0))
      std  = (1.d0-pfl)/((1.d0-b1*cthp)*an)+0.5d0*pfl
      cthl = tridot(ax,vers)/axm
      dl   = 1.d0/((1.d0-betl*cthl)*anl)
      w    = 2.d0*pi/((1.d0-pn)*std+pn*dl)
      return
      end


c ====================================================================
c  Hot-spot channel of the last ISR photon (internal propagator)
c ====================================================================
c     The last ISR photon k (direction n, energy fixed by Q^2) is
c     emitted from the leg p after the earlier non-last photons of the
c     same leg (l = p - sum K_prev); the internal propagator is
c         D = (l-k)^2-m^2 = F(n) + r(n) Q^2 ,     F <= 0,
c     with  F*alam = -H0 + |H| cos(theta_H),  H = ro*l - V*L,
c     V = l^2-m^2 (<0), L = P - sum(all non-last ISR), ro = L^2, and
c     theta_H the angle from n* = H/|H|.  Hence |D| ~ a + (1-cos) with
c     a = (H0-|H|)/|H| = H^2/(|H|(H0+|H|)) :  the angular density
c     1/((a+1-cos) ln((2+a)/a)) around n* flattens |D|.
c     ok=.false. when the channel does not exist (V>=0, H not timelike).
      subroutine hot_axis(pb,ax,Lv,ok,Hv,aH)
      implicit none
      real*8 pb(0:3),ax(0:3),Lv(0:3),Hv(0:3),aH
      logical ok
      real*8 kq(0:3),hq(0:3),vq,roq,h2,hm,h0,lo(0:3),vo,am2
      integer mu
      ok = .false.
      aH = 1.d0
      do mu=0,3
         Hv(mu) = 0.d0
         kq(mu) = pb(mu)-ax(mu)
         lo(mu) = Lv(mu)-ax(mu)
      enddo
      vq = kq(0)**2-kq(1)**2-kq(2)**2-kq(3)**2
     >   -2.d0*(pb(0)*kq(0)-pb(1)*kq(1)-pb(2)*kq(2)-pb(3)*kq(3))
      roq = Lv(0)**2-Lv(1)**2-Lv(2)**2-Lv(3)**2
      if (.not.(vq.lt.0.d0.and.roq.gt.0.d0)) return
      do mu=0,3
         hq(mu) = roq*ax(mu)-vq*Lv(mu)
      enddo
      h0 = hq(0)
      hm = sqrt(hq(1)**2+hq(2)**2+hq(3)**2)
c     H^2 without cancellations: with l=ax, l'=L-l (recoil of the other
c     leg), V=l^2-m^2, V'=l'^2-m^2, ro=L^2 one has exactly
c        H^2 = ro*(ro*m^2 + V*V')
c     (equal beam masses), instead of (h0-hm)*(h0+hm)
      am2 = pb(0)**2-pb(1)**2-pb(2)**2-pb(3)**2
      vo  = lo(0)**2-lo(1)**2-lo(2)**2-lo(3)**2-am2
      h2  = roq*(roq*am2+vq*vo)
      if (.not.(h0.gt.0.d0.and.hm.gt.0.d0.and.h2.gt.0.d0)) return
      aH = h2/(hm*(h0+hm))
      aH = max(aH,1.d-13)
      Hv(0) = 1.d0
      do mu=1,3
         Hv(mu) = hq(mu)/hm
      enddo
      ok = .true.
      return
      end

c     angular density (w.r.t. cos) of the hot channel in direction kv
      real*8 function hot_dens(kv,Hv,aH)
      implicit none
      real*8 kv(0:3),Hv(0:3),aH
      real*8 kmod,uh
      kmod = sqrt(kv(1)**2+kv(2)**2+kv(3)**2)
      uh = 0.5d0*((kv(1)/kmod-Hv(1))**2+(kv(2)/kmod-Hv(2))**2
     >           +(kv(3)/kmod-Hv(3))**2)
      hot_dens = 1.d0/((aH+uh)*log((2.d0+aH)/aH))
      return
      end

c     direction of the LAST ISR photon: mixture of the standard
c     sampling (weight (1-pn)(1-ph)), of the nested one around l
c     (pn(1-ph)) and of the hot-spot channel (ph, only if it exists)
      subroutine collinear_nest_last(pfl,r1,r2,pb,ax,nprior,Bv,vers,w)
      implicit double precision (a-h,o-z)
      dimension pb(0:3),ax(0:3),vers(0:3),Bv(0:3),Hv(0:3)
      real*8 r1,r2,cs(1),hot_dens
      logical ok,lnest
      integer nprior
      common/parameters/ame,ammu,convfac,alpha,pi
      external tridot,hot_dens
      call samp_getopt8(pn)
      if (pn.le.0.d0.or.nprior.le.0) then
         call collinear(pfl,r1,r2,pb,vers,w)
         return
      endif
c     nested channel around the recoil axis l (beam beta if l0<=0)
c     and hot-spot channel around H
      axm = dsqrt(tridot(ax,ax))
      lnest = axm.gt.0.d0
      call samp_getopt9(phot)
      ok = .false.
      aH = 1.d0
      if (phot.gt.0.d0) call hot_axis(pb,ax,Bv,ok,Hv,aH)
      if (.not.lnest.and..not.ok) then
         call collinear(pfl,r1,r2,pb,vers,w)
         return
      endif
      ph = 0.d0
      if (ok) ph = phot
      b1  = dsqrt((1.d0-ame/pb(0))*(1.d0+ame/pb(0)))
      an  = dlog((1.d0+b1)/(1.d0-b1))/b1
      if (lnest) then
         pnn = pn*(1.d0-ph)
         pst = (1.d0-pn)*(1.d0-ph)
         betl = b1
         if (ax(0).gt.0.d0) betl = min(axm/ax(0),b1)
         anl  = dlog((1.d0+betl)/(1.d0-betl))/betl
      else
         pnn = 0.d0
         pst = 1.d0-ph
         betl = 0.d0
         anl  = 1.d0
      endif
      call getrnd(cs,1)
      if (cs(1).lt.pnn) then
         phph = 2.d0*pi*r1
         cth = (1.d0-(1.d0+betl)*dexp(-betl*anl*r2))/betl
         sth = dsqrt(dabs((1.d0+cth)*(1.d0-cth)))
         vers(0) = 1.d0
         vers(1) = sth*dsin(phph)
         vers(2) = sth*dcos(phph)
         vers(3) = cth
         call rot(-1,ax,vers,vers)
      elseif (cs(1).lt.pnn+ph) then
         phph = 2.d0*pi*r1
         ulog = dlog((2.d0+aH)/aH)
         uh   = aH*(dexp(r2*ulog)-1.d0)
         cth  = 1.d0-uh
         sth  = dsqrt(dabs(uh*(2.d0-uh)))
         vers(0) = 1.d0
         vers(1) = sth*dsin(phph)
         vers(2) = sth*dcos(phph)
         vers(3) = cth
         call rot(-1,Hv,vers,vers)
      else
         call collinear(pfl,r1,r2,pb,vers,wtmp)
      endif
      cthp = tridot(pb,vers)/(b1*pb(0))
      std  = (1.d0-pfl)/((1.d0-b1*cthp)*an)+0.5d0*pfl
      dens = pst*std
      if (lnest) then
         cthl = tridot(ax,vers)/axm
         dl   = 1.d0/((1.d0-betl*cthl)*anl)
         dens = dens+pnn*dl
      endif
      if (ok) dens = dens+ph*hot_dens(vers,Hv,aH)
      w    = 2.d0*pi/dens
      return
      end

c ====================================================================
c  Optimisation add-ons (formerly regulators_mis.f)
c ====================================================================
c     Exact multichannel (balance heuristic) regulator for
c     phasespace_t_channel, s-channel Q^2 sampling (probs = 1).
c
c     mis_J(...)   mirrors the generation chain of phasespace_t_channel and
c                  returns  J = phsp * w   (w WITHOUT regulator) that the
c                  generator would have for the photon-to-leg assignment
c                  leg(1:n), emission order = label order, last initial
c                  state photon klast, at the given final state momenta.
c                  J = 0 if the point is outside the support of that
c                  channel.   1/J is the exact pdf of the channel.
c
c     regulator_mis(...) = sum over relabellings (sigma), leg assignments
c                  (a) and klast choices (j):
c                    q_sym = 1/(n! 4^n) sum_{sigma,a} 1/nis sum_j 1/J
c                  and returns  R = (1/Jgen)/q_sym / n!   (the caller
c                  multiplies by n!).  With this the weight is M^2/q_sym:
c                  unbiased for any M^2 (q_sym is the true pdf).
c
c     Valid for ncharged=4, iswitch=1 (e+e- -> e+e- n gamma, t-channel
c     phase space with schan sampling).

      subroutine mis_J(n,kph,leg,klast,p1,p2,p3,p4,m1,m2,esoft,J)
      implicit none
      integer n,leg(*),klast
      real*8 kph(0:3,*),p1(0:3),p2(0:3),p3(0:3),p4(0:3),m1,m2,esoft,J
      real*8 pi,twopi
      parameter (pi=3.1415926535897932384626433832795029d0)
      parameter (twopi=2.d0*pi)
      real*8 dot,tridot
      external dot,tridot
      integer k,l,i,mu,nis,n3,n4,idx3(8),idx4(8)
      real*8 P(0:3),kall(0:3),kn(0:3),Q(0:3),p1b(0:3),vers(0:3)
      real*8 PIp(0:3),PIq(0:3),PIi(0:3),PIn(0:3)
      real*8 s,sqs,emaxg,epsi,anorm,b1,an
      real*8 phh,ylo,yl,yu,gxo,gxh
      real*8 pn,axl(0:3,8),pnl0,pnlm,betl,anl,cthl,dl,stdd
      integer nprl(8),jj
      real*8 wj,x,y,cth,pm,ek,om,si,alam,ro,q2,q2min,q2max,xl
      real*8 a4,sqrro,sqrma,sqrmi,an1,wq2,Q0,Qabs,zm2,sz,esoftb,epscutb
      real*8 m12,m22,m3k2,m4k2,m3kmin2,m3kmax2,m4kmin2,m4kmax2
      real*8 umin,umax,u,m3k,m4k,prodom
      real*8 E1,E3,p1m,p3m,m1sq,m3sq,tmin,tmax,dif,sum,lr,den,g1,g2,g
      real*8 aex,bex,p2bb(0:3),tmaxabs
      real*8 Kf3(0:3),Kf4(0:3),Kfn(0:3),Kfi(0:3),uk,opbc,ombc
      integer nl1,nl2
      external tmaxabs
      real*8 phsp2,wcos,mq2,EP,beta,modq,r,cmin,c0,aa,LL,gflat,glog
      real*8 omst,gam,Eq,c
      real*8 amassainvmin,amassainvmax
      common/massainv/amassainvmin,amassainvmax
      real*8 pfl
      parameter (pfl=0.1d0)
      real*8 c2pi3,cdl
      real*8 b1s,ans,esave,pa,pe,ppow,tzero,xs,xd,g3
      real*8 pu,pq,pc,ppow2,tzero2,g4,gm,xs2,xd2,wold
      real*8 pc2,omb,LF,gfw
      real*8 pqt,fr,q2lo,gq,q2w,q2an1,q2wres,rs1
      integer q2res_n,nrq
      external q2w,q2an1,q2wres,q2res_n
      real*8 phot,aH,hot_dens,Hv(0:3),Lhot(0:3),std0,pbl(0:3)
      logical okh
      external hot_dens
      real*8 rv(16)
      common/misrv/rv
      integer nisr_seen
      integer ifirst
      save b1s,ans,ifirst
      data ifirst /0/

      call samp_getopt(pa,pe)
      call samp_getopt3(pu,pq,pc)
      call samp_getopt5(pc2)
      call samp_getopt8(pn)
      call samp_getopt9(phot)
      call samp_getopt2b(ppow2,tzero2)
      c2pi3 = twopi**3
      cdl   = 1.d0/(2.d0*(c2pi3*2.d0)**2)
      J   = 0.d0
      rv = -1.d0
      nisr_seen = 0
      m12 = m1*m1
      m22 = m2*m2
      nis = 0
      n3  = 0
      n4  = 0
      prodom = 1.d0
      do mu=0,3
         P(mu)    = p1(mu)+p2(mu)
         kall(mu) = 0.d0
         kn(mu)   = 0.d0
         p1b(mu)  = p1(mu)
      enddo
      s = dot(P,P)
      sqs = sqrt(s)
      xl = (s-(m1+m2)**2)**2/s
      emaxg = 0.5d0*sqrt(xl)
      epsi  = esoft/emaxg
      anorm = -2.d0*log(epsi)-1.5d0+2.d0*epsi-0.5d0*epsi**2
      if (ifirst.eq.0) then
         ifirst = 1
         b1s = sqrt((1.d0-m1/p1(0))*(1.d0+m1/p1(0)))
         ans = 1.d0/b1s*log((1.d0+b1s)/(1.d0-b1s))
      endif
      b1 = b1s
      an = ans

      wj = twopi**4

c     L = P - sum of all non-last ISR photons (hot-spot channel)
      do mu=0,3
         Lhot(mu) = P(mu)
      enddo
      do jj=1,n
         if (leg(jj).le.2.and.jj.ne.klast) then
            do mu=0,3
               Lhot(mu) = Lhot(mu)-kph(mu,jj)
            enddo
         endif
      enddo
c     recoil axes for same-leg ISR photons (nested propagators)
      do k=1,n
         nprl(k) = 0
         if (leg(k).le.2) then
            do mu=0,3
               if (leg(k).eq.1) then
                  axl(mu,k) = p1(mu)
               else
                  axl(mu,k) = p2(mu)
               endif
            enddo
            do jj=1,n
               if (leg(jj).eq.leg(k).and.jj.ne.klast.and.jj.ne.k.and.
     >              (k.eq.klast.or.jj.lt.k)) then
                  nprl(k) = nprl(k)+1
                  do mu=0,3
                     axl(mu,k) = axl(mu,k)-kph(mu,jj)
                  enddo
               endif
            enddo
         endif
      enddo

      do k=1,n
         if (leg(k).le.2) then
            nis = nis+1
            do mu=0,3
               kall(mu) = kall(mu)+kph(mu,k)
            enddo
            if (k.ne.klast) then
               do mu=0,3
                  kn(mu) = kn(mu)+kph(mu,k)
               enddo
            endif
            if (leg(k).eq.1) then
               do mu=0,3
                  p1b(mu) = p1b(mu)-kph(mu,k)
               enddo
               pm = sqrt(tridot(p1,p1))
               cth = tridot(p1,kph(0,k))/pm/sqrt(tridot(kph(0,k),
     >              kph(0,k)))
            else
               pm = sqrt(tridot(p2,p2))
               cth = tridot(p2,kph(0,k))/pm/sqrt(tridot(kph(0,k),
     >              kph(0,k)))
            endif
            stdd = (1.d0-pa)/((1.d0-b1*cth)*an)+0.5d0*pa
            if (pn.gt.0.d0.and.nprl(k).gt.0) then
               pnl0 = axl(0,k)
               pnlm = sqrt(tridot(axl(0,k),axl(0,k)))
               if (pnlm.gt.0.d0) then
                  betl = b1
                  if (pnl0.gt.0.d0) betl = min(pnlm/pnl0,b1)
                  anl  = 1.d0/betl*log((1.d0+betl)/(1.d0-betl))
                  cthl = tridot(axl(0,k),kph(0,k))/pnlm/
     >                 sqrt(tridot(kph(0,k),kph(0,k)))
                  dl   = 1.d0/((1.d0-betl*cthl)*anl)
                  std0 = stdd
                  stdd = (1.d0-pn)*stdd+pn*dl
               endif
c              hot-spot channel: also when the recoil axis has l0<=0
               if (k.eq.klast.and.phot.gt.0.d0) then
                  if (leg(k).eq.1) then
                     pbl = p1
                  else
                     pbl = p2
                  endif
                  call hot_axis(pbl,axl(0,k),Lhot,okh,Hv,aH)
                  if (okh) stdd = (1.d0-phot)*stdd
     >                 +phot*hot_dens(kph(0,k),Hv,aH)
               endif
            endif
            wj = wj*twopi/stdd
            nisr_seen = nisr_seen+1
            if (nisr_seen.le.2) rv(nisr_seen) =
     .   -log((1.d0-b1*cth)/(1.d0+b1))/(b1*an)
            ek = kph(0,k)
            prodom = prodom*ek
            if (k.ne.klast) then
               x = ek/emaxg
               if (x.lt.epsi*(1.d0-1.d-15).or.x.gt.1.d0) return
               y = 1.d0-x
               call samp_getopt7(phh,ylo)
               gxo = (1.d0+y*y)/(anorm*x)
               if (phh.gt.0.d0) then
                  yl = max(ylo,epsi)
                  yu = 1.d0-epsi
                  gxh = 0.d0
                  if (y.ge.yl.and.y.le.yu) gxh = 1.d0/(y*log(yu/yl))
                  gxo = (1.d0-phh)*gxo+phh*gxh
               endif
               wj = wj*emaxg/gxo
            endif
         elseif (leg(k).eq.3) then
            n3 = n3+1
            idx3(n3) = k
         else
            n4 = n4+1
            idx4(n4) = k
         endif
      enddo

      if (nis.gt.0) then
         if (klast.lt.1.or.klast.gt.n) return
         if (leg(klast).gt.2) return
      endif
      wj = wj*twopi**(-3*nis)*0.5d0**nis

      do mu=0,3
         Q(mu) = P(mu)-kall(mu)
      enddo
      zm2 = dot(Q,Q)
      if (zm2.lt.(m1+m2)**2.or.Q(0).lt.0.d0) return

      if (nis.gt.0) then
         om = kph(0,klast)
         vers(0) = 1.d0
         do mu=1,3
            vers(mu) = kph(mu,klast)/om
         enddo
         si   = tridot(kn,vers)
         alam = sqs-kn(0)+si
         ro   = (P(0)-kn(0))**2-(P(1)-kn(1))**2-(P(2)-kn(2))**2
     >        -(P(3)-kn(3))**2
         q2   = zm2
         q2min = max((m1+m2)**2,ro-2.d0*emaxg*alam)
         q2min = max(q2min,amassainvmin**2,0.d0)
         q2max = ro-2.d0*esoft*alam
         if (q2max.le.q2min) return
         if (q2.lt.q2min.or.q2.gt.q2max) return
         a4 = 4.d0*m1*m1
         sqrro = sqrt(1.d0-a4/ro)
         sqrma = sqrt(1.d0-a4/q2max)
         sqrmi = sqrt(1.d0-a4/q2min)
         an1 = q2an1(ro,q2min,q2max,a4,2.d0*esoft*alam)
         wold = an1*q2*(ro-q2)/sqrt(1.d0-a4/q2)
c        resonance channels of the Q^2 sampling (running alpha)
         nrq = q2res_n(rs1)
         if (nrq.gt.0) call q2res_mix(nrq,rs1,q2max,q2min,ro,
     >        2.d0*esoft*alam,a4,q2,an1,wold)
         rv(3) = (2.d0*sqrro/ro*(atanh(sqrt(1.d0-a4/q2)/sqrro)
     .   -atanh(sqrmi/sqrro))-2.d0/ro*(sqrt(1.d0-a4/q2)-sqrmi))/an1
         call samp_getopt6(pqt,fr)
         q2lo = max(q2min,fr*ro)
         if (q2lo.ge.q2max*(1.d0-1.d-15)) pqt = 0.d0
         gq = (1.d0-pq-pqt)/wold
         if (pq.gt.0.d0) gq = gq+pq/(q2max-q2min)
         if (pqt.gt.0.d0.and.q2.ge.q2lo)
     >        gq = gq+pqt/q2wres(q2max,q2lo,ro,m1,q2)
         wq2 = 1.d0/gq
         wj  = wj*wq2*0.5d0/abs(Q(0)+om+si)*prodom
      endif

c     ---------------- final state ----------------
      Q0   = Q(0)
      Qabs = sqrt(tridot(Q,Q))
      sz   = sqrt(zm2)
      esoftb  = esoft*sz/(Q0+Qabs)
      epscutb = 2.d0*esoft*(Q0-Qabs)/zm2

      do mu=0,3
         PIp(mu) = p3(mu)
         PIq(mu) = p4(mu)
      enddo
      do mu=0,3
         Kf3(mu) = 0.d0
         Kf4(mu) = 0.d0
      enddo
      do i=1,n3
         do mu=0,3
            Kf3(mu) = Kf3(mu)+kph(mu,idx3(i))
         enddo
      enddo
      do i=1,n4
         do mu=0,3
            Kf4(mu) = Kf4(mu)+kph(mu,idx4(i))
         enddo
      enddo
      do mu=0,3
         PIp(mu) = PIp(mu)+Kf3(mu)
         PIq(mu) = PIq(mu)+Kf4(mu)
      enddo

      if (n3.eq.0) then
         m3k2 = m12
      else
         m3k2    = m12+2.d0*dot(p3,Kf3)+dot(Kf3,Kf3)
         m3kmin2 = m12*((1.d0-epscutb)**(-n3))
         m3kmax2 = (sz-sqrt(m22))**2
         umin = m3kmin2-m12
         umax = m3kmax2-m12
         u    = m3k2-m12
         if (umax.le.umin.or.u.lt.umin.or.u.gt.umax) return
         gm = (1.d0-pu)/(u*log(umax/umin))+pu/(umax-umin)
         wj = wj*c2pi3/gm
         rv(4) = log(u/umin)/log(umax/umin)
      endif
      if (n4.eq.0) then
         m4k2 = m22
      else
         m4k2    = m22+2.d0*dot(p4,Kf4)+dot(Kf4,Kf4)
         m4kmin2 = m22*((1.d0-epscutb)**(-n4))
         m4kmax2 = (sz-sqrt(m3k2))**2
         umin = m4kmin2-m22
         umax = m4kmax2-m22
         u    = m4k2-m22
         if (umax.le.umin.or.u.lt.umin.or.u.gt.umax) return
         gm = (1.d0-pu)/(u*log(umax/umin))+pu/(umax-umin)
         wj = wj*c2pi3/gm
         rv(5) = log(u/umin)/log(umax/umin)
      endif
      m3k = sqrt(m3k2)
      m4k = sqrt(m4k2)
      if (m3k+m4k.ge.sz) return

c     t-channel angle between p1b and PI_p in the Q rest frame
      E1   = dot(p1b,Q)/sz
      E3   = dot(PIp,Q)/sz
      m1sq = dot(p1b,p1b)
      m3sq = m3k2
      p1m  = sqrt(max(E1*E1-m1sq,0.d0))
      p3m  = sqrt(max(E3*E3-m3sq,0.d0))
      if (p1m.le.0.d0.or.p3m.le.0.d0) return
      cth = (E1*E3-dot(p1b,PIp))/(p1m*p3m)
      cth = max(-1.d0,min(1.d0,cth))
      tmin = m1sq+m3sq-2.d0*(E1*E3+p1m*p3m)
      tmax = m1sq*(1.d0-(2.d0*p3m)/(E1+p1m))
     >     + m3sq*(1.d0-(2.d0*E1)/(E3+p3m))
      sum = abs(tmin)
      dif = abs(tmax)
c     |tmax| without cancellations, from the product tmin*tmax
      nl1 = 0
      nl2 = 0
      do k=1,n
         if (leg(k).eq.1) nl1 = nl1+1
         if (leg(k).eq.2) nl2 = nl2+1
      enddo
      aex = m12
      if (nl1.gt.0) aex = m1sq
      bex = m22
      if (nl2.gt.0) then
         do mu=0,3
            p2bb(mu) = Q(mu)-p1b(mu)
         enddo
         bex = dot(p2bb,p2bb)
      endif
      dif = tmaxabs(aex,bex,m3sq,m4k2,zm2,sum,dif)
      lr  = log(dif/sum)
      den = 0.5d0*(sum*(1.d0-cth)+dif*(1.d0+cth))
      g1  = 0.5d0
      g2  = (dif-sum)/(2.d0*lr*den)
      rv(6) = log(den/sum)/lr
      call samp_getopt2(ppow,tzero)
      xs = 1.d0/(sum+tzero)
      xd = 1.d0/(dif+tzero)
      g3 = (sum-dif)/(2.d0*(xd-xs))/(den+tzero)**2
      xs2 = 1.d0/(sum+tzero2)
      xd2 = 1.d0/(dif+tzero2)
      g4 = (sum-dif)/(2.d0*(xd2-xs2))/(den+tzero2)**2
      g   = pfl*g1+(1.d0-pfl-ppow-ppow2)*g2+ppow*g3+ppow2*g4
      wj  = wj/g*twopi
c     two body phase space Q -> PIp PIq
      phsp2 = sqrt(max((zm2-(m3k+m4k)**2)*(zm2-(m3k-m4k)**2),0.d0))
     >     /zm2*cdl
      wj = wj*phsp2

c     ordered cascades
      do i=1,n3
c        Kfn = photons emitted after photon i, Kfi = Kfn + photon i;
c        invariant masses written as m^2 + 2 p.K + K^2 (no cancellation)
         do mu=0,3
            Kfn(mu) = 0.d0
         enddo
         do l=i+1,n3
            do mu=0,3
               Kfn(mu) = Kfn(mu)+kph(mu,idx3(l))
            enddo
         enddo
         do mu=0,3
            Kfi(mu)  = Kfn(mu)+kph(mu,idx3(i))
            PIn(mu) = p3(mu)+Kfn(mu)
            PIi(mu) = PIn(mu)+kph(mu,idx3(i))
         enddo
         mq2 = m12+2.d0*dot(p3,Kfi)+dot(Kfi,Kfi)
         if (i.lt.n3) then
            uk      = 2.d0*dot(p3,Kfn)+dot(Kfn,Kfn)
            m3k2    = m12+uk
            m3kmax2 = mq2
            m3kmin2 = m12*((1.d0-epscutb)**(-n3+i))
            umin = m3kmin2-m12
            umax = m3kmax2-m12
            u    = uk
            if (umax.le.umin.or.u.lt.umin.or.u.gt.umax) return
            gm = (1.d0-pu)/(u*log(umax/umin))+pu/(umax-umin)
         wj = wj*c2pi3/gm
         else
            m3k2 = m12
         endif
         EP   = dot(PIi,Q)/sz
         beta = sqrt(max(1.d0-mq2/(EP*EP),0.d0))
         modq = sqrt(max(EP*EP-mq2,0.d0))
         u    = mq2-m3k2
         u    = 2.d0*dot(PIn,kph(0,idx3(i)))
         r    = mq2/u
         cmin = (2.d0*r*esoftb-EP)/modq
         if (cmin.gt.1.d0+1.d-8) return
         c0   = max(cmin,-1.d0)
         c0   = min(c0,1.d0-1.d-14)
         call fsr_bc(kph(0,idx3(i)),PIi,Q,sz,EP,beta,modq,mq2,cmin,
     >        c0,esoftb,r,c,opbc,ombc,aa)
         LL = log((1.d0+beta)/aa)
         gflat = 1.d0/(1.d0-c0)
         glog  = beta/(opbc*LL)
         omb = (mq2/(EP*EP))/(1.d0+beta)
         if (i.le.2) rv(6+i) = log(opbc/aa)/LL
         LF  = log((1.d0-beta*c0)/omb)
         gfw = beta/(ombc*LF)
         g = pc*gflat+pc2*gfw+(1.d0-pc-pc2)*glog
         wj = wj/g*twopi*u/mq2*cdl
      enddo
      do i=1,n4
c        Kfn = photons emitted after photon i, Kfi = Kfn + photon i;
c        invariant masses written as m^2 + 2 p.K + K^2 (no cancellation)
         do mu=0,3
            Kfn(mu) = 0.d0
         enddo
         do l=i+1,n4
            do mu=0,3
               Kfn(mu) = Kfn(mu)+kph(mu,idx4(l))
            enddo
         enddo
         do mu=0,3
            Kfi(mu)  = Kfn(mu)+kph(mu,idx4(i))
            PIn(mu) = p4(mu)+Kfn(mu)
            PIi(mu) = PIn(mu)+kph(mu,idx4(i))
         enddo
         mq2 = m22+2.d0*dot(p4,Kfi)+dot(Kfi,Kfi)
         if (i.lt.n4) then
            uk      = 2.d0*dot(p4,Kfn)+dot(Kfn,Kfn)
            m4k2    = m22+uk
            m4kmax2 = mq2
            m4kmin2 = m22*((1.d0-epscutb)**(-n4+i))
            umin = m4kmin2-m22
            umax = m4kmax2-m22
            u    = uk
            if (umax.le.umin.or.u.lt.umin.or.u.gt.umax) return
            gm = (1.d0-pu)/(u*log(umax/umin))+pu/(umax-umin)
         wj = wj*c2pi3/gm
         else
            m4k2 = m22
         endif
         EP   = dot(PIi,Q)/sz
         beta = sqrt(max(1.d0-mq2/(EP*EP),0.d0))
         modq = sqrt(max(EP*EP-mq2,0.d0))
         u    = mq2-m4k2
         u    = 2.d0*dot(PIn,kph(0,idx4(i)))
         r    = mq2/u
         cmin = (2.d0*r*esoftb-EP)/modq
         if (cmin.gt.1.d0+1.d-8) return
         c0   = max(cmin,-1.d0)
      c0   = min(c0,1.d0-1.d-14)
         call fsr_bc(kph(0,idx4(i)),PIi,Q,sz,EP,beta,modq,mq2,cmin,
     >        c0,esoftb,r,c,opbc,ombc,aa)
         LL = log((1.d0+beta)/aa)
         gflat = 1.d0/(1.d0-c0)
         glog  = beta/(opbc*LL)
         omb = (mq2/(EP*EP))/(1.d0+beta)
         if (i.le.2) rv(8+i) = log(opbc/aa)/LL
         LF  = log((1.d0-beta*c0)/omb)
         gfw = beta/(ombc*LF)
         g = pc*gflat+pc2*gfw+(1.d0-pc-pc2)*glog
         wj = wj/g*twopi*u/mq2*cdl
      enddo
      J = wj
      return
      end


c     regulator_mis : ierr=0 handled, regulator2 = R/n!  (caller *n!)
c       Jgen = phsp*w (before regulator) of the generated event
      subroutine regulator_mis(p1,p2,p3,p4,qph,ldq,nphot,
     >     emissionpattern,klast,m1,m2,esoft,Jgen,regulator2,ierr)
      implicit none
      integer ldq,nphot,klast,ierr
      integer emissionpattern(*)
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(ldq,0:3)
      real*8 m1,m2,esoft,Jgen,regulator2,q,fact,rbound
      integer k,mu,leg(8)
      real*8 kph(0:3,8),Jm
      ierr = 0
      if (Jgen.le.0.d0) then
         ierr = 1
         return
      endif
      call mis_qfast(p1,p2,p3,p4,qph,ldq,nphot,m1,m2,esoft,q,ierr)
      if (ierr.ne.0) return
      fact = 1.d0
      do k=2,nphot
         fact = fact*k
      enddo
c     the generated channel enters the numerator through the SAME mirror
c     used in the denominator: R_c = (1/Jm_c)/sum_d(1/Jm_d) is a
c     partition of unity by construction, hence the estimator is
c     unbiased even if the mirror differs slightly from the generator.
c     R_total = (1/Jm)/q ; returned value R_total/n!
      do k=1,nphot
         leg(k) = emissionpattern(k)
         do mu=0,3
            kph(mu,k) = qph(k,mu)
         enddo
      enddo
      call mis_J(nphot,kph,leg,klast,p1,p2,p3,p4,m1,m2,esoft,Jm)
      if (.not.(Jm.gt.0.d0)) then
         ierr = 1
         return
      endif
      regulator2 = 1.d0/(Jm*q*fact)
c     sanity check: if the generated channel is one of the terms of q,
c     R_total = regulator2*n! <= n*n!*4**n (4,64,1152,24576,...).
c     Larger (or NaN/Inf) means SOME NUMERICAL INSTABILITY
c     (mismatch mis_J / mis_qfast): use the fallback regulator.
      if (nphot.ge.1) then
         rbound = 4.d0*dble(nphot)*fact*4.d0**nphot
         if (.not.(regulator2*fact.le.rbound)) then
            ierr = 2
            return
         endif
      endif

      return
      end



c     angular density of one ISR photon (1/F = stdd/2pi); esum = sum of
c     the earlier non-last photons on the same leg (ne of them)
      subroutine mq_stdd(kv,beam,pmb,b1,an,pa,pn,esum,ne,stdd)
      implicit none
      integer ne
      real*8 kv(0:3),beam(0:3),pmb,b1,an,pa,pn,esum(0:3),stdd
      real*8 tridot
      external tridot
      real*8 cth,axl(0:3),pnl0,pnlm,betl,anl,cthl,dl
      integer mu
      cth = tridot(beam,kv)/pmb/sqrt(tridot(kv,kv))
      stdd = (1.d0-pa)/((1.d0-b1*cth)*an)+0.5d0*pa
      if (pn.gt.0.d0.and.ne.gt.0) then
         do mu=0,3
            axl(mu) = beam(mu)-esum(mu)
         enddo
         pnl0 = axl(0)
         pnlm = sqrt(tridot(axl,axl))
         if (pnlm.gt.0.d0) then
            betl = b1
            if (pnl0.gt.0.d0) betl = min(pnlm/pnl0,b1)
            anl  = 1.d0/betl*log((1.d0+betl)/(1.d0-betl))
            cthl = tridot(axl,kv)/pnlm/sqrt(tridot(kv,kv))
            dl   = 1.d0/((1.d0-betl*cthl)*anl)
            stdd = (1.d0-pn)*stdd+pn*dl
         endif
      endif
      return
      end


c     Q^2 sampling factor of the last ISR photon: qf = 1/F_Q * prodom
c     (zero outside the support)
      subroutine mq_qfac(kj,kn,ptot,zm2,sqs,emaxg,esoft,m1,m2,q0,qf)
      implicit none
      real*8 kj(0:3),kn(0:3),ptot(0:3),zm2,sqs,emaxg,esoft,m1,m2,q0,qf
      real*8 tridot,q2w,q2an1,q2wres,rs1
      integer q2res_n,nrq
      external tridot,q2w,q2an1,q2wres,q2res_n
      real*8 amassainvmin,amassainvmax
      common/massainv/amassainvmin,amassainvmax
      real*8 om,vers(0:3),si,alam,ro,q2,q2min,q2max,a4,sqrro,sqrma,
     >     sqrmi,an1,wold,pq,pqt,fr,q2lo,gq,pu,pc
      integer mu
      qf = 0.d0
      call samp_getopt3(pu,pq,pc)
      om = kj(0)
      vers(0) = 1.d0
      do mu=1,3
         vers(mu) = kj(mu)/om
      enddo
      si   = tridot(kn,vers)
      alam = sqs-kn(0)+si
      ro   = (ptot(0)-kn(0))**2-(ptot(1)-kn(1))**2
     >     -(ptot(2)-kn(2))**2-(ptot(3)-kn(3))**2
      q2   = zm2
      q2min = max((m1+m2)**2,ro-2.d0*emaxg*alam)
      q2min = max(q2min,amassainvmin**2,0.d0)
      q2max = ro-2.d0*esoft*alam
      if (q2max.le.q2min) return
      if (q2.lt.q2min.or.q2.gt.q2max) return
      a4 = 4.d0*m1*m1
      sqrro = sqrt(1.d0-a4/ro)
      sqrma = sqrt(1.d0-a4/q2max)
      sqrmi = sqrt(1.d0-a4/q2min)
      an1 = q2an1(ro,q2min,q2max,a4,2.d0*esoft*alam)
      wold = an1*q2*(ro-q2)/sqrt(1.d0-a4/q2)
c     resonance channels of the Q^2 sampling (running alpha)
      nrq = q2res_n(rs1)
      if (nrq.gt.0) call q2res_mix(nrq,rs1,q2max,q2min,ro,
     >     2.d0*esoft*alam,a4,q2,an1,wold)
      call samp_getopt6(pqt,fr)
      q2lo = max(q2min,fr*ro)
      if (q2lo.ge.q2max*(1.d0-1.d-15)) pqt = 0.d0
      gq = (1.d0-pq-pqt)/wold
      if (pq.gt.0.d0) gq = gq+pq/(q2max-q2min)
      if (pqt.gt.0.d0.and.q2.ge.q2lo)
     >     gq = gq+pqt/q2wres(q2max,q2lo,ro,m1,q2)
      qf = 2.d0*gq*abs(q0+om+si)
      return
      end

c     normalisation integral of the Q^2 sampling,
c       an1 = 2 sqrro/ro (atanh(sma/sqrro)-atanh(smi/sqrro))
c             -2/ro (sma-smi),   sm(x)=sqrt(1-a4/x),
c     written without the cancellation of the atanh's (their arguments
c     are 1-O(1e-10), which gave a relative noise of ~1e-7);
c     dmax = ro-q2max is passed exactly.
      real*8 function q2an1(ro,q2min,q2max,a4,dmax)
      implicit none
      real*8 ro,q2min,q2max,a4,dmax
      real*8 sqrro,sma,smi
      sqrro = sqrt(1.d0-a4/ro)
      sma = sqrt(1.d0-a4/q2max)
      smi = sqrt(1.d0-a4/q2min)
      q2an1 = sqrro/ro*log(((sqrro+sma)/(sqrro+smi))**2*(q2max/q2min)
     >     *((ro-q2min)/dmax))-2.d0/ro*(sma-smi)
      return
      end
c     --------------------------------------------------------------
c     mis_qfast : the same q as mis_q, nothing dropped, but the sum
c     over (sigma,a,j) is organised through subsets of photons.
c       J(sigma,a,j) is a product of factors; each factor depends only
c       on (i) the set of ISR photons (through Q), (ii) the sets of
c       photons on each leg, (iii) for the nested propagators on one
c       leg, on the photon and on the set of photons emitted before
c       (ISR) or after (FSR cascade) it.  Hence
c         sum over orders on a leg  =  subset recursion,
c         sum over (sigma,a)        =  sum over leg maps with the
c                                      multiplicity n!/prod(m_leg!)
c       (the relative order of photons on different legs, and the
c       position of the last ISR photon, do not enter J).
c     Valid for 1<=n<=nbhmax; ierr=1 otherwise.
      subroutine mis_qfast(p1,p2,p3,p4,qph,ldq,n,m1,m2,esoft,q,ierr)
      implicit none
      integer ldq,n,ierr
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(ldq,0:3)
      real*8 m1,m2,esoft,q
      integer maxn,nmx,nbhmax
      parameter (maxn=8,nmx=256,nbhmax=8)
      real*8 pi,twopi
      parameter (pi=3.1415926535897932384626433832795029d0)
      parameter (twopi=2.d0*pi)
      real*8 mqdot,mqtri
      external mqdot,mqtri
      real*8 angs(maxn,2,0:nmx-1),wnp(0:nmx-1),m1sqt(0:nmx-1),
     >     e1t(0:nmx-1),p1mt(0:nmx-1),epp(0:maxn),rfc(0:maxn)
      real*8 m2sqt(0:nmx-1),la1(nmx),la2(nmx),tmaxabs
      external tmaxabs
      real*8 le1(nmx),lm1(nmx),lp1(nmx),lsj(nmx),lb0(nmx),lb1(nmx),
     >     lb2(nmx),lb3(nmx),pp0,pp1,pp2,pp3
      integer nl1,i1
      integer npc(0:nmx-1)
      integer full,iis,icc,ix,il,ia1,ia2,ia3,ia4,ip,ij,ell,k,mu,nis,
     >     n3,n4,iy1,iy2
      real*8 ks(0:3,0:nmx-1),ekk(maxn),kv(0:3,maxn)
      real*8 angt(maxn,2,0:nmx-1),ul(2,0:nmx-1),wn(maxn),wl(maxn)
      real*8 fct(0:maxn),t3(0:nmx-1),t4(0:nmx-1),sj(0:nmx-1),qf(maxn)
      real*8 ptot(0:3),qv(0:3),pip(0:3),piq(0:3),p1b(0:3),
     >     beam(0:3,2),pm(2)
      real*8 s,sqs,xl,emaxg,epsi,anorm,b1,an
      real*8 pa,pe,pu,pq,pc,pc2,pn,phh,ylo,ppow,tzero,ppow2,tzero2
      real*8 phot,lv4(0:3)
      real*8 c2pi3,cdl,zm2,sz,q0,qabs,esoftb,epscutb,cst,ci
      real*8 hh,hh3,hh4,stot,x,y,gxo,gxh,yl,yu,wprod,fs,sstd
      real*8 m12,m22,m3k2,m4k2,m3k,m4k,hm3,hm4,u,umin,umax,gm,
     >     m3kmin2,m3kmax2,m4kmin2,m4kmax2,phsp2
      real*8 e1,e3,m1sq,m3sq,p1m,p3m,cth,tmin,tmax,dif,tsum,lr,den,
     >     g1,g2,g3,g4,g,xs,xd,xs2,xd2
      real*8 pfl
      parameter (pfl=0.1d0)
      logical ok
      ierr = 0
      q = 0.d0
      if (n.lt.1.or.n.gt.nbhmax) then
         ierr = 1
         return
      endif
      call samp_getopt(pa,pe)
      call samp_getopt3(pu,pq,pc)
      call samp_getopt5(pc2)
      call samp_getopt8(pn)
      call samp_getopt9(phot)
      call samp_getopt2b(ppow2,tzero2)
      call samp_getopt2(ppow,tzero)
      call samp_getopt7(phh,ylo)
      c2pi3 = twopi**3
      cdl   = 1.d0/(2.d0*(c2pi3*2.d0)**2)
      cst   = 1.d0/twopi**4
      full  = 2**n-1
      fct(0) = 1.d0
      do k=1,maxn
         fct(k) = fct(k-1)*dble(k)
      enddo
      m12 = m1*m1
      m22 = m2*m2
      do mu=0,3
         ptot(mu)   = p1(mu)+p2(mu)
         beam(mu,1) = p1(mu)
         beam(mu,2) = p2(mu)
      enddo
      pm(1) = sqrt(mqtri(p1,p1))
      pm(2) = sqrt(mqtri(p2,p2))
      s   = mqdot(ptot,ptot)
      sqs = sqrt(s)
      xl  = (s-(m1+m2)**2)**2/s
      emaxg = 0.5d0*sqrt(xl)
      epsi  = esoft/emaxg
      anorm = -2.d0*log(epsi)-1.5d0+2.d0*epsi-0.5d0*epsi**2
      b1 = sqrt((1.d0-m1/p1(0))*(1.d0+m1/p1(0)))
      an = 1.d0/b1*log((1.d0+b1)/(1.d0-b1))
      do k=1,n
         do mu=0,3
            kv(mu,k) = qph(k,mu)
         enddo
         ekk(k) = kv(0,k)
      enddo
c     sums of momenta over subsets
      do mu=0,3
         ks(mu,0) = 0.d0
      enddo
      npc(0) = 0
      do iis=1,full
         ip = trailz(iis)+1
         il = iand(iis,iis-1)
         npc(iis) = npc(il)+1
         do mu=0,3
            ks(mu,iis) = ks(mu,il)+kv(mu,ip)
         enddo
      enddo
      do k=0,maxn
         rfc(k) = 1.d0/fct(k)
      enddo
c     invariant mass squared of p1 - (ISR photons on leg 1)
      do iis=0,full
         do mu=0,3
            p1b(mu) = p1(mu)-ks(mu,iis)
         enddo
         m1sqt(iis) = mqdot(p1b,p1b)
         do mu=0,3
            p1b(mu) = p2(mu)-ks(mu,iis)
         enddo
         m2sqt(iis) = mqdot(p1b,p1b)
      enddo
c     ISR angular factor 1/F = stdd/2pi for photon ip on leg ell, given
c     the set E of earlier non-last photons on the same leg
      do iis=0,full
         do ip=1,n
            if (btest(iis,ip-1)) cycle
            do ell=1,2
               call mq_stdd(kv(0,ip),beam(0,ell),pm(ell),b1,an,pa,pn,
     >              ks(0,iis),npc(iis),sstd)
               angs(ip,ell,iis) = sstd
               angt(ip,ell,iis) = sstd/twopi
            enddo
         enddo
      enddo
c     sum over the orders of the non-last ISR photons of one leg
      do ell=1,2
         ul(ell,0) = 1.d0
         do iis=1,full
            hh = 0.d0
            do ip=1,n
               if (btest(iis,ip-1)) then
                  il = ibclr(iis,ip-1)
                  hh = hh+ul(ell,il)*angt(ip,ell,il)
               endif
            enddo
            ul(ell,iis) = hh
         enddo
      enddo
c     energy factors (1/F_E)/E_k for non-last, 1/E_k for the last
      do ip=1,n
         wl(ip) = 1.d0/ekk(ip)
         wn(ip) = 0.d0
         x = ekk(ip)/emaxg
         if (.not.(x.lt.epsi*(1.d0-1.d-12).or.x.gt.1.d0)) then
            y = 1.d0-x
            gxo = (1.d0+y*y)/(anorm*x)
            if (phh.gt.0.d0) then
               yl = max(ylo,epsi)
               yu = 1.d0-epsi
               gxh = 0.d0
               if (y.ge.yl.and.y.le.yu) gxh = 1.d0/(y*log(yu/yl))
               gxo = (1.d0-phh)*gxo+phh*gxh
            endif
            wn(ip) = gxo/(emaxg*ekk(ip))
         endif
      enddo

c     products of the non-last energy factors over subsets
      wnp(0) = 1.d0
      do iis=1,full
         ip = trailz(iis)+1
         il = iand(iis,iis-1)
         wnp(iis) = wnp(il)*wn(ip)
      enddo

      stot = 0.d0
      do iis=0,full
         nis = npc(iis)
         do mu=0,3
            qv(mu) = ptot(mu)-ks(mu,iis)
         enddo
         zm2 = mqdot(qv,qv)
         if (zm2.lt.(m1+m2)**2.or.qv(0).lt.0.d0) cycle
         sz = sqrt(zm2)
         q0 = qv(0)
         qabs = sqrt(mqtri(qv,qv))
         esoftb  = esoft*sz/(q0+qabs)
         epscutb = 2.d0*esoft*(q0-qabs)/zm2
         icc = full-iis
         ci = cst*(twopi**(3*nis))*(2.d0**nis)
         epp(0) = 1.d0
         do k=1,n-nis
            epp(k) = (1.d0-epscutb)**(-k)
         enddo
c        ---- ISR part, sj(A1): A1 = ISR photons on leg 1 ----
         if (nis.eq.0) then
            sj(0) = fct(n)
         else
            do ij=1,n
               qf(ij) = 0.d0
               if (btest(iis,ij-1)) then
                  il = ibclr(iis,ij-1)
                  call mq_qfac(kv(0,ij),ks(0,il),ptot,zm2,sqs,emaxg,
     >                 esoft,m1,m2,q0,qf(ij))
               endif
            enddo
            ia1 = 0
 20         continue
            ia2 = iis-ia1
            hh = 0.d0
            do ij=1,n
               if (.not.btest(iis,ij-1)) cycle
               if (qf(ij).eq.0.d0) cycle
               iy1 = ia1
               iy2 = ia2
               il  = ibclr(iis,ij-1)
               if (btest(ia1,ij-1)) then
                  iy1 = ibclr(ia1,ij-1)
                  sstd = angs(ij,1,iy1)
                  if (phot.gt.0.d0.and.pn.gt.0.d0.and.npc(iy1).gt.0)
     >                 then
                     do mu=0,3
                        lv4(mu) = ptot(mu)-ks(mu,il)
                     enddo
                     call mq_hot_last(kv(0,ij),beam(0,1),phot,
     >                    ks(0,iy1),lv4,sstd)
                  endif
               else
                  iy2 = ibclr(ia2,ij-1)
                  sstd = angs(ij,2,iy2)
                  if (phot.gt.0.d0.and.pn.gt.0.d0.and.npc(iy2).gt.0)
     >                 then
                     do mu=0,3
                        lv4(mu) = ptot(mu)-ks(mu,il)
                     enddo
                     call mq_hot_last(kv(0,ij),beam(0,2),phot,
     >                    ks(0,iy2),lv4,sstd)
                  endif
               endif
               wprod = sstd/twopi*wl(ij)*qf(ij)*wnp(il)
               hh = hh+wprod*ul(1,iy1)*ul(2,iy2)*fct(n)*
     >              rfc(npc(iy1))*rfc(npc(iy2))
            enddo
            sj(ia1) = hh/dble(nis)
            ia1 = iand(ia1-iis,iis)
            if (ia1.ne.0) goto 20
         endif
c        ---- energy and momentum of p1-K1 in the Q rest frame ----
c        (list of the leg-1 ISR subsets with sj>0, for the t-channel loop)
         nl1 = 0
         ia1 = 0
 25      continue
         do mu=0,3
            p1b(mu) = p1(mu)-ks(mu,ia1)
         enddo
         e1t(ia1)  = mqdot(p1b,qv)/sz
         p1mt(ia1) = sqrt(max(e1t(ia1)*e1t(ia1)-m1sqt(ia1),0.d0))
         if (sj(ia1).ne.0.d0.and.p1mt(ia1).gt.0.d0) then
            nl1 = nl1+1
            le1(nl1) = e1t(ia1)
            lm1(nl1) = m1sqt(ia1)
c           invariant masses of the two incoming legs for |tmax|
c           (exact masses when a leg has no ISR photon)
            la1(nl1) = m12
            if (ia1.ne.0) la1(nl1) = m1sqt(ia1)
            la2(nl1) = m22
            if (iis-ia1.ne.0) la2(nl1) = m2sqt(iis-ia1)
            lp1(nl1) = p1mt(ia1)
            lsj(nl1) = sj(ia1)
            lb0(nl1) = p1b(0)
            lb1(nl1) = p1b(1)
            lb2(nl1) = p1b(2)
            lb3(nl1) = p1b(3)
         endif
         ia1 = iand(ia1-iis,iis)
         if (ia1.ne.0) goto 25
c        ---- FSR cascades: t3(X), t4(X) for X subset of the rest ----
         t3(0) = 1.d0
         t4(0) = 1.d0
         ix = iand(-icc,icc)
         do while (ix.ne.0)
            hh3 = 0.d0
            hh4 = 0.d0
            do ip=1,n
               if (.not.btest(ix,ip-1)) cycle
               il = ibclr(ix,ip-1)
               call mq_hcasc2(p3,m12,kv(0,ip),ks(0,il),npc(il),qv,sz,
     >              esoftb,epp(npc(il)),pu,pc,pc2,cdl,c2pi3,hh)
               hh3 = hh3+hh*t3(il)
               call mq_hcasc2(p4,m22,kv(0,ip),ks(0,il),npc(il),qv,sz,
     >              esoftb,epp(npc(il)),pu,pc,pc2,cdl,c2pi3,hh)
               hh4 = hh4+hh*t4(il)
            enddo
            t3(ix) = hh3
            t4(ix) = hh4
            ix = iand(ix-icc,icc)
         enddo
c        ---- leg 3 / leg 4 sets, t-channel, phase space ----
         ia3 = 0
 30      continue
         ia4 = icc-ia3
         n3 = npc(ia3)
         n4 = npc(ia4)
         fs = t3(ia3)*t4(ia4)*rfc(n3)*rfc(n4)
         ok = (fs.ne.0.d0)
         if (ok) then
            do mu=0,3
               pip(mu) = p3(mu)+ks(mu,ia3)
               piq(mu) = p4(mu)+ks(mu,ia4)
            enddo
            hm3 = 1.d0
            hm4 = 1.d0
            if (n3.eq.0) then
               m3k2 = m12
            else
               m3k2    = m12+2.d0*mqdot(p3,ks(0,ia3))
     >              +mqdot(ks(0,ia3),ks(0,ia3))
               m3kmin2 = m12*epp(n3)
               m3kmax2 = (sz-sqrt(m22))**2
               umin = m3kmin2-m12
               umax = m3kmax2-m12
               u    = m3k2-m12
               if (umax.le.umin.or.u.lt.umin.or.u.gt.umax) then
                  ok = .false.
               else
                  gm = (1.d0-pu)/(u*log(umax/umin))+pu/(umax-umin)
                  hm3 = gm/c2pi3
               endif
            endif
         endif
         if (ok) then
            if (n4.eq.0) then
               m4k2 = m22
            else
               m4k2    = m22+2.d0*mqdot(p4,ks(0,ia4))
     >              +mqdot(ks(0,ia4),ks(0,ia4))
               m4kmin2 = m22*epp(n4)
               m4kmax2 = (sz-sqrt(m3k2))**2
               umin = m4kmin2-m22
               umax = m4kmax2-m22
               u    = m4k2-m22
               if (umax.le.umin.or.u.lt.umin.or.u.gt.umax) then
                  ok = .false.
               else
                  gm = (1.d0-pu)/(u*log(umax/umin))+pu/(umax-umin)
                  hm4 = gm/c2pi3
               endif
            endif
         endif
         if (ok) then
            m3k = sqrt(m3k2)
            m4k = sqrt(m4k2)
            if (m3k+m4k.ge.sz) ok = .false.
         endif
         if (ok) then
            phsp2 = sqrt(max((zm2-(m3k+m4k)**2)*(zm2-(m3k-m4k)**2),
     >           0.d0))/zm2*cdl
            if (.not.(phsp2.gt.0.d0)) ok = .false.
         endif
         if (ok) then
            fs = fs*hm3*hm4/phsp2
            e3 = mqdot(pip,qv)/sz
            m3sq = m3k2
            p3m = sqrt(max(e3*e3-m3sq,0.d0))
            if (p3m.gt.0.d0) then
               hh = 0.d0
               g1 = 0.5d0
               pp0 = pip(0)
               pp1 = pip(1)
               pp2 = pip(2)
               pp3 = pip(3)
               do i1=1,nl1
                  e1 = le1(i1)
                  m1sq = lm1(i1)
                  p1m = lp1(i1)
                  cth = (e1*e3-(lb0(i1)*pp0-lb1(i1)*pp1-lb2(i1)*pp2
     >                 -lb3(i1)*pp3))/(p1m*p3m)
                  cth = max(-1.d0,min(1.d0,cth))
                  tmin = m1sq+m3sq-2.d0*(e1*e3+p1m*p3m)
                  tmax = m1sq*(1.d0-(2.d0*p3m)/(e1+p1m))
     >                 + m3sq*(1.d0-(2.d0*e1)/(e3+p3m))
                  tsum = abs(tmin)
                  dif  = abs(tmax)
                  dif  = tmaxabs(la1(i1),la2(i1),m3sq,m4k2,zm2,tsum,
     >                 dif)
                  lr   = log(dif/tsum)
                  den  = 0.5d0*(tsum*(1.d0-cth)+dif*(1.d0+cth))
                  g2   = (dif-tsum)/(2.d0*lr*den)
                  g = pfl*g1+(1.d0-pfl-ppow-ppow2)*g2
                  if (ppow.ne.0.d0) then
                     xs  = 1.d0/(tsum+tzero)
                     xd  = 1.d0/(dif+tzero)
                     g3  = (tsum-dif)/(2.d0*(xd-xs))/(den+tzero)**2
                     g = g+ppow*g3
                  endif
                  if (ppow2.ne.0.d0) then
                     xs2 = 1.d0/(tsum+tzero2)
                     xd2 = 1.d0/(dif+tzero2)
                     g4  = (tsum-dif)/(2.d0*(xd2-xs2))
     >                    /(den+tzero2)**2
                     g = g+ppow2*g4
                  endif
                  hh = hh+lsj(i1)*g
               enddo
               stot = stot+ci*fs*hh/twopi
            endif
         endif
         ia3 = iand(ia3-icc,icc)
         if (ia3.ne.0) goto 30
      enddo
      if (.not.(stot.gt.0.d0)) then
         ierr = 1
         return
      endif
      q = stot/(fct(n)*4.d0**n)
      return
      end




c     |tmax| of the t-channel 2->2 kinematics (a,b)->(c,d) (squared
c     masses, s = invariant mass squared) from the identity
c        tmin*tmax = (a-c)(b-d) + (a d - b c)(a-b-c+d)/s ,
c     given tsum = |tmin|.  The direct expression of tmax is a
c     difference of nearly equal numbers (relative error up to 1e-3
c     when |tmax| is tiny).  told = old value, used if the product
c     vanishes.
      real*8 function tmaxabs(a,b,c,d,s,tsum,told)
      implicit none
      real*8 a,b,c,d,s,tsum,told,pr
      pr = abs((a-c)*(b-d)+(a*d-b*c)*(a-b-c+d)/s)
      if (pr.gt.0.d0.and.tsum.gt.0.d0) then
         tmaxabs = pr/tsum
      else
         tmaxabs = told
      endif
      return
      end


c     ----------------------------------------------------------------
c     FSR cascade angular variables without cancellations.
c     c is the cosine of the photon kp w.r.t. the boost axis in the
c     rest frame of the emitting system pii (boost from the frame of
c     qv).  Returned: c, opbc = 1+beta*c, ombc = 1-beta*c and
c     aa = 1+beta*c0.  Near the poles c -> +-1 the direct formula
c     c = (Eq/(gam*omst)-1)/beta loses up to ~1e-2 (relative) in
c     1-+beta*c; here 1-beta*c and 1+beta*c are obtained from the
c     photon-pii angle theta_Q in the qv frame,
c        1+beta*c = (1-beta^2)/(1-beta cos theta_Q)
c        1-beta*c = ((1-beta)^2+2 beta (1-cos theta_Q))
c                   /(1-beta cos theta_Q),
c     with 1-cos theta_Q = sin^2/(1+cos) and sin theta_Q from the
c     invariant |k x P|^2 = -W.W/qv^2, W = eps(kp,pii,qv), and
c     1-beta = (mq2/ep^2)/(1+beta).  The clamping of c to [c0,1] is
c     the same as before.
      subroutine fsr_bc(kp,pii,qv,sz,ep,beta,modq,mq2,cmin,c0,esoftb,
     >     r,c,opbc,ombc,aa)
      implicit none
      real*8 kp(0:3),pii(0:3),qv(0:3),sz,ep,beta,modq,mq2,cmin,c0,
     >     esoftb,r,c,opbc,ombc,aa
      real*8 mqdot,fsr_tri
      external mqdot,fsr_tri
      real*8 eq,kpi,omb,cosq,w0,w1,w2,w3,cr2,sin2,omcq,ombq,cold
      eq  = mqdot(kp,qv)/sz
      kpi = mqdot(kp,pii)
      omb = (mq2/(ep*ep))/(1.d0+beta)
c     aa = 1+beta*c0, with 1+c0 = (2 r esoftb - mq2/(ep+modq))/modq
      if (cmin.le.-1.d0) then
         aa = omb
      elseif (c0.lt.cmin) then
         aa = 1.d0+beta*c0
      else
         aa = (2.d0*r*esoftb-mq2/(ep+modq))/modq-c0*omb
         if (.not.(aa.gt.0.d0)) aa = 1.d0+beta*c0
      endif
      cold = (eq*mq2/(ep*kpi)-1.d0)/beta
      if (cold.lt.c0-1.d-15) then
         c    = c0
         opbc = aa
         ombc = 1.d0-beta*c0
         return
      endif
      if (cold.gt.1.d0) then
         c    = 1.d0
         opbc = 1.d0+beta
         ombc = omb
         return
      endif
      c = cold
      opbc = 1.d0+beta*c
      ombc = 1.d0-beta*c
      if (.not.(eq.gt.0.d0.and.modq.gt.0.d0)) return
      w0 = fsr_tri(kp(1),kp(2),kp(3),pii(1),pii(2),pii(3),
     >     qv(1),qv(2),qv(3))
      w1 = fsr_tri(kp(0),kp(2),kp(3),pii(0),pii(2),pii(3),
     >     qv(0),qv(2),qv(3))
      w2 = fsr_tri(kp(0),kp(1),kp(3),pii(0),pii(1),pii(3),
     >     qv(0),qv(1),qv(3))
      w3 = fsr_tri(kp(0),kp(1),kp(2),pii(0),pii(1),pii(2),
     >     qv(0),qv(1),qv(2))
      cr2  = max((w1*w1+w2*w2+w3*w3-w0*w0)/(sz*sz),0.d0)
      sin2 = cr2/(eq*modq)**2
      cosq = (eq*ep-kpi)/(eq*modq)
      if (cosq.gt.0.d0) then
         omcq = sin2/(1.d0+cosq)
      else
         omcq = 1.d0-cosq
      endif
      ombq = omb+beta*omcq
      if (.not.(ombq.gt.0.d0)) return
      ombc = (omb*omb+2.d0*beta*omcq)/ombq
      opbc = omb*(1.d0+beta)/ombq
      return
      end

c     (a x b).c for the 3-vectors a,b,c (no cancellation beyond the
c     cross product itself)
      real*8 function fsr_tri(a1,a2,a3,b1,b2,b3,c1,c2,c3)
      implicit none
      real*8 a1,a2,a3,b1,b2,b3,c1,c2,c3
      fsr_tri = (a2*b3-a3*b2)*c1+(a3*b1-a1*b3)*c2+(a1*b2-a2*b1)*c3
      return
      end

c     inlinable Minkowski / euclidean products (same as dot, tridot)
      real*8 function mqdot(a,b)
      implicit none
      real*8 a(0:3),b(0:3)
      mqdot = a(0)*b(0)-a(1)*b(1)-a(2)*b(2)-a(3)*b(3)
      return
      end
      real*8 function mqtri(a,b)
      implicit none
      real*8 a(0:3),b(0:3)
      mqtri = a(1)*b(1)+a(2)*b(2)+a(3)*b(3)
      return
      end

c     hot-spot part of mq_stdd_last: on input stdd = mq_stdd(...) of the
c     last ISR photon (with ne>0 earlier photons on the leg, pn>0)
      subroutine mq_hot_last(kv,beam,phot,esum,Lv,stdd)
      implicit none
      real*8 kv(0:3),beam(0:3),phot,esum(0:3),Lv(0:3),stdd
      real*8 hot_dens
      external hot_dens
      real*8 axl(0:3),Hv(0:3),aH
      logical ok
      integer mu
      do mu=0,3
         axl(mu) = beam(mu)-esum(mu)
      enddo
      call hot_axis(beam,axl,Lv,ok,Hv,aH)
      if (ok) stdd = (1.d0-phot)*stdd+phot*hot_dens(kv,Hv,aH)
      return
      end

c     mq_hcasc with the factor epw = (1-epscutb)**(-nl) precomputed by
c     the caller and the scalar products inlined (same formulas)
      subroutine mq_hcasc2(pb,m2b,kp,ksl,nl,qv,sz,esoftb,epw,pu,
     >     pc,pc2,cdl,c2pi3,h)
      implicit none
      integer nl
      real*8 pb(0:3),m2b,kp(0:3),ksl(0:3),qv(0:3),sz,esoftb,epw,
     >     pu,pc,pc2,cdl,c2pi3,h
      real*8 pi,twopi
      parameter (pi=3.1415926535897932384626433832795029d0)
      parameter (twopi=2.d0*pi)
      real*8 mqdot
      external mqdot
      real*8 pin(0:3),pii(0:3),mq2,m3k2,umax,umin,u,gm,hm,ep,beta,
     >     modq,r,cmin,c0,omst,gam,eq,c,aa,ll,gflat,glog,omb,lf,gfw,g,
     >     den,smq,ki(0:3),uk,opbc,ombc
      integer mu
      h = 0.d0
      do mu=0,3
         pin(mu) = pb(mu)+ksl(mu)
         pii(mu) = pin(mu)+kp(mu)
         ki(mu)  = ksl(mu)+kp(mu)
      enddo
c     invariant masses as m^2 + 2 p.K + K^2 (no cancellation)
      mq2 = m2b+2.d0*mqdot(pb,ki)+mqdot(ki,ki)
      hm = 1.d0
      if (nl.gt.0) then
         uk   = 2.d0*mqdot(pb,ksl)+mqdot(ksl,ksl)
         m3k2 = m2b+uk
         umax = mq2-m2b
         umin = m2b*epw-m2b
         u    = uk
         if (umax.le.umin.or.u.lt.umin.or.u.gt.umax) return
         gm = (1.d0-pu)/(u*log(umax/umin))+pu/(umax-umin)
         hm = gm/c2pi3
      else
         m3k2 = m2b
      endif
      ep   = mqdot(pii,qv)/sz
      beta = sqrt(max(1.d0-mq2/(ep*ep),0.d0))
      modq = sqrt(max(ep*ep-mq2,0.d0))
      u    = 2.d0*mqdot(pin,kp)
      if (.not.(u.gt.0.d0)) return
      r    = mq2/u
      cmin = (2.d0*r*esoftb-ep)/modq
      if (cmin.gt.1.d0+1.d-8) return
      c0   = max(cmin,-1.d0)
      c0   = min(c0,1.d0-1.d-14)
      call fsr_bc(kp,pii,qv,sz,ep,beta,modq,mq2,cmin,c0,esoftb,r,
     >     c,opbc,ombc,aa)
      ll = log((1.d0+beta)/aa)
      gflat = 1.d0/(1.d0-c0)
      glog  = beta/(opbc*ll)
      omb = (mq2/(ep*ep))/(1.d0+beta)
      lf  = log((1.d0-beta*c0)/omb)
      gfw = beta/(ombc*lf)
      g = pc*gflat+pc2*gfw+(1.d0-pc-pc2)*glog
      den = twopi*u/mq2*cdl
      h = hm*g/den
      return
      end





c     ------------------------------------------------------------------
c     Sampling options (defaults = tuned values, see samp_init).
c     Read once from the environment (or set by samp_set for offline tools)
c       SAMP_PA : flat (in cos theta) fraction, ISR photon angles
c       SAMP_PE : flat fraction in the energy of the non-last ISR photons
c       SAMP_PT : fraction of the power-law channel 1/(|t|+t0)^2 in the
c                 t-channel angle sampling
c       SAMP_T0 : t0 (GeV^2)
c       SAMP_PU : flat fraction in the invariant mass samplings sample_m2
c       SAMP_PQ : flat fraction in the Q^2 sampling of the last ISR photon
c       SAMP_PC : flat fraction in the cascade angle (get_cos_coll), orig 0.1
c       SAMP_PT2,SAMP_T02 : second power-law channel
c     ------------------------------------------------------------------
      subroutine samp_init
      implicit none
      real*8 sp(16)
      integer iinit
      common/samppar/sp,iinit
      character*100 c1
      integer ios
      if (iinit.ne.0) return
      iinit = 1
      sp = 0.d0
      sp(4) = 0.01d0
      sp(7) = 0.1d0
      sp(9) = 0.d0
      sp(10) = 0.1d0
      sp(14) = 2.d-3
c     ----------------------------------------------------------------
c     DEFAULT = tuned sampling (edit the values below and recompile to
c     retune).  Setting SAMP_PRESET=0 in the environment restores the
c     original sampling; SAMP_xx variables still override single values.
c     ----------------------------------------------------------------
      c1 = ' '
      call getenv('SAMP_PRESET',c1)
      if (.not.(len_trim(c1).gt.0.and.c1(1:1).eq.'0')) then
         sp(3)  = 0.d0
         sp(4)  = 0.036d0
         sp(6)  = 0.d0
         sp(7)  = 0.4d0
         sp(8)  = 0.1d0
         sp(15) = 0.9d0
         sp(13) = 0.3d0
         sp(14) = 1.d-5
         sp(16) = 0.3d0
      endif
      call rdenv('SAMP_PN',sp(15))
      call rdenv('SAMP_PK',sp(16))
      call rdenv('SAMP_PH',sp(13))
      call rdenv('SAMP_YLO',sp(14))
      call rdenv('SAMP_PC2',sp(8))
      call rdenv('SAMP_PA',sp(1))
      call rdenv('SAMP_PE',sp(2))
      call rdenv('SAMP_PT',sp(3))
      call rdenv('SAMP_T0',sp(4))
      call rdenv('SAMP_PU',sp(5))
      call rdenv('SAMP_PQ',sp(6))
      call rdenv('SAMP_PC',sp(7))
      call rdenv('SAMP_PT2',sp(9))
      call rdenv('SAMP_T02',sp(10))
      write(*,'(a,10(1pe10.3))') ' SAMPLING options (see README):',
     .   sp(1:7),sp(9),sp(10)
      return
      end
      subroutine rdenv(name,x)
      implicit none
      character*(*) name
      real*8 x
      character*100 c1
      integer ios
      c1 = ' '
      call getenv(name,c1)
      if (len_trim(c1).gt.0) read(c1,*,iostat=ios) x
      return
      end
      subroutine samp_getopt(pa,pe)
      implicit none
      real*8 pa,pe,sp(16)
      integer iinit
      common/samppar/sp,iinit
      call samp_init
      pa = sp(1)
      pe = sp(2)
      return
      end
      subroutine samp_getopt2(pt,t0)
      implicit none
      real*8 pt,t0,sp(16)
      integer iinit
      common/samppar/sp,iinit
      call samp_init
      pt = sp(3)
      t0 = sp(4)
      return
      end
      subroutine samp_getopt2b(pt2,t02)
      implicit none
      real*8 pt2,t02,sp(16)
      integer iinit
      common/samppar/sp,iinit
      call samp_init
      pt2 = sp(9)
      t02 = sp(10)
      return
      end
      subroutine samp_getopt3(pu,pq,pc)
      implicit none
      real*8 pu,pq,pc,sp(16)
      integer iinit
      common/samppar/sp,iinit
      call samp_init
      pu = sp(5)
      pq = sp(6)
      pc = sp(7)
      return
      end

c     Q^2 sampling of the last ISR photon: original sampleq2wR (arun off)
c     mixed with a flat-in-Q^2 (=flat in photon energy) fraction pq
      subroutine sampleq2mix(q2max,q2min,ro,sqs,alam,m,q2,w)
      implicit none
      real*8 q2max,q2min,ro,sqs,alam,m,q2,w
      real*8 pu,pq,pc,pqt,fr,q2lo,csi(1),wold,wt,g,q2w,q2wres
      external q2w,q2wres
      call samp_getopt3(pu,pq,pc)
      call samp_getopt6(pqt,fr)
      q2lo = max(q2min,fr*ro)
      if (q2lo.ge.q2max*(1.d0-1.d-9)) pqt = 0.d0
      if (pq.le.0.d0.and.pqt.le.0.d0) then
         call sampleq2wR(q2max,q2min,ro,sqs,alam,m,q2,w)
         return
      endif
      call getrnd(csi,1)
      if (csi(1).lt.pq) then
         call getrnd(csi,1)
         q2 = q2min + (q2max-q2min)*csi(1)
      elseif (csi(1).lt.pq+pqt) then
         call sampleq2wR(q2max,q2lo,ro,sqs,alam,m,q2,wt)
      else
         call sampleq2wR(q2max,q2min,ro,sqs,alam,m,q2,wold)
      endif
      g = (1.d0-pq-pqt)/q2wres(q2max,q2min,ro,m,q2)
      if (pq.gt.0.d0) g = g + pq/(q2max-q2min)
      if (pqt.gt.0.d0.and.q2.ge.q2lo)
     .     g = g + pqt/q2wres(q2max,q2lo,ro,m,q2)
      w = 1.d0/g
      return
      end

c     truncated-Q2 component: fraction pqt, lower limit fr*ro
      subroutine samp_getopt6(pqt,fr)
      implicit none
      real*8 pqt,fr,sp(16)
      integer iinit
      common/samppar/sp,iinit
      call samp_init
      pqt = sp(11)
      fr  = sp(12)
      return
      end

c     1/pdf of the Q^2 sampling (original AK=0, arun off) on [q2min,q2max]
      real*8 function q2w(q2max,q2min,ro,m,q2,pq)
      implicit none
      real*8 q2max,q2min,ro,m,q2,pq
      real*8 a,sqrro,sqrma,sqrmi,an1,wold,g,q2an1
      external q2an1
      a = 4.d0*m*m
      an1 = q2an1(ro,q2min,q2max,a,ro-q2max)
      wold = an1*q2*(ro-q2)/sqrt(1.d0-a/q2)
      q2w = wold
      return
      end

      subroutine samp_getopt5(pc2)
      implicit none
      real*8 pc2,sp(16)
      integer iinit
      common/samppar/sp,iinit
      call samp_init
      pc2 = sp(8)
      return
      end

      subroutine samp_getopt7(ph,ylo)
      implicit none
      real*8 ph,ylo,sp(16)
      integer iinit
      common/samppar/sp,iinit
      call samp_init
      ph  = sp(13)
      ylo = sp(14)
      return
      end

      subroutine samp_getopt9(phot)
      implicit none
      real*8 phot,sp(16)
      integer iinit
      common/samppar/sp,iinit
      call samp_init
      phot = sp(16)
      return
      end

      subroutine samp_getopt8(pn)
      implicit none
      real*8 pn,sp(16)
      integer iinit
      common/samppar/sp,iinit
      call samp_init
      pn = sp(15)
      return
      end

      subroutine samp_setn(n)
c     the tuned sampling options are validated for 1 and 2 photons only:
c     for other multiplicities the original sampling is restored unless
c     SAMP_ALLN is set in the environment
      implicit none
      integer n
      real*8 sp(16),spu(16),spd(16)
      integer iinit
      common/samppar/sp,iinit
      common/samppar0/spu
      integer ifirst
      character*10 ca
      logical allown
      save ifirst,spd,allown
      data ifirst /0/
      call samp_init
      if (ifirst.eq.0) then
         ifirst = 1
         spu = sp
         spd = 0.d0
         spd(4)  = 0.01d0
         spd(7)  = 0.1d0
         spd(10) = 0.1d0
         spd(14) = 2.d-3
         ca = ' '
         call getenv('SAMP_ALLN',ca)
         allown = len_trim(ca).gt.0
      endif
!      if (n.le.2.or.allown) then
!         sp = spu
!      else
!         sp = spd
!      endif
      return
      end

