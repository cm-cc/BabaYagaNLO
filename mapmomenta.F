      subroutine closest(ng,qph,p1,p2,p3,p4,q1,q2,q3,q4,iclose)
      implicit double precision (a-h,o-z)
      parameter (maxph = 40)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      dimension q1(0:3),q2(0:3),q3(0:3),q4(0:3)
      dimension pj(0:3,4),cj(4)
      character*2 fs
      common/finalstate/fs
      dimension qph(maxph,0:3)
      dimension iclose(maxph)
      integer emission(maxph)
      common/radpattern/nph(4)

      logical cond
      common/radoption/ifisrfsr
      integer ifisrfsr
      iclose = 0

      q1 = 0d0
      q2 = 0d0
      q3 = 0d0
      q4 = 0d0

      do mu = 0,3
         pj(mu,1) = p1(mu)
         pj(mu,2) = p2(mu)
         pj(mu,3) = p3(mu)
         pj(mu,4) = p4(mu)
      enddo

      do k = 1,ng
         q = qph(k,:)
         if(q(0).le.p1(0)) then
            en=q(0)**2.d0
         else
            en=p1(0)**2.d0
         endif
         c1=en*(1-tridot(p1,q)/dsqrt(tridot(p1,p1))/q(0))

         if(q(0).le.p2(0)) then
            en=q(0)**2.d0
         else
            en=p2(0)**2.d0
         endif
         c2=en*(1-tridot(p2,q)/dsqrt(tridot(p2,p2))/q(0))

         if(q(0).le.p3(0)) then
            en=q(0)**2.d0
         else
            en=p3(0)**2.d0
         endif
         c3=en*(1-tridot(p3,q)/dsqrt(tridot(p3,p3))/q(0))

         if(q(0).le.p4(0)) then
            en=q(0)**2.d0
         else
            en=p4(0)**2.d0
         endif
         c4=en*(1-tridot(p4,q)/dsqrt(tridot(p4,p4))/q(0))

!     New try




         cond=(fs.eq.'mr'.or.fs.eq.'pr')
         if (fs.eq.'ee'.or.fs.eq.'mm'.or.fs.eq.'pp'
     .       .or.fs.eq.'mr'.or.fs.eq.'er'.or.fs.eq.'pr') then
            if (c1.le.c2.and.c1.le.c3.and.c1.le.c4) iclose(k) = 1
            if (c2.le.c1.and.c2.le.c3.and.c2.le.c4) iclose(k) = 2
            if (c3.le.c2.and.c3.le.c1.and.c3.le.c4) iclose(k) = 3
            if (c4.le.c1.and.c4.le.c2.and.c4.le.c3) iclose(k) = 4
         elseif (fs.eq.'gg'.or.fs.eq.'pi') then
            if (c1.lt.c2) iclose(k) = 1
            if (c2.lt.c1) iclose(k) = 2
         endif

         if (cond.and.ifisrfsr.eq.10) then
            if (c1.lt.c2) iclose(k) = 1
            if (c2.lt.c1) iclose(k) = 2
         elseif (cond.and.ifisrfsr.eq.01) then
            if (c3.lt.c4) iclose(k) = 3
            if (c4.lt.c3) iclose(k) = 4
         endif
!!!
ccc   iclose(k) = emission(k)
         ic = iclose(k)
         if (ic.eq.1) then
            q1 = q1 + q
         endif
         if (ic.eq.2) then
            q2 = q2 + q
         endif
         if (ic.eq.3) then
            q3 = q3 + q
         endif
         if (ic.eq.4) then
            q4 = q4 + q
         endif
      enddo

      return
      end



**************************************
**************************
      subroutine maptozero2(p1,p2,p3,p4,q1,q2,q3,q4,
     .     p1r,p2r,p3r,p4r,ierror)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      dimension q1(0:3),q2(0:3),q3(0:3),q4(0:3)
      dimension p1r(0:3),p2r(0:3),p3r(0:3),p4r(0:3)
      dimension q(0:3),p(0:3),ptmp(0:3)
      double precision masses(4)
      character*2 fs
      common/momentainitial/pin1(0:3),pin2(0:3)
      common/mapto0_2first/ifirst,iprintwarn
      common/iclosest/iclose(40)
      common/finalstate/fs
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      data ifirst,iprintwarn /0,0/


      ierror = 0

      masses(1) = ame
      masses(2) = ame
      masses(3) = ame
      masses(4) = ame
      if (fs.eq.'gg') then
         masses(3) = 0.d0
         masses(4) = 0.d0
      endif
      if (fs.eq.'mm'.or.fs.eq.'mr') then
         masses(3) = ammu
         masses(4) = ammu
      endif
      if (fs.eq.'pp'.or.fs.eq.'pi') then
         masses(3) = ampi
         masses(4) = ampi
      endif

      do k=0,3
         q(k) = p1(k) + p2(k)
         p(k) = p3(k) + p4(k)
      enddo

      ic = iclose(1)
      shat = dot(q,q)
      sshat = sqrt(shat)    ! invariant

c      if (ic.eq.2.or.ic.eq.4) then
      if (ic.eq.1.or.ic.eq.3) then
c      if (ic.lt.10) then
         do i = 0,3
            ptmp(i) = p1(i) - p3(i) - q3(i)
         enddo
         that = dot(ptmp,ptmp)
         cstar = 1.d0+2.d0*that/shat

         if (cstar.le.-1.d0) then
            cstar = -1.d0 + 0.1d-8
         endif
         sstar = sqrt(1.d0-cstar**2)

         do i = 0,3
            ptmp(i) = p3(i) + q3(i)
         enddo
         ph = getphiangle(ptmp)

         sph = sin(ph)
         cph = cos(ph)

         p3r(0) = 1.d0
         p3r(1) = sph*sstar
         p3r(2) = cph*sstar
         p3r(3) = cstar

         p4r(0) = 1.d0
         p4r(1) = -p3r(1)
         p4r(2) = -p3r(2)
         p4r(3) = -p3r(3)

      else

         do i = 0,3
            ptmp(i) = p2(i) - p4(i) - q4(i)
         enddo
         that = dot(ptmp,ptmp)
         cstar = 1.d0+2.d0*that/shat
         if (cstar.le.-1.d0) cstar = -1.d0 + 0.1d-8

         cstar = -cstar     !!!!!!!!!

         sstar = sqrt(1.d0-cstar**2)

         do i = 0,3
            ptmp(i) = p4(i) + q4(i)
         enddo
         ph = getphiangle(ptmp)
         sph = sin(ph)
         cph = cos(ph)

         p4r(0) = 1.d0
         p4r(1) = sph*sstar
         p4r(2) = cph*sstar
         p4r(3) = cstar

         p3r(0) = 1.d0
         p3r(1) = -p4r(1)
         p3r(2) = -p4r(2)
         p3r(3) = -p4r(3)

      endif
c      sshat = sqrt(dot(q,q)) ! invariant

      e = sshat/2.d0
      ei   = 2.d0*e

      ea = (ei**2 + masses(1)**2 -masses(2)**2)/2.d0/ei
      eb = ei - ea


      if (ea.lt.masses(1).or.eb.lt.masses(2)) then
         iprintwarn = iprintwarn + 1
         if (iprintwarn.le.100.and.iprintwarn.gt.0) then
            print*,' WARNING IN MAPTOZERO'
            print*,' UNPHYSICAL CONFIGURATION, KILLING THIS EVENT!'
            print*,' stopping the warning after 100 prints'
            print*,' but keep killing events'
            print*,'ea,eb,masses',ea,eb,masses
         endif
         if (ea.lt.masses(1)) ea = masses(1)
         if (eb.lt.masses(2)) eb = masses(2)
         ierror = 1
      endif

      beta1 = sqrt(1.d0 - masses(1)**2/ea**2)
      beta2 = sqrt(1.d0 - masses(2)**2/eb**2)

      p1r(0) = ea
      p1r(1) = 0.d0
      p1r(2) = 0.d0
      p1r(3) = ea*beta1

      p2r(0) =  eb
      p2r(1) =  0.d0
      p2r(2) =  0.d0
      p2r(3) = -eb*beta2

      abig = ei**2 + masses(3)**2 - masses(4)**2
      bbig = -2.d0 * ei
      cbig = 0.d0
      arg  = abig**2*bbig**2-masses(3)**2*bbig**2*(bbig**2-cbig**2)

      p1mod = abig*cbig + sqrt(arg)
      p1mod = p1mod / (bbig**2 - cbig**2)

      e1    = sqrt(masses(3)**2 + p1mod**2)
      beta3 = p1mod/e1

      p3mod = sqrt(tridot(p3r,p3r))
      p4mod = sqrt(tridot(p4r,p4r))

      p3r(0) = e1
      p3r(1) = e1*beta3 * p3r(1)/p3mod
      p3r(2) = e1*beta3 * p3r(2)/p3mod
      p3r(3) = e1*beta3 * p3r(3)/p3mod

      p4r(0) = ei - p3r(0)
      p4r(1) = -p3r(1)
      p4r(2) = -p3r(2)
      p4r(3) = -p3r(3)
      return
      end
**************************
      subroutine maptozero(p1,p2,p3,p4,p1r,p2r,p3r,p4r,ierror)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      dimension p1r(0:3),p2r(0:3),p3r(0:3),p4r(0:3)
      dimension q(0:3),p(0:3)
      double precision masses(4)
      character*2 fs
      common/mapto0first/ifirst,iprintwarn
      common/finalstate/fs
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      data ifirst,iprintwarn /0,0/
      ierror = 0
      masses(1) = ame
      masses(2) = ame
      masses(3) = ame
      masses(4) = ame
      if (fs.eq.'gg') then
         masses(3) = 0.d0
         masses(4) = 0.d0
      endif
      if (fs.eq.'mm'.or.fs.eq.'mr') then
         masses(3) = ammu
         masses(4) = ammu
      endif
      if (fs.eq.'pp'.or.fs.eq.'pi') then
         masses(3) = ampi
         masses(4) = ampi
      endif

      do k=0,3
         q(k) = p1(k) + p2(k)
         p(k) = p3(k) + p4(k)
      enddo

      call new_boost(p,p3,p3r,1)
      call new_boost(p,p4,p4r,1)

      sshat = sqrt(dot(q,q)) ! invariant

      e = sshat/2.d0
      ei   = 2.d0*e

      ea = (ei**2 + masses(1)**2 -masses(2)**2)/2.d0/ei
      eb = ei - ea
c      print*,''
c      print*,p1
c      print*,p2
c      print*,p3
c      print*,p4

      if (ea.lt.masses(1).or.eb.lt.masses(2)) then
         iprintwarn = iprintwarn + 1
         if (iprintwarn.le.100.and.iprintwarn.gt.0) then
            print*,' WARNING IN MAPTOZERO'
            print*,' UNPHYSICAL CONFIGURATION, KILLING THIS EVENT!'
            print*,' stopping the warning after 100 prints'
            print*,' but keep killing events'
            print*,'ea,eb,masses',ea,eb,masses
         endif
         if (ea.lt.masses(1)) ea = masses(1)
         if (eb.lt.masses(2)) eb = masses(2)
         ierror = 1
      endif

      beta1 = sqrt(1.d0 - masses(1)**2/ea**2)
      beta2 = sqrt(1.d0 - masses(2)**2/eb**2)

      p1r(0) = ea
      p1r(1) = 0.d0
      p1r(2) = 0.d0
      p1r(3) = ea*beta1

      p2r(0) =  eb
      p2r(1) =  0.d0
      p2r(2) =  0.d0
      p2r(3) = -eb*beta2

      abig = ei**2 + masses(3)**2 - masses(4)**2
      bbig = -2.d0 * ei
      cbig = 0.d0
      arg  = abig**2*bbig**2-masses(3)**2*bbig**2*(bbig**2-cbig**2)

      p1mod = abig*cbig + sqrt(arg)
      p1mod = p1mod / (bbig**2 - cbig**2)

      e1    = sqrt(masses(3)**2 + p1mod**2)
      beta3 = p1mod/e1

      p3mod = sqrt(tridot(p3r,p3r))
      p4mod = sqrt(tridot(p4r,p4r))

      p3r(0) = e1
      p3r(1) = e1*beta3 * p3r(1)/p3mod
      p3r(2) = e1*beta3 * p3r(2)/p3mod
      p3r(3) = e1*beta3 * p3r(3)/p3mod

      p4r(0) = ei - p3r(0)
      p4r(1) = -p3r(1)
      p4r(2) = -p3r(2)
      p4r(3) = -p3r(3)
      return
      end
*******************
**********************
      subroutine maptoone(is,bigq,p3,p4,q,p1r,p2r,p3r,p4r,qr)
      implicit double precision (a-h,o-z)
      dimension bigq(0:3),p3(0:3),p4(0:3)
      dimension p1r(0:3),p2r(0:3),p3r(0:3),p4r(0:3)
      dimension q(0:3),p(0:3),qr(0:3),ptmp(0:3),ptmp2(0:3)
      double precision masses(4)
      character*2 fs
      common/finalstate/fs
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      common/momentainitial/pin1(0:3),pin2(0:3)
      common/counter_mapptoone/icountmto
      data icountmto /0/
      icountmto = icountmto + 1
! is = 1 q is initial state photon
! is = 0 q is final state photon
! This is identical to WP
      masses(1) = ame
      masses(2) = ame
      masses(3) = ame
      masses(4) = ame
      if (fs.eq.'gg') then
         masses(3) = 0.d0
         masses(4) = 0.d0
      endif
      if (fs.eq.'mm'.or.fs.eq.'mr') then
         masses(3) = ammu
         masses(4) = ammu
      endif
      if (fs.eq.'pp'.or.fs.eq.'pi') then
         masses(3) = ampi
         masses(4) = ampi
      endif
      shat = dot(bigq,bigq)
      if (is.eq.1) then
         do k = 0,3
            p(k) = p3(k)+p4(k)
         enddo
         call new_boost(p,p3,p3r,1)
         call new_boost(p,p4,p4r,1)
         e = sqrt(shat)/2.d0

         ei   = 2.d0*e
         abig = ei**2 + masses(3)**2 - masses(4)**2
         bbig = -2.d0 * ei
         cbig = 0.d0
         arg  = abig**2*bbig**2-masses(3)**2*bbig**2*(bbig**2-cbig**2)

         p1mod = abig*cbig + sqrt(arg)
         p1mod = p1mod / (bbig**2 - cbig**2)

         e1    = sqrt(masses(3)**2 + p1mod**2)
         beta3 = p1mod/e1

         p3mod = sqrt(tridot(p3r,p3r))
         p4mod = sqrt(tridot(p4r,p4r))

         p3r(0) = e1
         p3r(1) = e1*beta3 * p3r(1)/p3mod
         p3r(2) = e1*beta3 * p3r(2)/p3mod
         p3r(3) = e1*beta3 * p3r(3)/p3mod

         p4r(0) = ei - p3r(0)
         p4r(1) = -p3r(1)
         p4r(2) = -p3r(2)
         p4r(3) = -p3r(3)
         ! p3r p4r to be intended in the bigq frame

         do k = 0,3
            p(k)    = bigq(k)+q(k)
            ptmp(k) = pin1(k)+pin2(k)-q(k)
         enddo

         scale = sqrt(dot(bigq,bigq)/dot(ptmp,ptmp))

         do k = 0,3
            qr(k) = scale*q(k)
            ptmp(k) = pin1(k)+pin2(k)
         enddo

         e = sqrt(dot(ptmp,ptmp))/2.d0*scale

         ei = 2.d0*e
         ea = (ei**2 + masses(1)**2 -masses(2)**2)/2.d0/ei
         eb = ei - ea
         beta1 = sqrt(1.d0 - masses(1)**2/ea**2)
         beta2 = sqrt(1.d0 - masses(2)**2/eb**2)

         beta1 = sqrt(1.d0 - masses(1)**2/ea**2)
         beta2 = sqrt(1.d0 - masses(2)**2/eb**2)

         p1r(0) = ea
         p1r(1) = 0.d0
         p1r(2) = 0.d0
         p1r(3) = ea*beta1

         p2r(0) = eb
         p2r(1) = 0.d0
         p2r(2) = 0.d0
         p2r(3) = -eb*beta2

         do k = 0,3
            ptmp(k) = p1r(k)+p2r(k)-qr(k)
         enddo
 !        call new_boost(ptmp,qr,qr,1)
         call new_boost(ptmp,p3r,p3r,-1)
         call new_boost(ptmp,p4r,p4r,-1)
      else

         e=sqrt(shat)/2.d0

         ei = 2.d0*e
         ea = (ei**2 + masses(1)**2 -masses(2)**2)/2.d0/ei
         eb = ei - ea
         beta1 = sqrt(1.d0 - masses(1)**2/ea**2)
         beta2 = sqrt(1.d0 - masses(2)**2/eb**2)

         beta1 = sqrt(1.d0 - masses(1)**2/ea**2)
         beta2 = sqrt(1.d0 - masses(2)**2/eb**2)

         p1r(0) = ea
         p1r(1) = 0.d0
         p1r(2) = 0.d0
         p1r(3) = ea*beta1

         p2r(0) =  eb
         p2r(1) =  0.d0
         p2r(2) =  0.d0
         p2r(3) = -eb*beta2

         do k = 0,3
            ptmp(k) = p3(k)+p4(k)
         enddo

         call new_boost(ptmp,p3,p3r,1)
         call new_boost(ptmp,p4,p4r,1)
         call new_boost(ptmp,q,qr,1)

         do k = 0,3
            p(k)    = bigq(k)-q(k)
            ptmp(k) = p3(k)+p4(k)+q(k)
         enddo

         scale = sqrt(dot(bigq,bigq)/dot(ptmp,ptmp))

         do k = 0,3
            qr(k)   = scale*qr(k)
            ptmp(k) = p4(k)+p3(k)
         enddo

         e = sqrt(dot(ptmp,ptmp))/2.d0*scale

         ei   =  2.d0*e
         abig =  ei**2 + masses(3)**2 - masses(4)**2
         bbig = -2.d0 * ei
         cbig =  0.d0
         arg  =  abig**2*bbig**2-masses(3)**2*bbig**2*(bbig**2-cbig**2)

         p1mod = abig*cbig + sqrt(arg)
         p1mod = p1mod / (bbig**2 - cbig**2)

         e1    = sqrt(masses(3)**2 + p1mod**2)
         beta3 = p1mod/e1

         p3mod = sqrt(tridot(p3r,p3r))
         p4mod = sqrt(tridot(p4r,p4r))

         p3r(0) = e1
         p3r(1) = e1*beta3 * p3r(1)/p3mod
         p3r(2) = e1*beta3 * p3r(2)/p3mod
         p3r(3) = e1*beta3 * p3r(3)/p3mod

         p4r(0) = ei - p3r(0)

         p4r(1) = -p3r(1)
         p4r(2) = -p3r(2)
         p4r(3) = -p3r(3)
         ! p3r p4r to be intended in the current p frame

         do k = 0,3
            ptmp(k) = p3r(k)+p4r(k)+qr(k)
         enddo

         call new_boost(ptmp,p3r,p3r,1)
         call new_boost(ptmp,p4r,p4r,1)
         call new_boost(ptmp,qr,qr,1)
      endif
      return
      end




*****************MAP ROUTINE MAURO MORETTI

c***********************************************************************
      subroutine map_mauro(pclin,pclout,mssin,mssout,nout,pin,pout)
c***********************************************************************
      implicit none
c
c     INPUT: PCLIN(4,2), initial state clusters momentum == initial state
c            particle momentum MINUS the momentum of all photons clustered
c            with the particle;
c            PCLOUT(4,NOUT), final state clusters momentum == final state
c            particle momentum PLUS the momentum of all photons clustered
c            with the particle;
c            MSSIN(2), initial state particle masses
c            MSSOUT(NOUT), final state particle masses
c            NOUT number of outcoming particles (after clustering) N.B.
c                 used to dimension various arrays, should be a parameter
c                 in the calling routine
c
c     OUTPUT: PIN(0:3,2)     momentum of initial partons
c             POUT(0:3,NOUT) momentum of final partons
c
c                   convenction for momentum: p(4)==(px,py,pz,p0)
c
      integer nout
      real*8 pclin(4,2),pclout(4,nout),mssin(2),mssout(nout)
      real*8 poutm(0:3,2),pinm(0:3,2)
      real*8 pin(4,2),pout(4,nout),c1,c2,dlt,ppfsq(nout),c0,cms(4)
      real*8 dlt1,dlt2,fct1,fct2,fct,tric

c
      real*8 intrp

      parameter (intrp=1.d0) ! parameter to adjust initial state momenta.
c                              it interpolates linearly between
c                              INTERP=0 == initial partons keep the same
c                              momentum as the initial clusters, center of
c                              of mass energy of initial clusters 'slightly'
c                              affected
c                              INTERP=1 == initial partons keep the same
c                              center of mass energy of initial clusters,
c                              center of mass momentum of initial clusters
c                              slightly affected
c                              Any value of INTERP of order one affects kinematical
c                              invariants at order KT^2, KT being a measure of
c                              photons acollinearity. The approximate dynamics
c                              is accurate up to KT terms and thus all choices are
c                              equivalent. Varying INTERP could provide an handle
c                              to assess the impact of the approximation.
c                              The statement about the accuracy of the mapping
c                              being accurate up to KT^2 terms can be shown
c                              to be true for one emission onto a 2->2 process.
c                              It is REASONABLE/LIKELY it holds for more complicated
c                              setup.
c
      real*8 pis(4),ein,ppis,tmpin(4,2),tmpout(4,nout),pisrv(4),pscnsv
      real*8 pimpcns,ecmin,ecmfin,sq,acc,tmp1,tmp2,fcttot,dltold
      integer j1,j2,j3,flgb
c

      ppis=0.d0
      do j1=1,4
         pis(j1)=pclin(j1,1)+pclin(j1,2) ! initial state momentum
         if(j1.ne.4)then
            pisrv(j1)=-pis(j1)       ! for inverse boost
            ppis=ppis+abs(pis(j1))
         else
            pisrv(j1)=pis(j1)
         endif
      enddo
c
c     DBG
c         write(*,*)'initial state four momentum'
c         write(*,*)(pis(j1),j1=1,4)
c end DBG
      if(ppis.le.(1.d-40)) then    ! no ISR, no boost required
         flgb=1
         do j1=1,4
            pin(j1,1)=pclin(j1,1)
            pin(j1,2)=pclin(j1,2)
            tmpin(j1,1)=pin(j1,1)
            tmpin(j1,2)=pin(j1,2)
         enddo
      else                     ! boost to center of mass and 'adjust' initial state
c                                momenta
         flgb=-1
         sq = pis(4)**2-pis(1)**2-pis(2)**2-pis(3)**2 !invariant mass squared of the
c                                                      initial state clusters
         pscnsv=0.5d0*sqrt(sq-2.d0*(mssin(1)**2+mssin(2)**2)+
     .        (mssin(1)**2-mssin(2)**2)**2/sq) ! partons momentum required to preserve
c                                              center of mass energy
c
c     DBG
c         write(*,*)'in cluster momenta'
c         write(*,*)(pclin(j1,1),j1=1,4)
c         write(*,*)(pclin(j1,2),j1=1,4)
c end DBG
         do j1=1,2

            call boost_mauro(pis,pclin(1,j1),tmpin(1,j1)) !boost in the PIS rest frame
            if(j1.eq.1) then
               pimpcns=sqrt(tmpin(1,j1)**2+tmpin(2,j1)**2+
     .              tmpin(3,j1)**2) ! partons momentum required to preserve clusters
c                                     momentum
            endif
            do j2=1,3
               tmpin(j2,j1)=tmpin(j2,j1)*
     .                  (1.d0+intrp*(pscnsv/pimpcns-1.d0))
            enddo
c     DBG
c            write(*,*)'boosted initial cluster #',j1
c            write(*,*)(tmpin(j2,j1),j2=1,4)
c end DBG
            tmpin(4,j1)=sqrt(tmpin(1,j1)**2+tmpin(2,j1)**2+
     .           tmpin(3,j1)**2+mssin(j1)**2)       !enforce mass shell
c     DBG
c            write(*,*)'boosted initial cluster #',j1,
c     .                           '  after energy adjustment'
c            write(*,*)(tmpin(j2,j1),j2=1,4)
c end DBG
         enddo
c  DBG
c         write(*,*)'in state s', pis(4)**2-pis(1)**2-pis(2)**2
c     .        -pis(3)**2
c         write(*,*)'adjusted in state s',(tmpin(4,1)+tmpin(4,2))**2-
c     .        (tmpin(1,1)+tmpin(1,2))**2-(tmpin(3,1)+tmpin(3,2))**2
c     .        -(tmpin(2,1)+tmpin(2,2))**2
c end DBG
      endif
c
c     Building a set of final state momenta that preserves the angular distribution
c     of final state clusters
c

      ecmin=tmpin(4,1)+tmpin(4,2)
      ecmfin=0.d0
      if(flgb.eq.-1) then
         do j1=1,nout           ! 'adjust' final state momenta
            call boost_mauro(pis,pclout(1,j1),tmpout(1,j1)) ! boost in the PIS rest frame
            tmpout(4,j1)=sqrt(tmpout(1,j1)**2+tmpout(2,j1)**2+
     .           tmpout(3,j1)**2+mssout(j1)**2) !enforce mass shell
            ecmfin=ecmfin+tmpout(4,j1)
         enddo
      else
         do j1=1,nout
            do j2=1,3
               tmpout(j2,j1)=pclout(j2,j1)
            enddo
            tmpout(4,j1)=sqrt(tmpout(1,j1)**2+tmpout(2,j1)**2
     .           +tmpout(3,j1)**2+mssout(j1)**2)
            ecmfin=ecmfin+tmpout(4,j1)
         enddo
      endif
c     DBG
c      write(*,*)'input',(pclout(j1,1),j1=1,4)
c      write(*,*)'output',(tmpout(j1,1),j1=1,4)
c      write(*,*)'input',(pclout(j1,2),j1=1,4)
c      write(*,*)'output',(tmpout(j1,2),j1=1,4)
c      write(*,*)'adjusted in state energy',ecmin
c      write(*,*)'adjusted out state energy',ecmfin
c end DBG
c
c     momentum is now conserved (and 0 since we are in the rest frame), but energy
c     of initial and final state is different.
c     We adjust final state momenta as pf -> pf*fct to ensure energy conservation.
c     With many particles and different masses fct cannot be determined analitically
c     we iterate a second order expansion in fct to achieve the desired accuracy
c
      j1=0
      acc=abs(ecmin-ecmfin)/(ecmin+ecmfin)
      do j2=1,nout
         ppfsq(j2)=tmpout(1,j2)**2+tmpout(2,j2)**2+tmpout(3,j2)**2
      enddo
      fcttot=1.d0
      dltold=0.d0
c     DBG
c      write(*,*)'acc',acc,'  ppfsq',(ppfsq(j2),j2=1,nout)
c end DBG
      do while((j1.le.20).and.acc.ge.1.d-13)
         j1=j1+1
         c1=0.d0
         c2=0.d0
         do j2=1,nout
            c1=c1+ppfsq(j2)/sqrt(ppfsq(j2)+mssout(j2)**2)
            c2=c2+0.5d0*mssout(j2)**2*
     .                     ppfsq(j2)/sqrt(ppfsq(j2)+mssout(j2)**2)**3
         enddo
         c0=-ecmin+ecmfin
         dlt=c1**2-4.d0*c0*c2
c     DBG
c         write(*,*)'dlt',dlt
c end DBG
         if(dlt.lt.0.d0) then
            fct=1.d0-0.5d0*dltold
            dltold=0.5d0*dltold               !should ensure a sort of bisection
         else
            dlt=sqrt(dlt)
            dlt1=0.5d0/c2*(-c1+dlt)
            dlt2=0.5d0/c2*(-c1-dlt)
            fct1=1.d0+dlt1
            fct2=1.d0+dlt2
            tmp1=0.d0
            tmp2=0.d0
c     DBG
c            write(*,*)'fct1, fct2',fct1,fct2
c end DBG
            do j2=1,nout
               tmp1=tmp1+sqrt((fct1**2*ppfsq(j2)+mssout(j2)**2))
               tmp2=tmp2+sqrt((fct2**2*ppfsq(j2)+mssout(j2)**2))
            enddo
c     DBG
c            write(*,*)'tmp1, tmp2, ecmin',tmp1,tmp2,ecmin
c end DBG
            if(abs(tmp1-ecmin).lt.abs(tmp2-ecmin)) then
               fct=fct1
               dltold=dlt1
            else
               fct=fct2
               dltold=dlt2
            endif
         endif
         fcttot=fcttot*fct
c     DBG
c         write(*,*)'fct, fcttot',fct,fcttot
c end DBG
         ecmfin=0.d0
         do j2=1,nout
            ppfsq(j2)=ppfsq(j2)*fct**2
            ecmfin=ecmfin+sqrt(mssout(j2)**2+ppfsq(j2))
         enddo
         acc=abs(ecmin-ecmfin)/(ecmin+ecmfin)
c     DBG
c         write(*,*)'ecmfin,ecmin,acc',ecmfin,ecmin,acc
c end DBG
      enddo
c
      ecmfin=0.d0
      do j1=1,nout
         do j2=1,3
            tmpout(j2,j1)=fcttot*tmpout(j2,j1)
         enddo
         tmpout(4,j1)=sqrt(mssout(j1)**2+tmpout(1,j1)**2
     .        +tmpout(2,j1)**2+tmpout(3,j1)**2)
         ecmfin=ecmfin+tmpout(4,j1)
      enddo
c     DBG
c      write(*,*)'j1,ecmin,ecmfin',j1,ecmin,ecmfin
c end DBG
c
      if(j1.gt.20) then
         write(*,*)'failed prescribed accuracy in subroutin MAP'
         write(*,*)'pclin'
         write(*,*)pclin
         write(*,*)'pclout'
         write(*,*)pclout
      endif
c
c     final refinement to achieve real*8 accuracy on momentum conservation
      pscnsv=0.5d0*sqrt(ecmfin**2-2.d0*(mssin(1)**2+mssin(2)**2)+
     .     (mssin(1)**2-mssin(2)**2)**2/ecmfin**2) ! partons momentum required to
c                                                    match final state
c                                                    center of mass energy
      ppis=sqrt(tmpin(1,1)**2+tmpin(2,1)**2+tmpin(3,1)**2)
      do j1=1,3
         tmpin(j1,1)=tmpin(j1,1)*pscnsv/ppis
         tmpin(j1,2)=tmpin(j1,2)*pscnsv/ppis
      enddo
      tmpin(4,1)=sqrt(mssin(1)**2+pscnsv**2)
      tmpin(4,2)=sqrt(mssin(2)**2+pscnsv**2)
c     DBG
c      write(*,*)'in state momentum 1',(tmpin(j1,1),j1=1,4)
c      write(*,*)'in state momentum 2',(tmpin(j1,2),j1=1,4)
c      write(*,*)'in state momentum',(tmpin(j1,1)+tmpin(j1,2),j1=1,4)
c      write(*,*)'out state momentum',(tmpout(j1,1)+tmpout(j1,2),j1=1,4)
c end DBG
c     DBG
c         stop
c end DBG
c
      if(flgb.eq.-1) then       !back to the lab frame. NB, if INTRP is not 1
c                                the boost of the fs will be different from the
c                                clusters' one, better check we are not losing
c                                accuracy, maybe PISRV(4) needs to be changed
c                                WARNING !!!!
c
         do j1=1,2
            call boost_mauro(pisrv,tmpin(1,j1),pin(1,j1))
         enddo
         do j1=1,nout
            call boost_mauro(pisrv,tmpout(1,j1),pout(1,j1))
         enddo
      else
         do j1=1,4
            pin(j1,1)=tmpin(j1,1)
            pin(j1,2)=tmpin(j1,2)
            do j2=1,nout
               pout(j1,j2)=tmpout(j1,j2)
            enddo
         enddo
      endif
c

      cms=pin(:,1)+pin(:,2)

      if(abs(cms(1)).ge.1d-20.or.abs(cms(2)).ge.1d-20) then
         call boost_mauro(cms,pin(:,1),pin(:,1))
         call boost_mauro(cms,pin(:,2),pin(:,2))
         do j2=1,nout
            call boost_mauro(cms,pout(:,j2),pout(:,j2))
         enddo
      endif
      return
      end

c***********************************************************************
      subroutine boost_mauro(pboost,pin,pout)
c***********************************************************************
      implicit none
c
c     INPUT: PBOOST(4) (px,py,pz,p0), the routine perform a boost which
c     brings PBOOST in the rest frame (NB it keeps the transverse
c                                      component of PIN untouched);
c            PIN(4), four momentum to be boosted
c     OUTPUt POUT(4), boosted PIN
c
      real*8 pboost(4),pin(4)
      real*8 pout(4)
c
      real*8 mb,pt(3),pl(3),plpb,pi,ppl,chb,shb,pb,pin4
      integer j1
c
      pb=pboost(3)**2+pboost(2)**2+pboost(1)**2
      mb=pboost(4)**2-pb
      if (mb.le.0.d0) then
         write(*,*)'mb <=0 in subroutine BOOST'
         stop
      endif
      mb=sqrt(mb)
      pb=sqrt(pb)
c
      pi=sqrt(pin(1)**2+pin(2)**2+pin(3)**2)
      ppl=(pin(1)*pboost(1)+pin(2)*pboost(2)+pin(3)*pboost(3))/(pi*pb)
      do j1=1,3
         pl(j1)=pboost(j1)*ppl/pb*pi
         pt(j1)=pin(j1)-pl(j1)
      enddo
c
      ppl=ppl*pi
      chb=pboost(4)/mb
      shb=-pb/mb

      pin4=pin(4)   ! pin e pout possono essere lo stesso array
      pout(4)=chb*pin4+shb*ppl
      do j1=1,3
         pout(j1)=pt(j1)+pl(j1)*(chb*ppl+shb*pin4)/ppl
      enddo
      return
      end
c***********************************************************************





      subroutine maptoone_rad(pin1cl,pin2cl,p1cl,p2cl,q,closeto,
     >			      ind,pin1br,pin2br,p1br,p2br,qbr)
      implicit double precision (a-h,o-z)
      parameter (nout5=3)
      parameter (nout6=4)
      dimension pclb(4,0:3),pcla(4,0:3)
      dimension q(0:3),p1(0:3),p2(0:3),p3(0:3),p4(0:3),qq(0:3)
      integer ind,is
      dimension pin1cl(0:3),pin2cl(0:3),p1cl(0:3),p2cl(0:3)
      dimension qclm(0:3),qclp(0:3),pmapin(4,2),pmapout(4,3)
      dimension pmapout6(4,4),qa(0:3),vz(0:3)
      dimension pin1cl1(4),pin2cl1(4),p1cl1(4),p2cl1(4),qcl(4)
      dimension pclin(4,2),pclout(4,3),pin(4,2),pout(4,3),pout6(4,4)
      dimension pin1br(0:3),pin2br(0:3),p1br(0:3),p2br(0:3),qbr(0:3)
      double precision massesin(2),massesout(3),massesout6(4)
      common/finalstate/fs
      character*2 fs
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      common/momentainitial/pin1(0:3),pin2(0:3)

!#####here i fill some variables i need in the mapping
	massesin(1)=ame
	massesin(2)=ame
	massesout(1)=ame
	massesout(2)=ame
	massesout(3)=0d0
	massesout6(1)=ame
	massesout6(2)=ame
	massesout6(3)=0d0
	massesout6(4)=0d0

	if(fs.eq.'mr'.or.fs.eq.'mm') then
		massesout(1)=ammu
		massesout(2)=ammu
		massesout6(1)=ammu
		massesout6(2)=ammu
	elseif(fs.eq.'pr'.or.fs.eq.'pp') then
		massesout(1)=ampi
		massesout(2)=ampi
		massesout6(1)=ampi
		massesout6(2)=ampi
	endif
!IF QCLM IS ZERO THEN THE MAPPING ROUTINE OF MAURO WORKS PERFECTLY, ALL THE ADDITIONAL PHOTONS W.R.T. THE SIGNAL ONE ARE EXTERNAL, HENCE MUST BE CLUSTERED ON THE EXTERNAL LEGS
        if(ind.eq.1) then
           call conv_mauro(pin1cl,pin2cl,p1cl,p2cl,q,pin,pout)

           call map_mauro(pin,pout,massesin,massesout,
     >          nout5,pmapin,pmapout)

           call conv_mom(pmapin,pmapout,pin1br,pin2br,p1br,p2br,qbr)
           if (pin1br(1)**2+pin1br(2)**2.gt.0.d0) then
              vz = pin1br
              call rot(1,vz,pin1br,pin1br)
              call rot(1,vz,pin2br,pin2br)
              call rot(1,vz,p1br,p1br)
              call rot(1,vz,p2br,p2br)
              call rot(1,vz,qbr,qbr)
              pin1br(1:2) = 0.d0
              pin2br(1:2) = 0.d0
           endif
           return
        endif

! ON THE OTHER HAND IF THE PHOTONS ARE INTERNAL W.R.T. THE SIGNAL ONE, CARLO MAPPING WORKS BETTER
      if(ind.eq.2) then
        is=0
        if(closeto.eq.1.or.closeto.eq.2) is=1

	qq=pin1cl+pin2cl-is*(q)

        call maptoone(is,qq,p1cl,p2cl,q,
     .        pin1br,pin2br,p1br,p2br,qbr)

	return
      endif



      return
      end



      subroutine maptotwo_rad(pin1cl,pin2cl,p1cl,p2cl,q,q1,
     >                     pin1br,pin2br,p1br,p2br,qbr,q1br)
      implicit double precision (a-h,o-z)
      parameter (nout5=3)
      parameter (nout6=4)
      dimension pclb(4,0:3),pcla(4,0:3)
      dimension q(0:3),p1(0:3),p2(0:3),p3(0:3),p4(0:3),q1(0:3)
      integer ind,is
      dimension pin1cl(0:3),pin2cl(0:3),p1cl(0:3),p2cl(0:3)
      dimension qclm(0:3),qclp(0:3),pmapin(4,2),pmapout(4,3)
      dimension pmapout6(4,4),qa(0:3)
      dimension pin1cl1(4),pin2cl1(4),p1cl1(4),p2cl1(4),qcl(4)
      dimension pclin(4,2),pclout(4,3),pin(4,2),pout(4,3),pout6(4,4)
      dimension pin1br(0:3),pin2br(0:3),p1br(0:3),p2br(0:3),qbr(0:3)
      dimension q1br(0:3)
      double precision massesin(2),massesout(3),massesout6(4)
      common/finalstate/fs
      character*2 fs
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      common/momentainitial/pin1(0:3),pin2(0:3)

!#####here i fill some variables i need in the mapping
	massesin(1)=ame
	massesin(2)=ame
	massesout(1)=ame
	massesout(2)=ame
	massesout(3)=0d0
	massesout6(1)=ame
	massesout6(2)=ame
	massesout6(3)=0d0
	massesout6(4)=0d0

	if(fs.eq.'mr'.or.fs.eq.'mm') then
		massesout(1)=ammu
		massesout(2)=ammu
		massesout6(1)=ammu
		massesout6(2)=ammu
	elseif(fs.eq.'pr'.or.fs.eq.'pp') then
		massesout(1)=ampi
		massesout(2)=ampi
		massesout6(1)=ampi
		massesout6(2)=ampi
	endif

 	call conv_mom_mauro(pin1cl,pin(:,1))
        call conv_mom_mauro(pin2cl,pin(:,2))
        call conv_mom_mauro(p1cl,pout6(:,1))
        call conv_mom_mauro(p2cl,pout6(:,2))
        call conv_mom_mauro(q,pout6(:,3))
        call conv_mom_mauro(q1,pout6(:,4))

******QUI MAPPO
        call map_mauro(pin,pout6,massesin,massesout6,
     >       nout6,pmapin,pmapout6)

        call conv_mom_mauro1(pmapin(:,1),pin1br)
        call conv_mom_mauro1(pmapin(:,2),pin2br)
        call conv_mom_mauro1(pmapout6(:,1),p1br)
        call conv_mom_mauro1(pmapout6(:,2),p2br)
        call conv_mom_mauro1(pmapout6(:,3),qbr)
        call conv_mom_mauro1(pmapout6(:,4),q1br)





      return
      end



c======================================================================
c     mapnmap: wrapper of map_mauro for generic nmap.
c     INPUT  (convention (0:3) = (E,px,py,pz)):
c        pin1cl,pin2cl,p1cl,p2cl : momenta of the 4 clusters
c        qkeep(1..nmap,0:3)      : kept photons
c        nmap                    : number of kept photons (<=40)
c        xm                      : electron mass
c     OUTPUT (same convention):
c        pin1bt,pin2bt,p1bt,p2bt : mapped momenta
c        qph2(1..nmap,0:3)       : mapped photons
c     map_mauro convention: p(4) = (px,py,pz,E), arrays (4,*).
c     Final-state order in map_mauro: p1, p2, photon 1..nmap.
c======================================================================
      subroutine mapnmap(pin1cl,pin2cl,p1cl,p2cl,qkeep,nmap,
     >     pin1br,pin2br,p1br,p2br,qph2)
      implicit none
      integer nmap
      real*8 pin1cl(0:3),pin2cl(0:3),p1cl(0:3),p2cl(0:3)
      real*8 qkeep(40,0:3)
      real*8 pin1br(0:3),pin2br(0:3),p1br(0:3),p2br(0:3)
      real*8 qph2(40,0:3)
      integer maxout
      parameter (maxout=42)
      real*8 pin(4,2),pout(4,maxout),pmapin(4,2),pmapout(4,maxout)
      real*8 massesin(2),massesout(maxout)
      real*8 tmp(0:3)
      integer nout,i,mu
      character*2 fs
      common/finalstate/fs
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      real*8 ampi
      common/hparam/ampi
      real*8 vz(0:3)
      real*8 vref(0:3)
      nout = 2 + nmap

      massesin(1)  = ame
      massesin(2)  = ame
      massesout(1) = ame
      massesout(2) = ame
      do i=1,nmap
         massesout(2+i) = 0.d0
      enddo
      if (fs.eq.'mr'.or.fs.eq.'mm') then
         massesout(1) = ammu
         massesout(2) = ammu
      elseif (fs.eq.'pr'.or.fs.eq.'pp'.or.fs.eq.'pi') then
         massesout(1) = ampi
         massesout(2) = ampi
      endif

      call conv_mom_mauro(pin1cl,pin(:,1))
      call conv_mom_mauro(pin2cl,pin(:,2))
      call conv_mom_mauro(p1cl,pout(:,1))
      call conv_mom_mauro(p2cl,pout(:,2))
      do i=1,nmap
         do mu=0,3
            tmp(mu) = qkeep(i,mu)
         enddo
         call conv_mom_mauro(tmp,pout(:,2+i))
      enddo

c     ******  QUI MAPPO
      call map_mauro(pin,pout,massesin,massesout,nout,pmapin,pmapout)

      call conv_mom_mauro1(pmapin(:,1),pin1br)
      call conv_mom_mauro1(pmapin(:,2),pin2br)
      call conv_mom_mauro1(pmapout(:,1),p1br)
      call conv_mom_mauro1(pmapout(:,2),p2br)
      do i=1,nmap
         call conv_mom_mauro1(pmapout(:,2+i),tmp)
         do mu=0,3
            qph2(i,mu) = tmp(mu)
         enddo
      enddo

c     fascio 1 lungo +z (map_mauro restituisce il CM ma con i fasci inclinati)
c      Ruoto tutti i momenti nel sistema in cui l'asse z e'
c     lungo pin1br, con la routine rot gia' presente in routines.F
c     (rot copia l'ingresso prima di scrivere, quindi pin=pout va bene)

      do mu=0,3
         vref(mu) = pin1br(mu)
      enddo
      call rot(1,vref,pin1br,pin1br)
      call rot(1,vref,pin2br,pin2br)
      call rot(1,vref,p1br,p1br)
      call rot(1,vref,p2br,p2br)
      do i=1,nmap
         do mu=0,3
            tmp(mu) = qph2(i,mu)
         enddo
         call rot(1,vref,tmp,tmp)
         do mu=0,3
            qph2(i,mu) = tmp(mu)
         enddo
      enddo
      return
      end


*----------ROUTINE TO GET MOMENTA THAT SATISFY SHELL TO 4-PLE PRECISION--------*
      subroutine shellquadn(p1,p2,p3,p4,qph,nph,p1q,p2q,p3q,p4q,qphq)
      implicit none
      integer nph, i, k

      ! Ingresso: REAL*8 con indice (0:3)
      real*8  p1(0:3), p2(0:3), p3(0:3), p4(0:3)

      ! Uscita: REAL*16 con indice (0:3)
      real*16 p1q(0:3), p2q(0:3), p3q(0:3), p4q(0:3)
      integer imaxph,ii
      parameter (imaxph = 40)
      real*16 qphq(imaxph,0:3)
      real*8  qph(imaxph,0:3)

      double precision ame, ammu, convfac, alpha, pi, ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi

      real*16 me2, mp2, ebeam, pbeam
      real*16 Q(0:3), mq2, mq
      real*16 p3_in(0:3), p3_star(0:3), p3_star_vec(1:3)
      real*16 e3_star, p3_star_mag, mod3_star, n3_star(1:3)
      real*16 q_dot_p3, q_dot_p3star, p3_star_0, modq

      qphq = 0.d0
      me2 = (ame*1.q0)**2
      mp2 =  me2

      ! 1. STATO INIZIALE (p1q, p2q) ON-SHELL
      ebeam = (p1(0)*1.q0 + p2(0)*1.q0) / 2.q0
      pbeam = sqrt(max(0.q0, ebeam**2 - me2))

      p1q(0) = ebeam
      p1q(1) = 0.q0
      p1q(2) = 0.q0
      p1q(3) = pbeam

      p2q(0) = ebeam
      p2q(1) = 0.q0
      p2q(2) = 0.q0
      p2q(3) = -pbeam

      ! 2. FOTONI (qphq) ON-SHELL (m = 0)
      Q(0) = p1q(0) + p2q(0)
      Q(1) = 0.q0
      Q(2) = 0.q0
      Q(3) = 0.q0

      do k = 1, nph
         qphq(k,0) = qph(k,0)*1.q0
         modq = sqrt((qph(k,1)*1.q0)**2 +
     &               (qph(k,2)*1.q0)**2 +
     &               (qph(k,3)*1.q0)**2)

         if (modq .gt. 0.q0) then
            qphq(k,1) = qphq(k,0) * (qph(k,1)*1.q0 / modq)
            qphq(k,2) = qphq(k,0) * (qph(k,2)*1.q0 / modq)
            qphq(k,3) = qphq(k,0) * (qph(k,3)*1.q0 / modq)
         else
            qphq(k,1) = 0.q0
            qphq(k,2) = 0.q0
            qphq(k,3) = 0.q0
         endif

         Q(0) = Q(0) - qphq(k,0)
         Q(1) = Q(1) - qphq(k,1)
         Q(2) = Q(2) - qphq(k,2)
         Q(3) = Q(3) - qphq(k,3)
      enddo

      ! 3. SISTEMA RESIDUO Q = p3 + p4
      mq2 = Q(0)**2 - Q(1)**2 - Q(2)**2 - Q(3)**2
      if (mq2 .le. 4.q0*mp2) return
      mq = sqrt(mq2)

      ! 4. BOOST DI P3 NEL REST FRAME DI Q
      p3_in(0) = p3(0)*1.q0
      p3_in(1) = p3(1)*1.q0
      p3_in(2) = p3(2)*1.q0
      p3_in(3) = p3(3)*1.q0

      q_dot_p3  = Q(1)*p3_in(1) + Q(2)*p3_in(2) + Q(3)*p3_in(3)
      p3_star_0 = (Q(0)*p3_in(0) - q_dot_p3) / mq

      p3_star_vec(1) = p3_in(1) - (p3_in(0) + p3_star_0)/(Q(0)+mq)*Q(1)
      p3_star_vec(2) = p3_in(2) - (p3_in(0) + p3_star_0)/(Q(0)+mq)*Q(2)
      p3_star_vec(3) = p3_in(3) - (p3_in(0) + p3_star_0)/(Q(0)+mq)*Q(3)

      mod3_star = sqrt(p3_star_vec(1)**2 +
     &                 p3_star_vec(2)**2 +
     &                 p3_star_vec(3)**2)

      if (mod3_star .gt. 0.q0) then
         n3_star(1) = p3_star_vec(1) / mod3_star
         n3_star(2) = p3_star_vec(2) / mod3_star
         n3_star(3) = p3_star_vec(3) / mod3_star
      else
         n3_star(1) = 0.q0
         n3_star(2) = 0.q0
         n3_star(3) = 1.q0
      endif

      e3_star     = mq / 2.q0
      p3_star_mag = sqrt(max(0.q0, e3_star**2 - mp2))

      p3_star(0) = e3_star
      p3_star(1) = p3_star_mag * n3_star(1)
      p3_star(2) = p3_star_mag * n3_star(2)
      p3_star(3) = p3_star_mag * n3_star(3)

      ! 5. BOOST INVERSO DI P3Q E CHIUSURA DI P4Q
      q_dot_p3star = Q(1)*p3_star(1) + Q(2)*p3_star(2) + Q(3)*p3_star(3)

      p3q(0) = (Q(0)*p3_star(0) + q_dot_p3star) / mq
      p3q(1) = p3_star(1) + (p3_star(0) + p3q(0))/(Q(0) + mq) * Q(1)
      p3q(2) = p3_star(2) + (p3_star(0) + p3q(0))/(Q(0) + mq) * Q(2)
      p3q(3) = p3_star(3) + (p3_star(0) + p3q(0))/(Q(0) + mq) * Q(3)

      p4q(0) = Q(0) - p3q(0)
      p4q(1) = Q(1) - p3q(1)
      p4q(2) = Q(2) - p3q(2)
      p4q(3) = Q(3) - p3q(3)

      return
      end

*----------ROUTINE TO GET MOMENTA THAT SATISFY SHELL TO 4-PLE PRECISION--------*
      subroutine shellquad(p1,p2,p3,p4,k,p1q,p2q,p3q,p4q,kq)
      implicit none
      real*8  p1(0:3),p2(0:3),p3(0:3),p4(0:3),k(0:3)
      real*16 p1q(0:3),p2q(0:3),p3q(0:3),p4q(0:3),kq(0:3)
      double precision ame,ammu,convfac,alpha,pi,ame2,ampi2,ampi
      real*16 mp2,me2,c1,c2,cq,phi1,phi2,phiq,modp3,modp4,modq
      real*16 cm,cp,phim,phip,modp1,modp2
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      external qdot
      real*16 qdot
      external dot
      real*8 dot
      integer i
      mp2 = (ampi*1.q0)*(ampi*1.q0)
      me2 = (ame*1.q0)*(ame*1.q0)

!      print*,dot(p1,p3)
!!!!!!!!!!!CALCOLO IL TH E PHI DI P3 E P4
      modp1  = 0.q0
      do i=1,3
         modp1=modp1+p1(i)*1.q0*p1(i)*1.q0
      enddo

      cm     =  sign(sqrt(p1(3)*1.q0*p1(3)*1.q0/modp1),p1(3)*1.q0)

      modp2  =  0.q0

      do i=1,3
         modp2=modp2+p2(i)*1.q0*p2(i)*1.q0
      enddo

      cp     =  sign(sqrt(p2(3)*1.q0*p2(3)*1.q0/modp2),p2(3)*1.q0)

      modp3  = 0.q0
      do i=1,3
         modp3=modp3+p3(i)*1.q0*p3(i)*1.q0
      enddo

      c1     =  sign(sqrt(p3(3)*1.q0*p3(3)*1.q0/modp3),p3(3)*1.q0)
!     print*,'cos1',c1

      modp4  = 0.q0
      do i=1,3
         modp4=modp4+p4(i)*1.q0*p4(i)*1.q0
      enddo

      c2     =  sign(sqrt(p4(3)*1.q0*p4(3)*1.q0/modp4),p4(3)*1.q0)

      modq   =  k(0)*1.q0
      cq     =  k(3)*1.q0/modq

      phim   =  atan2(p1(2)*1.q0,p1(1)*1.q0)
      phip   =  atan2(p2(2)*1.q0,p2(1)*1.q0)
      phi1   =  atan2(p3(2)*1.q0,p3(1)*1.q0)
      phi2   =  atan2(p4(2)*1.q0,p4(1)*1.q0)
      phiq   =  atan2(k(2)*1.q0,k(1)*1.q0)

      p3q(0) = p3(0)*1.q0
      modp3  = p3q(0)*sqrt(1.q0-mp2/p3q(0)**2)
      p3q(1) = modp3*sqrt(1.q0-c1**2)*cos(phi1)*1.q0
      p3q(2) = modp3*sqrt(1.q0-c1**2)*sin(phi1)*1.q0
      p3q(3) = modp3*c1

      p4q(0) = p4(0)*1.q0
      modp4  = p4q(0)*sqrt(1.q0-mp2/p4q(0)**2)
      p4q(1) = modp4*sqrt(1.q0-c2**2)*cos(phi2)*1.q0
      p4q(2) = modp4*sqrt(1.q0-c2**2)*sin(phi2)*1.q0
      p4q(3) = modp4*c2

!      kq(0)  = (p1q(0)+p2q(0)-p3q(0)-p4q(0))*1.q0
      modq  = kq(0)
      kq(1) = -p3q(1)-p4q(1)
      kq(2) = -p3q(2)-p4q(2)
      kq(3) = -p3q(3)-p4q(3)
      kq(0) = sqrt(kq(1)**2+kq(2)**2+kq(3)**2)


      if((p1(1).eq.0.d0).and.(p1(2).eq.0.d0)) then
         cm   = 1.d0
         phip = 0.d0
      endif

      p1q(0) = (kq(0)+p3q(0)+p4q(0))/2.q0
      modp1  = p1q(0)*sqrt(1.q0-me2/p1q(0)**2)
      p1q(1) = modp1*sqrt(1.q0-cm**2)*cos(phim)*1.q0
      p1q(2) = modp1*sqrt(1.q0-cm**2)*sin(phim)*1.q0
      p1q(3) = modp1*cm

      p2q(0) = p1q(0)
      p2q(1) = -p1q(1)
      p2q(2) = -p1q(2)
      p2q(3) = -p1q(3)

!      print*,qdot(p1q,p3q)
      return
      end






c======================================================================
c     ordphel
c     Puts in positions 1 and 2 of qphord the two photons that matter
c     most for the helicity sum (the two FARTHEST from the four charged
c     legs); the others follow, in their original order.  qph is not
c     modified.
c
c     INPUT : p1,p2 initial and p3,p4 final charged momenta (0:3)=
c             (E,px,py,pz), physical (E>0); qph(40,0:3); ng
c     OUTPUT: qphord(40,0:3)  reordered copy
c             iperm(k)        index in qph of the photon now k-th
c
c     Score of photon k: s_k = min_j 2 p_j.q_k / P(x_j)
c       P(x) = (1+(1-x)^2)/x ;  x = w/E_j (j=1,2)  x = w/(E_j+w) (j=3,4)
c       an initial leg with w >= E_j cannot emit it and is skipped.
c     Chosen: the two largest scores (ties: lower label).  It depends
c     on the momenta only.  ng<=2: order unchanged.
c======================================================================
      subroutine ordphel(p1,p2,p3,p4,qph,ng,qphord)
      implicit none
      integer maxph
      parameter (maxph=40)
      integer ng,iperm(maxph)
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      real*8 qph(maxph,0:3),qphord(maxph,0:3)
      real*8 pj(0:3,4),sc(maxph),b1,b2,q(0:3),w,x,pf,d,smin
      integer n,k,j,mu,i1,i2,i
      iperm = 0
      n = min(ng,maxph)
      do mu=0,3
         pj(mu,1)=p1(mu)
         pj(mu,2)=p2(mu)
         pj(mu,3)=p3(mu)
         pj(mu,4)=p4(mu)
      enddo
      do k=1,n
         do mu=0,3
            q(mu)=qph(k,mu)
         enddo
         w = q(0)
         smin = 1.d300
         do j=1,4
            if (j.le.2) then
               if (w.ge.pj(0,j)) goto 10
               x = w/pj(0,j)
            else
               x = w/(pj(0,j)+w)
            endif
            pf = max((1.d0+(1.d0-x)**2)/x,1.d-30)
            d = 2.d0*(pj(0,j)*w-pj(1,j)*q(1)-pj(2,j)*q(2)
     >           -pj(3,j)*q(3))/pf
            smin = min(smin,d)
 10         continue
         enddo
         sc(k) = smin
      enddo
      i1 = 0
      i2 = 0
      b1 = -1.d0
      do k=1,n
         if (i1.eq.0.or.sc(k).gt.b1) then
            b1 = sc(k)
            i1 = k
         endif
      enddo
      b2 = -1.d0
      do k=1,n
         if (k.ne.i1) then
            if (i2.eq.0.or.sc(k).gt.b2) then
               b2 = sc(k)
               i2 = k
            endif
         endif
      enddo
      if (n.le.2) then
         i1 = 1
         i2 = 2
      endif
      iperm(1) = i1
      i = 1
      if (n.ge.2) then
         iperm(2) = i2
         i = 2
      endif
      do k=1,n
         if (k.ne.i1.and.k.ne.i2) then
            i = i+1
            iperm(i) = k
         endif
      enddo
      do k=1,n
         do mu=0,3
            qphord(k,mu) = qph(iperm(k),mu)
         enddo
      enddo
      return
      end








