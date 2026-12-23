*
      subroutine closest_BCK(ng,qph,p1,p2,p3,p4,q1,q2,q3,q4,iclose)
      implicit double precision (a-h,o-z)
      parameter (maxph = 40)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      dimension q1(0:3),q2(0:3),q3(0:3),q4(0:3)
      character*2 fs
      common/finalstate/fs
      dimension qph(maxph,0:3)
      dimension iclose(maxph)
      integer emission(maxph)
      common/radpattern/nph(4)

      do k = 1,maxph
         iclose(k) = 0
      enddo

      do k = 0,3
         q1(k) = 0.d0
         q2(k) = 0.d0
         q3(k) = 0.d0
         q4(k) = 0.d0
      enddo

      p1modmu = 1.d0/sqrt(tridot(p1,p1))
      p2modmu = 1.d0/sqrt(tridot(p2,p2))
      p3modmu = 1.d0/sqrt(tridot(p3,p3))
      p4modmu = 1.d0/sqrt(tridot(p4,p4))

      do k = 1,ng
c---
         if (k.le.nph(1)) emission(k) = 1
         if (k.gt.nph(1).and.k.le.(nph(1)+nph(2))) emission(k) = 2
         if (k.gt.(nph(1)+nph(2)).and.k.le.(nph(1)+nph(2)+nph(3)))
     .        emission(k) = 3
         if (k.gt.(nph(1)+nph(2)+nph(3))) emission(k) = 4
c---
         do i = 0,3
            q(i) = qph(k,i)
         enddo
         c1 = tridot(p1,q)*p1modmu/q(0)
         c2 = tridot(p2,q)*p2modmu/q(0)
         c3 = tridot(p3,q)*p3modmu/q(0)
         c4 = tridot(p4,q)*p4modmu/q(0)

         if (fs.eq.'ee'.or.fs.eq.'mm'.or.fs.eq.'pp'
     .       .or.fs.eq.'mr'.or.fs.eq.'er') then
            if (c1.gt.c2.and.c1.gt.c3.and.c1.gt.c4) iclose(k) = 1
            if (c2.gt.c1.and.c2.gt.c3.and.c2.gt.c4) iclose(k) = 2
            if (c3.gt.c2.and.c3.gt.c1.and.c3.gt.c4) iclose(k) = 3
            if (c4.gt.c1.and.c4.gt.c2.and.c4.gt.c3) iclose(k) = 4
         elseif (fs.eq.'gg'.or.fs.eq.'pi') then
            if (c1.gt.c2) iclose(k) = 1
            if (c2.gt.c1) iclose(k) = 2
         endif
!!!
ccc         iclose(k) = emission(k)
!!!
         ic = iclose(k)
         if (ic.eq.1) then
            do j = 0,3
               q1(j) = q1(j) + q(j)
            enddo
         endif
         if (ic.eq.2) then
            do j = 0,3
               q2(j) = q2(j) + q(j)
            enddo
         endif
         if (ic.eq.3) then
            do j = 0,3
               q3(j) = q3(j) + q(j)
            enddo
         endif
         if (ic.eq.4) then
            do j = 0,3
               q4(j) = q4(j) + q(j)
            enddo
         endif
      enddo
      return
      end

*************************
     	subroutine cluster_ang(nchrg,pchrg,nphot,pphot,nsftcll,idxclst,
     .                        idphtme)
c*********************************************************************
      implicit none
c
c     clustered according to angle
c
c            momentum entries p==(px,py,px,p0)
c     INPUT: NCHRG, number of charged particles
c            PCHRG, momentum of charged particles
c            NPHOT, number of final state photons
c            PPHOT, momentum of final state photons
c            NSFTCLL, number of "soft-collinear" photons to be clustered,
c                    the number of matrix element photon will be NPHOT-NSFTCLL
c                 notice that NCHRG,NPHOT,NSFTCLL enter into matirces dimension
c                 should be PARAMETERS in the calling routines
c     OUTPUT: IDXCLST(21,nchrg), IDXCLST(1,J)== # of photons clustered
c                                with particle J,  IDXCLST(L,J)== label of
c                                the photons clustered with the J-th particle
c             IDPHTME(NPHOT-NSFTCLL), labels of unclustered photons
c
      integer nchrg,nphot,nsftcll
      integer idxclst(21,nchrg),idphtme(nphot-nsftcll)
      real*8 pchrg(4,nchrg),pphot(4,nphot)
c
      integer nme,j1,j2,idsftcll(nsftcll),j3,id
      real*8 pclst(4,nchrg),enmepht(nphot-nsftcll),cs,cstmp
      real*8 ppchrg(nchrg)
      logical lg
c
      if(nsftcll.gt.20) then
         write(*,*)'too many soft photons, update array dimension'
         stop
      endif
c
c     finding the hard photons
c
      nme=nphot-nsftcll
      do j1=1,nme
         enmepht(j1)=0.d0
      enddo
c
c     DBG
c      write(*,*)'photon momenta'
c      do j1=1,nphot
c         write(*,*)(pphot(j2,j1),j2=1,4)
c      enddo
c end DBG
c
      do j1=1,nphot
         lg=.true.
         do j2=1,nme
            if( (pphot(4,j1).gt.enmepht(j2)).and.lg) then
               do j3=nme,j2+1,-1
                  enmepht(j3)=enmepht(j3-1)
                  idphtme(j3)=idphtme(j3-1)
               enddo
               enmepht(j2)=pphot(4,j1)
               idphtme(j2)=j1
               lg=.false.
            endif
         enddo
      enddo
      j3=0
      do j1=1,nphot
         lg=.true.
         do j2=1,nme
            if(idphtme(j2).eq.j1) lg=.false.
         enddo
         if(lg) then
            j3=j3+1
            idsftcll(j3)=j1
         endif
      enddo
c     DBG
c      write(*,*)'enmepht',(enmepht(j1),j1=1,nme)
c      write(*,*)'idphtme',(idphtme(j1),j1=1,nme)
c      write(*,*)'idsftcll',(idsftcll(j1),j1=1,nsftcll)
c end DBG
c
c     clustering the soft photons
c
      do j1=1,nchrg
         ppchrg(j1)=sqrt(pchrg(1,j1)**2+pchrg(2,j1)**2+pchrg(3,j1)**2)
         idxclst(1,j1)=0
      enddo
      do j1=1,nsftcll
         id=idsftcll(j1)
c     DBG
c         write(*,*)'id',id
c     end DBG
         cs=0.d0
         do j2=1,nchrg
            cstmp=( pchrg(1,j2)*pphot(1,id)+pchrg(2,j2)*pphot(2,id)+
     .           pchrg(3,j2)*pphot(3,id) )/ppchrg(j2)
c     DBG
c            write(*,*)'cstmp',cstmp
c     end DBG
            if(cstmp.gt.cs) then
               j3=j2
               cs=cstmp
            endif
         enddo
c     DBG
c         write(*,*)'j3',j3
c     end DBG
         idxclst(1,j3)= idxclst(1,j3)+1
         idxclst(idxclst(1,j3)+1,j3)=id
c     DBG
c         write(*,*)'j3',j3
c         write(*,*)'idx',idxclst(1,j3)
c     end DBG
      enddo
c
c     DBG
c      write(*,*)'pchrg'
c      do j1=1,nchrg
c         write(*,*)(pchrg(j2,j1),j2=1,4)
c      enddo
c      write(*,*)'ppchrg',(ppchrg(j1),j1=1,nchrg)
c      write(*,*)'idxclst'
c      do j1=1,nchrg
c         write(*,*)idxclst(1,j1)
c         write(*,*)(idxclst(j2,j1),j2=1,idxclst(1,j1)+1)
c      enddo
c      stop
c     end DBG
      return
      end

************************************************************
************* tentative maptotwo subroutine ****************
************************************************************

      subroutine maptotwo(is,bigq,p3,p4,q1,q2,p1r,p2r,p3r,p4r,q1r,q2r)
      implicit none
      integer is, icountmto, icountmtt
      real*8 bigq(0:3),p3(0:3),p4(0:3),p1r(0:3),p2r(0:3),p3r(0:3)
      real*8 p4r(0:3),q1r(0:3),q2r(0:3),pin1(0:3),pin2(0:3), ptmp(0:3)
      real *8 scale, q1(0:3),q2(0:3),abig,arg,bbig,beta1,beta2,beta3
      real*8 cbig,e,e1,ea,eb,ei,p1mod,p3mod,p4mod,tridot,p(0:3)
      real*8 masses(4), ame, ammu, convfac,alpha,pi,ampi
      character*2 fs
      common/finalstate/fs
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      common/momentainitial/pin1,pin2
      common/counter_mapptoone/icountmto
      data icountmto /0/
      common/counter_mapptotwo/icountmtt
      data icountmtt /0/
      real*8 shat, dot
      external dot
      external tridot
      integer i
      icountmtt = icountmtt + 1
! is = 1  q1,q2 are two initial state photons
! is = 0  q1,q2 are two final state photons
! is = 10 q1 is initial and q2 is final
! is = 11 q2 is initial and q1 is final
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
      if (fs.eq.'pp'.or.fs.eq.'pi'.or.fs.eq.'pr') then
         masses(3) = ampi
         masses(4) = ampi
      endif

      shat = dot(bigq,bigq)

      if(is.eq.1) then ! two photons come from the is
         do i=0,3
            p(i) = p3(i) + p4(i)
         enddo
         call new_boost(p,p3,p3r,1)
         call new_boost(p,p4,p4r,1)

         e = sqrt(shat)/2.d0
         ei = 2.d0 * e
         abig = ei**2 + masses(3)**2 - masses(4)**2
         bbig = -2.d0 * ei
         cbig = 0.d0
         arg  = abig**2*bbig**2 - masses(3)**2*bbig**2*(bbig**2-cbig**2)

         p1mod = abig * cbig + sqrt(arg)
         p1mod = p1mod / (bbig**2 - cbig**2)

         e1    = sqrt(masses(3)**2 + p1mod**2)
         beta3 = p1mod / e1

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

         do i = 0,3
            ptmp(i) = pin1(i) + pin2(i) - q1(i) - q2(i)
         enddo

         scale = sqrt(dot(bigq,bigq)/dot(ptmp,ptmp))

         do i = 0,3
            q1r(i) = scale * q1(i)
            q2r(i) = scale * q2(i)
            ptmp(i) = pin1(i) + pin2(i)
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

         do i = 0,3
            ptmp(i) = p1r(i) + p2r(i) - q1r(i) - q2r(i)
         enddo

         call new_boost(ptmp,p3r,p3r,-1)
         call new_boost(ptmp,p4r,p4r,-1)

c$$$         print*, '++ is ++'
c$$$         print*, p1r
c$$$         print*, p2r
c$$$         print*, p3r
c$$$         print*, p4r
c$$$         print*, q1r
c$$$         print*, q2r
c$$$         print*, '-- is --'


!     two photons come from the fs
!     OR
!     one comes from is and one from fs
      elseif(is.eq.0.or.is.eq.10.or.is.eq.11) then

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

         do i = 0,3
            ptmp(i) = p3(i)+p4(i)
         enddo

         call new_boost(ptmp,p3,p3r,1)
         call new_boost(ptmp,p4,p4r,1)
         call new_boost(ptmp,q1,q1r,1)
         call new_boost(ptmp,q2,q2r,1)

         do i = 0,3
            p(i)    = bigq(i)-q1(i)-q2(i)
            ptmp(i) = p3(i)+p4(i)+q1(i)+q2(i)
         enddo

         scale = sqrt(dot(bigq,bigq)/dot(ptmp,ptmp))

         do i = 0,3
            q1r(i)   = scale*q1r(i)
            q2r(i)   = scale*q2r(i)
            ptmp(i)  = p3(i)+p4(i)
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

         do i = 0,3
            ptmp(i) = p3r(i)+p4r(i)+q1r(i)+q2r(i)
         enddo

         call new_boost(ptmp,p3r,p3r,1)
         call new_boost(ptmp,p4r,p4r,1)
         call new_boost(ptmp,q1r,q1r,1)
         call new_boost(ptmp,q2r,q2r,1)

c$$$  	 print*, '++ fs ++'
c$$$	 print*, p1r
c$$$         print*, p2r
c$$$         print*, p3r
c$$$         print*, p4r
c$$$         print*, q1r
c$$$         print*, q2r
c$$$         print*, '-- fs --'

      endif
c$$$
c$$$      elseif(is.eq.10) then     ! one photon comes from is and one from fs
c$$$
c$$$         do i=0,3
c$$$            ptmp(i) = pin1(i) + pin2(i) - q1(i)
c$$$         enddo
c$$$         scale = sqrt((dot(bigq,bigq))/dot(ptmp,ptmp))
c$$$
c$$$	 do i=0,3
c$$$            q1r(i) = scale*q1(i)
c$$$            ptmp(i) = pin1(i) + pin2(i) - q1(i)
c$$$         enddo
c$$$
c$$$         e=sqrt(dot(ptmp,ptmp))/2.d0
c$$$
c$$$         ei = 2.d0*e
c$$$         ea = (ei**2 + masses(1)**2 -masses(2)**2)/2.d0/ei
c$$$         eb = ei - ea
c$$$         beta1 = sqrt(1.d0 - masses(1)**2/ea**2)
c$$$         beta2 = sqrt(1.d0 - masses(2)**2/eb**2)
c$$$
c$$$         beta1 = sqrt(1.d0 - masses(1)**2/ea**2)
c$$$         beta2 = sqrt(1.d0 - masses(2)**2/eb**2)
c$$$
c$$$         p1r(0) = ea
c$$$         p1r(1) = 0.d0
c$$$         p1r(2) = 0.d0
c$$$         p1r(3) = ea*beta1
c$$$
c$$$         p2r(0) =  eb
c$$$         p2r(1) =  0.d0
c$$$         p2r(2) =  0.d0
c$$$         p2r(3) = -eb*beta2
c$$$
c$$$         do i = 0,3
c$$$            ptmp(i) = p3(i)+p4(i) + q1(i)
c$$$         enddo
c$$$         call new_boost(ptmp,p3,p3r,1)
c$$$         call new_boost(ptmp,p4,p4r,1)
c$$$         call new_boost(ptmp,q2,q2r,1)
c$$$
c$$$         do i=0,3
c$$$            ptmp(i) = p3(i) + p4(i) + q2(i)! +q1(i)
c$$$         enddo
c$$$         scale = sqrt((dot(bigq,bigq))/dot(ptmp,ptmp))
c$$$
c$$$         print*, 'scale10', scale
c$$$
c$$$         do i=0,3
c$$$            q2r(i) = q2r(i) * scale
c$$$            ptmp(i) = p3(i) + p4(i) !+q2(i)
c$$$         enddo
c$$$
c$$$         e = sqrt(dot(ptmp,ptmp))/2.d0*scale
c$$$
c$$$         ei   =  2.d0*e
c$$$         abig =  ei**2 + masses(3)**2 - masses(4)**2
c$$$         bbig = -2.d0 * ei
c$$$         cbig =  0.d0
c$$$         arg  =  abig**2*bbig**2-masses(3)**2*bbig**2*(bbig**2-cbig**2)
c$$$
c$$$         p1mod = abig*cbig + sqrt(arg)
c$$$         p1mod = p1mod / (bbig**2 - cbig**2)
c$$$
c$$$         e1    = sqrt(masses(3)**2 + p1mod**2)
c$$$         beta3 = p1mod/e1
c$$$
c$$$         p3mod = sqrt(tridot(p3r,p3r))
c$$$         p4mod = sqrt(tridot(p4r,p4r))
c$$$
c$$$         p3r(0) = e1
c$$$         p3r(1) = e1*beta3 * p3r(1)/p3mod
c$$$         p3r(2) = e1*beta3 * p3r(2)/p3mod
c$$$         p3r(3) = e1*beta3 * p3r(3)/p3mod
c$$$
c$$$         p4r(0) = ei - p3r(0)
c$$$         p4r(1) = -p3r(1)
c$$$         p4r(2) = -p3r(2)
c$$$         p4r(3) = -p3r(3)
c$$$
c$$$         do i = 0,3
c$$$            ptmp(i) = p3r(i)+p4r(i)+q2r(i)
c$$$         enddo
c$$$
c$$$         call new_boost(ptmp,p3r,p3r,1)
c$$$         call new_boost(ptmp,p4r,p4r,1)
c$$$         call new_boost(ptmp,q2r,q2r,1)
c$$$
c$$$      elseif (is.eq.11) then    ! one photon comes from fs and one from is
c$$$
c$$$         do i=0,3
c$$$            ptmp(i) = pin1(i) + pin2(i) - q2(i)
c$$$         enddo
c$$$         scale = sqrt((dot(bigq,bigq))/dot(ptmp,ptmp))
c$$$
c$$$         do i=0,3
c$$$            q2r(i) = scale*q2(i)
c$$$            ptmp(i) = pin1(i) + pin2(i)
c$$$         enddo
c$$$
c$$$         e=sqrt(dot(ptmp,ptmp))/2.d0
c$$$
c$$$         ei = 2.d0*e
c$$$         ea = (ei**2 + masses(1)**2 -masses(2)**2)/2.d0/ei
c$$$         eb = ei - ea
c$$$         beta1 = sqrt(1.d0 - masses(1)**2/ea**2)
c$$$         beta2 = sqrt(1.d0 - masses(2)**2/eb**2)
c$$$
c$$$         beta1 = sqrt(1.d0 - masses(1)**2/ea**2)
c$$$         beta2 = sqrt(1.d0 - masses(2)**2/eb**2)
c$$$
c$$$         p1r(0) = ea
c$$$         p1r(1) = 0.d0
c$$$         p1r(2) = 0.d0
c$$$         p1r(3) = ea*beta1
c$$$
c$$$         p2r(0) =  eb
c$$$         p2r(1) =  0.d0
c$$$         p2r(2) =  0.d0
c$$$         p2r(3) = -eb*beta2
c$$$
c$$$         do i = 0,3
c$$$            ptmp(i) = p3(i)+p4(i)
c$$$         enddo
c$$$         call new_boost(ptmp,p3,p3r,1)
c$$$         call new_boost(ptmp,p4,p4r,1)
c$$$         call new_boost(ptmp,q1,q1r,1)
c$$$
c$$$
c$$$         do i=0,3
c$$$            ptmp(i) = p3(i) + p4(i) + q1(i)
c$$$         enddo
c$$$         scale = sqrt((dot(bigq,bigq))/dot(ptmp,ptmp))
c$$$
c$$$         print*, 'scale11',scale
c$$$
c$$$         do i=0,3
c$$$            q1r(i) = q1r(i) * scale
c$$$            ptmp(i) = p3(i) + p4(i)
c$$$         enddo
c$$$
c$$$         e = sqrt(dot(ptmp,ptmp))/2.d0*scale
c$$$
c$$$         ei   =  2.d0*e
c$$$         abig =  ei**2 + masses(3)**2 - masses(4)**2
c$$$         bbig = -2.d0 * ei
c$$$         cbig =  0.d0
c$$$         arg  =  abig**2*bbig**2-masses(3)**2*bbig**2*(bbig**2-cbig**2)
c$$$
c$$$         p1mod = abig*cbig + sqrt(arg)
c$$$         p1mod = p1mod / (bbig**2 - cbig**2)
c$$$
c$$$         e1    = sqrt(masses(3)**2 + p1mod**2)
c$$$         beta3 = p1mod/e1
c$$$
c$$$         p3mod = sqrt(tridot(p3r,p3r))
c$$$         p4mod = sqrt(tridot(p4r,p4r))
c$$$
c$$$         p3r(0) = e1
c$$$         p3r(1) = e1*beta3 * p3r(1)/p3mod
c$$$         p3r(2) = e1*beta3 * p3r(2)/p3mod
c$$$         p3r(3) = e1*beta3 * p3r(3)/p3mod
c$$$
c$$$         p4r(0) = ei - p3r(0)
c$$$         p4r(1) = -p3r(1)
c$$$         p4r(2) = -p3r(2)
c$$$         p4r(3) = -p3r(3)
c$$$
c$$$         do i = 0,3
c$$$            ptmp(i) = p3r(i)+p4r(i)+q1r(i)
c$$$         enddo
c$$$
c$$$         call new_boost(ptmp,p3r,p3r,1)
c$$$         call new_boost(ptmp,p4r,p4r,1)
c$$$         call new_boost(ptmp,q1r,q1r,1)
c$$$
c$$$      endif

      return
      end

************************************************************
********** end of tentative maptotwo subroutine ************
************************************************************


      subroutine maptozero_BCK(p1,p2,p3,p4,p1r,p2r,p3r,p4r)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      dimension p1r(0:3),p2r(0:3),p3r(0:3),p4r(0:3)
      dimension q(0:3),p(0:3)

      do k=0,3
         q(k) = p1(k) + p2(k)
         p(k) = p3(k) + p4(k)
      enddo

      call new_boost(p,p3,p3r,1)
      call new_boost(p,p4,p4r,1)

      amel = sqrt(dot(p3,p3))

      sshat = sqrt(dot(q,q)) ! invariant

      p3mod = sqrt(tridot(p3r,p3r))
      p4mod = sqrt(tridot(p4r,p4r))

      e = sshat/2.d0
      beta = sqrt(1.d0 - amel**2/e**2)

      p1r(0) = e
      p1r(1) = 0.d0
      p1r(2) = 0.d0
      p1r(3) = e*beta

      p2r(0) =  e
      p2r(1) =  0.d0
      p2r(2) =  0.d0
      p2r(3) = -e*beta

      p3r(0) = e
      p3r(1) = e*beta * p3r(1)/p3mod
      p3r(2) = e*beta * p3r(2)/p3mod
      p3r(3) = e*beta * p3r(3)/p3mod

      p4r(0) = e
      p4r(1) = e*beta * p4r(1)/p4mod
      p4r(2) = e*beta * p4r(2)/p4mod
      p4r(3) = e*beta * p4r(3)/p4mod
      return
      end

*******
      subroutine maptoone_BCK(is,bigq,p3,p4,q,p1r,p2r,p3r,p4r,qr)
      implicit double precision (a-h,o-z)
      dimension bigq(0:3),p3(0:3),p4(0:3)
      dimension p1r(0:3),p2r(0:3),p3r(0:3),p4r(0:3)
      dimension q(0:3),p(0:3),qr(0:3),ptmp(0:3)
! is = 1 q is initial state photon
! is = 0 q is final state photon

      shat = dot(bigq,bigq)
      amel = sqrt(dot(p3,p3))

      if (is.eq.1) then
         do k = 0,3
            p(k) = p3(k)+p4(k)
         enddo
         call new_boost(p,p3,p3r,1)
         call new_boost(p,p4,p4r,1)
         e = sqrt(shat)/2.d0
         beta = sqrt(1.d0 - amel**2/e**2)

         p3mod = sqrt(tridot(p3r,p3r))
         p4mod = sqrt(tridot(p4r,p4r))

         p3r(0) = e
         p3r(1) = e*beta * p3r(1)/p3mod
         p3r(2) = e*beta * p3r(2)/p3mod
         p3r(3) = e*beta * p3r(3)/p3mod

         p4r(0) = e
         p4r(1) = e*beta * p4r(1)/p4mod
         p4r(2) = e*beta * p4r(2)/p4mod
         p4r(3) = e*beta * p4r(3)/p4mod
         ! p3r p4r to be intended in the bigq frame

         call new_boost(bigq,p3r,p3r,-1)
         call new_boost(bigq,p4r,p4r,-1)

         do k = 0,3
            p(k) = bigq(k)+q(k)
         enddo

         e = sqrt(dot(p,p))/2.d0
         beta = sqrt(1.d0 - amel**2/e**2)

         p1r(0) = e
         p1r(1) = 0.d0
         p1r(2) = 0.d0
         p1r(3) = e*beta

         p2r(0) = e
         p2r(1) = 0.d0
         p2r(2) = 0.d0
         p2r(3) = -e*beta

         call new_boost(p,q,qr,1)
         call new_boost(p,p3r,p3r,1)
         call new_boost(p,p4r,p4r,1)
      else
         e=sqrt(shat)/2.d0
         beta = sqrt(1.d0 - amel**2/e**2)

         p1r(0) = e
         p1r(1) = 0.d0
         p1r(2) = 0.d0
         p1r(3) = e*beta

         p2r(0) = e
         p2r(1) =  0.d0
         p2r(2) =  0.d0
         p2r(3) = -e*beta

         do k = 0,3
            p(k) = bigq(k)-q(k)
         enddo
         e = sqrt(dot(p,p))/2.d0

         do k = 0,3
            ptmp(k) = p3(k)+p4(k)
         enddo
         call new_boost(ptmp,p3,p3r,1)
         call new_boost(ptmp,p4,p4r,1)

         beta = sqrt(1.d0 - amel**2/e**2)

         p3mod = sqrt(tridot(p3r,p3r))
         p4mod = sqrt(tridot(p4r,p4r))

         p3r(0) = e
         p3r(1) = e*beta * p3r(1)/p3mod
         p3r(2) = e*beta * p3r(2)/p3mod
         p3r(3) = e*beta * p3r(3)/p3mod

         p4r(0) = e
         p4r(1) = e*beta * p4r(1)/p4mod
         p4r(2) = e*beta * p4r(2)/p4mod
         p4r(3) = e*beta * p4r(3)/p4mod
         ! p3r p4r to be intended in the current p frame
         call new_boost(p,p3r,p3r,-1)
         call new_boost(p,p4r,p4r,-1)

         call new_boost(bigq,q,qr,1)
         call new_boost(bigq,p3r,p3r,1)
         call new_boost(bigq,p4r,p4r,1)
      endif
      return
      end

c======================================================================
c     mapnmap_t: as mapnmap, but the mapping preserves the smaller |t|
c     of the t-channel (map_tchan).
c     INPUT : pin1cl,pin2cl,p1cl,p2cl  momenta of the 4 clusters
c             qkeep(1..nmap,0:3)        kept photons
c             nmap                      number of kept photons (<=40)
c     OUTPUT: pin1br,pin2br,p1br,p2br   mapped momenta
c             qph2(1..nmap,0:3)         mapped photons
c             ierrmap  0 ok
c                      1 t could not be preserved (outside the kinematic
c                        range of the mapped event) -> use the EXACT branch
c                      >1 mapping failed -> use the EXACT branch
c     Masses as in maptotwo_rad (ame, ammu, ampi according to fs).
c======================================================================
      subroutine mapnmap_t(pin1cl,pin2cl,p1cl,p2cl,qkeep,nmap,
     >     pin1br,pin2br,p1br,p2br,qph2,ierrmap)
      implicit none
      integer nmap,ierrmap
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
      elseif (fs.eq.'pr'.or.fs.eq.'pp') then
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

c     ******  QUI MAPPO (t-channel, preserves the smaller |t|)
      call map_tchan(pin,pout,massesin,massesout,nout,pmapin,pmapout,
     >     ierrmap)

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
      return
      end

********************************************************************
      subroutine closestOLD(ng,qph,p1,p2,p3,p4,q1,q2,q3,q4,iclose)
      implicit double precision (a-h,o-z)
      parameter (maxph = 40)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      dimension q1(0:3),q2(0:3),q3(0:3),q4(0:3)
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

c      p1modmu = 1.d0/sqrt(tridot(p1,p1))
c      p2modmu = 1.d0/sqrt(tridot(p2,p2))
c      p3modmu = 1.d0/sqrt(tridot(p3,p3))
c      p4modmu = 1.d0/sqrt(tridot(p4,p4))

      do k = 1,ng
c---
c         if (k.le.nph(1)) emission(k) = 1
c         if (k.gt.nph(1).and.k.le.(nph(1)+nph(2))) emission(k) = 2
c         if (k.gt.(nph(1)+nph(2)).and.k.le.(nph(1)+nph(2)+nph(3)))
c     .        emission(k) = 3
c         if (k.gt.(nph(1)+nph(2)+nph(3))) emission(k) = 4
c---
         q = qph(k,:)

c         c1 = tridot(p1,q)*p1modmu/q(0)
c         c2 = tridot(p2,q)*p2modmu/q(0)
c         c3 = tridot(p3,q)*p3modmu/q(0)
c         c4 = tridot(p4,q)*p4modmu/q(0)

         c1 = dot(p1,q)
         c2 = dot(p2,q)
         c3 = dot(p3,q)
         c4 = dot(p4,q)


         cond=(fs.eq.'mr'.or.fs.eq.'pr')
         if (fs.eq.'ee'.or.fs.eq.'mm'.or.fs.eq.'pp'
     .       .or.fs.eq.'mr'.or.fs.eq.'er'.or.fs.eq.'pr') then
            if (c1.lt.c2.and.c1.lt.c3.and.c1.lt.c4) iclose(k) = 1
            if (c2.lt.c1.and.c2.lt.c3.and.c2.lt.c4) iclose(k) = 2
            if (c3.lt.c2.and.c3.lt.c1.and.c3.lt.c4) iclose(k) = 3
            if (c4.lt.c1.and.c4.lt.c2.and.c4.lt.c3) iclose(k) = 4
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
ccc         iclose(k) = emission(k)
!!!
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

c======================================================================
c     clusterphot
c     Keeps the nmap photons "farthest" from the legs (getfarphot) and
c     absorbs all the others into the four legs (collinear/eikonal
c     approximation), looping over the photon labels as in the original
c     code.
c
c     INPUT : pin1,pin2,p1,p2   initial and final charged momenta
c             qph(40,0:3), ng   photons
c             iclose(k)         leg (1,2 initial; 3,4 final) of photon k
c             nmap              number of photons to keep
c             fs                final state ('er','mr','pr','pp')
c     OUTPUT: pin1cl,pin2cl,p1cl,p2cl  momenta of the 4 clusters
c             idx(1..nmap)      indices of the kept photons
c             qkeep(1..nmap,0:3) their momenta
c             prodomega         product of the energies of merged photons
c             prodapx,xjac,eikfull  (eikfull already divided by (ng-1)!,
c                               valid for nmap=2)
c             aaa = prodapx*prodomega
c             ierr  0 ok
c                   1 prodapx<0 (event to be discarded as in the
c                     original code, or sent to the exact branch)
c                   2 nothing to merge or nmap out of range (ng<=nmap,
c                     nmap<1, nmap>40) -> use the exact branch
c======================================================================

      subroutine clusterphot(pin1,pin2,p1,p2,qph,ng,iclose,nmap,fs,
     >     pin1cl,pin2cl,p1cl,p2cl,idx,qkeep,
     >     eikfull,prodapx,prodomega,aaa,xjac,ierr)
      implicit none
      integer ng,iclose(*),nmap,idx(*),ierr
      character*2 fs
      real*8 pin1(0:3),pin2(0:3),p1(0:3),p2(0:3),qph(40,0:3)
      real*8 pin1cl(0:3),pin2cl(0:3),p1cl(0:3),p2cl(0:3)
      real*8 qkeep(40,0:3)
      real*8 eikfull,prodapx,prodomega,aaa,xjac
      real*8 ef1,ef2,ef3,ef4,xap,apx,eiksingle,fsym
      logical keep(40)
      integer i,k,mu
      real*8 rmax,vv(4),vmin

      ierr = 0
      if (nmap.lt.1.or.nmap.gt.40.or.ng.gt.40.or.ng.le.nmap) then
         ierr = 2
         return
      endif
      call getfarphot(pin1,pin2,p1,p2,qph,ng,nmap,idx)
      do k=1,ng
         keep(k) = .false.
      enddo
      do i=1,nmap
         keep(idx(i)) = .true.
         do mu=0,3
            qkeep(i,mu) = qph(idx(i),mu)
         enddo
      enddo
      ef1 = pin1(0)
      ef2 = pin2(0)
      ef3 = p1(0)
      ef4 = p2(0)
      prodomega = 1.d0
      do k=1,ng
         if (.not.keep(k)) prodomega = prodomega*qph(k,0)
      enddo
      prodapx = 1.d0
      xjac    = 1.d0
      eikfull = 1.d0
      do mu=0,3
         pin1cl(mu) = pin1(mu)
         pin2cl(mu) = pin2(mu)
         p1cl(mu)   = p1(mu)
         p2cl(mu)   = p2(mu)
      enddo
      do k=1,ng
         if (.not.keep(k)) then
            apx = 1.d0
            if (iclose(k).eq.1) then
               xjac = xjac/ef1/2.d0
               xap  = qph(k,0)/ef1
               apx  = (1.d0 + (1.d0 - xap)**2)/xap
               apx  = apx/(1.d0 - xap)
               ef1  = ef1 - qph(k,0)
               do mu=0,3
                  pin1cl(mu) = pin1cl(mu) - qph(k,mu)
               enddo
            endif
            if (iclose(k).eq.2) then
               xjac = xjac/ef2/2.d0
               xap  = qph(k,0)/ef2
               apx  = (1.d0 + (1.d0 - xap)**2)/xap
               apx  = apx/(1.d0 - xap)
               ef2  = ef2 - qph(k,0)
               do mu=0,3
                  pin2cl(mu) = pin2cl(mu) - qph(k,mu)
               enddo
            endif
            if (iclose(k).eq.3) then
               ef3  = ef3 + qph(k,0)
               xjac = xjac/ef3/2.d0
               xap  = qph(k,0)/ef3
               apx  = (1.d0 + (1.d0 - xap)**2)/xap
               if (fs.eq.'pr'.or.fs.eq.'pp') apx = 2.d0*(1.d0-xap)/xap
               apx  = apx/(1.d0 - xap)
               do mu=0,3
                  p1cl(mu) = p1cl(mu) + qph(k,mu)
               enddo
            endif
            if (iclose(k).eq.4) then
               ef4  = ef4 + qph(k,0)
               xjac = xjac/ef4/2.d0
               xap  = qph(k,0)/ef4
               apx  = (1.d0 + (1.d0 - xap)**2)/xap
               if (fs.eq.'pr'.or.fs.eq.'pp') apx = 2.d0*(1.d0-xap)/xap
               apx  = apx/(1.d0 - xap)
               do mu=0,3
                  p2cl(mu) = p2cl(mu) + qph(k,mu)
               enddo
            endif
            prodapx = prodapx*apx
            call eikonal_factor_z('single',1,pin1,pin2,p1,p2,qph(k,:),
     >           xap,qph,eiksingle)
            eikfull = eikfull*eiksingle
            if (prodapx.lt.0.d0) then
               ierr = 1
               return
            endif
         endif
      enddo
c     symmetry factor (ng-1)!   (valid for nmap=2)
      fsym = 1.d0
      do i=2,ng-1
         fsym = fsym*dble(i)
      enddo
      eikfull = eikfull/fsym
      aaa = prodapx*prodomega
      return
      end

c======================================================================
c     map_tchan: same inputs as map_mauro, but built for a t-channel
c     process: the momentum transfer of the t-channel line is preserved
c     EXACTLY.
c
c     INPUT  (convention p(4) = (px,py,pz,E), as map_mauro)
c        pclin(4,2)     initial clusters (= partons minus merged photons)
c        pclout(4,nout) final clusters: 1,2 = charged, 3..nout = photons
c        mssin(2),mssout(nout)  masses
c        nout           number of final particles (2 <= nout <= 12)
c     OUTPUT
c        pin(4,2),pout(4,nout)  on-shell partons, 4-momentum conserved,
c                               in the SAME frame as the input
c        ierr = 0  ok, t preserved
c               1  ok but t could not be preserved (|cos| > 1: the
c                  required t is outside the kinematic range of the
c                  mapped event; the closest value is used)
c               2  no solution (below threshold / no convergence)
c               3  degenerate input (s<=0, zero momenta)
c               4  input clusters do not conserve momentum
c               5  nout out of range
c
c     Algorithm (in the rest frame of P = sum pclin):
c      1. final 3-momenta scaled by a common factor lam so that
c         sum E = sqrt(s)  (Newton on a convex function, monotone)
c      2. initial partons back to back with |p| fixed by the energy
c         W = sum E_final and the masses
c      3. t_ref = min |t(S)|, t(S) = (pclin1-pclout1-sum_S q_k)^2 over
c         the 2^(nout-2) subsets S of the photons (photons attached to
c         line 1; line 2 gives the same values).  The direction n of the
c         partons is rotated, in the plane of (original direction,
c         direction of R = pout1+sum_S q_k), by the minimal angle that
c         gives exactly t_ref.
c      4. boost back to the input frame.
c======================================================================
      subroutine map_tchan(pclin,pclout,mssin,mssout,nout,pin,pout,
     >     ierr)
      implicit none
      integer nout,ierr
      real*8 pclin(4,2),pclout(4,nout),mssin(2),mssout(nout)
      real*8 pin(4,2),pout(4,nout)
      integer maxout
      parameter (maxout=12)
      real*8 pp(4),qq(4),s,sqs,bt(3),btm(3),gm,v(4),vb(4)
      real*8 q(3,maxout),pj2(maxout),eo(maxout),cl1(3),r(3),sq(maxout)
      real*8 sump,lam,f,fp,e,dl,summ,w,pc,ei(2),k2
      real*8 d1(4),t1,tref,a(3),b(3),ee(3),n(3),d0,rr(3),rm
      real*8 cst,snt,ne,dotba,x,dmax
      integer i,j,it,imin,is,nph,ibest
      ierr = 0
      if (nout.lt.2.or.nout.gt.maxout) then
         ierr = 5
         return
      endif
c     ---- total momentum and conservation check
      do i=1,4
         pp(i) = pclin(i,1)+pclin(i,2)
         qq(i) = 0.d0
         do j=1,nout
            qq(i) = qq(i)+pclout(i,j)
         enddo
      enddo
      dmax = 0.d0
      do i=1,4
         dmax = max(dmax,abs(pp(i)-qq(i)))
      enddo
      if (.not.(dmax.le.1.d-8*abs(pp(4)))) then
         ierr = 4
         return
      endif
      s = (pp(4)-sqrt(pp(1)**2+pp(2)**2+pp(3)**2))*
     >    (pp(4)+sqrt(pp(1)**2+pp(2)**2+pp(3)**2))
      if (.not.(s.gt.0.d0)) then
         ierr = 3
         return
      endif
      sqs = sqrt(s)
      gm  = pp(4)/sqs
      do i=1,3
         bt(i)  = pp(i)/pp(4)
         btm(i) = -bt(i)
      enddo
c     ---- to the rest frame of P
      do i=1,4
         v(i) = pclin(i,1)
      enddo
      call tc_boost(bt,gm,v,vb)
      do i=1,3
         cl1(i) = vb(i)
      enddo
      k2 = cl1(1)**2+cl1(2)**2+cl1(3)**2
      if (.not.(k2.gt.0.d0)) then
         ierr = 3
         return
      endif
      do i=1,3
         cl1(i) = cl1(i)/sqrt(k2)
      enddo
      do j=1,nout
         do i=1,4
            v(i) = pclout(i,j)
         enddo
         call tc_boost(bt,gm,v,vb)
         do i=1,3
            q(i,j) = vb(i)
         enddo
      enddo
c     ---- remove the residual total momentum (round-off)
      sump = 0.d0
      do i=1,3
         r(i) = 0.d0
      enddo
      do j=1,nout
         sq(j) = sqrt(q(1,j)**2+q(2,j)**2+q(3,j)**2)
         sump  = sump+sq(j)
         do i=1,3
            r(i) = r(i)+q(i,j)
         enddo
      enddo
      if (.not.(sump.gt.0.d0)) then
         ierr = 3
         return
      endif
      do j=1,nout
         do i=1,3
            q(i,j) = q(i,j)-r(i)*sq(j)/sump
         enddo
         pj2(j) = q(1,j)**2+q(2,j)**2+q(3,j)**2
      enddo
c     ---- threshold
      summ = 0.d0
      do j=1,nout
         summ = summ+mssout(j)
      enddo
      if (.not.(summ.lt.sqs*(1.d0-1.d-14))) then
         ierr = 2
         return
      endif
      if (.not.(mssin(1)+mssin(2).lt.sqs*(1.d0-1.d-14))) then
         ierr = 2
         return
      endif
c     ---- common scale factor lam: sum E(lam) = sqrt(s)
c        F(lam) convex and increasing; Newton from the right is
c        monotone and F >= 0 at the start lam = sqs/sum|q|
      sump = 0.d0
      do j=1,nout
         sump = sump+sqrt(pj2(j))
      enddo
      lam = sqs/sump
      do it=1,200
         f  = -sqs
         fp = 0.d0
         do j=1,nout
            e = sqrt(mssout(j)**2+lam**2*pj2(j))
            f = f+e
            if (e.gt.0.d0) fp = fp+lam*pj2(j)/e
         enddo
         if (abs(f).le.1.d-15*sqs) goto 10
         if (.not.(fp.gt.0.d0)) then
            ierr = 2
            return
         endif
         dl  = f/fp
         lam = lam-dl
         if (abs(dl).le.1.d-15*lam) goto 10
      enddo
c     the energies of the partons are computed from the actual sum of
c     the final energies (w below), so a residual |f| at the round-off
c     level does not spoil the exact conservation
      if (.not.(abs(f).le.1.d-12*sqs)) then
         ierr = 2
         return
      endif
 10   continue
      w = 0.d0
      do j=1,nout
         do i=1,3
            q(i,j) = lam*q(i,j)
         enddo
         eo(j) = sqrt(mssout(j)**2+q(1,j)**2+q(2,j)**2+q(3,j)**2)
         w = w+eo(j)
      enddo
c     ---- initial partons: momentum from the energy w
      pc = 0.5d0*sqrt(w**2-2.d0*(mssin(1)**2+mssin(2)**2)+
     >     (mssin(1)**2-mssin(2)**2)**2/w**2)
      ei(1) = sqrt(mssin(1)**2+pc**2)
      ei(2) = sqrt(mssin(2)**2+pc**2)
c     ---- reference t (invariant, from the input clusters).
c        t(S) = (pclin1 - pclout1 - sum_{k in S} q_k)^2, S = subset of
c        the kept photons (those attached to line 1; line 2 gives the
c        same values with the complementary subset).  We keep the one
c        with the smallest |t| (largest propagator).
      nph   = nout-2
      ibest = -1
      tref  = 0.d0
      do is=0,2**nph-1
         do i=1,4
            d1(i) = pclin(i,1)-pclout(i,1)
         enddo
         do j=1,nph
            if (btest(is,j-1)) then
               do i=1,4
                  d1(i) = d1(i)-pclout(i,2+j)
               enddo
            endif
         enddo
         t1 = d1(4)**2-d1(1)**2-d1(2)**2-d1(3)**2
         if (ibest.lt.0.or.abs(t1).lt.abs(tref)) then
            ibest = is
            tref  = t1
         endif
      enddo
c     the same combination in the mapped event (rest frame of P):
c        D = pin1 - pout1 - sum_S q_k = (d0, pc*n - R)
c        t = d0^2 - pc^2 - |R|^2 + 2 pc |R| (n.R^)
      d0 = ei(1)-eo(1)
      do i=1,3
         rr(i) = q(i,1)
      enddo
      do j=1,nph
         if (btest(ibest,j-1)) then
            d0 = d0-eo(2+j)
            do i=1,3
               rr(i) = rr(i)+q(i,2+j)
            enddo
         endif
      enddo
      rm = sqrt(rr(1)**2+rr(2)**2+rr(3)**2)
      do i=1,3
         b(i) = cl1(i)
      enddo
      if (rm.gt.1.d-14*pc) then
         do i=1,3
            a(i) = rr(i)/rm
         enddo
         cst = (tref-d0**2+pc**2+rm**2)/(2.d0*pc*rm)
      else
c        t does not depend on the direction of the partons
         do i=1,3
            a(i) = b(i)
         enddo
         cst = 1.d0
         if (abs(d0**2-pc**2-tref).gt.1.d-6*abs(tref)) ierr = 1
      endif
      if (.not.(abs(cst).le.1.d0)) then
         ierr = 1
         if (cst.gt.1.d0) then
            cst = 1.d0
         elseif (cst.lt.-1.d0) then
            cst = -1.d0
         else
            ierr = 2
            return
         endif
      endif
      snt = sqrt(max(0.d0,(1.d0-cst)*(1.d0+cst)))
c     e = unit vector orthogonal to a, in the plane (a,b), on the side of b
      dotba = b(1)*a(1)+b(2)*a(2)+b(3)*a(3)
      do i=1,3
         ee(i) = b(i)-dotba*a(i)
      enddo
      ne = sqrt(ee(1)**2+ee(2)**2+ee(3)**2)
      if (ne.lt.1.d-9) then
c        b parallel to a: any perpendicular direction
         imin = 1
         if (abs(a(2)).lt.abs(a(imin))) imin = 2
         if (abs(a(3)).lt.abs(a(imin))) imin = 3
         do i=1,3
            ee(i) = 0.d0
         enddo
         ee(imin) = 1.d0
         x = a(imin)
         do i=1,3
            ee(i) = ee(i)-x*a(i)
         enddo
         ne = sqrt(ee(1)**2+ee(2)**2+ee(3)**2)
      endif
      do i=1,3
         ee(i) = ee(i)/ne
      enddo
c     one re-orthogonalisation
      x = ee(1)*a(1)+ee(2)*a(2)+ee(3)*a(3)
      do i=1,3
         ee(i) = ee(i)-x*a(i)
      enddo
      ne = sqrt(ee(1)**2+ee(2)**2+ee(3)**2)
      do i=1,3
         ee(i) = ee(i)/ne
         n(i)  = cst*a(i)+snt*ee(i)
      enddo
c     ---- partons and final state, back to the input frame
      do i=1,3
         v(i) = pc*n(i)
      enddo
      v(4) = ei(1)
      call tc_boost(btm,gm,v,vb)
      do i=1,4
         pin(i,1) = vb(i)
      enddo
      do i=1,3
         v(i) = -pc*n(i)
      enddo
      v(4) = ei(2)
      call tc_boost(btm,gm,v,vb)
      do i=1,4
         pin(i,2) = vb(i)
      enddo
      do j=1,nout
         do i=1,3
            v(i) = q(i,j)
         enddo
         v(4) = eo(j)
         call tc_boost(btm,gm,v,vb)
         do i=1,4
            pout(i,j) = vb(i)
         enddo
      enddo
      return
      end

c     boost of p(4) to the frame moving with velocity b (|b|<1)
      subroutine tc_boost(b,g,p,pb)
      implicit none
      real*8 b(3),g,p(4),pb(4)
      real*8 bp,c,e
      integer i
      bp = b(1)*p(1)+b(2)*p(2)+b(3)*p(3)
      e  = g*(p(4)-bp)
      c  = g*g/(g+1.d0)*bp-g*p(4)
      do i=1,3
         pb(i) = p(i)+c*b(i)
      enddo
      pb(4) = e
      return
      end

c======================================================================
c     clusterphot2  (sequential clustering, iclose is an OUTPUT)
c     Keeps the nmap photons "farthest" from the legs (getfarphot) and
c     absorbs all the others into the four legs (collinear/eikonal
c     approximation), looping over the photon labels as in the original
c     code.
c
c     INPUT : pin1,pin2,p1,p2   initial and final charged momenta
c             qph(40,0:3), ng   photons
c             nmap              number of photons to keep
c             fs                final state ('er','mr','pr','pp')
c     OUTPUT: iclose(k)         leg (1,2 initial; 3,4 final) chosen by
c                               seqcluster for the merged photons
c                               (0 for the kept ones)
c             pin1cl,pin2cl,p1cl,p2cl  momenta of the 4 clusters
c             idx(1..nmap)      indices of the kept photons (label order)
c             qkeep(1..nmap,0:3) their momenta
c             prodomega,prodapx,xjac,eikfull  (eikfull already divided
c                               by (ng-1)!, valid for nmap=2), loop in
c                               label order as in the original code
c             aaa = prodapx*prodomega
c             ierr  0 ok
c                   1 prodapx<0
c                   2 ng<=nmap, nmap out of 1..40, or seqcluster found no
c                     admissible (photon,leg) pair -> exact branch
c     No cut and no flag: which photons are merged, and on which leg, is
c     decided by seqcluster (sequential clustering).
c======================================================================
      subroutine clusterphot2(pin1,pin2,p1,p2,qph,ng,iclose,nmap,fs,
     >     pin1cl,pin2cl,p1cl,p2cl,idx,qkeep,
     >     eikfull,prodapx,prodomega,aaa,xjac,ierr)
      implicit none
      integer ng,iclose(*),nmap,idx(*),ierr
      character*2 fs
      real*8 pin1(0:3),pin2(0:3),p1(0:3),p2(0:3),qph(40,0:3)
      real*8 pin1cl(0:3),pin2cl(0:3),p1cl(0:3),p2cl(0:3)
      real*8 qkeep(40,0:3)
      real*8 eikfull,prodapx,prodomega,aaa,xjac
      real*8 ef1,ef2,ef3,ef4,xap,apx,eiksingle,fsym
      logical keep(40)
      integer i,k,mu
      ierr = 0
      if (nmap.lt.1.or.nmap.gt.40.or.ng.gt.40.or.ng.le.nmap) then
         ierr = 2
         return
      endif
      call seqcluster(pin1,pin2,p1,p2,qph,ng,nmap,iclose,keep,ierr)
      if (ierr.ne.0) then
         ierr = 2
         return
      endif
      i = 0
      do k=1,ng
         if (keep(k)) then
            i = i+1
            idx(i) = k
            do mu=0,3
               qkeep(i,mu) = qph(k,mu)
            enddo
         endif
      enddo
      ef1 = pin1(0)
      ef2 = pin2(0)
      ef3 = p1(0)
      ef4 = p2(0)
      prodomega = 1.d0
      do k=1,ng
         if (.not.keep(k)) prodomega = prodomega*qph(k,0)
      enddo
      prodapx = 1.d0
      xjac    = 1.d0
      eikfull = 1.d0
      do mu=0,3
         pin1cl(mu) = pin1(mu)
         pin2cl(mu) = pin2(mu)
         p1cl(mu)   = p1(mu)
         p2cl(mu)   = p2(mu)
      enddo
      do k=1,ng
         if (.not.keep(k)) then
            apx = 1.d0
            if (iclose(k).eq.1) then
               xjac = xjac/ef1/2.d0
               xap  = qph(k,0)/ef1
               apx  = (1.d0 + (1.d0 - xap)**2)/xap
               apx  = apx/(1.d0 - xap)
               ef1  = ef1 - qph(k,0)
               do mu=0,3
                  pin1cl(mu) = pin1cl(mu) - qph(k,mu)
               enddo
            endif
            if (iclose(k).eq.2) then
               xjac = xjac/ef2/2.d0
               xap  = qph(k,0)/ef2
               apx  = (1.d0 + (1.d0 - xap)**2)/xap
               apx  = apx/(1.d0 - xap)
               ef2  = ef2 - qph(k,0)
               do mu=0,3
                  pin2cl(mu) = pin2cl(mu) - qph(k,mu)
               enddo
            endif
            if (iclose(k).eq.3) then
               ef3  = ef3 + qph(k,0)
               xjac = xjac/ef3/2.d0
               xap  = qph(k,0)/ef3
               apx  = (1.d0 + (1.d0 - xap)**2)/xap
               if (fs.eq.'pr'.or.fs.eq.'pp') apx = 2.d0*(1.d0-xap)/xap
               apx  = apx/(1.d0 - xap)
               do mu=0,3
                  p1cl(mu) = p1cl(mu) + qph(k,mu)
               enddo
            endif
            if (iclose(k).eq.4) then
               ef4  = ef4 + qph(k,0)
               xjac = xjac/ef4/2.d0
               xap  = qph(k,0)/ef4
               apx  = (1.d0 + (1.d0 - xap)**2)/xap
               if (fs.eq.'pr'.or.fs.eq.'pp') apx = 2.d0*(1.d0-xap)/xap
               apx  = apx/(1.d0 - xap)
               do mu=0,3
                  p2cl(mu) = p2cl(mu) + qph(k,mu)
               enddo
            endif
            prodapx = prodapx*apx
            call eikonal_factor_z('single',1,pin1,pin2,p1,p2,qph(k,:),
     >           xap,qph,eiksingle)
            eikfull = eikfull*eiksingle
            if (prodapx.lt.0.d0) then
               ierr = 1
               return
            endif
         endif
      enddo
c     symmetry factor (ng-1)!   (valid for nmap=2)
      fsym = 1.d0
      do i=2,ng-1
         fsym = fsym*dble(i)
      enddo
      eikfull = eikfull/fsym
      aaa = prodapx*prodomega
      return
      end

c======================================================================
c     seqcluster: sequential (CKKW/Durham-like) clustering of the
c     photons onto the four charged legs.
c
c     Instead of measuring the distance of every photon from the BARE
c     legs once and for all, the nmerge=ng-nmap photons to be absorbed
c     are chosen ONE AT A TIME: at each step the smallest distance
c           d(k,j) = 2 p_j.q_k / P(x)
c     (P = splitting function; x=w/E_j for the initial legs, x=w/(E_j+w)
c     for the final ones) over all the not yet merged photons k and the
c     CURRENT legs j is searched, the photon is absorbed in the leg
c     (p_j -> p_j -/+ q_k) and the distances are recomputed.
c     A leg can never absorb an initial-state photon with w >= E_j.
c     Result: the photons that are kept are never collinear to a
c     cluster (the cluster has already moved when they are judged), and
c     the leg to which each merged photon is attached is the one of the
c     sequence.  No cut, no correction factor.
c
c     OUTPUT: iclose(k) for the merged photons (1,2 initial; 3,4 final),
c             keep(k)=.true. for the nmap kept photons.
c             ierr=1 if no admissible (photon,leg) pair exists.
c     Same ifisrfsr/fs options as closest.
c======================================================================
      subroutine seqcluster(pin1,pin2,p1,p2,qph,ng,nmap,
     >     iclose,keep,ierr)
      implicit none
      integer ng,nmap,iclose(*),ierr
      logical keep(*)
      real*8 pin1(0:3),pin2(0:3),p1(0:3),p2(0:3),qph(40,0:3)
      real*8 pc(0:3,4),q(0:3),d,dbest,x,pf,w
      integer step,k,j,mu,kb,jb,j1,j2
      logical merged(40)
      character*2 fs
      common/finalstate/fs
      common/radoption/ifisrfsr
      integer ifisrfsr
      ierr = 0
      do mu=0,3
         pc(mu,1)=pin1(mu)
         pc(mu,2)=pin2(mu)
         pc(mu,3)=p1(mu)
         pc(mu,4)=p2(mu)
      enddo
      do k=1,ng
         merged(k)=.false.
         iclose(k)=0
      enddo
      j1=1
      j2=4
      if (fs.eq.'mr'.or.fs.eq.'pr') then
         if (ifisrfsr.eq.10) j2=2
         if (ifisrfsr.eq.01) j1=3
      endif
      if (fs.eq.'gg'.or.fs.eq.'pi') j2=2
      do step=1,ng-nmap
         dbest=-1.d0
         kb=0
         jb=0
         do k=1,ng
            if (.not.merged(k)) then
               do mu=0,3
                  q(mu)=qph(k,mu)
               enddo
               w=q(0)
               do j=j1,j2
                  if (j.le.2) then
                     if (w.ge.pc(0,j)) goto 10
                     x=w/pc(0,j)
                  else
                     x=w/(pc(0,j)+w)
                  endif
                  if (j.ge.3.and.(fs.eq.'pr'.or.fs.eq.'pp')) then
                     pf=2.d0*(1.d0-x)/x
                  else
                     pf=(1.d0+(1.d0-x)**2)/x
                  endif
                  pf=max(pf,1.d-30)
                  d=2.d0*(pc(0,j)*w-pc(1,j)*q(1)-pc(2,j)*q(2)
     >                -pc(3,j)*q(3))/pf
                  if (dbest.lt.0.d0.or.d.lt.dbest) then
                     dbest=d
                     kb=k
                     jb=j
                  endif
 10               continue
               enddo
            endif
         enddo
         if (kb.eq.0) then
            ierr=1
            return
         endif
         merged(kb)=.true.
         iclose(kb)=jb
         do mu=0,3
            if (jb.le.2) then
               pc(mu,jb)=pc(mu,jb)-qph(kb,mu)
            else
               pc(mu,jb)=pc(mu,jb)+qph(kb,mu)
            endif
         enddo
      enddo
      do k=1,ng
         keep(k)=.not.merged(k)
      enddo
      return
      end

c     t mapping for virtual er and ee
c======================================================================
c  mapone_tcm: mapping a 1 fotone (2 -> 3) per il Bhabha radiativo.
c  Conti interni in QUADRUPLA, ingresso/uscita in doppia.
c  CONSERVA: s_hat = (pin1cl+pin2cl)^2 ; t_min sull'evento VERO su
c  tutte le assegnazioni dei fotoni alle linee ; angolo fotone-e-
c  entrante nel CM ridotto.  Liberi: E_gamma (dal cluster) e azimut del
c  leptone sul cono di t_min (il piu' vicino al cluster, con l'altro
c  t >= t_min).
c  OUTPUT nel CM dello stato iniziale mappato, pin1br lungo +z.
c  ierr = 0 ok ; 1 t_min non raggiungibile esattamente (config. piu'
c  vicina) ; >=2 input non valido: uscita NON impostata (fallback)
c======================================================================
      subroutine mapone_tcm(pin1,pin2,p1,p2,qph,ng,
     >     pin1cl,pin2cl,p1cl,p2cl,q,
     >     pin1br,pin2br,p1br,p2br,qbr,ierr)
      implicit none
      integer ng,ierr
      double precision pin1(0:3),pin2(0:3),p1(0:3),p2(0:3)
      double precision qph(40,0:3)
      double precision pin1cl(0:3),pin2cl(0:3),p1cl(0:3),p2cl(0:3)
      double precision q(0:3)
      double precision pin1br(0:3),pin2br(0:3),p1br(0:3),p2br(0:3)
      double precision qbr(0:3)
      character*2 fs
      common/finalstate/fs
      double precision ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      double precision ampi
      common/hparam/ampi
      real*16 d(0:3),t,tref,mi,mo
      real*16 a1(0:3),a2(0:3),c3(0:3),c4(0:3),ck(0:3)
      real*16 b1(0:3),b2(0:3),o3(0:3),o4(0:3),ok(0:3)
      integer is,k,mu,ngg
      ngg = min(ng,20)
      tref = -1
      do is = 0,2**ngg-1
         do mu = 0,3
            d(mu) = real(pin1(mu),16)-real(p1(mu),16)
         enddo
         do k = 1,ngg
            if (btest(is,k-1)) then
               do mu = 0,3
                  d(mu) = d(mu)-real(qph(k,mu),16)
               enddo
            endif
         enddo
         t = abs(d(0)**2-d(1)**2-d(2)**2-d(3)**2)
         if (tref.lt.0.or.t.lt.tref) tref = t
      enddo
      mi = ame
      mo = ame
      if (fs.eq.'mr'.or.fs.eq.'mm') mo = ammu
      if (fs.eq.'pr'.or.fs.eq.'pp') mo = ampi
      do mu = 0,3
         a1(mu) = pin1cl(mu)
         a2(mu) = pin2cl(mu)
         c3(mu) = p1cl(mu)
         c4(mu) = p2cl(mu)
         ck(mu) = q(mu)
      enddo
      call bhmaptcq(a1,a2,c3,c4,ck,tref,mi,mo,b1,b2,o3,o4,ok,ierr)
      if (ierr.ge.2) return
      do mu = 0,3
         pin1br(mu) = real(b1(mu),8)
         pin2br(mu) = real(b2(mu),8)
         p1br(mu)   = real(o3(mu),8)
         p2br(mu)   = real(o4(mu),8)
         qbr(mu)    = real(ok(mu),8)
      enddo
      end

      subroutine bhmaptcq(a1,a2,c3,c4,ck,tref,mi,mo,
     >     b1,b2,o3,o4,ok,ierr)
      implicit none
      integer ierr
      real*16 a1(0:3),a2(0:3),c3(0:3),c4(0:3),ck(0:3),tref,mi,mo
      real*16 b1(0:3),b2(0:3),o3(0:3),o4(0:3),ok(0:3)
      real*16 p(0:3),s,sqs,bt(3),gm,v(0:3),z(0:3),dmax
      real*16 x1(0:3),x3(0:3),x4(0:3),xk(0:3),rot(3,3),xn
      real*16 pc,eb,qq(0:3),mq2,mq,ps,bq(3),gq,e1(0:3),e2(0:3)
      real*16 u1(3),u2(3),f1(3),f2(3),c3s(0:3),kk
      real*16 tl3,tl4,ap1,ct,st,x0,psi,psic,dpl
      real*16 tth,t1,t2,y(3),tmp,cpsi
      integer i,il
      parameter (dpl = 1q-9)
      real*16 tro,dsep
      parameter (dsep = 5q-2)
      ierr = 0
      dmax = 0
      do i = 0,3
         p(i) = a1(i)+a2(i)
         dmax = max(dmax,abs(p(i)-c3(i)-c4(i)-ck(i)))
      enddo
      if (.not.(dmax.le.1q-8*abs(p(0)))) then
         print*,p(0)
         print*,dmax
         stop
         ierr = 4
         return
      endif
      s = p(0)**2-p(1)**2-p(2)**2-p(3)**2
      if (.not.(s.gt.4*mo**2.and.s.gt.4*mi**2)) then
         ierr = 3
         return
      endif
      sqs = sqrt(s)
      gm  = p(0)/sqs
      do i = 1,3
         bt(i) = p(i)/p(0)
      enddo
      call bhqbst(bt,gm,a1,x1)
      call bhqbst(bt,gm,c3,x3)
      call bhqbst(bt,gm,c4,x4)
      call bhqbst(bt,gm,ck,xk)
      call bhqrot(x1,rot)
      call bhqapr(rot,x3)
      call bhqapr(rot,x4)
      call bhqapr(rot,xk)
      eb = sqs/2
      pc = sqrt(eb**2-mi**2)
      b1(0) = eb
      b1(1) = 0
      b1(2) = 0
      b1(3) = pc
      b2(0) = eb
      b2(1) = 0
      b2(2) = 0
      b2(3) = -pc
      kk = sqrt(xk(1)**2+xk(2)**2+xk(3)**2)
      ok(0) = kk
      do i = 1,3
         ok(i) = xk(i)
      enddo
      qq(0) = sqs-kk
      do i = 1,3
         qq(i) = -ok(i)
      enddo
      mq2 = qq(0)**2-kk**2
      if (.not.(mq2.gt.4*mo**2)) then
         ierr = 2
         return
      endif
      mq = sqrt(mq2)
      ps = sqrt(mq2/4-mo**2)
      gq = qq(0)/mq
      do i = 1,3
         bq(i) = qq(i)/qq(0)
      enddo
      call bhqbst(bq,gq,b1,e1)
      call bhqbst(bq,gq,b2,e2)
      call bhqbst(bq,gq,x3,c3s)
      tl3 = abs((a1(0)-c3(0))**2-(a1(1)-c3(1))**2-(a1(2)-c3(2))**2
     >     -(a1(3)-c3(3))**2)
      tl4 = abs((a2(0)-c4(0))**2-(a2(1)-c4(1))**2-(a2(2)-c4(2))**2
     >     -(a2(3)-c4(3))**2)
      if (tl3.le.tl4) then
         il = 1
      else
         il = 2
      endif
      if (il.eq.1) then
         do i = 1,3
            f1(i) = e1(i)
            f2(i) = e2(i)
         enddo
         x0 = (-tref-mi**2-mo**2+mq*e1(0))/(2*ps)
      else
         do i = 1,3
            f1(i) = e2(i)
            f2(i) = e1(i)
         enddo
         x0 = -(-tref-mi**2-mo**2+mq*e2(0))/(2*ps)
      endif
      ap1 = sqrt(f1(1)**2+f1(2)**2+f1(3)**2)
      do i = 1,3
         u1(i) = f1(i)/ap1
      enddo
c$$$      ct = x0/ap1
c$$$      if (abs(ct).gt.1-1q-24) then
c$$$         ierr = 1
c$$$         ct = sign(1-1q-24,ct)
c$$$      endif
      ct = x0/ap1
      if (abs(ct).gt.1-1q-24) then
c     t_min non raggiungibile su questa linea: si tiene la direzione
c     del leptone del cluster (nel riposo di Q), niente cono
         ierr = 1
         tmp = sqrt(c3s(1)**2+c3s(2)**2+c3s(3)**2)
         do i = 1,3
            u1(i) = c3s(i)/tmp
         enddo
         goto 100
      endif
      st = sqrt((1-ct)*(1+ct))
      x0 = f2(1)*u1(1)+f2(2)*u1(2)+f2(3)*u1(3)
      do i = 1,3
         u2(i) = f2(i)-x0*u1(i)
      enddo
      xn = sqrt(u2(1)**2+u2(2)**2+u2(3)**2)
      if (xn.gt.1q-30*ap1) then
         do i = 1,3
            u2(i) = u2(i)/xn
         enddo
      else
         call bhqperp(u1,u2)
         xn = 0
      endif
      y(1) = u1(2)*u2(3)-u1(3)*u2(2)
      y(2) = u1(3)*u2(1)-u1(1)*u2(3)
      y(3) = u1(1)*u2(2)-u1(2)*u2(1)
      tmp = sqrt(c3s(1)**2+c3s(2)**2+c3s(3)**2)
      do i = 1,3
         z(i) = c3s(i)/tmp
      enddo
      psic = atan2(z(1)*y(1)+z(2)*y(2)+z(3)*y(3),
     >             z(1)*u2(1)+z(2)*u2(2)+z(3)*u2(3))
      if (il.eq.1) then
         t1 = -(mi**2+mo**2-mq*e2(0)-2*ps*ct*x0)
         t2 = 2*ps*st*xn
      else
         t1 = -(mi**2+mo**2-mq*e1(0)+2*ps*ct*x0)
         t2 = -2*ps*st*xn
      endif
      tro = tref*(1+dsep)
      psi = psic
      if (t1+t2*cos(psi).lt.tro) then
         if (abs(t2).gt.0) then
            cpsi = (tro-t1)/t2
c$$$      psi = psic
c$$$      if (t1+t2*cos(psi).lt.tref) then
c$$$         if (abs(t2).gt.0) then
c$$$            cpsi = (tref-t1)/t2
         else
            cpsi = 2
         endif
         if (abs(cpsi).le.1) then
            tth = acos(cpsi)
            psi = sign(tth,psic)
         else
            ierr = 1
            if (t2.ge.0) then
               psi = 0
            else
               psi = acos(-1q0)
            endif
         endif
      endif
      if (abs(sin(psi)).lt.dpl) then
         if (cos(psi).gt.0) then
            psi = dpl
         else
            psi = acos(-1q0)-dpl
         endif
      endif
      do i = 1,3
         u1(i) = ct*u1(i)+st*(cos(psi)*u2(i)+sin(psi)*y(i))
      enddo
 100  continue
c     --- leptoni nel riposo di Q e ritorno al CM
      v(0) = mq/2
      do i = 1,3
         v(i) = ps*u1(i)
      enddo
      do i = 1,3
         bq(i) = -bq(i)
      enddo
      call bhqbst(bq,gq,v,o3)
      do i = 1,3
         v(i) = -ps*u1(i)
      enddo
      call bhqbst(bq,gq,v,o4)
      end

      subroutine bhqrot(x,rot)
      implicit none
      real*16 x(0:3),rot(3,3),n(3),ax(2),xn,ca,sa
      integer i,j
      xn = sqrt(x(1)**2+x(2)**2+x(3)**2)
      do i = 1,3
         n(i) = x(i)/xn
      enddo
      do i = 1,3
         do j = 1,3
            rot(i,j) = 0
         enddo
         rot(i,i) = 1
      enddo
      ca = n(3)
      ax(1) = n(2)
      ax(2) = -n(1)
      sa = sqrt(ax(1)**2+ax(2)**2)
      if (sa.gt.0) then
         ax(1) = ax(1)/sa
         ax(2) = ax(2)/sa
         rot(1,1) = ca+(1-ca)*ax(1)*ax(1)
         rot(1,2) = (1-ca)*ax(1)*ax(2)
         rot(1,3) = sa*ax(2)
         rot(2,1) = (1-ca)*ax(2)*ax(1)
         rot(2,2) = ca+(1-ca)*ax(2)*ax(2)
         rot(2,3) = -sa*ax(1)
         rot(3,1) = -sa*ax(2)
         rot(3,2) = sa*ax(1)
         rot(3,3) = ca
      elseif (ca.lt.0) then
         rot(2,2) = -1
         rot(3,3) = -1
      endif
      end

      subroutine bhqapr(rot,x)
      implicit none
      real*16 rot(3,3),x(0:3),y(3)
      integer i
      do i = 1,3
         y(i) = rot(i,1)*x(1)+rot(i,2)*x(2)+rot(i,3)*x(3)
      enddo
      do i = 1,3
         x(i) = y(i)
      enddo
      end

      subroutine bhqperp(a,b)
      implicit none
      real*16 a(3),b(3),x
      integer i,im
      im = 1
      if (abs(a(2)).lt.abs(a(im))) im = 2
      if (abs(a(3)).lt.abs(a(im))) im = 3
      do i = 1,3
         b(i) = 0
      enddo
      b(im) = 1
      x = b(1)*a(1)+b(2)*a(2)+b(3)*a(3)
      do i = 1,3
         b(i) = b(i)-x*a(i)
      enddo
      x = sqrt(b(1)**2+b(2)**2+b(3)**2)
      do i = 1,3
         b(i) = b(i)/x
      enddo
      end

      subroutine bhqbst(bt,g,a,c)
      implicit none
      real*16 bt(3),g,a(0:3),c(0:3),bp,f
      integer i
      bp = bt(1)*a(1)+bt(2)*a(2)+bt(3)*a(3)
      c(0) = g*(a(0)-bp)
      f = g*g/(g+1)*bp-g*a(0)
      do i = 1,3
         c(i) = a(i)+f*bt(i)
      enddo
      end

