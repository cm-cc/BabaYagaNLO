*****************************************
      SUBROUTINE GAUSS01(X1, X2)
*=====================================================*
*  Generates two independent Gaussian random numbers *
*  with mean=0 and variance=1                        *
*  Method: Box-Muller transform                      *
*=====================================================*
      IMPLICIT NONE
      REAL*8 X1, X2
      REAL*8 U1, U2,u11(1),u21(1), R, THETA
      REAL*8 PI
      PARAMETER (PI = 3.14159265358979)

C     Generate two uniform random numbers in (0,1)
      call getrnd(u11,1)
      CALL getrnd(u21,1)

      u1 = u11(1)
      u2 = u21(1)
C     Box-Muller transform
      R     = SQRT( -2.0 * LOG(U1) )
      THETA = 2.0 * PI * U2

      X1 = R * COS(THETA)
      X2 = R * SIN(THETA)

      RETURN
      END

****************************

      subroutine solvesystem(E1,E2,s1,s2,Qx,Qy,phi1,phi2)
      implicit none
      real*8 E1,E2,s1,s2,Qx,Qy,phi1,phi2
      real*8 A1,A2,A3,B3,xi(1)

      A1 = E1*s1
      A2 = E2*s2
      A3 = Qx
      B3 = Qy

      call getrnd(xi,1)
      if(xi(1).le.0.5d0) then
      phi1=atan2((-A1**2 + A2**2 - A3**2 - B3**2 + (A1**4*A3**2)
     >     /(A1**2*A3**2 + A1**2*B3**2) - (A1**2*A2**2*A3**2)
     >     /(A1**2*A3**2 + A1**2*B3**2) + (A1**2*A3**4)/(A1**2*A3**2 +
     >  A1**2*B3**2) + (A1**2*A3**2*B3**2)/(A1**2*A3**2 + A1**2*B3**2) +
     >     (A1*A3*dsqrt(-(A1**6*B3**2) + 2*A1**4*A2**2*B3**2 -
     >     A1**2*A2**4*B3**2 + 2*A1**4*A3**2*B3**2 + 2*A1**2*A2**2*A3**2
     >     *B3**2 - A1**2*A3**4*B3**2 + 2.d0*A1**4*B3**4 +
     >     2*A1**2*A2**2*B3**4 - 2*A1**2*A3**2*B3**4 - A1**2*B3**6))
     >     /(A1**2*A3**2 + A1**2*B3**2))/(2.d0*A1*B3),(-(A1**3*A3) +
     >     A1*A2**2*A3 - A1*A3**3 - A1*A3*B3**2
     > -dsqrt(-(A1**6*B3**2) + 2.d0*A1**4*A2**2*B3**2 -A1**2*A2**4*B3**2
     >     + 2*A1**4*A3**2*B3**2 + 2*A1**2*A2**2*A3**2*B3**2 -
     >     A1**2*A3**4*B3**2 + 2*A1**4*B3**4 + 2*A1**2*A2**2*B3**4
     >     - 2*A1**2*A3**2*B3**4 - A1**2*B3**6))/(2.d0*(A1**2*A3**2 +
     >     A1**2*B3**2)))


      phi2=atan2(-0.5*(-A1**2 + A2**2
     >     - A3**2 + B3**2 + (A1**4*A3**2)/(A1**2*A3**2 + A1**2*B3**2)
     >     - (A1**2*A2**2*A3**2)/(A1**2*A3**2 + A1**2*B3**2) +
     >     (A1**2*A3**4)/(A1**2*A3**2 + A1**2*B3**2) +
     >     (A1**2*A3**2*B3**2)/(A1**2*A3**2 + A1**2*B3**2) +
     >     (A1*A3*Sqrt(-(A1**6*B3**2) + 2*A1**4*A2**2*B3**2 -
     >     A1**2*A2**4*B3**2 + 2*A1**4*A3**2*B3**2 + 2*A1**2*A2**2*A3**2
     >     *B3**2 - A1**2*A3**4*B3**2 + 2*A1**4*B3**4 +
     >     2*A1**2*A2**2*B3**4 - 2*A1**2*A3**2*B3**4 - A1**2*B3**6))
     >     /(A1**2*A3**2 + A1**2*B3**2))/(A2*B3),
     >     (-A3 + (A1**4*A3)/(2.*(A1**2*A3**2 + A1**2*B3**2)) -
     >     (A1**2*A2**2*A3)/(2.*(A1**2*A3**2 + A1**2*B3**2)) +
     >     (A1**2*A3**3)/(2.*(A1**2*A3**2 + A1**2*B3**2)) +
     >     (A1**2*A3*B3**2)/(2.*(A1**2*A3**2 + A1**2*B3**2)) +
     >     (A1*Sqrt(-(A1**6*B3**2) + 2*A1**4*A2**2*B3**2 -
     >     A1**2*A2**4*B3**2 + 2*A1**4*A3**2*B3**2 +
     >     2*A1**2*A2**2*A3**2*B3**2 - A1**2*A3**4*B3**2 + 2*A1**4*B3**4
     >     + 2*A1**2*A2**2*B3**4 - 2*A1**2*A3**2*B3**4 - A1**2*B3**6))
     >     /(2.*(A1**2*A3**2 + A1**2*B3**2)))/A2)

      else
      phi1 = atan2((-A1**2 + A2**2 - A3**2 - B3**2 +(A1**4*A3**2)/
     >  (A1**2*A3**2 + A1**2*B3**2) - (A1**2*A2**2*A3**2)/(A1**2*A3**2 +
     >     A1**2*B3**2) + (A1**2*A3**4)/(A1**2*A3**2 + A1**2*B3**2)
     >     + (A1**2*A3**2*B3**2)/(A1**2*A3**2 + A1**2*B3**2) -
     >     (A1*A3*dsqrt(-(A1**6*B3**2) + 2*A1**4*A2**2*B3**2 -
     >     A1**2*A2**4*B3**2 + 2*A1**4*A3**2*B3**2 +
     >   2*A1**2*A2**2*A3**2*B3**2 - A1**2*A3**4*B3**2 + 2*A1**4*B3**4 +
     >     2*A1**2*A2**2*B3**4 - 2*A1**2*A3**2*B3**4 - A1**2*B3**6))
     >     /(A1**2*A3**2 + A1**2*B3**2))/(2.d0*A1*B3),(-(A1**3*A3) +
     >     A1*A2**2*A3 - A1*A3**3 - A1*A3*B3**2 +
     >  dsqrt(-(A1**6*B3**2) + 2*A1**4*A2**2*B3**2 - A1**2*A2**4*B3**2 +
     >     2*A1**4*A3**2*B3**2 + 2*A1**2*A2**2*A3**2*B3**2 -
     >     A1**2*A3**4*B3**2 + 2*A1**4*B3**4 + 2*A1**2*A2**2*B3**4 -
     >     2*A1**2*A3**2*B3**4 - A1**2*B3**6))/(2.*(A1**2*A3**2 +
     >     A1**2*B3**2)))

      phi2=atan2(-0.5*(-A1**2 + A2**2 -
     >     A3**2 + B3**2 + (A1**4*A3**2)/(A1**2*A3**2 + A1**2*B3**2) -
     >     (A1**2*A2**2*A3**2)/(A1**2*A3**2 + A1**2*B3**2) +
     >     (A1**2*A3**4)/(A1**2*A3**2 + A1**2*B3**2) +
     >     (A1**2*A3**2*B3**2)/(A1**2*A3**2 + A1**2*B3**2) -
     >     (A1*A3*Sqrt(-(A1**6*B3**2) + 2*A1**4*A2**2*B3**2 -
     >     A1**2*A2**4*B3**2 + 2*A1**4*A3**2*B3**2 +
     >     2*A1**2*A2**2*A3**2*B3**2 - A1**2*A3**4*B3**2 + 2*A1**4*B3**4
     >     + 2*A1**2*A2**2*B3**4 - 2*A1**2*A3**2*B3**4 - A1**2*B3**6))
     >     /(A1**2*A3**2 + A1**2*B3**2))/(A2*B3),(-A3 +
     >     (A1**4*A3)/(2.*(A1**2*A3**2 + A1**2*B3**2)) -
     >     (A1**2*A2**2*A3)/(2.*(A1**2*A3**2 + A1**2*B3**2)) +
     >     (A1**2*A3**3)/(2.*(A1**2*A3**2 + A1**2*B3**2)) +
     >     (A1**2*A3*B3**2)/(2.*(A1**2*A3**2 + A1**2*B3**2)) -
     >     (A1*Sqrt(-(A1**6*B3**2) + 2*A1**4*A2**2*B3**2 -
     >     A1**2*A2**4*B3**2 + 2*A1**4*A3**2*B3**2 +
     >     2*A1**2*A2**2*A3**2*B3**2 - A1**2*A3**4*B3**2 + 2*A1**4*B3**4
     >     + 2*A1**2*A2**2*B3**4 - 2*A1**2*A3**2*B3**4 - A1**2*B3**6))/
     >     (2.*(A1**2*A3**2 + A1**2*B3**2)))/A2)
      endif
      return
      end

***********
      subroutine cross_product(p, q, r)
      implicit none
      real(8) p(0:3), q(0:3) ! due quadrivettori in input
      real(8) r(0:3) ! risultato: prodotto vettoriale delle parti spaziali

! calcolo del prodotto vettoriale solo sulle componenti 1:3
      r(0) = 0
      r(1) = p(2)*q(3) - p(3)*q(2)
      r(2) = p(3)*q(1) - p(1)*q(3)
      r(3) = p(1)*q(2) - p(2)*q(1)

      end

*******************
c     Score of a photon: distance from the nearest leg, criterion of
c     gettwophot (larger = farther from all legs). Same formula, same
c     ifisrfsr / fs options.

      real*8 function phscore(q,p1,p2,p3,p4)
      implicit none
      real*8 q(0:3),p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      real*8 tridot,en,c1,c2,c3,c4,spdi
      external tridot
      common/radoption/ifisrfsr
      integer ifisrfsr
      character*2 fs
      common/finalstate/fs
      logical cond
      cond = (fs.eq.'mr'.or.fs.eq.'pr')
      en = min(q(0),p1(0))**2
      c1 = en*(1.d0-tridot(p1,q)/sqrt(tridot(p1,p1))/q(0))
      en = min(q(0),p2(0))**2
      c2 = en*(1.d0-tridot(p2,q)/sqrt(tridot(p2,p2))/q(0))
      en = min(q(0),p3(0))**2
      c3 = en*(1.d0-tridot(p3,q)/sqrt(tridot(p3,p3))/q(0))
      en = min(q(0),p4(0))**2
      c4 = en*(1.d0-tridot(p4,q)/sqrt(tridot(p4,p4))/q(0))
      spdi = min(min(c1,c2),min(c3,c4))
      if (cond.and.ifisrfsr.eq.10) then
         if (c1.lt.c2) spdi = c1
         if (c2.lt.c1) spdi = c2
      elseif (cond.and.ifisrfsr.eq.01) then
         if (c3.lt.c4) spdi = c3
         if (c4.lt.c3) spdi = c4
      endif
      phscore = spdi
      return
      end

c     Returns in idx(1..nout) the indices of the nout=min(nsel,ng)
c     photons farthest from the legs, idx(1) = the farthest, idx(2) the
c     second, ...  Ties: the larger photon index wins (as in
c     gettwophot).  idx(nout+1..nsel) = 0.
      subroutine getfarphot(p1,p2,p3,p4,qph,ng,nsel,idx)
      implicit none
      integer ng,nsel,idx(*)
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(40,0:3)
      integer maxg
      parameter (maxg=40)
      real*8 q(0:3),sc(maxg),best,phscore
      external phscore
      logical used(maxg)
      integer k,i,mu,nout,kb
      nout = min(nsel,min(ng,maxg))
      do k=1,min(ng,maxg)
         do mu=0,3
            q(mu) = qph(k,mu)
         enddo
         sc(k)   = phscore(q,p1,p2,p3,p4)
         used(k) = .false.
      enddo
      do i=1,nout
         best = -1.d0
         kb   = 0
         do k=1,min(ng,maxg)
            if (.not.used(k)) then
               if (sc(k).ge.best) then
                  best = sc(k)
                  kb   = k
               endif
            endif
         enddo
         if (kb.eq.0) then
c           NaN scores: take the first unused photon
            do k=1,min(ng,maxg)
               if (.not.used(k)) then
                  kb = k
                  goto 10
               endif
            enddo
         endif
 10      idx(i) = kb
         used(kb) = .true.
      enddo
      do i=nout+1,nsel
         idx(i) = 0
      enddo
      return
      end

************************************************
*******************************************************************************
      subroutine ckkw_crit(p1,p2,p3,p4,qph,ng,nisr,nfsr)
      implicit none
      external tridot
      real*8 tridot,en,eta1,eta2,phi1,phi2
      real*8 qph(40,0:3),qphi(40,0:3)
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      real*8 enhard,spd,spdi,c1,c2,c3,c4,enphot,a1,a2,a3,a4
      real*8 b1,b2,b3,b4
      dimension a1(0:3)
      integer k,i,ind,ng,nisr,nfsr
      external dot
      real*8 dot
        qphi=qph
        spd=0d0
        nisr=0
        nfsr=0
        do k = 1,ng

           q = qphi(k,:)

*********CKKW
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




           if (c1.le.c2.and.c1.le.c3.and.c1.le.c4) nisr=nisr+1
           if (c2.le.c1.and.c2.le.c3.and.c2.le.c4) nisr=nisr+1
           if (c3.le.c2.and.c3.le.c1.and.c3.le.c4) nfsr=nfsr+1
           if (c4.le.c1.and.c4.le.c2.and.c4.le.c3) nfsr=nfsr+1
        enddo



        return
        end

*************************************
      subroutine prop_value(ind,p1,p2,p3,p4,qph,ng,qind)
      implicit none
      external tridot
      real*8 tridot,en,eta1,eta2,phi1,phi2
      real*8 qph(40,0:3),qphi(40,0:3),qind(40,4)
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      real*8 enhard,spd,spdi,c1,c2,c3,c4,enphot,a1,a2,a3,a4
      real*8 b1,b2,b3,b4
      dimension a1(0:3)
      integer k,i,ind,ng,nisr,nfsr
      external dot
      real*8 dot
      qphi=qph
      spd=0d0
      qind=0.d0
      nisr=0
      nfsr=0
      if(ind.eq.1) then
         do k = 1,ng

            q = qph(k,:)

            c1 = dot(p1,q)
            c2 = dot(p2,q)
            c3 = dot(p3,q)
            c4 = dot(p4,q)


            if (c1.le.c2.and.c1.le.c3.and.c1.le.c4) qind(k,1)=c1
            if (c2.le.c1.and.c2.le.c3.and.c2.le.c4) qind(k,2)=c2
            if (c3.le.c2.and.c3.le.c1.and.c3.le.c4) qind(k,3)=c3
            if (c4.le.c1.and.c4.le.c2.and.c4.le.c3) qind(k,4)=c4

            if(c1.le.c2) qind(k,1)=c1
            if(c2.le.c1) qind(k,1)=c2

            if(c3.le.c4) qind(k,2)=c3
            if(c4.le.c3) qind(k,2)=c4
         enddo

      elseif(ind.eq.2) then
         do k=1,ng
            q=qph(k,:)

            c1 = acos(tridot(p1,q)/(dsqrt(tridot(p1,p1))*q(0)))
            c2 = acos(tridot(p2,q)/(dsqrt(tridot(p2,p2))*q(0)))
            c3 = acos(tridot(p3,q)/(dsqrt(tridot(p3,p3))*q(0)))
            c4 = acos(tridot(p4,q)/(dsqrt(tridot(p4,p4))*q(0)))

            if (c1.le.c2.and.c1.le.c3.and.c1.le.c4) qind(k,1)=c1
            if (c2.le.c1.and.c2.le.c3.and.c2.le.c4) qind(k,2)=c2
            if (c3.le.c2.and.c3.le.c1.and.c3.le.c4) qind(k,3)=c3
            if (c4.le.c1.and.c4.le.c2.and.c4.le.c3) qind(k,4)=c4

            if(c1.le.c2) qind(k,1)=c1
            if(c2.le.c1) qind(k,1)=c2

            if(c3.le.c4) qind(k,2)=c3
            if(c4.le.c3) qind(k,2)=c4

         enddo
      elseif(ind.eq.3) then
         do k=1,ng
            q = qphi(k,:)

*********CKKW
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

c$$$  if (c1.le.c2.and.c1.le.c3.and.c1.le.c4) qind(k,1)=c1
c$$$  if (c2.le.c1.and.c2.le.c3.and.c2.le.c4) qind(k,2)=c2
c$$$
c$$$  if (c3.le.c2.and.c3.le.c1.and.c3.le.c4) qind(k,3)=c3
c$$$
c$$$  if (c4.le.c1.and.c4.le.c2.and.c4.le.c3) qind(k,4)=c4

            if(c1.le.c2)  qind(k,1)=c1
            if(c2.le.c1)  qind(k,1)=c2
         enddo
      endif


      return
      end

      subroutine printvector(ip,p1,p2,qph)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3),qph(40,0:3),q(0:3)
      common/channelref/iref
      common/ifirstprv/ifirst,icount
      data ifirst /1/
      data icount /0/
      icount = icount + 1
      if (ifirst.eq.1) then
         open(33,file='momenta',status='unknown')
         ifirst = 0
      else
         open(33,file='momenta',status='unknown',access='append')
      endif
c$$$      print*,'set arrow 1 from 0,0,0 to ',p1(1),',',p1(2),',',p1(3)
c$$$      print*,'set arrow 2 from 0,0,0 to ',p2(1),',',p2(2),',',p2(3)
c$$$      print*,'set arrow 3 from 0,0,0 to ',q(1) ,',', q(2),',',q(3)
c$$$      print*,'set'//
c$$$     .' xrange [',min(p1(1),p2(1),q(1)),':',max(p1(1),p2(1),q(1)),'];'//
c$$$     .' set '//
c$$$     .'yrange [',min(p1(2),p2(2),q(2)),':\\',max(p1(2),p2(2),q(2)),'];'
c$$$     .//
c$$$     .' set'//
c$$$     .' zrange [',min(p1(3),p2(3),q(3)),':',max(p1(3),p2(3),q(3)),']'
      write(33,*)'point, count, iref ',ip,icount,iref
c
      write(33,*)'set arrow 1 from 0,0,0 to',p1(3),',',p1(1),',',p1(2),
     .' lt 1'
      write(33,*)'set arrow 2 from 0,0,0 to',p2(3),',',p2(1),',',p2(2),
     .' lt 2'
      n = 0
      do k = 1,40
         if (qph(k,0).gt.0.d0) n = n+1
      enddo
      if (n.gt.0) then
         do k = 3,n+2
            q(0) = qph(k-2,0)
            q(1) = qph(k-2,1)
            q(2) = qph(k-2,2)
            q(3) = qph(k-2,3)
      write(33,*)'set arrow',k
     .,' from 0,0,0 to',q(3),',',q(1),',',q(2),''//
     .' lt 3'
        enddo
      endif

      close(33)

      return
      end

      subroutine randperm(n,irand)
      implicit double precision (a-h,o-z)
      dimension irand(n),ind(n)
      real*8 csi(1)
      do k = 1,n
         ind(k) = k
      enddo
      do j = 0,n-1
         k = n-j
         call getrnd(csi,1)
         ii = k * csi(1) + 1
         if (ii.gt.k) ii = k
         irand(j+1) = ind(ii)
         itmp = ind(k)
         ind(k) = ind(ii)
         ind(ii) = itmp
      enddo
      return
      end

      function anglerad(p1,p2)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3)
      parameter (pi = 3.1415926535897932384626433832795029D0)
      c = cosine(p1,p2)
      if (c.ge. 1.d0) c =  1.d0
      if (c.le.-1.d0) c = -1.d0
      anglerad = acos(c)
      return
      end

*
      function factorial_OLD(n)
      integer n,nl
      double precision factorial_OLD
      nl = n
      factorial_OLD = 1.d0
      do while(nl.gt.0)
         factorial_OLD = 1.d0*nl * factorial_OLD
         nl = nl - 1
      enddo
      return
      end

*     *

*******
      subroutine rescale_momenta(npart,i,j,pmat,masses,p,q)
      implicit double precision (a-h,m,o-z)
      dimension p(0:3),q(0:3),pmat(npart,0:3),masses(npart)
      dimension p1(0:3),p2(0:3)
      do k = 0,3
         p1(k) = pmat(i,k)
         p2(k) = pmat(j,k)
      enddo
      m12 = masses(i)**2
      m22 = masses(j)**2
      p1p2 = dot(p1,p2)
      rho1 = p1p2 + sqrt(p1p2**2 - m12*m22)
      rho1 = rho1 / m12
      rho2 = p1p2 - sqrt(p1p2**2 - m12*m22)
      rho2 = rho2 / m12
      if ( (rho1*p1(0)-p2(0)) .gt. 0.d0) rho = rho1
      if ( (rho2*p1(0)-p2(0)) .gt. 0.d0) rho = rho2
      do k = 0,3
         p(k) = rho * p1(k)
         q(k) = p2(k)
      enddo
      return
      end

*
      function termfinite(p,q,v)
      implicit double precision (a-h,o-z)
      dimension p(0:3),q(0:3)

      u0   = p(0)
      umod = sqrt(tridot(p,p))
      pp = u0 + umod
      pm = u0 - umod

      u0   = q(0)
      umod = sqrt(tridot(q,q))
      qp = u0 + umod
      qm = u0 - umod

! dilog from TOPAZ0
      arg1 = (v-pm)/v
      arg2 = (v-pp)/v
      arg3 = (v-qm)/v
      arg4 = (v-qp)/v

      ddlog1 = ddiloghere(arg1)
      ddlog2 = ddiloghere(arg2)
      ddlog3 = ddiloghere(arg3)
      ddlog3 = ddiloghere(arg4)

c      call tspence(arg1,0.d0,1.d0-arg1,ddlog1,ddim)
c      call tspence(arg2,0.d0,1.d0-arg2,ddlog2,ddim)
c      call tspence(arg3,0.d0,1.d0-arg3,ddlog3,ddim)
c      call tspence(arg4,0.d0,1.d0-arg4,ddlog4,ddim)

      termfin = log(pp/pm)**2/4.d0 + ddlog1 + ddlog2
     >        - log(qp/qm)**2/4.d0 - ddlog3 - ddlog4

      termfinite = termfin
      return
      end

**************************************************
      function sdot(p,q)
      double precision  p(0:3),q(0:3)
      double precision sdot
      sdot=p(0)*q(0)+p(1)*q(1)+p(2)*q(2)+p(3)*q(3)
      return
      end

*************
      function mdot(p,q)
      implicit double precision (a-h,o-z)
      double precision p(4),q(4)
      mdot=-(p(1)*q(1)+p(2)*q(2)+p(3)*q(3))+p(4)*q(4)
      return
      end

******************

      subroutine conv_mom_zero(pin,pout,pin1,pin2,p1,p2)

      implicit double precision (a-h,o-z)
      dimension pin(4,2),pout(4,2)
      dimension pin1(0:3),pin2(0:3),p1(0:3),p2(0:3)

        do ki = 1,3
            pin1(ki) = pin(ki,1)
            pin2(ki) = pin(ki,2)
	    p1(ki)=pout(ki,1)
	    p2(ki)=pout(ki,2)
        enddo
	pin1(0) = pin(4,1)
	pin2(0) = pin(4,2)
	p1(0)=pout(4,1)
	p2(0)=pout(4,2)
     	 end

***************
	subroutine CMUL2(x, A,tmp)
	implicit none
	double precision x(0:3)
	double precision :: A(0:3,0:3)
	double precision :: tmp(0:3)
	INTEGER :: i, j,tip,etai

	    do i = 0, 3
	      tmp(i) = 0d0
	      do j = 0, 3
		if(j.eq.0)then
		  etai=1
		else
		  etai=-1
		endif
		tmp(i) = tmp(i) + etai*A(i,j) *x(j)
	      enddo
	    enddo
	 return
	end

**
      subroutine rank2(E,p,q,tip,sp)
      double precision p(0:3),q(0:3)
      double precision E(0:9)
      double precision :: A(0:3, 0:3)
      double precision :: tmp(0:3)
      double precision  sp
      integer tip

      external dot
      double precision  dot


      A(0,0)=E(0)
      A(0,1)=E(1)
      A(1,0)=E(1)
      A(2,0)=E(2)
      A(0,2)=E(2)
      A(3,0)=E(3)
      A(0,3)=E(3)
      A(1,1)=E(4)
      A(1,2)=E(5)
      A(2,1)=E(5)
      A(1,3)=E(6)
      A(3,1)=E(6)
      A(2,2)=E(7)
      A(2,3)=E(8)
      A(3,2)=E(8)
      A(3,3)=E(9)
c qui implemento il prodotto scalare tra matrice e^munu e due vettori
	if(tip.eq.1) then
	      call CMUL2(q,A, tmp)
!	      print*,tmp
	      sp=dot(tmp,p)
	elseif(tip.eq.2) then
	      sp=A(0,0)-A(1,1)-A(2,2)-A(3,3)
	endif
	return
      end

**********
      subroutine CMUL3(x,y,z,A,sp)
            implicit none
            double precision x(0:3),y(0:3),z(0:3)
            double precision :: A(0:3,0:3,0:3)
            double precision :: sp
            INTEGER :: i, j,k,tip,etaj,etak,etai
c QEUSTO È PER IMPLEMENTARE IL PRODOTTO SCALARE TRA UNA MATRICE E UN VETTORE, QUINDI IL CASO E^MUNU PMU PNU
                    sp=0d0;
                    do i = 0, 3
                      do j = 0, 3
                        do k=0,3
                                if(i.eq.0)then
                                  etai=1
                                else
                                  etai=-1
                                endif
                                if(j.eq.0)then
                                  etaj=1
                                else
                                  etaj=-1
                                endif

				if(k.eq.0)then
                                  etak=1
                                else
                                  etak=-1
                                endif
                                sp = sp + etak*etaj*etai*A(i,j,k)
     >                                *x(i)*y(j)*z(k)
                        enddo
                      enddo
                    enddo
            return
          end

********

      subroutine rank3(E,p1,p2,p3,tip,sp)
      double precision p1(0:3),p2(0:3),p3(0:3)
      double precision E(0:19)
      double precision :: A(0:3, 0:3,0:3)
      double precision  sp
      integer i,j,k,etai,etaj
      integer tip


      external dot
      double precision  dot

	A(0, 0, 0) = E(0)
	A(0, 0, 1) = E(1)
	A(0, 1, 0) = E(1)
	A(1, 0, 0) = E(1)
	A(0, 0, 2) = E(2)
	A(0, 2, 0) = E(2)
	A(2, 0, 0) = E(2)
	A(0, 0, 3) = E(3)
	A(0, 3, 0) = E(3)
	A(3, 0, 0) = E(3)
	A(0, 1, 1) = E(4)
	A(1, 0, 1) = E(4)
	A(1, 1, 0) = E(4)
	A(0, 1, 2) = E(5)
	A(0, 2, 1) = E(5)
	A(1, 0, 2) = E(5)
	A(1, 2, 0) = E(5)
	A(2, 0, 1) = E(5)
	A(2, 1, 0) = E(5)
	A(0, 1, 3) = E(6)
	A(0, 3, 1) = E(6)
	A(1, 0, 3) = E(6)
	A(1, 3, 0) = E(6)
	A(3, 0, 1) = E(6)
	A(3, 1, 0) = E(6)
	A(0, 2, 2) = E(7)
	A(2, 0, 2) = E(7)
	A(2, 2, 0) = E(7)
	A(0, 2, 3) = E(8)
	A(0, 3, 2) = E(8)
	A(2, 0, 3) = E(8)
	A(2, 3, 0) = E(8)
	A(3, 0, 2) = E(8)
	A(3, 2, 0) = E(8)
	A(0, 3, 3) = E(9)
	A(3, 0, 3) = E(9)
	A(3, 3, 0) = E(9)
	A(1, 1, 1) = E(10)
	A(1, 1, 2) = E(11)
	A(1, 2, 1) = E(11)
	A(2, 1, 1) = E(11)
	A(1, 1, 3) = E(12)
	A(1, 3, 1) = E(12)
	A(3, 1, 1) = E(12)
	A(1, 2, 2) = E(13)
	A(2, 1, 2) = E(13)
	A(2, 2, 1) = E(13)
	A(1, 2, 3) = E(14)
	A(1, 3, 2) = E(14)
	A(2, 1, 3) = E(14)
	A(2, 3, 1) = E(14)
	A(3, 1, 2) = E(14)
	A(3, 2, 1) = E(14)
	A(1, 3, 3) = E(15)
	A(3, 1, 3) = E(15)
	A(3, 3, 1) = E(15)
	A(2, 2, 2) = E(16)
	A(2, 2, 3) = E(17)
	A(2, 3, 2) = E(17)
	A(3, 2, 2) = E(17)
	A(2, 3, 3) = E(18)
	A(3, 2, 3) = E(18)
	A(3, 3, 2) = E(18)
	A(3, 3, 3) = E(19)

	if(tip.eq.1) then
	    call CMUL3(p1,p2,p3,A,sp)
	elseif(tip.eq.2) then
	    sp=0d0;
	    do i=0,3
	     do j=0,3
	      if(j.eq.0) then
	      	etaj=1
	      else
	      	etaj=-1
	      endif
	      if(i.eq.0) then
	      	etai=1
	      else
	      	etai=-1
	      endif
	      sp=sp+A(i,i,j)*etai*etaj*p3(j)
	     enddo
	    enddo
	endif
	return
      end

*
*=========== DILOG FROM TOPAZ0 =====================================
*-----SPENCE--------------------------------------------------------
*     COMPUTES  LI_2(X). ACCURACY IS ABOUT 16 DIGITS
      SUBROUTINE TSPENCE(XR,XI,OMXR,CLI2R,CLI2I)
! from TOPAZ0
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
*
      COMMON/TQPARAM/QPI,QPIS,QEPS,QDELTA
*
      DIMENSION B(0:14),BF(0:14)
      DIMENSION CLNX(2),CLNOMX(2),CLNOY(2),CLNZ(2),CLNOMZ(2)
      DIMENSION ADD1(2),ADD2(2),ADD3(2),PAR(2),RES(2),CT(15),SN(15)
      DIMENSION X(2),OMX(2),Y(2),OY(2),OMY(2),Z(2),OMZ(2),T(2),OMT(2)
      common/storedtspence/b,bf,ifirst
      data ifirst /0/
c CARLO
      if (ifirst.eq.0) then
         QDELTA= 9.025809333D0
         QEPS= 1.D-30
         QPI= 3.141592653589793238462643D0
         QPIS= QPI*QPI
      endif
c CARLO
      X(1)= XR
      X(2)= XI
      OMX(1)= OMXR
      OMX(2)= -XI
      IF(XR.LT.0.D0) THEN
          Y(1)= OMXR
          Y(2)= -XI
          SIGN1= -1.D0
          CALL TCQLNX(X,CLNX)
          CALL TCQLNOMX(X,OMX,CLNOMX)
          ADD1(1)= QPIS/6.D0-CLNX(1)*CLNOMX(1)+CLNX(2)*CLNOMX(2)
          ADD1(2)= -CLNX(1)*CLNOMX(2)-CLNX(2)*CLNOMX(1)
      ELSE
          Y(1)= X(1)
          Y(2)= X(2)
          SIGN1= 1.D0
          ADD1(1)= 0.D0
          ADD1(2)= 0.D0
      ENDIF
      OMY(1)= 1.D0-Y(1)
      OMY(2)= -Y(2)
      YM2= Y(1)*Y(1)+Y(2)*Y(2)
      YM= SQRT(YM2)
      IF(YM.GT.1.D0) THEN
          Z(1)= Y(1)/YM2
          Z(2)= -Y(2)/YM2
          SIGN2= -1.D0
          OY(1)= -Y(1)
          OY(2)= -Y(2)
          CALL TCQLNX(OY,CLNOY)
          ADD2(1)= -QPIS/6.D0-0.5D0*((CLNOY(1))**2-(CLNOY(2))**2)
          ADD2(2)= -CLNOY(1)*CLNOY(2)
      ELSE
          Z(1)= Y(1)
          Z(2)= Y(2)
          SIGN2= 1.D0
          ADD2(1)= 0.D0
          ADD2(2)= 0.D0
      ENDIF
      OMZ(1)= 1.D0-Z(1)
      OMZ(2)= -Z(2)
      ZR= Z(1)
      IF(ZR.GT.0.5D0) THEN
          T(1)= 1.D0-Z(1)
          T(2)= -Z(2)
          OMT(1)= 1.D0-T(1)
          OMT(2)= -T(2)
          SIGN3= -1.D0
          CALL TCQLNX(Z,CLNZ)
          CALL TCQLNOMX(Z,OMZ,CLNOMZ)
          ADD3(1)= QPIS/6.D0-CLNZ(1)*CLNOMZ(1)+CLNZ(2)*CLNOMZ(2)
          ADD3(2)= -CLNZ(1)*CLNOMZ(2)-CLNZ(2)*CLNOMZ(1)
      ELSE
          T(1)= Z(1)
          T(2)= Z(2)
          OMT(1)= 1.D0-T(1)
          OMT(2)= -T(2)
          SIGN3= 1.D0
          ADD3(1)= 0.D0
          ADD3(2)= 0.D0
      ENDIF
      CALL TCQLNOMX(T,OMT,PAR)

      if (ifirst.eq.0) then
         B(0)= 1.D0
         B(1)= -1.D0/2.D0
         B(2)= 1.D0/6.D0
         B(4)= -1.D0/30.D0
         B(6)= 1.D0/42.D0
         B(8)= -1.D0/30.D0
         B(10)= 5.D0/66.D0
         B(12)= -691.D0/2730.D0
         B(14)= 7.D0/6.D0
         FACT= 1.D0
         DO N=0,14
            BF(N)= B(N)/FACT
            FACT= FACT*(N+2.D0)
         ENDDO
      endif
      PARR= PAR(1)
      PARI= PAR(2)
      PARM2= PARR*PARR+PARI*PARI
      PARM= SQRT(PARM2)
      CT(1)= PARR/PARM
      SN(1)= PARI/PARM
      DO N=2,15
          CT(N)= CT(1)*CT(N-1)-SN(1)*SN(N-1)
          SN(N)= SN(1)*CT(N-1)+CT(1)*SN(N-1)
      ENDDO
*
      RES(1)= -((((((((BF(14)*CT(15)*PARM2+BF(12)*CT(13))*PARM2+
     #                 BF(10)*CT(11))*PARM2+BF(8)*CT(9))*PARM2+
     #                 BF(6)*CT(7))*PARM2+BF(4)*CT(5))*PARM2+
     #                 BF(2)*CT(3))*(-PARM)+BF(1)*CT(2))*(-PARM)+
     #                 BF(0)*CT(1))*PARM
      RES(2)= -((((((((BF(14)*SN(15)*PARM2+BF(12)*SN(13))*PARM2+
     #                 BF(10)*SN(11))*PARM2+BF(8)*SN(9))*PARM2+
     #                 BF(6)*SN(7))*PARM2+BF(4)*SN(5))*PARM2+
     #                 BF(2)*SN(3))*(-PARM)+BF(1)*SN(2))*(-PARM)+
     #                 BF(0)*SN(1))*PARM
      CLI2R= SIGN1*(SIGN2*(SIGN3*RES(1)+ADD3(1))+ADD2(1))+ADD1(1)
      CLI2I= SIGN1*(SIGN2*(SIGN3*RES(2)+ADD3(2))+ADD2(2))+ADD1(2)
*
      ifirst = 1
      RETURN
      END

*
*-----CQLNX---------------------------------------------
*     COMPUTES  LN(Z)
*
      SUBROUTINE TCQLNX(ARG,RES)
! from TOPAZ0
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
*
      DIMENSION ARG(2),AARG(2),RES(2)
*
      QPI= 3.141592653589793238462643D0
      DO I= 1,2
          AARG(I)= ABS(ARG(I))
      ENDDO
      ZM2= (ARG(1))**2+(ARG(2))**2
      ZM= SQRT(ZM2)
      RES(1)= LOG(ZM)
      IF(ARG(1).EQ.0.D0) THEN
          IF(ARG(2).GT.0.D0) THEN
              TETA= QPI/2.D0
          ELSE
              TETA= -QPI/2.D0
          ENDIF
          RES(2)= TETA
          RETURN
      ELSE IF(ARG(2).EQ.0.D0) THEN
               IF(ARG(1).GT.0.D0) THEN
                   TETA= 0.D0
               ELSE
                   TETA= QPI
               ENDIF
          RES(2)= TETA
          RETURN
      ELSE
          TNTETA= AARG(2)/AARG(1)
          TETA= ATAN(TNTETA)
          SR= ARG(1)/AARG(1)
          SI= ARG(2)/AARG(2)
          IF(SR.GT.0.D0) THEN
              RES(2)= SI*TETA
          ELSE
              RES(2)= SI*(QPI-TETA)
          ENDIF
          RETURN
      ENDIF
      END

*
*-----CQLNOMX---------------------------------------
*     COMPUTES LN(1-X)
*     USUALLY |X| << 1
      SUBROUTINE TCQLNOMX(ARG,OMARG,RES)
! from TOPAZ0
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION ARG(2),OMARG(2),RES(2),ARES(2),CT(10),SN(10)
*
      ZR= ARG(1)
      ZI= ARG(2)
      ZM2= ZR*ZR+ZI*ZI
      ZM= SQRT(ZM2)
      IF(ZM.LT.1.D-7) THEN
          CT(1)= ZR/ZM
          SN(1)= ZI/ZM
          DO N=2,10
              CT(N)= CT(1)*CT(N-1)-SN(1)*SN(N-1)
              SN(N)= SN(1)*CT(N-1)+CT(1)*SN(N-1)
          ENDDO
          ARES(1)= CT(10)/10.D0
          ARES(2)= SN(10)/10.D0
          DO K=9,1,-1
              ARES(1)= ARES(1)*ZM+CT(K)/K
              ARES(2)= ARES(2)*ZM+SN(K)/K
          ENDDO
          ARES(1)= -ARES(1)*ZM
          ARES(2)= -ARES(2)*ZM
      ELSE
          CALL TCQLNX(OMARG,ARES)
      ENDIF
      RES(1)= ARES(1)
      RES(2)= ARES(2)
      RETURN
      END

c==================================================================
C this sort subroutine works very well...
c
C From Leonard J. Moss of SLAC:
C Here's a hybrid QuickSort I wrote a number of years ago.  It's
C based on suggestions in Knuth, Volume 3, and performs much better
C than a pure QuickSort on short or partially ordered input arrays.
      SUBROUTINE SORTRX(N,DATA,INDEX)
C===================================================================
C     SORTRX -- SORT, Real*8 input, indeX output
C     Input:  N     INTEGER
C             DATA  REAL
C     Output: INDEX INTEGER (DIMENSION N)
C This routine performs an in-memory sort of the first N elements of
C array DATA, returning into array INDEX the indices of elements of
C DATA arranged in ascending order.  Thus,
C    DATA(INDEX(1)) will be the smallest number in array DATA;
C    DATA(INDEX(N)) will be the largest number in DATA.
C The original data is not physically rearranged.  The original order
C of equal input values is not necessarily preserved.
C===================================================================
C SORTRX uses a hybrid QuickSort algorithm, based on several
C suggestions in Knuth, Volume 3, Section 5.2.2.  In particular, the
C "pivot key" [my term] for dividing each subsequence is chosen to be
C the median of the first, last, and middle values of the subsequence;
C and the QuickSort is cut off when a subsequence has 9 or fewer
C elements, and a straight insertion sort of the entire array is done
C at the end.  The result is comparable to a pure insertion sort for
C very short arrays, and very fast for very large arrays (of order 12
C micro-sec/element on the 3081K for arrays of 10K elements).  It is
C also not subject to the poor performance of the pure QuickSort on
C partially ordered data.
C Created:  15 Jul 1986  Len Moss
C===================================================================
      INTEGER   N,INDEX(N)
      DOUBLE PRECISION      DATA(N)
      INTEGER   LSTK(31),RSTK(31),ISTK
      INTEGER   L,R,I,J,P,INDEXP,INDEXT
      DOUBLE PRECISION      DATAP
C     QuickSort Cutoff
C     Quit QuickSort-ing when a subsequence contains M or fewer
C     elements and finish off at end with straight insertion sort.
C     According to Knuth, V.3, the optimum value of M is around 9.
      INTEGER   M
CARLO
cc      PARAMETER (M=30)
CARLO
      PARAMETER (M=9)

C===================================================================
C
C     Make initial guess for INDEX

      DO 50 I=1,N
         INDEX(I)=I
   50    CONTINUE

C     If array is short, skip QuickSort and go directly to
C     the straight insertion sort.

      IF (N.LE.M) GOTO 900

C===================================================================
C
C     QuickSort
C
C     The "Qn:"s correspond roughly to steps in Algorithm Q,
C     Knuth, V.3, PP.116-117, modified to select the median
C     of the first, last, and middle elements as the "pivot
C     key" (in Knuth's notation, "K").  Also modified to leave
C     data in place and produce an INDEX array.  To simplify
C     comments, let DATA[I]=DATA(INDEX(I)).

C Q1: Initialize
      ISTK=0
      L=1
      R=N

  200 CONTINUE

C Q2: Sort the subsequence DATA[L]..DATA[R].
C
C     At this point, DATA[l] <= DATA[m] <= DATA[r] for all l < L,
C     r > R, and L <= m <= R.  (First time through, there is no
C     DATA for l < L or r > R.)

      I=L
      J=R

C Q2.5: Select pivot key
C
C     Let the pivot, P, be the midpoint of this subsequence,
C     P=(L+R)/2; then rearrange INDEX(L), INDEX(P), and INDEX(R)
C     so the corresponding DATA values are in increasing order.
C     The pivot key, DATAP, is then DATA[P].

      P=(L+R)/2
      INDEXP=INDEX(P)
      DATAP=DATA(INDEXP)

      IF (DATA(INDEX(L)) .GT. DATAP) THEN
         INDEX(P)=INDEX(L)
         INDEX(L)=INDEXP
         INDEXP=INDEX(P)
         DATAP=DATA(INDEXP)
      ENDIF

      IF (DATAP .GT. DATA(INDEX(R))) THEN
         IF (DATA(INDEX(L)) .GT. DATA(INDEX(R))) THEN
            INDEX(P)=INDEX(L)
            INDEX(L)=INDEX(R)
         ELSE
            INDEX(P)=INDEX(R)
         ENDIF
         INDEX(R)=INDEXP
         INDEXP=INDEX(P)
         DATAP=DATA(INDEXP)
      ENDIF

C     Now we swap values between the right and left sides and/or
C     move DATAP until all smaller values are on the left and all
C     larger values are on the right.  Neither the left or right
C     side will be internally ordered yet; however, DATAP will be
C     in its final position.

  300 CONTINUE

C Q3: Search for datum on left >= DATAP
C
C     At this point, DATA[L] <= DATAP.  We can therefore start scanning
C     up from L, looking for a value >= DATAP (this scan is guaranteed
C     to terminate since we initially placed DATAP near the middle of
C     the subsequence).

         I=I+1
         IF (DATA(INDEX(I)).LT.DATAP) GOTO 300

  400 CONTINUE

C Q4: Search for datum on right <= DATAP
C
C     At this point, DATA[R] >= DATAP.  We can therefore start scanning
C     down from R, looking for a value <= DATAP (this scan is guaranteed
C     to terminate since we initially placed DATAP near the middle of
C     the subsequence).

         J=J-1
         IF (DATA(INDEX(J)).GT.DATAP) GOTO 400

C Q5: Have the two scans collided?

      IF (I.LT.J) THEN

C Q6: No, interchange DATA[I] <--> DATA[J] and continue

         INDEXT=INDEX(I)
         INDEX(I)=INDEX(J)
         INDEX(J)=INDEXT
         GOTO 300
      ELSE

C Q7: Yes, select next subsequence to sort
C
C     At this point, I >= J and DATA[l] <= DATA[I] == DATAP <= DATA[r],
C     for all L <= l < I and J < r <= R.  If both subsequences are
C     more than M elements long, push the longer one on the stack and
C     go back to QuickSort the shorter; if only one is more than M
C     elements long, go back and QuickSort it; otherwise, pop a
C     subsequence off the stack and QuickSort it.

         IF (R-J .GE. I-L .AND. I-L .GT. M) THEN
            ISTK=ISTK+1
            LSTK(ISTK)=J+1
            RSTK(ISTK)=R
            R=I-1
         ELSE IF (I-L .GT. R-J .AND. R-J .GT. M) THEN
            ISTK=ISTK+1
            LSTK(ISTK)=L
            RSTK(ISTK)=I-1
            L=J+1
         ELSE IF (R-J .GT. M) THEN
            L=J+1
         ELSE IF (I-L .GT. M) THEN
            R=I-1
         ELSE
C Q8: Pop the stack, or terminate QuickSort if empty
            IF (ISTK.LT.1) GOTO 900
            L=LSTK(ISTK)
            R=RSTK(ISTK)
            ISTK=ISTK-1
         ENDIF
         GOTO 200
      ENDIF
  900 CONTINUE
C===================================================================
C Q9: Straight Insertion sort
      DO 950 I=2,N
         IF (DATA(INDEX(I-1)) .GT. DATA(INDEX(I))) THEN
            INDEXP=INDEX(I)
            DATAP=DATA(INDEXP)
            P=I-1
  920       CONTINUE
               INDEX(P+1) = INDEX(P)
               P=P-1
               IF (P.GT.0) THEN
                  IF (DATA(INDEX(P)).GT.DATAP) GOTO 920
               ENDIF
            INDEX(P+1) = INDEXP
         ENDIF
  950    CONTINUE
C===================================================================
C     All done
      END

**********************************************************************
*
* Sceglie il fotone da calcolare con l'elemento di matrice a caso fra
* quelli che rientrano nei tagli angolari
*********************************************************************
      subroutine sceglifot(ifscelto,ng)
      implicit none
      integer ifscelto,ng,nrilev,nphotscelto
      integer k,i
      real*8 csi(1)
      integer ifnontagliati(40)
      common/fnontagliati/ifnontagliati

      ifscelto = 1
      if (ng.eq.1) return

      nrilev = 0
      do k=1,ng
        nrilev = nrilev + ifnontagliati(k)
      enddo
      if (nrilev.eq.1) then
          nphotscelto = 1
      else
          call getrnd(csi,1)
          nphotscelto = csi(1)*nrilev + 1
      endif
      i = 0
      k = 1
      do while (k.le.ng)
        if (ifnontagliati(k).eq.1) i = i + 1
        if (i.eq.nphotscelto) then
            ifscelto = k
            return
        endif
        k=k+1
      enddo

      return
      end

*
      double precision function trinorma(p)
      implicit none
      double precision p(0:3), tridot

      trinorma=sqrt(tridot(p,p))

      return
      end

      subroutine print_props(pbeam1p,pbeam2p,qph,ldq,ng)
      implicit none
      integer ldq,ng
      double precision pbeam1p(0:3),pbeam2p(0:3),qph(ldq,0:3)
      double precision dot
      external dot
      integer ileg,mask,k,nb
      double precision pb(0:3),pr(0:3)
      character*12 lab
      do ileg=1,2
         if (ileg.eq.1) then
            pb = pbeam1p
         else
            pb = pbeam2p
         endif
         do mask=1,2**ng-1
            pr = pb
            lab = ' '
            nb = 0
            do k=1,ng
               if (btest(mask,k-1)) then
                  pr = pr-qph(k,0:3)
                  nb = nb+1
                  lab(nb:nb) = char(48+k)
               endif
            enddo
            write(*,'(a,i1,a,a,a,1pe24.15)') ' p',ileg,'sc{',
     >           lab(1:nb),'}  ',dot(pr,pr)
         enddo
      enddo
      return
      end

