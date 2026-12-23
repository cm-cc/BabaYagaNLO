cccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine mostenergeticphoton(q,q1)
      implicit double precision (a-h,o-z)
      dimension q(40,0:3),q1(0:3)
*  LEADING ENERGETIC PHOTON IS EXTRACTED
      q1(0) = 0.d0
      q1(1) = 0.d0
      q1(2) = 0.d0
      q1(3) = 0.d0

ccc      if (q(1,0).lt.1.d-11) return
C for backward compatibility with old ps-based BABAYAGA
      if (q(1,0).lt.1.d-12.and.q(11,0).lt.1.d-12.and.
     .     q(21,0).lt.1.d-12.and.q(31,0).lt.1.d-12) return

      ENPHOT = Q(1,0)
      ENHARD = ENPHOT
      J=1
*
      DO I = 1,40
         if (q(i,0).gt.0.d0) then
            ENPHOT = Q(I,0)
            IF (ENHARD.GE.ENPHOT) THEN
               ENHARD = ENHARD
            ELSE
               J = I
               ENHARD = ENPHOT
            ENDIF
         endif
      ENDDO
*
      ENHARDL = ENHARD
      JL = J
*
      if (j.gt.0) then
         DO I = 0,3
            Q1(I) = Q(J,I)
         ENDDO
      endif
      return
      end

*****************************************
      function get_dphi(p1,p2)
      implicit double precision (a-h,o-z)
      double precision p1(0:3),p2(0:3)
! from ALPGEN
      dphi = (p1(1)*p2(1)+p1(2)*p2(2))/
     .     sqrt(p1(1)**2+p1(2)**2)/sqrt(p2(1)**2+p2(2)**2)
      if (abs(dphi).gt.1.d0) then
         dphi = dphi/abs(dphi)
      endif
      get_dphi = acos(dphi)
      return
      end

***********************

      function getphi_here(ppp)
      implicit double precision (a-h,o-z)
      dimension ppp(0:3)
      parameter (pi = 3.141592653589793238462643383279502884197169399d0)
      pm = sqrt(ppp(1)**2+ppp(2)**2+ppp(3)**2)
      c  = ppp(3)/pm
      s  = sqrt(1.d0-c**2)
      if (s.eq.0.d0) then
         getphi_here = 0.d0
         return
      else
         arg = ppp(1)/pm/s
*  avoiding numerical problems......
         if (abs(arg).ge.1.d0) then
            iarg = arg
            arg  = iarg
         endif
         if (ppp(2).ge.0.d0) getphi_here = acos(arg)
         if (ppp(2).lt.0.d0) getphi_here = 2.d0*pi-acos(arg)
      endif
      return
      end

************************************************
      subroutine duefotonipiuenergetici_bck(q,q1,q2)
      implicit real*8 (a-h,o-z)
      dimension q(40,0:3),q1(0:3),q2(0:3)
*
*  LEADING ENERGETIC PHOTON IS EXTRACTED
*
        do i = 0,3
           q1(i) = 0.d0
           q2(i) = 0.d0
        enddo

        sum = 0.d0
	do k=1,40
          sum = sum + q(k,0)
        enddo

        if (sum.lt.1.d-11) return

        ENPHOT = Q(1,0)
        ENHARD = ENPHOT
        J=1
*
        DO I = 1,40
           ENPHOT = Q(I,0)
           IF (ENHARD.GE.ENPHOT) THEN
              ENHARD = ENHARD
           ELSE
              J = I
              ENHARD = ENPHOT
           ENDIF
        ENDDO
*
        ENHARDL = ENHARD
        JL = J
*
        if (j.gt.0) then
           DO I = 0,3
              Q1(I) = Q(J,I)
           ENDDO
        endif
        j1 = j
*
*  NEXT-TO-LEADING ENERGETIC PHOTON IS EXTRACTED
*
      ENHARD = 0.D0
      J = 0
*
      DO I = 1,40
         IF (I.NE.JL) THEN
*
            ENPHOT = Q(I,0)
            IF (ENHARD.GE.ENPHOT) THEN
               ENHARD = ENHARD
            ELSE
               J = I
               ENHARD = ENPHOT
            ENDIF
*
         ENDIF
      ENDDO
*
      ENHARD = ENHARD
*
      if (j.gt.0) then
         DO I = 0,3
            Q2(I) = Q(J,I)
         ENDDO
      endif
      j2=j

      return
      end

***************************************************
      subroutine getmasstrack(ng,sqs,p1,p2,m2,m2trk)
      implicit double precision (a-h,m,o-z)
      dimension p1(0:3),p2(0:3)
!     should be used only if the number of photons is >= 2!!

      m2trk = m2
      if (ng.lt.2) return

      p1m = sqrt(tridot(p1,p1))
      p2m = sqrt(tridot(p2,p2))

! by Stefan Mueller, from phokhara10
      squared = 0.5d0*((sqs-sqrt(tridot(p1+p2,p1+p2)))**2-p1m**2-p2m**2)
      m2trk = ( squared**2 - p1m**2*p2m**2 ) /
     .     ( 2.d0*squared + p1m**2 + p2m**2 )
      m2trk = abs(m2trk)
c      print*,m2trk,fforgetmasstrack(sqs,m2trk,p1,p2)
***   on gitlab
c      a = (sqs - sqrt(tridot(p1+p2,p1+p2)))**2
c      uu = 0.25d0*a - 0.5d0*(p1m**2+p2m**2)+0.25d0/a*(p1m**2-p2m**2)**2
c      print*,(uu-m2trk)/m2trk

      return
      end

***************************************************
      function fforgetmasstrack(sqs,m2,p1,p2)
      implicit double precision (a-h,m,o-z)
      dimension p1(0:3),p2(0:3)
      p1m = sqrt(tridot(p1,p1))
      p2m = sqrt(tridot(p2,p2))
      E1 = sqrt(p1m*p1m + m2)
      E2 = sqrt(p2m*p2m + m2)
c      fforgetmasstrack = sqs*sqs + 2.d0*m2 +
c     .     2d0*E1*E2 - 2d0*tridot(p1,p2)
c     .    -2.d0*sqs*(E1+E2)
c      f1 = fforgetmasstrack
      fforgetmasstrack = (sqs - E1 - E2)**2 - tridot(p1+p2,p1+p2)
      return
      end

