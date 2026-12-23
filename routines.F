*******************************************************************************
      subroutine initrng(lux,iseed,k1,k2)
      integer iseed,lux,k1,k2,ilux
c      parameter (lux = 4,k1 = 0,k2 = 0) ! for RANLUX

c      call rluxgo(lux,iseed,k1,k2)
c      print*,'But c-ranlux used...'

      ilux = 2
      call drnlx_c_init(ilux,iseed) ! for C version of ranlux
      call srnlx_c_init(ilux,iseed) ! for C version of ranlux
      return
      end
*******************************************************************************
      subroutine getrndstatus(n)
      integer n(104)
      call rnlxdstate_c(n)
      return
      end
*******************************************************************************
      subroutine rndreset(n)
      integer n(104)
      call rnlxdreset_c(n)
      return
      end
************************************************
      subroutine getrnd(csi8,n)
c      subroutine ranlux(csi4,n)
! it can be modified by the user
      integer n
      double precision csi8(n)
      real*4 csi4(n)
c      call ranlux(csi4,n)
c      call srnlx_c(csi4,n) ! for C version of ranlux
c      csi8 = 1.d0 *csi4
c      return
      call drnlx_c(csi8,n)      ! for C version of ranlux

      return
      end
************************************************
      subroutine getdayshuursminutesseconds(sin,d,h,m,s)
      implicit none
      integer sin,d,h,m,s,sh,dins,hins,mins
      parameter (dins = 86400)
      parameter (hins = 3600)
      parameter (mins = 60)
      sh = sin
      d  = sh/dins
      sh = sh - d*dins
      h  = sh / hins
      sh = sh - h*hins
      m  = sh/mins
      s  = sh - m*mins
      return
      end
*****************************

      subroutine D0IRyon(k1,k2,k3,m1q,m2q,m3q,m4q,cond,p1,p3)
c     checks wether D0 is IR and if there is a mass s'>4*mp**2
c     cond==true (IR and s' exists), ==false (not IR or s' doesn't exist)
c     In the convention
c
c     D0= \int d^4 q 1/(q2-lambda2)*1/((q+p1)^2-me^2)*1/((q+p3)^2-mp^2)*1/(..
c
c     If the D0 Is IR the routine returns also p1 and p3 (on shell)
      implicit none
      double precision k1(0:3),k2(0:3),k3(0:3)
      double precision p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      double precision pf(0:3)
      double precision p1LT(0:3),p2LT(0:3),p3LT(0:3),p4LT(0:3)
      complex*16 m1q,m2q,m3q,m4q
      external dotq
      real*16 dotq
      double precision masses(4),massesbck(4)
      double precision momenta(4,0:3)
      external dot
      real*8 dot
      external closetomassc
      complex*32 closetomassc
      integer i,ifound,count,isp,countm
      logical cond,cond1
      double precision ame,ammu,convfac,alpha,pi,ame2,ampi2,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      double precision reldiff,reldiff1

      p1=0.d0
      p3=0.d0

      masses(1)  = real(m1q)
      masses(2)  = real(m2q)
      masses(3)  = real(m3q)
      masses(4)  = real(m4q)

      momenta(1,:)=[0.d0,0.d0,0.d0,0.d0]
      momenta(2,:)=k1
      momenta(3,:)=k2
      momenta(4,:)=k3

      countm=0
      cond1=.false.
      cond=.false.
!     Mi interessano solo le D0 dispersive, ossia quelle in cui c'è
!     una massa dispersiva > 4*M_pi^2
      do i=1,4
         if(masses(i).le.4.d0*ampi**2) then
            countm=countm+1
      endif
      enddo

      if(countm.eq.4) return
!     se non c'è nemmeno un propagatore massless non può essere IR

      do i=1,4
         if(masses(i).eq.0.d0) then
            ifound=i
            cond1=.true.
         endif
      enddo

      if(.not.cond1) return

      do i=1,4
         if(i.ne.ifound) then
            reldiff=abs((masses(i)-ame**2)/ame**2)
            reldiff1=abs((masses(i)-ampi**2)/ampi**2)
            if(min(reldiff,reldiff1).ge.1d-5) isp=i
         endif
      enddo

c     il primo propagatore a questo punto quando q->0 diverge, quindi count da 1
      count=1
      if(cond1) then
         do i=1,4
            if((i.ne.ifound).and.(i.ne.isp)) then
               momenta(i,:)=momenta(i,:)-momenta(ifound,:)
               pf=momenta(i,:)
               if(abs((dot(pf,pf)-masses(i))/masses(i)).le.4d-5) then
                  count=count+1
                  if(abs((dot(pf,pf)-ame**2)/ame**2).le.4d-5) then
                     p1 = pf
                  elseif(abs((dot(pf,pf)-ampi**2)/ampi**2).le.4d-5) then
                     p3 = pf
                  endif
               endif
            endif
         enddo
         if(count.ge.3) then
            cond=.true.
         endif
      else
         return
	endif
	return
	end
*****************************************
      function setrez(a)
      double complex a,setrez
      setrez=(a-conjg(a))/2.d0
      return
      end

**********************

      function setrezq(a)
      complex*32 a,setrezq
      setrezq=(a-conjg(a))/2.q0
      return
      end
************************
      function check_invariants(p1,p2,p3,p4,q)
      implicit double precision (x)
      real*8 qph(40,0:3),p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3),pt(0:3)
      real*8 p4t(0:3),p3t(0:3)
      external dot
      real*8 dot
      external tridot
      real*8 tridot

      real*8 th1,th2,th3,th4,pi
      common/checkinvariants/lim,switchcollier
      integer switchcollier
      double precision lim

      common/lt/ltint,quadevents,ilt
      integer ltint,quadevents,ilt

      common/gvmdchecks/iscoll,fscoll
      integer iscoll,fscoll

      ltint =0
      iscoll=0
      fscoll=0

      x12  =dot(p1+p2,p1+p2)
      x13  =dot(p1-p3,p1-p3)
      x14  =dot(p1-p4,p1-p4)
      x15  =dot(p1,q)
      x23  =dot(p2-p3,p2-p3)
      x24  =dot(p2-p4,p2-p4)
      x25 = dot(p2,q)
      x34 = dot(p3+p4,p4+p4)
      x35 = dot(p3,q)
      x45 = dot(p4,q)

 !     if (min(abs(x15),abs(x25),abs(x35),abs(x45)).le.lim .or.
      if(min(abs(x13),abs(x24)).le.1d-8) then
         ltint=1
         quadevents=quadevents+1
      endif

      pi = 4.d0*atan(1.d0)

      th1= tridot(p1,q)/dsqrt(tridot(p1,p1)*q(0)**2)
      th2= tridot(p2,q)/dsqrt(tridot(p2,p2)*q(0)**2)
      th3= tridot(p3,q)/dsqrt(tridot(p3,p3)*q(0)**2)
      th4= tridot(p4,q)/dsqrt(tridot(p4,p4)*q(0)**2)

      if((abs(acos(th1)).le.1.d-5).or.(abs(acos(th2)).le.1.d-5)) then
         iscoll=1
      endif
*--------THIS TO CHECK WETHER P3 AND P4 ARE ALMOST LINEAR DEPENDENT--------*
*--------WE BUILD THE ORTOGONAL COMPONENT OF P4 W.R.T. P3------------------*
      p4t=p4/dsqrt(tridot(p4,p4))
      p3t=p3/dsqrt(tridot(p3,p3))
      pt=p4t-tridot(p3t,p4t)*p3t/tridot(p3t,p3t)

      if(dsqrt(tridot(pt,pt)).le.1d-2) then
         ltint = 1
         fscoll= 1
      endif
!      iscoll=1
!      fscoll=1
      end

*******************************************************************************
      subroutine getsignalphot(p1,p2,p3,p4,qph,ng,ind,qind)
      implicit none
      real*8 qph(40,0:3),p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      real*8 enhard,spd,spdi,c1,c2,c3,c4,enphot,en
      integer k,i,ind,qind,ng
      external dot
      real*8 dot
      external tridot
      real*8 tridot
      real*8 sang1,sang2,sang3,sang4
      common/cutphot/phind
      integer phind
      common/radoption/ifisrfsr
      integer ifisrfsr
      logical cond
      character*2 fs
      common/finalstate/fs

*******THE ME PHOTON IS CHOSEN AS THE HARDEST
      cond=(fs.eq.'mr'.or.fs.eq.'pr')

        if(ind.eq.1) then
         enhard =0d0

         do i = 1,ng
            if(qph(i,0).gt.0.d0) then
               enphot = qph(i,0)
               if (enphot.ge.enhard) then
                  enhard = enphot
                  qind = i
               else

               endif
            endif
         enddo
         return
	endif
******THE ME PHOTON IS CHOSEN AS ANTI-KT

	if(ind.eq.2) then
           spd = 0.d0
           do k = 1,ng
              q=qph(k,:)
              c1=dot(q,p1)
              c2=dot(q,p2)
              if(c1.le.c2) spdi=c1
              if(c2.le.c1) spdi=c2
              if(spdi.ge.spd) then
                 spd=spdi
                 qind=k
              endif
           enddo

        endif

******THE ME PHOTON IS CHOSE AS THE CKKW-FARTHEST FROM THE CHARGED LEGS
	if(ind.eq.3) then

           spd  = -1d10
           qind = 1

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

              if (c1.le.c2.and.c1.le.c3.and.c1.le.c4) spdi =c1
              if (c2.le.c1.and.c2.le.c3.and.c2.le.c4) spdi =c2
              if (c3.le.c2.and.c3.le.c1.and.c3.le.c4) spdi =c3
              if (c4.le.c1.and.c4.le.c2.and.c4.le.c3) spdi =c4

              if (cond.and.ifisrfsr.eq.10) then
                 if (c1.lt.c2) spdi = c1
                 if (c2.lt.c1) spdi = c2
              elseif (cond.and.ifisrfsr.eq.01) then
                 if (c3.lt.c4) spdi = c3
                 if (c4.lt.c3) spdi = c4
              endif

              if(spdi.ge.spd) then
                 spd=spdi
                 qind=k
              endif
           enddo
         return
	 endif

         return
	end



*******************************************************************************
      subroutine gettwophot(p1,p2,p3,p4,qph,ng,qind,qind2)
      implicit none
      external tridot
      real*8 tridot,en,eta1,eta2,phi1,phi2
      real*8 qph(40,0:3),qphi(40,0:3)
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      real*8 enhard,spd,spdi,c1,c2,c3,c4,enphot,a1,a2,a3,a4
      real*8 b1,b2,b3,b4
      dimension a1(0:3)
      integer k,i,ind,qind,ng,qind2
      external dot
      real*8 dot
      common/radoption/ifisrfsr
      integer ifisrfsr
      logical cond
      character*2 fs
      common/finalstate/fs

      cond=(fs.eq.'mr'.or.fs.eq.'pr')



        qphi=qph
        spd=0d0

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




                if (c1.le.c2.and.c1.le.c3.and.c1.le.c4) spdi =c1
                if (c2.le.c1.and.c2.le.c3.and.c2.le.c4) spdi =c2
                if (c3.le.c2.and.c3.le.c1.and.c3.le.c4) spdi =c3
                if (c4.le.c1.and.c4.le.c2.and.c4.le.c3) spdi =c4

                if (cond.and.ifisrfsr.eq.10) then
                   if (c1.lt.c2) spdi = c1
                   if (c2.lt.c1) spdi = c2
                elseif (cond.and.ifisrfsr.eq.01) then
                   if (c3.lt.c4) spdi = c3
                   if (c4.lt.c3) spdi = c4
                endif

                if(spdi.ge.spd) then
                   spd=spdi
                   qind=k
                endif
             enddo



       qphi(qind,:)=0d0

       spd=0d0

        do k = 1,ng


           if(k.ne.qind) then

              q= qphi(k,:)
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


                if (c1.le.c2.and.c1.le.c3.and.c1.le.c4) spdi =c1
                if (c2.le.c1.and.c2.le.c3.and.c2.le.c4) spdi =c2
                if (c3.le.c2.and.c3.le.c1.and.c3.le.c4) spdi =c3
		if (c4.le.c1.and.c4.le.c2.and.c4.le.c3) spdi =c4

                if (cond.and.ifisrfsr.eq.10) then
                   if (c1.lt.c2) spdi = c1
                   if (c2.lt.c1) spdi = c2
                elseif (cond.and.ifisrfsr.eq.01) then
                   if (c3.lt.c4) spdi = c3
                   if (c4.lt.c3) spdi = c4
                endif

                if(spdi.ge.spd) then
                   spd=spdi
                   qind2=k
                endif
                endif
         enddo

        return
        end
*********
      subroutine check_propagators(p1,p2,qph,ng,p1m,p2m,qph2,error)
      implicit none
      external tridot
      real*8 tridot,en,eta1,eta2,phi1,phi2
      real*8 qph(40,0:3),qph2(40,0:3)
      real*8 p1(0:3),p2(0:3),p1m(0:3),p2m(0:3),q(0:3)
      real*8 enhard,spd,spdtwo,spd1,spd2
      real*8 b1,b2,b3,b4
      common/counterg5/counterg4
      integer counterg4
      integer k,i,ind,qind,ng,qind2,error
      external dot
      real*8 dot
      error=0
      spd=1.d16

      do k=1,ng
         q=qph(k,:)
         spd1=abs(dot(p1-q,p1-q)-dot(p1,p1))
         spd2=abs(dot(p2-q,p2-q)-dot(p2,p2))

         if((spd1.le.spd2).and.spd1.le.spd) spd=spd1
         if((spd2.le.spd1).and.spd2.le.spd) spd=spd2
      enddo

      spdtwo=1.d16
      do k=1,2
         q=qph2(k,:)
         spd1=abs(dot(p1m-q,p1m-q)-dot(p1,p1))
         spd2=abs(dot(p2m-q,p2m-q)-dot(p2,p2))

         if((spd1.le.spd2).and.spd1.le.spdtwo) spdtwo=spd1
	 if((spd2.le.spd1).and.spd2.le.spdtwo) spdtwo=spd2
      enddo
      if(spd/spdtwo.ge.20.d0) then
         error=1
      endif

      return
        end

***********
      subroutine getcmaxmin(cmax,cmin)
! guessed cos_max and min due to beam energy spread...
      implicit double precision (a-h,o-z)
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/ecms/ecms,ecmsnom
      common/beamspreadsigmas/esig1,esig2
      character*2 fs
      common/finalstate/fs

      cmax   = cos(thmin)
      cmin   = cos(thmax)

      if (esig1.lt.1d-12.and.esig2.lt.1d-12) return

      pi = 4.d0*atan(1.d0)

      eb = ecmsnom * 0.5d0

      sig = 3.89d0
      ebmin = min(eb - sig*esig1,eb - sig*esig2)
      ebmax = max(eb + sig*esig1,eb + sig*esig2)

      iwarn = 0
      if (ebmin.lt.0.5d0*eb) iwarn = 1
      if (ebmax.gt.1.5d0*eb) iwarn = 1

      b1 = (ebmax - ebmin)/(ebmax+ebmin)
      b2 = -b1

      g  = 1.d0/sqrt(1.d0-b1*b1)

      c1 = (cmax - b1)/sqrt(1.d0+b1*b1 - 2.d0 * b1 * cmax)
      c2 = (cmax - b2)/sqrt(1.d0+b2*b2 - 2.d0 * b2 * cmax)

      c3 = (cmin - b1)/sqrt(1.d0+b1*b1 - 2.d0 * b1 * cmin)
      c4 = (cmin - b2)/sqrt(1.d0+b2*b2 - 2.d0 * b2 * cmin)

      cmin = min(c1,c2,c3,c4)
      cmax = max(c1,c2,c3,c4)

      cmin = cmin*1.000005d0
      cmax = cmax*1.000005d0

      if (cmax.gt. 1.d0) cmax =  1.d0
      if (cmin.lt.-1.d0) cmin = -1.d0

      if (fs.eq.'ee') then
         if (cmax.gt.0.99999d0.or.cmin.lt.-0.99999d0) then
            do k = 1,10
            print*,'CM angular range too large because of energy spread'
            print*,'The code can not proceed. Stopping here.'
            enddo
            stop
         endif
      endif

      if (iwarn.gt.0) then
         do k = 1,10
            print*,'Energy spread quite large: expect edge effects'
            print*,' Consider generating on a larger angular range'
            print*,' than your volume'
         enddo
      endif

c      print*,cos(thmin),cos(thmax)
c      print*,cmax,cmin
c      print*,acos(cmax)*180.d0/pi,acos(cmax/1.000005d0)*180.d0/pi

      return
      end
****************************************************
      subroutine spreadbeams(s1,s2,ame,am,pb1,pb2,ie)
      implicit double precision (a-h,o-z)
      common/ecms/ecms,ecmsnominal
      dimension pb1(0:3),pb2(0:3)
      common/beamspreadc/ifirst
      data ifirst /0/

      if (ifirst.eq.0) then
         ecmsnominal = ecms
         ifirst = 1
      endif

      ie = 0

      ecms = ecmsnominal

      eb1 = ecms * 0.5d0
      eb2 = eb1

      if (s1.gt.1.d-12) eb1 = gau_spread(eb1,s1)
      if (s2.gt.1.d-12) eb2 = gau_spread(eb2,s2)

      if (eb1.lt.ame.or.eb2.lt.ame) then
         ie = 1
         return
      endif

      b1 = (1.d0-ame/eb1)*(1.d0+ame/eb1)
      b1 = sqrt(b1)

      b2 = (1.d0-ame/eb2)*(1.d0+ame/eb2)
      b2 = sqrt(b2)

      pb1(0) =  eb1
      pb1(1) =  0.d0
      pb1(2) =  0.d0
      pb1(3) =  eb1*b1
      pb2(0) =  eb2
      pb2(1) =  0.d0
      pb2(2) =  0.d0
      pb2(3) = -eb2*b2

      ecms = sqrt(dot(pb1+pb2,pb1+pb2))

      if (ecms.lt.2.d0*am) then
         ie = 1
      endif

      return
      end
*********************************************************************
      function gau_spread(e,s)
      implicit double precision (a-h,o-z)
      real*8 csi(2)
      common/gauspreadfun/tpi,x1,x2,ifirst,icalc
      common/gsptest/sum,sum2,ic
      data ifirst /0/
      if (ifirst.eq.0) then
         tpi = 8.d0 * atan(1.d0)
         ifirst = 1
         icalc = 1
         ic = 0
         sum  = 0.d0
         sum2 = 0.d0
      endif

***   using Box-Mueller algorithm to generate 2 normal numbers
      x = 0.d0
      if (icalc.eq.1) then
         call getrnd(csi,2)
         cs1 = csi(1)
         cs2 = csi(2)
         r   = sqrt(-2.d0*log(cs1))
         sf  = sin(tpi*cs2)
         cf  = cos(tpi*cs2)
         x1 = r*sf
         x2 = r*cf

         x     = x1
         icalc = 0
      else
         x     = x2
         icalc = 1
      endif

      gau_spread = e + s*x

c      ic = ic + 1
c      sum  = sum  + gau_spread
c      sum2 = sum2 + gau_spread*gau_spread
c      if (mod(ic,1000000).eq.0)
c     .     print*,sum/ic,sqrt(abs(sum2/ic - (sum/ic)**2))

      return
      end
*********************************************************************
      subroutine printstatus(icode,kl,p1,p2,qph,xs,var,varb,sd,sdm,fm)
      implicit double precision (a-h,o-z)
      integer*8 kl,iwriteout
      character*12 col(20)
      common/colors/col
      dimension p1(0:3),p2(0:3),qph(40,0:3),q(0:3)
      dimension pin1(0:3),pin2(0:3),ptmp(0:3)
      common/ifirstprst/ifirst,icount,procid,statusfile,machine
      data ifirst /1/
      data icount /0/
      character*2 fs
      common/finalstate/fs
      common/ecms/ecms,ecmsnom
      common/nphot_mode/nphotmode
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/zparameters/zm,gz,ve,ae,rv,ra,wm,s2th,gfermi,sqrt2,um
      common/energiabeam/ebeam
      common/parameters/ame,ammu,convfac,alpha,pi
      common/intinput/iwriteout,iseed,nsearch,iverbose
      common/ialpharunning/iarun
      common/idebugging/idebug
      common/momentainitial/pin1,pin2
      common/radpattern/nph(4)

      integer isvec(104)
      common/rlxstatus/isvec

      character*20 statusfile,procid,machine

      if (icount.eq.0) then
         call itoa(getpid(),procid)
         call hostnm(machine)
         statusfile = 'printstatus-'//procid
      endif

      open(543,file=statusfile,status='unknown',access='append')

      icount = icount + 1
      nfot = nph(1)+nph(2)+nph(3)+nph(4)
      amfs = 0.d0
      if (fs.eq.'ee') amfs = ame
      if (fs.eq.'mm'.or.fs.eq.'mr'.or.fs.eq.'mi') amfs = ammu
      write(543,*)'>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>'
      write(543,*)'printing point & event n.: ',icode,', ',kl
      write(543,*)'final state: ',fs
      write(543,'(1x,A,f25.16,A,f25.16)')'cross section: ',xs,' +-',var
      write(543,'(1x,A,f25.16,A,f25.16)')'var now and bfr: ',var,',',
     .     varb
      write(543,'(1x,A,f25.8)')        'diff. xsect: ',sd
      write(543,'(1x,A,f25.8)')        'max xsect:   ',sdm
      write(543,'(1x,A,f25.16)')        'fmax (should be < max. xs): ',
     .     fm
      write(543,*)'n. phot. ',nfot,' and rad. pattern ',nph
      write(543,*)'  p1 ',pin1
      write(543,*)'  p2 ',pin2
      write(543,*)'  p3 ',p1
      write(543,*)'  p4 ',p2
      if (nfot.gt.0) then
         do k = 1,nfot
            q(0) = qph(k,0)
            q(1) = qph(k,1)
            q(2) = qph(k,2)
            q(3) = qph(k,3)
            write(543,*)k,' q ',q
         enddo
      endif

      write(543,'(1x,A,f25.16)')'th. angle p3-p1',angledeg(p1,pin1)
      write(543,'(1x,A,f25.16)')'th. angle p4-p1',angledeg(p2,pin1)
      write(543,'(1x,A,f25.16)')'th. angle p3-p4',angledeg(p1,p2)
      write(543,'(1x,A,f25.16)')'acoll. p3-p4   ',acollinearity(p1,p2)
      if (nfot.gt.0) then
         do k = 1,nfot
            q(0) = qph(k,0)
            q(1) = qph(k,1)
            q(2) = qph(k,2)
            q(3) = qph(k,3)
            write(543,'(1x,i2,A,f25.16)')k,' angle q-p1 ',
     .           angledeg(q,pin1)
            write(543,'(1x,i2,A,f25.16)')k,' angle q-p2 ',
     .           angledeg(q,pin2)
            write(543,'(1x,i2,A,f25.16)')k,' angle q-p3 ',angledeg(q,p1)
            write(543,'(1x,i2,A,f25.16)')k,' angle q-p4 ',angledeg(q,p2)
         enddo
      endif
      write(543,*)'invariants:'
      do k = 0,3
         ptmp(k) = pin1(k)+pin2(k)
      enddo
      s12 = dot(ptmp,ptmp)
      do k = 0,3
         ptmp(k) = p1(k)+p2(k)
      enddo
      s34 = dot(ptmp,ptmp)
      do k = 0,3
         ptmp(k) = pin1(k)-p1(k)
      enddo
      t13 = dot(ptmp,ptmp)
      do k = 0,3
         ptmp(k) = pin2(k)-p2(k)
      enddo
      t24 = dot(ptmp,ptmp)
      do k = 0,3
         ptmp(k) = pin1(k)-p2(k)
      enddo
      u14 = dot(ptmp,ptmp)
      do k = 0,3
         ptmp(k) = pin2(k)-p1(k)
      enddo
      u23 = dot(ptmp,ptmp)
      write(543,'(1x,A,f25.16,f25.16,f25.16)')'s12 s34 t13',s12,s34,t13
      write(543,'(1x,A,f25.16,f25.16,f25.16)')'t24 u14 u23',t24,u14,u23
      if (nfot.gt.0) then
         do k = 1,nfot
            q(0) = qph(k,0)
            q(1) = qph(k,1)
            q(2) = qph(k,2)
            q(3) = qph(k,3)
            write(543,'(1x,i2,A,f25.16)')k,' p1q',dot(pin1,q)
            write(543,'(1x,i2,A,f25.16)')k,' p2q',dot(pin2,q)
            write(543,'(1x,i2,A,f25.16)')k,' p3q',dot(p1,q)
            write(543,'(1x,i2,A,f25.16)')k,' p4q',dot(p2,q)
         enddo
      endif
      write(543,*)'Ranlux status:'
      do kk = 1,104
         write(543,*)'       isvec(',kk,') =',isvec(kk)
      enddo
      write(543,*)'>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>'

      close(543)

      return
      end

      subroutine itoa(int,a)
      implicit integer (h-n)
      implicit character (a-g)
      character*(*) a
      parameter (nbase=10)
      call resetname(a)
      ichar0 = ichar('0')
      idiv = nbase
      i    = int
      ncifre    = 1
      do while((i/idiv).gt.0)
         idiv = idiv * nbase
         ncifre = ncifre+1
      enddo
      idiv = idiv/nbase
      do k =1,ncifre
         icifra = i/idiv
         ia = icifra + ichar0
         a(k:k) = char(ia)
         i = i - icifra*idiv
         idiv = idiv/nbase
      enddo
      return
      end
      subroutine resetname(name)
      integer i
      character*(*) name
      do i = 1,len(name)
         name(i:i) = ' '
      enddo
      return
      end


**
      function acollinearity(p1,p2)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3)
      parameter (pi = 3.1415926535897932384626433832795029D0)
      common/acollcommon/ifirst
      data ifirst /0/
      if (ifirst.eq.0) then
c         print*,'CHANGED ACOLLINEARITY DEFINITION!'
c         print*,'CHANGED ACOLLINEARITY DEFINITION!'
c         print*,'CHANGED ACOLLINEARITY DEFINITION!'
         ifirst = 1
      endif
      a1 = acos(p1(3)/sqrt(tridot(p1,p1)))*180.d0/pi
      a2 = acos(p2(3)/sqrt(tridot(p2,p2)))*180.d0/pi

C for me this one is more sensible....
c      a1 = 0.d0
c      a2 = tridot(p1,p2)/sqrt(tridot(p1,p1))/sqrt(tridot(p1,p1))
c      if (a2.lt.-1.d0) a2 = -1.d0
c      if (a2.gt. 1.d0) a2 =  1.d0
c      a2 = acos(a2) * 180.d0/pi

      acollinearity = abs(180.d0 - a1 - a2)
      return
      end

      function acollinearityrad(p1,p2)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3)
      parameter (pi = 3.1415926535897932384626433832795029D0)
      common/acollcommon/ifirst
      data ifirst /0/
      if (ifirst.eq.0) then
c         print*,'CHANGED ACOLLINEARITY DEFINITION!'
c         print*,'CHANGED ACOLLINEARITY DEFINITION!'
c         print*,'CHANGED ACOLLINEARITY DEFINITION!'
         ifirst = 1
      endif

      a1 = acos(p1(3)/sqrt(tridot(p1,p1)))
      a2 = acos(p2(3)/sqrt(tridot(p2,p2)))

C for me this one is more sensible....
c      a1 = 0.d0
c      a2 = tridot(p1,p2)/sqrt(tridot(p1,p1))/sqrt(tridot(p1,p1))
c      if (a2.lt.-1.d0) a2 = -1.d0
c      if (a2.gt. 1.d0) a2 =  1.d0
c      a2 = acos(a2)

      acollinearityrad = abs(pi - a1 - a2)
      return
      end

      function cosine(p1,p2)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3)
      p1modm1 = 1.d0/sqrt(tridot(p1,p1))
      p2modm1 = 1.d0/sqrt(tridot(p2,p2))
      cosine = tridot(p1,p2)*p1modm1*p2modm1
      return
      end

      function angledeg(p1,p2)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3)
      parameter (pi = 3.1415926535897932384626433832795029D0)
      c = cosine(p1,p2)
      if (c.ge. 1.d0) c =  1.d0
      if (c.le.-1.d0) c = -1.d0
      angledeg = acos(c)*180.d0/pi
      return
      end


      subroutine rot(idir,vect,pin,pout)
      implicit double precision (a-h,o-z)
      double precision pin(0:3),pout(0:3),pp(0:3),r(3,3),
     >     vers(3),vect(0:3)
* This subroutine rotates the 4-vector pin in the frame where the z-axis is
* directed along the 4-vector vect(0,1,2,3). The rotated vector is stored
* in pout
* idir =  1 ---> direct rotation matrix
* idir = -1 ---> inverse rotation matrix
      pp(0) = pin(0)
      pp(1) = pin(1)
      pp(2) = pin(2)
      pp(3) = pin(3)

      vmo = 1.d0/sqrt(vect(1)**2+vect(2)**2+vect(3)**2)
      vers(1) = vect(1)*vmo
      vers(2) = vect(2)*vmo
      vers(3) = vect(3)*vmo
      vt = sqrt(vers(1)**2+vers(2)**2)

!   BUG - pointed out by CLEO people
!      v1ovt = vers(1)/vt
!      if (vt.eq.0.d0) v1ovt = 0.d0
!      v2ovt = vers(2)/vt
!      if (vt.eq.0.d0) v2ovt = 1.d0

      v1ovt = 0.d0
      v2ovt = 1.d0
      if (vt.gt.0.d0) then
         v1ovt = vers(1)/vt
         v2ovt = vers(2)/vt
      endif

      if (idir.eq.(-1)) then    !! INVERSE rotation matrix
         r(1,1) =  vers(3)*v1ovt
         r(1,2) = -v2ovt
         r(1,3) =  vers(1)
         r(2,1) =  vers(3)*v2ovt
         r(2,2) =  v1ovt
         r(2,3) =  vers(2)
         r(3,1) = -vt
         r(3,2) =  0.d0
         r(3,3) =  vers(3)
      else  ! if (idir.eq.1) !! DIRECT rotation matrix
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
      pout(0) = pp(0)
      pout(1) = r(1,1)*pp(1) + r(1,2)*pp(2) + r(1,3)*pp(3)
      pout(2) = r(2,1)*pp(1) + r(2,2)*pp(2) + r(2,3)*pp(3)
      pout(3) = r(3,1)*pp(1) + r(3,2)*pp(2) + r(3,3)*pp(3)
      return
      end
*
      subroutine getphi(rnd,ph,w)
      implicit double precision (a-h,o-z)
      parameter (pi = 3.1415926535897932384626433832795029D0)
      real*8 rnd
      ph = 2.d0*pi*rnd
      w  = 2.d0*pi
      return
      end
*
      function getphiangle(ppp)
      implicit double precision (a-h,o-z)
      dimension ppp(0:3)
      parameter (pi = 3.1415926535897932384626433832795029D0)
      pm = sqrt(ppp(1)**2+ppp(2)**2+ppp(3)**2)
      c  = ppp(3)/pm
      s  = sqrt(1.d0-c**2)
      if (s.eq.0.d0) then
         getphiangle = 0.d0
         return
      else
         arg = ppp(1)/pm/s
*  avoiding numerical problems......
         if (abs(arg).ge.1.d0) then
            iarg = arg
            arg  = iarg
         endif
         if (ppp(2).ge.0.d0) getphiangle = acos(arg)
         if (ppp(2).lt.0.d0) getphiangle = 2.d0*pi-acos(arg)
      endif
      return
      end
************************************************
      function factorial(n)
      integer n,nl
      double precision factorial
      double precision factarray(0:15)
      common/factarray/factarray
      data factarray /
     .     1d0,             !  0
     .     1d0,             !  1
     .     2d0,             !  2
     .     6d0,             !  3
     .     24d0,            !  4
     .     120d0,           !  5
     .     720d0,           !  6
     .     5040d0,          !  7
     .     40320d0,         !  8
     .     362880d0,        !  9
     .     3628800d0,       ! 10
     .     39916800d0,      ! 11
     .     479001600d0,     ! 12
     .     6227020800d0,    ! 13
     .     87178291200d0,   ! 14
     .     1307674368000d0/ ! 15
      if (n.le.15) then
         factorial = factarray(n)
         return
      endif
      nl = n
      factorial = 1.d0
      do while(nl.gt.0)
         factorial = dble(nl) * factorial
         nl = nl - 1
      enddo
      return
      end
***********
      function eikonalintegral(p1,p2,p3,p4,ch,masses)
      implicit double precision (a-h,l,m,o-z)
      parameter (npart = 4)
      dimension eta(npart),p(0:3),q(0:3),pmat(npart,0:3)
      dimension masses(npart),ch(npart)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3)
! ch are the charges of the field (not anti-field!!)
! Use this convention: the integer factor in front of the charge
! must be
! -1 --> for incoming particle
! -1 --> for outgoing anti-particle
! +1 --> for outgoing particle
! +1 --> for incoming anti-particle
      eta(1) = -1.d0 * ch(1)
      eta(2) =  1.d0 * ch(2)
      eta(3) =  1.d0 * ch(3)
      eta(4) = -1.d0 * ch(4)
*
      do k = 0,3
         pmat(1,k) = p1(k)
         pmat(2,k) = p2(k)
         pmat(3,k) = p3(k)
         pmat(4,k) = p4(k)
      enddo

! off-diagonal contributions
      softint = 0.d0
      do i = 1,npart-1
         do j = i+1,npart
            etaij = eta(i) * eta(j)
            if (abs(etaij).gt.1.d-3) then
               call rescale_momenta_new(npart,i,j,pmat,masses,p,q)
               q2 = dot(q,q)
               vl = dot(p,p) - q2
               vl = vl/2.d0
               v  = vl/(p(0) - q(0))
               arglog = 1.d0+2.d0*vl/q2
               terminfra = log(arglog)

               tot = terminfra ! + termfinite(p,q,v)
               tot = - tot *2.d0*dot(p,q)/vl* etaij
               tot = tot * 2.d0 ! this is the double product when
                                ! squaring the eikonal
               softint  = softint + tot
            endif
         enddo
      enddo
      soft_integral = softint
      softint = -4.d0 * (eta(1)**2+eta(2)**2+eta(3)**2+eta(4)**2)
      soft_integral = soft_integral + softint
      soft_integral = soft_integral/16.d0
      eikonalintegral = soft_integral
      return
      end
***

      subroutine rescale_momenta_new(npart,i,j,pmat,masses,p,q)
*     Come rescale_momenta, ma con p1.p2 = m1 m2 + D e D >= 0 calcolato
*     senza cancellazioni:
*       D = (m1 E2 - m2 E1)^2/(E1 E2 - m1 m2 + P1 P2) + P1 P2 (1-cos th)
*     (E ricostruite on-shell dalle masse nominali, 1-cos th = |n1-n2|^2/2),
*     cosi' p1p2**2 - m12*m22 = D*(D + 2 m1 m2) >= 0 sempre.
      implicit double precision (a-h,m,o-z)
      dimension p(0:3),q(0:3),pmat(npart,0:3),masses(npart)
      dimension p1(0:3),p2(0:3)
      do k = 0,3
         p1(k) = pmat(i,k)
         p2(k) = pmat(j,k)
      enddo
      m12 = masses(i)**2
      m22 = masses(j)**2
      xm1 = masses(i)
      xm2 = masses(j)
      pm1 = sqrt(p1(1)**2+p1(2)**2+p1(3)**2)
      pm2 = sqrt(p2(1)**2+p2(2)**2+p2(3)**2)
      e1  = sqrt(pm1**2+m12)
      e2  = sqrt(pm2**2+m22)
      omc = 0.5d0*( (p1(1)/pm1-p2(1)/pm2)**2
     >     + (p1(2)/pm1-p2(2)/pm2)**2 + (p1(3)/pm1-p2(3)/pm2)**2 )
      dd  = (xm1*e2-xm2*e1)**2/(e1*e2-xm1*xm2+pm1*pm2) + pm1*pm2*omc
      p1p2 = xm1*xm2 + dd
      sq   = sqrt(dd*(dd+2.d0*xm1*xm2))
      rho1 = (p1p2 + sq) / m12
      rho2 = (p1p2 - sq) / m12
      rho  = rho1
      if ( (rho1*p1(0)-p2(0)) .gt. 0.d0) rho = rho1
      if ( (rho2*p1(0)-p2(0)) .gt. 0.d0) rho = rho2
      do k = 0,3
         p(k) = rho * p1(k)
         q(k) = p2(k)
      enddo
      return
      end
*
      double precision function lambda(x,y,z)
      double precision x,y,z
      lambda = x**2+y**2+z**2 - 2.d0*x*y - 2.d0*x*z - 2.d0*y*z
      return
      end
*
      subroutine exchange_mom(p1,p2)
      implicit none
      double precision p1(0:3),p2(0:3),p4(0:3)
      integer i
      do i=0,3
         p4(i)=p1(i)
      enddo
      do i=0,3
         p1(i)=p2(i)
      enddo
      do i=0,3
         p2(i)=p4(i)
      enddo
      return
      end
*
***
      subroutine new_boost(p,q,qq,idir)
      implicit double precision (a-h,o-z)
      integer idir
      double precision p(0:3),q(0:3),qq(0:3),vboost(0:3)
      double precision b,g,p0mu,m_sq
! idir =  1: q is boosted where p is at rest and put in qq
! idir = -1: q, in the frame where p is at rest, is boosted where p is not
!            at rest. The boosted q is put in qq.

      m_sq = p(0)**2 - dot_product(p(1:3), p(1:3))

      if (m_sq .le. 0.d0) then
          qq = q
          return
      endif

      g = p(0)/sqrt(m_sq) ! gamma of the boost

      if (g.eq.1.d0) then
         qq = q
         return
      endif

      p0mu = 1.d0/p(0)
      vboost(0) = 0.d0

      if (idir.eq.1) then
         vboost(1:3) = p(1:3)*p0mu
      else
         vboost(1:3) = -p(1:3)*p0mu
      endif

      call boost(g,vboost,q,qq)
      return
      end
**
      subroutine boost(g,v,p,q)
      implicit double precision (a-h,o-z)
      double precision p(0:3),q(0:3),pp(0:3),v(0:3)
! this is essential if boost is called with the same momenta as arguments!!!!
      pp   = p
      ppdv = tridot(pp,v)
      v2   = v(1)**2+v(2)**2+v(3)**2
*
      q(0)   = g*(pp(0)-ppdv)
c     x      = (g - 1.d0)*ppdv/v2 - g*pp(0)
      x      = g*( g/(1.d0+g) *ppdv - pp(0))
      q(1:3) = pp(1:3) + x*v(1:3)
      return
      end
**
      function dot(p,q)
      implicit double precision (a-h,o-z)
      double precision p(0:3),q(0:3)
      dot=p(0)*q(0)-p(1)*q(1)-p(2)*q(2)-p(3)*q(3)
      return
      end

*****
      function qdot(p,q)
      implicit none
      real*16 qdot
      real*16 p(0:3),q(0:3)

      qdot=p(0)*q(0)-p(1)*q(1)-p(2)*q(2)-p(3)*q(3)
      return
      end

*****************
      function dotq(p,q)
      real*16 dotq
      double precision p(0:3),q(0:3)
      dotq=p(0)*q(0)-p(1)*q(1)-p(2)*q(2)-p(3)*q(3)
      return
      end
*************
	subroutine conv_mauro(pin1cl,pin2cl,p1cl,p2cl,q,pin,pout)

      implicit double precision (a-h,o-z)
      dimension pin1cl(0:3),pin2cl(0:3),p1cl(0:3),p2cl(0:3),q(0:3)
      dimension pin1cl1(4),pin2cl1(4),p1cl1(4),p2cl1(4),qcl(4)

      dimension pclin(4,2),pclout(4,3),pin(4,2),pout(4,3)


        do ki = 1,3
            pin1cl1(ki) = pin1cl(ki)
	    pin2cl1(ki) = pin2cl(ki)
            p1cl1(ki) = p1cl(ki)
            p2cl1(ki) = p2cl(ki)
            qcl(ki) =q(ki)
        enddo
	pin1cl1(4) = pin1cl(0)
	pin2cl1(4) = pin2cl(0)
	p1cl1(4) = p1cl(0)
	p2cl1(4) = p2cl(0)
	qcl(4) =q(0)

	pin(:,1)=pin1cl1
	pin(:,2)=pin2cl1
	pout(:,1)=p1cl1
	pout(:,2)=p2cl1
	pout(:,3)=qcl
     	 end

****************************
	subroutine conv_mom(pin,pout,pin1,pin2,p1,p2,q)

      implicit double precision (a-h,o-z)
      dimension pin(4,2),pout(4,3)
      dimension pin1(0:3),pin2(0:3),p1(0:3),p2(0:3),q(0:3)

        do ki = 1,3
            pin1(ki) = pin(ki,1)
            pin2(ki) = pin(ki,2)
	    p1(ki)=pout(ki,1)
	    p2(ki)=pout(ki,2)
	    q(ki)=pout(ki,3)
        enddo
	pin1(0) = pin(4,1)
	pin2(0) = pin(4,2)
	p1(0)=pout(4,1)
	p2(0)=pout(4,2)
	q(0)=pout(4,3)

     	 end
****************************
	subroutine conv_mom_mauro(pin,pout)

        implicit double precision (a-h,o-z)
        dimension pin(0:3),pout(4)

        do ki = 1,3
            pout(ki) = pin(ki)
        enddo
	pout(4) = pin(0)


     	 end
*************
	subroutine conv_mom_mauro1(pout,pin)

      implicit double precision (a-h,o-z)
      dimension pin(0:3),pout(4)

        do ki = 1,3
            pin(ki) = pout(ki)
        enddo
	pin(0) = pout(4)


     	 end



********

*****

      subroutine CMUL2_c(x, A,tmp)
	implicit none
	double precision x(0:3)
	double complex :: A(0:3,0:3)
	double complex :: tmp(0:3)
	INTEGER :: i, j,tip,etai
c QUESTO È PER IMPLEMENTARE IL PRODOTTO SCALARE TRA UNA MATRICE E UN VETTORE, QUINDI IL CASO E^MUNU PMU PNU
	    do i = 0, 3
	      tmp(i) = 0d0
	      do j = 0, 3

		if(j.eq.0)then
		  etai=1
		else
		  etai=-1
		endif
		tmp(i) = tmp(i) + etai*A(i,j)*x(j)
	      enddo
	    enddo
	return
      end




***************
      subroutine rank2_c(E,p,q,tip,sp)
      double precision p(0:3),q(0:3)
      double complex E(0:9)
      double complex A(0:3,0:3)
      double complex tmp(0:3)
      double complex  sp
      integer tip
      double precision b,c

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
	      call CMUL2_c(q,A, tmp)
!	      print*,tmp
	      sp=dot(REAL(tmp),p)+(0.d0,1.d0)*dot(AIMAG(tmp),p)
	elseif(tip.eq.2) then
	      sp=A(0,0)-A(1,1)-A(2,2)-A(3,3)
	endif
	return
      end
***************

*****

	  subroutine CMUL3_c(x,y,z,A,sp)
	    implicit none
	    double precision x(0:3),y(0:3),z(0:3)
	    double complex :: A(0:3,0:3,0:3)
	    double complex :: sp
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
     >				      *x(i)*y(j)*z(k)
			enddo
		      enddo
		    enddo
	    return
	  end



*********


      subroutine rank3_c(E,p1,p2,p3,tip,sp)
      double precision p1(0:3),p2(0:3),p3(0:3)
      double complex E(0:19)
      double complex :: A(0:3, 0:3,0:3)
      double complex  sp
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
	    call CMUL3_c(p1,p2,p3,A,sp)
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

*     *
      subroutine find_closest_two(values,average)
      implicit none
      double precision values(5)
      double precision closest(2)
      double precision :: diff(5, 5)
      double precision :: min_diff
      double precision average
      integer :: i, j, k, idx1, idx2, idx3

! Calculate pairwise differences and store in the diff array
      do i = 1, 5
         do j = i+1, 5
            if (i.ne.j) then
               diff(i, j) = abs(values(i) - values(j))
            else
               diff(i, j) = 1.0D10 ! Set diagonal to a large value to exclude self-comparison
            endif
         enddo
      enddo
!     Find the smallest two differences
      min_diff = 1.0D30
      do i = 1, 5
         do j = i + 1, 5        ! Only compare once for each pair
            if (diff(i, j) < min_diff) then
               min_diff = diff(i, j)
               idx1 = i
               idx2 = j
            endif
         enddo
      enddo

! Store the closest two values
      closest(1) = values(idx1)
      closest(2) = values(idx2)


      average= (closest(1)+closest(2))/2d0

      end
!
*********
*********************
      function tridot(p,q)
      implicit double precision (a-h,o-z)
      double precision p(0:3),q(0:3)
      tridot=p(1)*q(1)+p(2)*q(2)+p(3)*q(3)
      return
      end



*********************************************************************
* Function to calculate the width of the U boson knowing its mass and
* its vectorial coupling
*********************************************************************
      double precision function gammafunc(mass,k)
      implicit none
      double precision mass,k

      double precision ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi

      double precision me, mmu, r, dr

      me=ame
      mmu=ammu

      gammafunc=0.

      if(mass.gt.2.*me) then
         gammafunc = gammafunc + 1./3.*alpha*k**2*mass*
     >               sqrt(1-4.*me**2/mass**2)*(1+2.*me**2/mass**2)
      endif
      if(mass.gt.2.*mmu) then
         gammafunc = gammafunc + 1./3.*alpha*k**2*mass*
     >               sqrt(1-4.*mmu**2/mass**2)*(1+2.*mmu**2/mass**2)
         call r_intpl(mass,r,dr)
         gammafunc = gammafunc + 1./3.*alpha*k**2*mass*
     >               sqrt(1-4.*mmu**2/mass**2)*(1+2.*mmu**2/mass**2)*r
      endif

      return

      end



*************************************************************
*     FROM nunugpv
*
*.....FUNCTION DOP: D(X)/P(X)/ANORMD(XMIN,XMAX). D(X) IS THE
*                   ELECTRON STRUCTURE FUNCTION
*
*************************************************************

      double precision function dop(x,am,p1,p2)
      implicit none
      double precision x, omx, opx, am
      double precision s
      double precision alx, alomx, alox
      double precision beta, betam, sdelta
      double precision dfunh, pm1
      double precision dot
      integer kk

      double precision ame, ammu, convfac, alpha, pi
      common/parameters/ame,ammu,convfac,alpha,pi

      double precision p1(0:3),p2(0:3),ptmp(0:3)

      save beta, betam, sdelta


      do kk = 0,3
        ptmp(kk)   = p1(kk)+p2(kk)
      enddo
      s = dot(ptmp,ptmp)
*
      beta = 2.d0*alpha/pi*(dlog(s/am**2) - 1.d0)
      betam = beta/2.d0
*
      sdelta = 1+3.d0/8.d0*beta+(9.d0/128.d0-pi**2/48.d0)*beta**2
*
      omx = 1.D0 - x
      opx = 1.D0 + x
*
      alx = dlog(x)
*
      if (omx.LT.1D-28) then
         alomx = 0.D0
         alox = -1.D0
      else
         alomx = dlog(omx)
         alox  = alx/omx
      endif
*
      pm1 = 1.d0/betam*(1.d0 - x)**(1.d0 - betam)

      dfunh = - beta/4.D0*opx
     #        + beta**2/32.D0*(
     #        - 4.d0*opx*alomx + 3.d0*opx*alx - 4.d0*alox
     #        - 5.d0 - x)
      dop = sdelta + dfunh*pm1
*
      return
      end

****************************************************************************
      subroutine emission (p1, p2, w, particle)
      implicit none
      double precision p1(0:3), p2(0:3), ptmp(0:3)
      double precision dir1(1:3), dir2(1:3)
      real*8 csi(2)
      double precision x1,x2
      double precision s
      double precision w
      double precision x1max, x2max, x1min, x2min
      character*1 particle
      integer kk
      double precision dop
      double precision tridot, dot, am
      double precision and1, and2
      double precision ame, ammu, convfac, alpha, pi
      common/parameters/ame,ammu,convfac,alpha,pi
      double precision beta,betam
      double precision amassainv
      character*6   ord
      common/qedORDER/ord

      if (ord.eq.'born') then
        w = 1.d0
        return
      endif

      if (ord.eq.'struct') then

        do kk=0,3
        ptmp(kk)=p1(kk)+p2(kk)
        enddo

        s = dot(ptmp,ptmp)

        if (particle.eq.'e') then
          am = ame
        elseif (particle.eq.'m') then
          am = ammu
        endif

        beta  = 2.d0*alpha/pi * (dlog(s/(am**2))-1.d0)
        betam = beta/2.d0

        x1min = am/p1(0)
        x2min = am/p2(0)
        x1max = 1.d0
        x2max = 1.d0

        call getrnd(csi,2)

        x1=1.d0-((1.D0 - x1min)**(betam)*(1.D0-csi(1)*1.d0)
     >         +(1.D0 - x1max)**(betam)*csi(1))**(1.d0/betam)
*
        x2=1.d0-((1.D0 - x2min)**(betam)*(1.D0-csi(2)*1.d0)
     >         +(1.D0 - x2max)**(betam)*csi(2))**(1.d0/betam)

        w = dop(x1,am,p1,p2) * dop(x2,am,p1,p2)

        p1(0) = x1*p1(0)
        p2(0) = x2*p2(0)

        do kk=1,3
          dir1(kk)=p1(kk)/dsqrt(tridot(p1,p1))
          dir2(kk)=p2(kk)/dsqrt(tridot(p2,p2))
        enddo

        do kk=1,3
          p1(kk) = dir1(kk)*dsqrt(p1(0)**2-am**2)
          p2(kk) = dir2(kk)*dsqrt(p2(0)**2-am**2)
        enddo

        and1 = (1.D0-x1min)**(betam)-(1.D0-x1max)**(betam)
        and2 = (1.D0-x2min)**(betam)-(1.D0-x2max)**(betam)

        w = w * and1 * and2

        return
      endif
      end
