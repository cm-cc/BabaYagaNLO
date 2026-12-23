***
      function soft_integral_gg(egmax,p1,p2,p3,p4)
! this should work also for massless momenta...
      implicit double precision (a-h,l,m,o-z)
      parameter (npart = 4)
      double precision p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      dimension p(0:3),q(0:3),pmat(npart,0:3)
      double precision mass(5)
      dimension masses(npart),eta(npart)
      common/sffcommonNEW/ao2pi,masses,eta,alog2,ifirst
      data ifirst/0/
      common/parameters/ame,ammu,convfac,alpha,pi
      double precision phmass
      common/softphotonmass/phmass

* #include "invariants.h"

! ch are the charges of the field (not anti-field!!)
! Use this convention: the integer factor in front of the charge
! must be
! -1 --> for incoming particle
! -1 --> for outgoing anti-particle
! +1 --> for outgoing particle
! +1 --> for incoming anti-particle

      if (ifirst.eq.0) then

         eta(1) = -1.d0 * (1.d0)
         eta(2) = -1.d0 * (-1.d0)
         eta(3) =  0.d0
         eta(4) =  0.d0

         masses(1) = ame*ame
         masses(2) = masses(1)
         masses(3) = 0.d0
         masses(4) = 0.d0

         ao2pi = alpha/2.d0/pi
         alog2 = log(2.d0)

c         phmass = sqrt(getlambda())

         ifirst = 1
      endif

      linfra    = log(egmax/phmass)
      linfrapl2 = linfra + alog2

      pmat(1,:) = p1
      pmat(2,:) = p2
      pmat(3,:) = p3
      pmat(4,:) = p4

      npartl = npart

! off-diagonal contributions
      softint = 0.d0
      do i = 1,npartl-1
         do j = i+1,npartl
            etaij = eta(i) * eta(j)

            if (abs(etaij).gt.1.d-3) then
               call rescale_momenta_gg(npart,i,j,pmat,masses,p,q,rho)
               q2 = masses(j)
               vl = 0.5d0*(rho*rho*masses(i) - q2)
               v  = vl/(p(0) - q(0))
               arglog = 1.d0+2.d0*vl/q2

               terminfra = 0.d0
               if (arglog.gt.0.d0) then
                  terminfra = linfrapl2*log(arglog)
                  tot = terminfra + termfinite_gg(p,q,v,rho,i,j)
               else
                  tot = 0.d0
               endif

               tot = -tot * 2.d0*dot(p,q)/vl* etaij
               tot =  tot * 2.d0 ! this is the double product when
                                ! squaring the eikonal
               softint  = softint + tot
            endif
         enddo
      enddo
      soft_integral_gg = softint

! diagonal contributions
      softint = 0.d0

c     only boxes
c      goto 666

      do  i = 1,npartl
         etaii = eta(i)*eta(i)
         if (etaii.gt.1.d-3) then
            betai=1.d0-masses(i)/pmat(i,0)/pmat(i,0)
            betai=sqrt(betai)

            if (betai.gt.1.d-12) then
               bterm =  log((1.d0-betai)/(1.d0+betai))/betai
            else
               bterm = -2.d0
            endif
            term = 2.d0*linfrapl2  + bterm
            term = -2.d0 * term * etaii
            softint = softint + term
         endif
      enddo
! divide by 2 to obtain exactly what is inside {} in Dittmaier & Kraemer
! paper (hep-ph/0109062)
 666  soft_integral_gg = 0.5d0*(soft_integral_gg + softint)*ao2pi
      return
      end

*****************************************
      subroutine qedvertex_isr(p1,p2,p3,p4,virtual)
#ifdef COLLIER
        use collier
#endif
        implicit none
        double precision p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
        double precision qph(40,0:3)
        double precision virtual,virtual1
        real*8 p1p2,p1p3,p1p4,kp1,p2p3,p2p4,kp2,p3p4,kp3,kp4
        real*8 x12,x13,x14,x15,x23,x24,x25,x34,x35,x45,xsum
        real*8 e2,e6,me2,me4,me6,mm2,mm4,mm6
        double precision ame,ammu,convfac,alpha,pi,ame2,ammu2,amu
        common/parameters/ame,ammu,convfac,alpha,pi
        double complex cnpi(0:1,0:2,0:2)
        double complex elmat
        double complex cnpiuv(0:1,0:2,0:2)
        external dot
        double precision dot,born
        external  soft_integral_muons
        double precision soft_integral_muons
        Complex*16 A0ae
        Complex*16 B0ax12ee
        Complex*16 B0ae0e

        Complex*16 C00aeex12e0e
	Complex*16 C0aeex12e0e
        Complex*16 C2aeex12e0e
        Complex*16 C12aeex12e0e
        Complex*16 C22aeex12e0e
        Complex*16 C12aex12e0ee
        Complex*16 DB0e0e
        complex*16 dpsi
        double precision egmax
        common/egmaxforrecola/egmax
        double complex c1
        parameter (c1 = (1.d0,0.d0))
        double complex b1
        parameter (b1 = (1.d0,0.d0))
        double complex a1
	parameter (a1 = (1.d0,0.d0))

        e2 = 4.d0*pi*alpha
        e6 = e2*e2*e2
                ame2=ame*ame
                me2=ame2
                amu=ammu
                ammu2=ammu*ammu
                mm2=ammu2
                p1p2 = dot(p1,p2)
                p1p3 = dot(p1,p3)
                p1p4 = dot(p1,p4)
                p2p3 = dot(p2,p3)
                p2p4 = dot(p2,p4)
                p3p4 = dot(p3,p4)

        x12  = 2d0*ame2+2.d0*p1p2
#ifdef COLLIER

        call DB0_cll(DB0e0e,b1*ame2,b1*0d0,b1*ame2)
        call A0_cll(A0ae,a1*ame2)
	call B0_cll(B0ae0e,b1*ame2,b1*0d0,b1*ame2)

        call B0_cll(B0ax12ee,b1*x12,b1*ame2,b1*ame2)


       call C_cll(cnpi,cnpiuv,c1*ame2,c1*ame2,c1*x12,c1*ame2,
     >     c1*0d0,c1*ame2,2)
       C00aeex12e0e=cnpi(1,0,0)
       C0aeex12e0e=cnpi(0,0,0)
       C2aeex12e0e=cnpi(0,0,1)
       C12aeex12e0e=cnpi(0,1,1)
       C22aeex12e0e=cnpi(0,0,2)

       call C_cll(cnpi,cnpiuv,c1*ame2,c1*x12,c1*ame2,
     >     c1*0d0,c1*ame2,c1*ame2,2)
       C12aex12e0ee=cnpi(0,1,1)
#endif

       dpsi =(4d0*ame2**2*DB0e0e-A0ae+ame2)/ame2


              elmat = -(((p1p4*p2p3 + p1p3*p2p4 +
     &        ame**2*(p3p4 + amu**2*2D0) +
     &        B0ax12ee*2D0*
     &         (p1p4*p2p3 + p1p3*p2p4 +
     &           ame**2*(p3p4 + amu**2*2D0)) +
     &        amu**2*C0aeex12e0e*p1p2**2*4D0 -
     &        B0ae0e*(p1p4*p2p3 + p1p3*p2p4 +
     &           ame**2*(p3p4 + amu**2*2D0))*4D0 +
     &        (ame**2*(C12aex12e0ee + C22aeex12e0e)*
     &            (ame**2*(amu**2 + p3p4) -
     &              1D0*(p1p3 - p2p3*1D0)*(p1p4 - p2p4*1D0))
     &            + ame**2*C2aeex12e0e*
     &            (ame**2*(amu**2 + p3p4) -
     &              1D0*(p1p3 - p2p3*1D0)*(p1p4 - p2p4*1D0))
     &            + C00aeex12e0e*
     &            (p1p4*p2p3 + p1p3*p2p4 +
     &              ame**2*(p3p4 + amu**2*2D0)))*4D0 +
     &        p1p2*(amu**2 + amu**2*B0ax12ee*2D0 -
     &           amu**2*B0ae0e*4D0 +
     &           amu**2*C00aeex12e0e*4D0 -
     &           ame**2*amu**2*C12aex12e0ee*4D0 -
     &           ame**2*amu**2*C2aeex12e0e*4D0 -
     &           ame**2*C12aex12e0ee*p3p4*4D0 -
     &           ame**2*C2aeex12e0e*p3p4*4D0 -
     &           ame**2*C22aeex12e0e*(amu**2 + p3p4)*4D0 +
     &           C0aeex12e0e*
     &            (p1p4*p2p3 + p1p3*p2p4 +
     &              ame**2*(p3p4 + amu**2*2D0))*4D0))*8D0)/
     &      (amu**2*2D0 + p3p4*2D0)**2)

              born=(2D0*(amu**2*p1p2 + p1p4*p2p3 + p1p3*p2p4 +
     &             ame**2*(p3p4 + amu**2*2D0)))/(amu**2 + p3p4)**2
              virtual=4d0*(elmat+dpsi*born)*e2*e2*alpha/(2d0*pi)/
     &         (4d0*born*e2*e2) +
     &             soft_integral_muons(egmax,p1,p2,p3,p4)

       end

      function boxdm_loopt_integrand(s,t,u,lambda2)
      implicit none
      real*8 boxdm_loopt_integrand
      real*8 s,t,u,lambda2
      real*8 C1,C2
      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2

      real*8 I1lt,I2lt
      external I1lt
      external I2lt
      real*8 I1,I2

      real*8 k,lognum,logden,logd0

      mp2=ampi**2
      me2=ame**2

      C1=4d0*s*(me2+mp2-t)*(me2*(2d0*mp2-t+u-lambda2)
     . +2d0*mp2**2-2d0*mp2*t+t*(t-u+lambda2))
      C1=C1/(4d0*mp2*s-s**2+(t-u)**2)

      C2=-4d0*s*(me2-t)*(me2+mp2-t)
      C2=C2/(4d0*mp2*s-s**2+(t-u)**2)

      I1=I1lt(s,t,lambda2)
      I2=I2lt(s,t,lambda2)

      boxdm_loopt_integrand=I1*C1+I2*C2
      return
      end

      function I1lt(s,t,lambda2)      ! int ds'/s' Im(D0)
      implicit none
      real*8 s,t,lambda2,lambda
      real*8 I1lt
      real*8 logs
      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2
      real*8 betap2
      real*8 f,lognum,logden,logd0,k
      mp2=ampi**2
      me2=ame**2
      betap2=1d0-4d0*mp2/s

      lambda=sqrt(lambda2)
      f = (mp2-me2-t)**2 - 4.d0*me2*t
      logs=log(lambda/sqrt(s))+log(1d0)
     .    -log(betap2*s/(4d0*mp2))


      k = me2*me2 + (mp2-t)**2 - 2d0*me2*(mp2+t)
      lognum= me2+mp2-t+sqrt(k)
      logden= me2+mp2-t-sqrt(k)
      logd0=0.5d0*log(lognum/(logden))

      I1lt=-2d0*pi/(sqrt(f)*s)*logs*logd0

      return
      end

      function I2lt(s,t,lambda2)      ! int ds' Im(D0)
      implicit none
      real*8 s,t,lambda2,lambda
      real*8 I2lt
      real*8 logs
      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2
      real*8 betap2
      real*8 f,lognum,logden,logd0,k
      mp2=ampi**2
      me2=ame**2

      betap2=1d0-4d0*mp2/s

      lambda=sqrt(lambda2)
      f = (mp2-me2-t)**2 - 4.d0*me2*t
      logs=log(lambda/sqrt(s))+log((1d0)/betap2)
      k = me2*me2 + (mp2-t)**2 - 2d0*me2*(mp2+t)
      lognum= me2+mp2-t+sqrt(k)
      logden= me2+mp2-t-sqrt(k)
      logd0=0.5d0*log(lognum/(logden))

      I2lt=-2d0*pi/(sqrt(f))*logs*logd0

      return
      end

      function MC_1D(func,s,t,u,y2,min,max,xi)
      implicit none
      real*8 func
      external func
      real*8 s,t,u,y2,x2
      real*8 min,max,xi
      real*8 MC_1D
      real*8 funci

      x2 = min + xi*(max-min)

      funci = func(s,t,u,x2,y2)*(max-min)
      MC_1D=funci
      return
      end

      function MC_1D_c(func,s,t,u,y2,min,max,xi)
      implicit none
      complex*16 func
      external func
      real*8 s,t,u,y2,x2
      real*8 min,max,xi
      complex*16 MC_1D_C
      complex*16 funci

      x2 = min + xi*(max-min)

      funci = func(s,t,u,x2,y2)*(max-min)
      MC_1D_C=funci
      return
      end

      function box_only_BC_mc(s,t,u,x2,y2)
      implicit none
      real*8 box_only_BC_mc
      real*8 s,t,u,x2,y2

      real*8 BoxDM_nod0
      external BoxDM_nod0

      external ffpi
      real*8 ff2p
      complex*16 ffp

      real*8 Boxsubt,boxsubu

      boxsubt=BoxDM_nod0(s,t,u,x2,0d0)
      boxsubu=-BoxDM_nod0(s,u,t,x2,0d0)

      box_only_BC_mc=(boxsubt+boxsubu)/x2

      return
      End

      function BoxDM_nod0(s,t,u,x2,y2)

#ifdef COLLIER
      use collier
#endif

      implicit none
      real*8 s,t,u,x2,y2
      complex*16 B0ppy,B0pxp,B0sxy
      complex*16 C0eptexp,C0epteyp,C0eesxey,C0ppsxpy
      complex*16 d0eeppstxeyp
      real*8 deltauv,lambda2,mu2dim,m2min
      common/loop/deltauv,lambda2,mu2dim,m2min
      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi

      complex*16 BoxDM,C0eptepy,BoxDIR
      real*8 BoxDM_nod0
      real*8 me2,mp2

      double complex c1
      parameter (c1 = (1.d0,0.d0))

#ifdef LOOPTOOLS
#include "looptools.h"
      call clearcache
      me2=ame**2
      mp2=ampi**2

      B0ppy=B0(mp2,mp2,y2)
      B0pxp=B0(mp2,x2,mp2)
      B0sxy=B0(s,x2,y2)

      C0eptexp=C0i(cc0,me2,mp2,t,me2,x2,mp2)
      C0epteyp=C0i(cc0,me2,mp2,t,me2,y2,mp2)
      C0eesxey=C0i(cc0,me2,me2,s,x2,me2,y2)
      C0ppsxpy=C0i(cc0,mp2,mp2,s,x2,mp2,y2)
#endif

#ifdef COLLIER
      call InitEvent_cll(1)
      me2=ame**2
      mp2=ampi**2

      call B0_cll(B0ppy,c1*mp2,c1*mp2,c1*y2)
      call B0_cll(B0pxp,c1*mp2,c1*x2,c1*mp2)
      call B0_cll(B0sxy,c1*s,c1*x2,c1*y2)

      call C0_cll(C0eptexp,c1*me2,c1*mp2,c1*t,c1*me2,c1*x2,c1*mp2)
      call C0_cll(C0epteyp,c1*me2,c1*mp2,c1*t,c1*me2,c1*y2,c1*mp2)
      call C0_cll(C0eesxey,c1*me2,c1*me2,c1*s,c1*x2,c1*me2,c1*y2)
      call C0_cll(C0ppsxpy,c1*mp2,c1*mp2,c1*s,c1*x2,c1*mp2,c1*y2)
#endif

      d0eeppstxeyp=(0d0,0d0)
      BoxDM = -((s*2d0*(C0eptexp*(ame**2 - t*1d0)*
     &         (ame**2 + ampi**2 - t*1d0)*2d0 +
     &        C0epteyp*(ame**2 - t*1d0)*
     &         (ame**2 + ampi**2 - t*1d0)*2d0 -
     &        C0eesxey*2d0*
     &         (t*(t - u*1d0) + ampi**4*2d0 - ampi**2*t*2d0 +
     &           ame**2*(u - t*1d0 + ampi**2*2d0)) -
     &        d0eeppstxeyp*(ame**2 + ampi**2 - t*1d0)*2d0*
     &         (t*(t + x2 + y2 - u*1d0) + ampi**4*2d0 -
     &           ampi**2*t*2d0 +
     &           ame**2*(u - t*1d0 - x2*1d0 - y2*1d0 +
     &              ampi**2*2d0)) +
     &        ((ampi**4 + ame**2*(t + u) - ame**4*1d0 -
     &             t*u*1d0)*(B0ppy + B0pxp - B0sxy*2d0))/
     &         (-(s*1d0) + ampi**2*4d0) -
     &        (C0ppsxpy*1d0*
     &           (t*(u*(x2 + y2) - s**2*1d0 - s*t*3d0) +
     &             ampi**2*t*2d0*(s*5d0 + t*8d0) +
     &             ame**4*
     &              (x2 + y2 - s*3d0 + ampi**2*1.6d1) +
     &             ampi**4*
     &              (s - x2*1d0 - y2*1d0 - t*1.6d1) +
     &             ame**2*
     &              (s**2 - (t + u)*(x2 + y2)*1d0 +
     &                s*t*6d0 + ampi**4*1.6d1 -
     &                ampi**2*2d0*(s*5d0 + t*1.6d1))))/
     &         (-(s*1d0) + ampi**2*4d0)))/
     &    (-(s**2*1d0) + (t - u*1d0)**2 + ampi**2*s*4d0))
      BoxDM_nod0=aimag(boxdm)
      return
      end

      function I1col(s,t,lambda2)      ! int ds'/s' Im(D0)
      implicit none
      real*8 s,t,lambda2,lambda
      real*8 I1col
      real*8 logs,logs2

      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2
      real*8 betap2
      real*8 f,lognum,logden,logd0,k
      mp2=ampi**2
      me2=ame**2
      betap2=1d0-4d0*mp2/s

      lambda=sqrt(lambda2)
      f = (mp2-me2-t)**2 - 4.d0*me2*t
      logs=log(lambda/sqrt(s))+log(1d0+sqrt(-s*t/f))
     .    -log(betap2*s/(4d0*mp2))

      k = me2*me2 + (mp2-t)**2 - 2d0*me2*(mp2+t)
      ! lognum= me2+mp2-t+sqrt(k)
      ! logden= me2+mp2-t-sqrt(k)
      logs=logs*log((mp2-t)/s)

      logs2=log(lambda/sqrt(s))+log(2d0)
     .    -log(betap2*s/(4d0*mp2))

      logs2=logs2*log(s/(ame*ampi))

      I1col=-2d0*pi/(sqrt(f)*s)*(logs+logs2)


      return
      end

      function I2col(s,t,lambda2)      ! int ds'/s' Im(D0)
      implicit none
      real*8 s,t,lambda2,lambda
      real*8 I2col
      real*8 logs,logs2

      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2
      real*8 betap2
      real*8 f,lognum,logden,logd0,k
      mp2=ampi**2
      me2=ame**2
      betap2=1d0-4d0*mp2/s

      lambda=sqrt(lambda2)
      f = (mp2-me2-t)**2 - 4.d0*me2*t
      logs=log(lambda/sqrt(s))+log(1d0+sqrt(-s*t/f))
     .    -log(betap2)

      ! k = me2*me2 + (mp2-t)**2 - 2d0*me2*(mp2+t)
      lognum= me2+mp2-t+sqrt(k)
      ! logden= me2+mp2-t-sqrt(k)
      logs=logs*log(lognum/s)

      logs2=log(lambda/sqrt(s))+log(2d0)
     .    -log(betap2)

      logs2=logs2*log(s/(ame*ampi))

      I2col=-2d0*pi/(sqrt(f))*(logs+logs2)


      return
      end

      function boxdm_col_integrand(s,t,u,lambda2)
      implicit none
      real*8 boxdm_col_integrand
      real*8 s,t,u,lambda2
      real*8 C1,C2

      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2

      real*8 I1col,I2col
      external I1col
      external I2col
      real*8 I1,I2

      mp2=ampi**2
      me2=ame**2


      C1=4d0*s*(me2+mp2-t)*(me2*(2d0*mp2-t+u-lambda2)
     . +2d0*mp2**2-2d0*mp2*t+t*(t-u+lambda2))
      C1=C1/(4d0*mp2*s-s**2+(t-u)**2)

      C2=-4d0*s*(me2-t)*(me2+mp2-t)
      C2=C2/(4d0*mp2*s-s**2+(t-u)**2)

      I1=I1col(s,t,lambda2)
      I2=I2col(s,t,lambda2)

      boxdm_col_integrand=I1*C1+I2*C2
      return
      end

      function boxdm_col_tot(s,t,u,lambda2)
      implicit none
      real*8 boxdm_col_tot
      real*8 s,t,u,lambda2
      real*8 C1,C2

      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2

      real*8 I1col,I2col
      external I1col
      external I2col
      real*8 I1,I2

      real*8 k,lognum,logden,logd0,betap
      real*8 I1t,I1u,I2t,I2u,It,Iu,C1t,C1u,C2t,C2u
      real*8 Ce,cC,cp

      mp2=ampi**2
      me2=ame**2

      betap=sqrt(1d0-4d0*mp2/s)

      Ce=s*(u-t)*pi/(s)*log(ame**2/s)
      Cp=(2d0*mp2-s)*(t-u)*pi/(s*betap)*log((1d0-betap)/(1d0+betap))
      CC=(Ce+Cp)*log(1d0-betap**2)*4d0*s/(4d0*mp2*s-s**2+(t-u)**2)

      C1t=4d0*s*(me2+mp2-t)*(me2*(2d0*mp2-t+u-lambda2)
     . +2d0*mp2**2-2d0*mp2*t+t*(t-u+lambda2))
      C1t=C1t/(4d0*mp2*s-s**2+(t-u)**2)

      C2t=-4d0*s*(me2-t)*(me2+mp2-t)
      C2t=C2t/(4d0*mp2*s-s**2+(t-u)**2)

      I1t=I1col(s,t,lambda2)
      I2t=I2col(s,t,lambda2)

      It=I1t*C1t+I2t*C2t

      C1u=4d0*s*(me2+mp2-u)*(me2*(2d0*mp2-u+t-lambda2)
     . +2d0*mp2**2-2d0*mp2*u+u*(u-t+lambda2))
      C1u=C1u/(4d0*mp2*s-s**2+(t-u)**2)

      C2u=-4d0*s*(me2-u)*(me2+mp2-u)
      C2u=C2u/(4d0*mp2*s-s**2+(t-u)**2)

      I1u=I1col(s,u,lambda2)
      I2u=I2col(s,u,lambda2)

      Iu=I1u*C1u+I2u*C2u
      boxdm_col_tot=-Cc+It-Iu
      return
      end

      function I1colv2(s,t,lambda2)      ! int ds'/s' Im(D0)
      implicit none
      real*8 s,t,lambda2,lambda
      real*8 I1colv2
      real*8 logs,logs2

      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2
      real*8 betap2
      real*8 f,lognum,logden,logd0,k
      mp2=ampi**2
      me2=ame**2
      betap2=1d0-4d0*mp2/s

      lambda=sqrt(lambda2)
      f = (mp2-me2-t)**2 - 4.d0*me2*t
      logs=log(lambda/sqrt(s))+log(1d0+sqrt(-s*t/f))
     .    -log(betap2*s/(4d0*mp2))

      k = me2*me2 + (mp2-t)**2 - 2d0*me2*(mp2+t)
      lognum= me2+mp2-t+sqrt(k)
      logden= me2+mp2-t-sqrt(k)
      logs=logs*0.5d0*log(lognum/logden)


      I1colv2=-2d0*pi/(sqrt(f)*s)*(logs)


      return
      end

      function I2colv2(s,t,lambda2)      ! int ds'/s' Im(D0)
      implicit none
      real*8 s,t,lambda2,lambda
      real*8 I2colv2
      real*8 logs,logs2

      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2
      real*8 betap2
      real*8 f,lognum,logden,logd0,k
      mp2=ampi**2
      me2=ame**2
      betap2=1d0-4d0*mp2/s

      lambda=sqrt(lambda2)
      f = (mp2-me2-t)**2 - 4.d0*me2*t
      logs=log(lambda/sqrt(s))+log(1d0+sqrt(-s*t/f))
     .    -log(betap2)

      k = me2*me2 + (mp2-t)**2 - 2d0*me2*(mp2+t)
      lognum= me2+mp2-t+sqrt(k)
      logden= me2+mp2-t-sqrt(k)

      I2colv2=-2d0*pi/(sqrt(f))*logs*0.5d0*log(lognum/logden)


      return
      end

      function boxdm_col_totv2(s,t,u,lambda2)
      implicit none
      real*8 boxdm_col_totv2
      real*8 s,t,u,lambda2
      real*8 C1,C2

      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2

      real*8 I1colv2,I2colv2
      external I1colv2
      external I2colv2
      real*8 I1,I2

      real*8 k,lognum,logden,logd0,betap
      real*8 I1t,I1u,I2t,I2u,It,Iu,C1t,C1u,C2t,C2u
      real*8 Ce,cC,cp

      mp2=ampi**2
      me2=ame**2

      betap=sqrt(1d0-4d0*mp2/s)

      Ce=s*(u-t)*pi/(s)*log(ame**2/s)
      Cp=(2d0*mp2-s)*(t-u)*pi/(s*betap)*log((1d0-betap)/(1d0+betap))
      CC=(Ce+Cp)*log(1d0-betap**2)*4d0*s/(4d0*mp2*s-s**2+(t-u)**2)

      C1t=4d0*s*(me2+mp2-t)*(me2*(2d0*mp2-t+u-lambda2)
     . +2d0*mp2**2-2d0*mp2*t+t*(t-u+lambda2))
      C1t=C1t/(4d0*mp2*s-s**2+(t-u)**2)

      C2t=-4d0*s*(me2-t)*(me2+mp2-t)
      C2t=C2t/(4d0*mp2*s-s**2+(t-u)**2)

      I1t=I1colv2(s,t,lambda2)
      I2t=I2colv2(s,t,lambda2)

      It=I1t*C1t+I2t*C2t

      C1u=4d0*s*(me2+mp2-u)*(me2*(2d0*mp2-u+t-lambda2)
     . +2d0*mp2**2-2d0*mp2*u+u*(u-t+lambda2))
      C1u=C1u/(4d0*mp2*s-s**2+(t-u)**2)

      C2u=-4d0*s*(me2-u)*(me2+mp2-u)
      C2u=C2u/(4d0*mp2*s-s**2+(t-u)**2)

      I1u=I1colv2(s,u,lambda2)
      I2u=I2colv2(s,u,lambda2)

      Iu=I1u*C1u+I2u*C2u
      boxdm_col_totv2=-Cc+It-Iu
      return
      end

       function im_deltapd_bern(s,z,l2) !!!!! Second part of (3.8) Colangelo
      implicit none
      real*8 im_deltapd_bern
      real*8 l2,s,beta,z
      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*16 mp2,me2
      real*8 f1,f2,f3,f4,f5,f6,f60,f61,f62,f63,f7,f70,f71,f72
      real*8 ff2
      complex*16 ff
      external ffpi

      mp2=ampi**2
      beta=sqrt(1d0-4d0*mp2/s)

      f1= 2d0*log(4d0*l2/s)*log((1d0-beta*z)/(1d0+beta*z))
      f2=4d0*log((1d0-beta*z)/2d0)
     .*log(1d0-beta*z+sqrt(1d0-2d0*beta*z+beta**2))
     .-4d0*(log(1d0-beta*z))**2
      f3=-4d0*log((1d0+beta*z)/2d0)
     . *log(1d0+beta*z+sqrt(1d0+2d0*beta*z+beta**2))
     . + 4d0*(log(1d0+beta*z))**2

      f60=2d0*log(1-beta**2)/((1d0-z**2)*beta**2)
      f61=z*(1d0+beta**2)*log((1d0-beta)/(1d0+beta))
      f62=-log((1d0-beta*z)/(1d0+beta*z))
      f63=2d0*beta*z*log((1d0-beta**2*z**2)/(1d0-beta**2))
      f6=f60*(f61+f62+f63)

      f70=-2d0*log((1d0-beta*z)/(1d0+beta*z))/(1d0-z**2)
      f71=(2d0*z**2-1d0)*log((1d0-beta**2)/beta**2)
      f72=2d0*log(beta)
      f7=f70*(f71+f72)
      im_deltapd_bern=f1+f2+f3+f6+f7

      call ffpi(s,ff,ff2)
      im_deltapd_bern=im_deltapd_bern*alpha/pi*(aimag(ff)**2)/ff2
      return
      end

*
*
* Eq. 272 Francesco's notes
*
      function InonLogMoretti(a,b)
      implicit none
      real*8 a,b
      real*8  InonLogMoretti

      real*8 sqta,sqlog

      sqta=sqrt(a)
      sqlog= sqrt((a-a*b)/(a-b))
      InonLogMoretti=1.d0/sqrt((b-1.d0)*(b-a))
     +              * (log(1.d0+sqlog) -log(sqlog-1.d0))
      return
      end

      function ILogMoretti(a,b)
      implicit none
      real*8 a,b
      complex*16 ILogMoretti

      real*8 sqta
      complex*16 pref
      real*8 z

      complex*16 myli2
      external myli2
      complex*16 dilog1,dilog2,dilog3,dilog4,dilog5,dilog6
      complex*16 logquadro1,logquadro2,logquadro3,logquadro4
      complex*16 term3,term41,term4

      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi

      sqta=sqrt(a)
      ILogMoretti=1d0/(sqrt(b-a)*sqrt(b-1d0))

      z=sqrt((b-a)/(b-1))
      dilog1 = -1d0*myli2(dcmplx((1d0-1d0/sqta*z)/(1d0+z)))
      dilog2 = +1d0*myli2(dcmplx((1d0+1d0/sqta*z)/(1d0+z)))
      dilog3 = +1d0*myli2(dcmplx((1d0-z)/(1d0-1d0/sqta*z)))
      dilog4 = -1d0*myli2(dcmplx((1d0-z)/(1d0+1d0/sqta*z)))

      dilog5=-1d0*myli2(dcmplx(1d0-sqta/z))
      logquadro1=-1d0/2d0*(log(sqta/z))**2

      term3=2d0*(dilog5+logquadro1)

      dilog6=-6d0*myli2(dcmplx(1d0/(1d0+(1d0/(sqta/z)))))
      term41=(2d0*pi**2-3d0*log(1d0+1d0/(sqta/z))**2)
      term4=-1d0/3d0*(dilog6+term41)

      logquadro2=1d0/2d0*log((1d0-z/sqta)/(1d0-z))**2
      logquadro3=-1d0/2d0*log((1d0+z/sqta)/(1d0-z))**2
      logquadro4= log(b-1d0)*log((1d0+z/sqta)/(1d0-z/sqta))
      ILogMoretti=ILogMoretti*(dilog1+dilog2+dilog3+dilog4
     .      +term3+term4+logquadro2+logquadro3+logquadro4)

      return
      end

*
* Eq. 291 Francesco's notes (without changing the original terms with C0)
*
      real*8 function boxdm_moretti(p1,p3,p4,s,t,u)
#ifdef COLLIER
      use collier
#endif
      implicit none
      real*8 p1(0:3),p3(0:3),p4(0:3)
      real*8 s,t,u,lambda2
      real*8 C1ovspt,Cspovspt,C1ovspu,Cspovspu

      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2

      real*8 Itot1ovspt,Itot1ovspu
      real*8 Itot1ovsp_dimreg
      external Itot1ovsp_dimreg
      real*8 Itotspovspt,Itotspovspu
      real*8 Itotspovsp_dimreg
      external Itotspovsp_dimreg

      real*8 k,lognum,logden,logd0,betap
      real*8 I1t,I1u,I2t,I2u,It,Iu,C1t,C1u,C2t,C2u
      real*8 Ce,cC,cp

      real*8 I1lt, I2lt
      external i2lt,i1lt
      integer i
      complex*16 D0ltd
      double complex c1,D0eeppst0e0p
      parameter (c1 = (1.d0,0.d0))
      real*8 Itlt,iult

      mp2=ampi**2
      me2=ame**2

      betap=sqrt(1d0-4d0*mp2/s)

      Ce=s*(u-t)*pi/(s)*log(ame**2/s)
      Cp=(2d0*mp2-s)*(t-u)*pi/(s*betap)*log((1d0-betap)/(1d0+betap))
      CC=(Ce+Cp)*log(1d0-betap**2)*4d0*s/(4d0*mp2*s-s**2+(t-u)**2)

      C1ovspt=4d0*s*(me2+mp2-t)*(me2*(2d0*mp2-t+u)
     . +2d0*mp2**2-2d0*mp2*t+t*(t-u))
      C1ovspt=C1ovspt/(4d0*mp2*s-s**2+(t-u)**2)

      Cspovspt=-4d0*s*(me2-t)*(me2+mp2-t)
      Cspovspt=Cspovspt/(4d0*mp2*s-s**2+(t-u)**2)

      Itot1ovspt=Itot1ovsp_dimreg(p1,p3,s)
      Itotspovspt=Itotspovsp_dimreg(p1,p3,s)


      It=Itot1ovspt*C1ovspt+Itotspovspt*Cspovspt


      C1ovspu=4d0*s*(me2+mp2-u)*(me2*(2d0*mp2-u+t)
     . +2d0*mp2**2-2d0*mp2*u+u*(u-t))
      C1ovspu=C1ovspu/(4d0*mp2*s-s**2+(t-u)**2)

      Cspovspu=-4d0*s*(me2-u)*(me2+mp2-u)
      Cspovspu=Cspovspu/(4d0*mp2*s-s**2+(t-u)**2)

      Itot1ovspu=Itot1ovsp_dimreg(p1,p4,s)
      Itotspovspu=Itotspovsp_dimreg(p1,p4,s)


      Iu=Itot1ovspu*C1ovspu+Itotspovspu*Cspovspu

      boxdm_moretti=-Cc+It-Iu
      return
      end

*
* Eq. 289 Francesco'1 notes (term proportional to 1/s')
*
      real*8 function Itot1ovsp_dimreg(p1,p3,s)
      implicit none
      real*8 p1(0:3),p3(0:3)
      real*8 s
      real*8 Itot_nonlog, Itot_log
      external Itot_nonlog, Itot_log
      real*8 A_1ovsp,gamma,B_1ovsp
      real*8 betapi2
      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 oneoeps,mudimreg2,eulergamma
      common/IRdimreg/oneoeps,mudimreg2,eulergamma
      real*8 tridot
      external tridot
      betapi2=1d0-4d0*ampi**2/s
      A_1ovsp= 1.d0/8.d0/s
      B_1ovsp= 1.d0/8.d0/s * (2d0*log(betapi2/(1.d0-betapi2))
     +     +log(s/mudimreg2) -2.d0*log(4.d0*pi))
      gamma= log(4.d0*pi) + eulergamma

*
      Itot1ovsp_dimreg= -oneoeps * A_1ovsp + A_1ovsp * gamma + B_1ovsp
      Itot1ovsp_dimreg=Itot1ovsp_dimreg*Itot_nonlog(p1,p3,s)
     .     + A_1ovsp * Itot_log(p1,p3,s)

*
      return
      end

*
* Eq. 290 Francesco'1 notes (term proportional to s'/s')
*
      real*8 function Itotspovsp_dimreg(p1,p3,s)
      implicit none
      real*8 p1(0:3),p3(0:3)
      real*8 s
      real*8 Itot_nonlog, Itot_log
      external Itot_nonlog, Itot_log
      real*8 A_spovsp,gamma,B_spovsp
      real*8 betapi2
      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 oneoeps,mudimreg2,eulergamma
      common/IRdimreg/oneoeps,mudimreg2,eulergamma
      real*8 tridot
      external tridot
*
*     Eq. 286 of Francesco's notes
      betapi2=1d0-4d0*ampi**2/s
*
      A_spovsp= 1.d0/8.d0
      B_spovsp= 1d0/8d0*(-2d0*log(4d0*pi )+ 2d0*log(betapi2)
     .  +log(s/mudimreg2))
      gamma= log(4.d0*pi) + eulergamma
*m
      Itotspovsp_dimreg=-oneoeps*A_spovsp + A_spovsp*gamma + B_spovsp
      Itotspovsp_dimreg= Itotspovsp_dimreg * Itot_nonlog(p1,p3,s)
     +                 + A_spovsp * Itot_log(p1,p3,s)

      return
      end

*
* Eq. 267 Francesc's notes
*
      real*8 function Itot_nonlog(p1,p3,s)
      implicit none
      real*8 p1(0:3),p3(0:3)
      real*8 s,p10,p1z,p30,p3y,p3z
      real*8 a1,b1,c1,a2,b2,c2
      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 Inonlogmoretti
      external Inonlogmoretti
      real*8 dot,tridot
      external dot,tridot
      real*8 t,betae,betapi,cth
*
      t = dot(p1-p3,p1-p3)
      betae=sqrt(1d0-4d0*ame**2/s)
      betapi=sqrt(1d0-4d0*ampi**2/s)
      cth=(t-ame**2-ampi**2+s/2d0)/(s/2d0*betae*betapi)
      p10= sqrt(s)/2d0
      p1z= p10*betae
      p30= p10
      p3y= betapi*p30*sqrt(1d0-cth**2)
      p3z= betapi*p30*cth

      a1= p10**2/(p3y**2+p3z**2)
      b1= (p3y**2 * p10**2 + (p3z*p30 - p10*p1z)**2)
      b1= b1/(p3y**2 * p1z**2)
      c1= pi * p10 * (p3y**2 + p3z*(p3z-p1z))
      c1= c1/p3y**2/p1z**2/sqrt(p3y**2+p3z**2)

      a2= p10**2/p1z**2
      b2= b1
      c2= pi*p10*(p1z-p3z) / p3y**2 / p1z**2

      !!!!!! checked that a_i are correct
*
      Itot_nonlog= 2.d0*c1*Inonlogmoretti(a1,b1)
     +            +2.d0*c2*Inonlogmoretti(a2,b2)



*
      return
      end

*
* Eq. 268 Francesc's notes
*
      real*8 function Itot_log(p1,p3,s)
      implicit none
      real*8 p1(0:3),p3(0:3)
      real*8 s,p10,p1z,p30,p3y,p3z
      real*8 a1,b1,c1,a2,b2,c2
      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      complex*16 Ilogmoretti
      external Ilogmoretti
      real*8 T
      real*8 dot
      external dot
      real*8 betae,betapi,cth
*
      t = dot(p1-p3,p1-p3)
      betae=sqrt(1d0-4d0*ame**2/s)
      betapi=sqrt(1d0-4d0*ampi**2/s)
      cth=(t-ame**2-ampi**2+s/2d0)/(s/2d0*betae*betapi)
      p10= sqrt(s)/2d0
      p1z= p10*betae
      p30= p10
      p3y= betapi*p30*sqrt(1d0-cth**2)
      p3z= betapi*p30*cth

      a1= p30**2/(p3y**2+p3z**2)
      b1= (p3y**2 * p10**2 + (p3z*p30 - p10*p1z)**2)
      b1= b1/(p3y**2 * p1z**2)
      c1= pi * p10 * (p3y**2 + p3z*(p3z-p1z))
      c1= c1/p3y**2/p1z**2/sqrt(p3y**2+p3z**2)

      a2= p10**2/p1z**2
      b2= b1
      c2= pi*p10*(p1z-p3z) / p3y**2 / p1z**2
*
      Itot_log= 2.d0*c1*dble(Ilogmoretti(a1,b1))
     +         +2.d0*c2*dble(Ilogmoretti(a2,b2))
*
      return
      end

*
      function boxdm_lt_tot(s,t,u,lambda2)
      implicit none
      real*8 boxdm_lt_tot
      real*8 s,t,u,lambda2
      real*8 C1,C2

      real*8 ame,ammu,convfac,alpha,pi,ampi
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      real*8 mp2,me2

      real*8 I1lt,I2lt
      external I1lt
      external I2lt
      real*8 I1,I2

      real*8 k,lognum,logden,logd0,betap
      real*8 I1t,I1u,I2t,I2u,It,Iu,C1t,C1u,C2t,C2u
      real*8 Ce,cC,cp

      mp2=ampi**2
      me2=ame**2

      betap=sqrt(1d0-4d0*mp2/s)

      Ce=s*(u-t)*pi/(s)*log(ame**2/s)
      Cp=(2d0*mp2-s)*(t-u)*pi/(s*betap)*log((1d0-betap)/(1d0+betap))
      CC=(Ce+Cp)*log(1d0-betap**2)*4d0*s/(4d0*mp2*s-s**2+(t-u)**2)

      C1t=4d0*s*(me2+mp2-t)*(me2*(2d0*mp2-t+u-lambda2)
     . +2d0*mp2**2-2d0*mp2*t+t*(t-u+lambda2))
      C1t=C1t/(4d0*mp2*s-s**2+(t-u)**2)

      C2t=-4d0*s*(me2-t)*(me2+mp2-t)
      C2t=C2t/(4d0*mp2*s-s**2+(t-u)**2)

      I1t=I1lt(s,t,lambda2)
      I2t=I2lt(s,t,lambda2)

      It=I1t*C1t+I2t*C2t

      C1u=4d0*s*(me2+mp2-u)*(me2*(2d0*mp2-u+t-lambda2)
     . +2d0*mp2**2-2d0*mp2*u+u*(u-t+lambda2))
      C1u=C1u/(4d0*mp2*s-s**2+(t-u)**2)

      C2u=-4d0*s*(me2-u)*(me2+mp2-u)
      C2u=C2u/(4d0*mp2*s-s**2+(t-u)**2)

      I1u=I1lt(s,u,lambda2)
      I2u=I2lt(s,u,lambda2)

      Iu=I1u*C1u+I2u*C2u
      boxdm_lt_tot=-Cc+It-Iu
      return
      End

*** the following were in routines.F in Marco's version
*********
      subroutine routing_mumu_old(amme,mmu,pt1,pt2,pt3,pt4,qt,
     >				 momvec,mominv,masses,i,elmat,ifc)

#ifdef COLLIER
        use collier
#endif
        implicit none

	double precision pt1(0:3),pt2(0:3),pt3(0:3),pt4(0:3),qt(0:3)
	double precision pt(0:3)
	real*8 p1p2,p1p3,p1p4,kp1,p2p3,p2p4,kp2,p3p4,kp3,kp4
	double precision amme,mmu,s,s1,me2,me4,mm2,mm4

        external vpolc
        double complex vpolc,alphar

        common/ialpharunning/iarun
        integer iarun


	double complex tens(1:35)
	double complex tensuv(1:35)

	character*3 ifc

	double complex masses(0:4)
	double complex mominv(1:10)
	double complex momvec(0:3,4)

	double precision E0L
	double precision Evec(0:3)
	double precision Er2(0:9),Er2m(0:3,0:3)
	double precision Er3(0:19),Er3m(0:3,0:3,0:3)

	real*8 elmat,elmat1

	integer i,k,l,m,n,o,p

	double precision p1a
	double precision p2a
	double precision p3a
	double precision p4a
	double precision ka

	double precision gab

	double precision p1ap1b
	double precision p1ap2b
	double precision p1ap3b
	double precision p1ap4b
	double precision kap1b
	double precision p2ap2b
	double precision p2ap3b
	double precision p2ap4b
	double precision kap2b
	double precision p3ap3b
	double precision p3ap4b
	double precision kap3b
	double precision p4ap4b
	double precision kap4b
	double precision kakb

	double precision p1ap1bp2c
	double precision p1ap1bp3c
	double precision p1ap1bp4c
	double precision kap1bp1c
	double precision p1ap2bp2c
	double precision p1ap2bp3c
	double precision p1ap2bp4c
	double precision kap1bp2c
	double precision p1ap3bp3c
	double precision p1ap3bp4c
	double precision kap1bp3c
	double precision p1ap4bp4c
	double precision kap1bp4c
	double precision p2ap2bp3c
	double precision p2ap2bp4c
	double precision kap2bp2c
	double precision p2ap3bp3c
	double precision p2ap3bp4c
	double precision kap2bp3c
	double precision p2ap4bp4c
	double precision kap2bp4c
	double precision p3ap3bp4c
	double precision kap3bp3c
	double precision p3ap4bp4c
	double precision kap3bp4c
	double precision kap4bp4c

	double precision gabkc
	double precision gabp1c
	double precision gabp2c
	double precision gabp3c
	double precision gabp4c

	external dot
	double precision dot



	p1p2 = dot(pt1,pt2)
	p1p3 = dot(pt1,pt3)
	p1p4 = dot(pt1,pt4)
	kp1  = dot(pt1,qt)
	p2p3 = dot(pt2,pt3)
	p2p4 = dot(pt2,pt4)
	kp2  = dot(pt2,qt)
	kp3 = dot(pt3,qt)
	p3p4 = dot(pt3,pt4)
	kp4  = dot(pt4,qt)
	s=dot(pt1+pt2,pt1+pt2)
	s1=dot(pt3+pt4,pt3+pt4)



#ifdef COLLIER

	call Eten_cll(tens,tensuv,momvec,mominv,masses,3)

#endif



************QUI PRENDIAMO I VARI ELEMENTI DI TENS E ISOLIAMO QUELLO SCALARE, VETTORIALE, TENSORIALE DI RANK2 E 3

	E0L=real(tens(1))

	Evec(0)=real(tens(2))
	Evec(1)=real(tens(3))
	Evec(2)=real(tens(4))
	Evec(3)=real(tens(5))

	Er2(0)=real(tens(6))

	Er2(1)=real(tens(7))

	Er2(2)=real(tens(8))

	Er2(3)=real(tens(9))
	Er2(4)=real(tens(10))
	Er2(5)=real(tens(11))
	Er2(6)=real(tens(12))
	Er2(7)=real(tens(13))
	Er2(8)=real(tens(14))
	Er2(9)=real(tens(15))
        if(ifc.eq.'is1') print*,'vettoriali',E0L,Evec
      Er2m(0,0)=Er2(0)
      Er2m(0,1)=Er2(1)
      Er2m(1,0)=Er2(1)
      Er2m(2,0)=Er2(2)
      Er2m(0,2)=Er2(2)
      Er2m(3,0)=Er2(3)
      Er2m(0,3)=Er2(3)
      Er2m(1,1)=Er2(4)
      Er2m(1,2)=Er2(5)
      Er2m(2,1)=Er2(5)
      Er2m(1,3)=Er2(6)
      Er2m(3,1)=Er2(6)
      Er2m(2,2)=Er2(7)
      Er2m(2,3)=Er2(8)
      Er2m(3,2)=Er2(8)
      Er2m(3,3)=Er2(9)

	Er3(0)=real(tens(16))
	Er3(1)=real(tens(17))
	Er3(2)=real(tens(18))
	Er3(3)=real(tens(19))
	Er3(4)=real(tens(20))
	Er3(5)=real(tens(21))
	Er3(6)=real(tens(22))
	Er3(7)=real(tens(23))
	Er3(8)=real(tens(24))
	Er3(9)=real(tens(25))
	Er3(10)=real(tens(26))
	Er3(11)=real(tens(27))
	Er3(12)=real(tens(28))
	Er3(13)=real(tens(29))
	Er3(14)=real(tens(30))
	Er3(15)=real(tens(31))
	Er3(16)=real(tens(32))
	Er3(17)=real(tens(33))
	Er3(18)=real(tens(34))
	Er3(19)=real(tens(35))

	Er3m(0, 0, 0) = Er3(0)
	Er3m(0, 0, 1) = Er3(1)
	Er3m(0, 1, 0) = Er3(1)
	Er3m(1, 0, 0) = Er3(1)
	Er3m(0, 0, 2) = Er3(2)
	Er3m(0, 2, 0) = Er3(2)
	Er3m(2, 0, 0) = Er3(2)
	Er3m(0, 0, 3) = Er3(3)
	Er3m(0, 3, 0) = Er3(3)
	Er3m(3, 0, 0) = Er3(3)
	Er3m(0, 1, 1) = Er3(4)
	Er3m(1, 0, 1) = Er3(4)
	Er3m(1, 1, 0) = Er3(4)
	Er3m(0, 1, 2) = Er3(5)
	Er3m(0, 2, 1) = Er3(5)
	Er3m(1, 0, 2) = Er3(5)
	Er3m(1, 2, 0) = Er3(5)
	Er3m(2, 0, 1) = Er3(5)
	Er3m(2, 1, 0) = Er3(5)
	Er3m(0, 1, 3) = Er3(6)
	Er3m(0, 3, 1) = Er3(6)
	Er3m(1, 0, 3) = Er3(6)
	Er3m(1, 3, 0) = Er3(6)
	Er3m(3, 0, 1) = Er3(6)
	Er3m(3, 1, 0) = Er3(6)
	Er3m(0, 2, 2) = Er3(7)
	Er3m(2, 0, 2) = Er3(7)
	Er3m(2, 2, 0) = Er3(7)
	Er3m(0, 2, 3) = Er3(8)
	Er3m(0, 3, 2) = Er3(8)
	Er3m(2, 0, 3) = Er3(8)
	Er3m(2, 3, 0) = Er3(8)
	Er3m(3, 0, 2) = Er3(8)
	Er3m(3, 2, 0) = Er3(8)
	Er3m(0, 3, 3) = Er3(9)
	Er3m(3, 0, 3) = Er3(9)
	Er3m(3, 3, 0) = Er3(9)
	Er3m(1, 1, 1) = Er3(10)
	Er3m(1, 1, 2) = Er3(11)
	Er3m(1, 2, 1) = Er3(11)
	Er3m(2, 1, 1) = Er3(11)
	Er3m(1, 1, 3) = Er3(12)
	Er3m(1, 3, 1) = Er3(12)
	Er3m(3, 1, 1) = Er3(12)
	Er3m(1, 2, 2) = Er3(13)
	Er3m(2, 1, 2) = Er3(13)
	Er3m(2, 2, 1) = Er3(13)
	Er3m(1, 2, 3) = Er3(14)
	Er3m(1, 3, 2) = Er3(14)
	Er3m(2, 1, 3) = Er3(14)
	Er3m(2, 3, 1) = Er3(14)
	Er3m(3, 1, 2) = Er3(14)
	Er3m(3, 2, 1) = Er3(14)
	Er3m(1, 3, 3) = Er3(15)
	Er3m(3, 1, 3) = Er3(15)
	Er3m(3, 3, 1) = Er3(15)
	Er3m(2, 2, 2) = Er3(16)
	Er3m(2, 2, 3) = Er3(17)
	Er3m(2, 3, 2) = Er3(17)
	Er3m(3, 2, 2) = Er3(17)
	Er3m(2, 3, 3) = Er3(18)
	Er3m(3, 2, 3) = Er3(18)
	Er3m(3, 3, 2) = Er3(18)
	Er3m(3, 3, 3) = Er3(19)

***************vettoriali

	p1a=dot(pt1,Evec)
	p2a=dot(pt2,Evec)
	p3a=dot(pt3,Evec)
	p4a=dot(pt4,Evec)
	ka=dot(qt,Evec)

*********rango 2

	call rank2(Er2,pt3,qt,2,gab)

	call rank2(Er2,pt1,pt1,1,p1ap1b)

	call rank2(Er2,pt1,pt2,1,p1ap2b)

	call rank2(Er2,pt1,pt3,1,p1ap3b)

	call rank2(Er2,pt1,pt4,1,p1ap4b)

	call rank2(Er2,pt1,qt,1,kap1b)

	call rank2(Er2,pt2,pt2,1,p2ap2b)

	call rank2(Er2,pt2,pt3,1,p2ap3b)

	call rank2(Er2,pt2,pt4,1,p2ap4b)

	call rank2(Er2,pt2,qt,1,kap2b)

	call rank2(Er2,pt3,pt3,1,p3ap3b)

	call rank2(Er2,pt3,pt4,1,p3ap4b)

	call rank2(Er2,pt3,qt,1,kap3b)

	call rank2(Er2,pt4,pt4,1,p4ap4b)

	call rank2(Er2,pt4,qt,1,kap4b)

	call rank2(Er2,qt,qt,1,kakb)

**********************rango 3

	call rank3(Er3,pt1,pt1,pt2,1,p1ap1bp2c)

	call rank3(Er3,pt1,pt1,pt3,1,p1ap1bp3c)

	call rank3(Er3,pt1,pt1,pt4,1,p1ap1bp4c)

	call rank3(Er3,pt1,pt1,qt,1,kap1bp1c)

	call rank3(Er3,pt1,pt2,pt2,1,p1ap2bp2c)

	call rank3(Er3,pt1,pt2,pt3,1,p1ap2bp3c)

	call rank3(Er3,pt1,pt2,pt4,1,p1ap2bp4c)

	call rank3(Er3,pt1,pt2,qt,1,kap1bp2c)

	call rank3(Er3,pt1,pt3,pt3,1, p1ap3bp3c)

	call rank3(Er3,pt1,pt3,pt4,1, p1ap3bp4c)

	call rank3(Er3,pt1,pt3,qt,1, kap1bp3c)

	call rank3(Er3,pt1,pt4,pt4,1, p1ap4bp4c)

	call rank3(Er3,pt1,pt4,qt,1, kap1bp4c)

	call rank3(Er3,pt2,pt2,pt3,1, p2ap2bp3c)

	call rank3(Er3,pt2,pt2,pt4,1, p2ap2bp4c)

	call rank3(Er3,pt2,pt2,qt,1, kap2bp2c)

	call rank3(Er3,pt2,pt3,pt3,1, p2ap3bp3c)

	call rank3(Er3,pt2,pt3,pt4,1, p2ap3bp4c)

	call rank3(Er3,pt2,pt3,qt,1, kap2bp3c)

	call rank3(Er3,pt2,pt4,pt4,1, p2ap4bp4c)

	call rank3(Er3,pt2,pt4,qt,1,  kap2bp4c)

	call rank3(Er3,pt3,pt3,pt4,1, p3ap3bp4c)

	call rank3(Er3,pt3,pt3,qt,1, kap3bp3c)

	call rank3(Er3,pt3,pt4,pt4,1, p3ap4bp4c)

	call rank3(Er3,pt3,pt4,qt,1, kap3bp4c)


	call rank3(Er3,pt4,pt4,qt,1, kap4bp4c)

	call rank3(Er3,pt1,pt4,qt,2, gabkc)

	call rank3(Er3,pt1,pt4,pt1,2, gabp1c)

	call rank3(Er3,pt1,pt4,pt2,2, gabp2c)

	call rank3(Er3,pt1,pt4,pt3,2, gabp3c)

	call rank3(Er3,pt1,pt4,pt4,2, gabp4c)


	elmat=0d0
*****SOLO IL ROUTING 5 È USATO, PERÒ LASCIO COMUNQUE IL CODICE COMMENTATO SE MAI SERVISSERO DEI TEST

	if(i.eq.1) then
	    include 'mumurad/Virtual/pent_isr_isr_tensor/Routing1.F'
            if(ifc.eq.'is1'.or.ifc.eq.'fs1') then

        	elmat=elmat-elmat1*vpolc(s1)*CONJG(vpolc(s1))
	    else
		elmat=elmat+elmat1*vpolc(s1)*CONJG(vpolc(s1))
	    endif


    	    include 'mumurad/Virtual/pent_isr_fsr_tensor/Routing1.F'
	    elmat=elmat+elmat1*vpolc(s1)*CONJG(vpolc(s))

	elseif(i.eq.2) then
	    include 'mumurad/Virtual/pent_isr_isr_tensor/Routing2.F'
            if(ifc.eq.'is1'.or.ifc.eq.'fs1') then
        	elmat=elmat-elmat1*vpolc(s1)*CONJG(vpolc(s1))
	    else
		elmat=elmat+elmat1*vpolc(s1)*CONJG(vpolc(s1))
	    endif

    	    include 'mumurad/Virtual/pent_isr_fsr_tensor/Routing2.F'
	    elmat=elmat+elmat1*vpolc(s1)*CONJG(vpolc(s))
	elseif(i.eq.3) then
  	    include 'mumurad/Virtual/pent_isr_isr_tensor/Routing3.F'
            if(ifc.eq.'is1'.or.ifc.eq.'fs1') then
        	elmat=elmat-elmat1*vpolc(s1)*CONJG(vpolc(s1))
	    else
		elmat=elmat+elmat1*vpolc(s1)*CONJG(vpolc(s1))
	    endif

    	    include 'mumurad/Virtual/pent_isr_fsr_tensor/Routing3.F'
	    elmat=elmat+elmat1*vpolc(s1)*CONJG(vpolc(s))
	elseif(i.eq.4) then
    	    include 'mumurad/Virtual/pent_isr_isr_tensor/Routing4.F'
            if(ifc.eq.'is1'.or.ifc.eq.'fs1') then
        	elmat=elmat-elmat1*vpolc(s1)*CONJG(vpolc(s1))
	    else
		elmat=elmat+elmat1*vpolc(s1)*CONJG(vpolc(s1))
	    endif
    	    include 'mumurad/Virtual/pent_isr_fsr_tensor/Routing4.F'
	    elmat=elmat+elmat1*vpolc(s1)*CONJG(vpolc(s))
!
	elseif(i.eq.5) then
	    include 'mumurad/Virtual/pent_isr_isr_tensor/Routing5.F'

            if(ifc.eq.'is1'.or.ifc.eq.'fs1') then

        	elmat=elmat-elmat1*vpolc(s1)*CONJG(vpolc(s1))
	    else
		elmat=elmat+elmat1*vpolc(s1)*CONJG(vpolc(s1))
	    endif
    	    include 'mumurad/Virtual/pent_isr_fsr_tensor/Routing5.F'
	    elmat=elmat+elmat1*vpolc(s1)*CONJG(vpolc(s))
	endif

      end

      subroutine bhalltest(p1r,p2r,p3r,p4r,q,egmax,qph,svprod,bprod)
c ======================================================================
c  TEST: sullo stesso evento (orientamento canonico) calcola sv con TUTTE
c  le opzioni e le stampa (righe 'ALLOPT'), per i primi nalltest eventi.
c    1 COLI  routing std      2 COLI  routing r3
c    3 DD    routing std      4 DD    routing r3
c    5 quad + Collier DD      6 quad + LoopTools quad
c  1-4: Born e soft in doppia (formme, soft_integral_ee)
c  5-6: Born e soft in quadrupla (dall'evento ricostruito)
c  'PROD' = quello che ha scelto radiative_bhabha_full.
c  Non cambia nulla del risultato: va chiamata DOPO softvirtual.
c  Ripristina il modo di Collier e irout.
c ======================================================================
#ifdef COLLIER
      use collier
#endif
      implicit none
      double precision p1r(0:3),p2r(0:3),p3r(0:3),p4r(0:3),q(0:3)
      double precision qph(40,0:3),egmax,svprod,bprod
      double precision p2c(0:3),p3c(0:3),vss,vst,vtt,vts
      double precision bd,sd,v(6),b(6),s(6),dot,soft_integral_ee
      double precision te,tp
      external dot,soft_integral_ee
      double precision ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      integer irout
      common/bhrout/irout
      integer nalltest,nev,i,mu,mold
      parameter (nalltest = 20)
      save nev
      data nev /0/
      character*22 lab(6)
      data lab /'COLI  routing std     ','COLI  routing r3      ',
     &          'DD    routing std     ','DD    routing r3      ',
     &          'quad + Collier DD     ','quad + LoopTools quad '/

      nev = nev + 1
      if (nev.gt.nalltest) return
#ifdef COLLIER
      call GetMode_cll(mold)
#endif
      do mu = 0,3
         p2c(mu) = -p3r(mu)
         p3c(mu) = -p2r(mu)
      enddo
      call formme(p1r,p2r,p3r,p4r,q,bd)
      sd = soft_integral_ee(egmax,p1r,p2r,p3r,p4r)
      do i = 1,4
#ifdef COLLIER
         if (i.le.2) call SetMode_cll(1)
         if (i.ge.3) call SetMode_cll(2)
#endif
         irout = 0
         if (i.eq.2.or.i.eq.4) irout = 3
         call radiative_bhabha(p1r,p2r,p3r,p4r,q,vss,vst,qph,1)
         call radiative_bhabha(p1r,p2c,p3c,p4r,q,vtt,vts,qph,1)
         v(i) = vss+vst+vtt+vts
         b(i) = bd
         s(i) = sd
      enddo
      irout = 0
#ifdef COLLIER
      call SetMode_cll(1)
#endif
      call bhquad0(p1r,p2r,p3r,p4r,q,egmax,v(5),b(5),s(5),0)
      call bhquad0(p1r,p2r,p3r,p4r,q,egmax,v(6),b(6),s(6),1)
#ifdef COLLIER
      call SetMode_cll(mold)
#endif

      te = abs(dot(p1r-p3r,p1r-p3r))/ame**2
      tp = abs(dot(p2r-p4r,p2r-p4r))/ame**2
      write(*,'(a,i4,a,1p,2e11.3)') ' ALLOPT evento',nev,
     &     '  te,tp/me2 =',te,tp
      write(*,'(a,1p,3e24.15)') ' ALLOPT PROD                   sv =',
     &     svprod/bprod
      do i = 1,6
         write(*,'(a,a22,a,1p,e24.15,a,e24.15)') ' ALLOPT ',lab(i),
     &        ' sv =',(v(i)+b(i)*(1d0+s(i)))/b(i),'  Born =',b(i)
      enddo
      end

