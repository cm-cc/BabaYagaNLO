c ======================================================================
c  soft_integral_eeq: soft_integral_ee di loops.F IN QUADRUPLA (compilato
c  con -freal-8-real-16), con un dilogaritmo reale in quadrupla (dli2q).
c  Serve nella regione periferica: in doppia, per t < ~1e-9 me^2,
c  sqrt(p_i.p_j^2 - m^4) diventa negativo per arrotondamento e rho in
c  rescale_momenta_gg resta non inizializzato (risultato sbagliato o NaN).
c ======================================================================
      function soft_integral_eeq(egmax,p1,p2,p3,p4)
! this should work also for massless momenta...
      implicit double precision (a-h,l,m,o-z)
      parameter (npart = 4)
      double precision p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      dimension p(0:3),q(0:3),pmat(npart,0:3)
      double precision mass(5)
      dimension masses(npart),eta(npart)
      common/sffcommonq/ao2pi,masses,eta,alog2,ifirst
      data ifirst/0/
      common/parametersq2/ame,ammu,convfac,alpha,pi
      double precision phmass
      common/softphotonmassq/phmass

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
         eta(3) =  -eta(1)
         eta(4) =  -eta(2)

         masses(1) = ame*ame
         masses(2) = masses(1)
         masses(3) = masses(1)
         masses(4) = masses(1)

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
               call rescale_momenta_ggq(npart,i,j,pmat,masses,p,q,rho)
               q2 = masses(j)
               vl = 0.5d0*(rho*rho*masses(i) - q2)
               v  = vl/(p(0) - q(0))
               arglog = 1.d0+2.d0*vl/q2

               terminfra = 0.d0
               if (arglog.gt.0.d0) then
                  terminfra = linfrapl2*log(arglog)
                  tot = terminfra + termfinite_ggq(p,q,v,rho,i,j)
               else
                  tot = 0.d0
               endif

               tot = -tot * 2.d0*dotq2(p,q)/vl* etaij
               tot =  tot * 2.d0 ! this is the double product when
                                ! squaring the eikonal
               softint  = softint + tot
            endif
         enddo
      enddo
      soft_integral_eeq = softint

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
 666  soft_integral_eeq = 0.5d0*(soft_integral_eeq + softint)*ao2pi
      return
      end

      subroutine rescale_momenta_ggq(npart,i,j,pmat,masses,p,q,rho)
      implicit double precision (a-h,m,o-z)
      dimension p(0:3),q(0:3),pmat(npart,0:3),masses(npart)
      dimension p1(0:3),p2(0:3)

      p1 = pmat(i,:)
      p2 = pmat(j,:)

      m12 = masses(i)
      m22 = masses(j)

      p1p2 = dotq2(p1,p2)

      rho1 = p1p2 + sqrt(p1p2**2 - m12*m22)
      rho1 = rho1 / m12
c      rho2 = p1p2 - sqrt(p1p2**2 - m12*m22)
c      rho2 = rho2 / m12
!  better numerical solution !
      rho2 = m22/m12/rho1

      if ( (rho1*p1(0)-p2(0)) .gt. 0.d0) then
         rho = rho1
      endif
      if ( (rho2*p1(0)-p2(0)) .gt. 0.d0) then
         rho = rho2
      endif

      p = rho * p1
      q = p2
      return
      end

      function termfinite_ggq(p,q,v,rho,i,j)
      implicit double precision (a-h,m,o-z)
      dimension p(0:3),q(0:3)

      parameter (npart=4)
      dimension masses(npart),eta(npart)

      common/sffcommonq/ao2pi,masses,eta,alog2,ifirst

      common/firsttermfiniteq/ifirst2
      data ifirst2 /0/

** #include "looptools.h"

      if (ifirst2.eq.0) then
c         call ltini
         ifirst2 = 1
      endif

      u0   = p(0)
      umod = sqrt(tridotq2(p,p))
      pp = u0 + umod
      pm = u0 - umod
      ppopm = pp*pp/rho/rho/masses(i) ! the same as pp/pm

      u0   = q(0)
      umod = sqrt(tridotq2(q,q))
      qp = u0 + umod
      qm = u0 - umod
      qpoqm = qp*qp/masses(j)  ! the same as qp/qm

      arg1 = (v-pm)/v
      arg2 = (v-pp)/v
      arg3 = (v-qm)/v
      arg4 = (v-qp)/v

      ddlog1 = dli2q(arg1)
      ddlog2 = dli2q(arg2)
      ddlog3 = dli2q(arg3) !! it works, ddlog3 was overwritten below...
      ddlog4 = dli2q(arg4)

c      print*,' > ',arg1,arg2,arg3,arg4
c      print*,'ddilog tp0',ddlog1,ddlog2,ddlog3,ddlog4

!     using li2 from LT
c      ddlog1 = li2(arg1)
c      ddlog2 = li2(arg2)
c      ddlog3 = li2(arg3)
c      ddlog4 = li2(arg4)

      termfinite_ggq =
     .     log(ppopm)**2/4.d0 + ddlog1
     .                        + ddlog2
     .   - log(qpoqm)**2/4.d0 - ddlog3
     .                        - ddlog4

      return
      end
      double precision function dotq2(p,q)
      double precision p(0:3),q(0:3)
      dotq2=p(0)*q(0)-p(1)*q(1)-p(2)*q(2)-p(3)*q(3)
      end
      double precision function tridotq2(p,q)
      double precision p(0:3),q(0:3)
      tridotq2=p(1)*q(1)+p(2)*q(2)+p(3)*q(3)
      end
      double precision function dli2q(x)
c     Re Li2(x) in quadrupla (file compilato con -freal-8-real-16)
      implicit none
      double precision x,pi2o6,dli2s,y
      pi2o6 = (4*atan(1.d0))**2/6
      if (x.eq.1) then
         dli2q = pi2o6
      elseif (x.gt.1) then
         y = 1/x
         dli2q = 2*pi2o6 - log(x)**2/2 - dli2s(y)
      else
         dli2q = dli2s(x)
      endif
      end
      double precision function dli2s(x)
c     Li2(x) per x < 1
      implicit none
      double precision x,pi2o6,dli2b,y
      pi2o6 = (4*atan(1.d0))**2/6
      if (x.lt.-1) then
         y = 1/x
         dli2s = -pi2o6 - log(-x)**2/2 + dli2b(y/(y-1)) + log(1-y)**2/2
      elseif (x.lt.0) then
         dli2s = -dli2b(x/(x-1)) - log(1-x)**2/2
      elseif (x.le.0.5d0) then
         dli2s = dli2b(x)
      else
         dli2s = pi2o6 - log(x)*log(1-x) - dli2b(1-x)
      endif
      end
      double precision function dli2b(x)
c     serie diretta per 0 <= x <= 1/2
      implicit none
      double precision x,s,xk,term
      integer k
      s = 0
      xk = 1
      do k = 1,200
         xk = xk*x
         term = xk/(dble(k)*dble(k))
         s = s + term
         if (abs(term).lt.1d-36*abs(s)) exit
      enddo
      dli2b = s
      end
