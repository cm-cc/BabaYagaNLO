      subroutine phasespace_sabs(p1,q1,p2,q2,nphot,qph,m1,m2,
     >     esoft,phsp,w,icut)
      implicit none
!------------------------------------------------------------
      integer imaxph
      parameter (imaxph = 40)
      double precision pi
      parameter (pi = 3.1415926535897932d0)
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      double precision thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/ecms/ecms,ecmsnom
      double precision ecms,ecmsnom
      external factorial, lambda, dot, tridot
      double precision factorial, lambda, dot, tridot
!------------------------------------------------------------
      integer nphot, nphp, nphq, nis, nfs,  icut, nvar, npart
      integer ncharged, nph(4), n1, n2, n3, n4
      integer emissionpattern(nphot), pattp(nphot), pattq(nphot)
      integer ie, iq, val, k, i, indp, indq, ii,empat(imaxph)
      common/emissionpattern/empat
      common/momentacrft/p1crf,p2crf,q1crf,q2crf,qphpcrf,qphqcrf
     >     ,nphp,nphq,regulator2,anum2,den3,ysump,ysumq,tgen
      double precision p1crf(0:3),p2crf(0:3),q1crf(0:3),q2crf(0:3)
      double precision qphpcrf(imaxph,0:3),qphqcrf(imaxph,0:3)
      double precision ysump,ysumq,tgen
      logical cond

      common/ipsilon/ysum
      double precision ysum
      double precision qph(imaxph,0:3),qphp(imaxph,0:3),qphq(imaxph,0:3)
      double precision p1(0:3), p2(0:3), q1(0:3), q2(0:3)
      double precision qqp(0:3), qqq(0:3), cons(0:3)
      double precision Qs(0:3), ktotp(0:3), ktotq(0:3)
      double precision p1lab(0:3), p2k(0:3), q1lab(0:3), q2k(0:3)
      double precision P_prop(0:3), p1tmp(0:3), q1tmp(0:3)
      double precision regf(4,nphot),prob1
      double precision csi2(2), csi(2), csi1(1)

      double precision mp, mq, m1, m12, m2, m22
      double precision t_val, anum2, eps, s, shat
      double precision c13, c24, f_den, den3, f_num, regulator2
      double precision t, tp, tq, l1, l2
      double precision cth, sth, e1, pm1, qm1, e2k, q2km, p2km, phi2b
      double precision phsp, w, wt, esoft
      double precision sqlambdatmp, sqlambdatmq, jacp, jacq, wp, wq
      double precision tnorm, phip, phiq

      real*16 p2q(0:3), p1q(0:3), qphqq(imaxph,0:3), q1q(0:3), q2q(0:3)

      cond  = .false.
      phsp  = 1.d0
      w     = 1.d0
      icut  = 0
      m12   = m1**2
      m22   = m2**2
      ktotp = 0.d0
      ktotq = 0.d0
      qph   = 0.d0
      s     = dot(p1+q1,p1+q1)
      eps   = esoft*2/dsqrt(s)

      pattp = 0
      pattq = 0

      s  = dot(p1+q1,p1+q1)

!     Photon multiplicity on every leg
      nph = 0
      ncharged = 4
      call get_pattern(ncharged,nphot,emissionpattern)
      do k = 1,nphot
         nph(emissionpattern(k)) = nph(emissionpattern(k)) + 1
      enddo
      n1 = nph(1)
      n2 = nph(2)
      n3 = nph(3)
      n4 = nph(4)
      nphp = n1 + n3
      nphq = n2 + n4
      nis  = n1 + n2
      nfs  = n3 + n4


!     I create two additional vectors in order to have separately electron and positron indexes

      ie = 0
      iq = 0
      do k = 1, nphot
         val = emissionpattern(k)
         if (val .eq. 1 .or. val .eq. 3) then
            ie = ie +1
            pattp(ie) = val
         else if (val .eq. 2 .or. val .eq. 4) then
            iq = iq +1
            pattq(iq) = val
         endif
      enddo

c$$$
c$$$      nphp = 1
c$$$      nphq = 0
c$$$      pattp = 0
c$$$      pattq = 0
c$$$
c$$$      call getrnd(csi1,1)
c$$$      if(csi1(1).le.0.5d0) then
c$$$         emissionpattern(1)=1
c$$$      else
c$$$         emissionpattern(1)=3
c$$$      endif
c$$$!      emissionpattern(1)=3
c$$$      pattp(1) = emissionpattern(1)

      empat = 0
      empat(1:nphot) = emissionpattern


!-------------------------------------

      shat = s
      p1lab(1) = 0.d0
      p1lab(2) = 0.d0
      p1lab(3) = 0.5d0*dsqrt(lambda(shat,m12,m22)/shat)
      p1lab(0) = (shat) / (2.d0 * dsqrt(shat))
      q1lab(1) = 0.d0
      q1lab(2) = 0.d0
      q1lab(3) = -p1lab(3)
      q1lab(0) = (shat) / (2.d0 * dsqrt(shat))

!     t generation
      call getrnd(csi,2)
      call getrnd(csi2,2)
      call sample_t(s, m12, csi2, t, wt)


!      t = -1d-12*(1d7)**csi2(1)

!     t  = 0.1d0-2.d0*s*csi2(1)
!      wt = 2.d0*s
      w  = w*wt

      tgen = t
!     Generating photons from electron line

      call phot_gent(shat,t,tp,eps, m12,m12,pattp, nphp,nphot,qphp, mp,
     >     p2,p1,icut,wp,jacp)

      if(icut.eq.1) then
         phsp = 0.d0
         w    = 0.d0
         icut =1
         return
      endif

      do i=1,nphp
         ktotp = ktotp+qphp(i,:)
      enddo

      ysump = ysum
      w = w*wp
!     Generating photons from positron line

      call phot_gent(shat,t,tq,eps,m22,m22,pattq,nphq,nphot,qphq,mq,q2,
     >     q1,icut,wq,jacq)

      if(icut.eq.1) then
         phsp = 0.d0
         w    = 0.d0
         icut =1
         return
      endif

      do i=1,nphq
         ktotq = ktotq+qphq(i,:)
      enddo
      w = w*wq

      p1crf=p1
      p2crf=p2
      q1crf=q1
      q2crf=q2
      qphpcrf=qphp
      qphqcrf=qphq

      ysumq = ysum
!     Out of phase space
      if (lambda(shat,mp,mq).lt.0.d0)              cond = .true.

      if (lambda(t,m12,mp).lt.0.d0.or.
     >     lambda(t,m22,mq).lt.0.d0)             cond = .true.

      if (lambda(tp,m12,m12).lt.0.d0.or.
     >     lambda(tq,m12,m12).lt.0.d0)           cond = .true.

      if (dsqrt(mp)+dsqrt(mq).ge.sqrt(shat))       cond = .true.

      if (cond) then
         phsp = 0.d0
         w    = 0.d0
         icut = 1
         return
      endif

*------------------------------------------------------------------
c     Now we must go back to the lab, where we know the momenta of p2+phot and p1.
c     First we generate phi of the overall rotation
      phi2b = 2.d0*pi*csi(2)
      w     = w*2.d0*pi
c     We now determine p2k= p2+kp and q2=q2+kq in the lab (already fixed by mp,mq,t,phi)
      e1   = p1lab(0)
      pm1  = sqrt(tridot(p1lab,p1lab))
      p2km = 0.5d0*dsqrt(lambda(shat,mp,mq)/shat)
      e2k  = dsqrt(p2km**2+mp)
      cth  = 0.5d0*(t - m12 - mp + 2.d0*e1*e2k)/pm1/p2km

      if (abs(cth).gt.1.d0) then
         phsp = 0.d0
         w    = 0.d0
         icut  = 1
         return
      endif
      sth = sqrt(1.d0-cth*cth)

      p2k(0) = e2k
      p2k(1) = p2km * sth * cos(phi2b)
      p2k(2) = p2km * sth * sin(phi2b)
      p2k(3) = p2km * cth

c     Positron line, btb vector to p2k and different energy (the sum must be sqrt(s))
      q2km = 0.5d0*dsqrt(lambda(shat,mp,mq)/shat)
      e2k  = dsqrt(q2km**2+mq)

      q2k(0) = e2k
      q2k(1) = -p2k(1)
      q2k(2) = -p2k(2)
      q2k(3) = -p2k(3)

      if(nphp.ge.1) then
c     Boosting back the electron line,
c     I have p1,p2 and qph in the Breit-Frame of Qp and p1 and p2k in the lab
c     We now rely on the definition of Q*
         sqlambdatmp = dsqrt(lambda(t,m12,mp))
         l1 = (-t +m12 -mp)/sqlambdatmp
         l2 = (-t -m12 +mp)/sqlambdatmp
         Qs = l1*p1 +l2*(p2+ktotp) !In the Qp Breit-Frame

         call new_boost(qs,p1,p1,1)
         call new_boost(qs,p2,p2,1)
         call new_boost(qs,ktotp,ktotp,1)
         do i= 1,nphp
            call new_boost(qs,qphp(i,:),qphp(i,:),1)
         enddo

!     Now we are in the RF where Q* is at rest but we must also require Q to be on the z axis

         call loadrot(1,p2 + ktotp - p1)
         call rotafterload(p1,p1)
         call rotafterload(p2,p2)
         call rotafterload(ktotp,ktotp)
         do i = 1,nphp
            call rotafterload(qphp(i,:),qphp(i,:))
         enddo

         call getrnd(csi1,1)
         phip = 2.d0*pi*csi1(1)
         call rot_z(p1,dcos(phip),dsin(phip),p1)
         call rot_z(p2,dcos(phip),dsin(phip),p2)
         call rot_z(ktotp,dcos(phip),dsin(phip),ktotp)
         do i = 1,nphp
            call rot_z(qphp(i,:),dcos(phip),dsin(phip),qphp(i,:))
         enddo

!     At this point we have Q* as seen from the lab

         Qs = l1*p1lab+l2*(p2k)
         call new_boost(Qs,p1lab,p1tmp,1) !I boost p1lab where Q* is at rest


!     I must now rotate all the system in order to make p1 coincide with p1lab boosted where Q* is at rest (fixed)

         call getrotmatrix(p1,p1tmp)
         call rotatevec(p1)
         call rotatevec(p2)
         call rotatevec(ktotp)

         do i = 1,nphp
            call rotatevec(qphp(i,:))
         enddo

!     Boost everything back
         call new_boost(Qs,p1,p1,-1)
         call new_boost(Qs,p2,p2,-1)
         call new_boost(Qs,ktotp,ktotp,-1)

         do i = 1,nphp
            call new_boost(Qs,qphp(i,:),qphp(i,:),-1)
         enddo
      else
         p1 = p1lab
         p2 = p2k
      endif

!     Now for positron line
      if(nphq.ge.1) then

         sqlambdatmq = dsqrt(lambda(t,m12,mq))
         l1 = (-t +m12 -mq)/sqlambdatmq
         l2 = (-t -m12 +mq)/sqlambdatmq
         Qs = l1*q1 +l2*(q2+ktotq) !In the Qp Breit-Frame

         call new_boost(qs,q1,q1,1)
         call new_boost(qs,q2,q2,1)
         call new_boost(qs,ktotq,ktotq,1)
         do i= 1,nphq
            call new_boost(qs,qphq(i,:),qphq(i,:),1)
         enddo
!     Now we are in the RF where Q* is at rest but we must also require Q to be on the z axis

         call loadrot(1,q2 + ktotq - q1)
         call rotafterload(q1,q1)
         call rotafterload(q2,q2)
         call rotafterload(ktotq,ktotq)
         do i = 1,nphq
            call rotafterload(qphq(i,:),qphq(i,:))
         enddo
!     But now Q is outgoing from the vertex, we must rotate around y axis everything in order to make it on -z
!     At this point we have Q* as seen from the lab

         call getrnd(csi1,1)
         phiq = 2.d0*pi*csi1(1)
         call rot_z(q1,dcos(phiq),dsin(phiq),q1)
         call rot_z(q2,dcos(phiq),dsin(phiq),q2)
         call rot_z(ktotq,dcos(phiq),dsin(phiq),ktotq)
         do i = 1,nphq
            call rot_z(qphq(i,:),dcos(phiq),dsin(phiq),qphq(i,:))
         enddo

         Qs = l1*q1lab+l2*(q2k)
         call new_boost(Qs,q1lab,q1tmp,1) !I boost q1lab where Q* is at rest


!     I must now rotate all the system in order to make q1 coincide with q1lab boosted where Q* is at rest (fixed)

         call getrotmatrix(q1,q1tmp)
         call rotatevec(q1)
         call rotatevec(q2)
         call rotatevec(ktotq)

         do i = 1,nphq
            call rotatevec(qphq(i,:))
         enddo

!     Boost everything back
         call new_boost(Qs,q1,q1,-1)
         call new_boost(Qs,q2,q2,-1)
         call new_boost(Qs,ktotq,ktotq,-1)

         do i = 1,nphq
            call new_boost(Qs,qphq(i,:),qphq(i,:),-1)
         enddo
      else
         q1 = q1lab
         q2 = q2k
      endif

!     Riempio la matrice qph tenendo conto dell ordine!!!!!FONDAMENTALE PER REGOLATORE, ALTRIMENTI DOVREI CORREGGERE CON
!     FATTORI DI COMBINATORIA
      indp = 1
      indq = 1
      do i=1,nphot
         val = emissionpattern(i)
         if(val.eq.1.or.val.eq.3) then
            qph(i,:)=qphp(indp,:)
            indp=indp+1
         else
            qph(i,:)=qphq(indq,:)
            indq=indq+1
         endif
      enddo

      do i = 1, nphot
         if (qph(i,0) .le. esoft) then
            phsp = 0.d0
            w    = 0.d0
            icut = 1
            return
         endif
      enddo

!     All phase space and jacobians are here
      nvar  = 3*(nphp+nphq+2)-4
      npart = nphp +nphq+2
      phsp  = (2.d0*pi)**(-nvar)*(0.5d0)**(npart)
      phsp  = phsp*jacp*jacq

      phsp  = phsp * dsqrt(lambda(tp,m12,m12))
      phsp  = phsp * dsqrt(lambda(tq,m22,m22))
      phsp  = phsp / dsqrt(lambda(t,m12,mp))
      phsp  = phsp / dsqrt(lambda(t,m22,mq))
!      phsp  = phsp /(dsqrt(tridot(p1,p1))*4.d0*p1(0))
      phsp  = phsp / dsqrt(lambda(shat,m12,m22))

!     I call a routine in order to get a better on-shell conservation and mom cons
      cons = p1+q1-p2-q2
      do i=1,nphot
         cons = cons-qph(i,:)
      enddo

      do k=0,3
         if(abs(cons(k)).ge.1.d-12.and.icut.eq.0) then
            call shellquadn(p1,q1,p2,q2,qph,nphot,p1q,q1q,
     >           p2q,q2q,qphqq)
            p1 = p1q
            p2 = p2q
            q1 = q1q
            q2 = q2q
            qph = qphqq
!     stop
            go to 134
         endif
      enddo
 134  continue

!!!!  Regulator

      regulator2 = 1.d0

!     Eikonal prefactors, provo con antenne
      do k = 1, nphot
         regf(1,k) = dot(p1,p2)/dot(p1, qph(k,:))/dot(p2, qph(k,:)) ! Elettrone in
         regf(2,k) = dot(q1,q2)/dot(q1, qph(k,:))/dot(q2, qph(k,:))
         regf(3,k) = regf(1,k) ! elettrone out
         regf(4,k) = regf(2,k) ! Positrone out
      enddo

      anum2  = 1.d0
      P_prop = p2 - p1

      do k = 1, nphot
         anum2 = anum2 * regf(emissionpattern(k), k)
!     t channel (true one of the generated event) transfer
         if (emissionpattern(k).eq.1.or.emissionpattern(k).eq.3)
     >        then
            P_prop = P_prop + qph(k, :)
         endif
      enddo

!     Propagator F = 1 / t
      t_val = dot(P_prop, P_prop)
      F_num = -1.d0 / t_val
      anum2 = anum2 * F_num

!     Denominator
      den3 = 0.d0

      do i = 0, 2**nphot - 1
         c13    = 1.d0          ! electron line (1-3)
         c24    = 1.d0          ! positron line (2-4)
         P_prop = p2 - p1

!     All possible photon partitioning
         do k = 1, nphot
            ii = ibits(i, k-1, 1)
            select case (ii)
            case (0)            ! Photon associated to electron line (1-3)
               c13    = c13 * (regf(1,k))
               P_prop = P_prop + qph(k, :)
            case (1)            ! Photon associated to positron line (3-4)
               c24    = c24 * (regf(2,k))
            end select
         enddo

         t_val = dot(P_prop, P_prop)
         F_den = -1.d0 / t_val
         den3 = den3 + F_den * c13 * c24
      enddo

      regulator2 = (2.d0**nphot) * anum2 / den3

      w = w*regulator2


      return
      end

      subroutine phot_gent(s,t,tp,eps,m12,m22,patte,nph,nphot,qphp,
     >     mp,p2,p1,icut,w,jac)
      implicit none

c      generazione cinematica dei fotoni emessi nel breit frame
C      di (p2-p1), ossia dei momenti "esterni".
c
c      input:
c        t    : trasferimento d'impulso effettivo (GeV**2), t = q**2
c        am   : massa del fermione/elettrone (GeV) (input)
c        nph  : molteplicita' di fotoni emessi (input)
c        eps  : soft photon separator
c      output:
c        tp   : trasferimento esterno (p2 - p1)**2 (GeV**2)
c        qphp : array 4-impulsi dei fotoni qphp(imaxph, 0:3)
c        mp   : massa invariante al quadrato (p2 + phtot)**2 (GeV**2)
c***********************************************************************
      integer imaxph
      parameter (imaxph = 40)
      double precision pi
      parameter (pi = 3.1415926535897932384626433832795029d0)
      double precision t, tp, ep, am, mp
      integer nph,nphot
      double precision qphp(imaxph, 0:3)
      double precision modt, sqrtt
      double precision kt,sth,x,xmin,s,m12,m22
      double precision phtot(0:3)
      double precision xmk2, jac,alpha(imaxph),beta(imaxph),phi(imaxph)
      double precision betatot,den
      double precision p2(0:3),p1(0:3)
      integer i, k, nph_eff,patt(nphot)
      double precision csi(3),csi_chan(1)
      external dot,lambda
      double precision dot,w_spec,deltas,pc1,ptot,pt1,pt2,lambda
      integer empat(imaxph),patte(nphot)
      integer icut
      double precision wx,wth,w,eps
      double precision dir3(0:3),dir4(0:3),yap(nph),xap(nph),vers(0:3)
      double precision wverg,csi2(2),wxy,versarr(nph,0:3),pfl,yjac,ysum
      integer iepk
      common/ecms/ecms,ecmsnom
      double precision ecms,ecmsnom

      common/ipsilon/ysum

      double precision csi1(1),sumx,sumy,cth,ymax,phii,sqtp,i_norm,rcut
      double precision wy,anorm,q,term,wcth,betap

      alpha = 0.d0
      beta = 0.d0
      icut = 0
      w    = 1.d0
      yjac = 1.d0

      do  k = 0, 3
         phtot(k) = 0.0d0
      enddo
      qphp = 0.d0

      modt   = dabs(t)
      sqrtt  = dsqrt(modt)
c     -SOLUZIONE 2-
c--------------------------sostituito da quanto sotto----------------------
      call get_yx(-t,0.d0,nph,nph,eps,yap,xap,yjac,wxy,icut)
      w  = w * wxy

c$$$      call getrnd(csi1,1)
c$$$
c$$$      yap(1)= 1.d0-(1.d0-csi1(1))**2
c$$$      xap(1)= yap(1)/(1.d0-yap(1))

c-----------------------------------------------------------------------------

      if(icut.eq.1) return

******! I assume s as invariant (worst case since beta->1)
      dir3(0) =  dsqrt(s)/2.d0
      dir3(1) =  0.d0
      dir3(2) =  0.d0
      dir3(3) =  dsqrt(dir3(0)**2-m22)
      dir4    = -dir3
      dir4(0) = -dir4(0)

c$$$      dir3(0) = 0.5d0*dsqrt(-lambda(t,m12,m22)/t)
c$$$      dir3(1) = 0.0d0
c$$$      dir3(2) = 0.0d0
c$$$      dir3(3) = (-t+m12-m22)/(2.d0*dsqrt(-t))
c$$$
c$$$      dir4    = -dir3
c$$$      dir4(0) = -dir4(0)
******

      do k = 1,nph
         iepk = patte(k)
         call getrnd(csi2,2)
         pfl = 1d0
!         if (iepk.eq.3.or.iepk.eq.4) then !Because in this RF outgoing fermions are on the +z axis
         call collinear_sym(pfl,csi2(1),csi2(2),dir3,vers,wverg)
!         else
!            call collinear(pfl,csi2(1),csi2(2),dir4,vers,wverg)
!         endif
         w  = w * wverg
         versarr(k,:) = xap(k)*vers
         phtot             = phtot + versarr(k,:) ! this is now V in the notes
      enddo

      jac = 1.0d0 / (1.0d0 -dot(phtot,phtot)/4.d0+phtot(3))
      tp  = t * jac

      if(tp.ge.0.d0) then
         icut =1
         return
      endif

      versarr = versarr * sqrt(-tp)*0.5d0
      phtot = 0.d0
      do k = 1,nph
         qphp(k,:) = versarr(k,:)
         phtot      = phtot + qphp(k,:)
      enddo

      yjac = yjac * (dsqrt(-tp)/2.d0)**(2*nph) !Coming from wi dwi -> xi dw xi

      ysum = 0.d0
      do k=1,nph
         ysum = ysum +yap(k)
         yjac = yjac * xap(k)
      enddo

      yjac = yjac / (1.d0-ysum)

      jac = jac * yjac
!      print*,'k1tot',phtot
!      print*,xap
      p2(0) = 0.5d0*dsqrt(-lambda(tp,m12,m22)/tp)
      p2(1) = 0.0d0
      p2(2) = 0.0d0
      p2(3) = (-tp+m12-m22)/(2.d0*dsqrt(-tp))


      p1(0) = p2(0)
      p1(1) = 0.0d0
      p1(2) = 0.0d0
      p1(3) = (tp-m22+m12)/(2.d0*dsqrt(-tp))


      mp = m22 +2.d0*dot(p2,phtot) + dot(phtot,phtot)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!FORSE QUI FA CASINO QUANDO FOTONI SUPER COLLINEARI E SOFT????


      return
      end

      SUBROUTINE GET_PHI13(P1BR, P3BP, PHI13)
      IMPLICIT NONE

C     Input / Output (4-vettori P(0:3))
      DOUBLE PRECISION P1BR(0:3), P3BP(0:3)
      DOUBLE PRECISION PHI13

C     Variabili locali
      DOUBLE PRECISION NORM1, NORM3
      DOUBLE PRECISION X1, Y1, Z1, X3, Y3, Z3
      DOUBLE PRECISION COS_TH1, SIN_TH1
      DOUBLE PRECISION COS_PH1, SIN_PH1
      DOUBLE PRECISION X_TMP, Y_TMP
      DOUBLE PRECISION X3_PRIME, Y3_PRIME

C     1. Normalizzazione vettori nello spazio cartesiano (1:3)
      NORM1 = DSQRT(P1BR(1)**2 + P1BR(2)**2 + P1BR(3)**2)
      X1 = P1BR(1) / NORM1
      Y1 = P1BR(2) / NORM1
      Z1 = P1BR(3) / NORM1

      NORM3 = DSQRT(P3BP(1)**2 + P3BP(2)**2 + P3BP(3)**2)
      X3 = P3BP(1) / NORM3
      Y3 = P3BP(2) / NORM3
      Z3 = P3BP(3) / NORM3

C     2. Orientazione di p1br nel sistema globale
      COS_TH1 = DMAX1(-1.0D0, DMIN1(1.0D0, Z1))
      SIN_TH1 = DSQRT(DMAX1(0.0D0, 1.0D0 - COS_TH1**2))

      IF (SIN_TH1 .GT. 1.0D-12) THEN
         COS_PH1 = X1 / SIN_TH1
         SIN_PH1 = Y1 / SIN_TH1
      ELSE
         COS_PH1 = 1.0D0
         SIN_PH1 = 0.0D0
      ENDIF

C     3. Proiezione di p3bp nel sistema di riferimento di p1br
      X_TMP =  X3 * COS_PH1 + Y3 * SIN_PH1
      Y_TMP = -X3 * SIN_PH1 + Y3 * COS_PH1

      X3_PRIME = COS_TH1 * X_TMP - SIN_TH1 * Z3
      Y3_PRIME = Y_TMP

C     4. Estrazione dell'angolo azimutale relativo phi_13
      PHI13 = DATAN2(Y3_PRIME, X3_PRIME)

      RETURN
      END

      SUBROUTINE ROTANG(P1, P3_0, COS_TH13, PH13, THETA, PHI,icut)
      IMPLICIT NONE

C     Input / Output
      DOUBLE PRECISION P1(0:3), P3_0(0:3)
      DOUBLE PRECISION COS_TH13, PH13
      DOUBLE PRECISION THETA, theta1,theta2,PHI, PI

C     Variabili locali
      DOUBLE PRECISION P1_U(3), P3_0_U(3)
      DOUBLE PRECISION NORM1, NORM0
      DOUBLE PRECISION X1, Y1, Z1, X0, Y0, Z0
      DOUBLE PRECISION PHI1
      DOUBLE PRECISION SIN_TH13
      DOUBLE PRECISION SIN_TH1, COS_TH1, SIN_PH1, COS_PH1
      DOUBLE PRECISION SIN_PH13, COS_PH13
      DOUBLE PRECISION XF, YF, ZF
      DOUBLE PRECISION R_XZ, ALPHA, ZF_RATIO, SIN_ZF_RATIO, A
      double precision jac1,jac2
      common/jacph/jac1,jac2
      integer icut


      PI = 4.d0*atan(1.d0)
      icut = 0
C     1. Normalizzazione dei vettori di ingresso
      NORM1 = DSQRT(P1(1)**2 + P1(2)**2 + P1(3)**2)
      P1_U(1) = P1(1) / NORM1
      P1_U(2) = P1(2) / NORM1
      P1_U(3) = P1(3) / NORM1
      X1 = P1_U(1)
      Y1 = P1_U(2)
      Z1 = P1_U(3)

      NORM0 = DSQRT(P3_0(1)**2 + P3_0(2)**2 + P3_0(3)**2)
      P3_0_U(1) = P3_0(1) / NORM0
      P3_0_U(2) = P3_0(2) / NORM0
      P3_0_U(3) = P3_0(3) / NORM0
      X0 = P3_0_U(1)
      Y0 = P3_0_U(2)
      Z0 = P3_0_U(3)
c$$$
c$$$      print*,'x0,z0',x0,z0
c$$$
C     2. Coseno e seno di theta1 e phi1
      COS_TH1 = Z1
      SIN_TH1 = DSQRT( 1.0D0 - COS_TH1**2)

      PHI1 = DATAN2(Y1, X1)
      COS_PH1 = DCOS(PHI1)
      SIN_PH1 = DSIN(PHI1)

C     3. Seno dell'angolo relativo e componenti cartesiane in S0
      SIN_TH13 = DSQRT(1.0D0 - COS_TH13**2)
      COS_PH13 = DCOS(PH13)
      SIN_PH13 = DSIN(PH13)

      ZF = COS_TH1 * COS_TH13 - SIN_TH1 * SIN_TH13 * COS_PH13

      XF = SIN_TH1 * COS_PH1 * COS_TH13
     &   + COS_TH1 * COS_PH1 * SIN_TH13 * COS_PH13
     &   - SIN_PH1 * SIN_TH13 * SIN_PH13

      YF = SIN_TH1 * SIN_PH1 * COS_TH13
     &   + COS_TH1 * SIN_PH1 * SIN_TH13 * COS_PH13
     &   + COS_PH1 * SIN_TH13 * SIN_PH13

C     4. Calcolo di theta (usando DATAN2 anziché DACOS) e di phi
      R_XZ = DSQRT(X0**2 + Z0**2)
      ALPHA = DATAN2(X0, Z0)

      if(r_xz.eq.0.d0) then
         icut=1
         return
      endif

      ZF_RATIO = ZF / R_XZ
      if(abs(ZF/R_XZ).gt.1.d0) then
         icut=1
!         print*,'why'
         return
      endif

      SIN_ZF_RATIO = DSQRT(1.0D0 - ZF_RATIO**2)

      THETA1 = DATAN2(SIN_ZF_RATIO, ZF_RATIO) - ALPHA

      jac1 = dsin(theta1)/(x0*dcos(theta1)+z0*dsin(theta1))

!      print*,'theta',jac1,theta1,x0*dcos(theta1)+z0*dsin(theta1)
      THETA2 = DATAN2(-SIN_ZF_RATIO, ZF_RATIO) - ALPHA

      jac2 = dsin(theta2)/(x0*dcos(theta2)+z0*dsin(theta2))

!      print*,'theta',jac2,theta2,x0*dcos(theta2)+z0*dsin(theta2)

!      if(abs(jac1).le.abs(jac2)) theta=theta1
!      if(abs(jac2).le.abs(jac1)) theta=theta2

      theta = theta1
      A = X0 * DCOS(THETA) + Z0 * DSIN(THETA)
      PHI = DATAN2(A * YF - Y0 * XF, A * XF + Y0 * YF)



c$$$      if(dsin(theta).le.0.d0) then
c$$$         SIN_ZF_RATIO = -DSQRT(1.0D0 - ZF_RATIO**2)
c$$$
c$$$         THETA = DATAN2(SIN_ZF_RATIO, ZF_RATIO) - ALPHA
c$$$
c$$$         A = X0 * DCOS(THETA) + Z0 * DSIN(THETA)
c$$$         PHI = DATAN2(A * YF - Y0 * XF, A * XF + Y0 * YF)
c$$$         print*,'t stheta',dsin(theta)
c$$$      endif
!------------------------------OLD
c$$$      R_XZ = DSQRT(X0**2 + Z0**2)
c$$$      ZF_RATIO = ZF / R_XZ
c$$$      IF (DABS(ZF_RATIO) .GT. 1.D0) THEN
c$$$         ICUT = 1
c$$$         RETURN
c$$$      ENDIF
c$$$
c$$$      SIN_ZF_RATIO = DSQRT(1.0D0 - ZF_RATIO**2)
c$$$      ALPHA = DATAN2(X0, Z0)
c$$$
c$$$C     --- Ramo 1  +SIN_ZF_RATIO ---
c$$$      THETA = DATAN2(SIN_ZF_RATIO, ZF_RATIO) - ALPHA
c$$$
c$$$C     Normalizzazione dell'angolo nell'intervallo [0, 2*PI)
c$$$      DO WHILE (THETA .LT. 0.D0)
c$$$         THETA = THETA + 2.D0 * PI
c$$$      ENDDO
c$$$      DO WHILE (THETA .GE. 2.D0 * PI)
c$$$         THETA = THETA - 2.D0 * PI
c$$$      ENDDO
c$$$
c$$$C     --- Se THETA e' fuori da [0, PI], passa al Ramo Coniugato (-SIN_ZF_RATIO) ---
c$$$      IF (THETA .GT. PI) THEN
c$$$         THETA =- DATAN2(SIN_ZF_RATIO, ZF_RATIO) - ALPHA
c$$$
c$$$         DO WHILE (THETA .LT. 0.D0)
c$$$            THETA = THETA + 2.D0 * PI
c$$$         ENDDO
c$$$         DO WHILE (THETA .GE. 2.D0 * PI)
c$$$            THETA = THETA - 2.D0 * PI
c$$$         ENDDO
c$$$      ENDIF
c$$$
c$$$C     --- Calcolo di A e PHI con il THETA corretto in [0, PI] ---
c$$$      A = X0 * DCOS(THETA) + Z0 * DSIN(THETA)
c$$$      PHI = DATAN2(A * YF - Y0 * XF, A * XF + Y0 * YF)

      RETURN
      END

      SUBROUTINE ROT_Y(P, C, S, P_ROT)
      IMPLICIT NONE
      DOUBLE PRECISION P(0:3), P_ROT(0:3)
      DOUBLE PRECISION C, S

      P_ROT(0) = P(0)
      P_ROT(1) =  P(1) * C + P(3) * S
      P_ROT(2) =  P(2)
      P_ROT(3) = -P(1) * S + P(3) * C

      RETURN
      END

      SUBROUTINE ROT_z(P, C, S, P_ROT)
      IMPLICIT NONE
      DOUBLE PRECISION P(0:3), P_ROT(0:3)
      DOUBLE PRECISION C, S

      P_ROT(0) = P(0)
      P_ROT(1) = P(1) * C + P(2) * S
      P_ROT(2) = -P(1) * S + P(2) *C
      P_ROT(3) = P(3)

      RETURN
      END

      SUBROUTINE ROT_Yv2(P, C, S, P_ROT)
      IMPLICIT NONE
      DOUBLE PRECISION P(0:3), P_ROT(0:3)
      DOUBLE PRECISION C, S
      DOUBLE PRECISION P1_TMP, P3_TMP

      P1_TMP =  P(1) * C + P(3) * S
      P3_TMP = -P(1) * S + P(3) * C

      P_ROT(0) = P(0)
      P_ROT(1) = P1_TMP
      P_ROT(2) = P(2)
      P_ROT(3) = P3_TMP

      RETURN
      END

      SUBROUTINE ROT_Zv2(P, C, S, P_ROT)
      IMPLICIT NONE
      DOUBLE PRECISION P(0:3), P_ROT(0:3)
      DOUBLE PRECISION C, S
      DOUBLE PRECISION P1_TMP, P2_TMP

      P1_TMP =  P(1) * C + P(2) * S
      P2_TMP = -P(1) * S + P(2) * C

      P_ROT(0) = P(0)
      P_ROT(1) = P1_TMP
      P_ROT(2) = P2_TMP
      P_ROT(3) = P(3)

      RETURN
      END

      subroutine sample_t(s, m12, csi, t, wt)
      implicit double precision (a-h, n-z)
      double precision m12,s,csi(2),t,wt
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax


!=======================================================================
! ROUTINE PER IL CAMPIONAMENTO MULTI-CHANNEL DI -t
!
! INPUT:
!   s     : Energia nel centro di massa al quadrato (GeV^2)
!   m12   : Massa dell'elettrone al quadrato m_e^2 (GeV^2)
!   csi   : Vettore di 2 numeri casuali uniformi in (0, 1)
!
! OUTPUT:
!   t     : invariante campionata (t <= 0)
!   wt    : Peso globale Monte Carlo del multi-channel (wt = 1 / ptot)
!=======================================================================

      tlim = s

!     --- Limiti per il canale 1 e tmax fisso ---

      if(thmin.ne.0d0) then
         tmin1 = 0.5d0 * tlim * (1.d0 - dcos(thmin))
         tmax  = 0.5d0 * tlim * (1.d0 - dcos(thmax))
      else
         tmin1 = m12**3/s**2*(egmin)**2/s*4
         tmax  = s
      endif


!     1/t^2 and flat
c$$$      tnorm1  = 2.d0/tmin1 - 1.d0/tmax
c$$$      prob1_1 = (1.d0/tmin1) / tnorm1 !flat below tmin
c$$$      prob2_1 = (1.d0/tmin1 - 1.d0/tmax) / tnorm1 ! 1/t^2 from tmin to tmax
c$$$      prob3_1 = 0.d0            !((tlim - tmax)/tmax**2) / tnorm !!!!! 0 elsewhere
c$$$
c$$$      rn = csi(2)
c$$$      if (rn .lt. prob1_1) then
c$$$         t_abs = tmin1 * rn / prob1_1
c$$$      elseif (rn .lt. prob1_1 + prob2_1) then
c$$$         rnx   = (rn - prob1_1) / prob2_1
c$$$         t_abs = 1.d0 / ( rnx/tmax + (1.d0 - rnx)/tmin1 )
c$$$      else
c$$$         rnx   = (rn - prob1_1 - prob2_1) / prob3_1
c$$$         t_abs = tmax + rnx * (tlim - tmax)
c$$$      endif
c$$$
c$$$      if (t_abs .lt. tmin1) then
c$$$         p1 = 1.d0 / (tnorm1 * tmin1**2)
c$$$      elseif (t_abs .le. tmax) then
c$$$         p1 = 1.d0 / (tnorm1 * t_abs**2)
c$$$      else
c$$$         p1 = 1.d0 / (tnorm1 * tmax**2)
c$$$      endif
c$$$
c$$$      wt   = 1.d0 / p1
c$$$      t    = -t_abs
c$$$      return

!     As 1/t
c$$$
c$$$      tnorm1  = 1.d0 + log(tmax / tmin1)
c$$$      prob1_1 = 1.d0 / tnorm1   ! flat below tmin1 (value = 1/tmin1)
c$$$      prob2_1 = log(tmax / tmin1) / tnorm1 ! 1/t from tmin1 to tmax
c$$$      prob3_1 = 0.d0            ! 0 elsewhere
c$$$
c$$$!      print*,'prob',prob2_1
c$$$      rn = csi(2)
c$$$      if (rn .lt. prob1_1) then
c$$$         t_abs = tmin1 * rn / prob1_1
c$$$      elseif (rn .lt. prob1_1 + prob2_1) then
c$$$         rnx   = (rn - prob1_1) / prob2_1
c$$$         t_abs = tmin1 * (tmax / tmin1)**rnx
c$$$      else
c$$$         rnx   = (rn - prob1_1 - prob2_1) / prob3_1
c$$$         t_abs = tmax + rnx * (tlim - tmax)
c$$$      endif
c$$$
c$$$!      print*,'t',t_abs
c$$$      if (t_abs .lt. tmin1) then
c$$$         p1 = 1.d0 / (tnorm1 * tmin1)
c$$$      elseif (t_abs .le. tmax) then
c$$$         p1 = 1.d0 / (tnorm1 * t_abs)
c$$$      else
c$$$         p1 = 1.d0 / (tnorm1 * tmax)
c$$$      endif
c$$$
c$$$      wt   = 1.d0 / p1
c$$$      t    = -t_abs
c$$$      return
!else

!     Normalizzazioni dei singoli canali
      norm1 = 2.d0 * sqrt(s)    ! Integrale Canale 1 (1/sqrt(t) da 0 a s)
      norm2 = 2.d0 / tmin1 - 1.d0 / tmax ! Integrale Canale 2 (1/t^2 + flat)

      alpha1 = 1d0
      alpha2 = 1.d0-alpha1


!      print*,'alpha1',alpha1,alpha2
!-----------------------------------------------------------------------
! 1. SELEZIONE DEL CANALE ED ESTRAZIONE DI t_abs
!-----------------------------------------------------------------------
      rn_chan = csi(1)   ! Numero casuale per scegliere il canale
      rn      = csi(2)   ! Numero casuale per campionare la variabile

      if (rn_chan .lt. alpha1) then
         ! --- CANALE 1: 1/sqrt(t) tra 0 e s ---
         t_abs = s * rn**2

      else
         ! --- CANALE 2: 1/t^2 tra tmin1 e tmax (piatto sotto tmin1) ---
         prob1_2 = (1.d0 / tmin1) / norm2
         prob2_2 = (1.d0 / tmin1 - 1.d0 / tmax) / norm2

         if (rn .lt. prob1_2) then
            t_abs = tmin1 * rn / prob1_2
         else
            rnx   = (rn - prob1_2) / prob2_2
            t_abs = 1.d0 / ( rnx / tmax + (1.d0 - rnx) / tmin1 )
         endif
      endif

!-----------------------------------------------------------------------
! 2. CALCOLO DELLA DENSITÀ DI PROBABILITÀ TOTALE p(t_abs)
!-----------------------------------------------------------------------
! Densità di probabilità del Canale 1 (1/sqrt(t))
      if (t_abs .le. s .and. t_abs .gt. 0.d0) then
         p_ch1 = 1.d0 / (norm1 * sqrt(t_abs))
      else
         p_ch1 = 0.d0
      endif

! Densità di probabilità del Canale 2 (1/t^2 + flat)
      if (t_abs .lt. tmin1) then
         p_ch2 = 1.d0 / (norm2 * tmin1**2)
      elseif (t_abs .le. tmax) then
         p_ch2 = 1.d0 / (norm2 * t_abs**2)
      else
         p_ch2 = 0.d0
      endif

! Densità di probabilità multicanale totale
      p_tot = alpha1 * p_ch1 + alpha2 * p_ch2

!-----------------------------------------------------------------------
! 3. PESO DELL'EVENTO E ASSEGNAZIONE DI t
!-----------------------------------------------------------------------
      wt = 1.d0 / p_tot
      t  = -t_abs

      return
      end

      subroutine sample_u(umax, eps, r, u, w_u)
      implicit none
      double precision umax, eps, r, u, w_u
      double precision I_tot, x

      I_tot = 1.d0 + dlog(umax / eps) ! 1 is the integral of the flat area
      x     = r * I_tot

      if (x .lt. 1.d0) then
         u = x * eps
         w_u = I_tot * eps
      else
         u = eps * dexp(x - 1.d0)
         w_u = I_tot * u
      endif

      return
      end

      subroutine gen_alphabeta(deltas, eps, alpha, beta, w_spec, icut)
!     ==================================================================
!     Generazione di alpha e beta stile BHLUMI (MLTIBR):
!     1. X = exp(R) garantisce la distribuzione pura 1/X per l'energia (alpha+beta)
!     2. T controlla l'emissione collineare nel cono del fascio 1 (T>1) o 2 (T<=1)
!     ==================================================================
      implicit none
      double precision deltas, eps, alpha, beta, w_spec
      double precision csi(2), R, T, X, Ls, DELL
      double precision y, z, u, v, denom
      integer icut

      denom = 1.d0 - deltas**2

      ! Scala logaritmica del taglio infrarosso eps e della massa Ls = ln(Q^2/m_e^2)
      DELL = dlog(eps)               ! DELL < 0
      Ls   = dlog(1.d0 / deltas)      ! Ls > 0

      call getrnd(csi, 2)

      ! 1. Estrazione della scala di energia logaritmica X = max(y, z) in [eps, 1]
      R = DELL * csi(1)
      X = dexp(R)

      ! 2. Parametro angolare T in [0, 2] per la suddivisione collineare
      T = 2.d0 * csi(2)

      ! 3. Assegnazione di y e z in base al cono di emissione
      if (T .gt. 1.d0) then
         ! Cono 1 (lungo il fascio 1): y domina, z e' soppresso
         y = X
         z = X * dexp(-(T - 1.d0) * Ls)
      else
         ! Cono 2 (lungo il fascio 2): z domina, y e' soppresso
         z = X
         y = X * dexp(-T * Ls)
      endif

      ! 4. Mappatura su u e v e conversione in Sudakov nude (alpha, beta)
      u = y
      v = z

      alpha = (u - deltas * v) / denom
      beta  = (v - deltas * u) / denom

      ! 5. Controllo di ammissibilita nello spazio delle fasi
      if (alpha .le. 0.d0 .or. alpha .gt. 1.d0 .or.
     &    beta  .le. 0.d0 .or. beta  .gt. 1.d0) then
         icut = 1
      endif

      ! 6. Peso analitico dell'evento (Volume di generazione / Jacobiano)
      !    Vol_R_T = 2 * ln(1/eps)
      !    d(y, z) = Ls * y * z * dR * dT
      w_spec = (2.d0 * (-DELL) * Ls * y * z) / denom

      return
      end

      subroutine boost_x(gamma, gbeta, P, Pout)
      implicit double precision (a-h, o-z)
      dimension P(0:3), Pout(0:3)

      e_in  = P(0)
      px_in = P(1)

      Pout(0) = gamma * e_in + gbeta * px_in
      Pout(1) = gbeta * e_in + gamma * px_in
      Pout(2) = P(2)
      Pout(3) = P(3)

      return
      end

*************************
*********************************************************


      subroutine getrotmatrix(p1,p2)
! from http://math.stackexchange.com/questions/180418/calculate-rotation-matrix-to-align-vector-a-to-vector-b-in-3d
! and https://en.wikipedia.org/wiki/Rodrigues%27_rotation_formula
      implicit double precision (a-h,o-z)
      double precision p1(0:3),p2(0:3),r(3,3),r2(3,3),r1(3,3)
      double precision pv(0:3),un1(0:3),un2(0:3),k(0:3)

      double precision idm(3,3)

      common/storedrotmatrices/idm,r,pv,c,s,k,ifirst
      data ifirst /0/

      if (ifirst.eq.0) then
         idm      = 0.d0
         idm(1,1) = 1.d0
         idm(2,2) = 1.d0
         idm(3,3) = 1.d0
         ifirst   = 1
      endif

      un1(0)   = 1.d0
      un2(0)   = 1.d0
      un1(1:3) = p1(1:3)/sqrt(tridot(p1,p1))
      un2(1:3) = p2(1:3)/sqrt(tridot(p2,p2))

      call vecprod(un1,un2,pv)

      s = sqrt(tridot(pv,pv))
      c = tridot(un1,un2)

      k = pv/sqrt(tridot(pv,pv))

      return
c$$$      r(1,1) =  0.d0
c$$$      r(1,2) = -pv(3)
c$$$      r(1,3) =  pv(2)
c$$$      r(2,1) =  pv(3)
c$$$      r(2,2) =  0.d0
c$$$      r(2,3) = -pv(1)
c$$$      r(3,1) = -pv(2)
c$$$      r(3,2) =  pv(1)
c$$$      r(3,3) =  0.d0
c$$$
c$$$c      r2 = matmul(r,r)
c$$$c      r1 = r
c$$$
c$$$      r = idm + r + matmul(r,r) * (1.d0-c)/s/s
c$$$      return
      end

ccc
      subroutine rotatevec(pin)
      implicit double precision (a-h,o-z)
      double precision pin(0:3),pout(0:3),r(3,3),k(0:3)
      double precision idm(3,3),ptmp(0:3),pv(0:3),ptmp2(0:3)
      common/storedrotmatrices/idm,r,pv,c,s,k,ifirst

      call vecprod(k,pin,ptmp2)

      ptmp(0)   =   pin(0)
      ptmp(1:3) =   pin(1:3)*c
     .            + ptmp2(1:3)*s
     .            + tridot(k,pin)*(1.d0-c)*k(1:3)

      pin = ptmp
      return

c$$$      print*,''
c$$$      print*,ptmp
c$$$
c$$$      ptmp = pin
c$$$      pout(0) = ptmp(0)
c$$$      pout(1:3) = matmul(r,ptmp(1:3))
c$$$      pin = pout
c$$$      print*,pin
c$$$      return
      end

ccc
      subroutine vecprod(p1,p2,p3)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3),p3(0:3)
      p3(0) =  p1(0)+p2(0)
      p3(1) =  p1(2)*p2(3) - p1(3)*p2(2)
      p3(2) = -p1(1)*p2(3) + p1(3)*p2(1)
      p3(3) =  p1(1)*p2(2) - p1(2)*p2(1)
      return
      end

c     product of cascade propagators for ONE ordering.
c     kk(:,1) first generated = innermost (hard vertex side)
c     ... kk(:,n) last generated = outermost (next to p)
      subroutine ordprod(p,me2,n,kk,res)
      implicit none
      integer n,m
      real*8 p(0:3),me2,kk(0:3,*),res
      real*8 dot
      external dot
      real*8 K(0:3),D
      integer mu
      res = 1.d0
      do mu=0,3
         K(mu) = 0.d0
      enddo
      do m=1,n
         do mu=0,3
            K(mu) = K(mu)+kk(mu,n-m+1)
         enddo
         D   = 2.d0*dot(p,K)+dot(K,K)
         res = res/D
      enddo
      end

c     sum over ALL orderings of the product of cascade propagators
c     f(T) = (1/D(T)) * sum_{k in T} f(T\k),  f(empty)=1
      subroutine ordsum(p,me2,n,kk,res)
      implicit none
      integer n
      real*8 p(0:3),me2,kk(0:3,*),res
      real*8 dot
      external dot
      integer nmax
      parameter (nmax=8)
      real*8 f(0:2**nmax-1),K(0:3),D,s
      integer mask,j,mu
      if (n.eq.0) then
         res = 1.d0
         return
      endif
      f(0) = 1.d0
      do mask=1,2**n-1
         do mu=0,3
            K(mu) = 0.d0
         enddo
         s = 0.d0
         do j=1,n
            if (btest(mask,j-1)) then
               do mu=0,3
                  K(mu) = K(mu)+kk(mu,j)
               enddo
               s = s+f(mask-2**(j-1))
            endif
         enddo
         D = 2.d0*dot(p,K)+dot(K,K)
         f(mask) = s/D
      enddo
      res = f(2**n-1)
      end

**************************************************************************
**************************************************************************
      subroutine sampleq2(q2max,q2min,ro,sqs,alam,m,q2,w)
      implicit double precision (a-h,m,o-z)
      double precision csi(1)
      common/samplingq2cmn/an1,an2
      double precision prob_q2(20)
      common/q2samplingprobabilities/prob_q2

      p1 = prob_q2(1)
      p2 = prob_q2(2)

** genero il primo canale come sqrt(1-a/q2)/q2
      a    = 4.d0*m*m
      an1  = -2.d0*sqrt(1.d0-a/q2max) + log(q2max) + 2d0*log(1.d0
     .     + sqrt(1.d0-a/q2max))
      an1  = an1 +2.d0*sqrt(1.d0-a/q2min) - log(q2min)
     .     - 2d0*log(1.d0 + sqrt(1.d0-a/q2min))
      an1w = log(q2max/q2min)

      an2 = log((ro-q2min)/ (ro-q2max) )

      pa = an1*p1/(an1 * p1 + an2*p2)
      pb = 1.d0 - pa

      call getrnd(csi,1)
      if (csi(1).lt.pa) then
         irig = 1
         do while (irig.eq.1)
            call getrnd(csi,1)
            q2 = q2min*exp(an1w*csi(1))
            call getrnd(csi,1)
            sqr = sqrt(1.d0-a/q2)
            if (csi(1).lt.sqr) irig = 0
         enddo
      else
         call getrnd(csi,1)
         q2  = ro + (q2min - ro)*exp(-an2*csi(1))
         sqr = sqrt(1.d0-a/q2)
      endif

      w   = 1.d0/(1.d0/an1*pa*sqr/q2 + 1.d0/an2*pb/(ro-q2))
      return
      end

***************************************************************************
      subroutine get_egammasoft(egmin,egmax,eg,w)
! From Hto4l
      implicit double precision (a-h,o-z)
      double precision rnd(1)

      call getrnd(rnd,1)
!**     as 1/E for egmin < E < egmax
!**   and (depending on the comments with !)
!**    1)   as 1/sqrt(E) + a in 0 < E < Egmin (a to make it continue)
!** or 2)   as 1/egmin in 0 < E < Egmin
      a     = 1.d0/egmin    ! 2)
!     .  - 1.d0/sqrt(egmin) ! 1)

      an0   = a*egmin       ! 2)
!     .  + 2.d0*sqrt(egmin) ! 1)

      anir  = log(egmax/egmin)
      antot = an0 + anir

      csiN = rnd(1) * antot
      if (csiN.le.an0) then
!         x = (-1.d0 + sqrt(1.d0+a*csiN))/a ! 1)
!         eg = x*x                          ! 1)
!         w = antot/(1.d0/x+a)              ! 1)
         eg = csiN/a                        ! 2)
         w  = antot/a                       ! 2)
      else
         eg  = egmin * exp(csiN-an0)
         w   = antot*eg
      endif
      return
      end

**************************************************************************
      subroutine gen_zyx(nph, eps, y, x, wy, icut)
      implicit double precision (a-h, o-z)
      implicit integer (i-n)

      dimension y(nph), x(nph)
      dimension z(nph), exp_z(nph), xexp(0:nph)
      dimension csi(nph+1),u_chan(1)
      logical inside


      alr_frac = 0.5d0
      flt_frac = 0.5d0

      icut = 0
      epsl = eps

      xm = dlog(1.d0 / epsl)

      call getrnd(u_chan, 1)

      if (u_chan(1) .lt. alr_frac) then
        ! ALR / Softmax channel
        call getrnd(csi, nph)
        esum = 1.d0
        do i = 1, nph
          z(i) = (2.d0 * csi(i) - 1.d0) * xm
          exp_z(i) = dexp(z(i))
          esum = esum + exp_z(i)
        enddo

        do i = 1, nph
          y(i) = exp_z(i) / esum
        enddo
        y0 = 1.d0 / esum

      else
        ! Flat simplex channel via exp variables
        call getrnd(csi, nph + 1)
        xsum = 0.d0
        do k = 0, nph
          u = dmax1(csi(k+1), 1.d-30)
          xexp(k) = -dlog(u)
          xsum = xsum + xexp(k)
        enddo

        do i = 1, nph
          y(i) = xexp(i) / xsum
        enddo
        y0 = xexp(0) / xsum

      endif

      do i = 1, nph
        x(i) = y(i) / y0
      enddo

c 1. Flat density = n!
      fn = 1.d0
      do i = 1, nph
        fn = fn * dble(i)
      enddo
      g_flat = fn

c 2. ALR density
      inside = .true.
      do i = 1, nph
        rat = x(i) ! usa direttamente x_i per verificare l'appartenenza alla box
        if (rat .lt. dexp(-xm) .or. rat .gt. dexp(xm)) then
          inside = .false.
          goto 10
        endif
      enddo

 10   continue

      if (inside) then
        g_alr = 1.d0 / ((2.d0 * xm)**nph)
        g_alr = g_alr / y0
        do i = 1, nph
          g_alr = g_alr / y(i)
        enddo
      else
        g_alr = 0.d0
      endif

      g_tot = alr_frac * g_alr + flt_frac * g_flat

      if (g_tot .gt. 0.d0) then
        wy = 1.d0 / g_tot
      else
        icut = 1
        wy = 0.d0
      endif

      return
      end

      subroutine nwrh(x_root,c_bound,lim_val,x0,z0,sum_a_b,
     >                diff_a_b,csi,w,igen)
      implicit none
      real*16 lim_val,c_bound,csi(2),w,x0,z0,sum_a_b,diff_a_b
      real*16 p_a1,p_a2,p_a3,p1,p2,p3,n_1,n_2,n_3,sum,x_root
      real*16 a_phys,b_phys,omega,sqrt_d2_x2,df_val,denom_prop
      integer igen,info

!      print*,'sumdiff',sum_a_b,diff_a_b
      call init_normalization(-c_bound, lim_val, x0, z0, sum_a_b,
     &                        diff_a_b, c_bound, p_a1, n_1)
      call init_normalization(lim_val, c_bound, x0, z0, sum_a_b,
     &                        diff_a_b, c_bound, p_a2, n_2)

      if(igen.eq.1) then
         sum = abs(n_1) + abs(n_2)
         p1  = abs(n_1) / sum
         p2  = abs(n_2) / sum
         a_phys = 0.5q0 * (sum_a_b + diff_a_b)
         b_phys = 0.5q0 * (sum_a_b - diff_a_b)
         if(csi(1).le.p1) then
            print*,'1'
            call solve_newton(csi(2),-c_bound,lim_val,x0,z0,
     >           sum_a_b,diff_a_b, c_bound, p_a1, n_1,
     >           x_root,w,info)
            w = w*abs(n_1)
         else
            print*,'2'
            call solve_newton(csi(2),lim_val,c_bound,x0,z0,
     >           sum_a_b,diff_a_b, c_bound, p_a2, n_2,
     >           x_root,w,info)
            w = w *abs(n_2)
         endif
         print*,'w',w,abs(n_1),abs(n_2)
         w = w/(abs(n_1)+abs(n_2))
         print*,'w',w
      else
         a_phys =  0.5q0 * (sum_a_b + diff_a_b)
         b_phys =  0.5q0 * (sum_a_b - diff_a_b)

         sqrt_d2_x2 = sqrt(c_bound**2 - x_root**2)

         denom_prop = a_phys + b_phys * x_root
         df_val = (-x0 * x_root + z0 * sqrt_d2_x2) /
     &            (denom_prop * sqrt_d2_x2)
!         print*,'denom',x_root,-x0 * x_root + z0 * sqrt_d2_x2

!         print*,'fval',df_val,n_1,n_2,x_root,lim_val
         if(x_root.le.lim_val) then
            w = abs(df_val)/(abs(n_1)+abs(n_2))
         else
            w = abs(df_val)/(abs(n_1)+abs(n_2))
         endif
      endif
!      print*,'peso',w,igen
      return
      end

c=======================================================================
      subroutine eval_f_and_df(x, a_bound, b_bound, x0, z0, sum_a_b,
     &                         diff_a_b, d_bound, u_rand, n_ab, p_a,
     &                         f_val, df_val)
      implicit none
      real*16 x, a_bound, b_bound, x0, z0, sum_a_b, diff_a_b
      real*16 d_bound, u_rand, n_ab, p_a, f_val, df_val
      real*16 a_phys, b_phys, rad_term, sqrt_x, denom_x
      real*16 arg_log2, num_x, p_x, omega
      real*16 sqrt_d2_x2,t_x,term_log_x,term_asin_x,term_atan_x,sp,sm
      a_phys   = 0.5q0 * (sum_a_b + diff_a_b)
      b_phys   = 0.5q0 * (sum_a_b - diff_a_b)
      rad_term = sqrt(abs((b_phys * d_bound)**2 - a_phys**2))

      sp     = 0.5q0 * (sum_a_b * (1.q0 + d_bound)
     &     + diff_a_b * (1.q0 - d_bound))
      sm     = 0.5q0 * (sum_a_b * (1.q0 - d_bound)
     &     + diff_a_b * (1.q0 + d_bound))
      omega  = sqrt(abs(sp * sm))

      sqrt_x   = sqrt(d_bound**2 - x**2)
      denom_x  = a_phys + b_phys * x

c --- 1. derivata f'(x) = g(x)
      df_val   = (-x0 * x + z0 * sqrt_x) / (denom_x * sqrt_x)
c     --- 2. primitiva P(x)

      sqrt_d2_x2  = sqrt(max(0.q0, d_bound**2 - x**2))
      t_x         = x / (d_bound + sqrt_d2_x2)
      denom_x     = 0.5q0 * (sp * (d_bound + x)
     &     + sm * (d_bound - x)) / d_bound

      term_log_x  = (z0 / b_phys) * log(abs(denom_x))
      term_asin_x = -(x0 / b_phys) * asin(x / d_bound)
      term_atan_x = (2.q0 * a_phys * x0 / (b_phys * omega)) *
     &     atan((a_phys * t_x + b_phys * d_bound) / omega)
      p_x         = term_log_x + term_asin_x + term_atan_x

c --- 3. residuo f(x) = P(x) - P(a) - u * N_ab
      f_val    = (p_x - p_a) - u_rand * n_ab
!      print*,'ppp',(p_x - p_a),u_rand * n_ab
      return
      end

c=======================================================================

      subroutine init_normalization(a_bound, b_bound, x0, z0, sum_a_b,
     &                         diff_a_b, d_bound, p_a, n_ab)
      implicit none
      real*16 a_bound, b_bound, x0, z0, sum_a_b, diff_a_b
      real*16 d_bound, p_a, p_b, n_ab
      real*16 a_phys, b_phys, sp, sm, omega
      real*16 sqrt_d2_a2, sqrt_d2_b2, t_a, t_b
      real*16 denom_a, denom_b
      real*16 term_log_a, term_asin_a, term_atan_a
      real*16 term_log_b, term_asin_b, term_atan_b

c --- Ricostruzione algebricamente stabile di A, B e di S+ = A+BD, S- = A-BD
      a_phys = 0.5q0 * (sum_a_b + diff_a_b)
      b_phys = 0.5q0 * (sum_a_b - diff_a_b)

      sp     = 0.5q0 * (sum_a_b * (1.q0 + d_bound)
     &                + diff_a_b * (1.q0 - d_bound))
      sm     = 0.5q0 * (sum_a_b * (1.q0 - d_bound)
     &                + diff_a_b * (1.q0 + d_bound))
      omega  = sqrt(abs(sp * sm))

c --- 1. Primitiva in x = a_bound
      sqrt_d2_a2  = sqrt(max(0.q0, d_bound**2 - a_bound**2))
      t_a         = a_bound / (d_bound + sqrt_d2_a2)
      denom_a     = 0.5q0 * (sp * (d_bound + a_bound)
     &                     + sm * (d_bound - a_bound)) / d_bound

      term_log_a  = (z0 / b_phys) * log(abs(denom_a))
      term_asin_a = -(x0 / b_phys) * asin(a_bound / d_bound)
      term_atan_a = (2.q0 * a_phys * x0 / (b_phys * omega)) *
     &              atan((a_phys * t_a + b_phys * d_bound) / omega)
      p_a         = term_log_a + term_asin_a + term_atan_a

c --- 2. Primitiva in x = b_bound
      sqrt_d2_b2  = sqrt(max(0.q0, d_bound**2 - b_bound**2))
      t_b         = b_bound / (d_bound + sqrt_d2_b2)
      denom_b     = 0.5q0 * (sp * (d_bound + b_bound)
     &                     + sm * (d_bound - b_bound)) / d_bound

      term_log_b  = (z0 / b_phys) * log(abs(denom_b))
      term_asin_b = -(x0 / b_phys) * asin(b_bound / d_bound)
      term_atan_b = (2.q0 * a_phys * x0 / (b_phys * omega)) *
     &              atan((a_phys * t_b + b_phys * d_bound) / omega)
      p_b         = term_log_b + term_asin_b + term_atan_b

c --- Integrale definito del sotto-intervallo: N_ab = P(b) - P(a)
      n_ab        = p_b - p_a

      return
      end

c=======================================================================
c Solutore Newton-Raphson in Quadrupla Precisione
c=======================================================================
      subroutine solve_newton(u_rand, a_bound, b_bound, x0, z0, sum_a_b,
     &     diff_a_b, d_bound, p_a, n_ab, x_root,
     &     weight, info)
      implicit none
      real*16 u_rand, a_bound, b_bound, x0, z0, sum_a_b, diff_a_b
      real*16 d_bound, p_a, n_ab, x_root, weight
      integer info
      integer iter, max_iter
      parameter (max_iter = 200)
      real*16 tol, x_curr, x_next, f_val, df_val, dx, dxold
      real*16 x_low, x_high,fl, fh, dfl, dfh
      logical conv
      parameter (tol = 1.q-17)

!      print*,'nab',n_ab,u_rand

c     --- Valutazione agli estremi (come fl, fh in rtsafe)
      call eval_f_and_df(a_bound, a_bound, b_bound, x0, z0, sum_a_b,
     &     diff_a_b, d_bound, u_rand, n_ab, p_a, fl, dfl)
      call eval_f_and_df(b_bound, a_bound, b_bound, x0, z0, sum_a_b,
     &     diff_a_b, d_bound, u_rand, n_ab, p_a, fh, dfh)

c$$$      if ((fl .gt. 0.q0 .and. fh .gt. 0.q0) .or.
c$$$     &    (fl .lt. 0.q0 .and. fh .lt. 0.q0)) then
c$$$         print*,'root must be bracketed in solve_newton'
c$$$         x_root = 0.5q0 * (a_bound + b_bound)
c$$$         weight = 0.q0
c$$$         return
c$$$      endif

c     --- Valutazione iniziale al punto medio
      x_curr = 0.5q0 * (a_bound + b_bound)

      call eval_f_and_df(x_curr, a_bound, b_bound, x0, z0, sum_a_b,
     &     diff_a_b, d_bound, u_rand, n_ab, p_a,
     &     f_val, df_val)

c     --- Orientamento: f(x_low) < 0 < f(x_high). Essendo f monotona,
c     --- il segno di df (positivo o negativo) fissa il verso.
      if (df_val .ge. 0.q0) then
         x_low  = a_bound
         x_high = b_bound
      else
         x_low  = b_bound
         x_high = a_bound
      endif

      dxold  = abs(b_bound - a_bound)
      dx     = dxold
      info   = 1
      conv   = .false.

      do iter = 1, max_iter
c        --- Bisezione se Newton esce dal bracket o non decresce
c        --- abbastanza in fretta
         if ((((x_curr-x_high)*df_val - f_val) *
     &        ((x_curr-x_low )*df_val - f_val) .gt. 0.q0) .or.
     &        (abs(2.q0*f_val) .gt. abs(dxold*df_val))) then
            dxold  = dx
            dx     = 0.5q0 * (x_high - x_low)
            x_next = x_low + dx
            if (abs(x_low - x_next) .lt. tol) conv = .true.
         else
c        --- Passo di Newton accettabile
            dxold  = dx
            dx     = f_val / df_val
            x_next = x_curr - dx
            if (abs(x_curr - x_next) .lt. tol) conv = .true.
         endif
         if (abs(dx) .lt. tol) conv = .true.

         x_curr = x_next
         call eval_f_and_df(x_curr, a_bound, b_bound, x0, z0,
     &        sum_a_b, diff_a_b, d_bound, u_rand,
     &        n_ab, p_a, f_val, df_val)

         print*,'x',x_curr,f_val,df_val
         if (conv) then
            x_root = x_curr
            weight = df_val / n_ab
            info   = 0
            print*,'zero',x0,z0,a_bound,b_bound,d_bound,fl,fh
            print*,'val f',f_val
!            if (abs(f_val) .ge. 1.q0) stop
            return
         endif

c        --- Aggiorna il bracket (xl: f<0, xh: f>0)
         if (f_val .lt. 0.q0) then
            x_low  = x_curr
         else
            x_high = x_curr
         endif
      enddo

      x_root = x_curr
      weight = df_val / n_ab
      return
      end

**************************************************************************
***************************************************************************
**********************************************************
      subroutine handregulator(ng,p1,p2,p3,p4,qph,den)
      implicit double precision (a-h,m,o-z)

      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      dimension qph(ng,0:3),q1(0:3),q2(0:3),q3(0:3)
      dimension p12(0:3),p34(0:3),pz1(0:3),pz2(0:3)

      dimension p14(0:3),p23(0:3),pz12(0:3),pz34(0:3)
      dimension pz14(0:3),pz23(0:3)

      dimension p12q1(0:3),p12q2(0:3)
      dimension p12q1q2(0:3)
      dimension p34q1(0:3),p34q2(0:3)
      dimension p34q1q2(0:3)
      dimension coll1(ng),coll2(ng),coll3(ng),coll4(ng)
      dimension collt(4,ng)
      dimension pt(0:3,4)
      integer   pow4(0:ng)
      integer   pow2(0:ng)

      common/cthcommon/cthc

      pow2(0) = 1
      do k = 1,ng
         pow2(k)    = pow2(k-1)*2
         collt(1,k) = 1.d0/dot(p1,qph(k,:))! * p1(0)*qph(0,k)
         collt(2,k) = 1.d0/dot(p2,qph(k,:))! * p2(0)*qph(0,k)
         collt(3,k) = 1.d0/dot(p3,qph(k,:))! * p3(0)*qph(0,k)
         collt(4,k) = 1.d0/dot(p4,qph(k,:))! * p4(0)*qph(0,k)
      enddo

* OPTIMIZED
      p12 = p1+p2
c      p34 = p3+p4 ! not needed here
      den = 0.d0
      do j = 0,2**ng-1
         pz12 = p12
c         pz34 = p34 ! not needed here
         prod = 1.d0
         do k = 1,ng
            iz = mod(j,pow2(k)) / pow2(k-1) + 1
            if (iz.eq.1) then
c               pz12  = pz12 + qph(k,:)
               pz12  = pz12 - qph(k,:) ! here I need the -...
               prod  = prod * (collt(1,k)+collt(2,k))
            else
c               pz34  = pz34 + qph(k,:) ! not needed here
               prod = prod * (collt(3,k)+collt(4,k))
            endif
         enddo
c     prod = prod*bw(dot(pz12,pz12))*bw(dot(pz34,pz34)) ! to be modified for bhabha
cc         prod = prod * fakeBW(dot(pz12,pz12))
cc         prod = prod * sdif(dot(pz12,pz12),cthc)
cc         prod = prod * spezzasdif(dot(pz12,pz12))
         den  = den + prod
      enddo

      return

      end

      subroutine CHN_1g_ISR(p1,p2,p3,m3,p4,m4,qph,
     . w,norm,phsp,icut,sampling,angdip,igen)
***************************************************************************
      !! m_34^2 sampled as 1/[(m_34^2 - M^2)^2 + (G*M)^2]
      !! cos_1 of the photon q is sampled as 1/(1-b^2 cos^2)
      implicit none
      real*8 p1,p2,p3,p4,m3,m4,qph
      integer icut,igen
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(40,0:3)
      real*8 q
      dimension q(0:3)
      real*8 w,phsp
      real*8 M,G,Q2_34_min,Q2_34_max,Q2_34,norm_34,w_34
      character*2 sampling,angdip
      real*8 beta_e
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi

      real*8 w_smpl,norm,w_flat
      real*8 cmin,cmax
      common/coseni/cmax,cmin

      real*8 cos_q,w_cos_q,norm_cos_q
      real*8 phi_q,w_phi_q

      real*8 csi(3),xi(1)
      external getrnd
      real*8 dot
      external dot

      real*8 Q34,m34,s
      dimension Q34(0:3)


      real*8 phsp_2_34_q
      real*8 phi3,w_phi3,cos3,cos3_min,cos3_max,phsp_2_3_4
      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
!! parameters of rho resonance
      M = 0.77456d0
      G = 0.14832d0

      !! initialisation of weights and norms
      w= 1d0
      w_smpl = 1d0
      norm = 1d0
      w_flat = 1d0
      phsp = 1d0

      if(igen.eq.0) then
         q(0:3) = qph(1,0:3)
         Q2_34 = dot(p3+p4,p3+p4)
         Q34= p3+p4
         cos_q = qph(1,3)/qph(1,0)

      endif

      s = dot(p1+p2,p1+p2)
      Q2_34_min = (m3+m4)**2
      Q2_34_max = s-2d0*sqrt(s)*egmin

      if(sampling.eq.'BW') then
         call sampling_BW_resonances(M,G,Q2_34_min,Q2_34_max,Q2_34,
     >        w_34,norm_34,igen)
      elseif(sampling.eq.'CO') then
         call sampling_energy_mxx(Q2_34_min,Q2_34_max,Q2_34,w_34,
     >    norm_34,igen)
      else if(sampling.eq.'SC') then
         call sampling_prop(s,Q2_34_min,Q2_34_max,Q2_34,w_34,
     >    norm_34,igen)
      else if(sampling.eq.'FL') then
         if(igen.eq.1) then
            call getrnd(xi,1)
            Q2_34 = Q2_34_min + xi(1)*(Q2_34_max-Q2_34_min)
         endif

         w_34=1.d0
         norm_34=1.d0

         w_flat = w_flat*(Q2_34_max-Q2_34_min)
      endif

      w_smpl = w_smpl * w_34
      norm   = norm * norm_34

      beta_e = sqrt(1d0-ame**2/p1(0)**2)

      if(angdip.eq.'co') then
         call sampling_cos_collsq(beta_e,1d0,-1d0,1d0,
     .        cos_q,w_cos_q,norm_cos_q,igen)

      else if(angdip.eq.'fl') then
         if(igen.eq.1) then
            call getrnd(xi,1)
            cos_q = -1.d0 + 2.d0*xi(1)
         endif
         w_cos_q = 1.d0
         norm_cos_q = 1.d0
         w_flat  = w_flat *  2.d0

      endif

      w_smpl = w_smpl * w_cos_q
      norm = norm*norm_cos_q
      w=w*w_smpl

      if(igen.eq.1) then
         call getrnd(csi,3)

         call getphi(csi(1),phi_q,w_phi_q)
         w_flat = w_flat * w_phi_q

         m34 = sqrt(Q2_34)
         call dLips_2(p1+p2,cos_q,phi_q,q,0d0,Q34,m34,phsp_2_34_q,icut)

         call getphi(csi(2),phi3,w_phi3)
         w_flat = w_flat * w_phi3

         cos3_min = -1d0
         cos3_max = 1d0
         cos3 = cos3_min + (cos3_max - cos3_min)*csi(3)
         w_flat = w_flat *(cos3_max-cos3_min)

         call dLips_2(Q34,cos3,phi3,p3,m3,p4,m4,phsp_2_3_4,icut)

         phsp = phsp * phsp_2_34_q * phsp_2_3_4
         phsp = phsp * (2d0*pi)**7
         phsp = phsp*w_flat
         qph(1,0:3)=q(0:3)
      endif
         if(icut.ne.0) then
         phsp=0d0
      endif
      return
      end

      subroutine CHN_1g_BW_ISR(p1,p2,p3,m3,p4,m4,qph,w,
     . norm,phsp,icut,igen)
***************************************************************************
      !! m_34^2 sampled as 1/[(m_34^2 - M^2)^2 + (G*M)^2]
      !! cos_1 of the photon q is sampled as FLAT
      implicit none
      real*8 p1,p2,p3,p4,m3,m4,q
      integer icut,igen
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      real*8 qph
      dimension qph(40,0:3)
      real*8 w,phsp
      real*8 M,G,Q2_34_min,Q2_34_max,Q2_34,norm_34,w_34

      real*8 beta_e
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi

      real*8 w_smpl,norm,w_flat
      real*8 cmin,cmax
      common/coseni/cmax,cmin

      real*8 cos_q,w_cos_q,norm_cos_q
      real*8 phi_q,w_phi_q

      real*8 csi(4)
      external getrnd
      real*8 dot
      external dot

      real*8 Q34,m34
      dimension Q34(0:3)


      real*8 cos_q_min,cos_q_max


      real*8 phsp_2_34_q
      real*8 phi3,w_phi3,cos3,cos3_min,cos3_max,phsp_2_3_4
      !! parameters of rho resonance
      M = 0.77456d0
      G = 0.14832d0


      if(igen.eq.0) then
         q(0:3) = qph(1,0:3)
         Q2_34 = dot(p3+p4,p3+p4)
      endif

      !! initialisation of weights and norms
      w= 1d0
      w_smpl = 1d0
      norm = 1d0
      w_flat = 1d0
      phsp = 1d0

      Q2_34_min = (m3+m4)**2
      Q2_34_max = dot(p1+p2,p1+p2)
      call sampling_BW_resonances(M,G,Q2_34_min,Q2_34_max,Q2_34,w_34,
     >     norm_34,igen)
      w_smpl = w_smpl * w_34
      norm   = norm * norm_34

   !    beta_e = sqrt(1d0-ame**2/p1(0)**2)
   !    call sampling_cos_collsq(beta_e,1d0,-1d0,1d0,
   !   .                               cos_q,w_cos_q,norm_cos_q,igen)
   !    w_smpl = w_smpl * w_cos_q
   !    norm = norm*norm_cos_q

      w=w*w_smpl

      if(igen.eq.1) then
         call getrnd(csi,4)
         cos_q_min=-1d0
         cos_q_max=1d0
         cos_q = cos_q_min + (cos_q_max-cos_q_min)*csi(4)
         w_flat = w_flat *  (cos_q_max-cos_q_min)
         call getphi(csi(1),phi_q,w_phi_q)
         w_flat = w_flat * w_phi_q

         m34 = sqrt(Q2_34)
         call dLips_2(p1+p2,cos_q,phi_q,q,0d0,Q34,m34,phsp_2_34_q,icut)

         call getphi(csi(2),phi3,w_phi3)
         w_flat = w_flat * w_phi3

         cos3_min = -1d0
         cos3_max = 1d0
         cos3 = cos3_min + (cos3_max - cos3_min)*csi(3)
         w_flat = w_flat *(cos3_max-cos3_min)

         call dLips_2(Q34,cos3,phi3,p3,m3,p4,m4,phsp_2_3_4,icut)

         phsp = phsp * phsp_2_34_q * phsp_2_3_4
         phsp = phsp * (2d0*pi)**7
         phsp = phsp*w_flat

         qph(1,0:3) =q(0:3)
      endif

      if(icut.ne.0) then
         phsp=0d0
      endif
      return
      end

      subroutine CHN_1g_soglia_2m_x_ISR(p1,p2,p3,m3,p4,m4,qph,
     . w,norm,phsp,icut,igen)
***************************************************************************
      !! m_34^2 sampled as 1/[m_34^2]
      !! cos_1 of the photon q is sampled as 1/(1-b^2 cos^2)
      implicit none
      real*8 p1,p2,p3,p4,m3,m4,qph
      integer icut,igen
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(40,0:3)
      real*8 q
      dimension q(0:3)
      real*8 w,phsp
      real*8 M,G,Q2_34_min,Q2_34_max,Q2_34,norm_34,w_34

      real*8 beta_e
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi

      real*8 w_smpl,norm,w_flat
      real*8 cmin,cmax
      common/coseni/cmax,cmin

      real*8 cos_q,w_cos_q,norm_cos_q
      real*8 phi_q,w_phi_q

      real*8 csi(3)
      external getrnd
      real*8 dot
      external dot

      real*8 Q34,m34
      dimension Q34(0:3)


      real*8 phsp_2_34_q
      real*8 phi3,w_phi3,cos3,cos3_min,cos3_max,phsp_2_3_4
      real*8 s
      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax

      !! initialisation of weights and norms
      w= 1d0
      w_smpl = 1d0
      norm = 1d0
      w_flat = 1d0
      phsp = 1d0

      if(igen.eq.0) then
         q(0:3) = qph(1,0:3)
         Q2_34 = dot(p3+p4,p3+p4)
         Q34= p3+p4
         cos_q = qph(1,3)/qph(1,0)
      endif

      s = dot(p1+p2,p1+p2)
      Q2_34_min = (m3+m4)**2
      Q2_34_max = s - 2d0* sqrt(s)* egmin

      call sampling_energy_mxx(Q2_34_min,Q2_34_max,
     >     Q2_34,w_34,norm_34,igen)
      w_smpl = w_smpl * w_34
      norm   = norm * norm_34

      beta_e = sqrt(1d0-ame**2/p1(0)**2)
      call sampling_cos_collsq(beta_e,1d0,-1d0,1d0,
     .                               cos_q,w_cos_q,norm_cos_q,igen)
      w_smpl = w_smpl * w_cos_q
      norm = norm*norm_cos_q
      w=w*w_smpl

      if(igen.eq.1) then
         call getrnd(csi,3)

         call getphi(csi(1),phi_q,w_phi_q)
         w_flat = w_flat * w_phi_q

         m34 = sqrt(Q2_34)
         call dLips_2(p1+p2,cos_q,phi_q,q,0d0,Q34,m34,phsp_2_34_q,icut)

         call getphi(csi(2),phi3,w_phi3)
         w_flat = w_flat * w_phi3


         cos3_min = -1d0
         cos3_max = 1d0
         cos3 = cos3_min + (cos3_max - cos3_min)*csi(3)
         w_flat = w_flat *(cos3_max-cos3_min)

         call dLips_2(Q34,cos3,phi3,p3,m3,p4,m4,phsp_2_3_4,icut)

         phsp = phsp * phsp_2_34_q * phsp_2_3_4
         phsp = phsp * (2d0*pi)**7
         phsp = phsp*w_flat
         qph(1,0:3)=q(0:3)
      endif
         if(icut.ne.0) then
         phsp=0d0
      endif
      return
      end

      subroutine CHN_1g_soft_coll_ISR(p1,p2,p3,m3,p4,m4,qph,
     . w,norm,phsp,icut,igen)
***************************************************************************
      !! m_34^2 sampled as 1/[(m_34^2 - M^2)^2 + (G*M)^2]
      !! cos_1 of the photon q is sampled as 1/(1-b^2 cos^2)
      implicit none
      real*8 p1,p2,p3,p4,m3,m4,qph
      integer icut,igen
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(40,0:3)
      real*8 q
      dimension q(0:3)
      real*8 w,phsp
      real*8 M,G,Q2_34_min,Q2_34_max,Q2_34,norm_34,w_34

      real*8 beta_e
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi

      real*8 w_smpl,norm,w_flat
      real*8 cmin,cmax
      common/coseni/cmax,cmin

      real*8 cos_q,w_cos_q,norm_cos_q
      real*8 phi_q,w_phi_q

      real*8 csi(3)
      external getrnd
      real*8 dot
      external dot

      real*8 Q34,m34
      dimension Q34(0:3)


      real*8 phsp_2_34_q
      real*8 phi3,w_phi3,cos3,cos3_min,cos3_max,phsp_2_3_4
      real*8 s
      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax

      !! initialisation of weights and norms
      w= 1d0
      w_smpl = 1d0
      norm = 1d0
      w_flat = 1d0
      phsp = 1d0

      if(igen.eq.0) then
         q(0:3) = qph(1,0:3)
         Q2_34 = dot(p3+p4,p3+p4)
         Q34= p3+p4
         cos_q = qph(1,3)/qph(1,0)
      endif

      s = dot(p1+p2,p1+p2)
      Q2_34_min = (m3+m4)**2
      Q2_34_max = s - 2d0* sqrt(s)* egmin
      call sampling_prop(s,Q2_34_min,Q2_34_max,Q2_34,w_34,norm_34,igen)
      w_smpl = w_smpl * w_34
      norm   = norm * norm_34

      beta_e = sqrt(1d0-ame**2/p1(0)**2)
      call sampling_cos_collsq(beta_e,1d0,-1d0,1d0,
     .                               cos_q,w_cos_q,norm_cos_q,igen)
      w_smpl = w_smpl * w_cos_q
      norm = norm*norm_cos_q
      w=w*w_smpl

      if(igen.eq.1) then
         call getrnd(csi,3)

         call getphi(csi(1),phi_q,w_phi_q)
         w_flat = w_flat * w_phi_q

         m34 = sqrt(Q2_34)
         call dLips_2(p1+p2,cos_q,phi_q,q,0d0,Q34,m34,phsp_2_34_q,icut)

         call getphi(csi(2),phi3,w_phi3)
         w_flat = w_flat * w_phi3


         cos3_min = -1d0
         cos3_max = 1d0
         cos3 = cos3_min + (cos3_max - cos3_min)*csi(3)
         w_flat = w_flat *(cos3_max-cos3_min)

         call dLips_2(Q34,cos3,phi3,p3,m3,p4,m4,phsp_2_3_4,icut)

         phsp = phsp * phsp_2_34_q * phsp_2_3_4
         phsp = phsp * (2d0*pi)**7
         phsp = phsp*w_flat
         qph(1,0:3)=q(0:3)
      endif
         if(icut.ne.0) then
         phsp=0d0
      endif
      return
      end

      subroutine CHN_1g_coll_FSR(p1,p2,p3,m3,p4,m4,qph,
     . w,norm,phsp,icut,igen)
***************************************************************************
      !! cos of the photon q is sampled as collinear to p3
      implicit none
      real*8 p1,p2,p3,p4,m3,m4,q
      integer icut,igen
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      real*8 qph(40,0:3)
      real*8 w,phsp
      real*8 M,G,Q2_3g_min,Q2_3g_max,Q2_3g,norm_3g,w_3g

      real*8 beta_e
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi

      real*8 w_smpl,norm,w_flat
      real*8 cmin,cmax
      common/coseni/cmax,cmin

      real*8 cos4,w_cos4,norm_cos4
      real*8 phi4,w_phi4

      real*8 csi(4)
      external getrnd
      real*8 dot
      external dot
      real*8 beta_fs,E_fs

      real*8 Q3g,m3g,phsp_2_3_q
      dimension Q3g(0:3)


      real*8 cos4_min,cos4_max


      real*8 phsp_2_34_q
      real*8 phi3,w_phi3,cos3,cos3_min,cos3_max,phsp_2_3g_4

      real*8 cos_q,cos_q_max,cos_q_min
      real*8 w_cos_q,n_cos_q
      real*8 phi_q,w_phi_q

      real*8 q_cm(0:3),p3_cm(0:3)
      real*8 tridot
      external tridot

      !! initialisation of weights and norms
      w= 1d0
      w_smpl = 1d0
      norm = 1d0
      w_flat = 1d0
      phsp = 1d0

      if(igen.eq.0) then
         q(0:3) = qph(1,0:3)
         Q2_3g = dot(p3+q,p3+q)
         m3g=sqrt(Q2_3g)
         Q3g = p3+q
      endif

      Q2_3g_min = (m3)**2
      Q2_3g_max = dot(p1+p2,p1+p2)

      call sampling_energy_mxx(Q2_3g_min,Q2_3g_max,Q2_3g,w_3g,
     >  norm_3g,igen)

      w_smpl = w_smpl * w_3g
      norm   = norm * norm_3g

      if(igen.eq.1) then
         call getrnd(csi,4)

         ! Q2_3g_min = (m3)**2
         ! Q2_3g_max = dot(p1+p2,p1+p2)
         ! Q2_3g = Q2_3g_min + (Q2_3g_max-Q2_3g_min)*csi(4)
         ! w_Flat = w_flat * (Q2_3g_max-Q2_3g_min)



         cos4_min=-1d0
         cos4_max=1d0
         cos4 = cos4_min + (cos4_max-cos4_min)*csi(1)
         w_flat = w_flat *  (cos4_max-cos4_min)

         call getphi(csi(2),phi4,w_phi4)
         w_flat = w_flat * w_phi4

         m3g = sqrt(Q2_3g)
         call dLips_2(p1+p2,cos4,phi4,Q3g,m3g,p4,m4,phsp_2_3g_4,icut)


         cos3_min = -1d0
         cos3_max = 1d0
         cos3 =cos3_min + (cos3_max - cos3_min)*csi(3)
         w_flat = w_flat *(cos3_max-cos3_min)
      endif


   !    E_fs=(m3g**2+m3**2)/(m3g)
   !    print*,'E_fs GENERATED',E_fs
   !    beta_fs=sqrt(1d0-m3**2/E_fs**2)
   !    cos_q_min=-1d0
   !    cos_q_max=1d0
   !    call sampling_cos_coll(beta_fs,1d0,cos_q_min,cos_q_max,
   !   .              cos_q,w_cos_q,n_cos_q,igen)
   !    print*,'cos_q GENERATED',cos_q
   !    if(w_cos_q.lt.0d0) then
   !       print*,'w_cos_q'
   !       print*,'p3',p3
   !       print*,'p4',p4
   !       print*,'q',Q
   !    endif
   !    w_smpl = w_smpl*w_cos_q
   !    norm = norm*n_cos_q


      w=w*w_smpl

      if(igen.eq.1) then
         call getphi(csi(4),phi_q,w_phi_q)
         w_flat = w_flat * w_phi_q
         ! print*,'decadimento Q3g-> q + p3'
         call dLips_2(Q3g,cos3,phi_q,q,0d0,p3,m3,phsp_2_3_q,icut)
         phsp = phsp * phsp_2_3g_4 * phsp_2_3_q
         phsp = phsp * (2d0*pi)**7
         phsp = phsp*w_flat

         qph(1,0:3) =q(0:3)
      endif
      if(icut.ne.0) then
         phsp=0d0
      endif

      return
      end

      subroutine phasespace_sampled(ng,p1,p2,p3,p4,qph,
     .     m3,m4,esoft,w,phsp,ie)
      implicit none
      real*8 p1,p2,p3,p4,m3,m4,q
      real*8 esoft,w,phsp,norm
      integer ie,ng,igen,i,j,nisr,nfsr
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      real*8 qph(40,0:3),q1(0:3),q2(0:3)
      real*8 xi(1)
      integer N
c$$$      common/weightschannel/C_1g,C_2g,C_3g
      real*8 C_1g(10),C_2g(49),C_3g(9),C_3g_FSR(16)
      external CHN_i_1g
      external CHN_i_2g
      external CHN_i_3g
      real*8 dot
      external dot
      common/epssoft/eps
      real*8 eps

      integer isr
      common/chooseisrfsr/isr

      p3=0d0
      p4=0d0
      q=0d0
      phsp=0d0
      w=0d0
      qph=0d0

      if(ng.eq.1) then
         N=10
         C_1g=1d0/10.d0
!     print*,C_1g
         call getrnd(xi,1)
         call multichannel(ng,xi(1),N,C_1g,p1,p2,p3,m3,p4,m4,
     .        qph,w,phsp,ie,CHN_i_1g)
         if(ie.ne.0) then
            phsp=0.d0
         endif
      else if(ng.eq.2) then
         N=49
         C_2g=1.d0/49.d0

         call getrnd(xi,1)
         call multichannel(ng,xi(1),N,C_2g,p1,p2,p3,m3,p4,m4,
     .        qph,w,phsp,ie,CHN_i_2g)

         if(ie.ne.0) then
            phsp=0.d0
         endif

         do i=1,2
            if (qph(i,0).le.eps*dsqrt(dot(p1+p2,p1+p2))/2.d0) then
               ie =1
               phsp =0.d0
               w =0.d0
               return
            endif
            do j=1,3
               if((qph(i,0)-abs(qph(i,j)).lt.-1.d-20)) then
                  ie =1
                  phsp =0.d0
                  w =0.d0
                  return
               endif
            enddo
         enddo

      else if(ng.ge.3) then

         call getrnd(xi,1)
         xi(1)=0.2d0

         if(xi(1).le.0.5d0) then
            N=9
            C_3g=1.d0/9.d0

************ho n phot di isr
            isr=1
            call getrnd(xi,1)
            call multichannel(ng,xi(1),N,C_3g,p1,p2,p3,m3,p4,m4,
     .           qph,w,phsp,ie,CHN_i_3g)

!!!!!!!!!!!!!!!!!ADD CHECK CKKW E VEDI CHE TORNA TUTTO
c$$$
c$$$            call ckkw_crit(p1,p2,p3,p4,qph,ng,nisr,nfsr)
c$$$            if(nisr.ne.ng) then
c$$$               phsp=0.d0
c$$$            endif
c$$$*****************multiply by two due to random choice
c$$$            phsp=phsp*2.d0

         else
            N = 16
            C_3g_FSR =1.d0/16.d0

************ho almeno 1phot di fsr
            isr=0
            call getrnd(xi,1)
            call multichannel(ng,xi(1),N,C_3g_FSR,p1,p2,p3,m3,p4,m4,
     .           qph,w,phsp,ie,CHN_i_3g)

c$$$!!!!!!!!!!!!!!!!!ADD CHECK CKKW E VEDI CHE TORNA TUTTO

            call ckkw_crit(p1,p2,p3,p4,qph,ng,nisr,nfsr)
            if(nisr.eq.ng) then
               phsp=0.d0
            endif

*****************multiply by two due to random choice
            phsp=phsp*2.d0

         endif
         do i=1,ng
            if (qph(i,0).le.eps*dsqrt(dot(p1+p2,p1+p2))/2.d0) then
               ie =1
               phsp =0.d0
               w =0.d0
               return

            endif
         enddo


      endif

      return
      end

      subroutine sampling_cos_collsq(beta_e,beta_q,cmin,cmax,
     .                               cos,wgt,norm,igen)
      implicit none
      real*8 cos,wgt,cmin,cmax
      real*8 beta_e,beta_q
      real*8 b,fac,norm,en,arg
      real*8 xi(1)
      real*8 logmax,logmin
      real*8 ame,ammu,convfac,alpha,pi
      real*16 cos_q,w_q,b_q
      integer igen
      common/parameters/ame,ammu,convfac,alpha,pi

      b = abs(beta_e*beta_q)
      logmax = log((1d0 + b*cmax)/(1d0-b*cmax))
      logmin = log((1d0 - b*cmin)/(1d0+b*cmin))
      norm = 1d0/(2d0*b)*(logmax+logmin)

      if(igen.eq.1) then
         call getrnd(xi,1)
         fac = (1d0+b*cmin)/(1d0-b*cmin)
         arg = 2d0*b*norm*xi(1)+log(fac)
         cos = 1d0/b*((exp(arg)-1d0)/(exp(arg)+1d0))
      else if(igen.eq.0) then
         cos=cos
      endif

      wgt = (1d0-b*b*cos*cos)
      if(abs(1q0-cos*1q0).le.1q-10.or.abs(1q0+cos*1q0).le.1q-10) then
         ! print*,'cosq',cos*1q0
         ! print*,'wgt  ',wgt
         cos_q=cos*1q0
         b_q=b*1q0
         w_q = (1q0-b_q**2*cos_q**2)
         b = abs(beta_e*beta_q)
         wgt=w_q*1D0
         ! print*,'wgt q',wgt
      endif
      return
      end

      subroutine sampling_energy(emin,emax,en,wgt,norm,igen)
      implicit none
      real*8 emin,emax,en,xi(1),wgt,norm
      external getrnd
      integer igen
      common/momentainitial/pin1,pin2
      real*8  pin1(0:3),pin2(0:3)
      real*8 BW_min,BW_max,s
      external dot
      real*8 dot

      s =dot(pin1+pin2,pin1+pin2)

      if(igen.eq.1) then
         call getrnd(xi,1)
         en = emin*(emax/emin)**xi(1)
      else if(igen.eq.0) then
         en = en
      endif
      wgt = en/dsqrt(s)
      norm=log(emax/emin)*dsqrt(s)

      return
      end

      subroutine sampling_energy_mxx(emin,emax,en,wgt,norm,igen)
      implicit none
      real*8 emin,emax,en,xi(1),wgt,norm
      external getrnd
      integer igen
      common/momentainitial/pin1,pin2
      real*8  pin1(0:3),pin2(0:3)
      real*8 BW_min,BW_max,s
      external dot
      real*8 dot

      s = dot(pin1+pin2,pin1+pin2)

      if(igen.eq.1) then
         call getrnd(xi,1)
         en = emin*(emax/emin)**xi(1)
      else if(igen.eq.0) then
         en = en
      endif
      wgt = en/s
      norm=log(emax/emin)*s

      return
      end

*************************


!! This routine samples the variable s as 1/(s-m^2) dimension GeV^2
!! input  | emin,emax : min and max energy
!!        | igen : =0 computes the weight from inputs, =1 generates variables
!! output | en : sampled energy sqrd
!!        | wgt : weight 1/(1/s-m^2)
!!        | norm : int_emin^emax 1/(s-m^2)
      subroutine sampling_energy_mxx_sc(m,Q2min,Q2max,Q2,w,norm,igen)
      implicit none
      real*8 s,Q2min,Q2max,Q2,w,norm
      integer igen
      real*8 xi(1),arg_tan,m,emin,emax
      real*8 log_min,log_max
      common/momentainitial/pin1,pin2
      real*8  pin1(0:3),pin2(0:3)
      real*8 BW_min,BW_max,s1
      external dot
      real*8 dot


      s = dot(pin1+pin2,pin1+pin2)

      log_min = log(Q2min-m**2)
      log_max = log(Q2max-m**2)
      norm = (-log_min + log_max)*s

      if(igen.eq.1) then
         call getrnd(xi,1)
         Q2 = m**2 + exp(1d0*norm*xi(1)/s)*(Q2min-m**2)

      endif
      w = (Q2-m**2)/s


      return
      end

      subroutine sampling_BW(M,G,Q2min,Q2max,Q2,w,norm,igen)
      implicit none
      real*8 Q2min,Q2max,M,G,Q2,w,norm
      integer igen
      real*8 xi(1),arg_tan
      common/momentainitial/pin1,pin2
      real*8  pin1(0:3),pin2(0:3)
      real*8 BW_min,BW_max,s
      external dot
      real*8 dot

      s =dot(pin1+pin2,pin1+pin2)

      BW_min = atan((Q2min-M**2)/(G*M))
      BW_max = atan((Q2max-M**2)/(G*M))
!      norm = 1/(G*M)*(BW_max-BW_min)

      norm = (BW_max-BW_min)*s
      if(igen.eq.1) then
         call getrnd(xi,1)
!         arg_tan = G*M*norm*xi(1) + BW_min
         arg_tan = norm*xi(1)/s + BW_min
         Q2 = M**2 + G*M*tan(arg_tan)
      endif

!      w = (Q2-M**2)**2 + (G*M)**2
      w = ((Q2-M**2)**2 + (G*M)**2)/(G*M)/s

      return
      end

*******
      subroutine sampling_BW_resonances(M,G,Q2min,Q2max,Q2,w,norm,igen)
      implicit none
      real*8 Q2min,Q2max,M,G,Q2,w,norm,Q2mini,Q2maxi
      real*8 C_max, C_min,W_i,W_j,N_i,N_j
      integer i_sig,i_succ,ie
      character*2 fs
      common/finalstate/fs
      real*8 xi(1),arg_tan,wgt_sum
      real*8 ame,ammu,convfac,alpha,pi
      integer igen,i,ires,j
      common/parameters/ame,ammu,convfac,alpha,pi
      real*8 BW_min,BW_max,sum,normtot
      integer nres
      parameter (nres=4)
      double precision MA(nres),TG(nres),EG(nres),C(nres)
      common/resonancesparams1/ma,tg,eg
      common/momentainitial/pin1,pin2
      real*8 pin1(0:3),pin2(0:3),sqs
      common/indexres/indres,nreseff
      integer indres,nreseff
      external dot
      real*8 dot
****  UPDATED (from PDG 2024) FOR VP RESONANCES!!
      DATA MA/                  ! GeV
     >     0.78266D0,           ! 1.  omega
     >     1.019460D0,          ! 2.  phi
     >     3.096906D0,          ! 3.  J/Psi
     >     3.686097D0/           ! 4.  Psi(2S)
      DATA TG/                  ! GeV
     >     8.68D-3,             ! 1.  omega
     >     4.249D-3,            ! 2.  phi
     >     92.6D-6,             ! 3.  J/Psi
     >     293.D-6/              ! 4.  Psi(2S)
      DATA EG/                  ! GeV
     >     0.643D-6,            ! 1.  omega
     >     1.256D-6,            ! 2.  phi
     >     5.53D-6,             ! 3.  J/Psi
     >     2.326D-6/             ! 4.  Psi(2S)


      ie=0
      norm=1.d0
      w=1.d0


      if(indres.eq.0) then
         sqs=dsqrt(dot(pin1+pin2,pin1+pin2))
         nreseff=0
         do i=1,nres
            if(sqs.le.MA(i)) then
               goto 118
            else
               nreseff=nreseff+1
            endif
         enddo
 118     indres=1
      endif

      if(fs.eq.'pr') then
         call sampling_BW(M,G,Q2min,Q2max,Q2,w,norm,igen)
         return

      elseif(fs.eq.'mr') then
         call getrnd(xi,1)


         do i=1,nreseff
            C(i)=1.d0/float(nreseff)
         enddo

         normtot=0.d0
         C_min=0d0
         wgt_sum=0d0
         ie=0

         do i=1,nreseff
            w_i=0d0
            N_i=0d0
!! x_i in [C_min,C_min+C(i)]
            C_max = C_min+C(i)
!! I call the generating channel
            if(C_min.lt.xi(1).and.xi(1).le.C_max) then
               i_sig=i
               call sampling_BW(MA(i),TG(i),Q2min,Q2max,Q2,w_i,N_i,igen)

!     print*,'CHN GEN=',i,'ie',ie,'PHSP',PHSP_i,'W_i',W_i
               if(isnan(N_i)) then

                  print*,'!!!!!!!!!!!!!! ABORT !!!!!!!!!!!'
                  stop
               ENDIF

               wgt_sum = wgt_sum + C(i)/W_i
               norm=N_i
               i_succ=I
            endif
            C_min = C_max

         enddo
!! I compute the normalisation calling all the others i!=j channels
         do j=1,nreseff
            if(j.ne.i_succ) then
               w_j=0d0
               N_j=0d0
               call sampling_BW(MA(j),TG(j),Q2min,Q2max,Q2,w_j,N_j,0)
               wgt_sum = wgt_sum + C(j)/W_j
               if(isnan(N_j)) then
                  print*,'!!!!!!!!!!!!!! ABORT !!!!!!!!!!!'
                  stop
               ENDIF
            endif

         enddo

!     ! the weight is given by the normalisation divided by the sum_i C_i/W_i
         W=1.d0/wgt_sum

         return
      endif
      end

      subroutine sampling_prop(s,Q2min,Q2max,Q2,w,norm,igen)
      implicit none
      real*8 s,Q2min,Q2max,Q2,w,norm
      integer igen
      real*8 xi(1),arg_tan
      real*8 log_min,log_max
      common/momentainitial/pin1,pin2
      real*8  pin1(0:3),pin2(0:3)
      real*8 BW_min,BW_max,s1
      external dot
      real*8 dot

      s1 =dot(pin1+pin2,pin1+pin2)

      log_min = log(s-Q2min)
      log_max = log(s-Q2max)
      norm = (log_min - log_max)*s1

      if(igen.eq.1) then
         call getrnd(xi,1)
         Q2 = s - exp(-1d0*norm*xi(1)/s1)*(s-Q2min)
      endif

      w = (s - Q2)/s1

      return
      end

      subroutine sampling_cos_coll(beta_e,beta_q,cmin,cmax,
     .                               cos,wgt,norm,igen)
      implicit none
      real*8 cos,wgt,cmin,cmax
      real*8 beta_e,beta_q
      real*8 b,fac,norm,en,arg
      real*8 xi(1)
      real*8 logmax,logmin
      real*8 ame,ammu,convfac,alpha,pi
      integer igen
      common/parameters/ame,ammu,convfac,alpha,pi

      real*16 b_q,norm_q,wgt_q

      b = beta_e*beta_q
      logmax = log((1d0 - b*cmax))
      logmin = log((1d0 - b*cmin))
      norm = 1d0/(b)*(logmin-logmax)
      if(igen.eq.1) then
         call getrnd(xi,1)
         arg = -b*norm*xi(1)
         cos = 1d0/b*(1d0-exp(arg)*(1d0-b*cmin))
      else if(igen.eq.0) then
         cos=cos
      endif

      wgt = (1d0-b*cos)

      if((1d0-b).lt.1d-10) then
      if(igen.eq.1) then
         b_q=b*1q0
         logmax = log((1q0 - b_q*cmax*1q0)*1d0)
         logmin= log((1q0 - b_q*cmin*1q0)*1d0)
         norm_q = 1q0/(b_q)*(logmin-logmax)
         arg = -b_q*norm_q*xi(1)*1d0
         cos = 1d0/b*(1d0-exp(arg)*(1d0-b*cmin))
      else if(igen.eq.0) then
         cos=cos
      endif

      wgt_q = (1q0-b_q*cos*1q0)
      wgt=wgt_q*1d0
      endif
      return
      end

      subroutine multichannel(ng,xi,N,C,p1,p2,p3,m3,p4,m4,
     .                        qph,w,phsp,ie,CHN_i)
      implicit none
      real*8 xi,C(N)
      integer i,j,N,i_sig,ng
      common/CHNi/i_sig
      external dot
      real*8 dot
      real*8 C_min,C_max
      real*8 p1,p2,p3,p4,q1,q2
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q1(0:3),q2(0:3)
      real*8 m3,m4,w,phsp,sum,m2
      integer ie,i_succ
      real*8 qph(40,0:3)
      external CHN_i
      logical cond
      integer nres
      parameter (nres=4)
      double precision MA(nres),TG(nres),EG(nres)
      common/resonancesparams1/ma,tg,eg
      !! Variables i=generation channel
      !!           j=normalisation channels
      real*8 W_i,n_i,phsp_i
      real*8 W_j,n_j,phsp_j
      real*8 wgt_sum,norm
      common/channel_multi/i_ch
      integer i_ch


      C_min=0d0
      wgt_sum=0d0
      ie=0
      phsp=0d0
      do i=1,N
         w_i=0d0
         N_i=0d0
         !! x_i in [C_min,C_min+C(i)]
         C_max = C_min+C(i)
         !! I call the generating channel
         if(C_min.lt.xi.and.xi.le.C_max) then
            i_sig=i
            if(ng.le.2) then
               call CHN_i(i,p1,p2,p3,m3,p4,m4,
     .              qph,w_i,N_i,phsp_i,ie,1)

            else
               call CHN_i(ng,i,p1,p2,p3,m3,p4,m4,
     .              qph,w_i,N_i,phsp_i,ie,1)
            endif
! print*,'CHN GEN=',i,'ie',ie,'PHSP',PHSP_i,'W_i',W_i

            if(isnan(N_i)) then
               print*,'!!!!!!!!!!!!!! ABORT !!!!!!!!!!!'
               stop
            ENDIF
            phsp=phsp_i
            wgt_sum = wgt_sum + C(i)/W_i
            norm=N_i
            i_succ=I
         endif
         C_min = C_max

      enddo
            !! I compute the normalisation calling all the others i!=j channels

      if(ie.eq.0) then
         do j=1,N
            if(j.ne.i_succ) then
               phsp_j=0d0
               w_j=0d0
               N_j=0d0
               if(ng.le.2) then

                  call CHN_i(j,p1,p2,p3,m3,p4,m4,
     .                 qph,w_j,N_j,phsp_j,ie,0)
               else
                  call CHN_i(ng,j,p1,p2,p3,m3,p4,m4,
     .                 qph,w_j,N_j,phsp_j,ie,0)
               endif
!     print*,'CHN NORM=',j,'ie',ie,'PHSP',PHSP_j,'W_i',W_j
               wgt_sum = wgt_sum + C(j)/W_j

               if(isnan(N_j)) then
                  print*,'!!!!!!!!!!!!!! ABORT !!!!!!!!!!!'
                  stop
               ENDIF
            endif
         enddo
         endif

      !! the weight is given by the normalisation divided by the sum_i C_i/W_i
c$$$      if(ie.eq.0) then
c$$$         sum=0.d0
c$$$         print*,'wgt_sum',wgt_sum
c$$$         m2=dot(p3+p4,p3+p4)
c$$$         do i=1,4
c$$$          sum = sum+1.d0/16.d0*1.d0/((m2-MA(i)**2)**2+TG(i)**2*MA(i)**2)
c$$$         enddo
c$$$        sum=sum+1.d0/4.d0/(m2)+1.d0/4.d0/(dot(p1+p2,p1+p2)-m2)+1.d0/4.d0
c$$$        print*,'sum',sum
c$$$      endif
c$$$      if(wgt_sum.le.0.3d0) then
c$$$         print*,0.25d0/dot(p3+p4,p3+p4)
c$$$         print*,wgt_sum
c$$$         print*,dsqrt(dot(p3+p4,p3+p4))
c$$$      endif
      i_ch=i_succ

      W=norm/wgt_sum

c$$$      if(W.le.0.d0) then
c$$$
c$$$         print*,norm,wgt_sum,w,i_succ
c$$$      endif
c$$$

      if (ie.eq.1) then
            phsp=0d0
      endif
      return
      end

      subroutine CHN_i_1g(i,p1,p2,p3,m3,p4,m4,
     . qph,w,N,phsp,ie,igen)

      implicit none
      real*8 p1,p2,p3,p4,q1,q2
      real*8 m3,m4
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q1(0:3),q2(0:3)
      real*8 w,N,phsp
      integer ie,igen,i
      real*8 qph(40,0:3)
      real*8 tridot
      external tridot
      real*8 norm

      ie=0

      if(i.eq.1) then
         call CHN_1g_ISR(p1,p2,p3,m3,p4,m4,qph,
     .        w,N,phsp,ie,'BW','fl',igen)
      else if(i.eq.2) then
         call CHN_1g_ISR(p1,p2,p3,m3,p4,m4,qph,
     .        w,N,phsp,ie,'BW','co',igen)

      else if(i.eq.3) then
         call CHN_1g_ISR(p1,p2,p3,m3,p4,m4,qph,
     .        w,N,phsp,ie,'SC','fl',igen)

      else if (i.eq.4) then
         call CHN_1g_ISR(p1,p2,p3,m3,p4,m4,qph,
     .        w,N,phsp,ie,'SC','co',igen)

      else if(i.eq.5) then
         call CHN_1g_ISR(p1,p2,p3,m3,p4,m4,qph,
     .        w,N,phsp,ie,'CO','fl',igen)
      else if(i.eq.6) then
         call CHN_1g_ISR(p1,p2,p3,m3,p4,m4,qph,
     .        w,N,phsp,ie,'CO','co',igen)
      else if(i.eq.7) then
         call CHN_1g_ISR(p1,p2,p3,m3,p4,m4,qph,
     .        w,N,phsp,ie,'FL','co',igen)
      else if(i.eq.8) then
         call CHN_1g_ISR(p1,p2,p3,m3,p4,m4,qph,
     .           w,N,phsp,ie,'FL','fl',igen)
      else if(i.eq.9) then

         call CHN_1g_coll_FSR(p1,p2,p3,m3,p4,m4,qph,
     . w,N,phsp,ie,igen)

      else if(i.eq.10) then
         call CHN_1g_coll_FSR(p1,p2,p4,m4,p3,m3,qph,
     . w,N,phsp,ie,igen)

      endif
      return
      end

      subroutine CHN_i_2g(i,p1,p2,p3,m3,p4,m4,
     . qph,w,N,phsp,ie,igen)

      implicit none
      real*8 p1,p2,p3,p4,q1,q2
      real*8 m3,m4
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q1(0:3),q2(0:3)
      real*8 w,N,phsp
      integer ie,igen,i
      real*8 qph(40,0:3)
      real*8 tridot
      external tridot
      real*8 dot
      external dot
      real*8 norm
      common/epssoft/eps
      real*8 eps
      ie=0

      if(igen.eq.0) then
         q1(0:3)=qph(1,0:3)
         q2(0:3)=qph(2,0:3)
      endif




      if(i.eq.1) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'BW','fl',igen)
      elseif(i.eq.2) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'BW','co',igen)

      elseif(i.eq.3) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'CO','fl',igen)

      elseif(i.eq.4) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .           q1,q2,w,N,phsp,ie,'CO','co',igen)

      elseif(i.eq.5) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'SC','co',igen)
      elseif(i.eq.6) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'SC','fl',igen)

      elseif(i.eq.7) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'FL','co',igen)
      elseif(i.eq.8) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'FL','fl',igen)

c$$$***************RADDOPPIO
      elseif(i.eq.9) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'BW','fl',igen)
      elseif(i.eq.10) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'BW','co',igen)

      elseif(i.eq.11) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'CO','fl',igen)

      elseif(i.eq.12) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .           q2,q1,w,N,phsp,ie,'CO','co',igen)

      elseif(i.eq.13) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'SC','co',igen)
      elseif(i.eq.14) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'SC','fl',igen)

      elseif(i.eq.15) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'FL','co',igen)
      elseif(i.eq.16) then
         call CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'FL','fl',igen)

c$$$c$$$******************************
      elseif(i.eq.17) then
         call CHN_2g_flat_ISR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,igen)

      elseif(i.eq.18) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'BW','fl',igen)
      elseif(i.eq.19) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q1,q2,w,N,phsp,ie,'BW','fl',igen)

      elseif(i.eq.20) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'BW','co',igen)
      elseif(i.eq.21) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q1,q2,w,N,phsp,ie,'BW','co',igen)

      elseif(i.eq.22) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'CO','fl',igen)
      elseif(i.eq.23) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q1,q2,w,N,phsp,ie,'CO','fl',igen)

      elseif(i.eq.24) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'CO','co',igen)
      elseif(i.eq.25) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q1,q2,w,N,phsp,ie,'CO','co',igen)

      elseif(i.eq.26) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'SC','fl',igen)
      elseif(i.eq.27) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q1,q2,w,N,phsp,ie,'SC','fl',igen)

      elseif(i.eq.28) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'SC','co',igen)
      elseif(i.eq.29) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q1,q2,w,N,phsp,ie,'SC','co',igen)
      elseif(i.eq.30) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'FL','co',igen)
      elseif(i.eq.31) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q1,q2,w,N,phsp,ie,'FL','co',igen)

      elseif(i.eq.32) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q1,q2,w,N,phsp,ie,'FL','fl',igen)
      elseif(i.eq.33) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q1,q2,w,N,phsp,ie,'FL','fl',igen)


      elseif(i.eq.40) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'BW','fl',igen)
      elseif(i.eq.41) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q2,q1,w,N,phsp,ie,'BW','fl',igen)
      elseif(i.eq.42) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'BW','co',igen)
      elseif(i.eq.43) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q2,q1,w,N,phsp,ie,'BW','co',igen)

      elseif(i.eq.44) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'CO','fl',igen)
      elseif(i.eq.45) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q2,q1,w,N,phsp,ie,'CO','fl',igen)

      elseif(i.eq.46) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'CO','co',igen)
      elseif(i.eq.47) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q2,q1,w,N,phsp,ie,'CO','co',igen)

      elseif(i.eq.48) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'SC','fl',igen)
      elseif(i.eq.49) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q2,q1,w,N,phsp,ie,'SC','fl',igen)
      elseif(i.eq.39) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'SC','co',igen)
      elseif(i.eq.38) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q2,q1,w,N,phsp,ie,'SC','co',igen)
      elseif(i.eq.37) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'FL','co',igen)
      elseif(i.eq.36) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q2,q1,w,N,phsp,ie,'FL','co',igen)
      elseif(i.eq.35) then
         call CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,
     .        q2,q1,w,N,phsp,ie,'FL','fl',igen)
      elseif(i.eq.34) then
         call CHN_2g_ISR_FSR(p1,p2,p4,m4,p3,m3,
     .        q2,q1,w,N,phsp,ie,'FL','fl',igen)

      endif
c$$$
c$$$
c$$$      if(i.eq.1) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'FL',1,igen)
c$$$      elseif(i.eq.2) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'FL',2,igen)
c$$$      elseif(i.eq.3) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'FL',3,igen)
c$$$      elseif(i.eq.4) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'CO',1,igen)
c$$$      elseif(i.eq.5) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'CO',2,igen)
c$$$      elseif(i.eq.6) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'CO',3,igen)
c$$$      elseif(i.eq.7) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'SC',1,igen)
c$$$      elseif(i.eq.8) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'SC',2,igen)
c$$$      elseif(i.eq.9) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'SC',3,igen)
c$$$      elseif(i.eq.10) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'BW',1,igen)
c$$$      elseif(i.eq.11) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'BW',2,igen)
c$$$      elseif(i.eq.12) then
c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$     .        q1,q2,w,N,phsp,ie,'BW',3,igen)
c$$$c$$$c$$$      elseif(i.eq.13) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'FL',1,igen)
c$$$c$$$c$$$      elseif(i.eq.14) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'FL',2,igen)
c$$$c$$$c$$$      elseif(i.eq.15) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'FL',3,igen)
c$$$c$$$c$$$      elseif(i.eq.16) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'CO',1,igen)
c$$$c$$$c$$$      elseif(i.eq.17) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'CO',2,igen)
c$$$c$$$c$$$      elseif(i.eq.18) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'CO',3,igen)
c$$$c$$$c$$$      elseif(i.eq.19) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'SC',1,igen)
c$$$c$$$c$$$      elseif(i.eq.20) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'SC',2,igen)
c$$$c$$$c$$$      elseif(i.eq.21) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'SC',3,igen)
c$$$c$$$c$$$      elseif(i.eq.22) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'BW',1,igen)
c$$$c$$$c$$$      elseif(i.eq.23) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'BW',2,igen)
c$$$c$$$c$$$      elseif(i.eq.24) then
c$$$c$$$c$$$         call CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
c$$$c$$$c$$$     .        q2,q1,w,N,phsp,ie,'BW',3,igen)
c$$$c$$$c$$$
c$$$      endif

      qph(1,0:3)=q1(0:3)
      qph(2,0:3)=q2(0:3)

      return
      end

      subroutine CHN_i_3g(ng,i,p1,p2,p3,m3,p4,m4,
     . qph,w,N,phsp,ie,igen)

      implicit none
      real*8 p1,p2,p3,p4,q1,q2
      real*8 m3,m4
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),q1(0:3),q2(0:3)
      real*8 w,N,phsp
      integer ie,igen,i,ng,isr
      common/chooseisrfsr/isr
      real*8 qph(40,0:3)
      real*8 tridot
      external tridot
      real*8 dot
      external dot
      real*8 norm
      common/epssoft/eps
      real*8 eps
      ie=0

      if(isr.eq.1) then

         if(i.eq.1) then
            call CHN_ng_soft_ISR(ng,p1,p2,p3,m3,p4,m4,
     .           qph,w,N,phsp,ie,'BW','co',igen)
         elseif(i.eq.2) then
            call CHN_ng_soft_ISR(ng,p1,p2,p3,m3,p4,m4,
     .           qph,w,N,phsp,ie,'BW','fl',igen)

         elseif(i.eq.3) then
            call CHN_ng_soft_ISR(ng,p1,p2,p3,m3,p4,m4,
     .           qph,w,N,phsp,ie,'CO','co',igen)
         elseif(i.eq.4) then
            call CHN_ng_soft_ISR(ng,p1,p2,p3,m3,p4,m4,
     .           qph,w,N,phsp,ie,'CO','fl',igen)

         elseif(i.eq.5) then
            call CHN_ng_soft_ISR(ng,p1,p2,p3,m3,p4,m4,
     .           qph,w,N,phsp,ie,'SC','co',igen)
         elseif(i.eq.6) then
            call CHN_ng_soft_ISR(ng,p1,p2,p3,m3,p4,m4,
     .           qph,w,N,phsp,ie,'SC','fl',igen)

         elseif(i.eq.7) then
            call CHN_ng_soft_ISR(ng,p1,p2,p3,m3,p4,m4,
     .           qph,w,N,phsp,ie,'FL','co',igen)

         elseif(i.eq.8) then
            call CHN_ng_soft_ISR(ng,p1,p2,p3,m3,p4,m4,
     .           qph,w,N,phsp,ie,'FL','fl',igen)


         elseif(i.eq.9) then
            call CHN_ng_flat(ng,p1,p2,p3,m3,p4,m4,
     .           qph,w,N,phsp,ie,igen)
         endif

      elseif(isr.eq.0) then

         if(i.eq.1) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p3,m3,p4,m4,
     .              qph,w,N,phsp,ie,'FL','fl',igen)

         elseif(i.eq.2) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p4,m4,p3,m3,
     .              qph,w,N,phsp,ie,'FL','fl',igen)

         elseif(i.eq.3) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p3,m3,p4,m4,
     .              qph,w,N,phsp,ie,'FL','co',igen)

         elseif(i.eq.4) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p4,m4,p3,m3,
     .              qph,w,N,phsp,ie,'FL','co',igen)

         elseif(i.eq.5) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p3,m3,p4,m4,
     .              qph,w,N,phsp,ie,'BW','fl',igen)

         elseif(i.eq.6) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p4,m4,p3,m3,
     .              qph,w,N,phsp,ie,'BW','fl',igen)

         elseif(i.eq.7) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p3,m3,p4,m4,
     .              qph,w,N,phsp,ie,'BW','co',igen)

         elseif(i.eq.8) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p4,m4,p3,m3,
     .              qph,w,N,phsp,ie,'BW','co',igen)
         elseif(i.eq.9) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p3,m3,p4,m4,
     .              qph,w,N,phsp,ie,'CO','fl',igen)

         elseif(i.eq.10) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p4,m4,p3,m3,
     .              qph,w,N,phsp,ie,'CO','fl',igen)

         elseif(i.eq.11) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p3,m3,p4,m4,
     .              qph,w,N,phsp,ie,'CO','co',igen)

         elseif(i.eq.12) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p4,m4,p3,m3,
     .              qph,w,N,phsp,ie,'CO','co',igen)
         elseif(i.eq.13) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p3,m3,p4,m4,
     .              qph,w,N,phsp,ie,'SC','fl',igen)

         elseif(i.eq.14) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p4,m4,p3,m3,
     .              qph,w,N,phsp,ie,'SC','fl',igen)

         elseif(i.eq.15) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p3,m3,p4,m4,
     .              qph,w,N,phsp,ie,'SC','co',igen)

         elseif(i.eq.16) then
            call CHN_ng_ISR_FSR(ng,p1,p2,p4,m4,p3,m3,
     .              qph,w,N,phsp,ie,'SC','co',igen)

         endif
      endif

      return
      end

      subroutine CHN_2g_soft_ISR(p1,p2,p3,m3,p4,m4,
     . q1,q2,w,norm,phsp,icut,sampling,angdip,igen)
*******************************************************************
      implicit none
      dimension p1(0:3),p2(0:3)
      real*8 qtmp(0:3)
      dimension p3(0:3),p4(0:3),Q_34(0:3),q1(0:3),q2(0:3)
      real*8 Q_34
      integer icut
      real*8 p1,p2,p3,p4,q1,q2,w,norm
      real*8 Qmin,Qmax,emax
      real*8 cmin_34,cmax_34,cmin_g,cmax_g
      real*8 cmax,cmin
      real*8 qph(40,0:3),xi(1)
      common/coseni/cmax,cmin
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      real*8 s
      real*8 tridot,dot
      external tridot,dot
      real*8 mod234,phsp,phsp_2
      real*8 m3,m4
      logical cond
      integer igen

      !! Weights: flat and sampled
      real*8 w_flat, w_smpl

      !! Variables of Q34
      real*8 Q2_34,E_34,cos_34,sin_34,phi_34,modQ34
      real*8 beta_e,beta_34

      !! Weights of Q34
      real*8 w_Q2_34,w_E_34,w_cos_34,w_phi_34

      !! Norms of Q34
      real*8 n_Q2_34,n_E_34,n_cos_34

      !! Variables of the e+e- pair
      real*8 cos_3,phi_3,w_phi_3

      !! random numbers
      external getrnd
      external getphi
      integer i
      real*8 csi(5)

      !! Variables for born photons
      real*8 cos_g1,cos_g2,sin_g2,cos_2_34,E_g2
      real*8 w_cos_g2,n_cos_g2,phi_g2,w_phi_g2
      real*8 w_cos_g1,n_cos_g1,phi_g1,w_phi_g1

      !! Rotation
      external rotation_xy
      real*8 jacobian

      real*8 var
      real*8 eps
      common/epssoft/eps

      external dLips_2

      !! CUTS
      real*8 cos_el,cos_ep

      real*16 b1q,b2q,Qmaxq,Qminq

      !! MULTICHANNEL SAMPLING
      real*8 n_smpl
      real*8 w_1,w_2,Q2_13,Q2_24
      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      character*2 sampling,angdip
      real*8 cos_12,sin_g1
      real*8 E_2,w_E_2,n_E_2

      !! Parameters of the resonance
      real*8 M,G
      s = dot(p1+p2,p1+p2)

      Q_34(0) = 0d0
      Q_34(1) = 0d0
      Q_34(2) = 0d0
      Q_34(3) = 0d0

      w=1d0
      w_flat=1d0
      w_smpl=1d0
      n_smpl=1d0
      norm=1d0
      phsp=1d0
      !!******************************
      !! RF = Center of Mass  !!
      !!******************************
      !! Invariant mass of the virtual photon sampled as 1/Q_34^2

      if(igen.eq.0) then

         Q_34=p3+p4
         Q2_34=dot(Q_34,Q_34)
         E_34=Q_34(0)

         beta_e = p1(3)/p1(0)

         cos_g2= q2(3)/q2(0)
         cos_g1= q1(3)/q1(0)

         cos_3 = p3(3)/sqrt(abs(tridot(p3,p3)))
         phi_3 = atan2(p3(2),p3(1))

         phi_g2 = atan2(q2(2),q2(1))
         phi_g1 = atan2(q1(2),q1(1))
         E_2 = q2(0)

      endif

      !! Parameters of the rho
      M = 0.77456d0
      G = 0.14832d0

      !! I generate the invariant mass of the p3+p4 pair
      Qmin =(m3+m4)**2
      Qmax = s-2d0*sqrt(s)*egmin

      if(sampling.eq.'BW') then
         call sampling_BW_resonances(M,G,Qmin,Qmax,Q2_34,w_Q2_34,
     >     n_Q2_34,igen)
      else if(sampling.eq.'CO') then
         call sampling_energy_mxx(Qmin,Qmax,Q2_34,w_Q2_34,n_Q2_34,igen)
      else if(sampling.eq.'SC') then
         call sampling_prop(s,Qmin,Qmax,Q2_34,w_Q2_34,n_Q2_34,igen)
      else if(sampling.eq.'FL') then
         if(igen.eq.1) then
            call getrnd(xi,1)
            Q2_34 = Qmin + xi(1)*(Qmax-Qmin)
         endif
         w_Q2_34 = 1.d0
         n_Q2_34 = 1.d0
         w_flat =w_flat*(Qmax-Qmin)
      endif

      w_smpl = w_smpl*w_Q2_34
      n_smpl = n_smpl*n_Q2_34



!! I generate the energy of the photon 2 as 1/E_2
      Emin=eps*sqrt(s)/2d0
      Emax=sqrt(s)/2d0

      call sampling_energy(Emin,Emax,E_2,w_E_2,n_E_2,igen)
      w_smpl = w_smpl*w_E_2
      n_smpl = n_smpl*n_E_2

!! Cos(th_34) of the virtual photon sampled as 1/(1-beta_e^2 beta_34^2 cos^2(th_34))
      if(igen.eq.1) then
         beta_e = p1(3)/p1(0)
      endif


      if(angdip.eq.'co') then
         call sampling_cos_collsq(beta_e,1d0,-1d0,1d0,
     .        cos_g1,w_cos_g1,n_cos_g1,igen)

      else if(angdip.eq.'fl') then
         if(igen.eq.1) then
            call getrnd(xi,1)
            cos_g1 = -1.d0 + 2.d0*xi(1)
         endif

         w_cos_g1 = 1.d0
         n_cos_g1 = 1.d0
         w_flat  = w_flat *  2.d0

      endif

      w_smpl = w_smpl*w_cos_g1
      n_smpl = n_smpl*n_cos_g1

      call sampling_cos_collsq(beta_e,1d0,-1.d0,1.d0,
     .                  cos_g2,w_cos_g2,n_cos_g2,igen)
      w_smpl = w_smpl*w_cos_g2
      n_smpl = n_smpl*n_cos_g2


!! until now I have generated 4 sampled variables
      w=w*w_smpl
      norm=n_smpl

      if(igen.eq.1) then

         call getrnd(csi,4)

         !! Generating the azimuths of 1 and 2 flat
         call getphi(csi(1),phi_g1,w_phi_g1)
         w_flat = w_flat*w_phi_g1

         call getphi(csi(2),phi_g2,w_phi_g2)
         w_flat = w_flat*w_phi_g2

         !! At this point I have the cosines and all the angles. I can calculate the energy
         sin_g1=sqrt(1d0-cos_g1**2)
         sin_g2=sqrt(1d0-cos_g2**2)

         q2(0)=E_2
         q2(1)=E_2*sin_g2*cos(phi_g2)
         q2(2)=E_2*sin_g2*sin(phi_g2)
         q2(3)=E_2*cos_g2

         cos_12 = sin_g2*cos(phi_g2)*sin_g1*cos(phi_g1)
         cos_12 = cos_12 + sin_g1*sin(phi_g1)*sin_g2*sin(phi_g2)
         cos_12 = cos_12 + cos_g1*cos_g2

         q1(0)=(s-2d0*sqrt(s)*E_2-Q2_34)
         q1(0)=q1(0)/(2d0*(sqrt(s)-E_2*(1d0-cos_12)))
         q1(1)=q1(0)*sin_g1*cos(phi_g1)
         q1(2)=q1(0)*sin_g1*sin(phi_g1)
         q1(3)=q1(0)*cos_g1


 !     !*********************************************
      !! RF = Q_34 rest frame of the virtual photon
      !! I compute the decay g(Q_34) -> e-(p3) e+(p4)
      !!*********************************************

      !! At first I generate the cos(th_3) and phi_3 of one of the electrons
      !! NO sampling

         call getphi(csi(3),phi_3,w_phi_3)
         w_flat=w_flat*w_phi_3

         cos_3= -1d0 + 2d0*csi(4)
         w_flat=w_flat*2d0

         !! The trimomentum of q2 is fixed by the delta q2 = -q1-Q_34
         Q_34(0)=sqrt(Q2_34+abs(tridot(q1+q2,q1+q2)))

         do i =1,3
            Q_34(i)=-q2(i)-q1(i)
         enddo

         !! The virtual photon decays into e+e- pair
         call dLips_2(Q_34,cos_3,phi_3,p3,m3,p4,m4,phsp_2,icut)

!        ! 1/(2 (2 pi)^3)^3 coming from the integrals in dq1 dq2 dQ34
         phsp = (1d0/(2d0*(2d0*pi)**3)**3)

         !! 2->2 phase space
         phsp = phsp*phsp_2

         !! Jacobian of the delta^0 * change of variable form |Q_34| to E_34
         jacobian = q2(0)*q1(0)
         jacobian = jacobian/(Q_34(0)+q1(0)+q2(0)*cos_12)

         if(q1(0).le.0.d0) then
            icut=1
            phsp=0.d0
            w=0.d0
            return
         endif
         phsp = phsp*jacobian

         !! (2pi)^4 coming from the overall delta
         !! (2pi)^3 coming from the Q^2_34 integral
         phsp = phsp*(2d0*pi)**4*(2d0*pi)**3
         phsp = phsp*w_flat!*w_smpl*n_smpl

c$$$         if(q2(0).ge.q1(0)) then
c$$$            phsp=0.d0
c$$$            w=0.d0
c$$$            icut=1
c$$$         else
c$$$            phsp=2.d0*phsp
c$$$         endif

      endif


      return
      end

      subroutine CHN_2g_flat_ISR(p1,p2,p3,m3,p4,m4,
     . q1,q2,w,norm,phsp,icut,igen)
*******************************************************************
      implicit none
      dimension p1(0:3),p2(0:3)
      dimension p3(0:3),p4(0:3),Q_34(0:3),q1(0:3),q2(0:3)
      real*8 Q_34
      integer icut
      real*8 p1,p2,p3,p4,q1,q2,w,norm
      real*8 Qmin,Qmax,emax
      real*8 cmin_34,cmax_34,cmin_g,cmax_g
      real*8 cmax,cmin
      real*8 qph(40,0:3),xi(4)
      common/coseni/cmax,cmin
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      real*8 s
      real*8 tridot,dot
      external tridot,dot
      real*8 mod234,phsp,phsp_2
      real*8 m3,m4
      logical cond
      integer igen

      !! Weights: flat and sampled
      real*8 w_flat, w_smpl

      !! Variables of Q34
      real*8 Q2_34,E_34,cos_34,sin_34,phi_34,modQ34
      real*8 beta_e,beta_34

      !! Weights of Q34
      real*8 w_Q2_34,w_E_34,w_cos_34,w_phi_34

      !! Norms of Q34
      real*8 n_Q2_34,n_E_34,n_cos_34

      !! Variables of the e+e- pair
      real*8 cos_3,phi_3,w_phi_3

      !! random numbers
      external getrnd
      external getphi
      integer i
      real*8 csi(5)

      !! Variables for born photons
      real*8 cos_g1,cos_g2,sin_g2,cos_2_34,E_g2
      real*8 w_cos_g2,n_cos_g2,phi_g2,w_phi_g2
      real*8 w_cos_g1,n_cos_g1,phi_g1,w_phi_g1

      !! Rotation
      external rotation_xy
      real*8 jacobian

      real*8 var
      real*8 eps
      common/epssoft/eps

      external dLips_2

      !! CUTS
      real*8 cos_el,cos_ep

      real*16 b1q,b2q,Qmaxq,Qminq

      !! MULTICHANNEL SAMPLING
      real*8 n_smpl
      real*8 w_1,w_2,Q2_13,Q2_24
      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      character*2 sampling
      real*8 cos_12,sin_g1
      real*8 E_2,w_E_2,n_E_2

      !! Parameters of the resonance
      real*8 M,G
      s = dot(p1+p2,p1+p2)

      Q_34(0) = 0d0
      Q_34(1) = 0d0
      Q_34(2) = 0d0
      Q_34(3) = 0d0

      w=1d0
      w_flat=1d0
      w_smpl=1d0
      n_smpl=1d0
      norm=1d0
      phsp=1d0
      !!******************************
      !! RF = Center of Mass  !!
      !!******************************
      !! Invariant mass of the virtual photon sampled as 1/Q_34^2

      if(igen.eq.0) then

         Q_34=p3+p4
         Q2_34=dot(Q_34,Q_34)
         E_34=Q_34(0)

         beta_e = p1(3)/p1(0)

         cos_g2= q2(3)/q2(0)
         cos_g1= q1(3)/q1(0)

         cos_3 = p3(3)/sqrt(abs(tridot(p3,p3)))
         phi_3 = atan2(p3(2),p3(1))

         phi_g2 = atan2(q2(2),q2(1))
         phi_g1 = atan2(q1(2),q1(1))
         E_2 = q2(0)

      endif

      !! Parameters of the rho
      M = 0.77456d0
      G = 0.14832d0


      if(igen.eq.1) then
         call getrnd(xi,4)

!! I generate the invariant mass of the p3+p4 pair
         Qmin =(m3+m4)**2
         Qmax = s-2d0*sqrt(s)*egmin

         Q2_34 = Qmin+xi(1)*(Qmax-Qmin)

         w_flat = w_flat*(Qmax-Qmin)

!! I generate the energy of the photon 2 as 1/E_2
         Emin=eps*sqrt(s)/2d0
         Emax=sqrt(s)/2d0

         E_2=Emin+xi(2)*(Emax-Emin)

         w_flat = w_flat*(Emax-Emin)

!     ! Cos(th_34) of the virtual photon sampled as 1/(1-beta_e^2 beta_34^2 cos^2(th_34))
         if(igen.eq.1) then
            beta_e = p1(3)/p1(0)
         endif
!! I generate cos_1 and cos_2 of the two photons as collinear
!! Sampling with (1-b^2 cos^2)
         cmin_g = -1d0
         cmax_g = 1d0

         cos_g1=-1.d0+2.d0*xi(3)
         cos_g2=-1.d0+2.d0*xi(4)

!     ! until now I have generated 4 sampled variables
         w_flat=w_flat*4.d0

         call getrnd(csi,4)

         !! Generating the azimuths of 1 and 2 flat
         call getphi(csi(1),phi_g1,w_phi_g1)
         w_flat = w_flat*w_phi_g1

         call getphi(csi(2),phi_g2,w_phi_g2)
         w_flat = w_flat*w_phi_g2

         !! At this point I have the cosines and all the angles. I can calculate the energy
         sin_g1=sqrt(1d0-cos_g1**2)
         sin_g2=sqrt(1d0-cos_g2**2)

         q2(0)=E_2
         q2(1)=E_2*sin_g2*cos(phi_g2)
         q2(2)=E_2*sin_g2*sin(phi_g2)
         q2(3)=E_2*cos_g2

         cos_12 = sin_g2*cos(phi_g2)*sin_g1*cos(phi_g1)
         cos_12 = cos_12 + sin_g1*sin(phi_g1)*sin_g2*sin(phi_g2)
         cos_12 = cos_12 + cos_g1*cos_g2

         q1(0)=(s-2d0*sqrt(s)*E_2-Q2_34)
         q1(0)=q1(0)/(2d0*(sqrt(s)-E_2*(1d0-cos_12)))
         q1(1)=q1(0)*sin_g1*cos(phi_g1)
         q1(2)=q1(0)*sin_g1*sin(phi_g1)
         q1(3)=q1(0)*cos_g1


 !     !*********************************************
      !! RF = Q_34 rest frame of the virtual photon
      !! I compute the decay g(Q_34) -> e-(p3) e+(p4)
      !!*********************************************

      !! At first I generate the cos(th_3) and phi_3 of one of the electrons
      !! NO sampling

         call getphi(csi(3),phi_3,w_phi_3)
         w_flat=w_flat*w_phi_3

         cos_3= -1d0 + 2d0*csi(4)
         w_flat=w_flat*2d0

         !! The trimomentum of q2 is fixed by the delta q2 = -q1-Q_34
         Q_34(0)=sqrt(Q2_34+abs(tridot(q1+q2,q1+q2)))

         do i =1,3
            Q_34(i)=-q2(i)-q1(i)
         enddo

         !! The virtual photon decays into e+e- pair
         call dLips_2(Q_34,cos_3,phi_3,p3,m3,p4,m4,phsp_2,icut)

!        ! 1/(2 (2 pi)^3)^3 coming from the integrals in dq1 dq2 dQ34
         phsp = (1d0/(2d0*(2d0*pi)**3)**3)

         !! 2->2 phase space
         phsp = phsp*phsp_2

         !! Jacobian of the delta^0 * change of variable form |Q_34| to E_34
         jacobian = q2(0)*q1(0)
         jacobian = jacobian/(Q_34(0)+q1(0)+q2(0)*cos_12)

         if(q1(0).le.0.d0) then
            icut=1
            phsp=0.d0
            w=0.d0
            return
         endif
         phsp = phsp*jacobian

         !! (2pi)^4 coming from the overall delta
         !! (2pi)^3 coming from the Q^2_34 integral
         phsp = phsp*(2d0*pi)**4*(2d0*pi)**3
         phsp = phsp*w_flat!*w_smpl*n_smpl


c$$$         if(q2(0).ge.q1(0)) then
c$$$            phsp=0.d0
c$$$            w=0.d0
c$$$            icut=1
c$$$         else
c$$$            phsp=2.d0*phsp
c$$$         endif

      endif

! norm=norm*w_flat
      return
      end

      subroutine CHN_2g_pair_ISR(p1,p2,p3,m3,p4,m4,
     . q1,q2,w,norm,phsp,icut,sampling,igen)
************************************************************************************
      !!  dPhi_4 = dcos_2 dphi_2 dcos_34 dphi_34 dQ_34^2 dE_34  dPhi_2(Q34 -> p3+p4)
      !!   dcos_2 -> 1/(1-b^2 cos_2^2)
      !!   dphi_2 -> flat
      !!  dcos_34 -> 1/[Q_34^2 - 2 E_1 E_34(1-b_1 b_34 cos_34)]
      !!  dphi_34 -> flat
      !!  dQ_34^2 -> sampling = 'BW' BW^2  sampling='coul' 1/Q_34^2
      !!    dE_34 -> flat
      !!   dcos_3 -> flat
      !!   dphi_3 -> flat
************************************************************************************
      implicit none
      dimension p1(0:3),p2(0:3)
      dimension p3(0:3),p4(0:3),Q_34(0:3),q1(0:3),q2(0:3)
      real*8 Q_34
      integer icut
      real*8 p1,p2,p3,p4,q1,q2,w,norm
      real*8 Qmin,Qmax,emax
      real*8 cmin_34,cmax_34,cmin_g,cmax_g
      real*8 cmax,cmin
      real*8 qph(40,0:3)
      common/coseni/cmax,cmin
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      real*8 s
      real*8 tridot,dot
      external tridot,dot
      real*8 mod234,phsp,phsp_2
      real*8 m3,m4
      logical cond
      integer igen

      !! Weights: flat and sampled
      real*8 w_flat, w_smpl

      !! Variables of Q34
      real*8 Q2_34,E_34,cos_34,sin_34,phi_34,modQ34
      real*8 beta_e,beta_34

      !! Weights of Q34
      real*8 w_Q2_34,w_E_34,w_cos_34,w_phi_34

      !! Norms of Q34
      real*8 n_Q2_34,n_E_34,n_cos_34

      !! Variables of the e+e- pair
      real*8 cos_3,phi_3,w_phi_3

      !! random numbers
      external getrnd
      external getphi
      integer i
      real*8 csi(5)

      !! Variables for born photons
      real*8 cos_g2,sin_g2,cos_2_34,E_g2
      real*8 w_cos_g2,n_cos_g2,phi_g2,w_phi_g2

      !! Rotation
      external rotation_xy
      real*8 jacobian

      real*8 var

      external dLips_2

      !! CUTS
      real*8 cos_el,cos_ep

      real*16 b1q,b2q,Qmaxq,Qminq

      !! MULTICHANNEL SAMLING
      real*8 n_smpl
      real*8 w_1,w_2,Q2_13,Q2_24

      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/epssoft/eps
      real*8 egmin_eps
      real*8 eps
      character*2 sampling

      !! Parameters of the resonance
      real*8 M,G
      s = dot(p1+p2,p1+p2)

      Q_34(0) = 0d0
      Q_34(1) = 0d0
      Q_34(2) = 0d0
      Q_34(3) = 0d0

      w=1d0
      w_flat=1d0
      w_smpl=1d0
      n_smpl=1d0
      norm=1d0
      phsp=1d0
      !!******************************
      !! RF = Center of Mass  !!
      !!******************************
      !! Invariant mass of the virtual photon sampled as 1/Q_34^2

      if(igen.eq.0) then
         ! q1(0:3)=qph(1,0:3)
         ! q2(0:3)=qph(2,0:3)
         Q_34=p3+p4
         Q2_34=dot(Q_34,Q_34)
         E_34=Q_34(0)

         beta_e = p1(3)/p1(0)
         beta_34 = sqrt(1d0-Q2_34/(E_34**2))

         phi_34 = atan2(Q_34(2),Q_34(1))
         cos_34 = Q_34(3)/sqrt(abs(tridot(Q_34,Q_34)))
         cos_g2= q2(3)/q2(0)

         cos_3 = p3(3)/sqrt(abs(tridot(p3,p3)))
         phi_3 = atan2(p3(2),p3(1))

         phi_g2 = atan2(q2(2),q2(1))
      endif

      !! Parameters of the rho
      M = 0.77456d0
      G = 0.14832d0

      Qmin =(m3+m4)**2
      Qmax = s-2d0*sqrt(s)*egmin

      if(sampling.eq.'BW') then
         call sampling_BW_resonances(M,G,Qmin,Qmax,Q2_34,w_Q2_34,
     >     n_Q2_34,igen)
      else if(sampling.eq.'CO') then
         call sampling_energy(Qmin,Qmax,Q2_34,w_Q2_34,n_Q2_34,igen)
      endif

      w_smpl= w_smpl*w_Q2_34
      n_smpl = n_smpl*n_Q2_34
      ! print*,'w_Q2_34',w_Q2_34

      !! Energy of the virtual photon sampled as 1/E_34
      if(igen.eq.1) then
         call getrnd(csi,5)
      Emin = sqrt(Q2_34)
      Emax = (s+Q2_34)/(2d0*sqrt(s))
      E_34=Emin +(Emax-Emin)*csi(1)
      w_flat=w_flat*(Emax-Emin)

      ! call sampling_energy(emin,emax,E_34,w_E_34,n_E_34,igen)
      ! w_smpl = w_smpl*w_E_34
      ! n_smpl = n_smpl*n_E_34

      endif
      !! Jacobian because I'm generating the energy

      !! Cos(th_34) of the virtual photon sampled as 1/(1-beta_e^2 beta_34^2 cos^2(th_34))
      if(igen.eq.1) then
         beta_e = p1(3)/p1(0)
         beta_34 = sqrt(1d0-Q2_34/(E_34**2))
      endif
      cmin_34 = -1d0
      cmax_34 = 1d0


      call sampling_cos_invm_quad(Q2_34,p1(0),E_34,beta_e,beta_34,
     . cmin_34,cmax_34,cos_34,w_cos_34,n_cos_34,igen)
      w_smpl = w_smpl*w_cos_34
      n_smpl = n_smpl*n_cos_34
      ! print*,'w_cos_34',w_cos_34



      !! Cos(theta)_2 of photon 2 sampled as 1/(1+beta_e^2 cos^2(theta))
      cmin_g = -1d0
      cmax_g = 1d0
      call sampling_cos_collsq(beta_e,1d0,cmin_g,cmax_g,
     .                  cos_g2,w_cos_g2,n_cos_g2,igen)
      w_smpl = w_smpl*w_cos_g2
      n_smpl = n_smpl*n_cos_g2
      w=w_smpl
      norm=n_smpl

      if(igen.eq.1) then

         call getphi(csi(2),phi_34,w_phi_34)
         w_flat = w_flat*w_phi_34
c
         sin_34 = sqrt(1d0-cos_34**2)
         modQ34 = sqrt(E_34**2-Q2_34)
         Q_34(0) = E_34
         Q_34(1) = modQ34*sin_34*cos(phi_34)
         Q_34(2) = modQ34*sin_34*sin(phi_34)
         Q_34(3) = modQ34*cos_34

      !!*********************************************
      !! RF = Q_34 rest frame of the virtual photon
      !! I compute the decay g(Q_34) -> e-(p3) e+(p4)
      !!*********************************************

      !! At first I generate the cos(th_3) and phi_3 of one of the electrons
      !! NO sampling

         call getphi(csi(3),phi_3,w_phi_3)
         w_flat=w_flat*w_phi_3

         cos_3= -1d0 + 2d0*csi(4)
         w_flat=w_flat*2d0

         !! The virtual photon decays into e+e- pair

         ! cos_g= -1d0 + 2d0*csi(4)
         ! w_flat=w_flat*2d0

         sin_g2=sqrt(1d0-cos_g2**2)
         !! I compute the relative angle between q1 and Q_34
         cos_2_34 = sin_g2*sin_34*cos(phi_34)+ cos_g2*cos_34
         !! Now I can compute the energy of q1
         E_g2 = (s-2d0*sqrt(s)*E_34+Q2_34)
         E_g2 = E_g2 /(2d0*(sqrt(s)-E_34+modQ34*cos_2_34))
         !! Check if the energy is below maximum
         cond = E_g2.gt.0d0.and.E_g2.le.(s-Q2_34)/(2d0*sqrt(s))
         if (.not.cond) then
            icut = 1
            phsp=0d0
            return
         endif

         q2(0) = E_g2
         q2(1) = E_g2*sin_g2
         q2(2) = 0d0
         q2(3) = E_g2*cos_g2

               !! The trimomentum of q2 is fixed by the delta q2 = -q1-Q_34
         do i =1,3
            q1(i)=-q2(i)-Q_34(i)
         enddo

         !! q2 is massless, the energy is given by the momentum
         mod234=sqrt(abs(tridot(q2+Q_34,q2+Q_34)))
         q1(0) = mod234

         !! I have to rotate everything from the x-z plane
         call getphi(csi(5),phi_g2,w_phi_g2)
         w_flat = w_flat*w_phi_g2

         call rotation_xy(phi_g2,q1)
         call rotation_xy(phi_g2,q2)
         call rotation_xy(phi_g2,Q_34)


         !! The virtual photon decays into e+e- pair
         call dLips_2(Q_34,cos_3,phi_3,p3,m3,p4,m4,phsp_2,icut)

         !! 1/(2 (2 pi)^3)^3 coming from the integrals in dq1 dq2 dQ34
         phsp = (1d0/(2d0*(2d0*pi)**3)**3)

         !! 2->2 phase space
         phsp = phsp*phsp_2

         !! Jacobian of the delta^0 * change of variable form |Q_34| to E_34
         jacobian = modQ34*E_g2/(E_g2+ mod234 + modQ34*cos_2_34)
         phsp = phsp*jacobian

         !! (2pi)^4 coming from the overall delta
         !! (2pi)^3 coming from the Q^2_34 integral
         phsp = phsp*(2d0*pi)**4*(2d0*pi)**3
         phsp = phsp*w_flat!*w_smpl*n_smpl

         ! qph(1,0:3)=q1(0:3)
         ! qph(2,0:3)=q2(0:3)

      endif
      ! norm=norm*w_flat

      return
      end

      subroutine sampling_cos_invm(Q2,E1,E2,b1,b2,cmin,cmax,
     .                               cos,wgt,norm,igen)
      implicit none
      real*8 cos,wgt,cmin,cmax
      real*8 Q2,E1,E2,b1,b2
      real*8 bb,fac,norm,en,arg
      real*8 xi(1)
      real*8 logmax,logmin,EE
      real*8 ame,ammu,convfac,alpha,pi
      real*8 A,BBB,C
      integer igen
      common/parameters/ame,ammu,convfac,alpha,pi

      logmax = (Q2-2d0*E1*E2*(1d0-b1*b2*cmax))
      logmin = (Q2-2d0*E1*E2*(1d0-b1*b2*cmin))
      norm=1d0/(b1*b2*E1*E2)*(log(logmax/logmin))
      ! print*,'norm',norm

      A = Q2
      BBB = 2d0*E1*E2
      C = b1*b2
      if(igen.eq.1) then
         call getrnd(xi,1)
         arg = BBB*C*norm*xi(1)
         cos = 1d0/(BBB*C)*(BBB-A-exp(arg)*(A-BBB*(1d0-C*cmin)))
      else if(igen.eq.0) then
         cos=cos
      endif

      wgt = (A-BBB*(1-C*cos))
      return
      end

      subroutine sampling_cos_invm_quad(Q2,E1,E2,b1,b2,cmin,cmax,
     .                               cos,wgt,norm,igen)
      implicit none
      real*16 cos_q,wgt_q
      real*8 cos,wgt,cmin,cmax
      real*8 Q2,E1,E2,b1,b2,norm
      real*16 bb,fac,en,arg
      real*8 xi(1)
      real*16 logmax,logmin,EE
      real*8 ame,ammu,convfac,alpha,pi
      real*16 A,BBB,C,K,Kmin,Kmax
      integer igen
      common/parameters/ame,ammu,convfac,alpha,pi

      A = Q2*1q0
      BBB = 2q0*E1*E2
      C = b1*b2*1q0

      logmax = log(abs(A-BBB*(1q0-C*cmax)))
      logmin = log(abs(A-BBB*(1q0-C*cmin)))
      ! print*,'logmin',logmin


      Kmin = (A-BBB*(1q0-C*cmin))/(abs(A-BBB*(1q0-C*cmin)))
      Kmax = (A-BBB*(1q0-C*cmax))/(abs(A-BBB*(1q0-C*cmax)))
      norm=1q0/(BBB*C)*(-1q0*logmax + 1q0*logmin)

      if(igen.eq.1) then
         call getrnd(xi,1)
         K = norm*BBB*C*xi(1)*1q0 + Kmin*logmin
         cos_q = (-exp(-K)-A+BBB)/(BBB*C)
      else if(igen.eq.0) then
         cos_q=cos
      endif

      wgt_q = abs(A-BBB*(1q0-C*cos_q))
      wgt=wgt_q*1d0
      cos=cos_q*1d0
      return
      end

      subroutine rotation_xy(phi,p1)
      implicit none
      real*8 phi,p1,ptmp
      dimension p1(0:3),ptmp(0:3)
      real*8 c,s
      c=cos(phi)
      s=sin(phi)
      ptmp = p1
      p1(1) = ptmp(1)*c - ptmp(2)*s
      p1(2) = ptmp(1)*s + ptmp(2)*c

      return
      end

!!!  4,5,6,7) photon collinear to the pair direction
!!!  and other photon back to back wrt pair+ph jet
      subroutine CHN_2g_ISR_FSR(p1,p2,p3,m3,p4,m4,q1,q2,w,norm,
     .                       phsp,icut,sampling,angdip,igen)
      implicit none
      dimension p1(0:3),p2(0:3)
      dimension p3(0:3),p4(0:3),q1(0:3),q2(0:3)
      integer icut,i
      character*2 sampling,angdip
      real*8 p1,p2,p3,p4,q1,q2,w,m3,m4,phsp
      real*8 Q234,Q23
      dimension Q234(0:3),Q23(0:3)
      real*8 cmin,cmax
      common/coseni/cmax,cmin
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      real*8 E_gg_min
      common/pairscut/E_gg_min
      real*8 s
      real*8 tridot,dot
      external tridot,dot
      logical cond
      integer igen
      real*8 norm,xi(1),xi1(1)
      !! Variables for weight
      real*8 w_smpl,w_flat,w_cos_g1,n_cos_g1
      !! Variables for Q234 sampling
      real*8 Q234min,Q234max,Q2_234,w_Q2_234,n_Q2_234
      !! Variables for Q24 sampling
      real*8 Q23min,Q23max,Q2_23,w_Q2_23,n_Q2_23
      !! Routines needed for the generation of 6 angles
      external getrnd,getphi
      real*8 csi(6)
      !! Variables for angles generation
      real*8 cos234,cos234min,cos234max,phi234,w_phi234
      real*8 m234,m23
      real*8 cos4,cos4min,cos4max,phi4,w_phi4
      real*8 cos2,cos2min,cos2max,phi2,w_phi2
      !! 2->2 phasespaces
      real*8 phsp2_234_1,phsp2_24_4,phsp2_2_3
      !! CUTS
      real*8 cos_el,cos_ep,cos_g1,cos_g2
      real*8 w_cos234,n_cos234,beta_e
      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/epssoft/eps
      real*8 eps
      real*8 egmin_eps
      real*8 M,G
      real*8 Q_234
      dimension q_234(0:3)
      s = dot(p1+p2,p1+p2)
      w=1d0
      w_smpl=1d0
      w_flat=1d0
      norm=1d0
      phsp=1d0
      !! Initialization of the momenta of the virtual photon-fermions

      beta_e = sqrt(1d0-ame**2/p1(0)**2)
      if(igen.eq.0) then
         Q2_234=dot(q2+p3+p4,q2+p3+p4)
         Q2_23=dot(q2+p3,q2+p3)

         Q234=q2+p3+p4
         Q23=q2+p3
         cos234=Q234(3)/sqrt(abs(tridot(Q234,Q234)))
      endif

!! FIRST DECAY
!! p1+p2 -> q1 + Q234
!! I sample the invariant mass of the first fermion-gamma pair as 1/Q^2

      M = 0.77456d0
      G = 0.14832d0


      Q234min = (m3+m4)**2  !!! In reality it's s-2(sqrt(s)*E_1^max)
      Q234max = s*(1.d0-eps)       !!! The photon E_1^min = 0


      if(sampling.eq.'BW') then
        call sampling_BW_resonances(M,G,Q234min,Q234max,Q2_234,w_Q2_234,
     >     n_Q2_234,igen)

      else if(sampling.eq.'CO') then
         call sampling_energy_mxx(Q234min,Q234max,Q2_234,w_Q2_234,
     >        n_Q2_234,igen)

      else if(sampling.eq.'SC') then
         call sampling_prop(s,Q234min,Q234max,Q2_234,w_Q2_234,
     >        n_Q2_234,igen)

      else if(sampling.eq.'FL') then
         if(igen.eq.1) then
            call getrnd(xi,1)
            Q2_234 = Q234min + xi(1)*(Q234max-Q234min)
         endif

         w_Q2_234=1.d0
         n_Q2_234=1.d0

         w_flat = w_flat*(Q234max-Q234min)
      endif

      w_smpl = w_smpl* w_Q2_234
      norm   = norm *n_Q2_234
      m234=dsqrt(Q2_234)

!! SECOND DECAY
!! Q234 -> p4 + Q23
!! I sample the invariant mass of the second fermion-gamma pair as 1/Q^2
c$$$      Q23min = m3**2
c$$$      Q23max =(Q2_234)
c$$$      call sampling_energy_mxx(Q23min,Q23max,Q2_23,w_Q2_23,n_Q2_23,igen)

      Q23min=m3**2+eps*s/2.d0*(1-sqrt(1.d0-(2.d0*m3)**2/s))

!     Q23min=m3**2*(1.d0+1.d-10)
      Q23max =(Q2_234)
      call sampling_energy_mxx_sc(m3,Q23min,Q23max,Q2_23,w_Q2_23,n_Q2_23
     >     ,igen)

      m23=sqrt(Q2_23)

      w_smpl= w_smpl*w_Q2_23
      norm = norm*n_Q2_23


      if(angdip.eq.'co') then
         call sampling_cos_collsq(beta_e,1d0,-1d0,1d0,
     .        cos234,w_cos234,n_cos234,igen)

      else if(angdip.eq.'fl') then
         if(igen.eq.1) then
            call getrnd(xi1,1)
            cos234 = -1.d0 + 2.d0*xi1(1)
         endif
         w_cos234 = 1.d0
         n_cos234 = 1.d0
         w_flat  = w_flat *  2.d0

      endif

      w_smpl= w_smpl* w_cos234
      norm  = norm  * n_cos234


      w=w_smpl

      if(igen.eq.1) then

         call getrnd(csi,6)

         Q234(0)=0d0
         Q234(1)=0d0
         Q234(2)=0d0
         Q234(3)=0d0

         Q23(0)=0d0
         Q23(1)=0d0
         Q23(2)=0d0
         Q23(3)=0d0

c$$$         cos234min=-1d0
c$$$         cos234max=1d0
c$$$         cos234 = cos234min + (cos234max-cos234min)*csi(1)
c$$$         w_flat = w_flat * (cos234max-cos234min)

         call getphi(csi(2),phi234,w_phi234)
         w_flat = w_flat*w_phi234

         call dLips_2(p1+p2,cos234,phi234,q1,0.d0,Q234,m234,
     .               phsp2_234_1,icut)
c$$$         do i=1,3
c$$$            if(abs(q1(i))-q1(0).le.1.d-14) then
c$$$               phsp=0.d0
c$$$               w=0.d0
c$$$               icut=1
c$$$               return
c$$$            endif
c$$$         enddo
c$$$
         cos4min=-1d0
         cos4max=1d0
         cos4 = cos4min + (cos4max-cos4min)*csi(3)
         w_flat = w_flat*(cos4max-cos4min)

         call getphi(csi(4),phi4,w_phi4)
         w_flat = w_flat*w_phi4

         call dLips_2(Q234,cos4,phi4,Q23,m23,p4,m4,phsp2_24_4,icut)

         cos2min=-1d0
         cos2max=1d0
         cos2 = cos2min + (cos2max-cos2min)*csi(5)
         w_flat = w_flat * (cos2max-cos2min)

         call getphi(csi(6),phi2,w_phi2)
         w_flat = w_flat*w_phi2

         call dLips_2(Q23,cos2,phi2,q2,0d0,p3,m3,phsp2_2_3,icut)

         !! 2pis -> 4 coming from overall delta, 2x3 coming from Q^2 generation
         phsp=(2d0*pi)**4*(2d0*pi)**6
         phsp=phsp*phsp2_234_1*phsp2_24_4*phsp2_2_3
         phsp=phsp*w_flat!*w_smpl*norm

c$$$         if(q2(0).ge.q1(0)) then
c$$$            phsp=0.d0
c$$$            w=0.d0
c$$$            icut=1
c$$$         else
c$$$            phsp=2.d0*phsp
c$$$         endif

      endif


      return
      end

      subroutine CHN_ng_soft_ISR(ng,p1,p2,p3,m3,p4,m4,
     . qph,w,norm,phsp,icut,sampling,angdip,igen)
*******************************************************************
      implicit none
      dimension p1(0:3),p2(0:3),mom_cons(0:3)
      dimension p3(0:3),p4(0:3),Q_34(0:3),q1(0:3),q2(0:3)
      real*8 Q_34,mom_cons
      integer icut,ng
      real*8 p1,p2,p3,p4,q1,q2,w,norm
      real*8 Qmin,Qmax,emax
      real*8 cmin_34,cmax_34,cmin_g,cmax_g,sin_ng,suminc
      real*8 cmax,cmin,sini,sinj,sinng,sumij,sumin,sumen,sumng
      real*8 qph(40,0:3),En(40),qcos(40),qphi(40),cosij(40,40)
      real*8 qval(40,4)
      common/coseni/cmax,cmin
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      real*8 s
      real*8 tridot,dot
      external tridot,dot
      real*8 mod234,phsp,phsp_2
      real*8 m3,m4
      logical cond
      integer igen

      !! Weights: flat and sampled
      real*8 w_flat, w_smpl

      !! Variables of Q34
      real*8 Q2_34,E_34,cos_34,sin_34,phi_34,modQ34
      real*8 beta_e,beta_34

      !! Weights of Q34
      real*8 w_Q2_34,w_E_34,w_cos_34,w_phi_34

      !! Norms of Q34
      real*8 n_Q2_34,n_E_34,n_cos_34

      !! Variables of the e+e- pair
      real*8 cos_3,phi_3,w_phi_3

      !! random numbers
      external getrnd
      external getphi
      integer i,j
      real*8 csi(40),xi(2),xi1(1)

      !! Variables for born photons
      real*8 cos_g1,cos_g2,sin_g2,cos_2_34,E_g2
      real*8 w_cos_g2,n_cos_g2,phi_g2,w_phi_g2
      real*8 w_cos_g1,n_cos_g1,phi_g1,w_phi_g1

      !! Rotation
      external rotation_xy
      real*8 jacobian

      real*8 var
      real*8 eps
      common/epssoft/eps

      external dLips_2

      !! CUTS
      real*8 cos_el,cos_ep

      real*16 b1q,b2q,Qmaxq,Qminq

      !! MULTICHANNEL SAMPLING
      real*8 n_smpl
      real*8 w_1,w_2,Q2_13,Q2_24
      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      character*2 sampling,angdip
      real*8 cos_12,sin_g1
      real*8 E_2,w_E_2,n_E_2

      !! Parameters of the resonance
      real*8 M,G
      s = dot(p1+p2,p1+p2)

      Q_34(0) = 0d0
      Q_34(1) = 0d0
      Q_34(2) = 0d0
      Q_34(3) = 0d0

      w=1d0
      w_flat=1d0
      w_smpl=1d0
      n_smpl=1d0
      norm=1d0
      phsp=1d0
      !!******************************
      !! RF = Center of Mass  !!
      !!******************************
      !! Invariant mass of the virtual photon sampled as 1/Q_34^2
      if(igen.eq.0) then
         Q2_34=dot(p3+p4,p3+p4)

         do i=1,ng-1
            En(i)=qph(i,0)
         enddo

         beta_e = p1(3)/p1(0)
         do i=1,ng
            qcos(i)=qph(i,3)/qph(i,0)
         enddo
      endif

      if(igen.eq.1) then
         beta_e = p1(3)/p1(0)
      endif


      !! Parameters of the rho
      M = 0.77456d0
      G = 0.14832d0

      !! I generate the invariant mass of the p3+p4 pair
      Qmin =(m3+m4)**2
      Qmax = s-2d0*sqrt(s)*egmin

      if(sampling.eq.'BW') then
         call sampling_BW_resonances(M,G,Qmin,Qmax,Q2_34,w_Q2_34,
     >     n_Q2_34,igen)

      else if(sampling.eq.'CO') then
         call sampling_energy_mxx(Qmin,Qmax,Q2_34,w_Q2_34,n_Q2_34,igen)

      else if(sampling.eq.'SC') then
         call sampling_prop(s,Qmin,Qmax,Q2_34,w_Q2_34,n_Q2_34,igen)

      else if(sampling.eq.'FL') then
         if(igen.eq.1) then
            call getrnd(xi,1)
            Q2_34 = Qmin + xi(1)*(Qmax-Qmin)
         endif

         w_Q2_34=1.d0
         n_Q2_34=1.d0

         w_flat = w_flat*(Qmax-Qmin)
      endif

      w_smpl = w_smpl*w_Q2_34
      n_smpl = n_smpl*n_Q2_34

c$$$
c$$$      call getrnd(xi,4)
c$$$      Q2_34=Qmin+xi(1)*(Qmax-Qmin)
c$$$      w_smpl=w_smpl*(Qmax-Qmin)

!! I generate the energy of the photon 2 as 1/E_2
      do i=1,ng-1

         Emin=eps*sqrt(s)/2d0
         Emax=sqrt(s)/2d0

         call sampling_energy(Emin,Emax,En(i),w_E_2,n_E_2,igen)

!         print*,'EN',En(i)
!         print*,'peso',w_E_2
         w_smpl = w_smpl*w_E_2
         n_smpl = n_smpl*n_E_2

      enddo
      !! I generate cos_1 and cos_2 of the two photons as collinear
!! Sampling with (1-b^2 cos^2)

      cmin_g = -1d0
      cmax_g = 1d0
      do i=1,ng-1

         call sampling_cos_collsq(beta_e,1d0,cmin_g,cmax_g,
     .        qcos(i),w_cos_g1,n_cos_g1,igen)


         w_smpl = w_smpl*w_cos_g1
         n_smpl = n_smpl*n_cos_g1

      enddo
!!!until now I have generated 4 sampled variables
      w=w*w_smpl
      norm=n_smpl

*************LAST PHOTON FLAT
      if(angdip.eq.'co') then
         call sampling_cos_collsq(beta_e,1d0,-1d0,1d0,
     .        qcos(ng),w_cos_g1,n_cos_g1,igen)

      else if(angdip.eq.'fl') then
         if(igen.eq.1) then
            call getrnd(xi1,1)
            qcos(ng) = -1.d0 + 2.d0*xi1(1)
         endif
         w_cos_g1 = 1.d0
         n_cos_g1 = 1.d0
         w_flat  = w_flat *  2.d0

      endif

      w = w*w_cos_g1
      norm = norm*n_cos_g1
c$$$
c$$$      if(igen.eq.1) then
c$$$         call getrnd(xi1,1)
c$$$         qcos(ng)=-1.d0+2.d0*xi1(1)
c$$$      endif
c$$$
c$$$      w_flat=w_flat*2.d0


      if(igen.eq.1) then

         call getrnd(csi,40)

         do i=1,ng
!! Generating the azimuths of 1 and 2 flat
            call getphi(csi(i),phi_g1,w_phi_g1)
            w_flat = w_flat*w_phi_g1
            qphi(i)= phi_g1
         enddo

!! At this point I have the cosines and all the angles. I can calculate the momenta of the first n-1 photon
         do i=1,ng-1

            sini=sqrt(1d0-qcos(i)**2)

            qph(i,0)=En(i)
            qph(i,1)=En(i)*sini*cos(qphi(i))
            qph(i,2)=En(i)*sini*sin(qphi(i))
            qph(i,3)=En(i)*qcos(i)

         enddo

         do i=1,ng
            do j=1,ng
              sini=dsqrt(1.d0-qcos(i)**2)
              sinj=dsqrt(1.d0-qcos(j)**2)
              cosij(i,j)= qcos(i)*qcos(j)
              cosij(i,j)= cosij(i,j)+sini*cos(qphi(i))*sinj*cos(qphi(j))
              cosij(i,j)= cosij(i,j)+sini*sin(qphi(i))*sinj*sin(qphi(j))
            enddo
         enddo

******QUI ORA RICAVO K_N E DI CONSEGUENZA Q_34
         sumen=0.d0
         do i=1,ng-1
            sumen=sumen+qph(i,0)
         enddo

         sumij=0.d0
         do i=1,ng-1
            do j=1,ng-1
               sumij=sumij+qph(i,0)*qph(j,0)*(1.d0-cosij(i,j))
            enddo
         enddo

         sumin=0.d0
         do i=1,ng-1
            sumin=sumin+qph(i,0)*(1.d0-cosij(i,ng))
         enddo

         qph(ng,0)=s-Q2_34-2.d0*sqrt(s)*sumen+sumij
         qph(ng,0)=qph(ng,0)/(2.d0*(sqrt(s)-sumin))
         if(qph(ng,0).le.0.d0) then
            icut=1
            phsp=0.d0
            w=0.d0
            return
         endif

         sin_ng=dsqrt(1.d0-qcos(ng)**2)
         qph(ng,1)=qph(ng,0)*sin_ng*cos(qphi(ng))
         qph(ng,2)=qph(ng,0)*sin_ng*sin(qphi(ng))
         qph(ng,3)=qph(ng,0)*qcos(ng)

         Q_34(0)=sqrt(s)
         Q_34(1)=0.d0
         Q_34(2)=0.d0
         Q_34(3)=0.d0

         do i=1,ng
            Q_34(0)=Q_34(0)-qph(i,0)
            do j=1,3
               Q_34(j)=Q_34(j)-qph(i,j)
            enddo
         enddo
         if(Q_34(0).le.0.d0) then
            icut=1
            phsp=0.d0
            w=0.d0
            return
         endif

c$$$  print*,Q_34

         call getrnd(xi,2)

         call getphi(xi(1),phi_3,w_phi_3)
         w_flat=w_flat*w_phi_3

         cos_3= -1d0 + 2d0*xi(2)
         w_flat=w_flat*2d0


         !! The virtual photon decays into e+e- pair
         call dLips_2(Q_34,cos_3,phi_3,p3,m3,p4,m4,phsp_2,icut)

!        ! 1/(2 (2 pi)^3)^3 coming from the integrals in dq1 dq2 dQ34
         phsp = (1d0/(2d0*(2d0*pi)**3)**(float(ng)+1.d0))

         !! 2->2 phase space
         phsp = phsp*phsp_2

         !! Jacobian of the delta^0 * change of variable form |Q_34| to E_34
         suminc = 0.d0
         do i=1,ng-1
            suminc=suminc+qph(i,0)*cosij(i,ng)
         enddo

         jacobian = 1.d0
         do i=1,ng
            jacobian=jacobian*qph(i,0)
         enddo

         jacobian = jacobian/(Q_34(0)+qph(ng,0)+suminc)

         phsp = phsp*jacobian

         !! (2pi)^4 coming from the overall delta
         !! (2pi)^3 coming from the Q^2_34 integral
         phsp = phsp*(2d0*pi)**4*(2d0*pi)**3
         phsp = phsp*w_flat!*w_smpl*n_smpl

      endif

c$$$      call prop_value(p1,p2,p3,p4,qph,ng,qval)
c$$$      cond=.false.
c$$$      do i=1,ng-1
c$$$         if(qval(ng).le.qval(i)) then
c$$$            cond=.true.
c$$$         endif
c$$$      enddo

      cond=.false.
      do i=1,ng-1
         if(qph(ng,0).le.qph(i,0)) then
            cond=.true.
         endif
      enddo

      if(cond) then
         phsp=0.d0
         icut=1
         w=0.d0
      else
         phsp=phsp*float(ng)
      endif

****************************
!      w=w_Q2_34
****************************
! norm=norm*w_flat
      return
      end

********************


      subroutine CHN_ng_flat(ng,p1,p2,p3,m3,p4,m4,
     . qph,w,norm,phsp,icut,igen)
*******************************************************************
      implicit none
      dimension p1(0:3),p2(0:3),mom_cons(0:3)
      dimension p3(0:3),p4(0:3),Q_34(0:3),q1(0:3),q2(0:3)
      real*8 Q_34,mom_cons
      integer icut,ng
      real*8 p1,p2,p3,p4,q1,q2,w,norm
      real*8 Qmin,Qmax,emax
      real*8 cmin_34,cmax_34,cmin_g,cmax_g,sin_ng,suminc
      real*8 cmax,cmin,sini,sinj,sinng,sumij,sumin,sumen,sumng
      real*8 qph(40,0:3),En(40),qcos(40),qphi(40),cosij(40,40)
      common/coseni/cmax,cmin
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      real*8 s
      real*8 tridot,dot
      external tridot,dot
      real*8 mod234,phsp,phsp_2
      real*8 m3,m4
      logical cond
      integer igen

      !! Weights: flat and sampled
      real*8 w_flat, w_smpl

      !! Variables of Q34
      real*8 Q2_34,E_34,cos_34,sin_34,phi_34,modQ34
      real*8 beta_e,beta_34

      !! Weights of Q34
      real*8 w_Q2_34,w_E_34,w_cos_34,w_phi_34

      !! Norms of Q34
      real*8 n_Q2_34,n_E_34,n_cos_34

      !! Variables of the e+e- pair
      real*8 cos_3,phi_3,w_phi_3

      !! random numbers
      external getrnd
      external getphi
      integer i,j
      real*8 csi(40),xi(2),xi1(40),xi2(1),xi3(40),xi4(40)

      !! Variables for born photons
      real*8 cos_g1,cos_g2,sin_g2,cos_2_34,E_g2
      real*8 w_cos_g2,n_cos_g2,phi_g2,w_phi_g2
      real*8 w_cos_g1,n_cos_g1,phi_g1,w_phi_g1

      !! Rotation
      external rotation_xy
      real*8 jacobian

      real*8 var
      real*8 eps
      common/epssoft/eps

      external dLips_2

      !! CUTS
      real*8 cos_el,cos_ep

      real*16 b1q,b2q,Qmaxq,Qminq

      !! MULTICHANNEL SAMPLING
      real*8 n_smpl
      real*8 w_1,w_2,Q2_13,Q2_24
      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      character*2 sampling
      real*8 cos_12,sin_g1
      real*8 E_2,w_E_2,n_E_2

      !! Parameters of the resonance
      real*8 M,G
      s = dot(p1+p2,p1+p2)

      Q_34(0) = 0d0
      Q_34(1) = 0d0
      Q_34(2) = 0d0
      Q_34(3) = 0d0

      w=1d0
      w_flat=1d0
      w_smpl=1d0
      n_smpl=1d0
      norm=1d0
      phsp=1d0
      !!******************************
      !! RF = Center of Mass  !!
      !!******************************
      !! Invariant mass of the virtual photon sampled as 1/Q_34^2
      if(igen.eq.0) then
         Q2_34=dot(p3+p4,p3+p4)

         do i=1,ng-1
            En(i)=qph(i,0)
         enddo

         beta_e = p1(3)/p1(0)
         do i=1,ng
            qcos(i)=qph(i,3)/qph(i,0)
         enddo
      endif

      if(igen.eq.1) then
         beta_e = p1(3)/p1(0)
      endif


      if(igen.eq.1) then

!! I generate the invariant mass of the p3+p4 pair
         Qmin =(m3+m4)**2
         Qmax = s-2d0*sqrt(s)*egmin

         call getrnd(xi2,1)

         Q2_34=Qmin+xi2(1)*(Qmax-Qmin)

         w_flat = w_flat*(Qmax-Qmin)

         call getrnd(xi3,40)

!     ! I generate the energy of the photon 2 as 1/E_2
         do i=1,ng-1

            Emin=eps*sqrt(s)/2d0
            Emax=sqrt(s)/2d0

            EN(i)=Emin+xi3(i)*(Emax-Emin)
!     print*,'peso',w_E_2
            w_flat = w_flat*(Emax-Emin)
         enddo
!! I generate cos_1 and cos_2 of the two photons as collinear
!     ! Sampling with (1-b^2 cos^2)

         cmin_g = -1d0
         cmax_g = 1d0
         call getrnd(xi4,40)

         do i=1,ng
            qcos(i)=-1.d0+2.d0*xi4(i)

            w_flat=w_flat*2.d0

         enddo

         call getrnd(csi,40)

         do i=1,ng
!! Generating the azimuths of 1 and 2 flat
            call getphi(csi(i),phi_g1,w_phi_g1)
            w_flat = w_flat*w_phi_g1
            qphi(i)= phi_g1
         enddo

!! At this point I have the cosines and all the angles. I can calculate the momenta of the first n-1 photon
         do i=1,ng-1

            sini=sqrt(1d0-qcos(i)**2)

            qph(i,0)=En(i)
            qph(i,1)=En(i)*sini*cos(qphi(i))
            qph(i,2)=En(i)*sini*sin(qphi(i))
            qph(i,3)=En(i)*qcos(i)

         enddo

         do i=1,ng
            do j=1,ng
              sini=dsqrt(1.d0-qcos(i)**2)
              sinj=dsqrt(1.d0-qcos(j)**2)
              cosij(i,j)= qcos(i)*qcos(j)
              cosij(i,j)= cosij(i,j)+sini*cos(qphi(i))*sinj*cos(qphi(j))
              cosij(i,j)= cosij(i,j)+sini*sin(qphi(i))*sinj*sin(qphi(j))
            enddo
         enddo

******QUI ORA RICAVO K_N E DI CONSEGUENZA Q_34
         sumen=0.d0
         do i=1,ng-1
            sumen=sumen+qph(i,0)
         enddo

         sumij=0.d0
         do i=1,ng-1
            do j=1,ng-1
               sumij=sumij+qph(i,0)*qph(j,0)*(1.d0-cosij(i,j))
            enddo
         enddo

         sumin=0.d0
         do i=1,ng-1
            sumin=sumin+qph(i,0)*(1.d0-cosij(i,ng))
         enddo

         qph(ng,0)=s-Q2_34-2.d0*sqrt(s)*sumen+sumij
         qph(ng,0)=qph(ng,0)/(2.d0*(sqrt(s)-sumin))
         if(qph(ng,0).le.0.d0) then
            icut=1
            phsp=0.d0
            w=0.d0
            return
         endif

         sin_ng=dsqrt(1.d0-qcos(ng)**2)
         qph(ng,1)=qph(ng,0)*sin_ng*cos(qphi(ng))
         qph(ng,2)=qph(ng,0)*sin_ng*sin(qphi(ng))
         qph(ng,3)=qph(ng,0)*qcos(ng)

         Q_34(0)=sqrt(s)
         Q_34(1)=0.d0
         Q_34(2)=0.d0
         Q_34(3)=0.d0

         do i=1,ng
            Q_34(0)=Q_34(0)-qph(i,0)
            do j=1,3
               Q_34(j)=Q_34(j)-qph(i,j)
            enddo
         enddo
         if(Q_34(0).le.0.d0) then
            icut=1
            phsp=0.d0
            w=0.d0
            return
         endif

c$$$  print*,Q_34

         call getrnd(xi,2)

         call getphi(xi(1),phi_3,w_phi_3)
         w_flat=w_flat*w_phi_3

         cos_3= -1d0 + 2d0*xi(2)
         w_flat=w_flat*2d0


         !! The virtual photon decays into e+e- pair
         call dLips_2(Q_34,cos_3,phi_3,p3,m3,p4,m4,phsp_2,icut)
!        ! 1/(2 (2 pi)^3)^3 coming from the integrals in dq1 dq2 dQ34
         phsp = (1d0/(2d0*(2d0*pi)**3)**(ng+1.d0))
         !! 2->2 phase space
         phsp = phsp*phsp_2
         !! Jacobian of the delta^0 * change of variable form |Q_34| to E_34
         suminc = 0.d0
         do i=1,ng-1
            suminc=suminc+qph(i,0)*cosij(i,ng)
         enddo

         jacobian = 1.d0
         do i=1,ng

            jacobian=jacobian*qph(i,0)
         enddo
         jacobian = jacobian/(Q_34(0)+qph(ng,0)+suminc)

         phsp = phsp*jacobian
         !! (2pi)^4 coming from the overall delta
         !! (2pi)^3 coming from the Q^2_34 integral
         phsp = phsp*(2d0*pi)**4*(2d0*pi)**3
         phsp = phsp*w_flat!*w_smpl*n_smpl

      endif

      cond=.false.
      do i=1,ng-1
         if(qph(ng,0).le.qph(i,0)) then
            cond=.true.
         endif
      enddo

      if(cond) then
         phsp=0.d0
         icut=1
         w=0.d0
         return
      else
         phsp=phsp*float(ng)
      endif
!     print*,norm
!     norm=norm*w_flat
      return
      end

********************

      subroutine CHN_ng_ISR_FSR(ng,p1,p2,p3,m3,p4,m4,
     . qph,w,norm,phsp,icut,sampling,angdip,igen)
*******************************************************************
      implicit none
      dimension p1(0:3),p2(0:3),mom_cons(0:3)
      dimension p3(0:3),p4(0:3),Q_34(0:3),q1(0:3),q2(0:3)
      real*8 Q_34,mom_cons
      integer icut,ng,ngi
      real*8 p1,p2,p3,p4,q1,q2,w,norm
      real*8 Qmin,Qmax,emax
      real*8 cmin_34,cmax_34,cmin_g,cmax_g,sin_ng,suminc
      real*8 cmax,cmin,sini,sinj,sinng,sumij,sumin,sumen,sumng
      real*8 qph(40,0:3),En(40),qcos(40),qphi(40),cosij(40,40)
      real*8 qval(40,4),Q23(0:3)
      common/coseni/cmax,cmin
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      real*8 s
      real*8 tridot,dot
      external tridot,dot
      real*8 mod234,phsp,phsp_2
      real*8 m3,m4
      logical cond
      integer igen

      real*8 m23,Q2_23, Q23min,Q23Max, W_q2_23,n_q2_23
      real*8 phsp2_2_3,phsp2_24_4
      real*8 cos2,w_cos2,cos4,w_cos4,phi4,w_phi4,phi2,w_phi2
!! Weights: flat and sampled
      real*8 w_flat, w_smpl

      !! Variables of Q34
      real*8 Q2_34,E_34,cos_34,sin_34,phi_34,modQ34
      real*8 beta_e,beta_34

      !! Weights of Q34
      real*8 w_Q2_34,w_E_34,w_cos_34,w_phi_34

      !! Norms of Q34
      real*8 n_Q2_34,n_E_34,n_cos_34

      !! Variables of the e+e- pair
      real*8 cos_3,phi_3,w_phi_3

      !! random numbers
      external getrnd
      external getphi
      integer i,j
      real*8 csi(40),xi(2),xi1(1),eta(4)

      !! Variables for born photons
      real*8 cos_g1,cos_g2,sin_g2,cos_2_34,E_g2
      real*8 w_cos_g2,n_cos_g2,phi_g2,w_phi_g2
      real*8 w_cos_g1,n_cos_g1,phi_g1,w_phi_g1

      !! Rotation
      external rotation_xy
      real*8 jacobian

      real*8 var
      real*8 eps
      common/epssoft/eps

      external dLips_2

      !! CUTS
      real*8 cos_el,cos_ep

      real*16 b1q,b2q,Qmaxq,Qminq

      !! MULTICHANNEL SAMPLING
      real*8 n_smpl
      real*8 w_1,w_2,Q2_13,Q2_24
      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      character*2 sampling,angdip
      real*8 cos_12,sin_g1
      real*8 E_2,w_E_2,n_E_2

      !! Parameters of the resonance
      real*8 M,G
      s = dot(p1+p2,p1+p2)

      Q_34(0) = 0d0
      Q_34(1) = 0d0
      Q_34(2) = 0d0
      Q_34(3) = 0d0

      w=1d0
      w_flat=1d0
      w_smpl=1d0
      n_smpl=1d0
      norm=1d0
      phsp=1d0
      !!******************************
      !! RF = Center of Mass  !!
      !!******************************
      !! Invariant mass of the virtual photon sampled as 1/Q_34^2
      if(igen.eq.0) then
         Q2_23=dot(qph(ng,:)+p3,qph(ng,:)+p3)

         Q_34=qph(ng,:)+p3+p4
         Q23=qph(ng,:)+p3

!        cos234=Q234(3)/sqrt(abs(tridot(Q234,Q234)))

         Q2_34=dot(p3+p4+qph(ng,:),p3+p4+qph(ng,:))

         do i=1,ng
            En(i)=qph(i,0)
         enddo

         beta_e = p1(3)/p1(0)
         do i=1,ng
            qcos(i)=qph(i,3)/qph(i,0)
         enddo
      endif

      if(igen.eq.1) then
         beta_e = p1(3)/p1(0)
      endif

      ngi=ng-1
      !! Parameters of the rho
      M = 0.77456d0
      G = 0.14832d0

      !! I generate the invariant mass of the p3+p4 pair
      Qmin =(m3+m4)**2
      Qmax = s*(1.d0-eps)

      if(sampling.eq.'BW') then
         call sampling_BW_resonances(M,G,Qmin,Qmax,Q2_34,w_Q2_34,
     >     n_Q2_34,igen)

      else if(sampling.eq.'CO') then
         call sampling_energy_mxx(Qmin,Qmax,Q2_34,w_Q2_34,n_Q2_34,igen)

      else if(sampling.eq.'SC') then
         call sampling_prop(s,Qmin,Qmax,Q2_34,w_Q2_34,n_Q2_34,igen)

      else if(sampling.eq.'FL') then
         if(igen.eq.1) then
            call getrnd(xi,1)
            Q2_34 = Qmin + xi(1)*(Qmax-Qmin)
         endif

         w_Q2_34=1.d0
         n_Q2_34=1.d0

         w_flat = w_flat*(Qmax-Qmin)
      endif

      w_smpl = w_smpl*w_Q2_34
      n_smpl = n_smpl*n_Q2_34

!! SECOND DECAY
!! Q234 -> p4 + Q23
!! I sample the invariant mass of the second fermion-gamma pair as 1/Q^2
c$$$      Q23min = m3**2
c$$$      Q23max =(Q2_234)
c$$$      call sampling_energy_mxx(Q23min,Q23max,Q2_23,w_Q2_23,n_Q2_23,igen)

      Q23min=m3**2+eps*s/2.d0*(1-sqrt(1.d0-(2.d0*m3)**2/s))

      Q23max =(Q2_34)
      call sampling_energy_mxx_sc(m3,Q23min,Q23max,Q2_23,w_Q2_23,n_Q2_23
     >     ,igen)

      m23=sqrt(Q2_23)


      w_smpl=w_smpl*w_Q2_23
      n_smpl=n_smpl*n_Q2_23

!! I generate the energy of the photon 2 as 1/E_2
      do i=1,ngi-1

         Emin=eps*sqrt(s)/2d0
         Emax=sqrt(s)/2d0

c$$$         call sampling_energy(Emin,Emax,En(i),w_E_2,n_E_2,igen)
c$$$         if(abs(p3(0)/0.49511841186217359-1.d0).le.1.d-8) then
c$$$            print*,'peso en',w_E_2
c$$$         endif
c$$$         if(abs(p4(0)/0.49511841186217359-1.d0).le.1.d-8) then
c$$$            print*,'peso en',w_E_2
c$$$         endif

         w_smpl = w_smpl*w_E_2
         n_smpl = n_smpl*n_E_2

      enddo
      !! I generate cos_1 and cos_2 of the two photons as collinear
!! Sampling with (1-b^2 cos^2)

      cmin_g = -1d0
      cmax_g = 1d0
      do i=1,ngi-1

         call sampling_cos_collsq(beta_e,1d0,cmin_g,cmax_g,
     .        qcos(i),w_cos_g1,n_cos_g1,igen)

c$$$         if(abs(p3(0)/0.49511841186217359-1.d0).le.1.d-8) then
c$$$            print*,'peso ang',w_cos_g1
c$$$         endif
c$$$         if(abs(p4(0)/0.49511841186217359-1.d0).le.1.d-8) then
c$$$            print*,'peso ang',w_cos_g1
c$$$         endif


         w_smpl = w_smpl*w_cos_g1
         n_smpl = n_smpl*n_cos_g1

      enddo
!!!until now I have generated 4 sampled variables
      w=w*w_smpl
      norm=n_smpl

*************LAST PHOTON

      if(angdip.eq.'co') then
         call sampling_cos_collsq(beta_e,1d0,-1d0,1d0,
     .        qcos(ngi),w_cos_g1,n_cos_g1,igen)

      else if(angdip.eq.'fl') then
         if(igen.eq.1) then
            call getrnd(xi1,1)
            qcos(ngi) = -1.d0 + 2.d0*xi1(1)
         endif
         w_cos_g1 = 1.d0
         n_cos_g1 = 1.d0
         w_flat  = w_flat *  2.d0

      endif


c$$$      if(abs(p3(0)/0.49511841186217359-1.d0).le.1.d-8) then
c$$$         print*,'peso 23',w_q2_23
c$$$         print*,'peso n-1 phot',w_cos_g1
c$$$         print*,'peso q2_34',w_q2_34,sampling
c$$$      endif
c$$$      if(abs(p4(0)/0.49511841186217359-1.d0).le.1.d-8) then
c$$$         print*,'peso 23',w_q2_23
c$$$         print*,'peso n-1 phot',w_cos_g1
c$$$         print*,'peso q2_34',w_q2_34,sampling
c$$$      endif


      w = w*w_cos_g1
      norm = norm*n_cos_g1

      if(igen.eq.1) then

         call getrnd(csi,40)

         do i=1,ngi
!! Generating the azimuths of 1 and 2 flat
            call getphi(csi(i),phi_g1,w_phi_g1)
            w_flat = w_flat*w_phi_g1
            qphi(i)= phi_g1
         enddo

!! At this point I have the cosines and all the angles. I can calculate the momenta of the first n-1 photon
         do i=1,ngi-1

            sini=sqrt(1d0-qcos(i)**2)

            qph(i,0)=En(i)
            qph(i,1)=En(i)*sini*cos(qphi(i))
            qph(i,2)=En(i)*sini*sin(qphi(i))
            qph(i,3)=En(i)*qcos(i)

         enddo


         do i=1,ngi
            do j=1,ngi
              sini=dsqrt(1.d0-qcos(i)**2)
              sinj=dsqrt(1.d0-qcos(j)**2)
              cosij(i,j)= qcos(i)*qcos(j)
              cosij(i,j)= cosij(i,j)+sini*cos(qphi(i))*sinj*cos(qphi(j))
              cosij(i,j)= cosij(i,j)+sini*sin(qphi(i))*sinj*sin(qphi(j))
            enddo
         enddo

******QUI ORA RICAVO K_N E DI CONSEGUENZA Q_34
         sumen=0.d0
         do i=1,ngi-1
            sumen=sumen+qph(i,0)
         enddo

         sumij=0.d0
         do i=1,ngi-1
            do j=1,ngi-1
               sumij=sumij+qph(i,0)*qph(j,0)*(1.d0-cosij(i,j))
            enddo
         enddo

         sumin=0.d0
         do i=1,ngi-1
            sumin=sumin+qph(i,0)*(1.d0-cosij(i,ngi))
         enddo

         qph(ngi,0)=s-Q2_34-2.d0*sqrt(s)*sumen+sumij
         qph(ngi,0)=qph(ngi,0)/(2.d0*(sqrt(s)-sumin))

         if(qph(ngi,0).le.0.d0) then
            icut=1
            phsp=0.d0
            w=0.d0
            return
         endif

         sin_ng=dsqrt(1.d0-qcos(ngi)**2)
         qph(ngi,1)=qph(ngi,0)*sin_ng*cos(qphi(ngi))
         qph(ngi,2)=qph(ngi,0)*sin_ng*sin(qphi(ngi))
         qph(ngi,3)=qph(ngi,0)*qcos(ngi)

         Q_34(0)=sqrt(s)
         Q_34(1)=0.d0
         Q_34(2)=0.d0
         Q_34(3)=0.d0

         do i=1,ngi
            Q_34(0)=Q_34(0)-qph(i,0)
            do j=1,3
               Q_34(j)=Q_34(j)-qph(i,j)
            enddo
         enddo
         if(Q_34(0).le.0.d0) then
            icut=1
            phsp=0.d0
            w=0.d0
            return
         endif

***    AT THIS POINT I  HAVE GENERATED N-1 PHOTONS, CHECKED MOM CONSERVATION
***    NOW I HAVE TO DECAY THE Q_34 IN P3,P4, Q(NG)

         call getrnd(eta,4)
         cos4 = -1.d0 + 2.d0*eta(1)
         w_flat = w_flat*2.d0

         call getphi(eta(2),phi4,w_phi4)
         w_flat = w_flat*w_phi4

         call dLips_2(Q_34,cos4,phi4,Q23,m23,p4,m4,phsp2_24_4,icut)

         cos2 = -1.d0 +	2.d0*eta(3)
         w_flat = w_flat * 2.d0

         call getphi(eta(4),phi2,w_phi2)
         w_flat = w_flat*w_phi2

         call dLips_2(Q23,cos2,phi2,qph(ng,:),0d0,p3,m3,phsp2_2_3,icut)


         if(abs(p3(0)/0.49511841186217359-1.d0).le.1.d-8) then
            print*,'IIIIIIIN, peso 23',w_q2_23,sampling,angdip
         endif
         if(abs(p4(0)/0.49511841186217359-1.d0).le.1.d-8) then
            print*,'IIIIIIIN, peso 23',w_q2_23,sampling,angdip
         endif

!        ! 1/(2 (2 pi)^3)^3 coming from the integrals in dq1 dq2 dQ34
         phsp = (1d0/(2d0*(2d0*pi)**3))**(float(ng))

         !! 2->2 phase space
         phsp = phsp*phsp2_24_4*phsp2_2_3

         !! Jacobian of the delta^0 * change of variable form |Q_34| to E_34
         suminc = 0.d0
         do i=1,ngi-1
            suminc=suminc+qph(i,0)*cosij(i,ngi)
         enddo

         jacobian = 1.d0
         do i=1,ngi
            jacobian=jacobian*qph(i,0)
         enddo

         jacobian = jacobian/(Q_34(0)+qph(ngi,0)+suminc)

         phsp = phsp*jacobian

         !! (2pi)^4 coming from the overall delta
         !! (2pi)^3 coming from the Q^2_34 integral
         phsp = phsp*(2d0*pi)**4*(2d0*pi)**6
         phsp = phsp*w_flat!*w_smpl*n_smpl
      endif

      qval=0.d0
      call prop_value(2,p1,p2,p3,p4,qph,ng,qval)
      cond=.false.

      do i=1,ng-1
         if(qval(ng,1).le.qval(i,1)) then
            cond=.true.
         endif
      enddo

      if(cond) then
         phsp=0.d0
         icut=1
         w=0.d0
      else
         phsp=phsp*float(ng)
      endif

c$$$      cond=.false.
c$$$
c$$$
c$$$      do i=1,ng-1
c$$$         if(qval(ng,2).ge.qval(i,2)) then
c$$$            cond=.true.
c$$$         endif
c$$$      enddo
c$$$
c$$$      if(cond) then
c$$$         phsp=0.d0
c$$$         icut=1
c$$$         w=0.d0
c$$$      else
c$$$         phsp=phsp*float(ng)
c$$$      endif


c$$$      call prop_value(1,p1,p2,p3,p4,qph,ng,qval)
c$$$      cond=.false.
c$$$
c$$$      do i=1,ng-1
c$$$         if(qval(ng,1).ge.qval(i,1)) then
c$$$            cond=.true.
c$$$         endif
c$$$c$$$      enddo
c$$$
c$$$      if(cond) then
c$$$         phsp=0.d0
c$$$         icut=1
c$$$         w=0.d0
c$$$      else
c$$$         phsp=phsp*float(ng)
c$$$      endif


      cond=.false.
      do i=1,ng-2
         if(qph(ng-1,0).le.qph(i,0)) then
            cond=.true.
         endif
      enddo

      if(cond) then
         phsp=0.d0
         icut=1
         w=0.d0
      else
         phsp=phsp*float(ng-1)
      endif



****************************
!      w=w_Q2_34
****************************
! norm=norm*w_flat
      return
      end

**************

**************MAURO SAMPLING
      subroutine CHN_2g_multichannel_angular(p1,p2,p3,m3,p4,m4,
     . q1,q2,w,norm,phsp,icut,sampling,coll,igen)
*******************************************************************
      implicit none
      dimension p1(0:3),p2(0:3)
      real*8 qtmp(0:3),pz(0:3)
      dimension p3(0:3),p4(0:3),Q_34(0:3),q1(0:3),q2(0:3)
      real*8 p1z(0:3),p2z(0:3),p3z(0:3),p4z(0:3)
      real*8 Q_34
      integer icut
      real*8 p1,p2,p3,p4,q1,q2,w,norm
      real*8 Qmin,Qmax,emax
      real*8 cmin_34,cmax_34,cmin_g,cmax_g
      real*8 cmax,cmin
      real*8 qph(40,0:3),xi(1),xi1(3),qval(40,4)
      common/coseni/cmax,cmin
      real*8 ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      real*8 s
      real*8 tridot,dot
      external tridot,dot
      real*8 mod234,phsp,phsp_2
      real*8 m3,m4
      logical cond
      integer igen

      !! Weights: flat and sampled
      real*8 w_flat, w_smpl

      !! Variables of Q34
      real*8 Q2_34,E_34,cos_34,sin_34,phi_34,modQ34
      real*8 beta_e,beta_34,Q34min,Q34max,Q34
      real*8 beta,q1prop,q2prop
      real*8 phi34,w_phi34,cos34
      !! Weights of Q34
      real*8 w_Q2_34,w_E_34,w_cos_34,w_phi_34

      !! Norms of Q34
      real*8 n_Q2_34,n_E_34,n_cos_34

      !! Variables of the e+e- pair
      real*8 cos_3,phi_3,w_phi_3

      real*8 phi_1,phi_2,E_1
      !! random numbers
      external getrnd
      external getphi
      integer i,coll,counter
      common/countercos/counter
      real*8 csi(5)

      !! Variables for born photons
      real*8 cos_g1,cos_g2,sin_g2,cos_2_34,E_g2
      real*8 w_cos_g2,n_cos_g2,phi_g2,w_phi_g2
      real*8 w_cos_g1,n_cos_g1,phi_g1,w_phi_g1

      !! Rotation
      external rotation_xy
      real*8 jacobian

      real*8 var
      real*8 eps
      common/epssoft/eps

      real*8 min1,min2
      external dLips_2

      !! CUTS
      real*8 cos_el,cos_ep

      real*16 b1q,b2q,Qmaxq,Qminq

      !! MULTICHANNEL SAMPLING
      real*8 n_smpl
      real*8 w_1,w_2,Q2_13,Q2_24
      real*8 thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      character*2 sampling,angdip
      real*8 cos_12,sin_g1
      real*8 E_2,w_E_2,n_E_2

      !! Parameters of the resonance
      real*8 M,G
      s = dot(p1+p2,p1+p2)

      Q_34(0) = 0d0
      Q_34(1) = 0d0
      Q_34(2) = 0d0
      Q_34(3) = 0d0
      w=1d0
      w_flat=1d0
      w_smpl=1d0
      n_smpl=1d0
      norm=1d0
      phsp=1d0
      !!******************************
      !! RF = Center of Mass  !!
      !!******************************
      !! Invariant mass of the virtual photon sampled as 1/Q_34^2

      if(igen.eq.0) then

         if(coll.eq.1) then
            pz=p1
         elseif(coll.eq.2) then
            pz=p3
         elseif(coll.eq.3) then
            pz=p4
         endif

         Q_34=p3+p4
         Q2_34=dot(Q_34,Q_34)
         Q34=dsqrt(tridot(Q_34,Q_34))

         cos_g2= tridot(q2,pz)/dsqrt(tridot(pz,pz))/q2(0)

         phi_g2 = atan2(q2(2),q2(1))
         phi_g1 = atan2(q1(2),q1(1))

         E_2 = q2(0)

      endif

      !! Parameters of the rho
      M = 0.77456d0
      G = 0.14832d0

!! I generate the invariant mass of the p3+p4 pair
      Qmin =(m3+m4)**2
      Qmax = s-2d0*sqrt(s)*egmin

      if(sampling.eq.'BW') then
         call sampling_BW_resonances(M,G,Qmin,Qmax,Q2_34,w_Q2_34,
     >     n_Q2_34,igen)
      else if(sampling.eq.'CO') then
         call sampling_energy_mxx(Qmin,Qmax,Q2_34,w_Q2_34,n_Q2_34,igen)
      else if(sampling.eq.'SC') then
         call sampling_prop(s,Qmin,Qmax,Q2_34,w_Q2_34,n_Q2_34,igen)
      else if(sampling.eq.'FL') then
         if(igen.eq.1) then
            call getrnd(xi,1)
            Q2_34 = Qmin + xi(1)*(Qmax-Qmin)
         endif
         w_Q2_34 = 1.d0
         n_Q2_34 = 1.d0
         w_flat =w_flat*(Qmax-Qmin)
      endif

      w_smpl = w_smpl*w_Q2_34
      n_smpl = n_smpl*n_Q2_34

!!!!!!i generate the Q34 spatial part
      Q34min = 0.d0
      Q34max = dsqrt(s-Q2_34)


      beta=p1(3)/p1(0)
      call sampling_cos_collsq(beta,1d0,-1.d0,1.d0,
     .        cos34,w_cos_34,n_cos_34,igen)

      w_smpl=w_smpl*w_cos_34
      n_smpl=n_smpl*n_cos_34

      if(igen.eq.1) then

         call getrnd(xi1,3)
         Q34 = Q34min + xi1(1)*(Q34max-Q34min)
         w_flat = w_flat*(Q34max-Q34min)

c$$$         cos34 = -1.d0+xi1(2)*2.d0
c$$$         w_flat = w_flat*2.d0

         call getphi(xi1(3),phi_34,w_phi34)
         w_flat = w_flat*w_phi34

         Q_34(0) = dsqrt(Q2_34+Q34**2)
         Q_34(1) = Q34*dsqrt(1.d0-cos34**2)*cos(phi_34)
         Q_34(2) = Q34*dsqrt(1.d0-cos34**2)*sin(phi_34)
         Q_34(3) = Q34*cos34

         call getrnd(csi,4)

         call getphi(csi(3),phi_3,w_phi_3)
         w_flat=w_flat*w_phi_3

         cos_3= -1d0 + 2d0*csi(4)
         w_flat=w_flat*2d0

         call dLips_2(Q_34,cos_3,phi_3,p3,m3,p4,m4,phsp_2,icut)

      endif


******MI METTO NEL SISTEMA DI RIFERIMENTO DOVE P_J CON P_J= GAMBA SU CUI CAMPIONO È ORIENTATA LUNGO Z

      if(coll.eq.1) then
         beta=p1(3)/p1(0)
         pz=p1
      elseif(coll.eq.2) then
         beta=dsqrt(1.d0-m3**2/p3(0)**2)
         pz=p3
      elseif(coll.eq.3) then
         beta=dsqrt(1.d0-m4**2/p4(0)**2)

         pz=p4
      endif

      call rot(1,pz,p1,p1)
      call rot(1,pz,p2,p2)
      call rot(1,pz,p3,p3)
      call rot(1,pz,p4,p4)
      call rot(1,pz,Q_34,Q_34)


      if (coll.eq.1) then
         call sampling_cos_collsq(beta,1d0,-1.d0,1.d0,
     .        cos_g2,w_cos_g2,n_cos_g2,igen)
      else
         call sampling_cos_coll(beta,1d0,-1.d0,1.d0,
     .        cos_g2,w_cos_g2,n_cos_g2,igen)
      endif

!      cos_g2=-1.d0+csi(2)*2.d0


      w_smpl = w_smpl*w_cos_g2
      n_smpl = n_smpl*n_cos_g2

!! I generate the energy of the photon 2 as 1/E_2

      Emin=eps*sqrt(s)/2d0
      Emax=sqrt(s)/2.d0


      call sampling_energy(Emin,Emax,E_2,w_E_2,n_E_2,igen)
      w_smpl = w_smpl*w_E_2
      n_smpl = n_smpl*n_E_2

!      E_2 =Emin+ csi(1)*(Emax-Emin)

      w=w*w_smpl
      norm=n_smpl

      if(igen.eq.1) then

**********Set E_1
         E_1 = p1(0)+p2(0) -Q_34(0) -E_2

         if(E_1.le.0.d0) then
            phsp=0.d0
            icut=1
            w=0.d0
            norm=0.d0
            return
         endif
*********Set theta_1
         cos_g1 = (-Q_34(3) - E_2*cos_g2)/E_1

         if(abs(cos_g1).ge.1.d0) then
            phsp=0.d0
            icut=1
            w=0.d0
            norm=0.d0
            return
         endif

*********Set phi1,phi2

         sin_g1=dsqrt(1.d0-cos_g1**2)
         sin_g2=dsqrt(1.d0-cos_g2**2)

         call solvesystem(E_1,E_2,sin_g1,sin_g2,Q_34(1),Q_34(2),
     >        phi_1,phi_2)

         if(isnan(phi_1)) then
            phsp=0.d0
            icut=1
            w=0.d0
            norm=0.d0
            return
         else
            w_flat=w_flat*2.d0
         endif

         q1(0)=E_1
         q1(1)=E_1*sin_g1*cos(phi_1)
         q1(2)=E_1*sin_g1*sin(phi_1)
         q1(3)=E_1*cos_g1

         q2(0)=E_2
         q2(1)=E_2*sin_g2*cos(phi_2)
         q2(2)=E_2*sin_g2*sin(phi_2)
         q2(3)=E_2*cos_g2


!        ! 1/(2 (2 pi)^3)^3 coming from the integrals in dq1 dq2 dQ34
         phsp = (1d0/(2d0*(2d0*pi)**3)**3)

         !! 2->2 phase space
         phsp = phsp*phsp_2

!! Jacobian
         jacobian = Q34**2/Q_34(0)*E_1*E_2
!   Jacobian of delta_z
         jacobian = jacobian/E_1

         jacobian = jacobian/abs(E_1*E_2*sin_g1*sin_g2)
         jacobian = jacobian/(abs(sin(phi_1)*cos(phi_2)
     >        -sin(phi_2)*cos(phi_1)))

         if(q1(0).le.0.d0) then
            icut=1
            phsp=0.d0
            w=0.d0
            norm=0.d0
            return
         endif
         phsp = phsp*jacobian

         !! (2pi)^4 coming from the overall delta
         !! (2pi)^3 coming from the Q^2_34 integral
         phsp = phsp*(2d0*pi)**4*(2d0*pi)**3
         phsp = phsp*w_flat!*w_smpl*n_smpl


         call rot(-1,pz,q1,q1)
         call rot(-1,pz,q2,q2)
      endif

      call rot(-1,pz,p1,p1)
      call rot(-1,pz,p2,p2)
      call rot(-1,pz,p3,p3)
      call rot(-1,pz,p4,p4)
c$$$
c$$$      if(igen.eq.1) then
c$$$         if(coll.eq.1) then
c$$$            continue
c$$$         elseif(coll.eq.2.and.igen.eq.1) then
c$$$            pz=p3
c$$$            print*,p3
c$$$         elseif(coll.eq.3.and.igen.eq.1) then
c$$$            pz=p4
c$$$            print*,p4
c$$$         endif
c$$$         print*,'weight',(1.d0-beta*cos_g2)
c$$$         print*,'weight ex',w_cos_g2
c$$$         print*,coll
c$$$         print*,cos_g2
c$$$         print*,tridot(pz,q2)/dsqrt(tridot(pz,pz))/q2(0)
c$$$         print*,' '
c$$$      endif

      if(igen.eq.1) then

         qph(1,:)=q1
         qph(2,:)=q2

         call prop_value(1,p1,p2,p3,p4,qph,2,qval)
         q1prop=0.d0
         q2prop=0.d0
         do i=1,4
            q1prop=q1prop+qval(1,i)
            q2prop=q2prop+qval(2,i)
         enddo


         if(q1prop.le.q2prop) then
            phsp=0.d0
            icut=1
            w=0.d0
            return
         else
            phsp=phsp*2.d0
         endif
      endif


      return
      end

c     one step of an FSR cascade: photon kp emitted from the system
c     pb+ksl (nl photons of ksl still to come); returns 1/F (mass
c     factor of the intermediate system times angular factor)
      subroutine mq_hcasc(pb,m2b,kp,ksl,nl,qv,sz,esoftb,epscutb,pu,
     >     pc,pc2,cdl,c2pi3,h)
      implicit none
      integer nl
      real*8 pb(0:3),m2b,kp(0:3),ksl(0:3),qv(0:3),sz,esoftb,epscutb,
     >     pu,pc,pc2,cdl,c2pi3,h
      real*8 pi,twopi
      parameter (pi=3.1415926535897932384626433832795029d0)
      parameter (twopi=2.d0*pi)
      real*8 dot
      external dot
      real*8 pin(0:3),pii(0:3),mq2,m3k2,umax,umin,u,gm,hm,ep,beta,
     >     modq,r,cmin,c0,omst,gam,eq,c,aa,ll,gflat,glog,omb,lf,gfw,g,
     >     den
      integer mu
      h = 0.d0
      do mu=0,3
         pin(mu) = pb(mu)+ksl(mu)
         pii(mu) = pin(mu)+kp(mu)
      enddo
      mq2 = dot(pii,pii)
      hm = 1.d0
      if (nl.gt.0) then
         m3k2 = dot(pin,pin)
         umax = mq2-m2b
         umin = m2b*((1.d0-epscutb)**(-nl))-m2b
         u    = m3k2-m2b
         if (umax.le.umin.or.u.lt.umin.or.u.gt.umax) return
         gm = (1.d0-pu)/(u*log(umax/umin))+pu/(umax-umin)
         hm = gm/c2pi3
      else
         m3k2 = m2b
      endif
      ep   = dot(pii,qv)/sz
      beta = sqrt(max(1.d0-mq2/(ep*ep),0.d0))
      modq = sqrt(max(ep*ep-mq2,0.d0))
      u    = mq2-m3k2
      u    = 2.d0*dot(pin,kp)
      if (.not.(u.gt.0.d0)) return
      r    = mq2/u
      cmin = (2.d0*r*esoftb-ep)/modq
      if (cmin.gt.1.d0+1.d-8) return
      c0   = max(cmin,-1.d0)
      c0   = min(c0,1.d0-1.d-14)
      omst = dot(kp,pii)/sqrt(mq2)
      gam  = ep/sqrt(mq2)
      eq   = dot(kp,qv)/sz
      c    = (eq/(gam*omst)-1.d0)/beta
      if (c.lt.c0-1.d-15) c = max(c,c0)
      c = min(c,1.d0)
      aa = 1.d0+beta*c0
      ll = log((1.d0+beta)/aa)
      gflat = 1.d0/(1.d0-c0)
      glog  = beta/((1.d0+beta*c)*ll)
      omb = (mq2/(ep*ep))/(1.d0+beta)
      lf  = log((1.d0-beta*c0)/omb)
      gfw = beta/((1.d0-beta*c)*lf)
      g = pc*gflat+pc2*gfw+(1.d0-pc-pc2)*glog
      den = twopi*u/mq2*cdl
      h = hm*g/den
      return
      end

c     --------------------------------------------------------------
c     mis_q : symmetrised density of the generator at the given point
c        q = 1/(n! 4^n) sum_{sigma,a} 1/nis sum_j 1/J(sigma,a,j)
c     ierr=1 if n not handled / q=0
      subroutine mis_q(p1,p2,p3,p4,qph,ldq,nphot,m1,m2,esoft,q,ierr)
      implicit none
      integer ldq,nphot,ierr
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(ldq,0:3)
      real*8 m1,m2,esoft,q
      integer maxn
      parameter (maxn=3)
      integer n,np,ns,isg,ia,jk,k,mu,iperm(maxn,6),leg(maxn),
     >     nis,jj
      real*8 kph(0:3,maxn),Jv,S,fact
      ierr = 0
      q = 0.d0
      n = nphot
      if (n.lt.1.or.n.gt.maxn) then
         ierr = 1
         return
      endif
      if (n.eq.1) then
         ns = 1
         iperm(1,1) = 1
      elseif (n.eq.2) then
         ns = 2
         iperm(1,1) = 1
         iperm(2,1) = 2
         iperm(1,2) = 2
         iperm(2,2) = 1
      else
         ns = 6
         call setperm3(iperm)
      endif
      np = 4**n
      fact = 1.d0
      do k=2,n
         fact = fact*k
      enddo
      S = 0.d0
      do isg=1,ns
         do k=1,n
            do mu=0,3
               kph(mu,k) = qph(iperm(k,isg),mu)
            enddo
         enddo
         do ia=0,np-1
            jj = ia
            nis = 0
            do k=1,n
               leg(k) = mod(jj,4)+1
               jj = jj/4
               if (leg(k).le.2) nis = nis+1
            enddo
            if (nis.eq.0) then
               call mis_J(n,kph,leg,0,p1,p2,p3,p4,m1,m2,esoft,Jv)
               if (Jv.gt.0.d0) S = S+1.d0/Jv
            else
               do jk=1,n
                  if (leg(jk).le.2) then
                     call mis_J(n,kph,leg,jk,p1,p2,p3,p4,m1,m2,esoft,Jv)
                     if (Jv.gt.0.d0) S = S+1.d0/(Jv*dble(nis))
                  endif
               enddo
            endif
         enddo
      enddo
      if (.not.(S.gt.0.d0)) then
         ierr = 1
         return
      endif
c     note: for n=2 the loop over sigma has n! terms: q = S/(n! 4^n)
      q = S/(fact*dble(np))
      return
      end

c     same as mq_stdd for the LAST ISR photon: Lv = P - sum of all the
c     non-last ISR photons (hot-spot channel of the internal propagator)
      subroutine mq_stdd_last(kv,beam,pmb,b1,an,pa,pn,phot,esum,ne,Lv,
     >     stdd)
      implicit none
      integer ne
      real*8 kv(0:3),beam(0:3),pmb,b1,an,pa,pn,phot,esum(0:3),Lv(0:3),
     >     stdd
      real*8 tridot,hot_dens
      external tridot,hot_dens
      real*8 axl(0:3),Hv(0:3),aH
      logical ok
      integer mu
      call mq_stdd(kv,beam,pmb,b1,an,pa,pn,esum,ne,stdd)
      if (phot.gt.0.d0.and.pn.gt.0.d0.and.ne.gt.0) then
         do mu=0,3
            axl(mu) = beam(mu)-esum(mu)
         enddo
         call hot_axis(beam,axl,Lv,ok,Hv,aH)
         if (ok) stdd = (1.d0-phot)*stdd+phot*hot_dens(kv,Hv,aH)
      endif
      return
      end

      subroutine setperm3(ip)
      implicit none
      integer ip(3,6)
      integer d(3,6)
      data d /1,2,3, 1,3,2, 2,1,3, 2,3,1, 3,1,2, 3,2,1/
      ip = d
      return
      end

c     consistency check of the mirror against the generated weight
      subroutine mischeck(n,qph,ldq,emissionpattern,klast,p1,p2,p3,p4,
     >     m1,m2,esoft,Jgen)
      implicit none
      integer n,ldq,klast,emissionpattern(*)
      real*8 qph(ldq,0:3),p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      real*8 m1,m2,esoft,Jgen
      real*8 kph(0:3,8),J,rat
      integer ii
      integer k,mu,leg(8)
      integer ncall,nbad,nzero
      real*8 maxdev
      save ncall,nbad,nzero,maxdev
      data ncall,nbad,nzero,maxdev /0,0,0,0.d0/
      do k=1,n
         leg(k) = emissionpattern(k)
         do mu=0,3
            kph(mu,k) = qph(k,mu)
         enddo
      enddo
      call mis_J(n,kph,leg,klast,p1,p2,p3,p4,m1,m2,esoft,J)
      ncall = ncall+1
      if (J.le.0.d0) then
         nzero = nzero+1
         if (nzero.le.20) write(*,'(a,i9,1p,2e14.6,2i3)')
     >        ' MISCHK zero: ',ncall,J,Jgen,leg(1),leg(2)
      else
         rat = J/Jgen
         if (Jgen.gt.1.d-20.and.abs(rat-1.d0).gt.maxdev)
     .      maxdev = abs(rat-1.d0)
         if (Jgen.gt.1.d-20.and.abs(rat-1.d0).gt.1.d-3) then
            nbad = nbad+1
            if (nbad.le.20) then
               write(*,'(a,i9,1p,3e14.6,3i3)')
     >        ' MISCHK bad: ',ncall,J,Jgen,rat,leg(1),leg(2),klast
            endif
         endif
      endif
      if (mod(ncall,20000).eq.0) write(*,'(a,3i9,1pe12.3)')
     >     ' MISCHK summary ncall,nzero,nbad,maxdev',ncall,nzero,nbad,
     >     maxdev
      return
      end

c ====================================================================
c  Sampling options (formerly regulators_extra.f)
c ====================================================================
c     Regulator variants for phasespace_t_channel.
c
c     toy(configuration) = [prod_{k in ISR}  cI/(2 p_i.k)]
c                        * [ F(b) ]                       fregen on klast
c                        * [prod_{k in FSR} cS/(ordered cascade D)]
c                        * 1/|t|
c
c     Same conventions as regulator_fast (R includes ncharged**n and the
c     multiplicity fact(n)/(n3! n4!) of the ordered final-state legs; the
c     caller multiplies by factorial(nphot) ... NOT here: this routine
c     returns the same quantity as regulator_fast, so that the caller can
c     keep   regulator2 = regulator2*factorial(nphot).)
c
c     F(b) with b = photons on legs 3,4 (ISR = complement):
c       na = 0 : 1
c       na > 0 : cF * (1/na) sum_{k in ISR} fregen(k, Q(b)^2, ro_k)
c     in the numerator the actual klast is used.
c     opt(1) = cI, opt(2) = cS, opt(3) = cF, opt(4) = 1 use fregen (else 1)
c     opt(5) = 1 : -1/t factor on, 0 off.

      subroutine regulator_fastF(p1,p2,p3,p4,qph,ldq,nphot,
     >     emissionpattern,klast,ncharged,iswitch,m1,opt,regulator2)
      implicit none
      integer ldq,nphot,klast,ncharged,iswitch
      integer emissionpattern(*)
      real*8 p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(ldq,0:3),m1
      real*8 opt(10),regulator2
      real*8 dot,fregen
      external dot,fregen

      integer maxph,nm
      parameter (maxph=8,nm=2**maxph)
      integer n,nmask,k,mu,mask,low,rest,j,ip,na,kl,b,c
      integer a1,a2,a3,a4,n3s,n4s,mk3,mk4,mn1,mn2,mn3,mn4
      real*8 kq(0:3,maxph),Kv(0:3,0:nm-1),Pp(0:3),Qq(0:3),Qk(0:3)
      real*8 D3(0:nm-1),D4(0:nm-1),f3(0:nm-1),f4(0:nm-1)
      real*8 e1(0:nm-1),e2(0:nm-1),tinv(0:nm-1),Fb(0:nm-1)
      real*8 pk1(maxph),pk2(maxph),fact(0:maxph)
      real*8 s,sk,num,num3,num4,den,fct,fnum,sumg,q2,ro,sub,s34,
     >     cI,cS,cF,tt
      integer pc(0:nm-1)

      if (nphot.gt.maxph) then
         regulator2 = 1.d0
         do k=2,nphot
            regulator2 = regulator2/dble(k)
         enddo
         return
      endif
      cI = opt(1)
      cS = opt(2)
      cF = opt(3)
      n     = nphot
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
         pk1(k) = 2.d0*dot(p1,kq(0,k))
         pk2(k) = 2.d0*dot(p2,kq(0,k))
      enddo

      do mu=0,3
         Kv(mu,0) = 0.d0
         Pp(mu)   = p3(mu)-p1(mu)
      enddo
      pc(0) = 0
      e1(0) = 1.d0
      e2(0) = 1.d0
      f3(0) = 1.d0
      f4(0) = 1.d0
      if (opt(5).gt.0.5d0) then
         tinv(0) = 1.d0/abs(dot(Pp,Pp))
      else
         tinv(0) = 1.d0
      endif
      do mask=1,nmask
         low  = trailz(mask)+1
         rest = iand(mask,mask-1)
         do mu=0,3
            Kv(mu,mask) = Kv(mu,rest)+kq(mu,low)
         enddo
         pc(mask) = pc(rest)+1
         e1(mask) = e1(rest)*cI/pk1(low)
         e2(mask) = e2(rest)*cI/pk2(low)
         sk = dot(Kv(0,mask),Kv(0,mask))
         D3(mask) = (2.d0*dot(p3,Kv(0,mask))+sk)
         D4(mask) = (2.d0*dot(p4,Kv(0,mask))+sk)
         f3(mask) = 0.d0
         f4(mask) = 0.d0
         do j=1,n
            if (btest(mask,j-1)) then
               f3(mask) = f3(mask)+f3(ibclr(mask,j-1))
               f4(mask) = f4(mask)+f4(ibclr(mask,j-1))
            endif
         enddo
         f3(mask) = f3(mask)*cS/D3(mask)
         f4(mask) = f4(mask)*cS/D4(mask)
         if (opt(5).gt.0.5d0) then
            do mu=0,3
               Pp(mu) = p3(mu)-p1(mu)+Kv(mu,mask)
            enddo
            tinv(mask) = 1.d0/abs(dot(Pp,Pp))
         else
            tinv(mask) = 1.d0
         endif
      enddo

c     F(b)
      do b=0,nmask
         na = n-pc(b)
         if (na.eq.0.or.opt(4).lt.0.5d0) then
            Fb(b) = 1.d0
         else
            do mu=0,3
               Qq(mu) = p3(mu)+p4(mu)+Kv(mu,b)
            enddo
            q2   = dot(Qq,Qq)
            sumg = 0.d0
            do k=1,n
               if (.not.btest(b,k-1)) then
                  do mu=0,3
                     Qk(mu) = Qq(mu)+kq(mu,k)
                  enddo
                  ro   = dot(Qk,Qk)
                  sumg = sumg+fregen(kq(0,k),q2,s,ro,m1)
               endif
            enddo
            Fb(b) = cF*sumg/dble(na)
         endif
      enddo

c     numerator
      mn1 = 0
      mn2 = 0
      mn3 = 0
      mn4 = 0
      do k=1,n
         ip = emissionpattern(k)
         if (ip.eq.1) mn1 = ibset(mn1,k-1)
         if (ip.eq.2) mn2 = ibset(mn2,k-1)
         if (ip.eq.3) mn3 = ibset(mn3,k-1)
         if (ip.eq.4) mn4 = ibset(mn4,k-1)
      enddo
      num3 = 1.d0
      num4 = 1.d0
      mk3  = 0
      mk4  = 0
      do k=n,1,-1
         ip = emissionpattern(k)
         if (ip.eq.3) then
            mk3  = ibset(mk3,k-1)
            num3 = num3*cS/D3(mk3)
         elseif (ip.eq.4) then
            mk4  = ibset(mk4,k-1)
            num4 = num4*cS/D4(mk4)
         endif
      enddo
      b = ior(mn3,mn4)
      fnum = 1.d0
      kl = klast
      if (opt(4).gt.0.5d0.and.kl.ge.1.and.kl.le.n) then
         if (emissionpattern(kl).le.2) then
            do mu=0,3
               Qq(mu) = p3(mu)+p4(mu)+Kv(mu,b)
               Qk(mu) = Qq(mu)+kq(mu,kl)
            enddo
            fnum = cF*fregen(kq(0,kl),dot(Qq,Qq),s,dot(Qk,Qk),m1)
         endif
      endif
      num = e1(mn1)*e2(mn2)*num3*num4*tinv(ior(mn1,mn3))*fnum

c     denominator: a3,a4 partition b ; a1,a2 partition the complement
      den = 0.d0
      do b=0,nmask
         if (iswitch.eq.0.and.b.ne.0) cycle
         c   = nmask-b
         s34 = 0.d0
         a3  = b
 10      continue
         a4  = b-a3
         n3s = pc(a3)
         n4s = pc(a4)
         fct = fact(n)/(fact(n3s)*fact(n4s))
         sub = 0.d0
         a1  = c
 20      continue
         a2  = c-a1
         sub = sub+e1(a1)*e2(a2)*tinv(ior(a1,a3))
         if (a1.ne.0) then
            a1 = iand(a1-1,c)
            goto 20
         endif
         s34 = s34+fct*f3(a3)*f4(a4)*sub
         if (a3.ne.0) then
            a3 = iand(a3-1,b)
            goto 10
         endif
         den = den+Fb(b)*s34
      enddo

      if (.not.(den.gt.0.d0)) then
         regulator2 = 1.d0/fact(n)
         return
      endif
      regulator2 = (dble(ncharged)**n)*num/den
      end

c     read the regulator variant from the environment (once)
c       REGVAR = 0 : original regulator_fast ; 1 : regulator_fastF
c       REGOPT = "cI cS cF useF useT"   (defaults 1 1 1 1 1)
      subroutine reg_getopt(ivar,opt)
      implicit none
      integer ivar
      real*8 opt(10)
      character*200 cv,co
      integer ifirst,ios
      real*8 ivs(10),o(5)
      real*8 optsave(10)
      integer ivsave
      save ifirst,optsave,ivsave
      data ifirst /0/
      if (ifirst.eq.0) then
         ifirst = 1
c        default regulator: balance heuristic (REGVAR=0: original)
         ivsave = 2
         optsave = 0.d0
         optsave(1) = 1.d0
         optsave(2) = 1.d0
         optsave(3) = 1.d0
         optsave(4) = 1.d0
         optsave(5) = 1.d0
         cv = ' '
         call getenv('REGVAR',cv)
         if (len_trim(cv).gt.0) read(cv,*,iostat=ios) ivsave
         co = ' '
         call getenv('REGOPT',co)
         if (len_trim(co).gt.0) then
            o = optsave(1:5)
            read(co,*,iostat=ios) o
            optsave(1:5) = o
         endif
         write(*,'(a,i3,5(1pe10.3))') ' REGULATOR variant, opts:',
     .        ivsave,optsave(1:5)
      endif
      ivar = ivsave
      opt  = optsave
      return
      end

      subroutine samp_set(par)
      implicit none
      real*8 par(16),sp(16)
      integer iinit
      common/samppar/sp,iinit
      sp = par
      iinit = 1
      return
      end

c ====================================================================
c  Optional statistics (formerly stats.F); call stat_add/stat_print from main
c ====================================================================
c     Diagnostics for variance studies (added by the optimisation work)
      subroutine stat_add(sdif,k,w,phsp,p1,p2,qph)
      implicit none
      double precision sdif,w,phsp,p1(0:3),p2(0:3),qph(40,0:3)
      integer k
      integer empat(40)
      common/emissionpattern/empat
      integer ich,idummy
      double precision regulator1,regulator2,wcoll3,wcoll4
      common/regulators/ich,idummy,regulator1,regulator2,wcoll3,wcoll4
      integer klastc
      common/klastcm/klastc
      integer ntop
      parameter (ntop=15)
      double precision cnt(4,4),s1(4,4),s2(4,4),wmaxp(4,4)
      double precision top(ntop),tw(ntop),tphsp(ntop),treg(ntop)
      double precision tp1(0:3,ntop),tp2(0:3,ntop),tq(2,0:3,ntop)
      integer tk(ntop),tpat(2,ntop)
      double precision st0,st1,st2,stmax
      integer i,j,a,b,imin,mu
      logical first,opened
      integer idmp
      character*200 cd
      save idmp
      data idmp /0/
      double precision wcut
      character*40 cw
      save cnt,s1,s2,wmaxp,top,tw,tphsp,treg,tp1,tp2,tq,tk,tpat
      save st0,st1,st2,stmax,first,opened,wcut
      data first /.true./
      if (first) then
         first = .false.
         opened = .false.
         wcut = 4.d4
         cw = ' '
         call getenv('STATCUT',cw)
         if (len_trim(cw).gt.0) read(cw,*) wcut
         cnt = 0.d0
         s1 = 0.d0
         s2 = 0.d0
         wmaxp = 0.d0
         top = 0.d0
         st0 = 0.d0
         st1 = 0.d0
         st2 = 0.d0
         stmax = 0.d0
      endif
      a = empat(1)
      b = empat(2)
      if (a.lt.1.or.a.gt.4) return
      if (b.lt.1.or.b.gt.4) b = 1
      if (idmp.eq.0) then
         idmp = 1
         cd = ' '
         call getenv('DUMPALL',cd)
         if (len_trim(cd).gt.0) then
            idmp = 2
            open(78,file=cd,status='unknown',access='stream',
     .           form='unformatted')
         endif
      endif
      if (idmp.eq.2) then
         write(78) dble(k),dble(a),dble(b),dble(klastc),sdif,w,phsp,
     .        regulator2,(p1(mu),mu=0,3),(p2(mu),mu=0,3),
     .        (qph(1,mu),mu=0,3),(qph(2,mu),mu=0,3)
      endif
      cnt(a,b) = cnt(a,b) + 1.d0
      s1(a,b)  = s1(a,b) + sdif
      s2(a,b)  = s2(a,b) + sdif**2
      if (abs(sdif).gt.wmaxp(a,b)) wmaxp(a,b) = abs(sdif)
      if (abs(sdif).gt.wcut) then
         if (.not.opened) then
            open(77,file='heavy.dat',status='unknown')
            opened = .true.
         endif
         write(77,'(4i9,1p,30(e14.6))') k,a,b,klastc,sdif,w,phsp,
     .        regulator2,(p1(mu),mu=0,3),(p2(mu),mu=0,3),
     .        (qph(1,mu),mu=0,3),(qph(2,mu),mu=0,3)
      endif
      st0 = st0 + 1.d0
      st1 = st1 + sdif
      st2 = st2 + sdif**2
      if (abs(sdif).gt.stmax) stmax = abs(sdif)
c     keep the ntop heaviest events
      imin = 1
      do i = 2,ntop
         if (top(i).lt.top(imin)) imin = i
      enddo
      if (abs(sdif).gt.top(imin)) then
         top(imin)  = abs(sdif)
         tw(imin)   = w
         tphsp(imin)= phsp
         treg(imin) = regulator2
         tk(imin)   = k
         tpat(1,imin) = a
         tpat(2,imin) = b
         do mu = 0,3
            tp1(mu,imin) = p1(mu)
            tp2(mu,imin) = p2(mu)
            tq(1,mu,imin) = qph(1,mu)
            tq(2,mu,imin) = qph(2,mu)
         enddo
      endif
      return
c     ----------------------------------------------------------------
      entry stat_print()
      write(*,*) '=== STAT: per pattern (leg photon 1, leg photon 2)'
      write(*,*) ' pat   n_events   sum/N_tot   rel.err   wmax/<w>'
      do i = 1,4
         do j = 1,4
            if (cnt(i,j).gt.0.d0) then
               write(*,'(2i3,f11.0,3(1pe12.4))') i,j,cnt(i,j),
     .              s1(i,j)/st0,
     .              sqrt(abs(s2(i,j)/st0-(s1(i,j)/st0)**2)/st0)/
     .              abs(st1/st0),wmaxp(i,j)/abs(st1/st0)
            endif
         enddo
      enddo
      if (st0.gt.0.d0.and.st1.ne.0.d0) then
         write(*,'(a,f12.0,a,1pe13.5)') ' N=',st0,'  <w>=',st1/st0
         write(*,'(a,1pe12.4)') ' rel.err   =',
     .     sqrt(abs(st2/st0-(st1/st0)**2)/st0)/abs(st1/st0)
         write(*,'(a,1pe12.4)') ' wmax/<w>  =',stmax/abs(st1/st0)
         write(*,'(a,1pe12.4)') ' ESS/N     =',st1**2/st2/st0
      endif
      write(*,*) '=== STAT: heaviest events (|sdif|, w, phsp, reg, pat)'
      do i = 1,ntop
         if (top(i).gt.0.d0) then
            write(*,'(1pe12.4,3(1pe12.4),2i3,i10)') top(i),tw(i),
     .           tphsp(i),treg(i),tpat(1,i),tpat(2,i),tk(i)
            write(*,'(a,4(1pe12.4))') '   p1 ',(tp1(mu,i),mu=0,3)
            write(*,'(a,4(1pe12.4))') '   p2 ',(tp2(mu,i),mu=0,3)
            write(*,'(a,4(1pe12.4))') '   k1 ',(tq(1,mu,i),mu=0,3)
            write(*,'(a,4(1pe12.4))') '   k2 ',(tq(2,mu,i),mu=0,3)
         endif
      enddo
      return
      end

