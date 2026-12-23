      subroutine glueALPHA(ng,p1,p2,p3,p4,qph,emtx2)
      implicit double precision (a-h,o-z)
      dimension qph(ng,0:3)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      include 'prm.f'
      logical optspn
      double precision p(4,4),pph(4,nphmx),mss(4)
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      double precision xi(1)
      integer ifirst
      common/gluealphacommon/ifirst
      data ifirst/0/
      character*2 fs
      common/finalstate/fs

      integer jspn_f, jspn_ph, nph
      real*8 r_ph
      parameter (NFERMION_SPIN = 16) ! 2^4 = 16
      integer jspn_ph_max, jspn_ph_loop, nfer_red, jspn_f_red
      integer jspn_f_full, jspn_total, bit_b0, bit_b1
      integer jspn_ph_fixed, jspn_f_loop
      integer nsumc,kfix

      if (ifirst.eq.0) then
         ifirst = 1
         call random_init(.true.,.true.)
      endif

      mss(1) = ame
      mss(3) = ame
      if (fs(1:1).eq.'m') then
         mss(2) = ammu
         mss(4) = ammu
      elseif (fs(1:1).eq.'e') then
         mss(2) = ame
         mss(4) = ame
      elseif (fs(1:1).eq.'p') then
         mss(1) = ame
         mss(2) = ame
         mss(3) = ampi
         mss(4) = ampi
      endif

      p(1:4,1) = -p1(0:3)
      p(1:4,2) =  p4(0:3)
      p(1:4,3) = -p2(0:3)
      p(1:4,4) =  p3(0:3)

      if (fs(1:1).eq.'p') then
         p(1:4,1) = -p1(0:3)
         p(1:4,2) = -p2(0:3)
         p(1:4,3) =  p4(0:3)
         p(1:4,4) =  p3(0:3)
      endif

      do k = 1,ng
         pph(1:4,k) = qph(k,0:3)
      enddo

      extraw = 1.d0
      optspn = .false.
      emtx2 = 0.d0
      jspn  = 0

!     sum only over fermions, + random photons
c      jspn_ph_max = 2**ng
c      call rndmgnrtr(r_ph)
c      jspn_ph = jspn_ph_max * r_ph
c      do jspn_f = 0, NFERMION_SPIN - 1
c         jspn = jspn_f + jspn_ph * NFERMION_SPIN
c         call eemumu(p, jspn, optspn, mss, ng, pph, emtxalpha)
c         emtx2 = emtx2 + emtxalpha
c      enddo
c      extraw = 1.d0 * jspn_ph_max

! sum over half fermion spin configurations!!

c      p(2:4,:)   = -p(2:4,:)
c      pph(2:4,:) = -pph(2:4,:)

      if (fs(1:1).eq.'m') then
! sum over spin configurations
         do jspn = 0,2**(4+ng)-1
c      do jspn = 2**(4-1+ng),2**(4+ng)-1
c      do jspn = 0,2**(4-1+ng)-1
            call eemumu(p,jspn,optspn,mss,ng,pph,emtxalpha)
            emtx2 = emtx2 + emtxalpha
         enddo
!     sum over spin configurations, but reduced

! random spin configuration

      elseif(fs(1:1).eq.'e') then
c     nsumc = fotoni (nell'ordine in cui arrivano) su cui si somma
c     esattamente; gli altri hanno elicita' estratta a caso e la
c     stima viene ripesata con extraw = 2**(ng-nsumc).
         nsumc = 2
         if (ng.le.nsumc) then
c     somma completa
            call eeeesumpartc(p,mss,ng,pph,ng,0,emtx2)
         else
            call rndmgnrtr(r_ph)
            kfix = int(dble(2**(ng-nsumc))*r_ph)
            kfix = min(kfix,2**(ng-nsumc)-1)
            call eeeesumpartc(p,mss,ng,pph,nsumc,kfix*2**nsumc,emtx2)
            extraw = dble(2**(ng-nsumc))
         endif
      elseif(fs(1:1).eq.'p') then
         do jspn = 0,2**(2+ng)-1
            call eepipi(p,jspn,optspn,mss,ng,pph,emtxalpha)
!            print*,emtxalpha
            emtx2 = emtx2 + emtxalpha
         enddo

      endif

      emtx2 = (4.d0*pi*alpha)**(ng+2)*emtx2*extraw

      return
      end

! FROM MAURO MORETTI
C***********************************************************************
      subroutine rndmgnrtr(r)
C***********************************************************************
!     It return the random number R, 0<=R<=1, for spin optimization.
!     It uses fortran built in, if you wish change here with your favourite
!      routine
!
      implicit none
!
      real*8 r
!
      call random_number(r)
!
      return
      end


      function photonpropagator(q)
C***********************************************************************
!
!     return the photon propagator, modify here to include vacuum polarization
!
      implicit none
!
      complex*16 photonpropagator
      real*8 q(4)
      double complex vpolc
      external vpolc
!
      real*8 rrlrnzprdct
!
      real*8 qq
!
      qq=rrlrnzprdct(q,q)
c      if(qq.lt.3.8d0) then
      photonpropagator = (1.d0,0.d0)/qq * vpolc(qq)
c      else
c         photonpropagator = (1.d0,0.d0)/qq
c      endif
!      write(*,*)'qq',qq,'   prpg',photonpropagator
!
      return
      end

C***********************************************************************
      subroutine eemumu(p,jspn,optspn,mss,nph,pph,mesq)
C***********************************************************************
!
!     Input: P(i,j), fermion momentum; i=E,px,py,pz; j fermion label
!            j=1,_4 = e-,mu+,e+,mu-; incoming momenta (e+-) have REVERSED
!            sign (E<0, pj->-pj)
!            JSPN=0,2**(NFER+NPH)-1 label to select helicity configuration
!            OPTSPN, for optimization over helicity configuration. If .TRUE.
!              then a hit or miss is performed and if fails MESQ=0 is returned
!              if .FALSE. all helicities come with weight=1
!            MSS(i) fermion masses
!            NPH, photons number, NPH <=NPHMX which is a parameter in PRM.INC
!            PPH(i,j); photon momentum of the j-th photon
!     Outpun: MESQ, squared matrix element. NB alphaem = 1/(4 pi)
!
      implicit none
!
      include 'prm.f'
!
      integer nfer
      parameter (nfer=4)
      integer nph
      real*8 p(4,nfer),pph(4,nphmx),mss(nfer)
      integer jspn
!
      logical OPTSPN
      real*8 mesq
!
      complex*16 gam(4,4,5),iden(4,4) !N.B (gamma_\mu)_{ij} ==
      common/gamma/gam,iden                       ! gam(j,i,mu)
!
      real*8 spn(nfer),epsph(nphmx)
!            SPN(i); +-0.49 fermions; +-0.51 antifermions
!            EPSPH(i); = +-1.d0 polarization of the jth photon
      complex*16 psi(4,0:2**nphmx-1,nfer)
      complex*16 curree(4,0:2**nphmx-1),currmumu(4,0:2**nphmx-1),amp
      complex*16 cclrnzprdct,photonpropagator
      real*8 rrlrnzprdct
      logical frst/.true./,mrg
      integer j1,j2,j3,jj
      save frst,tblmrg
      real*8 q(4),s1,s2,pspne,pspnm,prb,r
!
      jj=jspn
      spn(1)=0.49d0
      if (mod(jj,2).eq.0) spn(1)=-0.49d0
      s1=sign(1.d0,spn(1))
      jj=jj/2
      spn(2)=0.51d0
      if (mod(jj,2).eq.0) spn(2)=-0.51d0
      s2=sign(1.d0,spn(2))
      jj=jj/2
      spn(3)=0.51d0
      if (mod(jj,2).eq.0) spn(3)=-0.51d0
      jj=jj/2
      s1=s1*sign(1.d0,spn(3))
      spn(4)=0.49d0
      if (mod(jj,2).eq.0) spn(4)=-0.49d0
      s2=s2*sign(1.d0,spn(4))
      jj=jj/2
      do j1=1,nph
         epsph(j1)=1.d0
         if (mod(jj,2).eq.0) epsph(j1)=-1.d0
         jj=jj/2
      enddo
      if(s1.gt.0.d0) then
         pspne=1.d0
      else
         pspne=(mss(1)/min(p(1,1),p(1,3)))**2*1.d1
         pspne=max(0.1d0,pspne)
         pspne=min(1.d0,pspne)
      endif
      if(s2.gt.0.d0) then
         pspnm=1.d0
      else
         pspnm=(mss(2)/min(p(1,2),p(1,4)))**2*1.d1
         pspnm=max(0.1d0,pspnm)
         pspnm=min(1.d0,pspnm)
      endif
      prb=pspne*pspnm
      call rndmgnrtr(r)
      if (optspn) then
         if(r.lt.prb) then
            prb=1.d0/prb
         else
            mesq=0.d0
         endif
      else
         prb=1.d0
      endif
!
!      write(*,*)'spn  ',spn,'  eps',epsph(1:nph)
      call absphotonfld(p,nfer,spn,mss,nph,pph,epsph,psi)
!
      if(frst) then
         frst=.false.
         call mrgng(tblmrg)
      endif
      curree=(0.d0,0.d0)
      currmumu=(0.d0,0.d0)
      do j1=0,2**nph-1
         do j2=j1,2**nph-1
            if(j2.eq.j1.and.j1.ne.0) cycle
!         do j2=0,2**nph-1
            mrg=.true.
            do j3=1,nph
               mrg=mrg.and.(tblmrg(j3,j1)+tblmrg(j3,j2).le.1)
            enddo
            if(mrg) then
               jj=j1+j2
               do j3=1,4
                  curree(j3,jj)=dot_product(conjg(psi(1:4,j2,3)),
     .                 matmul(psi(1:4,j1,1),gam(1:4,1:4,j3)) )
     .                 +curree(j3,jj)  !  gamma matrix are transposed
                  if(j1.ne.j2) curree(j3,jj)=
     .                 dot_product(conjg(psi(1:4,j1,3)),
     .                 matmul(psi(1:4,j2,1),gam(1:4,1:4,j3)) )
     .                 +curree(j3,jj)  !  gamma matrix are transposed
                  currmumu(j3,jj)=dot_product(conjg(psi(1:4,j1,4)),
     .                 matmul(psi(1:4,j2,2),gam(1:4,1:4,j3)) )
     .                 +currmumu(j3,jj)  !  gamma matrix are transposed
                  if(j1.ne.j2) currmumu(j3,jj)=
     .                 dot_product(conjg(psi(1:4,j2,4)),
     .                 matmul(psi(1:4,j1,2),gam(1:4,1:4,j3)) )
     .                 +currmumu(j3,jj)  !  gamma matrix are transposed
               enddo
            endif
         enddo
      enddo
      amp=0.d0
      jj=2**nph-1
      do j1=0,2**nph-1
!     test
!!!         write(*,*)'j1, crre',j1, curree(1:4,j1)
!!!         write(*,*)'j1, crrm',j1, currmumu(1:4,j1)
!!!         write(*,*)'***'
!     test
         q=p(1:4,1)+p(1:4,3)
         do j2=1,nph
            if(tblmrg(j2,j1).eq.1) q=q+pph(1:4,j2)
         enddo
         amp=amp+cclrnzprdct(curree(1:4,j1),currmumu(1:4,jj-j1))
     .        *photonpropagator(q)
!         write(*,*)'xx', cclrnzprdct(curree(1:4,j1),currmumu(1:4,jj-j1))
!     .        **photonpropagator(q),'  amp',amp
      enddo
      mesq=abs(amp)**2*prb
!     test
!!!$$$      do j1=0,2**nph-1
!!!$$$         q=p(1:4,1)+p(1:4,3)
!!!$$$         do j2=1,nph
!!!$$$            if(tblmrg(j2,j1).eq.1) q=q+pph(1:4,j2)
!!!$$$         enddo
!!!$$$         write(*,*)'qmu jmu', q(1)*curree(1,j1)-q(2)*curree(2,j1)
!!!$$$     .        -q(3)*curree(3,j1)-q(4)*curree(4,j1)
!!!$$$         write(*,*)'j1,jmu',j1,curree(1:4,j1)
!!!$$$         write(*,*)'******'
!!!$$$      enddo
!
!!!$$$      do j1=0,2**nph-1
!!!$$$         q=p(1:4,2)+p(1:4,4)
!!!$$$         do j2=1,nph
!!!$$$            if(tblmrg(j2,j1).eq.1) q=q+pph(1:4,j2)
!!!$$$         enddo
!!!$$$         write(*,*)'qmu jmu', q(1)*currmumu(1,j1)-q(2)*currmumu(2,j1)
!!!$$$     .        -q(3)*currmumu(3,j1)-q(4)*currmumu(4,j1)
!!!$$$         write(*,*)'j1,jmu',j1,currmumu(1:4,j1)
!!!$$$         write(*,*)'******'
!!!$$$      enddo
!
      return
      end
C***********************************************************************
      subroutine eepipi(p,jspn,optspn,mss,nph,pph,mesq)
C***********************************************************************
!
!     Input: P(i,j), fermion/pion momentum; i=E,px,py,pz; j particle label
!            j=1,_4 = e-,e+,pi+,pi-; incoming momenta (e+-) have REVERSED
!            sign (E<0, pj->-pj)
!            JSPN=0,2**(NFER+NPH)-1 label to select helicity configuration
!            OPTSPN, for optimization over helicity configuration. If .TRUE.
!              then a hit or miss is performed and if fails MESQ=0 is returned
!              if .FALSE. all helicities come with weight=1
!            MSS(i) fermion masses (i=1,2) or pion masses (i=3,4)
!            NPH, photons number, NPH <=NPHMX which is a parameter in PRM.INC
!            PPH(i,j); photon momentum of the j-th photon
!     Output: MESQ, squared matrix element.
!             NB alphaem = 1/(4 pi) (electric charge = 1)
!
      implicit none
!
      include 'prm.f'
!
      integer nfer
      parameter (nfer=2)
      integer npi
      parameter (npi=2)
      integer nph
      real*8 p(4,nfer+npi),pph(4,nphmx),mss(nfer+npi)
      integer jspn
!
      logical OPTSPN
      real*8 mesq
!
      complex*16 gam(4,4,5),iden(4,4) !N.B (gamma_\mu)_{ij} ==
      common/gamma/gam,iden                       ! gam(j,i,mu)
!
      real*8 spn(nfer),epsph(nphmx)
!            SPN(i); +-0.49 fermions; +-0.51 antifermions
!            EPSPH(i); = +-1.d0 polarization of the jth photon
      complex*16 psi(4,0:2**nphmx-1,nfer),pi(0:2**nphmx-1,npi)
      complex*16 curree(4,0:2**nphmx-1),currpipi(4,0:2**nphmx-1),amp
      complex*16 cclrnzprdct,photonpropagator,eps(4,nphmx)
      real*8 rrlrnzprdct,pin1(4),pin2(4),pout1(4),pout2(4)
      logical frst/.true./,mrg
      integer j1,j2,j3,jj,j5
      save frst,tblmrg
      real*8 q(4),s1,s2,pspne,pspnm,prb,r
!
      jj=jspn
      spn(1)=0.49d0
      if (mod(jj,2).eq.0) spn(1)=-0.49d0
      s1=sign(1.d0,spn(1))
      jj=jj/2
      spn(2)=0.51d0
      if (mod(jj,2).eq.0) spn(2)=-0.51d0
      s1=sign(1.d0,spn(2))
      jj=jj/2
      do j1=1,nph
         epsph(j1)=1.d0
         if (mod(jj,2).eq.0) epsph(j1)=-1.d0
         jj=jj/2
      enddo
!     test
!      epsph(nph)=-1.d30
!     end test
      if(s1.gt.0.d0) then
         pspne=1.d0
      else
         pspne=(mss(1)/min(p(1,1),p(1,3)))**2*1.d1
         pspne=max(0.1d0,pspne)
         pspne=min(1.d0,pspne)
      endif
      prb=pspne
      if (optspn) then
         call rndmgnrtr(r)
         if(r.lt.prb) then
            prb=1.d0/prb
         else
            mesq=0.d0
         endif
      else
         prb=1.d0
      endif
!
!      write(*,*)'spn  ',spn,'  eps',epsph(1:nph)
      call absphotonfld(p(1:4,1:2),nfer,spn,mss(1:2),nph,pph,epsph,psi)
      call absphotonpion(p(1:4,3:4),npi,mss(3:4),nph,pph,epsph,pi)
!
      if(frst) then
         frst=.false.
         call mrgng(tblmrg)
      endif
      curree=(0.d0,0.d0)
      currpipi=(0.d0,0.d0)
      do j1=1,nph
         call photpol(pph(1:4,j1),epsph(j1),eps(1:4,j1))
      enddo
      do j1=0,2**nph-1
         do j2=j1,2**nph-1
            if(j2.eq.j1.and.j1.ne.0) cycle
!         do j2=0,2**nph-1
            mrg=.true.
            do j3=1,nph
               mrg=mrg.and.(tblmrg(j3,j1)+tblmrg(j3,j2).le.1)
            enddo
            if(mrg) then
               jj=j1+j2
               pout1=p(1:4,4)
               pin1=-p(1:4,3)
               pout2=p(1:4,4)
               pin2=-p(1:4,3)
               do j5=1,nph
                  if(tblmrg(j5,j1).eq.1) then
                     pout1=pout1+pph(1:4,j5)
                     pin2=pin2-pph(1:4,j5)
                  endif
                  if(tblmrg(j5,j2).eq.1) then
                     pout2=pout2+pph(1:4,j5)
                     pin1=pin1-pph(1:4,j5)
                  endif
               enddo
               do j3=1,4
                  curree(j3,jj)=dot_product(conjg(psi(1:4,j2,2)),
     .                 matmul(psi(1:4,j1,1),gam(1:4,1:4,j3)) )
     .                 +curree(j3,jj)  !  gamma matrix are transposed
                  if(j1.ne.j2) curree(j3,jj)=
     .                 dot_product(conjg(psi(1:4,j1,2)),
     .                 matmul(psi(1:4,j2,1),gam(1:4,1:4,j3)) )
     .                 +curree(j3,jj)  !  gamma matrix are transposed
!
                  currpipi(j3,jj)=currpipi(j3,jj)
     .                 +(pout1(j3)+pin1(j3))*pi(j1,2)*pi(j2,1)
                  if(j1.ne.j2) currpipi(j3,jj)=currpipi(j3,jj)
     .                 +(pout2(j3)+pin2(j3))*pi(j2,2)*pi(j1,1) ! trilinear
                  do j5=1,nph
!                     cycle
                     if(tblmrg(j5,j1).eq.1) then
                        currpipi(j3,jj)=currpipi(j3,jj)-
     .                       pi(j2,1)*pi(j1-2**(j5-1),2)*eps(j3,j5) ! quadrilinear
!                        if(j1-2**(j5-1).ne.j2)
!     .                       currpipi(j3,jj)=currpipi(j3,jj)-
!     .                       pi(j2,2)*pi(j1-2**(j5-1),1)*eps(j3,j5) ! quadrilinear
                        currpipi(j3,jj)=currpipi(j3,jj)-
     .                       pi(j2,2)*pi(j1-2**(j5-1),1)*eps(j3,j5) ! quadrilinear
                     endif
                     if(tblmrg(j5,j2).eq.1) then
                        currpipi(j3,jj)=currpipi(j3,jj)-
     .                       pi(j2-2**(j5-1),1)*pi(j1,2)*eps(j3,j5) ! quadrilinear
!                        if(j2-2**(j5-1).ne.j1)
!     .                       currpipi(j3,jj)=currpipi(j3,jj)-
!     .                       pi(j2-2**(j5-1),2)*pi(j1,1)*eps(j3,j5) ! quadrilinear
                        currpipi(j3,jj)=currpipi(j3,jj)-
     .                       pi(j2-2**(j5-1),2)*pi(j1,1)*eps(j3,j5) ! quadrilinear
                     endif
                  enddo
               enddo
            endif
         enddo
      enddo
      amp=0.d0
      jj=2**nph-1
      do j1=0,2**nph-1
!     test
!!!         write(*,*)'j1, crre',j1, curree(1:4,j1)
!!!         write(*,*)'j1, crrm',j1, currmumu(1:4,j1)
!!!         write(*,*)'***'
!     test
         q=p(1:4,1)+p(1:4,2)
         do j2=1,nph
            if(tblmrg(j2,j1).eq.1) q=q+pph(1:4,j2)
         enddo
         amp=amp+cclrnzprdct(curree(1:4,j1),currpipi(1:4,jj-j1))
     .        *photonpropagator(q)
!         write(*,*)'xx', cclrnzprdct(curree(1:4,j1),currmumu(1:4,jj-j1))
!     .        **photonpropagator(q),'  amp',amp
      enddo
      mesq=abs(amp)**2*prb
!     test
!!!$$$      do j1=0,2**nph-1
!!!$$$         q=p(1:4,1)+p(1:4,3)
!!!$$$         do j2=1,nph
!!!$$$            if(tblmrg(j2,j1).eq.1) q=q+pph(1:4,j2)
!!!$$$         enddo
!!!$$$         write(*,*)'qmu jmu', q(1)*curree(1,j1)-q(2)*curree(2,j1)
!!!$$$     .        -q(3)*curree(3,j1)-q(4)*curree(4,j1)
!!!$$$         write(*,*)'j1,jmu',j1,curree(1:4,j1)
!!!$$$         write(*,*)'******'
!!!$$$      enddo
!
      do j1=0,2**nph-1
         q=p(1:4,3)+p(1:4,4)
         do j2=1,nph
            if(tblmrg(j2,j1).eq.1) q=q+pph(1:4,j2)
         enddo
!!!$$$        write(*,*)'qmu jpi', q(1)*currpipi(1,j1)-q(2)*currpipi(2,j1)
!!!$$$    .        -q(3)*currpipi(3,j1)-q(4)*currpipi(4,j1)
!!!$$$        write(*,*)'j1,jpipi',j1,currpipi(1:4,j1)
!!!$$$        write(*,*)'******'
      enddo
!
      return
      end
C***********************************************************************
      subroutine eeee(p,jspn,optspn,mss,nph,pph,mesq)
C***********************************************************************
!
!     Input: P(i,j), fermion momentum; i=E,px,py,pz; j fermion label
!            j=1,_4 = e-,e+, IN; e+,e-; OUT incoming momenta (e+-) have REVERSED
!            sign (E<0, pj->-pj)
!            JSPN=0,2**(NFER+NPH)-1 label to select helicity configuration
!            OPTSPN, for optimization over helicity configuration. If .TRUE.
!              then a hit or miss is performed and if fails MESQ=0 is returned
!              if .FALSE. all helicities come with weight=1
!            MSS(i) fermion masses
!            NPH, photons number, NPH <=NPHMX which is a parameter in PRM.INC
!            PPH(i,j); photon momentum of the j-th photon
!     Outpun: MESQ, squared matrix element. NB alphaem = 1/(4 pi)
!
      implicit none
!
      include 'prm.f'
!
      integer nfer
      parameter (nfer=4)
      integer nph
      real*8 p(4,nfer),pph(4,nphmx),mss(nfer)
      integer jspn
!
      logical OPTSPN
      real*8 mesq
!
      complex*16 gam(4,4,5),iden(4,4) !N.B (gamma_\mu)_{ij} ==
      common/gamma/gam,iden                       ! gam(j,i,mu)
!
      real*8 spn(nfer),epsph(nphmx)
!            SPN(i); +-0.49 fermions; +-0.51 antifermions
!            EPSPH(i); = +-1.d0 polarization of the jth photon
      complex*16 psi(4,0:2**nphmx-1,nfer)
      complex*16 curree13(4,0:2**nphmx-1),curree24(4,0:2**nphmx-1),amp
      complex*16 curree14(4,0:2**nphmx-1),curree23(4,0:2**nphmx-1)
      complex*16 cclrnzprdct,photonpropagator
      real*8 rrlrnzprdct
      logical frst/.true./,mrg
      integer j1,j2,j3,jj
      save frst,tblmrg
      real*8 q(4),s1,s2,pspne,pspnm,prb,r
!
      call setvref(p(2:4,3:4))
!
      jj=jspn
      spn(1)=0.49d0
      if (mod(jj,2).eq.0) spn(1)=-0.49d0
      s1=sign(1.d0,spn(1))
      jj=jj/2
      spn(2)=0.51d0
      if (mod(jj,2).eq.0) spn(2)=-0.51d0
      s2=sign(1.d0,spn(2))
      jj=jj/2
      spn(3)=0.51d0
      if (mod(jj,2).eq.0) spn(3)=-0.51d0
      jj=jj/2
      s1=s1*sign(1.d0,spn(3))
      spn(4)=0.49d0
      if (mod(jj,2).eq.0) spn(4)=-0.49d0
      s2=s2*sign(1.d0,spn(4))
      jj=jj/2
      do j1=1,nph
         epsph(j1)=1.d0
         if (mod(jj,2).eq.0) epsph(j1)=-1.d0
         jj=jj/2
      enddo
      if(s1.gt.0.d0) then
         pspne=1.d0
      else
         pspne=(mss(1)/min(p(1,1),p(1,3)))**2*1.d1
         pspne=max(0.1d0,pspne)
         pspne=min(1.d0,pspne)
      endif
      if(s2.gt.0.d0) then
         pspnm=1.d0
      else
         pspnm=(mss(2)/min(p(1,2),p(1,4)))**2*1.d1
         pspnm=max(0.1d0,pspnm)
         pspnm=min(1.d0,pspnm)
      endif
      prb=pspne*pspnm
      call rndmgnrtr(r)
      if (optspn) then
         if(r.lt.prb) then
            prb=1.d0/prb
         else
            mesq=0.d0
         endif
      else
         prb=1.d0
      endif
!
!      write(*,*)'spn  ',spn,'  eps',epsph(1:nph)
      call absphotonfld(p,nfer,spn,mss,nph,pph,epsph,psi)
!
      if(frst) then
         frst=.false.
         call mrgng(tblmrg)
      endif
      curree13=(0.d0,0.d0)
      curree24=(0.d0,0.d0)
      curree23=(0.d0,0.d0)
      curree14=(0.d0,0.d0)
      do j1=0,2**nph-1
         do j2=j1,2**nph-1
            if(j2.eq.j1.and.j1.ne.0) cycle
!         do j2=0,2**nph-1
            mrg=.true.
            do j3=1,nph
               mrg=mrg.and.(tblmrg(j3,j1)+tblmrg(j3,j2).le.1)
            enddo
            if(mrg) then
               jj=j1+j2
               do j3=1,4
                  curree13(j3,jj)=dot_product(conjg(psi(1:4,j2,3)),
     .                 matmul(psi(1:4,j1,1),gam(1:4,1:4,j3)) )
     .                 +curree13(j3,jj)  !  gamma matrix are transposed
                  if(j1.ne.j2) curree13(j3,jj)=
     .                 dot_product(conjg(psi(1:4,j1,3)),
     .                 matmul(psi(1:4,j2,1),gam(1:4,1:4,j3)) )
     .                 +curree13(j3,jj)  !  gamma matrix are transposed
                  curree24(j3,jj)=dot_product(conjg(psi(1:4,j1,4)),
     .                 matmul(psi(1:4,j2,2),gam(1:4,1:4,j3)) )
     .                 +curree24(j3,jj)  !  gamma matrix are transposed
                  if(j1.ne.j2) curree24(j3,jj)=
     .                 dot_product(conjg(psi(1:4,j2,4)),
     .                 matmul(psi(1:4,j1,2),gam(1:4,1:4,j3)) )
     .                 +curree24(j3,jj)  !  gamma matrix are transposed
!
                  curree14(j3,jj)=dot_product(conjg(psi(1:4,j2,4)),
     .                 matmul(psi(1:4,j1,1),gam(1:4,1:4,j3)) )
     .                 +curree14(j3,jj)  !  gamma matrix are transposed
                  if(j1.ne.j2) curree14(j3,jj)=
     .                 dot_product(conjg(psi(1:4,j1,4)),
     .                 matmul(psi(1:4,j2,1),gam(1:4,1:4,j3)) )
     .                 +curree14(j3,jj)  !  gamma matrix are transposed
                  curree23(j3,jj)=dot_product(conjg(psi(1:4,j1,3)),
     .                 matmul(psi(1:4,j2,2),gam(1:4,1:4,j3)) )
     .                 +curree23(j3,jj)  !  gamma matrix are transposed
                  if(j1.ne.j2) curree23(j3,jj)=
     .                 dot_product(conjg(psi(1:4,j2,3)),
     .                 matmul(psi(1:4,j1,2),gam(1:4,1:4,j3)) )
     .                 +curree23(j3,jj)  !  gamma matrix are transposed
               enddo
            endif
         enddo
      enddo
      amp=0.d0
      jj=2**nph-1
      do j1=0,2**nph-1
!     test
!!!         write(*,*)'j1, crre',j1, curree(1:4,j1)
!!!         write(*,*)'j1, crrm',j1, currmumu(1:4,j1)
!!!         write(*,*)'***'
!     test
         q=p(1:4,1)+p(1:4,3)
         do j2=1,nph
            if(tblmrg(j2,j1).eq.1) q=q+pph(1:4,j2)
         enddo
         amp=amp+cclrnzprdct(curree13(1:4,j1),curree24(1:4,jj-j1))
     .        *photonpropagator(q)
         q=p(1:4,1)+p(1:4,4)
         do j2=1,nph
            if(tblmrg(j2,j1).eq.1) q=q+pph(1:4,j2)
         enddo
         amp=amp-cclrnzprdct(curree14(1:4,j1),curree23(1:4,jj-j1))
     .        *photonpropagator(q)
!         write(*,*)'xx', cclrnzprdct(curree(1:4,j1),currmumu(1:4,jj-j1))
!     .        **photonpropagator(q),'  amp',amp
      enddo
      mesq=abs(amp)**2*prb
!     test
!!!$$$      do j1=0,2**nph-1
!!!$$$         q=p(1:4,1)+p(1:4,3)
!!!$$$         do j2=1,nph
!!!$$$            if(tblmrg(j2,j1).eq.1) q=q+pph(1:4,j2)
!!!$$$         enddo
!!!$$$         write(*,*)'qmu jmu', q(1)*curree(1,j1)-q(2)*curree(2,j1)
!!!$$$     .        -q(3)*curree(3,j1)-q(4)*curree(4,j1)
!!!$$$         write(*,*)'j1,jmu',j1,curree(1:4,j1)
!!!$$$         write(*,*)'******'
!!!$$$      enddo
!
!!!$$$      do j1=0,2**nph-1
!!!$$$         q=p(1:4,2)+p(1:4,4)
!!!$$$         do j2=1,nph
!!!$$$            if(tblmrg(j2,j1).eq.1) q=q+pph(1:4,j2)
!!!$$$         enddo
!!!$$$         write(*,*)'qmu jmu', q(1)*currmumu(1,j1)-q(2)*currmumu(2,j1)
!!!$$$     .        -q(3)*currmumu(3,j1)-q(4)*currmumu(4,j1)
!!!$$$         write(*,*)'j1,jmu',j1,currmumu(1:4,j1)
!!!$$$         write(*,*)'******'
!!!$$$      enddo
!
      return
      end
C***********************************************************************
      subroutine mrgng(tblmrg)
C***********************************************************************
      implicit none
c
c     Output: TBMRG(I,J), J represent a set of photons from 1 to NPHMX
c             TBMRG(I,J)=.TRUE. if I-th photon don't belong to the J set
c
      include 'prm.f'
c
      integer j1,jj0,j2
c
      do j1=0,2**nphmx-1
         jj0=j1
         do j2=1,nphmx
            tblmrg(j2,j1)=mod(jj0,2)
            jj0=jj0/2
         enddo
      enddo
c
      return
      end
C***********************************************************************
      subroutine absphotonfld(pfld,nfer,spnfld,mss,nphot,pphot,epsphot
     .     ,psi)
C***********************************************************************
      implicit none
c
c     Input: pfld(i,j), field momentum, i == (E,px,py,pz), initial state fermions E<0,
c                       final state antifermions E>0 , j= j-th fermion enter fields (psi)
c                       before bar fields (psibar) namely initial state particle and final
c                       state antiparticle first
c            nfer, number of fermion fields
c            spnfld, field spn  +- 0.49 particles +- 0.51 antiparticles
c            mss, field mass
c            nphot, photon number
c            pphot(j,k), photon momentum, j=1,_,4 (E,px,py,pz), k= kth photon
c            epsphot(j), helicity of j-th photon
c     Output: psi(i1,i2,i3), field after the absorption of photons in any
c             possible combination. i1 spinor index; i2 label absorbed photons
c             i3 labels absorbing fermion
c
      include 'prm.f'
c
      integer nphot,nfer
      real*8 pfld(4,nfer),spnfld(nfer),pphot(4,nphmx),epsphot(nphmx)
      real*8 mss(nfer)
c
      complex*16 psi(4,0:2**nphmx-1,nfer)
c
      logical frst/.true./,tabnw(0:2**nphmx)
      save tblmrg,frst
c
      integer j1,j2,jlow,jhigh,jj,j3,jj0,idabs(2**nphmx),j4,j5
      integer idabsnw(2**nphmx)
      real*8 ptmp(4),kk(4),den,rrlrnzprdct,kksum(4,2**nphmx)
      complex*16 epssl(4,4,nphmx),kksl(4,4,2**nphmx)
      complex*16 psl(4,4),psitmp1(4)
      complex*16 psitmp(4),epstmp(4),frmprp(4,4,2**nphmx,nfer)
c
      if (frst) then
         frst=.false.
         call mrgng(tblmrg)
      endif
c
      do j1=1,nphot
         call photpol(pphot(1,j1),epsphot(j1),epstmp)
!     test
!!!         if(j1.eq.1) epstmp=pphot(1:4,1)
!     end test
         call slashcv(epstmp,epssl(1,1,j1))
!         call slashrv(pphot(1,j1),kksl(1,1,j1))
      enddo
c
      do j4=1,nfer
         ptmp=pfld(1:4,j4)
         call slashrv(ptmp,psl)
         do j1=1,2**nphot-1
            if(j1.eq.2**nphot-1.and.nfer.eq.1) cycle
            if(j4.eq.1) then
               kk=0.d0
               do j2=1,nphot
                  if(tblmrg(j2,j1).eq.1) then
                     kk=kk+pphot(1:4,j2)
                  endif
               enddo
               kksum(1:4,j1)=kk
               call slashrv(kk,kksl(1,1,j1))
            endif
            den=2.d0*rrlrnzprdct(pfld(1,j4),kksum(1,j1))
            den=den+rrlrnzprdct(kksum(1,j1),kksum(1,j1))
            den=1.d0/den
            frmprp(1:4,1:4,j1,j4)=kksl(1:4,1:4,j1)+psl
            if(j4.le.nfer/2) frmprp(1:4,1:4,j1,j4)=
     .           -frmprp(1:4,1:4,j1,j4)
            do j2=1,4
               frmprp(j2,j2,j1,j4)=frmprp(j2,j2,j1,j4)+mss(j4)
            enddo
            frmprp(1:4,1:4,j1,j4)=frmprp(1:4,1:4,j1,j4)*den
         enddo
      enddo
c
      do j5=1,nfer
         if(j5.le.nfer/2) then
            call fld(spnfld(j5),pfld(1,j5),mss(j5),psi(1,0,j5))
         else
            call fldbr(spnfld(j5),pfld(1,j5),mss(j5),psi(1,0,j5))
         endif
!     test
!!!$$$         ptmp=pfld(1:4,j5)
!!!$$$         call slashrv(ptmp,psl)
!!!$$$         if(j5.le.nfer/2) then
!!!$$$            write(*,*)psi(1:4,0,j5),matmul(psl,psi(1:4,0,j5))
!!!$$$         else
!!!$$$            write(*,*)psi(1:4,0,j5),matmul(psi(1:4,0,j5),psl)
!!!$$$         endif
!     end test
         jhigh=1
         idabs(1)=0
         tabnw=.true.
         do j4=1,nphot
            jj=0
            do j1=1,jhigh
               do j2=1,nphot
                  if(tblmrg(j2,idabs(j1)).eq.0) then
                     jj0=2**(j2-1)+idabs(j1)
                     if(tabnw(jj0)) then
                        psi(1:4,jj0,j5)=(0.d0,0.d0)
                        tabnw(jj0)=.false.
                        jj=jj+1
                        idabsnw(jj)=jj0
                     endif
                     if(j5.gt.nfer/2) then
                        psitmp=matmul(epssl(1:4,1:4,j2),
     .                       psi(1:4,idabs(j1),j5))
                        if(j4.eq.nphot.and.nfer.eq.1) then
                           psitmp1=psitmp
                        else
                           psitmp1=matmul(frmprp(1:4,1:4,jj0,j5),psitmp)
                        endif
                     else
                        psitmp=matmul(psi(1:4,idabs(j1),j5),
     .                       epssl(1:4,1:4,j2))
                        if(j4.eq.nphot.and.nfer.eq.1) then
                           psitmp1=psitmp
                        else
                           psitmp1=matmul(psitmp,frmprp(1:4,1:4,jj0,j5))
                        endif
                     endif
                     psi(1:4,jj0,j5)=psi(1:4,jj0,j5)+psitmp1
                  endif
               enddo
            enddo
            jhigh=jj
            idabs=idabsnw
         enddo
      enddo
c
      return
      end
C***********************************************************************
      subroutine absphotonpion(ppion,npi,mss,nphot,pphot,epsphot,pi)
C***********************************************************************
      implicit none
c
c     Input: ppion(i,j), pion momentum, i == (E,px,py,pz), initial state pions E<0 pj -> -pj,
c                       final state pions E>0 , j= j-th pion  pi+ field before
c                       pi- fields (psibar) namely initial state anti-particle
c                       and final state particle first
c            npi, number of pions
c            mss, pion mass
c            nphot, photon number
c            pphot(j,k), photon momentum, j=1,_,4 (E,px,py,pz), k= kth photon
c            epsphot(j), helicity of j-th photon
c     Output: pi(i2,i3), field after the absorption of photons in any
c             possible combination. i2 label absorbed photons
c             i3 labels absorbing pion
c
      include 'prm.f'
c
      integer nphot,npi
      real*8 ppion(4,npi),pphot(4,nphmx),epsphot(nphmx)
      real*8 mss(npi)
c
      complex*16 pi(0:2**nphmx-1,npi)
c
      logical frst/.true./,tabnw(0:2**nphmx)
      save tblmrg,frst
c
      integer j1,j2,jlow,jhigh,jj,j3,jj0,idabs(2**nphmx),j4,j5
      integer idabsnw(2**nphmx),idabsq(2**nphmx),jhighq,jhighqnw
      integer idabsqnw(2**nphmx)
      real*8 pin(4),kk(4),den,rrlrnzprdct,kksum(4,2**nphmx),pout(4)
      real*8 piprp(2**nphmx,npi),ptot(4)
      complex*16 eps(4,nphmx),crlrnzprdct,cclrnzprdct
      complex*16 pitmp
c
      if (frst) then
         frst=.false.
         call mrgng(tblmrg)
      endif
c
      do j1=1,nphot
         call photpol(pphot(1,j1),epsphot(j1),eps(1,j1))
!     test
!!!         if(j1.eq.1) epstmp=pphot(1:4,1)
!     end test
      enddo
c
      do j4=1,npi
         do j1=1,2**nphot-1
            if(j4.eq.1) then
               kk=0.d0
               do j2=1,nphot
                  if(tblmrg(j2,j1).eq.1) then
                     kk=kk+pphot(1:4,j2)
                  endif
               enddo
               kksum(1:4,j1)=kk
            endif
            den=2.d0*rrlrnzprdct(ppion(1,j4),kksum(1,j1))
            den=den+rrlrnzprdct(kksum(1,j1),kksum(1,j1))
            den=1.d0/den
            piprp(j1,j4)=den
         enddo
      enddo
c
      do j5=1,npi
!     end test
         pi(0,j5)=(1.d0,0.d0)
         jhigh=1
         jhighq=0
         idabs(1)=0
         tabnw=.true.
         do j4=1,nphot
            jj=0
            do j1=1,jhigh
               do j2=1,nphot
                  if(tblmrg(j2,idabs(j1)).eq.0) then
                     jj0=2**(j2-1)+idabs(j1)
                     if(tabnw(jj0)) then
                        pi(jj0,j5)=(0.d0,0.d0)
                        tabnw(jj0)=.false.
                        jj=jj+1
                        idabsnw(jj)=jj0
                     endif
                     if(j5.gt.npi/2) then
                        pout=ppion(1:4,j5)+kksum(1:4,jj0)
                        pin=pout-pphot(1:4,j2)
                        ptot=pin+pout
                        pitmp=pi(idabs(j1),j5)*piprp(jj0,j5)*
     .                  crlrnzprdct(ptot,eps(1:4,j2))
                     else
                        pout=-ppion(1:4,j5)-kksum(1:4,jj0)
                        pin=pout+pphot(1:4,j2)
                        ptot=pin+pout
                        pitmp=pi(idabs(j1),j5)*piprp(jj0,j5)*
     .                  crlrnzprdct(ptot,eps(1:4,j2))
                     endif
                     pi(jj0,j5)=pi(jj0,j5)+pitmp
                  endif
               enddo
            enddo
            jhighqnw=jhigh
            jhigh=jj
            idabsqnw=idabs
            idabs=idabsnw
            do j1=1,jhighq
               do j2=1,nphot
                  do j3=j2+1,nphot
                     if((tblmrg(j2,idabsq(j1))).eq.0.and.
     .                    (tblmrg(j3,idabsq(j1)).eq.0)) then
                        jj0=idabsq(j1)+2**(j2-1)+2**(j3-1)
                        pitmp=pi(idabsq(j1),j5)*piprp(jj0,j5)*2.d0
                        pitmp=pitmp*cclrnzprdct(eps(1:4,j2),eps(1:4,j3))
                        pi(jj0,j5)=pi(jj0,j5)-pitmp
                     endif
                  enddo
               enddo
            enddo
            jhighq=jhighqnw
            idabsq=idabsqnw
         enddo
!
      enddo
c
      return
      end
C***********************************************************************
      subroutine slashcv(cv,cvsl)
C***********************************************************************
c
      implicit none
c
      complex*16 cvsl(4,4),cv(4)
c
      real*8 gmn(4)/1.d0,-1.d0,-1.d0,-1.d0/
      complex*16 gam(4,4,5),iden(4,4)             !N.B (gamma_\mu)_{ij} ==
      common/gamma/gam,iden                       ! gam(j,i,mu)
!                                 keep gamma matrixes here in common elsewhere
      data gam/(1.,0.),(0.,0),(0.,0.),(0.,0.),(0.,0.)
     >     ,(1.,0.),(0.,0.),(0.,0.),(0.,0.),(0.,0.),
     >     (-1.,0.),(0.,0.),(0.,0.),(0.,0.), (0.,0.),(-1.,0.), !gamma0
     >     (0.,0.),(0.,0.),(0.,0.),(1.,0.),(0.,0.),
     >     (0.,0.),(1.,0.),(0.,0.),(0.,0.),(-1.,0.),
     >     (0.,0.),(0.,0.),(-1.,0.),(0.,0.),(0.,0.),(0.,0.), !gamma1
     >     (0.,0.),(0.,0.),(0.,0.),(0.,-1.),(0.,0.),
     >     (0.,0.),(0.,1.),(0.,0.),(0.,0.),(0.,1.),
     >     (0.,0.),(0.,0.),(0.,-1.),(0.,0.),(0.,0.), (0.,0.), !gamma2
     >     (0.,0.),(0.,0.),(1.,0.),(0.,0.),(0.,0.),
     >     (0.,0.),(0.,0.),(-1.,0.),(-1.,0.),(0.,0.),
     >     (0.,0.),(0.,0.),(0.,0.),(1.,0.),(0.,0.),(0.,0.), !gamma3
     >     (0.,0.),(0.,0.),(1.,0.),(0.,0.),(0.,0.),
     >     (0.,0.),(0.,0.),(1.,0.),(1.,0.),(0.,0.),
     >     (0.,0.),(0.,0.),(0.,0.),(1.,0.),(0.,0.),(0.,0.)/ !gamma5
      data iden/(1.,0.), (0.,0.), (0.,0.), (0.,0.),
     *          (0.,0.), (1.,0.),(0.,0.), (0.,0.), (0.,0.), (0.,0.),
     *          (1.,0.), (0.,0.),(0.,0.), (0.,0.), (0.,0.), (1.,0.)/
c
      integer j1,j2,j3
c
      do j1=1,4
         do j2=1,4
            cvsl(j1,j2)=(0.d0,0.d0)
            do j3=1,4
!               cvsl(j1,j2)=cvsl(j1,j2)+gmn(j3)*gam(j2,j1,j3)*cv(j3)
               cvsl(j1,j2)=cvsl(j1,j2)+gmn(j3)*gam(j1,j2,j3)*cv(j3)  !try this
            enddo
         enddo
      enddo
c
      return
      end
C***********************************************************************
      subroutine slashrv(rv,cvsl)
C***********************************************************************
c
      implicit none
c
      complex*16 cvsl(4,4)
      real*8 rv(4)
c
      real*8 gmn(4)/1.d0,-1.d0,-1.d0,-1.d0/
      complex*16 gam(4,4,5),iden(4,4)             !N.B (gamma_\mu)_{ij} ==
      common/gamma/gam,iden                       ! gam(j,i,mu)
c
      integer j1,j2,j3
c
      do j1=1,4
         do j2=1,4
            cvsl(j1,j2)=(0.d0,0.d0)
            do j3=1,4
!               cvsl(j1,j2)=cvsl(j1,j2)+gmn(j3)*gam(j2,j1,j3)*rv(j3)
               cvsl(j1,j2)=cvsl(j1,j2)+gmn(j3)*gam(j1,j2,j3)*rv(j3) ! try this
            enddo
         enddo
      enddo
c
      return
      end

c
c************************************************************************
      subroutine fldbr(hl,p,mss,spnbr)
c************************************************************************
c
      implicit none
c
c     INPUT:
c             real*8 HL spinor helicity
c             real*8 P(4), spinor momentum
c             real*8 MSS, spinor mass
c
c     OUTPUT:
c             complex*16 spnbr(4)
c
      real*8 hl,p(4),mss
c
      complex*16 spnbr(4)
c
      integer j1,j2
      real*8 ptmp(4),hl0
c
      if(p(1).lt.0.d0) then
         do j1=1,4
            ptmp(j1)=-p(j1)
         enddo
      else
         do j1=1,4
            ptmp(j1)=p(j1)
         enddo
      endif
      hl0=hl
      call fermionbarsources(hl0,spnbr,ptmp,mss)
c
      return
      end
c************************************************************************
      subroutine fld(hl,p,mss,spn)
c************************************************************************
c
      implicit none
c
c     INPUT:
c             real*8 HL spinor helicity
c             real*8 P(4), spinor momentum
c             real*8 MSS, spinor mass
c
c     OUTPUT:
c             complex*16 SPN(4)
c
      real*8 hl,p(4),mss
c
      complex*16 spn(4)
c
      real*8 ptmp(4)
      integer j1
c
      if(p(1).lt.0.d0) then
         do j1=1,4
            ptmp(j1)=-p(j1)
         enddo
      else
         do j1=1,4
            ptmp(j1)=p(j1)
         enddo
      endif
      call fermionsources(hl,spn,ptmp,mss)
c
      return
      end
c************************************************************************
      function rrlrnzprdct(rp1,rp2)
c************************************************************************
      implicit none
c
      real*8 rp1(4),rp2(4),rrlrnzprdct
c
      rrlrnzprdct=rp2(1)*rp1(1)-rp2(2)*rp1(2)-rp2(3)*rp1(3)
     .     -rp2(4)*rp1(4)
c
      return
      end
c************************************************************************
      function crlrnzprdct(rp1,cp2)
c************************************************************************
      implicit none
c
      complex*16 crlrnzprdct,cp2(4)
      real*8 rp1(4)
c
      crlrnzprdct=cp2(1)*rp1(1)-cp2(2)*rp1(2)-cp2(3)*rp1(3)
     .     -cp2(4)*rp1(4)
c
      return
      end
c************************************************************************
      function cclrnzprdct(cp1,cp2)
c************************************************************************
      implicit none
c
      complex*16 cclrnzprdct,cp2(4),cp1(4)
c
      cclrnzprdct=cp2(1)*cp1(1)-cp2(2)*cp1(2)-cp2(3)*cp1(3)
     .     -cp2(4)*cp1(4)
c
      return
      end
c************************************************************************
      subroutine photpol(pphot,phel,eps)
c************************************************************************
c
c     INPUT: real*8 PPHOT(4), photon momentum
c            real*8 PHEL, photon helicity
c
c     OUTPUT: complex*16 EPS(4)
c
      implicit none
c
      real*8 pphot(4),phel
      complex*16 eps(4)
c
      integer j1
      real*8 m0
c
      if(phel.gt.0) then
         j1=1
      elseif(phel.gt.-1.d10) then
         j1=2
      else
         eps=pphot
         return
      endif
c
      m0=0.d0
      call sourcemassboson(phel,eps,pphot,m0)
c
      return
      end

!

C***********************************************************************
          subroutine fermionsources(spinsoura,fieldaux ,mom,mass)
C***********************************************************************
C
C This subroutine return the initialized fermion field.
C Elicity heigenstates
C
          implicit none
C
          real*8  mass         !containing the mass of the external particle
          real*8  mom(4)          !array containing the momenta of the external particle
          real*8 spinsoura    !array containing the spin of the source
          real*8 p,p3p,p3m,mp,coeffp,coeffm
C
          complex*16 fieldaux(4)  !array returning the fermion field configuration
          complex*16 im  !immaginary unity in complex representation
          complex*16 p1p
          data im/(0.,1.)/
          integer spinsour
C
C Static variables
C
          save im
C
C
          p=sqrt(mom(2)**2+mom(3)**2+mom(4)**2)
          p3p=p+mom(4)
          p3m=p-mom(4)
          mp=mass+mom(1)
          p1p=mom(2)+mom(3)*im
C
          if(abs(spinsoura).lt.0.5) spinsoura=-spinsoura
          spinsour=nint(100*spinsoura)
          if(abs(p3m).lt.1.d-10.or.abs(p3p).lt.1.d-10)then
           call fs(spinsour,fieldaux ,mom,mass)
           return
          endif
C
          coeffp=1./Sqrt(2.*p*mp*p3p)
          coeffm=1./Sqrt(2.*p*mp*p3m)
C
C "spin up" ingoing fermion
C
           if (spinsour.eq.49) then
            fieldaux(1)=coeffp*p3p*mp
            fieldaux(2)=coeffp*p1p*mp
            fieldaux(3)=coeffp*p3p*p
            fieldaux(4)=coeffp*p1p*p
           endif
C
C "spin down" ingoing fermion
C
           if (spinsour.eq.-49) then
            fieldaux(1)=coeffm*p3m*mp
            fieldaux(2)=-coeffm*p1p*mp
            fieldaux(3)=-coeffm*p3m*p
            fieldaux(4)=coeffm*p1p*p
           endif
C
C "spin up" outgoing antifermion
C
           if (spinsour.eq.51) then
            fieldaux(1)=-coeffm*p3m*p
            fieldaux(2)=coeffm*p1p*p
            fieldaux(3)=coeffm*p3m*mp
            fieldaux(4)=-coeffm*p1p*mp
           endif
C
C "spin down" outgoing antifermion
C
           if (spinsour.eq.-51) then
            fieldaux(1)=coeffp*p3p*p
            fieldaux(2)=coeffp*p1p*p
            fieldaux(3)=coeffp*p3p*mp
            fieldaux(4)=coeffp*p1p*mp
           endif
C
           return
           end

C***********************************************************************
          subroutine fermionbarsources(spinsoura,fieldaux ,mom,mass)
C***********************************************************************
C
C This subroutine return the initialized fermionbar field.
C Elicity heigenstates
C
          implicit none
C
          real*8  mass         !containing the mass of the external particle
          real*8  mom(4)          !array containing the momenta of the external particle
          real*8 spinsoura    !array containing the spin of the source
          real*8 p,p3p,p3m,mp,coeffp,coeffm
C
          complex*16 fieldaux(4)     !array returning the fermion field configuration
          complex*16 im  !immaginary unity in complex representation
          complex*16 p1p
          data im/(0.,1.)/
          integer spinsour
C
C Static variables
C
          save im
C
C
          p=sqrt(mom(2)**2+mom(3)**2+mom(4)**2)
          p3p=p+mom(4)
          p3m=p-mom(4)
          mp=mass+mom(1)
          p1p=mom(2)-mom(3)*im
C
          if(abs(spinsoura).lt.0.5) spinsoura=-spinsoura
          spinsour=nint(100*spinsoura)
          if(abs(p3m).lt.1.d-10.or.abs(p3p).lt.1.d-10)then
           call fbs(spinsour,fieldaux ,mom,mass)
           return
          endif
C
          coeffp=1./Sqrt(2.*p*mp*p3p)
          coeffm=1./Sqrt(2.*p*mp*p3m)
C
C "spin up" ingoing fermion
C
           if (spinsour.eq.49) then
            fieldaux(1)=coeffp*p3p*mp
            fieldaux(2)=coeffp*p1p*mp
            fieldaux(3)=-coeffp*p3p*p
            fieldaux(4)=-coeffp*p1p*p
           endif
C
C "spin down" ingoing fermion
C
           if (spinsour.eq.-49) then
            fieldaux(1)=coeffm*p3m*mp
            fieldaux(2)=-coeffm*p1p*mp
            fieldaux(3)=coeffm*p3m*p
            fieldaux(4)=-coeffm*p1p*p
           endif
C
C "spin up" outgoing antifermion
C
           if (spinsour.eq.51) then
            fieldaux(1)=-coeffm*p3m*p
            fieldaux(2)=coeffm*p1p*p
            fieldaux(3)=-coeffm*p3m*mp
            fieldaux(4)=coeffm*p1p*mp
           endif
C
C "spin down" outgoing antifermion
C
           if (spinsour.eq.-51) then
            fieldaux(1)=coeffp*p3p*p
            fieldaux(2)=coeffp*p1p*p
            fieldaux(3)=-coeffp*p3p*mp
            fieldaux(4)=-coeffp*p1p*mp
           endif
C
           return
           end

C***********************************************************************
          subroutine fs(spinsour,fieldaux ,mom,mass)
C***********************************************************************
C
C This subroutine return the initialized fermion field.
C
          implicit none
C
          real*8  mass         !containing the mass of the external particle
          real*8  mom(4)       !array containing the momenta of the external particle
          integer spinsour    !array containing the spin of the source
C
          complex*16 fieldaux(4)     !array returning the fermion field configuration
          complex*16 im  !immaginary unity in complex representation
          data im/(0.,1.)/
C
C Static variables
C
          save im
C
C
C "spin up" ingoing fermion
C
           if(mom(4).lt.0) spinsour=-spinsour
           if (spinsour.eq.49) then
            fieldaux(1)=sqrt((mom(1)+mass))
            fieldaux(2)=0.
            fieldaux(3)=mom(4)/sqrt((mass+mom(1)))
            fieldaux(4)=mom(2)/sqrt((mass+mom(1)))
     >                         + mom(3)/sqrt((mass+mom(1)))*im
           endif
C
C "spin down" ingoing fermion
C
           if (spinsour.eq.-49) then
            fieldaux(1)=0.
            fieldaux(2)=sqrt((mom(1)+mass))
            fieldaux(3)= mom(2)/sqrt((mass+mom(1)))
     >                         - mom(3)/sqrt((mass+mom(1)))*im
            fieldaux(4)=-mom(4)/sqrt((mass+mom(1)))
                    endif
C
C "spin up" outgoing antifermion
C
           if (spinsour.eq.51) then
            fieldaux(1)=mom(4)/sqrt((mass+mom(1)))
            fieldaux(2)=mom(2)/sqrt((mass+mom(1)))
     >                         + mom(3)/sqrt((mass+mom(1)))*im
            fieldaux(3)=sqrt((mom(1)+mass))
            fieldaux(4)=0.
           endif
C
C "spin down" outgoing antifermion
C
           if (spinsour.eq.-51) then
            fieldaux(1)= mom(2)/sqrt((mass+mom(1)))
     >                         - mom(3)/sqrt((mass+mom(1)))*im
            fieldaux(2)=-mom(4)/sqrt((mass+mom(1)))
            fieldaux(3)=0.
            fieldaux(4)=sqrt((mom(1)+mass))
           endif
C
           return
           end
C***********************************************************************
          subroutine fbs(spinsour,fieldaux,mom,mass)
C***********************************************************************
C
C This subroutine return the initialized fermion field.
C
          implicit none
C
          real*8  mass        !containing the mass of the external particle
          real*8  mom(4)      !array containing the momenta of the external particle
          integer spinsour    !array containing the spin of the source
C
          complex*16 fieldaux(4)   !array returning the fermionbar field configuration
          complex*16 im           !immaginary unity in complex representation
          data im/(0.,1.)/
C
C Static variables
C
          save im
C
C
C "spin up" outgoing fermion
C
           if(mom(4).gt.0) spinsour=-spinsour
           if (spinsour.eq.49) then
            fieldaux(1)=sqrt((mom(1)+mass))
            fieldaux(2)=0.
            fieldaux(3)=-mom(4)/sqrt((mass+mom(1)))
            fieldaux(4)=-mom(2)/sqrt((mass+mom(1)))
     >                         +mom(3)/sqrt((mass+mom(1)))*im
           endif
C
C "spin down" outgoing fermion
C
           if (spinsour.eq.-49) then
            fieldaux(1)=0.
            fieldaux(2)=sqrt((mom(1)+mass))
            fieldaux(3)= -mom(2)/sqrt((mass+mom(1)))
     >                         - mom(3)/sqrt((mass+mom(1)))*im
            fieldaux(4)=mom(4)/sqrt((mass+mom(1)))
                    endif
C
C "spin up" ingoing antifermion
C
           if (spinsour.eq.51) then
            fieldaux(1)=-mom(4)/sqrt((mass+mom(1)))
            fieldaux(2)=-mom(2)/sqrt((mass+mom(1)))
     >                          +mom(3)/sqrt((mass+mom(1)))*im
            fieldaux(3)=sqrt((mom(1)+mass))
            fieldaux(4)=0.
           endif
C
C "spin down" ingoing antifermion
C
           if (spinsour.eq.-51) then
            fieldaux(1)= -mom(2)/sqrt((mass+mom(1)))
     >                         - mom(3)/sqrt((mass+mom(1)))*im
            fieldaux(2)=mom(4)/sqrt((mass+mom(1)))
            fieldaux(3)=0.
            fieldaux(4)=sqrt((mom(1)+mass))
           endif
C
           return
           end

C***************************************************************************
          subroutine sourcemassboson(spinsour,fieldaux,mom,mass)
C***************************************************************************
C
C This subroutine given the four momentum of a massive boson MOM the required
C source polarization SPINSOUR and the boson mass MASS returns in
C FIELDAUX the source term
C
          implicit none
C
          integer n               !loop index
C
          real*8 knorm2           !squared modulus of the three momentum
          real*8 mass             !massive boson mass
          real*8 massa2           !squared mass
          real*8 mom(4)           !four momentum
          real*8 nz(4),nx(4)
          real*8 sour1(4),sour2(4),sour3(4)   !longitudinal (1)
C                                and transverse (2,3) polarizations
          real*8 spinsour   !required polarization
          real*8 scalar3
          real*8 xnorm      !to normalize the sources
          complex*16 fieldaux(4)   !to return the relevan polarization
C
          data nz/0.,0.,0.,1./
          data nx/0.,1.,0.,0./
          data sour1/4*0./
          data sour2/4*0./
          data sour3/4*0./
C
          save nx,nz
          real*8 vrf(4)
C
C
C
          knorm2=mom(2)**2+mom(3)**2+mom(4)**2
C
          if (knorm2.eq.0) then
             do n=1,4
                sour1(n)=0.d0
                sour2(n)=0.d0
                sour3(n)=0.d0
             enddo
             sour1(2)=1.
             sour2(3)=1.
             sour3(4)=1.
             return
          endif
          massa2=mass**2
C
C    pol. longitudinal
C
          do n=2,4
           sour1(n)=mom(n)
          enddo
	  sour1(1)=knorm2/mom(1)
          xnorm=sqrt(scalar3(sour1,sour1))
          if(xnorm.ne.0.) then
           do n=1,4
            sour1(n)=sour1(n)/xnorm
           enddo
          endif
C
C    pol. transverse +
C
          call setvref1(mom(2:4),vrf(2:4))
!          if (mom(4)**2.gt.mom(2)**2) then
!           call vector3prod(mom,nx,sour2)
!          else
!           call vector3prod(mom,nz,sour2)
!          endif
          call vector3prod(mom,vrf,sour2)
          xnorm=Sqrt(scalar3(sour2,sour2))
          do n=1,4
           sour2(n)=sour2(n)/xnorm
          enddo
C
C    pol. transverse -
C
          call vector3prod(mom,sour2,sour3)
          xnorm=sqrt(scalar3(sour3,sour3))
          do n=1,4
           sour3(n)=sour3(n)/xnorm
          enddo
C
          do n=1,4
           fieldaux(n)=0.
           if(nint(spinsour).eq.0)fieldaux(n)=sour1(n)
           if(nint(spinsour).eq.1)fieldaux(n)=sour2(n)
           if(nint(spinsour).eq.-1)fieldaux(n)=sour3(n)
          enddo
C
          return
          end
C*********************************************************************
	  subroutine vector3prod(v1,v2,vfin)
C*********************************************************************
C
          implicit none
C
           real*8 v1(4)
           real*8 v2(4)
           real*8 vfin(4)
C
           vfin(2)=v1(3)*v2(4)-v1(4)*v2(3)
           vfin(3)=v1(4)*v2(2)-v1(2)*v2(4)
           vfin(4)=v1(2)*v2(3)-v1(3)*v2(2)
           vfin(1)=0
C
           return
           end
C***********************************************************************
           function scalar3(v1,v2)
C***********************************************************************
C
           implicit none
C
           real*8 scalar3
	   real*8 v1(4)
           real*8 v2(4)
C
           scalar3=abs(v1(1)*v2(1)-v1(2)*v2(2)-v1(3)*v2(3)-v1(4)*v2(4))
C
            return
            end
C***********************************************************************
      subroutine setvref(p)
C***********************************************************************
      implicit none
!
      real*8 p(3,2)
!
      real*8 tmp
      parameter (tmp=1.d0/sqrt(3.d0))
      real*8 vref(3)/tmp,tmp,tmp/,up(3,2)
      common/vrq/vref,up
      real*8 c1,c2,tmpv(3)
!
      up(1:3,1)=p(1:3,1)/sqrt(dot_product(p(1:3,1),p(1:3,1)))
      up(1:3,2)=p(1:3,2)/sqrt(dot_product(p(1:3,2),p(1:3,2)))
!
      vref=1.d0/sqrt(3.d0)*(/1.d0,1.d0,1.d0/)
      c1=1.d0-abs(dot_product(vref,up(1:3,1)))
      c2=1.d0-abs(dot_product(vref,up(1:3,2)))
      if (min(c1,c2).gt.(0.02d0)) return
!
      vref=1.d0/sqrt(3.d0)*(/1.d0,1.d0,-1.d0/)
      c1=1.d0-abs(dot_product(vref,up(1:3,1)))
      c2=1.d0-abs(dot_product(vref,up(1:3,2)))
      if (min(c1,c2).gt.(0.02d0)) return
!
      vref=1.d0/sqrt(3.d0)*(/1.d0,-1.d0,1.d0/)
      c1=1.d0-abs(dot_product(vref,up(1:3,1)))
      c2=1.d0-abs(dot_product(vref,up(1:3,2)))
      if (min(c1,c2).gt.(0.02d0)) return
!
      vref=1.d0/sqrt(3.d0)*(/-1.d0,1.d0,1.d0/)
      c1=1.d0-abs(dot_product(vref,up(1:3,1)))
      c2=1.d0-abs(dot_product(vref,up(1:3,2)))
      if (min(c1,c2).gt.(0.02d0)) return
!
      return
      end
C***********************************************************************
      subroutine setvref1(k,vrf)
C***********************************************************************
!
      implicit none
!
      real*8 k(3)
      real*8 vrf(3)
!
      real*8 vref(3),up(3,2)
      common/vrq/vref,up
      real*8 c1,c2,ck
      real*8 uk(3)
      integer j1
      logical cls
      real*8 c,s
      parameter (c=(120.d0/122.d0),s=(22.d0/122.d0))
!
      uk=k/sqrt(dot_product(k,k))
      ck = 1.d0-abs(dot_product(uk,vref))
      vrf=vref
      if(ck.gt.0.02d0) return
      j1=0
      do while(j1.lt.100)
         if(abs(vref(1)).le.min(abs(vref(2)),abs(vref(3)))) then
            vrf(2)=c*vref(2)+s*vref(3)
            vrf(3)=-s*vref(2)+c*vref(3)
            vref=vrf
            ck = 1.d0-abs(dot_product(uk,vrf))
            if(ck.gt.0.02d0) then
               c1=1.d0-abs(dot_product(up(1:3,1),vrf))
               if(c1.gt.0.02d0) then
                  c2=1.d0-abs(dot_product(up(1:3,2),vrf))
                  if(c2.gt.0.02d0) return
               endif
            endif
         elseif(abs(vref(2)).le.min(abs(vref(1)),abs(vref(3)))) then
            vrf(1)=c*vref(1)+s*vref(3)
            vrf(3)=-s*vref(1)+c*vref(3)
            vref=vrf
            ck = 1.d0-abs(dot_product(uk,vrf))
            if(ck.gt.0.02d0) then
               c1=1.d0-abs(dot_product(up(1:3,1),vrf))
               if(c1.gt.0.02d0) then
                  c2=1.d0-abs(dot_product(up(1:3,2),vrf))
                  if(c2.gt.0.02d0) return
               endif
            endif
         elseif(abs(vref(3)).le.min(abs(vref(2)),abs(vref(1)))) then
            vrf(2)=c*vref(2)+s*vref(1)
            vrf(1)=-s*vref(2)+c*vref(1)
            vref=vrf
            ck = 1.d0-abs(dot_product(uk,vrf))
            if(ck.gt.0.02d0) then
               c1=1.d0-abs(dot_product(up(1:3,1),vrf))
               if(c1.gt.0.02d0) then
                  c2=1.d0-abs(dot_product(up(1:3,2),vrf))
                  if(c2.gt.0.02d0) return
               endif
            endif
         endif
      enddo
!
      return
      end

C***********************************************************************
      subroutine eeeesumpartc(p,mss,nph,pph,nsum,lfix,mesqtot)
C***********************************************************************
!     e+e- -> e+e- + nph gamma, stesse convenzioni di eeee di ALPHA
!     (spinori, photonpropagator con vpolc), ma con polarizzazioni dei
!     fotoni CIRCOLARI:  eps(+-) = (e2 +- i e3)/sqrt(2), dove e2, e3
!     sono le polarizzazioni lineari reali di photpol(+1), photpol(-1).
!
!     Somma |M|^2 su: 4 spin fermionici x elicita' dei fotoni 1..nsum;
!     i fotoni nsum+1..nph hanno elicita' fissata dai bit di lfix
!     (bit j-1 acceso = +; i bit 0..nsum-1 di lfix devono essere 0).
!     Con nsum=nph (lfix=0) e' la somma completa, identica (invarianza
!     per cambio di base) a  sum_jspn eeee(p,jspn,.false.,...).
!     Uso tipico (stima non distorta della somma completa):
!        k  = intero casuale uniforme in [0, 2**(nph-nsum)-1]
!        call eeeesumpartc(p,mss,nph,pph,nsum,k*2**nsum,s)
!        s  = s * 2**(nph-nsum)
!     In base circolare, nel limite soffice/collineare, tutte le
!     elicita' dei fotoni non sommati danno lo stesso |M|^2: la stima
!     ha varianza quasi nulla. Per nsum=nph-1 e' esatta (simmetria di
!     inversione di tutte le elicita').
!     Ottimizzazioni (nessuna approssimazione): propagatori calcolati
!     una volta; campi off-shell per (sottoinsieme S, elicita' in S);
!     correnti sulle coppie disgiunte (A,B); gamma sparse.
!     Memoria ~ 2**(nph+nsum): con nsum piccolo vale fino a nph=10.
!     nph > nfmx (10): loop su eeee (base LINEARE di ALPHA).
!     Output: mesqtot = sum |amp|^2 (stessa normalizzazione di eeee)
!
      implicit none
      include 'prm.f'
      integer nfer,nfmx,nsx
      parameter (nfer=4,nfmx=10,nsx=2**nfmx-1)
      integer nph,nsum,lfix,fm,free,base,jsub,jspn,jj
      real*8 mm
      real*8 p(4,nfer),pph(4,nphmx),mss(nfer),mesqtot
!
      complex*16 gam(4,4,5),iden(4,4)
      common/gamma/gam,iden
!
      complex*16 frm(4,4,nsx,nfer),epsl(4,4,nfmx,2),psl(4,4)
      complex*16 kksl(4,4),u0(4,nfer,2),epstmp(4),epsa(4),epsb(4)
      complex*16, allocatable, save :: psi(:,:,:,:,:),cc(:,:,:,:,:,:)
      integer, save :: nsal = -1, fmal = -1
      complex*16 d13(0:nsx),d14(0:nsx),amp,t(4),x,g,a1,a2,a3,a4
      complex*16 photonpropagator
      external photonpropagator
      real*8 kk(4,0:nsx),den,rrlrnzprdct,q(4),spv(nfer),hph
      external rrlrnzprdct
      integer ns,js,ja,jb,j,a,h,i,mu,jl,jla,jlb,jr,jlr,jf,jfc,jsc
      integer h1,h2,h3,h4,hj,n
!     matrici gamma sparse: gam(gk(n,mu),gi(n,mu),mu) = gv(n,mu)
      integer nnz(4),gk(16,4),gi(16,4),k
      complex*16 gv(16,4)
      logical first
      data first/.true./
      save first,nnz,gk,gi,gv
      save frm,d13,d14,kk
!
      fm=2**nsum-1
      if (nph.gt.nfmx) then
         mesqtot=0.d0
         do jj=0,2**(4+nsum)-1
            jspn=jj+2**(4+nsum)*(lfix/2**nsum)
            call eeee(p,jspn,.false.,mss,nph,pph,mm)
            mesqtot=mesqtot+mm
         enddo
         return
      endif
      if (first) then
         first=.false.
         do mu=1,4
            nnz(mu)=0
            do k=1,4
               do i=1,4
                  if (abs(gam(k,i,mu)).gt.0.d0) then
                     nnz(mu)=nnz(mu)+1
                     gk(nnz(mu),mu)=k
                     gi(nnz(mu),mu)=i
                     gv(nnz(mu),mu)=gam(k,i,mu)
                  endif
               enddo
            enddo
         enddo
      endif
      ns=2**nph-1
      if (ns.ne.nsal.or.fm.ne.fmal) then
         if (allocated(psi)) deallocate(psi,cc)
c        psi(spinore, h, fermione, L, S) ; cc(mu, tipo, h1, h2, L, S)
c        L e' memorizzato solo con i bit dei fotoni sommati (L&fm):
c        i bit dei fotoni fissati sono determinati da S (= lfix&S)
c        tipi: 1=13, 2=24, 3=14, 4=23
         allocate(psi(4,2,nfer,0:fm,0:ns),cc(4,4,2,2,0:fm,0:ns))
         nsal=ns
         fmal=fm
      endif
!
!     --- parte indipendente dall'elicita'
      kk(:,0)=0.d0
      do js=1,ns
         do j=1,nph
            if(btest(js,j-1)) then
               kk(:,js)=kk(:,ibclr(js,j-1))+pph(:,j)
               exit
            endif
         enddo
      enddo
      do a=1,nfer
         call slashrv(p(1,a),psl)
         do js=1,ns
            call slashrv(kk(1,js),kksl)
            den=2.d0*rrlrnzprdct(p(1,a),kk(1,js))
     .           +rrlrnzprdct(kk(1,js),kk(1,js))
            frm(:,:,js,a)=kksl+psl
            if(a.le.nfer/2) frm(:,:,js,a)=-frm(:,:,js,a)
            do i=1,4
               frm(i,i,js,a)=frm(i,i,js,a)+mss(a)
            enddo
            frm(:,:,js,a)=frm(:,:,js,a)/den
         enddo
      enddo
      do js=0,ns
         q=p(:,1)+p(:,3)+kk(:,js)
         d13(js)=photonpropagator(q)
         q=p(:,1)+p(:,4)+kk(:,js)
         d14(js)=photonpropagator(q)
      enddo
!     h=1 -> elicita' -1, h=2 -> +1  (fotoni: bit di L acceso = +1)
!     [circ] polarizzazioni circolari: eps(+-) = (e2 +- i e3)/sqrt2,
!     con e2,e3 le polarizzazioni lineari reali di photpol (+1,-1)
      do j=1,nph
         call photpol(pph(1,j),1.d0,epsa)
         call photpol(pph(1,j),-1.d0,epsb)
         epstmp=(epsa-(0.d0,1.d0)*epsb)/sqrt(2.d0)
         call slashcv(epstmp,epsl(1,1,j,1))
         epstmp=(epsa+(0.d0,1.d0)*epsb)/sqrt(2.d0)
         call slashcv(epstmp,epsl(1,1,j,2))
      enddo
      spv(1)=0.49d0
      spv(2)=0.51d0
      spv(3)=0.51d0
      spv(4)=0.49d0
      do a=1,nfer
         do h=1,2
            if(a.le.nfer/2) then
               call fld(dble(2*h-3)*spv(a),p(1,a),mss(a),u0(1,a,h))
            else
               call fldbr(dble(2*h-3)*spv(a),p(1,a),mss(a),u0(1,a,h))
            endif
         enddo
      enddo
!
!     --- campi off-shell psi(:,S,L): S fotoni assorbiti, L = quelli
!         con elicita' +1 (L sottoinsieme di S)
      do a=1,nfer
         do h=1,2
            psi(:,h,a,0,0)=u0(:,a,h)
            do js=1,ns
               free=iand(js,fm)
               base=iand(lfix,js)
               jsub=free
 10            continue
               jl=base+jsub
               t=(0.d0,0.d0)
               do j=1,nph
                  if(.not.btest(js,j-1)) cycle
                  jr=ibclr(js,j-1)
                  jlr=iand(ibclr(jl,j-1),fm)
                  hj=1
                  if(btest(jl,j-1)) hj=2
                  if(a.gt.nfer/2) then
                     do i=1,4
                        t(i)=t(i)+epsl(i,1,j,hj)*psi(1,h,a,jlr,jr)
     .                       +epsl(i,2,j,hj)*psi(2,h,a,jlr,jr)
     .                       +epsl(i,3,j,hj)*psi(3,h,a,jlr,jr)
     .                       +epsl(i,4,j,hj)*psi(4,h,a,jlr,jr)
                     enddo
                  else
                     do i=1,4
                        t(i)=t(i)+psi(1,h,a,jlr,jr)*epsl(1,i,j,hj)
     .                       +psi(2,h,a,jlr,jr)*epsl(2,i,j,hj)
     .                       +psi(3,h,a,jlr,jr)*epsl(3,i,j,hj)
     .                       +psi(4,h,a,jlr,jr)*epsl(4,i,j,hj)
                     enddo
                  endif
               enddo
               if(a.gt.nfer/2) then
                  do i=1,4
                     psi(i,h,a,jsub,js)=frm(i,1,js,a)*t(1)
     .                    +frm(i,2,js,a)*t(2)+frm(i,3,js,a)*t(3)
     .                    +frm(i,4,js,a)*t(4)
                  enddo
               else
                  do i=1,4
                     psi(i,h,a,jsub,js)=t(1)*frm(1,i,js,a)
     .                    +t(2)*frm(2,i,js,a)+t(3)*frm(3,i,js,a)
     .                    +t(4)*frm(4,i,js,a)
                  enddo
               endif
               if(jsub.gt.0) then
                  jsub=iand(jsub-1,free)
                  goto 10
               endif
            enddo
         enddo
      enddo
!
!     --- correnti c(mu,S,L): somma su A sottoinsieme di S, B = S-A
      do js=0,ns
         free=iand(js,fm)
         base=iand(lfix,js)
         jsub=free
 20      continue
         jl=base+jsub
         cc(:,:,:,:,jsub,js)=(0.d0,0.d0)
         ja=js
 30      continue
         jb=js-ja
         jla=iand(jsub,ja)
         jlb=iand(jsub,jb)
         do h1=1,2
            do h2=1,2
               do mu=1,4
                  a1=(0.d0,0.d0)
                  a2=(0.d0,0.d0)
                  a3=(0.d0,0.d0)
                  a4=(0.d0,0.d0)
                  do n=1,nnz(mu)
                     k=gk(n,mu)
                     i=gi(n,mu)
                     g=gv(n,mu)
                     x=g*psi(k,h1,1,jla,ja)
                     a1=a1+x*psi(i,h2,3,jlb,jb)
                     a3=a3+x*psi(i,h2,4,jlb,jb)
                     x=g*psi(k,h1,2,jla,ja)
                     a2=a2+x*psi(i,h2,4,jlb,jb)
                     a4=a4+x*psi(i,h2,3,jlb,jb)
                  enddo
                  cc(mu,1,h1,h2,jsub,js)=cc(mu,1,h1,h2,jsub,js)+a1
                  cc(mu,2,h1,h2,jsub,js)=cc(mu,2,h1,h2,jsub,js)+a2
                  cc(mu,3,h1,h2,jsub,js)=cc(mu,3,h1,h2,jsub,js)+a3
                  cc(mu,4,h1,h2,jsub,js)=cc(mu,4,h1,h2,jsub,js)+a4
               enddo
            enddo
         enddo
         if(ja.gt.0) then
            ja=iand(ja-1,js)
            goto 30
         endif
         if(jsub.gt.0) then
            jsub=iand(jsub-1,free)
            goto 20
         endif
      enddo
!
!     --- ampiezze: per ogni elicita' dei fotoni (jf) e dei fermioni
      mesqtot=0.d0
      do jsub=0,fm
         jf=lfix+jsub
         do h1=1,2
          do h2=1,2
           do h3=1,2
            do h4=1,2
               amp=(0.d0,0.d0)
               do js=0,ns
                  jsc=ns-js
                  jl=iand(jsub,js)
                  jfc=iand(jsub,jsc)
                  x=cc(1,1,h1,h3,jl,js)*cc(1,2,h2,h4,jfc,jsc)
     .                 -cc(2,1,h1,h3,jl,js)*cc(2,2,h2,h4,jfc,jsc)
     .                 -cc(3,1,h1,h3,jl,js)*cc(3,2,h2,h4,jfc,jsc)
     .                 -cc(4,1,h1,h3,jl,js)*cc(4,2,h2,h4,jfc,jsc)
                  g=cc(1,3,h1,h4,jl,js)*cc(1,4,h2,h3,jfc,jsc)
     .                 -cc(2,3,h1,h4,jl,js)*cc(2,4,h2,h3,jfc,jsc)
     .                 -cc(3,3,h1,h4,jl,js)*cc(3,4,h2,h3,jfc,jsc)
     .                 -cc(4,3,h1,h4,jl,js)*cc(4,4,h2,h3,jfc,jsc)
                  amp=amp+d13(js)*x-d14(js)*g
               enddo
               mesqtot=mesqtot+dble(amp)**2+dimag(amp)**2
            enddo
           enddo
          enddo
         enddo
      enddo
!
      return
      end
