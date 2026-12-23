****************************
      subroutine m4v(a, x, y)
      implicit none
      complex*16, intent(in)  :: a(4,4), x(4)
      complex*16, intent(out) :: y(4)
      integer :: i

      do i = 1, 4
         y(i) = a(i,1)*x(1) + a(i,2)*x(2) + a(i,3)*x(3) + a(i,4)*x(4)
      enddo
      end subroutine m4v

      subroutine v4m(x, a, y)
      implicit none
      complex*16, intent(in)  :: x(4), a(4,4)
      complex*16, intent(out) :: y(4)

      y(1) = x(1)*a(1,1) + x(2)*a(2,1) + x(3)*a(3,1) + x(4)*a(4,1)
      y(2) = x(1)*a(1,2) + x(2)*a(2,2) + x(3)*a(3,2) + x(4)*a(4,2)
      y(3) = x(1)*a(1,3) + x(2)*a(2,3) + x(3)*a(3,3) + x(4)*a(4,3)
      y(4) = x(1)*a(1,4) + x(2)*a(2,4) + x(3)*a(3,4) + x(4)*a(4,4)
      end subroutine v4m

C***********************************************************************
      subroutine eemumuee(p,jspn,optspn,mss,nph,pph,mesq)
C***********************************************************************
!
!     Input: P(i,j), fermion momentum; i=E,px,py,pz; j fermion label
!            j=1,_,6 = e-in,e+out,mu+,e+in,e-out,mu-; incoming momenta (e+-)
!            have REVERSED sign (E<0, pj->-pj)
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
      parameter (nfer=6)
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
      complex*16 psi(4,0:2**nphmx-1,nfer),psiout(4),psibr(4)
      complex*16 curree(4,0:2**nphmx-1,4),amp,currtmp(4,0:2**nphmx-1,2)
      complex*16 currmumu(4,0:2**nphmx-1)
      complex*16 cclrnzprdct,photonpropagator
      real*8 rrlrnzprdct,pcurr(4,2)
      logical frst/.true./,mrg
      integer j1,j2,j3,jj
      integer tbcre(2,4)/4,1,5,2,5,1,4,2/,j4,i1,i2
      save frst,tblmrg,tbcre
      real*8 q(4),s1,s2,pspne,pspnm,prb,r,pc(4)
!
      real*8 pi,aem,emchgsq
      parameter (pi=acos(-1.d0))
      parameter (aem=1.d0/137.d0)
      parameter (emchgsq=4.d0*pi*aem)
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
      s2=sign(1.d0,spn(3))
      jj=jj/2
      spn(4)=0.51d0
      if (mod(jj,2).eq.0) spn(4)=-0.51d0
      jj=jj/2
      s1=s1*sign(1.d0,spn(4))
      spn(5)=0.49d0
      if (mod(jj,2).eq.0) spn(5)=-0.49d0
      s2=s2*sign(1.d0,spn(5))
      jj=jj/2
      spn(6)=0.49d0
      if (mod(jj,2).eq.0) spn(6)=-0.49d0
      s2=s2*sign(1.d0,spn(6))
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
                  do j4=1,4
                     i1=tbcre(1,j4)
                     i2=tbcre(2,j4)
                     curree(j3,jj,j4)=dot_product(conjg(psi(1:4,j2,i1)),
     .                    matmul(psi(1:4,j1,i2),gam(1:4,1:4,j3)) )
     .                    +curree(j3,jj,j4) !  gamma matrix are transposed
                     if(j1.ne.j2) curree(j3,jj,j4)=
     .                    dot_product(conjg(psi(1:4,j1,i1)),
     .                    matmul(psi(1:4,j2,i2),gam(1:4,1:4,j3)) )
     .                    +curree(j3,jj,j4) !  gamma matrix are transposed, e+in,e-in
                  enddo
                  currmumu(j3,jj)=dot_product(conjg(psi(1:4,j1,6)),
     .                 matmul(psi(1:4,j2,3),gam(1:4,1:4,j3)) )
     .                 +currmumu(j3,jj)  !  gamma matrix are transposed
                  if(j1.ne.j2) currmumu(j3,jj)=
     .                 dot_product(conjg(psi(1:4,j2,6)),
     .                 matmul(psi(1:4,j1,3),gam(1:4,1:4,j3)) )
     .                 +currmumu(j3,jj) !  gamma matrix are transposed
               enddo
               q=0.d0
               do j4=1,nph
                  if(tblmrg(j4,jj).eq.1) q=q+pph(1:4,j4)
               enddo
               do j4=1,4
                  i1=tbcre(1,j4)
                  i2=tbcre(2,j4)
                  pc=p(1:4,i1)+p(1:4,i2)+q
                  curree(1:4,jj,j4)=curree(1:4,jj,j4)/
     .                 rrlrnzprdct(pc,pc)
               enddo
               pc=p(1:4,3)+p(1:4,6)+q
               currmumu(1:4,jj)=currmumu(1:4,jj)/
     .              rrlrnzprdct(pc,pc)
            endif
         enddo
      enddo
!
      pcurr(1:4,1)=p(1:4,1)+p(1:4,5)
      pcurr(1:4,2)=p(1:4,2)+p(1:4,4)
      currtmp(1:4,0:2**nphmx-1,1)=curree(1:4,0:2**nphmx-1,3)
      currtmp(1:4,0:2**nphmx-1,2)=curree(1:4,0:2**nphmx-1,4)
      call absphotoncurrfld(p(1:4,3),spn(3),mss(3),nph,pph,epsph,
     .     pcurr,currtmp,psiout)   ! peripheral
      call fldbr(spn(6),p(1:4,6),mss(6),psibr)
      amp=dot_product(conjg(psibr),psiout)
      mesq=abs(amp)**2*prb*emchgsq**(4+nph)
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
      subroutine eegmgm(p,jspn,optspn,mss,nph,pph,mesq)
C***********************************************************************
!
!     Input: P(i,j), fermion momentum; i=E,px,py,pz; j fermion label
!            j=1,2 = e-,e+; incoming momenta (e+-) have REVERSED
!            sign (E<0, pj->-pj)
!            JSPN=0,2**(NFER+NPH)-1 label to select helicity configuration
!            OPTSPN, for optimization over helicity configuration. If .TRUE.
!              then a hit or miss is performed and if fails MESQ=0 is returned
!              if .FALSE. all helicities come with weight=1
!            MSS(i) fermion masses
!            NPH, photons number, NPH <=NPHMX which is a parameter in PRM.INC
!            PPH(i,j); photon momentum of the j-th photon
!     Outpun: MESQ, squared matrix element. NB alphaem = 1/(4 pi) (Qelectron=1)
!
      implicit none
!
      include 'prm.f'
!
      integer nfer
      parameter (nfer=2)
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
      complex*16 psi(4,0:2**nphmx-1,1),psi1(4)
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
      s1=s1*sign(1.d0,spn(2))
      jj=jj/2
      do j1=1,nph
         epsph(j1)=1.d0
         if (mod(jj,2).eq.0) epsph(j1)=-1.d0
         jj=jj/2
      enddo
      if(s1.gt.0.d0) then
         pspne=1.d0
      else
         pspne=(mss(1)/min(p(1,1),p(1,2)))**2*1.d1
         pspne=max(0.1d0,pspne)
         pspne=min(1.d0,pspne)
      endif
      prb=pspne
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
      call absphotonfld(p(1:4,2),nfer-1,spn(2),mss(2),nph,pph,epsph,psi)
      call fld(spn(1),p(1:4,1),mss(1),psi1)
      amp=dot_product(conjg(psi1),psi(1:4,2**(nph)-1,1))
      mesq=abs(amp)**2
!
      return
      end

C***********************************************************************
      subroutine absphotoncurrfld(pfld,spnfld,mss,nphot,pphot,epsphot,
     .     pcurr,curr,psiout)
C***********************************************************************
      implicit none
c
c     Input: pfld(j), field momentum, i == (E,px,py,pz), initial state fermions E<0,
c                       final state antifermions E>0 ,
c            spnfld, field spn  +- 0.49 particles +- 0.51 antiparticles
c            mss, field mass
c            nphot, photon number
c            pphot(j,k), photon momentum, j=1,_,4 (E,px,py,pz), k= kth photon
c            epsphot(j), helicity of j-th photon
c            pcurr(i,j) total momentum of the FERMIONS in j-th current (j=1,2)
c            curr(i,j) fermionic current, j label photons absorbed by the current
c     Output: psi(i1), field after the absorption of photons and currents in any
c             possible combination. i1 spinor index;
c
      include 'prm.f'
c
      integer nphot
      real*8 pfld(4),spnfld,pphot(4,nphmx),epsphot(nphmx)
      real*8 mss,pcurr(4,2)
c
      complex*16 psiout(4),curr(4,0:2**nphmx-1,2)
c
      logical frst/.true./,tabnw(0:2**nphmx)
      save tblmrg,frst
c
      integer j1,j2,jlow,jhigh,jj,j3,jj0,idabs(2**nphmx),j4,j5,j6,j7
      integer idabsnw(2**nphmx),iter
      real*8 ptmp(4),kk(4),den,rrlrnzprdct,kksum(4,0:2**nphmx)
      complex*16 epssl(4,4,nphmx),kksl(4,4,0:2**nphmx)
      complex*16 psl(4,4),psitmp1(4),pc1sl(4,4),pc2sl(4,4),pc1c2sl(4,4)
      complex*16 psitmp(4),epstmp(4),frmprp(4,4,0:2**nphmx)
      complex*16 frmprpc1(4,4,0:2**nphmx),frmprpc2(4,4,0:2**nphmx)
      complex*16 frmprpc12(4,4,0:2**nphmx),psi(4,0:2**nphmx-1)
      complex*16 psic1(4,0:2**nphmx-1),psic2(4,0:2**nphmx-1)
      complex*16 psic12(4,0:2**nphmx-1),currsl(4,4),currsl2(4,4)
      logical logmrg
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
      ptmp=pfld
      call slashrv(ptmp,psl)
      ptmp=pcurr(1:4,1)+pfld
      call slashrv(ptmp,pc1sl)
      ptmp=pcurr(1:4,2)+pfld
      call slashrv(ptmp,pc2sl)
      ptmp=pcurr(1:4,1)+pcurr(1:4,2)+pfld
      call slashrv(ptmp,pc1c2sl)
      do j1=0,2**nphot-1
         kk=0.d0
         do j2=1,nphot
            if(tblmrg(j2,j1).eq.1) then
               kk=kk+pphot(1:4,j2)
            endif
         enddo

         kksum(1:4,j1)=kk
         call slashrv(kk,kksl(1,1,j1))
         den=2.d0*rrlrnzprdct(pfld,kksum(1,j1))
         den=den+rrlrnzprdct(kksum(1,j1),kksum(1,j1))
         den=1.d0/den
         frmprp(1:4,1:4,j1)=-(kksl(1:4,1:4,j1)+psl)
!     if(j4.le.nfer/2) frmprp(1:4,1:4,j1,j4)=
!     .           -frmprp(1:4,1:4,j1,j4)
         do j2=1,4
            frmprp(j2,j2,j1)=frmprp(j2,j2,j1)+mss
         enddo
         frmprp(1:4,1:4,j1)=frmprp(1:4,1:4,j1)*den
!
         ptmp=pcurr(1:4,1)+pfld(1:4)+kksum(1:4,j1)
         den=rrlrnzprdct(ptmp,ptmp)-mss*mss
         den=1.d0/den
         frmprpc1(1:4,1:4,j1)=-(kksl(1:4,1:4,j1)+pc1sl)
         do j2=1,4
            frmprpc1(j2,j2,j1)=frmprpc1(j2,j2,j1)+mss
         enddo
         frmprpc1(1:4,1:4,j1)=frmprpc1(1:4,1:4,j1)*den
!
         ptmp=pcurr(1:4,2)+pfld(1:4)+kksum(1:4,j1)
         den=rrlrnzprdct(ptmp,ptmp)-mss*mss
         den=1.d0/den
         frmprpc2(1:4,1:4,j1)=-(kksl(1:4,1:4,j1)+pc2sl)
         do j2=1,4
            frmprpc2(j2,j2,j1)=frmprpc2(j2,j2,j1)+mss
         enddo
         frmprpc2(1:4,1:4,j1)=frmprpc2(1:4,1:4,j1)*den
!
         ptmp=pcurr(1:4,1)+pcurr(1:4,2)+pfld+kksum(1:4,j1)
         den=rrlrnzprdct(ptmp,ptmp)-mss*mss
         den=1.d0/den
         frmprpc12(1:4,1:4,j1)=-(kksl(1:4,1:4,j1)+pc1c2sl)
         do j2=1,4
            frmprpc12(j2,j2,j1)=frmprpc12(j2,j2,j1)+mss
         enddo
         frmprpc12(1:4,1:4,j1)=frmprpc12(1:4,1:4,j1)*den
!
      enddo
c
      call fld(spnfld,pfld,mss,psi(1,0))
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
                     psi(1:4,jj0)=(0.d0,0.d0)
                     tabnw(jj0)=.false.
                     jj=jj+1
                     idabsnw(jj)=jj0
                  endif
                  psitmp=matmul(psi(1:4,idabs(j1)),
     .                 epssl(1:4,1:4,j2))
                  psitmp1=matmul(psitmp,frmprp(1:4,1:4,jj0))
                  psi(1:4,jj0)=psi(1:4,jj0)+psitmp1
               endif
            enddo
            jhigh=jj
            idabs=idabsnw
         enddo
      enddo
!
      iter=2**nphot-1
      psic1(1:4,0:iter)=(0.d0,0.d0)
      do j1=0,iter
         call slashcv(curr(1:4,j1,1),currsl)
         do j2=0,iter
            do j3=1,nphot
               logmrg=tblmrg(j3,j1)+tblmrg(j3,j2).eq.2
               if(logmrg) exit
            enddo
            if(.not.logmrg) then
               jj=j1+j2
               psic1(1:4,jj)=psic1(1:4,jj)+
     .              matmul( matmul( psi(1:4,j2),currsl ),
     .              frmprpc1(1:4,1:4,jj) )
            endif
         enddo
      enddo
      do j1=1,nphot
         do j2=0,iter
            do j3=1,nphot
               if(tblmrg(j3,j2).eq.0) then
                  jj=j3+j2
                  psic1(1:4,jj)=psic1(1:4,jj)+
     .                 matmul( matmul( psic1(1:4,j2), epssl(1:4,1:4,j3)
     .                  ), frmprpc1(1:4,1:4,jj) )
               endif
            enddo
         enddo
      enddo
!
      psic2(1:4,0:iter)=(0.d0,0.d0)
      do j1=0,iter
         call slashcv(curr(1:4,j1,2),currsl2)
         do j2=0,iter
            do j3=1,nphot
               logmrg=tblmrg(j3,j1)+tblmrg(j3,j2).eq.2
               if(logmrg) exit
            enddo
            if(.not.logmrg) then
               jj=j1+j2
               psic2(1:4,jj)=psic2(1:4,jj)+
     .              matmul( matmul( psi(1:4,j2),currsl2 ),
     .              frmprpc2(1:4,1:4,jj) )
            endif
         enddo
      enddo
      do j1=1,nphot
         do j2=0,iter
            do j3=1,nphot
               if(tblmrg(j3,j2).eq.0) then
                  jj=j3+j2
                  psic2(1:4,jj)=psic2(1:4,jj)+
     .                 matmul( matmul( psic2(1:4,j2), epssl(1:4,1:4,j3)
     .                  ), frmprpc2(1:4,1:4,jj) )
               endif
            enddo
         enddo
      enddo
!
      psic12(1:4,0:iter)=(0.d0,0.d0)
      do j1=0,iter
         call slashcv(curr(1:4,j1,1),currsl)
         call slashcv(curr(1:4,j1,2),currsl2)
         do j2=0,iter
            do j3=1,nphot
               logmrg=tblmrg(j3,j1)+tblmrg(j3,j2).eq.2
               if(logmrg) exit
            enddo
            if(.not.logmrg) then
               jj=j1+j2
               if(jj.ne.iter) then
                  psic12(1:4,jj)=psic12(1:4,jj)+
     .                 matmul( matmul( psic1(1:4,j2),currsl2 ),
     .                 frmprpc12(1:4,1:4,jj))+
     .                 matmul( matmul( psic2(1:4,j2),currsl ),
     .                 frmprpc12(1:4,1:4,jj))
               else
                  psic12(1:4,jj)=psic12(1:4,jj)+
     .                 matmul( psic1(1:4,j2),currsl2 ) +
     .                 matmul( psic2(1:4,j2),currsl )
               endif
            endif
         enddo
      enddo
!
      do j1=1,nphot
         do j2=0,iter
            do j3=1,nphot
               if(tblmrg(j3,j2).eq.0) then
                  jj=j3+j2
                  if(jj.ne.iter) then
                     psic12(1:4,jj)=psic12(1:4,jj)+
     .                    matmul( matmul( psic12(1:4,j2),
     .                    epssl(1:4,1:4,j3) ), frmprpc12(1:4,1:4,jj))
                  else
                     psic12(1:4,jj)=psic12(1:4,jj)+
     .                    matmul( psic12(1:4,j2),epssl(1:4,1:4,j3) )
                  endif
               endif
            enddo
         enddo
      enddo
!
      psiout=psic12(1:4,iter)
!
      return
      end

c************************************************************************
      subroutine trnspmtvct(cm44,cv4,cv4out)
c************************************************************************
      implicit none
c
      complex*16 cm44(4,4),cv4(4),cv4out(4)
c
      integer j1,j2
c
      do j1=1,4
         cv4out(j1)=(0.d0,0.d0)
         do j2=1,4
            cv4out(j1)=cm44(j2,j1)*cv4(j2)+cv4out(j1)
         enddo
      enddo
c
      return
      end

c
c************************************************************************
      subroutine mtvct(cm44,cv4,cv4out)
c************************************************************************
      implicit none
c
      complex*16 cm44(4,4),cv4(4),cv4out(4)
c
      integer j1,j2
c
      do j1=1,4
         cv4out(j1)=(0.d0,0.d0)
         do j2=1,4
            cv4out(j1)=cm44(j1,j2)*cv4(j2)+cv4out(j1)
         enddo
      enddo
c
      return
      end

c************************************************************************
      function rrlrnzprdctrvrt(rp1,rp2)
c************************************************************************
      implicit none
c
      real*8 rp1(4),rp2(4),rrlrnzprdctrvrt
c
      rrlrnzprdctrvrt=rp2(4)*rp1(4)-rp2(2)*rp1(2)-rp2(3)*rp1(3)
     .     -rp2(1)*rp1(1)
c
      return
      end

c************************************************************************
      subroutine eiconal(lfb,lf,lph,pff,pphot,phel,mode,eiccrr)
c************************************************************************
c
c returns eiconal factor
c
c     INPUT:
c            integer LFB,LF,LPH: fbar, f and photon labels, for optimization
c            real*8 PFF(4,2),PPHOT(4), fbar, f and photon momentum (E,px,py,pz)
c            integer MODE, for optimization
c            real*8 PHEL, photon heilicity = +-1
c     OUTPUT:
c            complex*16 EICCRR: eiconal current
c
      implicit none
c
      integer lfb,lf,lph,mode
      real*8 pff(4,2),pphot(4),phel,rrlrnzprdct
      complex*16 eps(4),eiccrr,crlrnzprdct
c
      integer nmax
      parameter (nmax=15)      !up to 100 partons
      logical tab(2,4,4,nmax)
      complex*16 eicstr(2,4,4,nmax)
      save tab,eicstr
c
      integer j1,j2,j3,j4,idbg/0/
      save idbg
c
      if(mode.eq.0) then
         do j1=1,2
            do j2=1,4
               do j3=1,4
                  do j4=1,nmax
                     tab(j1,j2,j3,j4)=.false.
                  enddo
               enddo
            enddo
         enddo
         return
      endif
c
c     DBG
c      idbg=idbg+1
c     end DBG
c
c$$$$      if(phel.gt.0.d0) then
c$$$$         j1=1
c$$$$      else
c$$$$         j1=2
c$$$$      endif
c$$$$c
c$$$$c     DBG
c$$$$      if(tab(j1,lfb,lf,lph)) then
c$$$$c      if(.false.) then
c$$$$c     end DBG
c$$$$         eiccrr=eicstr(j1,lfb,lf,lph)
c$$$$      else
c$$$$c     DBG
c$$$$c         write(*,*)'lbl  ',lph,'  pph',pphot,idbg
c$$$$c     end DBG
c$$$$         call photpol(lph,pphot,phel,mode,eps)
c$$$$         eiccrr=crlrnzprdct(pff(1,1),eps)/rrlrnzprdct(pff(1,1),pphot)
c$$$$         eiccrr=eiccrr-crlrnzprdct(pff(1,2),eps)
c$$$$     .        /rrlrnzprdct(pff(1,2),pphot)
c$$$$c     DBG
c$$$$c         if( tab(j1,lfb,lf,lph) ) then
c$$$$c            if(abs(eiccrr - eicstr(j1,lfb,lf,lph)).gt.1.d-10) then
c$$$$c               write(*,*)'lbl  ',lph,(eiccrr - eicstr(j1,lfb,lf,lph)),
c$$$$c     .              lfb,lf,j1,' eic wr',pphot,idbg
c$$$$c            endif
c$$$$c         else
c$$$$c            write(*,*)'lbl  ',lph,eiccrr,
c$$$$c     .              lfb,lf,j1,' eic nw',pphot,idbg
c$$$$c         endif
c$$$$c     end DBG
c$$$$         eicstr(j1,lfb,lf,lph)=eiccrr
c$$$$         tab(j1,lfb,lf,lph)=.true.
c$$$$      endif
c     DBG
c      write(*,*)'eiccrr',eiccrr,' eps',eps
c      write(*,*)'pff',pff
c     end DBG
c
      return
      end

c****************************************************************
      subroutine photpolrefp(q,p,lq,lp,mode,ep)
c****************************************************************
!
      implicit none
!     Return polarizations of photon with momentum Q, ep(1:4) the polarization
!     is orthogonal to reference momentum P. Convenction P==(E,px,py,pz)
!     LQ, photon label, LP ref momentum label. MODE=0 init step
!
!     INPUT
      real*8 q(4),p(4)
      integer s,lp,lq,mode
!     OUTPUT
      complex*16 ep(8)
!
      integer nmax
      parameter (nmax=15)       !up to 100 partons
      logical tab(nmax,nmax)
      complex*16 epstr(8,nmax,nmax)
      save tab,epstr
!
      integer j1,j2
      real*8 nprpp(3),r,n(3)
!
      if(mode.eq.0) then
         do j1=1,nmax
            do j2=1,nmax
               tab(j1,j2)=.false.
            enddo
         enddo
         return
      endif
!
      if(tab(lq,lp)) then
c$$$$         do j1=1,8
c$$$$            ep(j1)=epstr(j1,lq,lp)
c$$$$         enddo
c$$$$         return
c$$$$      else
c$$$$         nprpp(1)=q(3)*p(4)-q(4)*p(3)
c$$$$         nprpp(2)=q(4)*p(2)-q(2)*p(4)
c$$$$         nprpp(3)=q(2)*p(3)-q(3)*p(2)
c$$$$         if((abs(nprpp(1))+abs(nprpp(2))+abs(nprpp(3))).lt.
c$$$$     .        (1.d-14*q(1)*p(1))) then
c$$$$            write(*,*)'reference momentum collinear to photon momentum'
c$$$$            write(*,*)'other pol used collinear approx does not work'
c$$$$            r=1.d0
c$$$$            call photpol (lq,q,r,mode,ep(1))
c$$$$            r=-1.d0
c$$$$            call photpol (lq,q,r,mode,ep(5))
c$$$$            return
c$$$$         endif
c$$$$         r=sqrt(nprpp(1)**2+nprpp(3)**2+nprpp(2)**2)
c$$$$         ep(1)=(0.d0,0.d0)
c$$$$         do j1=2,4
c$$$$            ep(j1)=nprpp(j1-1)/r
c$$$$         enddo
c$$$$         r=r*q(1)
c$$$$         n(1)=(q(3)*nprpp(3)-q(4)*nprpp(2))/r
c$$$$         n(2)=(q(4)*nprpp(1)-q(2)*nprpp(3))/r
c$$$$         n(3)=(q(2)*nprpp(2)-q(3)*nprpp(1))/r
c$$$$         ep(5)=(0.d0,0.d0)
c$$$$         do j1=6,8
c$$$$            ep(j1)=n(j1-5)
c$$$$         enddo
c$$$$         tab(lq,lp)=.true.
c$$$$         do j1=1,8
c$$$$            epstr(j1,lq,lp)=ep(j1)
c$$$$         enddo
      endif
!
      return
      end

c
c***********************************************
      function rangen(r)
c***********************************************
      implicit none
      real*8 r,rangen
!
      call random_number(r)
      rangen=r
!
      return
      end

