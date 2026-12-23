      subroutine radiative_bhabha_quad(p1,p2,p3,p4,q,egmax,virtual,
     &     born,soft)
c ======================================================================
c  Virtuale nei punti periferici (|t| << me^2), tutto sull'evento
c  ricostruito in quadrupla. Sceglie da solo le funzioni di loop:
c    - evento normale       -> Collier in doppia (DD), come prima
c    - evento quasi planare -> LoopTools in quadrupla (bhpvltq)
c  Il criterio e' il determinante di Gram normalizzato dei 4 impulsi
c  indipendenti (bhqgram, in quadrupla): vicino al piano le funzioni a
c  5 punti di Collier danno NaN o picchi (Gram ~ 0 nella riduzione).
c  Per forzare LoopTools quad su qualunque punto: radiative_bhabha_quadlt
c ======================================================================
      implicit none
      double precision p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3),virtual
      double precision egmax,born,soft
      call bhquad0(p1,p2,p3,p4,q,egmax,virtual,born,soft,0)
      end

      subroutine radiative_bhabha_quadlt(p1,p2,p3,p4,q,egmax,virtual,
     &     born,soft)
c     versione "tutta quadrupla": funzioni di loop SEMPRE con LoopTools
c     quad, a prescindere dal Gram (stesso ingresso/uscita)
      implicit none
      double precision p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3),virtual
      double precision egmax,born,soft
      call bhquad0(p1,p2,p3,p4,q,egmax,virtual,born,soft,1)
      end

      subroutine bhquad0(p1,p2,p3,p4,q,egmax,virtual,born,soft,imode)
c ======================================================================
c  imode = 0: Collier DD, oppure LoopTools quad se Gram < gramlt
c  imode = 1: sempre LoopTools quad
c
c  1. ricostruisce l'evento in quadrupla dai momenti in doppia:
c     fasci esatti (E = sqrt(s)/2, lungo z), residuo di 3-impulso nel
c     fotone, riscalamento comune dei 3-impulsi finali per la conservazione
c     dell'energia; tutte le masse esattamente on-shell
c  2. prodotti scalari e invarianti x_ij in quadrupla, per la chiamata
c     diretta e per quella incrociata (p2 -> -p3, p3 -> -p2)
c  3. funzioni di loop: Collier DD sugli x_ij arrotondati in doppia
c     (bhpvdbl), oppure LoopTools quad sugli x_ij in quadrupla (bhpvltq);
c     assemblaggio IN QUADRUPLA (rbh)
c  4. Born (eerad_bornq) e soft (soft_integral_eeq) in quadrupla sullo
c     stesso evento ricostruito
c  Uscita: virtual, born, soft (in doppia).
c  Contatore: common /bhquadlt/ nltqev = eventi passati da LoopTools quad
c ======================================================================

#ifdef COLLIER
      use collier
#endif

      implicit none
      double precision p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3),virtual
      double precision egmax,born,soft,phmass
      common/softphotonmass/phmass
      real*16 qbame,qbammu,qbconv,qbal,qbpi
      common/parametersqb/qbame,qbammu,qbconv,qbal,qbpi
      real*16 qsame,qsammu,qsconv,qsal,qspi
      common/parametersq2/qsame,qsammu,qsconv,qsal,qspi
      real*16 qphm
      common/softphotonmassq/qphm
      real*16 qborn,qsoft,qeg,qphd(40,0:3),soft_integral_eeq
      external soft_integral_eeq
      real*16 b1(0:3),b2(0:3),f3(0:3),f4(0:3),fk(0:3)
      real*16 qa(4,0:3),qc(4,0:3)
      real*16 dd(10),xd(10),dc(10),xc(10)
      real*16 qme2,qame,qal,qpi,e,pz,lam,fl,dfl,a3,a4,ak,r(3)
      real*16 vss,vst,vtt,vts
      double precision ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      integer it,i
      include 'eerad/virtual_quad/npv.h'
      complex*32 pvh(npvq),cth(3)
      double precision xr(10)
      integer imode,nltqev
      common/bhquadlt/nltqev
      real*16 gram,bhqgram
      double precision cdu,cmu,cla
      external bhqgram
c --- soglia sul Gram normalizzato |det G|/max|G_ij|^4
      real*16 gramlt
      parameter (gramlt = 1q-16)
c --- sotto gramfl l'evento e' (quasi) esattamente planare: spinta minima
      real*16 gramfl
      parameter (gramfl = 1q-16)
      real*16 dk(3),un(3),g0,g1,dl0,dl
      integer ik,nplanev
      common/bhquadpl/nplanev

c --- 1. ricostruzione in quadrupla
      qame = ame
      qme2 = qame*qame
      dk = 0

      call bhqrec(p1,p2,p3,p4,q,dk,0,b1,b2,f3,f4,fk)
c --- 1b. evento (quasi) ESATTAMENTE planare (Gram < gramfl, per es. un

      gram = bhqgram(b1,b2,f3,fk)
      if (gram.lt.gramfl) then
         call bhqkick(b1,b2,f3,f4,fk,ik,un)
         g0  = sqrt(gram)
         dl0 = 1q-6*sqrt(qme2)
         dk  = dl0*un
         call bhqrec(p1,p2,p3,p4,q,dk,ik,b1,b2,f3,f4,fk)
         g1  = sqrt(bhqgram(b1,b2,f3,fk))
         dl  = dl0*(sqrt(gramfl)-g0)/(g1-g0)
         dk  = dl*un
         call bhqrec(p1,p2,p3,p4,q,dk,ik,b1,b2,f3,f4,fk)
         nplanev = nplanev + 1
      endif

c --- 2. prodotti scalari e x_ij: chiamata diretta e incrociata
      qa(1,:) = b1
      qa(2,:) = b2
      qa(3,:) = f3
      qa(4,:) = f4
      qc(1,:) = b1
      qc(2,:) = -f3
      qc(3,:) = -b2
      qc(4,:) = f4
      call bhqinv(qa,fk,dd,xd)
      call bhqinv(qc,fk,dc,xc)

c --- 3. virtuale: scelta delle funzioni di loop
      gram = bhqgram(b1,b2,f3,fk)
      qal = alpha
      qpi = pi
      if (imode.eq.1.or.gram.lt.gramlt) then
c        quasi planare: LoopTools in quadrupla
         nltqev = nltqev + 1
         cdu = 0d0
         cmu = 1d0
         cla = 0d0
#ifdef COLLIER
         call GetDeltaUV_cll(cdu)
         call GetMuUV2_cll(cmu)
         call GetMuIR2_cll(cla)
#endif
         call bhpvltq(xd,pvh,cth,cdu,cmu,cla)
         call rbh(dd,xd,qame,qal,qpi,pvh,cth,vss,vst)
         call bhpvltq(xc,pvh,cth,cdu,cmu,cla)
         call rbh(dc,xc,qame,qal,qpi,pvh,cth,vtt,vts)
      else
c        normale: Collier DD
#ifdef COLLIER
         call SetMode_cll(2)
#endif
         do i = 1,10
            xr(i) = real(xd(i),8)
         enddo
         call bhpvdbl(xr,pvh,cth)
         call rbh(dd,xd,qame,qal,qpi,pvh,cth,vss,vst)
         do i = 1,10
            xr(i) = real(xc(i),8)
         enddo
         call bhpvdbl(xr,pvh,cth)
         call rbh(dc,xc,qame,qal,qpi,pvh,cth,vtt,vts)
#ifdef COLLIER
         call SetMode_cll(1)
#endif
      endif
      virtual = real(vss+vst+vtt+vts,8)

c --- 4. Born e soft in quadrupla sullo stesso evento ricostruito
      qbame  = qame
      qbammu = ammu
      qbconv = convfac
      qbal   = qal
      qbpi   = qpi
      qsame  = qame
      qsammu = ammu
      qsconv = convfac
      qsal   = qal
      qspi   = qpi
      qphm   = phmass
      qeg    = egmax
      qphd   = 0
      call eerad_bornq(b1,b2,f3,f4,fk,qborn,qphd)
      qsoft = soft_integral_eeq(qeg,b1,b2,f3,f4)
      born = real(qborn,8)
      soft = real(qsoft,8)
      end

      subroutine bhqrec(p1,p2,p3,p4,q,dk,ik,b1,b2,f3,f4,fk)
c     ricostruzione in quadrupla dai momenti in doppia: fasci esatti lungo z,
c     residuo di 3-impulso nel fotone, eventuale spinta dk al leptone ik
c     (3 o 4) compensata dal fotone, riscalamento comune dei 3-impulsi
c     finali per la conservazione dell'energia; masse esatte on-shell
      implicit none
      double precision p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      real*16 dk(3),b1(0:3),b2(0:3),f3(0:3),f4(0:3),fk(0:3)
      integer ik,it,i
      real*16 qme2,qame,e,pz,lam,fl,dfl,a3,a4,ak,r(3)
      double precision ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      qame = ame
      qme2 = qame*qame
      e    = (real(p1(0),16)+real(p2(0),16))/2
      pz   = sqrt(e*e-qme2)
      b1 = 0
      b2 = 0
      b1(0) = e
      b2(0) = e
      b1(3) = sign(pz,real(p1(3),16))
      b2(3) = sign(pz,real(p2(3),16))
      do i = 1,3
         f3(i) = p3(i)
         f4(i) = p4(i)
         r(i)  = real(p3(i),16)+real(p4(i),16)+real(q(i),16)
     &         - real(p1(i),16)-real(p2(i),16)
         fk(i) = real(q(i),16) - r(i)
      enddo
      if (ik.eq.3) then
         do i = 1,3
            f3(i) = f3(i) + dk(i)
            fk(i) = fk(i) - dk(i)
         enddo
      elseif (ik.eq.4) then
         do i = 1,3
            f4(i) = f4(i) + dk(i)
            fk(i) = fk(i) - dk(i)
         enddo
      endif
      a3 = f3(1)**2+f3(2)**2+f3(3)**2
      a4 = f4(1)**2+f4(2)**2+f4(3)**2
      ak = sqrt(fk(1)**2+fk(2)**2+fk(3)**2)
      lam = 1
      do it = 1,6
         fl  = sqrt(lam*lam*a3+qme2)+sqrt(lam*lam*a4+qme2)+lam*ak-2*e
         dfl = lam*a3/sqrt(lam*lam*a3+qme2)+lam*a4/sqrt(lam*lam*a4+qme2)
     &       + ak
         lam = lam - fl/dfl
      enddo
      do i = 1,3
         f3(i) = lam*f3(i)
         f4(i) = lam*f4(i)
         fk(i) = lam*fk(i)
      enddo
      f3(0) = sqrt(lam*lam*a3+qme2)
      f4(0) = sqrt(lam*lam*a4+qme2)
      fk(0) = lam*ak

      end

      subroutine bhqkick(b1,b2,f3,f4,fk,ik,un)
c     leptone da spingere (ik = 3 o 4: quello con p_T piu' piccolo) e
c     direzione un: perpendicolare al fascio (z) e al p_T dominante fra
c     l'altro leptone e il fotone, verso scelto lungo la componente fuori
c     dal piano gia' presente (se c'e')
      implicit none
      real*16 b1(0:3),b2(0:3),f3(0:3),f4(0:3),fk(0:3),un(3)
      integer ik
      real*16 pt3,pt4,ptk,ux,uy,uu,c
      pt3 = sqrt(f3(1)**2+f3(2)**2)
      pt4 = sqrt(f4(1)**2+f4(2)**2)
      ptk = sqrt(fk(1)**2+fk(2)**2)
      if (pt3.le.pt4) then
         ik = 3
         if (pt4.ge.ptk) then
            ux = f4(1)
            uy = f4(2)
         else
            ux = fk(1)
            uy = fk(2)
         endif
      else
         ik = 4
         if (pt3.ge.ptk) then
            ux = f3(1)
            uy = f3(2)
         else
            ux = fk(1)
            uy = fk(2)
         endif
      endif
      uu = sqrt(ux*ux+uy*uy)
      un(1) = -uy/uu
      un(2) =  ux/uu
      un(3) = 0
      if (ik.eq.3) c = f3(1)*un(1)+f3(2)*un(2)
      if (ik.eq.4) c = f4(1)*un(1)+f4(2)*un(2)
      if (c.lt.0) un = -un
      end

      subroutine bhqinv(qa,qk,dt,xt)
c     prodotti scalari e invarianti x_ij in quadrupla (ordine di bhkin.h)
      implicit none
      real*16 qa(4,0:3),qk(0:3),dt(10),xt(10),v(0:3),bhqdot
      external bhqdot
      dt(1) = bhqdot(qa(1,:),qa(2,:))
      dt(2) = bhqdot(qa(1,:),qa(3,:))
      dt(3) = bhqdot(qa(1,:),qa(4,:))
      dt(4) = bhqdot(qa(2,:),qa(3,:))
      dt(5) = bhqdot(qa(2,:),qa(4,:))
      dt(6) = bhqdot(qa(3,:),qa(4,:))
      dt(7) = bhqdot(qa(1,:),qk)
      dt(8) = bhqdot(qa(2,:),qk)
      dt(9) = bhqdot(qa(3,:),qk)
      dt(10)= bhqdot(qa(4,:),qk)
      v = qa(1,:)+qa(2,:)
      xt(1) = bhqdot(v,v)
      v = qa(1,:)-qa(3,:)
      xt(2) = bhqdot(v,v)
      v = qa(1,:)-qa(4,:)
      xt(3) = bhqdot(v,v)
      v = qa(1,:)-qk
      xt(4) = bhqdot(v,v)
      v = qa(2,:)-qa(3,:)
      xt(5) = bhqdot(v,v)
      v = qa(2,:)-qa(4,:)
      xt(6) = bhqdot(v,v)
      v = qa(2,:)-qk
      xt(7) = bhqdot(v,v)
      v = qa(3,:)+qa(4,:)
      xt(8) = bhqdot(v,v)
      v = qa(3,:)+qk
      xt(9) = bhqdot(v,v)
      v = qa(4,:)+qk
      xt(10)= bhqdot(v,v)
      end

      real*16 function bhqdot(a,b)
      implicit none
      real*16 a(0:3),b(0:3)
      bhqdot = a(0)*b(0)-a(1)*b(1)-a(2)*b(2)-a(3)*b(3)
      end

      subroutine bhpvdbl(xr,pvh,cth)
c     funzioni di loop con Collier in doppia (routing standard) dagli x_ij
c     esatti arrotondati; impacchettate per l'assemblaggio in quadrupla
#ifdef COLLIER
      use collier
#endif
      implicit none
      double precision xr(10),me2
      double precision x12,x13,x14,x15,x23,x24,x25,x34,x35,x45
      include 'eerad/virtual_quad/npv.h'
      complex*32 pvh(npvq),cth(3)
      double complex za0,zb0,zdb0
      include 'eerad/virtual/bhkin.h'
      include 'eerad/virtual/decl_collier.F'
      include 'eerad/virtual/decl.F'
      me2 = ame*ame
      x12 = xr(1)
      x13 = xr(2)
      x14 = xr(3)
      x15 = xr(4)
      x23 = xr(5)
      x24 = xr(6)
      x25 = xr(7)
      x34 = xr(8)
      x35 = xr(9)
      x45 = xr(10)
#ifdef COLLIER
      include 'eerad/virtual/pv_collier.F'
      call A0_cll(za0,dcmplx(me2))
      call B0_cll(zb0,dcmplx(me2),dcmplx(0d0),dcmplx(me2))
      call DB0_cll(zdb0,dcmplx(me2),dcmplx(0d0),dcmplx(me2))
#endif
      include 'eerad/virtual/pvpack.F'
      cth(1) = za0
      cth(2) = zb0
      cth(3) = zdb0
      end

      real*16 function bhqgram(b1,b2,f3,fk)
c     Gram normalizzato dei 4 impulsi indipendenti, in quadrupla:
c       |det G| / max_ij |G_ij|^4 ,  G_ij = v_i.v_j , v = (b1,b2,f3,fk)
c     ~ 1e-20 sull'evento NaN (e- con p_T ~ 1e-7 GeV), O(1e-12) tipico
      implicit none
      real*16 b1(0:3),b2(0:3),f3(0:3),fk(0:3)
      real*16 v(4,0:3),g(4,4),gmax,piv,f,det,bhqdot,tmp
      integer i,j,k,ip
      external bhqdot
      v(1,:) = b1
      v(2,:) = b2
      v(3,:) = f3
      v(4,:) = fk
      gmax = 0
      do i = 1,4
         do j = 1,4
            g(i,j) = bhqdot(v(i,:),v(j,:))
            gmax = max(gmax,abs(g(i,j)))
         enddo
      enddo
c     determinante per eliminazione di Gauss con pivot parziale
      det = 1
      do k = 1,4
         ip = k
         do i = k+1,4
            if (abs(g(i,k)).gt.abs(g(ip,k))) ip = i
         enddo
         if (g(ip,k).eq.0) then
            bhqgram = 0
            return
         endif
         if (ip.ne.k) then
            do j = 1,4
               tmp = g(k,j)
               g(k,j) = g(ip,j)
               g(ip,j) = tmp
            enddo
            det = -det
         endif
         piv = g(k,k)
         det = det*piv
         do i = k+1,4
            f = g(i,k)/piv
            do j = k,4
               g(i,j) = g(i,j) - f*g(k,j)
            enddo
         enddo
      enddo
      bhqgram = abs(det)/gmax**4
      end
