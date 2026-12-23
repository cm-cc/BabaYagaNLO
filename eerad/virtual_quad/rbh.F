      subroutine rbh(dotin,xin,qame,qalpha,qpi,pvh,cth,virtuals,virtualt)
c ======================================================================
c  Assemblaggio del virtuale IN QUADRUPLA (compilare con -freal-8-real-16
c  -ffixed-line-length-none -Ieerad/virtual_quad): stessa routine di
c  radiative_bhabha, ma
c   - prodotti scalari e x_ij in ingresso calcolati in quadrupla
c   - funzioni di loop dati in ingresso (pvh: Collier in doppia, routing
c     standard, argomenti = x_ij esatti arrotondati)
c   - ciso, tracce (bhq_tstt_*), def_me, controtermini in quadrupla
c  Common rinominati (bhkinq, parametersq, loopq) per convivere con la
c  versione in doppia. File inclusi da eerad/virtual_quad (make_quad_tree.sh).
c ======================================================================
      implicit none
      double precision qame,qalpha,qpi,qz
      include 'npv.h'
      double complex pvh(npvq),cth(3)
      double precision virtuals,virtualt
      double precision deltauv,lambda2,mu2dim,m2min
      common/loopq/deltauv,lambda2,mu2dim,m2min

c --- prodotti scalari, denominatori, /parameters/ (ame, alpha, pi):
c     nel common, condiviso con le subroutine delle tracce
      include 'bhkin.h'

      double precision e2,e6,me2
c --- invarianti x_ij (argomenti delle funzioni di loop)
      double precision x12,x13,x14,x15,x23,x24,x25,x34,x35,x45
c --- risultati
      double complex summes,summet

      double precision dotin(10),xin(10)

c --- generati da Mathematica (decl.F dichiara ciso, ts, tt, mes, met)
      include 'decl_collier.F'
      include 'decl.F'
      include 'decl_ct.F'
      include 'decl_wct.F'

c ----------------------------------------------------------------------
c     costanti e cinematica
c ----------------------------------------------------------------------
      ame = qame
      alpha = qalpha
      pi = qpi
      qz = 0
      e2  = 4.d0*pi*alpha
      e6  = e2*e2*e2
      me2 = ame*ame

         p1p2 = dotin(1)
         p1p3 = dotin(2)
         p1p4 = dotin(3)
         p2p3 = dotin(4)
         p2p4 = dotin(5)
         p3p4 = dotin(6)
         kp1  = dotin(7)
         kp2  = dotin(8)
         kp3  = dotin(9)
         kp4  = dotin(10)
         x12 = xin(1)
         x13 = xin(2)
         x14 = xin(3)
         x15 = xin(4)
         x23 = xin(5)
         x24 = xin(6)
         x25 = xin(7)
         x34 = xin(8)
         x35 = xin(9)
         x45 = xin(10)

c     propagatori fotonici: 1/x_ij
      denp1p2 = 1d0/x12
      denp1p3 = 1d0/x13
      denp1p4 = 1d0/x14
      denp2p3 = 1d0/x23
      denp2p4 = 1d0/x24
      denp3p4 = 1d0/x34
c     propagatori dell'elettrone: 1/(x_ij - me2), scritti senza cancellazioni
      denp1k  = -1d0/(2d0*kp1)
      denp2k  = -1d0/(2d0*kp2)
      denp3k  =  1d0/(2d0*kp3)
      denp4k  =  1d0/(2d0*kp4)

c ----------------------------------------------------------------------
c     funzioni di loop: una chiamata Collier per struttura
c ----------------------------------------------------------------------
      include 'pvunpack.F'

c ----------------------------------------------------------------------
c     coefficienti ciso(n); tracce ts(a), tt(a) (subroutine a parte,
c     legge prodotti scalari e den dal common /bhkin/); diagrammi
c ----------------------------------------------------------------------
      include 'def_ciso.F'
      call bhq_tstt_all(ts,tt)
      include 'def_me.F'

      summes = sum(mes)
      summet = sum(met)

c ----------------------------------------------------------------------
c     controtermini:
c ----------------------------------------------------------------------

      za0ct  = cth(1)
      zb0ct  = cth(2)
      zdb0ct = cth(3)

      dpsi = (4d0*me2**2*zdb0ct - za0ct + me2)/me2
      dme  = -(me2*(2d0*zb0ct - 1d0) + za0ct)/me2
      do ict = 1,nct
         mects(ict) = 0d0
         mectt(ict) = 0d0
      enddo
      include 'mect_opt.F'
      summes = summes + sum(mects)
      summet = summet + sum(mectt)

c ----------------------------------------------------------------------
c     risultato (stessa normalizzazione di virtualISR_mur, senza VP)
c ----------------------------------------------------------------------
      virtuals = 4d0*real(summes)*e6*alpha/(2d0*pi)
      virtualt = 4d0*real(summet)*e6*alpha/(2d0*pi)
      return
      end


