      subroutine bhpvltq(xd,pvh,cth,cdu,cmu,cla)
c ======================================================================
c  Funzioni di loop del virtuale TUTTE con LoopTools in quadrupla
c  (routing standard), dagli invarianti x_ij in quadrupla, impacchettate
c  in pvh/cth per l'assemblaggio in quadrupla (rbh), come bhpvdbl.
c  Usata da radiative_bhabha_quad nei punti quasi planari (Gram ~ 0),
c  dove Collier in doppia da' NaN o picchi.
c
c  Impostazioni di LoopTools durante la chiamata (poi ripristinate):
c    delta_UV, mu^2, lambda^2 = quelli di Collier, passati da bhquad0
c    (cdu, cmu, cla: GetDeltaUV_cll, GetMuUV2_cll, GetMuIR2_cll).
c    Questo file NON usa il modulo collier: collier e looptools.h nella
c    stessa unita' vanno in conflitto (simbolo 'cache').
c    version key = C0 di Denner, tutto il resto default (FF):
c      - il C0 IR di FF e' sbagliato per |t| << me^2;
c      - il D0 di Denner da' NaN su questi eventi.
c  Se LoopTools non e' ancora inizializzato (mu^2 = 0 nel suo common: in
c  BabaYaga ltini arriva solo dopo il primo evento) chiama ltini.
c  Va compilato con -cpp -DRealType=real*16 -DComplexType=complex*32
c  (senza, looptools.h e' in doppia: zeri o segmentation fault).
c
c  ltq_std.F: generato da pv_collier.F con
c      python3 cll2ltq.py eerad/virtual/pv_collier.F \
c              eerad/virtual_quad/ltq_std.F
c  decl_ltq.F: le dichiarazioni dei nomi assegnati in ltq_std.F.
c  Vanno rigenerati quando rigeneri pv_collier.F.
c ======================================================================
      implicit none
#include "looptools.h"
      real*16 xd(10)
      include 'eerad/virtual_quad/npv.h'
      complex*32 pvh(npvq),cth(3)
      real*16 x12,x13,x14,x15,x23,x24,x25,x34,x35,x45,me2,qz
      complex*32 qv(427)
      integer*8 ibl,icl,idl,iel
      double precision ame,ammu,convfac,alpha,pi
      common/parameters/ame,ammu,convfac,alpha,pi
      include 'eerad/virtual_quad/decl_ltq.F'
      real*16 sdel,smu,slam
      integer sver
      double precision cdu,cmu,cla

c --- LoopTools non ancora inizializzato -> ltini
      if (getmudim().eq.0) call ltini
c --- salva le impostazioni correnti di LoopTools e mette quelle di Collier
      sdel = getdelta()
      smu  = getmudim()
      slam = getlambda()
      sver = getversionkey()
      call setdelta(real(cdu,16))
      call setmudim(real(cmu,16))
      call setlambda(real(cla,16))
      call setversionkey(1*KeyC0)
      call clearcache

      me2 = real(ame,16)**2
      qz  = 0
      x12 = xd(1)
      x13 = xd(2)
      x14 = xd(3)
      x15 = xd(4)
      x23 = xd(5)
      x24 = xd(6)
      x25 = xd(7)
      x34 = xd(8)
      x35 = xd(9)
      x45 = xd(10)

#include "eerad/virtual_quad/ltq_std.F"
#include "eerad/virtual/pvpack.F"

c --- funzioni dei controtermini
      cth(1) = A0(me2)
      cth(2) = B0(me2,qz,me2)
      cth(3) = DB0(me2,qz,me2)

c --- ripristino
      call clearcache
      call setversionkey(sver)
      call setdelta(sdel)
      call setmudim(smu)
      call setlambda(slam)
      end


      logical function bhsvbad(x,tol)
      implicit none
      double precision x,tol
      bhsvbad = .not.(abs(x).lt.tol)
      if (x.ne.x) bhsvbad = .true.
      if (abs(x).gt.huge(x)) bhsvbad = .true.
      end
