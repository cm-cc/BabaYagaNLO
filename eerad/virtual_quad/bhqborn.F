c ======================================================================
c  eerad_bornq: Born e+e- -> e+e-gamma (eerad_born di matrix_model.F)
c  IN QUADRUPLA (compilato con -freal-8-real-16), common rinominati.
c  Polarizzazione del vuoto = 1: radiative_bhabha_full gira con iarun=0
c  (svfactor lo imposta), quindi vpolc = 1 anche nella versione in doppia.
c  Generato da eerad_born: se cambi eerad_born, rigenera questo file.
c ======================================================================
      subroutine eerad_bornq(p1,p2,p3,p4,q,emtx,qph)
      implicit none
      double precision p1(0:3),p2(0:3),p3(0:3),p4(0:3),q(0:3)
      double precision qph(40,0:3)
      double precision k(0:3)
c      real*16 qp1(0:3),qp2(0:3),qp3(0:3),qp4(0:3),qq(0:3)
      real*8 p1p2,p1p3,p1p4,kp1,kp2,kp3,kp4,p2p3,p2p4,p3p4
c      real*8 x12,x13,x14,x15,x23,x24,x25,x34,x35,x45
      real*8 e2,e6
      real*8 emtx,s,s1,t,t1
      double precision ame,ammu,convfac,alpha,pi
      common/parametersqb/ame,ammu,convfac,alpha,pi
      double complex elmat,elmat1
      character*2 fs
      common/finalstateqb/fs
! using always FORM !!!!!!!!!
      common/softphotonmassqb/phmass
      real*8 phmass
      external dotqb
      real*8 dotqb
      integer i

      external vpolcq
      double complex vpolcq,alphar

      common/ialpharunningqb/iarun
      integer iarun

            e2 = 4.d0*pi*alpha
            e6 = e2*e2*e2
	    p1p2 = dotqb(p1,p2)
	    p1p3 = dotqb(p1,p3)
	    p1p4 = dotqb(p1,p4)
	    kp1  = dotqb(p1,q)
	    p2p3 = dotqb(p2,p3)
	    p2p4 = dotqb(p2,p4)
	    kp2  = dotqb(p2,q)
	    kp3  = dotqb(p3,q)
	    p3p4 = dotqb(p3,p4)
            kp4  = dotqb(p4,q)

            s=2d0*(ame**2+p1p2)
            s1=2d0*(ame**2+p3p4)
            t=dotqb(p1-p3,p1-p3)
            t1=dotqb(p2-p4,p2-p4)

            elmat1=(0.d0,0.d0)

            include 'eerad/born/ampTreeISRsSquared.F'
            elmat1=elmat1+elmat*vpolcq(s1)*CONJG(vpolcq(s1))
            include 'eerad/born/ampTreeFSRsSquared.F'
            elmat1=elmat1+elmat*vpolcq(s)*CONJG(vpolcq(s))
            include 'eerad/born/ampTreeINTsSquared.F'
            elmat1=elmat1+elmat*vpolcq(s)*CONJG(vpolcq(s1))
            include 'eerad/born/ampTreeISRtSquared.F'
            elmat1=elmat1+elmat*vpolcq(t)*CONJG(vpolcq(t))
            include 'eerad/born/ampTreeFSRtSquared.F'
            elmat1=elmat1+elmat*vpolcq(t1)*CONJG(vpolcq(t1))
            include 'eerad/born/ampTreeINTtSquared.F'
            elmat1=elmat1+elmat*vpolcq(t)*CONJG(vpolcq(t1))
            include 'eerad/born/ampTreeINTts1.F'
            elmat1=elmat1+elmat*vpolcq(s1)*CONJG(vpolcq(t))
            include 'eerad/born/ampTreeINTts2.F'
            elmat1=elmat1+elmat*vpolcq(s1)*CONJG(vpolcq(t1))
            include 'eerad/born/ampTreeINTts3.F'
            elmat1=elmat1+elmat*vpolcq(s)*CONJG(vpolcq(t))
            include 'eerad/born/ampTreeINTts4.F'
            elmat1=elmat1+elmat*vpolcq(s)*CONJG(vpolcq(t1))

            emtx=4d0*elmat1*e6
      end

      double complex function vpolcq(x)
      double precision x
      vpolcq = (1d0,0d0)
      end
      double precision function dotqb(p,q)
      double precision p(0:3),q(0:3)
      dotqb=p(0)*q(0)-p(1)*q(1)-p(2)*q(2)-p(3)*q(3)
      end
