****************************************************************************
* e+(pp)e-(pm) --> pi+(qp)pi-(qm)g(k)
****************************************************************************
*     ATTENTION!!!!! when multiplying by vacuum polarization pay attention
*         to the imaginary parts!!!!
****************************************************************************
c$$$      subroutine formmepp(pm,pp,qm,qp,q,elmat2)
c$$$      implicit none
c$$$      double precision pm(0:3),pp(0:3),qm(0:3),qp(0:3),q(0:3)
c$$$      double precision elmat2,ame,convfac,alpha,pi,e2,qph(40,0:3)
c$$$      double precision dot,elmat2cmn,e2approx,eikf,elmat2bck
c$$$      real*16 qdot
c$$$      double precision me,me2,me4,me6,ammu
c$$$      double precision mm,mm2,mm4,mm6
c$$$      double precision ampi,mpi,mpi2,mpi4,mpi6
c$$$      double precision pm_pp,pm_qm,pm_qp,pp_qm,pp_qp,qm_qp
c$$$      double precision pm_pp2,pm_qm2,pm_qp2,pp_qm2,pp_qp2,qm_qp2
c$$$      double precision pm_k,pp_k,qm_k,qp_k
c$$$      double precision p1q,p2q,p3q,p4q
c$$$      double precision p1qm1,p2qm1,p3qm1,p4qm1
c$$$      double precision p1qm2,p2qm2,p3qm2,p4qm2
c$$$      double precision s12,s34,t24,t13,u14,u23
c$$$      double precision s12m1,s34m1,t24m1,t13m1
c$$$      double precision s12m2,s34m2,t24m2,t13m2
c$$$      double precision vp24,vp13
c$$$      double precision vp122,vp342,vp242,vp132
c$$$      double precision ptmp(0:3)
c$$$      double precision vpol
c$$$      external vpol
c$$$      double complex vpolc,vp12,vp34
c$$$      external vpolc
c$$$      integer k
c$$$      character*2 fs
c$$$      common/finalstate/fs
c$$$      common/parameters/ame,ammu,convfac,alpha,pi
c$$$      common/hparam/ampi
c$$$      common/testsdebug/elmat2cmn,e2approx,s12,s34,t24,t13,u14,u23
c$$$      external dot
c$$$      external qdot
c$$$      complex*16 im
c$$$      complex*16 cfsr,cfsrm,cfsrp,cisrm,cisrp
c$$$      complex*16 cfsrd,cfsrmd,cfsrpd,cisrmd,cisrpd
c$$$      complex*16 interf
c$$$      double precision qppqmpk2,qppk2mmpi2,qmpk2mmpi2
c$$$      double precision pmmk2mme2,ppmk2mme2,qppqm2
c$$$      double precision pm_k2,pp_k2,qm_k2,qp_k2
c$$$      real*16 qpm(0:3),qpp(0:3),qqm(0:3),qqp(0:3),qq(0:3)
c$$$      real*16 ptmps
c$$$      real*8 qelmat2
c$$$*
c$$$      e2 = alpha*4.d0*pi
c$$$*
c$$$      me  = ame
c$$$      me2 = me*me
c$$$      me4 = me2*me2
c$$$      me6 = me4*me2
c$$$
c$$$      mm  = ammu
c$$$      mm2 = mm*mm
c$$$      mm4 = mm2*mm2
c$$$      mm6 = mm4*mm2
c$$$
c$$$      mpi  = ampi
c$$$      mpi2 = mpi*mpi
c$$$      mpi4 = mpi2*mpi2
c$$$      mpi6 = mpi4*mpi2
c$$$*
c$$$      do k = 0,3
c$$$         ptmp(k) = pm(k)+pp(k)
c$$$      enddo
c$$$      s12 = dot(ptmp,ptmp)
c$$$      s12m1 = 1.d0/s12
c$$$      s12m2 = s12m1/s12
c$$$      vp12 = vpolc(s12)
c$$$      vp122 = abs(vp12)**2
c$$$*
c$$$      do k = 0,3
c$$$         ptmp(k) = qm(k)+qp(k)
c$$$      enddo
c$$$      s34 = dot(ptmp,ptmp)
c$$$      s34m1 = 1.d0/s34
c$$$      s34m2 = s34m1/s34!!  * 0.d0
c$$$      vp34 = vpolc(s34)
c$$$      vp342 = abs(vp34)**2
c$$$*
c$$$      do k = 0,3
c$$$         ptmp(k) = qm(k)+qp(k)
c$$$      enddo
c$$$      qppqm2= dot(ptmp,ptmp)
c$$$      do k = 0,3
c$$$         ptmp(k) = qm(k)+qp(k)+q(k)
c$$$      enddo
c$$$      qppqmpk2= dot(ptmp,ptmp)
c$$$      do k = 0,3
c$$$         ptmp(k) = qp(k)+q(k)
c$$$      enddo
c$$$      qppk2mmpi2= dot(ptmp,ptmp) - mpi2
c$$$      do k = 0,3
c$$$         ptmp(k) = qm(k)+q(k)
c$$$      enddo
c$$$      qmpk2mmpi2= dot(ptmp,ptmp) - mpi2
c$$$      do k = 0,3
c$$$         ptmp(k) = pm(k)-q(k)
c$$$      enddo
c$$$      pmmk2mme2= dot(ptmp,ptmp) - me2
c$$$      do k = 0,3
c$$$         ptmp(k) = pp(k)-q(k)
c$$$      enddo
c$$$      ppmk2mme2= dot(ptmp,ptmp) - me2
c$$$*
c$$$      pm_pp  = dot(pm,pp)
c$$$      pm_pp2 = pm_pp*pm_pp
c$$$
c$$$      pm_qm  = dot(pm,qm)
c$$$      pm_qm2 = pm_qm*pm_qm
c$$$
c$$$      pm_qp  = dot(pm,qp)
c$$$      pm_qp2 = pm_qp*pm_qp
c$$$
c$$$      pp_qm  = dot(pp,qm)
c$$$      pp_qm2 = pp_qm*pp_qm
c$$$
c$$$      pp_qp  = dot(pp,qp)
c$$$      pp_qp2 = pp_qp*pp_qp
c$$$
c$$$      qm_qp  = dot(qm,qp)
c$$$      qm_qp2 = qm_qp*qm_qp
c$$$
c$$$      pm_k  = dot(pm,q)
c$$$      pp_k  = dot(pp,q)
c$$$      qm_k  = dot(qm,q)
c$$$      qp_k  = dot(qp,q)
c$$$
c$$$      pm_k2  = pm_k**2
c$$$      pp_k2  = pp_k**2
c$$$      qm_k2  = qm_k**2
c$$$      qp_k2  = qp_k**2
c$$$*
c$$$      im= (0.d0,1.d0)
c$$$      include 'form/formmepp.f'
c$$$
c$$$      elmat2 = dble(interf)
c$$$
c$$$      elmat2 = elmat2 * e2**3
c$$$
c$$$      if(elmat2.lt.0.d0) then
c$$$c$$$         print*,' '
c$$$c$$$         print*,'p0 conservation= ',pm(0)+pp(0),qm(0)+qp(0)+q(0)
c$$$c$$$         print*,'px conservation= ',pm(1)+pp(1),qm(1)+qp(1)+q(1)
c$$$c$$$         print*,'py conservation= ',pm(2)+pp(2),qm(2)+qp(2)+q(2)
c$$$c$$$         print*,'pz conservation= ',pm(3)+pp(3),qm(3)+qp(3)+q(3)
c$$$c$$$         print*,'pm(0)^2= ',sqrt(pm(0)**2-pm(1)**2-pm(2)**2-pm(3)**2)
c$$$c$$$         print*,'pp(0)^2= ',sqrt(pp(0)**2-pp(1)**2-pp(2)**2-pp(3)**2)
c$$$c$$$         print*,'qm(0)^2= ',sqrt(qm(0)**2-qm(1)**2-qm(2)**2-qm(3)**2)
c$$$c$$$         print*,'qp(0)^2= ',sqrt(qp(0)**2-qp(1)**2-qp(2)**2-qp(3)**2)
c$$$c$$$         print*,'q(0)^2 = ',q(0)**2-q(1)**2-q(2)**2-q(3)**2
c$$$c$$$         print*,'q(0)   = ',q(0)
c$$$c$$$         print*,'q(1)   = ',q(1)
c$$$c$$$         print*,'q(2)   = ',q(2)
c$$$c$$$         print*,'q(3)   = ',q(3)
c$$$c$$$         print*,'real double precision elmat2= ',elmat2
c$$$         qelmat2= 0.d0
c$$$*
c$$$* calculating the matrix element with extended precision
c$$$*
c$$$         do k=0,3
c$$$            qpm(k)= pm(k)*1.q0
c$$$            qpp(k)= pp(k)*1.q0
c$$$            qqm(k)= qm(k)*1.q0
c$$$            qqp(k)= qp(k)*1.q0
c$$$            qq(k)= q(k)*1.q0
c$$$         enddo
c$$$         call formmepp_q(qpm,qpp,qqm,qqp,qq,qelmat2)
c$$$         elmat2 = qelmat2 * e2**3
c$$$c$$$         print*,'qp0 cons= ',qpm(0)+qpp(0),qqm(0)+qqp(0)+qq(0)
c$$$c$$$         print*,'qpx cons= ',qpm(1)+qpp(1),qqm(1)+qqp(1)+qq(1)
c$$$c$$$         print*,'qpy cons= ',qpm(2)+qpp(2),qqm(2)+qqp(2)+qq(2)
c$$$c$$$         print*,'qpz cons= ',qpm(3)+pp(3),qqm(3)+qqp(3)+qq(3)
c$$$c$$$         ptmps= qdot(qpm,qpm)
c$$$c$$$         print*,'qpm(0)^2= ',sqrt(ptmps)
c$$$c$$$         ptmps= qdot(qpp,qpp)
c$$$c$$$         print*,'qpp(0)^2= ',sqrt(ptmps)
c$$$c$$$         ptmps= qdot(qqm,qqm)
c$$$c$$$         print*,'qqm(0)^2= ',sqrt(ptmps)
c$$$c$$$         ptmps= qdot(qqp,qqp)
c$$$c$$$         print*,'qqp(0)^2= ',sqrt(ptmps)
c$$$c$$$         print*,'qq(0)^2 = ',qdot(qq,qq)
c$$$c$$$         print*,'qq(0)   = ',qq(0)
c$$$c$$$         print*,'qq(1)   = ',qq(1)
c$$$c$$$         print*,'qq(2)   = ',qq(2)
c$$$c$$$         print*,'qq(3)   = ',qq(3)
c$$$c$$$         print*,'real real*16 elmat2= ',elmat2
c$$$      endif
c$$$      return
c$$$      end
****************************************************************************
* e+(pp)e-(pm) --> pi+(qp)pi-(qm)g(k) with extended precision
****************************************************************************
      subroutine formmepp_q(qpm,qpp,qqm,qqp,qq,qelmat2)
      implicit none
      real*16 qpm(0:3),qpp(0:3),qqm(0:3),qqp(0:3),qq(0:3)
      real*8 qelmat2
      real*16 qdot
      external qdot
      real*16 me2,me4,mpi2,mpi4
      real*16 pm_pp,pm_qm,pm_qp,pp_qm,pp_qp,qm_qp
      real*16 pm_pp2,pm_qm2,pm_qp2,pp_qm2,pp_qp2,qm_qp2
      real*16 pm_k,pp_k,qm_k,qp_k
      real*16 s12,s34
      real*16 vp122,vp342,vp12,vp34
      real*16 ptmp(0:3)
      real*8 ds12,ds34
      real*8 vpol
      external vpol
      complex*16 vpolc,dvp12,dvp34
      external vpolc
      integer k
      complex*32 im
      complex*32 cfsr,cfsrm,cfsrp,cisrm,cisrp
      complex*32 cfsrd,cfsrmd,cfsrpd,cisrmd,cisrpd
      complex*32 interf
      real*16 qppqmpk2,qppk2mmpi2,qmpk2mmpi2
      real*16 pmmk2mme2,ppmk2mme2,qppqm2
      real*16 pm_k2,pp_k2,qm_k2,qp_k2
*
      me2= qpm(0)**2-qpm(1)**2-qpm(2)**2-qpm(3)**2
      me4 = me2*me2

      print*,'do not use this...'

      return

c$$$      mpi2 = qqm(0)**2-qqm(1)**2-qqm(2)**2-qqm(3)**2
c$$$      mpi4 = mpi2*mpi2
c$$$*
c$$$      do k = 0,3
c$$$         ptmp(k) = qpm(k)+qpp(k)
c$$$      enddo
c$$$      s12 = qdot(ptmp,ptmp)
c$$$      ds12= s12*1.d0
c$$$      dvp12 = vpolc(ds12)
c$$$      vp12= dvp12*1.q0
c$$$      vp122 = abs(dvp12)**2*1.q0
c$$$*
c$$$      do k = 0,3
c$$$         ptmp(k) = qqm(k)+qqp(k)
c$$$      enddo
c$$$      s34 = qdot(ptmp,ptmp)
c$$$      ds34 = s34*1.d0
c$$$      dvp34 = vpolc(ds34)
c$$$      vp34= dvp34*1.q0
c$$$      vp342 = abs(dvp34)**2 * 1.q0
c$$$*
c$$$      do k = 0,3
c$$$         ptmp(k) = qqm(k)+qqp(k)
c$$$      enddo
c$$$      qppqm2= qdot(ptmp,ptmp)
c$$$      do k = 0,3
c$$$         ptmp(k) = qqm(k)+qqp(k)+qq(k)
c$$$      enddo
c$$$      qppqmpk2= qdot(ptmp,ptmp)
c$$$      do k = 0,3
c$$$         ptmp(k) = qqp(k)+qq(k)
c$$$      enddo
c$$$      qppk2mmpi2= qdot(ptmp,ptmp) - mpi2
c$$$      do k = 0,3
c$$$         ptmp(k) = qqm(k)+qq(k)
c$$$      enddo
c$$$      qmpk2mmpi2= qdot(ptmp,ptmp) - mpi2
c$$$      do k = 0,3
c$$$         ptmp(k) = qpm(k)-qq(k)
c$$$      enddo
c$$$      pmmk2mme2= qdot(ptmp,ptmp) - me2
c$$$      do k = 0,3
c$$$         ptmp(k) = qpp(k)-qq(k)
c$$$      enddo
c$$$      ppmk2mme2= qdot(ptmp,ptmp) - me2
c$$$*
c$$$      pm_pp  = qdot(qpm,qpp)
c$$$      pm_pp2 = pm_pp*pm_pp
c$$$
c$$$      pm_qm  = qdot(qpm,qqm)
c$$$      pm_qm2 = pm_qm*pm_qm
c$$$
c$$$      pm_qp  = qdot(qpm,qqp)
c$$$      pm_qp2 = pm_qp*pm_qp
c$$$
c$$$      pp_qm  = qdot(qpp,qqm)
c$$$      pp_qm2 = pp_qm*pp_qm
c$$$
c$$$      pp_qp  = qdot(qpp,qqp)
c$$$      pp_qp2 = pp_qp*pp_qp
c$$$
c$$$      qm_qp  = qdot(qqm,qqp)
c$$$      qm_qp2 = qm_qp*qm_qp
c$$$
c$$$      pm_k  = qdot(qpm,qq)
c$$$      pp_k  = qdot(qpp,qq)
c$$$      qm_k  = qdot(qqm,qq)
c$$$      qp_k  = qdot(qqp,qq)
c$$$
c$$$      pm_k2  = pm_k**2
c$$$      pp_k2  = pp_k**2
c$$$      qm_k2  = qm_k**2
c$$$      qp_k2  = qp_k**2
c$$$*
c$$$      im= (0.q0,1.q0)
c$$$      interf= 0.q0
c$$$      print*,'removed the include here!!'
c$$$cc      include 'form/formmepp_q.f'
c$$$
c$$$      qelmat2 = dble(interf)
c$$$
c$$$      return
      end

****************************************************************************
* e+(pp)e-(pm) --> pi+(qp)pi-(qm)g(k)
****************************************************************************
      subroutine formmepp_isr_c(pm,pp,qm,qp,q,elmat2)
      implicit none
      double precision pm(0:3),pp(0:3),qm(0:3),qp(0:3),q(0:3)
      double precision elmat2,ame,convfac,alpha,pi,e2,qph(40,0:3)
      double precision dot,elmat2cmn,e2approx,eikf,elmat2bck
      double precision me,me2,me4,me6,ammu
      double precision mm,mm2,mm4,mm6
      double precision ampi,mpi,mpi2,mpi4,mpi6
      double precision pm_pp,pm_qm,pm_qp,pp_qm,pp_qp,qm_qp
      double precision pm_pp2,pm_qm2,pm_qp2,pp_qm2,pp_qp2,qm_qp2
      double precision pm_k,pp_k,qm_k,qp_k
      double precision p1q,p2q,p3q,p4q
      double precision p1qm1,p2qm1,p3qm1,p4qm1
      double precision p1qm2,p2qm2,p3qm2,p4qm2
      double precision s12,s34,t24,t13,u14,u23
      double precision s12m1,s34m1,t24m1,t13m1
      double precision s12m2,s34m2,t24m2,t13m2
      double precision vp24,vp13
      double precision vp122,vp342,vp242,vp132
      double precision ptmp(0:3)
      double precision vpol
      external vpol
      double complex vpolc,vp12,vp34
      external vpolc
      integer k
      character*2 fs
      common/finalstate/fs
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      common/testsdebug/elmat2cmn,e2approx,s12,s34,t24,t13,u14,u23
      external dot
      complex*16 im
      complex*16 cfsr,cfsrm,cfsrp,cisrm,cisrp
      complex*16 cfsrd,cfsrmd,cfsrpd,cisrmd,cisrpd
      complex*16 interf
      double precision qppqmpk2,qppk2mmpi2,qmpk2mmpi2
      double precision pmmk2mme2,ppmk2mme2,qppqm2


      e2 = alpha*4.d0*pi

      me  = ame
      me2 = me*me
      me4 = me2*me2
      me6 = me4*me2

      mm  = ammu
      mm2 = mm*mm
      mm4 = mm2*mm2
      mm6 = mm4*mm2

      mpi  = ampi
      mpi2 = mpi*mpi
      mpi4 = mpi2*mpi2
      mpi6 = mpi4*mpi2


      do k = 0,3
         ptmp(k) = pm(k)+pp(k)
      enddo
      s12 = dot(ptmp,ptmp)
      s12m1 = 1.d0/s12
      s12m2 = s12m1/s12
      vp12 = vpolc(s12)
      vp122 = abs(vp12)**2

      s34 = dot(qm+qp,qm+qp)
      s34m1 = 1.d0/s34
      s34m2 = s34m1/s34!!  * 0.d0
      vp34 = vpolc(s34)
      vp342 = abs(vp34)**2
*
      qppqm2= s34
      qppqmpk2= dot(qm+qp+q,qm+qp+q)
c      qppk2mmpi2= dot(qp+q,qp+q) - mpi2
c      qmpk2mmpi2= dot(qm+q,qm+q) - mpi2
c      pmmk2mme2= dot(pm-q,pm-q) - me2
c      ppmk2mme2= dot(pp-q,pp-q) - me2
      qppk2mmpi2 =  2.d0*dot(qp,q)
      qmpk2mmpi2 =  2.d0*dot(qm,q)
      pmmk2mme2  = -2d0*dot(pm,q)
      ppmk2mme2  = -2d0*dot(pp,q)
*
      pm_pp  = dot(pm,pp)
      pm_pp2 = pm_pp*pm_pp

      pm_qm  = dot(pm,qm)
      pm_qm2 = pm_qm*pm_qm

      pm_qp  = dot(pm,qp)
      pm_qp2 = pm_qp*pm_qp

      pp_qm  = dot(pp,qm)
      pp_qm2 = pp_qm*pp_qm

      pp_qp  = dot(pp,qp)
      pp_qp2 = pp_qp*pp_qp

      qm_qp  = dot(qm,qp)
      qm_qp2 = qm_qp*qm_qp

      pm_k  = dot(pm,q)
      pp_k  = dot(pp,q)
      qm_k  = dot(qm,q)
      qp_k  = dot(qp,q)

c      p1qm1 =  1.d0/p1q
c      p1qm2 = p1qm1/p1q
c      p2qm1 =  1.d0/p2q
c      p2qm2 = p2qm1/p2q
c      p3qm1 =  1.d0/p3q
c      p3qm2 = p3qm1/p3q
c      p4qm1 =  1.d0/p4q
c      p4qm2 = p4qm1/p4q

      im= (0.d0,1.d0)
      include 'form/formmepp_isr_c.f'

      elmat2 = dble(interf)

      elmat2 = elmat2 * e2**3

      if(elmat2.lt.0.d0) then
         print*,'p0 conservation= ',pm(0)+pp(0),qm(0)+qp(0)+q(0)
         print*,'px conservation= ',pm(1)+pp(1),qm(1)+qp(1)+q(1)
         print*,'py conservation= ',pm(2)+pp(2),qm(2)+qp(2)+q(2)
         print*,'pz conservation= ',pm(3)+pp(3),qm(3)+qp(3)+q(3)
         print*,'pm(0)^2= ',sqrt(pm(0)**2-pm(1)**2-pm(2)**2-pm(3)**2)
         print*,'pp(0)^2= ',sqrt(pp(0)**2-pp(1)**2-pp(2)**2-pp(3)**2)
         print*,'qm(0)^2= ',sqrt(qm(0)**2-qm(1)**2-qm(2)**2-qm(3)**2)
         print*,'qp(0)^2= ',sqrt(qp(0)**2-qp(1)**2-qp(2)**2-qp(3)**2)
         print*,'q(0)^2 = ',sqrt(q(0)**2-q(1)**2-q(2)**2-q(3)**2)
         print*,'real elmat2= ',elmat2
         elmat2= 0.d0
      endif

      return
      end

**************************************************************************
*
**************************************************************************
      subroutine eikonal_factor_BCK(eikng,ng,p1,p2,p3,p4,q,qph,eikonal)
      implicit double precision (a-h,o-z)
      character*6 eikng
      parameter (imaxph = 40)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3)
      dimension qph(imaxph,0:3),q(0:3),peik(0:3)
      character*2 fs
      common/finalstate/fs
      common/singlefactors/singleeikfact(imaxph)
      common/parameters/ame,ammu,convfac,alpha,pi

      eikonal = 1.d0
      if (ng.eq.0) return

      nglocal = ng
      if (eikng.eq.'single') nglocal = 1

      ec2 = 4.d0*pi*alpha ! electron charge^2
      do k = 1,nglocal
         if (eikng.eq.'multip') then
            q(0) = qph(k,0)
            q(1) = qph(k,1)
            q(2) = qph(k,2)
            q(3) = qph(k,3)
         endif
         oop1dk = 1.d0/dot(p1,q)
         oop2dk = 1.d0/dot(p2,q)
         if (fs.eq.'ee'.or.fs.eq.'mm'.or.fs.eq.'pp'
     .       .or.fs.eq.'mr'.or.fs.eq.'er') then
            oop3dk = 1.d0/dot(p3,q)
            oop4dk = 1.d0/dot(p4,q)
         elseif (fs.eq.'gg'.or.fs.eq.'pi') then
            oop3dk = 0.d0
            oop4dk = 0.d0
         endif
         do i = 0,3
            peik(i)=p1(i)*oop1dk-p2(i)*oop2dk-p3(i)*oop3dk+p4(i)*oop4dk
         enddo
         singlephoton = -ec2*dot(peik,peik)
         eikonal = eikonal * singlephoton
         if (eikng.eq.'multip') singleeikfact(k) = singlephoton
      enddo
      eikonal = eikonal/factorial(nglocal)
      return
      end

**************************************************************************
*
**************************************************************************
      subroutine eikonal_noint(eikng,ng,p1,p2,p3,p4,q,qph,eikonal)
      implicit double precision (a-h,o-z)
      character*6 eikng
      parameter (imaxph = 40)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),pm(4,0:3)
      dimension qph(imaxph,0:3),q(0:3),peik(0:3),ptmp1(0:3),ptmp2(0:3)
      common/parameters/ame,ammu,convfac,alpha,pi

      eikonal = 1.d0
      if (ng.eq.0) return

      do k = 0,3
         pm(1,k) = p1(k)
         pm(2,k) = p2(k)
         pm(3,k) = p3(k)
         pm(4,k) = p4(k)
      enddo

      nglocal = ng
      if (eikng.eq.'single') nglocal = 1

      ec2 = 4.d0*pi*alpha ! electron charge^2
      do k = 1,nglocal
         singlephoton = 0.d0
         if (eikng.eq.'multip') then
            do i = 0,3
               q(i) = qph(k,i)
            enddo
         endif

         do i = 1,3
            do j = i+1,4
               do jj = 0,3
                  ptmp1(jj) = pm(i,jj)
                  ptmp2(jj) = pm(j,jj)
               enddo

               if (i.eq.1.and.j.eq.2) etaij = -1.d0
               if (i.eq.1.and.j.eq.3) etaij = -1.d0
               if (i.eq.1.and.j.eq.4) etaij =  1.d0
               if (i.eq.2.and.j.eq.3) etaij =  1.d0
               if (i.eq.2.and.j.eq.4) etaij = -1.d0
               if (i.eq.3.and.j.eq.4) etaij = -1.d0

               if (i.eq.1.and.j.eq.2) etaij = -1.d0
               if (i.eq.1.and.j.eq.3) etaij =  0.d0
               if (i.eq.1.and.j.eq.4) etaij =  0.d0
               if (i.eq.2.and.j.eq.3) etaij =  0.d0
               if (i.eq.2.and.j.eq.4) etaij =  0.d0
               if (i.eq.3.and.j.eq.4) etaij = -1.d0


               pipj = dot(ptmp1,ptmp2)
               singlephoton = singlephoton -
     .              etaij*2.d0*pipj/dot(ptmp1,q)/dot(ptmp2,q)
            enddo
         enddo
         singlephoton = singlephoton - ame**2*
     .        (1.d0/dot(p1,q)**2+1.d0/dot(p2,q)**2+
     .         1.d0/dot(p3,q)**2+1.d0/dot(p4,q)**2)
         eikonal = eikonal * singlephoton * ec2
      enddo
      eikonal = eikonal/factorial(nglocal)
      return
      end

*-------------------------------
      subroutine rhotopig(Delta_f1rhoch,Delta_f2rhoch,
     $  Delta_f3rhoch,s1, rkpi1,rkpi2,qq)
C*****************************************************************************
c******* DOUBLE RESONANCE PART:\PHI\to\RHO^\pm\PI^mp\to\PI^+\PI^-\gamma  *****
c*****************************************************************************
	implicit none
	COMPLEX*16 Delta_f1rhoch,Delta_f2rhoch,
     $  Delta_f3rhoch
c	real*8 hv,fpi
c	common/const7/fpi
c	common/couple2/hv
        COMMON/const/s,Pi,mrho,mpi,grhoee,gammarho,alpha
        DOUBLE PRECISION s,Pi,mrho,mpi,grhoee,gammarho,alpha
	real*8 q2_Q,q2_pi,l2
C&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&
        real*8 rkpi1,rkpi2,s1,qq
C&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&
	real*8 ell,g_rho,g_phi
c        common/deltaf/q2Q,q2_pi,l2
	complex*16 cp,cm,c_sum,c_dif,ff_twores,cpom,cmom,
     $    c_omsum,c_omdif,ff_omres
	real*8 g_rhopig,g_phirpi,Prhores,beta_bro,beta_wphi,
     $            c_modrpi,c_pharpi,c_modwpi,c_phawpi
	common/vmdcom/g_rhopig,g_phirpi,Prhores,beta_bro,beta_wphi,
     $        c_modrpi,c_pharpi,c_modwpi,c_phawpi
	real*8 be,al,momega,gomega,mrhol,grhol,arga
	COMMON/const2/be,al,momega,gomega,mrhol,grhol,arga
	double precision factfs,factcross_fs
c	real factfs,factcross_fs
	COMMON/constfs/ factfs,factcross_fs
c        REAL cut,gcut,ssin,emnsin,qmnsin,gmnsin,gmxsin
c        INTEGER nkind,nf0kind,ifif,ncrf,nr0kind,nfpkind,
c     *        nfskind,nrespikind
	REAL fppar,f0par,f0fase,vmdpar
c        COMMON/UTMP/cut(4),gcut(2),ssin,emnsin,qmnsin,
c     *             gmnsin,gmxsin,nfskind,nkind(2),nf0kind,ifif,ncrf,
c     $             nr0kind(5),nfpkind,nrespikind,fppar(13),f0par(9),
c     $             f0fase(7),vmdpar(9)

c$$$        g_rho=4.d0*hv/3.d0*dsqrt(2.d0/fpi)
        pi= 4.d0*atan(1.d0)
        alpha = 1.d0/137.03599908d0
	ell = dsqrt(4.d0*pi*alpha) ! ell=0.303
        mpi = 139.57039d-3

        print*,'ell',ell,pi,alpha

c$$$	g_rho=0.295d0/ell	!WE USE RELATION BETWEEN THE PARAMETERS
c$$$	g_phi=0.811d0    ! from Gino nad Achasov works,

        g_rhopig =0.295d0
        g_phirpi =0.811d0
	g_rho=g_rhopig/ell	!WE USE RELATION BETWEEN THE PARAMETERS
	g_phi=g_phirpi     ! from Gino nad Achasov works,

        print*,g_rho
	print*,g_phirpi

        mrho =0.77526d0
        gammarho =0.1478d0
c&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&
        q2_Q=rkpi1+rkpi2
!        print*,'qdotqbig',q2_Q
        l2=4.d0*mpi**2-qq
!        print*,'l2',l2
        q2_pi=rkpi1-rkpi2
!        print*,'l dot qs',q2_pi
c&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&

	call comp(mrho,s1,q2_Q,l2,q2_pi,cp,cm)
!        print*,'cp cm',cp,cm
c	print*,'OK rhopi 1.1 cp cm',cp,cm
	c_sum = 1.d0/cp+1.d0/cm
	c_dif = 1.d0/cp-1.d0/cm

!        print*,'p e m',c_sum,c_dif
c$$$	call comp(momega,cpom,cmom)
c$$$	c_omsum = 1.d0/cpom+1.d0/cmom
c$$$	c_omdif = 1.d0/cpom-1.d0/cmom



	ff_twores=0.d0
c	print*,nrespikind
c	if(nrespikind.eq.1.or.nrespikind.eq.3)then

	call F_twores(s1,ff_twores)
!        print*,'ff phpokh',ff_twores*g_rho/4.d0
c	endif

	 Delta_f1rhoch = g_rho*ff_twores/4.d0*(
     $   (q2_Q+l2)*c_sum+2.d0*q2_pi*c_dif )
!         print*,'prova 1',(q2_Q+l2)*c_sum,2.d0*q2_pi*c_dif
	Delta_f2rhoch = -g_rho*ff_twores/4.d0*c_sum ! original sign

	Delta_f3rhoch = g_rho*ff_twores/4.d0*c_dif


!	print*, Delta_f1rhoch,Delta_f3rhoch,Delta_f3rhoch
c
c        Delta_f1rhoch = 0.d0
c        Delta_f2rhoch = 0.d0
c        Delta_f3rhoch = 0.d0
c
	return
	end

c------------------------------------------------------------
	subroutine comp(mm,s1,q2_Q,l2,q2_pi,cp,cm)
	implicit none
	COMPLEX*16 cp,cm
	real*8 q2_Q,q2_pi,l2,s1
	real*8 mm
c	common/const18/fa,ma
c	common/deltaf/q2_Q,q2_pi,l2
        COMMON/const/s,Pi,mrho,mpi,grhoee,gammarho,alpha
        DOUBLE PRECISION s,Pi,mrho,mpi,grhoee,gammarho,alpha
	double precision smax,gam,smin,gammax,gammin
	real*8 be,al,momega,gomega,mrhol,grhol,arga
	COMMON/const2/be,al,momega,gomega,mrhol,grhol,arga
	COMPLEX*16 i

	i=(0.D0,1.D0)

	smax = (s1+l2+2.d0*q2_Q+4.d0*q2_pi)/4.d0
	smin = (s1+l2+2.d0*q2_Q-4.d0*q2_pi)/4.d0
!        print*,'q2',smax
!        print*,'q2',smin
c$$$
	if(mm.eq.mrho) then
	   gammax=gam(smax)
	   gammin=gam(smin)
	else if(mm.eq.momega) then
	gammax = gomega
	gammin=gomega
	else
	   print*, 'wrong choise VMD contribution'
	endif
c$$$
!        print*,'gammamax',gammax
!        print*,'gammamin',gammin
        print*,'mm',mm
        cp = mm**2-smax -i*mm*gammax ! gam(smax)
 	cm = mm**2-smin -i*mm*gammin ! gam(smin)

c	print*,gammax,smax,4.d0*mpi**2,mrho
c        print*,gammin,smin,4.d0*mpi**2,mrho
c$$$	cp = mm**2-smax -i*mm*gam(smax)
c$$$c	print*,'cp=',cp
c$$$	smin = (s+l2+2.d0*q2_Q-4.d0*q2_pi)/4.d0
c$$$c	print*,'smin=',smin
c$$$	cm = mm**2-smin -i*mm*gam(smin)
c$$$c	print*,'cm=',cm
	return
	end

c-----------------------------------------
	DOUBLE PRECISION FUNCTION GAM(x)
	implicit none
	real*8 ps,pm,theta,x,width
        COMMON/const/s,Pi,mrho,mpi,grhoee,gammarho,alpha
        DOUBLE PRECISION s,Pi,mrho,mpi,grhoee,gammarho,alpha
        mpi=139.57039d-3
	if(THETA(x - 4.d0*mpi**2).eq.0.d0) then
	   gam = 0.d0
	else
c	ps = dsqrt(x/4.d0 - mpi**2)
c	pm = dsqrt(mrho**2/4.d0 - mpi**2)
	gam = width(x,mrho,gammarho)!gammarho*(ps/pm)**3
        print*,mrho,gammarho
      endif
	return
	end

c#############################################

      DOUBLE PRECISION FUNCTION THETA(t)
c  Heviside Theta - function
      real*8 t
      IF(t.GE.0.d0)THEN
      Theta = 1.d0
      ELSE
      Theta = 0.d0
      ENDIF
      return
      end

c #############################################

*-----------------------------------------------------------
      double precision function width(a,mass,widthfix)

      implicit none
      double precision ppi,mass,widthfix,a

      width=widthfix*(ppi(a)/ppi(mass*mass))**3
     &    *sqrt(mass**2/a)
!      print*,widthfix,ppi(a)/ppi(mass*mass),sqrt(mass**2/a)
      return
      end

*-----------------------------------------------------------
      double precision function ppi(a)

      implicit none
	DOUBLE PRECISION s,Pi,mrho,mpi,grhoee,gammarho,alpha
	COMMON/const/s,Pi,mrho,mpi,grhoee,gammarho,alpha
      double precision a


      ppi=0.5d0*dsqrt(a-4.d0*mpi*mpi)

      print*,mpi
      return
      end

c*************************************************************************

	subroutine F_twores(axx,ff_twores)
	implicit none
	real*8 s,Pi,mrho,mpi,grhoee,gammarho,alpha
        COMMON/const/s,Pi,mrho,mpi,grhoee,gammarho,alpha
	real*8 ell,g_phi,fphi,axx,gam1
        real*8 cmod_rpi,cpha_rpi
	COMMON/const3/MPHI,G,GPHIG
	real*8 MPHI,G,GPHIG
	COMPLEX*16 i,g1,ff_twores,c_rpi,c_rho
        real*8 g_rhopig,g_phirpi,Prhores,beta_bro,beta_wphi,
     $            c_modrpi,c_pharpi,c_modwpi,c_phawpi
	common/vmdcom/g_rhopig,g_phirpi,Prhores,beta_bro,beta_wphi,
     $            c_modrpi,c_pharpi,c_modwpi,c_phawpi

        mphi =1.019455d0
        c_modrpi = 0.062d0
        c_pharpi = 3.140d0
        g = 4.26d-3
	i=(0.D0,1.D0)
        gphig = dsqrt(3*mphi**3*1.258404d-6/(4*alpha**2*pi))
	fphi=GPHIG/mphi**2

c	fphi=0.d0
        Cmod_rpi   = c_modrpi!.26040d0
        Cpha_rpi   = c_pharpi!3.1112d0
        print*,gphig
	print*,mphi
        print*,Cmod_rpi
	print*,Cpha_rpi
	c_rpi=cmod_rpi*exp(i*cpha_rpi)
	c_rho=c_rpi/g_rhopig/dsqrt(4.*pi*alpha)
c     c_rho= 0.d0
        print*,c_rpi
	print*,c_rho
        print*,mphi
	print*,g
	print*,Prhores
	print*,fphi
c	print*, fphi,g_phirpi,Prhores!,mphi,g,axx

c	                          in this code we chose
c                              GPHIG=dsqrt(3*mphi**3*GAMMA/(4*alpha**2*pi)),
c                              i.e. ffphi=GPHIG/mphi**2
        prhores = 0.645d0
!        print*,beta_wphi
        ff_twores=fphi*axx*g_phirpi/(-axx+mphi**2-i*mphi*g)*Prhores
c     *           +c_rho
        beta_wphi = 163.d0

	ff_twores=ff_twores*zexp(i*(beta_wphi/180.d0*pi))
        ff_twores=ff_twores + c_rho
        beta_bro = 31.28d0
        print*,c_rho
	print*,beta_wphi
	print*,beta_bro
        ff_twores=ff_twores*zexp(i*(beta_bro/180.d0*pi))


	return
	end

*****************
      SUBROUTINE EE3G(PPDK1,PMDK1,PPDK2,PMDK2,PPDK3,PMDK3,PPDPM,
     .             FUN)
      IMPLICIT REAL*8 (A-H,O-Z)
      common/funvalues/funa,funb,func,funm
      common/parameters/ame,ammu,convfac,alpha,pi
*
      AME2 = AME**2
      AME4 = AME2*ame2
      E2=ALPHA*4.D0*PI
      FUN0=0.D0
      FUNM=0.D0
*
*---- WHITHOUT MASS TERMS
c      FUN0=FUN0+(PPDK1**2+PMDK1**2)/PPDK2/PMDK2/PPDK3/PMDK3
c      FUN0=FUN0+(PPDK2**2+PMDK2**2)/PPDK1/PMDK1/PPDK3/PMDK3
c      FUN0=FUN0+(PPDK3**2+PMDK3**2)/PPDK1/PMDK1/PPDK2/PMDK2

      funa = (PPDK1**2+PMDK1**2)/PPDK2/PMDK2/PPDK3/PMDK3
      funb = (PPDK2**2+PMDK2**2)/PPDK1/PMDK1/PPDK3/PMDK3
      func = (PPDK3**2+PMDK3**2)/PPDK1/PMDK1/PPDK2/PMDK2
      fun0 = funa + funb + func

***************!!!!!!!!!!!!!!!!!!!!!!!!!!!!
c      fun0=(PPDK3**2+PMDK3**2)/PPDK1/PMDK1/PPDK2/PMDK2
***************!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      FUN0=2.D0*FUN0*PPDPM*(E2**3)
*----- MASS TERMS
      FUNM=FUNM+(PMDK2/PMDK3+PMDK3/PMDK2)/PPDK1/PPDK1
      FUNM=FUNM+(PMDK1/PMDK3+PMDK3/PMDK1)/PPDK2/PPDK2
      FUNM=FUNM+(PMDK1/PMDK2+PMDK2/PMDK1)/PPDK3/PPDK3
      FUNM=FUNM+(PPDK2/PPDK3+PPDK3/PPDK2)/PMDK1/PMDK1
      FUNM=FUNM+(PPDK1/PPDK3+PPDK3/PPDK1)/PMDK2/PMDK2
      FUNM=FUNM+(PPDK1/PPDK2+PPDK2/PPDK1)/PMDK3/PMDK3
      FUNM=-2.D0*AME2*(E2)**3*FUNM

*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!**!
c      FUNM=(PPDK1/PPDK3+PPDK3/PPDK1)/PMDK2/PMDK2
c      FUNM=FUNM+(PMDK1/PMDK3+PMDK3/PMDK1)/PPDK2/PPDK2
c      FUNM=-2.D0*AME2*(E2)**3*FUNM
*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!*!**!
*----- FULL MATRIX ELEMENT
      FUN=FUN0 + FUNM
      fun = fun * 4.d0
      RETURN
      END

*****************
      SUBROUTINE EEG0(PPDQM,PMDQM,QMDK,PPDPM,PPDK,
     #                PMDK,QPDK,S,T,U,SP,TP,UP,FLUX,SQLUMI,
     #                elm)
! essentialy from LABSPV
      implicit double precision (A-H,O-Z)
      common/parameters/ame,ammu,convfac,alpha,pi

      AME2 = AME**2
!      AME4 = AME2**2
*-----FOR ELECTRON RADIATION
      PPDK2  = PPDK**2
      PMDKM1 = 1.D0/PMDK
      PMDKM2 = PMDKM1/PMDK
      QMDKM1 = 1.D0/QMDK
      QMDKM2 = QMDKM1/QMDK
*-----FOR POSITRON RADIATION
      PMDK2  = PMDK**2
      QPDKM1 = 1.D0/QPDK
      QPDKM2 = QPDKM1/QPDK
      PPDKM1 = 1.D0/PPDK
      PPDKM2 = PPDKM1/PPDK
*
      S2  = S**2
      SP2 = SP**2
      T2  = T**2
      TP2 = TP**2
      U2  = U**2
      UP2 = UP**2
*
      W1 = S/PPDK/PMDK
      W2 = SP/QPDK/QMDK
      W3 = -T/PPDK/QPDK-TP/PMDK/QMDK+U/PPDK/QMDK+UP/PMDK/QPDK
*
      SQMBER0 = (W1+W2+W3)*(S*SP*(S*S+SP*SP)
     #                     +T*TP*(T*T+TP*TP)
     #                     +U*UP*(U*U+UP*UP))/S/SP/T/TP
      SQMBERM =
     #          PMDKM2*(SP/T  + T/SP  + 1.D0)**2
     #        + PPDKM2*(SP/TP + TP/SP + 1.D0)**2
     #        + QMDKM2*(S/T   + T/S   + 1.D0)**2
     #        + QPDKM2*(S/TP  + TP/S  + 1.D0)**2
      SQMBERM = -4.D0*AME2*SQMBERM
*
      SQMBER = (SQMBER0 + SQMBERM)*(4.D0*PI*ALPHA)**3
      sqmber = 4.d0 * sqmber ! it has to be summed over all spins! (also init.)
      elm    = sqmber
      SQLUMI = SQMBER*FLUX
      RETURN
      END

*******
      subroutine approxNg(ng,p1,p2,p3,p4,qph,me)
      implicit double precision (a-h,m,o-z)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(40,0:3),qt(40,0:3)
      dimension tmp(0:3)
      common/parameters/ame,ammu,convfac,alpha,pi
      e2 = alpha*4.d0*pi
      nph = ng + 2
      me = 0.d0
      do i = 0,3
         tmp(i)  = p1(i) + p2(i)
         qt(1,i) = p3(i)
         qt(2,i) = p4(i)
         if (ng.gt.0) then
            do k = 1,ng
               qt(k+2,i) = qph(k,i)
            enddo
         endif
      enddo
      s = dot(tmp,tmp)

      sum  = 0.d0
      prod = 1.d0
      do k = 1,nph
         do i = 0,3
            tmp(i) = qt(k,i)
         enddo
         xi = dot(tmp,p1)
         yi = dot(tmp,p2)
         sum = sum + xi*yi * (xi**2 + yi**2)
         prod = prod * xi*yi
      enddo
      me = sum/prod * s**(nph-2) * e2**nph
      return
      end

      subroutine approxNg_SINGLE(ng,p1,p2,p3,p4,qph,me)
! only one term
      implicit double precision (a-h,m,o-z)
      dimension p1(0:3),p2(0:3),p3(0:3),p4(0:3),qph(40,0:3),qt(40,0:3)
      dimension tmp(0:3)
      common/parameters/ame,ammu,convfac,alpha,pi
      e2 = alpha*4.d0*pi
      nph = ng + 2
      me = 0.d0
      do i = 0,3
         tmp(i)  = p1(i) + p2(i)
         qt(1,i) = p3(i)
         qt(2,i) = p4(i)
         if (ng.gt.0) then
            do k = 1,ng
               qt(k+2,i) = qph(k,i)
            enddo
         endif
      enddo
      s = dot(tmp,tmp)

      sum  = 0.d0
      prod = 1.d0
      do k = 2,2
         do i = 0,3
            tmp(i) = qt(k,i)
         enddo
         xi = dot(tmp,p1)
         yi = dot(tmp,p2)
         sum = sum + xi*yi * (xi**2 + yi**2)
      enddo
      do k = 1,nph
         do i = 0,3
            tmp(i) = qt(k,i)
         enddo
         xi = dot(tmp,p1)
         yi = dot(tmp,p2)
         prod = prod * xi*yi
      enddo
      me = sum/prod * s**(nph-2) * e2**nph  * 8.d0
      return
      end

