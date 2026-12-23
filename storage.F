*** storage routines, storing to a simple ASCII file
      subroutine initstorage(storfile,i)
      implicit double precision (a-h,o-z)
      character*(*) storfile
      integer istorunit,i
      common/storageunit/istorunit
      istorunit = 61
      if (i.eq.0) return
      open(istorunit,file=storfile,status='unknown')
      return
      end
*******************************************

*********************************************************
      subroutine eventstorage_weighted(kk,sd,p3,p4,qph)
      implicit double precision (a-h,o-z)
      integer*8 kk
      dimension p3(0:3),p4(0:3),qph(40,0:3),qph1(0:3),qph2(0:3)
      common/storageunit/istorunit
      common/storedevents/nstored
      data nstored /0/

      nstored = nstored + 1

ccc     counting photons
      ng = 0            ! number of photons in the record
      do k = 1,40
         if (qph(k,0).gt.0.d0) ng = ng +1
      enddo
***   writing event. Format:
**  # EVENT N. [event number]
**  [MC weight]
**  [number of final state particles 2 + ng]
**  [E fermion -, Px, Py ,Pz]
**  [E fermion +, Px, Py ,Pz]
**  [E photon 1,  Px, Py ,Pz]
**  ...
**  ...
**  ...
**  [E photon ng, Px, Py ,Pz]
      write(istorunit,*)'# EVENT N.',int(kk)
      write(istorunit,*)sd
      write(istorunit,*)2+ng ! number of final state particles
      write(istorunit,*)p3
      write(istorunit,*)p4
      if (ng.gt.0) then
         do k = 1, ng
            write(istorunit,*)qph(k,:)
         enddo
      endif
*
      return
      end
*******************************************
******************************************
*********************************************************
      subroutine eventstorage_unweightedneg(kk,sd,p3,p4,qph)
      implicit double precision (a-h,o-z)
      integer*8 k
      dimension p3(0:3),p4(0:3),qph(40,0:3),qph1(0:3),qph2(0:3)
      common/storageunit/istorunit
      common/storedevents/nstored
      data nstored /0/

      nstored = nstored + 1

ccc     counting photons
      ng = 0            ! number of photons in the record
      do k = 1,40
         if (qph(k,0).gt.0.d0) ng = ng +1
      enddo
***   writing event. Format:
**  # EVENT N. [event number]
**  [MC weight]
**  [number of final state particles 2 + ng]
**  [E fermion -, Px, Py ,Pz]
**  [E fermion +, Px, Py ,Pz]
**  [E photon 1,  Px, Py ,Pz]
**  ...
**  ...
**  ...
**  [E photon ng, Px, Py ,Pz]
      write(istorunit,*)'# EVENT N.',nstored
      write(istorunit,*)sd
      write(istorunit,*)2+ng ! number of final state particles
      write(istorunit,*)p3
      write(istorunit,*)p4
      if (ng.gt.0) then
         do k = 1, ng
            write(istorunit,*)qph(k,:)
         enddo
      endif
*
      return
      end
*******************************************

      subroutine finalizestorage(i)
      integer istorunit,i
      common/storageunit/istorunit
      if (i.eq.0) return
      close(istorunit)
      end

*
      subroutine mixandsortmomenta(ng,pa,pb,qm)
      implicit double precision (a-h,o-z)
      dimension pa(0:3),pb(0:3),qm(40,0:3),q1(0:3),q2(0:3),qmord(40,0:3)
      common/beforesort/p1o(0:3),p2o(0:3),qpho(40,0:3)
      if (ng.eq.0) return

      p1o = pa
      p2o = pb
      do i = 1,ng
         qpho(i,:) = qm(i,:)
      enddo

      ngl = ng + 2
      do k = 0,3
         qm(ng+1,k) = pa(k)
         qm(ng+2,k) = pb(k)
      enddo
      call orderinverseqm(ngl,qm,qmord)
      pa = qmord(ng+2,:)
      pb = qmord(ng+1,:)
      qm(ng+1,:) = 0.d0
      qm(ng+2,:) = 0.d0
! in qmord photons are from the less energetic (k=1) to the most energetic
! (k=ng). In qm I want to sort from the most to the less energetic...
      do k = 1,ng
         qm(ng+1-k,0) = qmord(k,0)
         qm(ng+1-k,1) = qmord(k,1)
         qm(ng+1-k,2) = qmord(k,2)
         qm(ng+1-k,3) = qmord(k,3)
      enddo
      return
      end
*
      subroutine orderinverseqm(nph,qm,qmord)
      implicit double precision (a-h,o-z)
      parameter (nmax = 40)
      dimension qm(nmax,0:3),qmord(nmax,0:3),en(nph),sen(nph)
      dimension indexes(nph)
      do k = 1,nph
         en(k) = qm(k,0)
      enddo
      call sort_vector_inverse(en,sen,indexes,nph)
      do k = 1,nph
         qmord(k,0) = qm(indexes(k),0)
         qmord(k,1) = qm(indexes(k),1)
         qmord(k,2) = qm(indexes(k),2)
         qmord(k,3) = qm(indexes(k),3)
      enddo
      do k = nph+1,nmax
         qmord(k,0) = 0.d0
         qmord(k,1) = 0.d0
         qmord(k,2) = 0.d0
         qmord(k,3) = 0.d0
      enddo
      return
      end

****
      subroutine sort_vector_inverse(v,sv,iold,n)
! pensare quick sort!!
      implicit double precision (a-h,o-z)
      dimension iold(n)
      dimension v(n),sv(n)
C this uses the quick sort algorithm reported at the end of the file
c      call SORTRX(n,v,iold)
c      do k = 1,n
c         sv(k) = v(iold(k))
c      enddo
c      return
      do k = 1,n
         iold(k) = k
         sv(k) = v(k)
      enddo
      do i = 1,n-1
         vmin = sv(i)
         do j=i+1,n
            if (v(j).lt.vmin) then
               vmin = sv(j)
               vtmp = sv(i)
               sv(i) = sv(j)
               sv(j) = vtmp
               ktmp = iold(i)
               iold(i) = iold(j)
               iold(j) = ktmp
            endif
         enddo
      enddo
      return
      end
