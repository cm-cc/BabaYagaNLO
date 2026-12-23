        elmat = -((CONJG(alphaFS)*alphaFS*1D0*
     &      (ame**2*amu**4*kp4 + ame**2*amu**4*kq +
     &        amu**4*kp4*p1p2 + amu**4*kq*p1p2 +
     &        amu**2*kp4*p1p4*p2p3 + amu**2*kq*p1p4*p2p3 +
     &        amu**2*kp4*p1p3*p2p4 + amu**2*kq*p1p3*p2p4 +
     &        amu**2*kp4*p1q*p2p4 + amu**2*kq*p1q*p2p4 +
     &        amu**2*kp4*p1p4*p2q + amu**2*kq*p1p4*p2q +
     &        amu**2*kp2*p1p3*p3p4 + amu**2*kp2*p1p4*p3p4 +
     &        amu**2*kp2*p1q*p3p4 + ame**2*amu**2*kp4*p3q +
     &        ame**2*amu**2*kq*p3q + amu**2*kq*p1p2*p3q +
     &        kp4*p1q*p2p3*p3q + kp4*p1p3*p2q*p3q +
     &        amu**2*p1p2*p3p4*p3q + kq*p1p2*p3p4*p3q +
     &        ame**2*amu**2*p3q**2 + kp2*p1p4*p3q**2 +
     &        amu**2*kp2*p1p3*p4q + amu**2*kp2*p1p4*p4q +
     &        amu**2*kp2*p1q*p4q - ame**2*amu**4*p3q*1D0 -
     &        amu**2*kp2*p1p3*p3q*1D0 -
     &        amu**2*kp2*p1p4*p3q*1D0 -
     &        kq*p1p4*p2p3*p3q*1D0 - kq*p1p3*p2p4*p3q*1D0 -
     &        kp4*p1q*p2p4*p3q*1D0 - kq*p1q*p2p4*p3q*1D0 -
     &        kp4*p1p4*p2q*p3q*1D0 - kq*p1p4*p2q*p3q*1D0 -
     &        kp2*p1q*p3p4*p3q*1D0 - p1q*p2p4*p3p4*p3q*1D0 -
     &        p1p4*p2q*p3p4*p3q*1D0 - kp4*p1p2*p3q**2*1D0 -
     &        kp2*p1p4*p3q*p4q*1D0 - kp2*p1q*p3q*p4q*1D0 -
     &        p1p4*p2p3*p3q*p4q*1D0 - p1p3*p2p4*p3q*p4q*1D0 -
     &        amu**2*kp4*p1p3*p2p3*2D0 -
     &        amu**2*kp4*p1q*p2p3*2D0 -
     &        amu**2*kq*p1p4*p2p4*2D0 -
     &        amu**2*kp4*p1p3*p2q*2D0 -
     &        amu**2*kp4*p1q*p2q*2D0 +
     &        ame**2*amu**2*kp4*p3p4*2D0 +
     &        ame**2*amu**2*kq*p3p4*2D0 +
     &        amu**4*p1p2*p3p4*2D0 +
     &        amu**2*p1p4*p2p3*p3p4*2D0 +
     &        amu**2*p1p3*p2p4*p3p4*2D0 +
     &        amu**2*p1q*p2p4*p3p4*2D0 +
     &        amu**2*p1p4*p2q*p3p4*2D0 +
     &        ame**2*amu**2*p3p4**2*2D0 +
     &        amu**2*kp4*p1p2*p3q*2D0 -
     &        amu**2*kp2*p1q*p3q*2D0 -
     &        amu**2*p1p4*p2p4*p3q*2D0 +
     &        kq*p1p4*p2p4*p3q*2D0 + kp4*p1q*p2q*p3q*2D0 +
     &        ame**2*amu**2*p3p4*p3q*2D0 +
     &        p1p4*p2p4*p3q**2*2D0 +
     &        ame**2*amu**2*kp4*p4q*2D0 +
     &        ame**2*amu**2*kq*p4q*2D0 +
     &        amu**4*p1p2*p4q*2D0 +
     &        amu**2*p1p4*p2p3*p4q*2D0 +
     &        amu**2*p1p3*p2p4*p4q*2D0 +
     &        amu**2*p1q*p2p4*p4q*2D0 +
     &        amu**2*p1p4*p2q*p4q*2D0 -
     &        ame**2*kp4*p3q*p4q*2D0 -
     &        ame**2*kq*p3q*p4q*2D0 - p1q*p2p4*p3q*p4q*2D0 -
     &        p1p4*p2q*p3q*p4q*2D0 -
     &        ame**2*p3p4*p3q*p4q*2D0 +
     &        ame**2*amu**2*p4q**2*2D0 -
     &        ame**2*p3q*p4q**2*2D0 +
     &        kp1*(amu**2*p2p4*p3p4 + amu**2*p2q*p3p4 +
     &           p2p4*p3q**2 + amu**2*p2p4*p4q +
     &           amu**2*p2q*p4q - amu**2*p2p4*p3q*1D0 -
     &           p2q*p3p4*p3q*1D0 - p2p4*p3q*p4q*1D0 -
     &           p2q*p3q*p4q*1D0 +
     &           amu**2*p2p3*(p3p4 + p4q - p3q*1D0) -
     &           amu**2*p2q*p3q*2D0 -
     &           amu**2*kp2*(amu**2 + p3q)*2D0) +
     &        kp3*(ame**2*amu**4 + amu**2*p1p3*p2p4 +
     &           amu**2*p1q*p2p4 + ame**2*amu**2*p3q +
     &           p1p2*(amu**4 + p3q*(amu**2 - p4q*1D0)) +
     &           ame**2*amu**2*p3p4*2D0 +
     &           ame**2*amu**2*p4q*2D0 - ame**2*p3q*p4q*2D0 +
     &           amu**2*p1p4*(p2p3 + p2q - p2p4*2D0)) +
     &        ame**2*amu**4*p3p4*4D0 +
     &        ame**2*amu**4*p4q*4D0 +
     &        ame**2*amu**2*p3p4*p4q*4D0)*1.d0)/
     &    (1.D0*kp4*(ame**2 + p1p2)**2*p3q**2*
     &      (kp3 + kq + p3q)))

