        elmat = (CONJG(alphaINTK)*alphaINTK*
     &    (ame**2*amu**2*kp1*p3q + ame**2*amu**2*kp2*p3q +
     &      amu**2*kp1*kp2*p3q + ame**2*kp4*p1p3*p3q +
     &      kp2*kp4*p1p3*p3q + ame**2*kp3*p1p4*p3q +
     &      kp2*kp3*p1p4*p3q + ame**2*amu**2*kp1*p4q +
     &      ame**2*amu**2*kp2*p4q + amu**2*kp1*kp2*p4q +
     &      ame**2*kp4*p1p3*p4q + kp2*kp4*p1p3*p4q +
     &      ame**2*kp3*p1p4*p4q + kp2*kp3*p1p4*p4q -
     &      ame**2*p1p3*p2q*p3p4*1D0 -
     &      ame**2*p1p4*p2q*p3p4*1D0 -
     &      ame**4*amu**2*p3q*1D0 -
     &      ame**2*amu**2*p1p2*p3q*1D0 -
     &      ame**2*p1p4*p2p3*p3q*1D0 -
     &      ame**2*p1p3*p2p4*p3q*1D0 -
     &      ame**4*amu**2*p4q*1D0 -
     &      ame**2*amu**2*p1p2*p4q*1D0 -
     &      ame**2*p1p4*p2p3*p4q*1D0 -
     &      ame**2*p1p3*p2p4*p4q*1D0 +
     &      ame**2*amu**2*kp1*p3p4*2D0 +
     &      amu**2*kp1*kp2*p3p4*2D0 -
     &      ame**2*amu**2*p1p2*p3p4*2D0 +
     &      ame**2*kp4*p1p3*p3p4*2D0 +
     &      kp2*kp4*p1p3*p3p4*2D0 +
     &      ame**2*kp3*p1p4*p3p4*2D0 +
     &      kp2*kp3*p1p4*p3p4*2D0 -
     &      ame**2*p1p4*p2p3*p3p4*2D0 -
     &      ame**2*p1p3*p2p4*p3p4*2D0 - ame**4*p3p4**2*2D0 +
     &      ame**2*kp2*p3p4**2*2D0 -
     &      ame**2*kp4*p1p4*p3q*2D0 - kp2*kp4*p1p4*p3q*2D0 +
     &      ame**2*p1p4*p2p4*p3q*2D0 - ame**4*p3p4*p3q*2D0 +
     &      ame**2*kp2*p3p4*p3q*2D0 -
     &      ame**2*kp3*p1p3*p4q*2D0 - kp2*kp3*p1p3*p4q*2D0 +
     &      ame**2*p1p3*p2p3*p4q*2D0 - ame**4*p3p4*p4q*2D0 +
     &      ame**2*kp2*p3p4*p4q*2D0 -
     &      (ame**2 + kp2)*kq*1D0*
     &       (-((p1p3 + p1p4)*p3p4*1D0) + amu**2*p1q*2D0) +
     &      p1q*(p3p4*((ame**2 + kp2)*kp3 +
     &            (ame**2 + kp2)*kp4 -
     &            ame**2*(p2p3 + p2p4)*1D0) +
     &         ame**2*amu**2*p2q*2D0) -
     &      ame**4*amu**2*p3p4*4D0 +
     &      ame**2*amu**2*kp2*p3p4*4D0)*1.d0)/
     &  (1.D0*kp2**2*p3q*p4q*(amu**2 + p3p4 + p3q + p4q)**2)

