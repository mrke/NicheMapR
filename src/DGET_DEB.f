      SUBROUTINE DGET_DEB(N,A,Y,DDEB,RPAR,IPAR)

C     NICHEMAPR: SOFTWARE FOR BIOPHYSICAL MECHANISTIC NICHE MODELLING

C     COPYRIGHT (C) 2018 MICHAEL R. KEARNEY AND WARREN P. PORTER

C     THIS PROGRAM IS FREE SOFTWARE: YOU CAN REDISTRIBUTE IT AND/OR MODIFY
C     IT UNDER THE TERMS OF THE GNU GENERAL PUBLIC LICENSE AS PUBLISHED BY
C     THE FREE SOFTWARE FOUNDATION, EITHER VERSION 3 OF THE LICENSE, OR (AT
C      YOUR OPTION) ANY LATER VERSION.

C     THIS PROGRAM IS DISTRIBUTED IN THE HOPE THAT IT WILL BE USEFUL, BUT
C     WITHOUT ANY WARRANTY; WITHOUT EVEN THE IMPLIED WARRANTY OF
C     MERCHANTABILITY OR FITNESS FOR A PARTICULAR PURPOSE. SEE THE GNU
C     GENERAL PUBLIC LICENSE FOR MORE DETAILS.

C     YOU SHOULD HAVE RECEIVED A COPY OF THE GNU GENERAL PUBLIC LICENSE
C     ALONG WITH THIS PROGRAM. IF NOT, SEE HTTP://WWW.GNU.ORG/LICENSES/.

C     EQUATIONS TO COMPUTE RATES OF CHANGE IN RESERVE, STRUCTURAL VOLUME, MATURITY, 
C     STOMACH ENERGY, AGEING, REPRODUCTION AND BATCH BUFFER FOR ABP DEB MODEL FOR
C     AN INSECT (HEMIMETABOLOUS)

      IMPLICIT NONE

      INTEGER IPAR,N,METAB_MODE,STARVEMODE,FOODMODE

      DOUBLE PRECISION A,ACTHR,B,BATCH,BATCHPREP,BREEDING,D_V,DB,DDEB,DE
      DOUBLE PRECISION DES,DH,DHS,DQ,DR,DS,DV,E,E_HB,E_HJ,E_HP,E_M,E_SC
      DOUBLE PRECISION E_S,E_SM,P_XM,F,G,H,H_A,HS,K,K_J,K_M,KAP
      DOUBLE PRECISION KAP_R,KAP_X,L,L_M,L_T,LAMBDA,M_V,MU_E,MU_V,P_A
      DOUBLE PRECISION P_AM,P_B,P_C,P_J,P_R,P_X,PREGNANT,Q,R,RDOT
      DOUBLE PRECISION RPAR,S,S_G,V,V_M,VDOT,W_V,WAITING,X,Y
      DOUBLE PRECISION P_M,W_R,W_B,EXCESS


      DIMENSION Y(N),DDEB(N),RPAR(35),IPAR(31)

      K_J=RPAR(1)
      P_AM=RPAR(2)
      K_M=RPAR(3)
      P_XM=RPAR(4)
      VDOT=RPAR(5)
      E_M=RPAR(6)
      L_M=RPAR(7)
      L_T=RPAR(8)
      KAP=RPAR(9)
      G=RPAR(10)
      M_V=RPAR(11)
      MU_E=RPAR(12)
      MU_V=RPAR(13)
      D_V=RPAR(14)
      W_V=RPAR(15)
      ACTHR=RPAR(16)
      X=RPAR(17)
      K=RPAR(18)
      E_HP=RPAR(19)
      E_HB=RPAR(20)
      S_G=RPAR(21)
      H_A=RPAR(22)
      PREGNANT=RPAR(23)
      BATCH=RPAR(24)
      KAP_R=RPAR(25)
      LAMBDA=RPAR(26)
      BREEDING=RPAR(27)
      KAP_X=RPAR(28)
      WAITING=RPAR(29)
      F=RPAR(30)
      METAB_MODE=INT(RPAR(31))
      E_HJ=RPAR(32)
      STARVEMODE=INT(RPAR(33))
      FOODMODE=INT(RPAR(34))
      E_SM=RPAR(35)
      
      ! UNPACK VARIABLES
      A = Y(1)! TIME
      V = Y(2)! cm3, STRUCTURAL VOLUME
      E = Y(3)! J/cm3, RESERVE DENSITY
      H = Y(4)! J, MATURITY
      E_S = MAX(0.0D0,Y(5))! J, GUT ENERGY
      S = Y(6)! J, STARVATION ENERGY
      Q = Y(7)! -, DAMAGE ENERGY
      HS = Y(8)! -, AGEING ENERGY
      R = Y(9)! J, REPRODUCTION BUFFER ENERGY
      B = Y(10)! J, EGG BATCH ENERGY

      L = V**(1./3.) ! CM, STRUCTURAL LENGTH
      V_M = L_M**3.
      E_SC = E / E_M                ! -, SCALED RESERVE DENSITY
      RDOT = VDOT * (E_SC / L - (1. + L_T / L) / L_M) / (E_SC + G)
      IF((METAB_MODE.EQ.1).AND.(H.GE.E_HJ))THEN
       RDOT = MIN(0.0D0, RDOT)
      ENDIF
      P_C = E * (VDOT / L - RDOT) * V ! J / T, MOBILISATION RATE, EQUATION 2.12 DEB3
      DV = V * RDOT
      
      IF(H.LT.E_HB)THEN ! EMBRYO
       ! STRUCTURE
       IF(WAITING.GT.0.0D0)THEN
        DV = 0.0D0
       ENDIF
       DE = (-1.*E*VDOT) / L
       P_J = K_J * H 
       DH = (1.-KAP) * P_C - P_J
       P_R = (1.-KAP) * P_C - P_J
       P_B = 0.
       ! NO AGEING OR STOMACH IN EMBRYO
       DS = 0.0D0
       DES = 0.0D0
       DQ = 0.0D0
       DHS = 0.0D0
       DR = P_R
       DB = 0.0D0
      ELSE ! POST-EMBRYO
      
       ! STARVATION: WHILE THE BUFFERS HOLD ENERGY, STRUCTURE IS KEPT AND
       ! THE SOMATIC MAINTENANCE DEFICIT DS IS PAID FROM THEM
       DS = 0.0D0
       IF((RDOT.LT.0.0D0).AND.(STARVEMODE.GT.0).AND.(H.GE.E_HP).AND.
     &  ((R + B).GT.0.0D0))THEN
        RDOT = 0.0D0
        DV = 0.0D0
        P_C = E * VDOT * L ** 2.
        P_M = K_M * G * KAP * E_M * V * (1. + L_T / L)
        DS = MAX(0.0D0, P_M - KAP * P_C)
       ENDIF

       ! FEEDING
       IF(ACTHR .GT. 1.)THEN
        IF(FOODMODE.EQ.1)THEN
         IF(X.GT.(E_Sm * V - E_S))THEN ! STOMACH NOT BIG ENOUGH
          P_X = 0.
         ELSE
          P_X = X
         ENDIF
        ELSE
         P_X = F * P_XM * ((X / K) / (1. + X / K)) * V ** (2. / 3.)! J/TIME, FOOD ENERGY INTAKE RATE
        ENDIF
       ELSE
        P_X = 0.0D0
       ENDIF

       ! ASSIMILATION, AT THE MAXIMUM RATE WHILE THE STOMACH HOLDS FOOD;
       ! AN EMPTY STOMACH PASSES INGESTED FOOD STRAIGHT THROUGH
       P_A = P_AM * F * L ** 2.
       IF(E_S.LE.0.0D0)THEN
        P_A = MIN(P_A, KAP_X * P_X)
       ENDIF
       DES = P_X - P_A / KAP_X ! J/TIME, CHANGE IN STOMACH ENERGY

       ! RESERVE
       DE = P_A / L**3. - (E * VDOT) / L

       ! MATURATION
       P_J = K_J * H
       IF(H .LT. E_HP)THEN
        DH = (1. - KAP) * P_C - P_J
       ELSE
        DH = 0.0D0
       ENDIF

       IF((METAB_MODE.EQ.1).AND.(H.GE.E_HJ))THEN
        RDOT=0. ! no growth in abp after puberty - not setting this to zero messes up ageing calculation
       ENDIF
       
       ! AGEING
       DQ = (Q * (V / V_M)*S_G + H_A)*E_SC* ((VDOT / L) - RDOT)-RDOT*Q
       DHS = Q - RDOT * HS

C      IF((METAB_MODE.EQ.1).AND.(H.GE.E_HJ))THEN
C       P_C = P_A - DE * V
C       IF(H .LT. E_HP)THEN
C        P_J = K_J * H 
C        DH = (1.-KAP) * P_C - P_J
C       ENDIF
C      ENDIF
       
       ! REPRODUCTION
       P_R = (1.-KAP)*P_C-P_J

       IF((H .LT. E_HP) .OR. (PREGNANT.EQ.1.))THEN
        P_B = 0.0D0
       ELSE
        IF(BATCH .EQ. 1.)THEN
          BATCHPREP = (KAP_R / LAMBDA) * ((1. - KAP) * (E_M * (VDOT * 
     &    V ** (2. / 3.) + K_M * V) / (1. + (1. / G))) - P_J)
         IF(BREEDING .LT. 1)THEN
          P_B = 0.0D0
         ELSE
          ! FASTER RATE AS IN PECQUERIE ET AL. 2009 (JSR, ANCHOVY),
          ! EASING BACK TO P_R AS THE BUFFER EMPTIES (ONE HOUR SCALE)
          EXCESS = MAX(BATCHPREP, P_R) - P_R
          P_B = P_R
          IF((R.GT.0.0D0).AND.(EXCESS.GT.0.0D0))THEN
           P_B = P_R + EXCESS * R / (R + EXCESS)
          ENDIF
         ENDIF
        ELSE
         P_B = P_R
        ENDIF!END CHECK FOR WHETHER BATCH MODE IS OPERATING
       ENDIF!END CHECK FOR IMMATURE OR MATURE
       P_B = MAX(0.0D0, P_B)
       P_R = P_R - P_B ! TAKE FINALISED VALUE OF P_B FROM P_R
       IF(H .LT. E_HP)THEN
        P_R = 0.0D0 ! (1-KAP)P_C - P_J GOES TO MATURATION, NOT THE BUFFER
       ENDIF

       ! STARVATION DEFICIT, AND ANY MATURITY MAINTENANCE SHORTFALL,
       ! PAID FROM THE REPRODUCTION BUFFER, THEN THE BATCH
       W_R = 0.0D0
       W_B = 0.0D0
       IF(R.GT.0.0D0)THEN
        W_R = DS
       ELSE
        W_B = DS
        IF(P_R.LT.0.0D0)THEN
         W_B = W_B - P_R
         P_R = 0.0D0
        ENDIF
       ENDIF

       IF((STARVEMODE.EQ.2).AND.(H.GE.E_HP).AND.(E_SC.LT.0.95))THEN
        ! KEEP RESERVE DENSITY TOPPED UP FROM THE BUFFERS
        IF(DE.LT.0.0D0)THEN
         IF(R.GT.0.0D0)THEN
          W_R = W_R - DE * V
          DE = 0.0D0
         ELSEIF(B.GT.0.0D0)THEN
          W_B = W_B - DE * V
          DE = 0.0D0
         ENDIF
        ELSE
         DE = DE + (P_R + P_B) / V
         P_R = 0.0D0
         P_B = 0.0D0
        ENDIF
       ENDIF

       DR = P_R - W_R
       DB = P_B * KAP_R - W_B
       
      ENDIF
      
      DDEB(1)=1.0D+00
      DDEB(2)=DV
      DDEB(3)=DE
      DDEB(4)=DH
      DDEB(5)=DES
      DDEB(6)=DS
      DDEB(7)=DQ
      DDEB(8)=DHS
      DDEB(9)=DR
      DDEB(10)=DB

      RETURN
      END