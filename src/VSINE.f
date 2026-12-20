      SUBROUTINE VSINE(IVAR,VMIN,VMAX,TIMIN,TIMAX)
      use commondat
      implicit none
      
C     NicheMapR: software for biophysical mechanistic niche modelling

C     Copyright (C) 2018 Michael R. Kearney and Warren P. Porter

c     This program is free software: you can redistribute it and/or modify 
c     it under the terms of the GNU General Public License as published by 
c     the Free Software Foundation, either version 3 of the License, or (at
c      your option) any later version.

c     This program is distributed in the hope that it will be useful, but
c     WITHOUT ANY WARRANTY; without even the implied warranty of 
c     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU 
c     General Public License for more details.

c     You should have received a copy of the GNU General Public License 
c     along with this program. If not, see http://www.gnu.org/licenses/.

C     SUB. SINE PREDICTS VARIABLE ON THE HOUR GIVEN THE MAXIMUM   
C     AND MINIMUM VALUES FOR A SPECIFIED DAY. 

C     ******THIS PROGRAM COMPUTES TIME AND VALUES FOR MICROMET. ***** 

      double precision TIMARY,TIMSR,TIMSS,TIMAX,TIMIN,tmin2,tmax2,TIMTMX
     &  ,time,VMAX,VMIN,XA,YA,itair,icld,iwind,irelhum,vinit,tmin,tmax
      double precision DEPS,vave,H1,H2,V1,V2,Y0,XH
      double precision vsmin,vsmax,slope1,slope2,slope3,frmin,timec
      INTEGER I1,I2,I3,I4,I5,I6,I7,I8,I9,I10,I11,I12,IVAR,jsum,itest1,i
      integer microdaily,cnt,non,iday,itest2,itime,jct,I91,I92,I93
     & ,I94,I95,I96,I102,I103,I104,I105,I106,I107
      INTEGER I97,I98,I99,I100,I101
      
      DIMENSION TIMARY (25),XA(25),YA(25)
      DIMENSION DEPS(21)

      COMMON /WSINE/TIMSR,TIMSS,TIMTMX,TMIN,TMAX,TMIN2,TMAX2
      COMMON /SOILND/NON
      COMMON/WMAIN/I1,I2,I3,I4,I5,I6,I7,I8,I9,I10,I11,I12,I91,I92,I93
     & ,I94,I95,I96,I97,I98,I99,I100,I101,I102,I103,I104,I105,I106,I107
      common/init/itair,icld,iwind,irelhum,iday
      COMMON/DAILY/microdaily
      COMMON/dataky/DEPS,CNT
     
C     THIS LOOP READS IN THE LABEL AND APPROPRIATE DATA FOR EACH DAY.   
C     ****  TIME IS READ IN IN HUNDRED HOURS  EG. 2:45 PM = 1445 HOURS.     
C     VMIN - MINIMUM VALUE
C     VMAX - MAXIMUM VALUE     
C     TIMSR - TIME OF SUNRISE (FROM SOLRAD)   
C     TIMSS - TIME OF SUNSET (FROM SOLRAD)
C     TIMIN - TIME OF MINIMUM.  USUALLY ABOUT SUNRISE
C     TIMAX - TIME OF MAXIMUM.  USUALLY 1300 HOURS    
C     IF IN THE SAME TIME ZONE AS THE REFERENCE MERIDIAN
      vinit=0.
C     TIMSR,TIMSS,TIMAX PROVIDED BY SOLRAD 
      VAVE=(VMAX+VMIN)/2.
      if((microdaily.eq.1).and.(iday.gt.1))then
       IF (IVAR .EQ. 1) THEN
        vinit=irelhum
       Endif
       IF (IVAR .EQ. 2) THEN
        vinit=icld
       Endif
       IF (IVAR .EQ. 3) THEN
        vinit=iwind
       ENDIF
      endif

C     X = TIME, Y = DEPENDENT VARIABLE, E.G. TEMPERATURE

C     STRAIGHT LINES THROUGH (0 H, START VALUE), (FIRST EXTREME),
C     (SECOND EXTREME) AND (24 H, DAILY MEAN), EVALUATED ON THE HOUR.
C     TIMES OF EXTREMES ARE IN HUNDRED HOURS (HHMM), CONVERTED TO HOURS
      VSMIN = VMIN + 0.01*VAVE
      VSMAX = VMAX - 0.01*VAVE
      if (timin .lt. timax) then
c      morning minimum, afternoon maximum
       H1 = AINT(TIMIN/100.) + (TIMIN - AINT(TIMIN/100.)*100.)/60.
       H2 = AINT(TIMAX/100.) + (TIMAX - AINT(TIMAX/100.)*100.)/60.
       V1 = VSMIN
       V2 = VSMAX
      else
c      morning maximum, afternoon minimum
       H1 = AINT(TIMAX/100.) + (TIMAX - AINT(TIMAX/100.)*100.)/60.
       H2 = AINT(TIMIN/100.) + (TIMIN - AINT(TIMIN/100.)*100.)/60.
       V1 = VSMAX
       V2 = VSMIN
      endif
      if((microdaily.eq.1).and.(iday.gt.1))then
       Y0 = VINIT
      else
       Y0 = VAVE
      endif

      DO 12 I = 1,25
C      FINDING THE INDEPENDENT VALUE, X
       XA(I) = FLOAT(I)*100. - 100.
C      CONVERTING FROM MILITARY TIME TO BIOME TIME
       TIME = XA(I)
       ITIME=int(TIME/100.)
       FRMIN=(TIME/100)-ITIME
       ITIME=ITIME*60
       FRMIN=FRMIN*100.
       TIMEC=ITIME+FRMIN
       TIMARY(I) = TIMEC

C      FINDING THE DEPENDENT VALUE, Y, AT HOUR XH
       XH = FLOAT(I) - 1.
       IF (XH .LT. H1) THEN
        YA(I) = Y0 + (V1 - Y0) * XH / H1
       ELSEIF (XH .LT. H2) THEN
        YA(I) = V1 + (V2 - V1) * (XH - H1) / (H2 - H1)
       ELSEIF (H2 .LT. 24.) THEN
        YA(I) = V2 + (VAVE - V2) * (XH - H2) / (24. - H2)
       ELSE
        YA(I) = V2
       ENDIF
12    CONTINUE
C     END OF LOOP LOOKING FOR DEPENDENT VALUE

C     SET POSSIBLE NEG. VALUES TO POSITIVE VALUES
      jsum = 0

c     Checking for negative values at inflection points
      DO 100 JCT = 1,25
       if(ya(jct).lt.0.0)then
        jsum = jsum + 1
        if(ya(jct+1).gt.0.0)then
c        correct the neg. value using prior and post pos. values
         ya(jct) = (ya(jct-1) + ya(jct+1))/2.
        else
c        more than 1 negative value sequentially
         ya(jct) = abs(ya(jct))
        endif
       endif
100   CONTINUE

      if(ivar .eq. 1)then
       irelhum=YA(25)
       do 2011 i=1,25
        RELS((CNT-1)*25+i)=YA(i)
2011   continue
      endif
      if(ivar .eq. 2)then
       icld=YA(25)
       do 2012 i=1,25
        CLDS((CNT-1)*25+i)=YA(i)
2012   continue
      endif
      if(ivar .eq. 3)then
       iwind=YA(25)
       do 2013 i=1,25
        VELS((CNT-1)*25+i)=YA(i)
2013   continue
      endif

      RETURN
      END   
