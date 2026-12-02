C SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
C SPDX-License-Identifier: GPL-3.0-or-later
C
C Independent two-event CERNLIB FZOUT fixture for the RAWD comparison.
C Payloads include all-one bits and a NaN bit pattern; opaque ZEBRA
C I/O type 1 is intentional, as the comparison never decodes floats.
      PROGRAM RAWDFIXTURE
      IMPLICIT NONE
      INTEGER IX, LT, LR, LP, LD, IU(9), I, J, ISTAT
      INTEGER IQUEST(100), FENCE(16), LQ(90000), IQ(90000)
      COMMON /QUEST/ IQUEST
      COMMON // FENCE, LQ
      COMMON /LINKS/ LT
      EQUIVALENCE (LQ(9),IQ(1))
      CHARACTER*256 FNAME

      IF (IARGC() .NE. 1) STOP 2
      CALL GETARG(1,FNAME)
      CALL MZEBRA(-1)
      CALL MZSTOR(IX,'//',' ',FENCE,LQ,LQ,LQ,LQ(2000),LQ(90000))
      CALL MZLINK(IX,'/LINKS/',LT,LT,LT)
      CALL CFOPEN(IQUEST(1),0,3840,'w ',0,
     +            FNAME(1:LEN_TRIM(FNAME)),ISTAT)
      IF (ISTAT .NE. 0) STOP 1
      CALL FZFILE(11,3840,'DLO')
      DO I=1,2
         LT = 0
         CALL MZBOOK(IX,LT,LT,1,'TOP ',1,1,0,2,0)
         CALL MZBOOK(IX,LR,LT,-1,'RAW ',22,22,0,2,0)
         CALL MZBOOK(IX,LP,LR,-6,'VD  ',5,5,0,2,0)
         CALL MZBOOK(IX,LD,LP,-5,'RAWD',0,0,4,1,0)
         IQ(LD+1)=4
         IQ(LD+2)=I
         IQ(LD+3)=INT(Z'FFFFFFFF')
         IQ(LD+4)=INT(Z'7FA12345')
         CALL MZBOOK(IX,LP,LR,-8,'TPC ',5,5,0,2,0)
         CALL MZBOOK(IX,LD,LP,-5,'HPAD',0,0,4100,1,0)
         DO J=1,4100
            IQ(LD+J)=IEOR(INT(Z'80000000'),I*10000+J)
         ENDDO
         DO J=1,9
            IU(J)=0
         ENDDO
         IU(4)=1
         IU(6)=-47014
         IU(9)=I
         CALL FZOUT(11,IX,LT,1,' ',2,9,IU)
         CALL MZWIPE(0)
      ENDDO
      CALL FZENDO(11,'TX')
      END
