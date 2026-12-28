      SUBROUTINE ccsdt_qr_y_tr2x(d_f1,d_i0,d_t1,d_t2,d_v2,d_x1,d_x2,
     &d_x3,d_y2,d_y3,d_s0,d_t3,k_f1_offset,k_i0_offset,k_t1_offset,
     &k_t2_offset,k_v2_offset,k_x1_offset,k_x2_offset,k_x3_offset,
     &k_y2_offset,k_y3_offset,k_s0_offset,k_t3_offset,size_x1,size_x2,
     &irrep_xx)
C     Lambda contractions with the derivatives of the T1 and T2
C     residuals along X: Lambda3.dOmega1 and Lambda2.dOmega1 into the
C     doubles (d_i0) and singles (d_s0), and Lambda3.dOmega2 into the
C     singles.  The generated routines carry only part of those
C     derivatives; the complete derivative of the residual along X is
C     the Jacobian acting on X, i.e. eomccsdt_x1 and eomccsdt_x2.
      IMPLICIT NONE
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "tce.fh"
      INTEGER d_f1,d_i0,d_t1,d_t2,d_v2,d_x1,d_x2,d_x3,d_y2,d_y3
      INTEGER d_s0,k_s0_offset,k_y2_offset,d_t3,k_t3_offset
      INTEGER size_x2,irrep_xx,d_g2
      INTEGER k_f1_offset,k_i0_offset,k_t1_offset,k_t2_offset
      INTEGER k_v2_offset,k_x1_offset,k_x2_offset,k_x3_offset
      INTEGER k_y3_offset,size_x1
      INTEGER d_g,d_gn
      CHARACTER*255 filename
      CALL TCE_FILENAME('ccsdt_qr_y2x_g',filename)
      CALL CREATEFILE(filename,d_g,size_x1)
      CALL TCE_ZERO(d_g,size_x1)
      CALL eomccsdt_x1(d_f1,d_g,d_t1,d_t2,d_v2,d_x1,d_x2,d_x3,
     &k_f1_offset,k_x1_offset,k_t1_offset,k_t2_offset,k_v2_offset,
     &k_x1_offset,k_x2_offset,k_x3_offset)
      CALL RECONCILEFILE(d_g,size_x1)
      CALL TCE_FILENAME('ccsdt_qr_y2x_gn',filename)
      CALL CREATEFILE(filename,d_gn,size_x1)
      CALL TCE_ZERO(d_gn,size_x1)
      CALL DAXPYFILE(1,-1.0d0,d_g,d_gn,size_x1)
      CALL RECONCILEFILE(d_gn,size_x1)
      CALL ccsdt_y_tr2_13(d_y3,k_y3_offset,d_gn,k_x1_offset,d_i0,
     &k_i0_offset)
      CALL ccsd_y_tr1_7(d_y2,k_y2_offset,d_gn,k_x1_offset,d_s0,
     &k_s0_offset)
      CALL DELETEFILE(d_gn)
      CALL DELETEFILE(d_g)
      CALL TCE_FILENAME('ccsdt_qr_y2x_g2',filename)
      CALL CREATEFILE(filename,d_g2,size_x2)
      CALL TCE_ZERO(d_g2,size_x2)
      CALL eomccsdt_x2(d_f1,d_g2,d_t1,d_t2,d_t3,d_v2,d_x1,d_x2,d_x3,
     &k_f1_offset,k_x2_offset,k_t1_offset,k_t2_offset,k_t3_offset,
     &k_v2_offset,k_x1_offset,k_x2_offset,k_x3_offset)
      CALL RECONCILEFILE(d_g2,size_x2)
      CALL ccsdt_qr_ly3x2(d_y3,k_y3_offset,d_g2,k_x2_offset,d_s0,
     &k_s0_offset,irrep_xx)
      CALL DELETEFILE(d_g2)
      RETURN
      END
