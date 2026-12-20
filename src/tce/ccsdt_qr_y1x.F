      SUBROUTINE ccsdt_qr_y_tr1x(d_f1,d_i0,d_t1,d_t2,d_v2,d_x1,d_x2,
     &d_y1,d_y2,k_f1_offset,k_i0_offset,k_t1_offset,k_t2_offset,
     &k_v2_offset,k_x1_offset,k_x2_offset,k_y1_offset,k_y2_offset)
C     Singles terms of d(Lambda residual)/dT.X missing from the
C     generated ccsdt_y_tr1: the bare X1.v term,
C     taken unchanged from the CCSD ccsd_y_tr1 (tree 1).
      IMPLICIT NONE
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "tce.fh"
      INTEGER d_i0
      INTEGER k_i0_offset
      INTEGER d_i1
      INTEGER k_i1_offset
      INTEGER d_v2
      INTEGER k_v2_offset
      INTEGER d_y1
      INTEGER k_y1_offset
      INTEGER d_f1
      INTEGER k_f1_offset
      INTEGER d_y2
      INTEGER k_y2_offset
      INTEGER l_i1_offset
      INTEGER d_x1
      INTEGER k_x1_offset
      INTEGER size_i1
      INTEGER d_x2
      INTEGER k_x2_offset
      INTEGER d_t1
      INTEGER k_t1_offset
      INTEGER d_i2
      INTEGER k_i2_offset
      INTEGER d_t2
      INTEGER k_t2_offset
      INTEGER l_i2_offset
      INTEGER size_i2
      INTEGER d_i3
      INTEGER k_i3_offset
      INTEGER l_i3_offset
      INTEGER size_i3
      CHARACTER*255 filename
      CALL OFFSET_ccsd_y_tr1_1_1(l_i1_offset,k_i1_offset,size_i1)
      CALL TCE_FILENAME('ccsd_y_tr1_1_1_i1',filename)
      CALL CREATEFILE(filename,d_i1,size_i1)
      CALL ccsd_y_tr1_1_1(d_x1,k_x1_offset,d_i1,k_i1_offset)
      CALL RECONCILEFILE(d_i1,size_i1)
      CALL ccsd_y_tr1_1(d_i1,k_i1_offset,d_v2,k_v2_offset,d_i0,k_i0_offs
     &et)
      CALL DELETEFILE(d_i1)
      IF (.not.MA_POP_STACK(l_i1_offset)) CALL ERRQUIT('ccsd_y_tr1',-1,M
     &A_ERR)
      RETURN
      END
