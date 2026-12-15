C> \ingroup nwint
C> @{
C>
C> \brief Second derivative integrals from libcint in NWChem's layout
C>
C> Computes the second derivatives of a 4-, 3- or 2-centre 2-electron
C> shell block with libcint, converts them to spherical functions where
C> the basis sets require it, and leaves them as `eri(78,nint)`, the
C> layout the Texas second derivative code produces (components
C> AA AB AC AD BB BC BD CC CD DD, see `intdd_2e4c`).
C>
C> `nc` selects the integral: 4 for (ij|kl), 3 for (i|jk) with `i` in
C> `brain` and `j`,`k` in `ketin`, and 2 for (i|j).
C>
      subroutine intdd_cint(nc, brain, ish, jsh, ketin, ksh, lsh,
     &    lscr, scr, leri, eri)
      implicit none
#include "errquit.fh"
#include "nwc_const.fh"
#include "bas.fh"
#include "basP.fh"
#include "basdeclsP.fh"
#include "geobasmapP.fh"
#include "mafdecls.fh"
#include "bas_exndcf_dec.fh"
#include "bas_ibs_dec.fh"
#include "int_nbf.fh"
c::passed
      integer nc, brain, ish, jsh, ketin, ksh, lsh, lscr, leri
      double precision scr(lscr), eri(leri)
c::local
      integer bra, ket, ucont
      integer it, jt, kt, lt, ig, jg, kg, lg
      integer nint_x, nint_s, nint_ck
      integer i_nbf, j_nbf, k_nbf, l_nbf
      integer i_nbf_s, j_nbf_s, k_nbf_s, l_nbf_s
      integer iblk, i, j
      logical bra_sph, ket_sph, oprint
      double precision, allocatable :: tmp(:)
#include "bas_exndcf_sfn.fh"
#include "bas_ibs_sfn.fh"
      oprint = .false.
      bra = brain + BASIS_HANDLE_OFFSET
      ket = ketin + BASIS_HANDLE_OFFSET
      jt = 0
      jg = 1
      lt = 0
      lg = 1
      ucont = sf_ibs_cn2ucn(ish,bra)
      it = infbs_cont(CONT_TYPE,ucont,bra)
      ig = infbs_cont(CONT_NGEN,ucont,bra)
      if (nc.eq.4) then
        ucont = sf_ibs_cn2ucn(jsh,bra)
        jt = infbs_cont(CONT_TYPE,ucont,bra)
        jg = infbs_cont(CONT_NGEN,ucont,bra)
        ucont = sf_ibs_cn2ucn(ksh,ket)
        kt = infbs_cont(CONT_TYPE,ucont,ket)
        kg = infbs_cont(CONT_NGEN,ucont,ket)
        ucont = sf_ibs_cn2ucn(lsh,ket)
        lt = infbs_cont(CONT_TYPE,ucont,ket)
        lg = infbs_cont(CONT_NGEN,ucont,ket)
        call nwccint_hf2dd(bra,ish,jsh,ket,ksh,lsh,
     &      nint_ck,eri,leri,scr,lscr)
      else if (nc.eq.3) then
        ucont = sf_ibs_cn2ucn(jsh,ket)
        kt = infbs_cont(CONT_TYPE,ucont,ket)
        kg = infbs_cont(CONT_NGEN,ucont,ket)
        ucont = sf_ibs_cn2ucn(ksh,ket)
        lt = infbs_cont(CONT_TYPE,ucont,ket)
        lg = infbs_cont(CONT_NGEN,ucont,ket)
        call nwccint_hf2dd_3c(bra,ish,ket,jsh,ksh,
     &      nint_ck,eri,leri,scr,lscr)
      else
        ucont = sf_ibs_cn2ucn(jsh,ket)
        kt = infbs_cont(CONT_TYPE,ucont,ket)
        kg = infbs_cont(CONT_NGEN,ucont,ket)
        call nwccint_hf2dd_2c(bra,ish,ket,jsh,
     &      nint_ck,eri,leri,scr,lscr)
      endif
      bra_sph = bas_spherical(bra)
      ket_sph = bas_spherical(ket)
      i_nbf = int_nbf_x(it)
      j_nbf = int_nbf_x(jt)
      k_nbf = int_nbf_x(kt)
      l_nbf = int_nbf_x(lt)
      nint_x = i_nbf*j_nbf*k_nbf*l_nbf
      if (nint_ck.ne.nint_x) call errquit(
     &    'intdd_cint: nint_ck.ne.nint_x diff=',(nint_ck-nint_x),
     &    INT_ERR)
c
c     eri(nint_x,78) -> spherical, one block of 78 at a time
c
      if (bra_sph) then
        i_nbf_s = int_nbf_s(it)
        j_nbf_s = int_nbf_s(jt)
        do iblk = 1,78
          call spcart_bra2etran(eri((iblk-1)*nint_x+1),scr,
     &        j_nbf,i_nbf,j_nbf_s,i_nbf_s,
     &        jt, it, jg, ig,
     &        (k_nbf*l_nbf),oprint)
        enddo
        i_nbf = i_nbf_s
        j_nbf = j_nbf_s
      endif
      if (ket_sph) then
        k_nbf_s = int_nbf_s(kt)
        l_nbf_s = int_nbf_s(lt)
        do iblk = 1,78
          call spcart_ket2etran(eri((iblk-1)*nint_x+1),scr,
     &        l_nbf,k_nbf,l_nbf_s,k_nbf_s,
     &        lt, kt, lg, kg,
     &        (i_nbf*j_nbf),oprint)
        enddo
        k_nbf = k_nbf_s
        l_nbf = l_nbf_s
      endif
      nint_s = i_nbf*j_nbf*k_nbf*l_nbf
      if (nint_s.gt.nint_x) call errquit(
     &    'intdd_cint: nint_s > nint_x',(nint_s-nint_x),INT_ERR)
c
c     close up the gaps left by the in-place transforms
c
      if (nint_s.lt.nint_x) then
        do iblk = 2,78
          do i = 1,nint_s
            eri((iblk-1)*nint_s+i) = eri((iblk-1)*nint_x+i)
          enddo
        enddo
      endif
c
c     eri(nint_s,78) -> eri(78,nint_s)
c
      allocate(tmp(78*nint_s))
      do iblk = 1,78
        do j = 1,nint_s
          tmp(iblk+78*(j-1)) = eri((iblk-1)*nint_s+j)
        enddo
      enddo
      call dcopy(78*nint_s,tmp,1,eri,1)
      deallocate(tmp)
      end
C> @}
