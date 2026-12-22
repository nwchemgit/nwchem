C> \ingroup nwint
C> @{
C>
C> \brief Can the libcint code do the integrals of these shells?
C>
C> \return .true. if int:prefer_cint is set, libcint is initialised and
C> neither shell is an SP shell (SP shells stay with the SP code),
C> .false. otherwise
C>
      logical function cando_cint(basisin,ish,jsh)
      implicit none
c
c this routine does not check the shell and int_init
c because it is only called by routines that do this.
c
#include "bas.fh"
#include "errquit.fh"
#include "nwc_const.fh"
#include "basP.fh"
#include "basdeclsP.fh"
#include "geobasmapP.fh"
#include "candoP.fh"
#include "mafdecls.fh"
#include "bas_ibs_dec.fh"
c::passed
      integer basisin !< [Input] the basis set handle for identified
                      !< shells
      integer ish     !< [Input] the lexical shell index for I
      integer jsh     !< [Input] the lexical shell index for J
c:tex-A zero [i|j]sh means ignore this shell.
c::local
      integer basis, mytype, ucont
      logical nwccint_initdone, nwccint_has_basis
      external nwccint_initdone, nwccint_has_basis
c
#include "bas_ibs_sfn.fh"
#ifdef USE_LIBCINT
      cando_cint = .false.
      if (.not.prefer_cint) return
      if (.not.nwccint_initdone()) return
      cando_cint = .true.
c
      basis = basisin + BASIS_HANDLE_OFFSET
      if (.not.nwccint_has_basis(basis)) then
        cando_cint = .false.
        return
      endif
      if (ish.lt.0 .or. ish.gt.ncont_tot_gb(basis))
     $     call errquit('cando_cint: bad ish =', ish, UNKNOWN_ERR)
      if (jsh.lt.0 .or. jsh.gt.ncont_tot_gb(basis))
     $     call errquit('cando_cint: bad jsh =', jsh, UNKNOWN_ERR)
      if (ish.gt.0) then
        ucont  = (sf_ibs_cn2ucn(ish,basis))
        mytype = infbs_cont(CONT_TYPE,ucont,basis)
        cando_cint = cando_cint .and. (mytype.gt.-1)
      endif
      if (jsh.gt.0) then
        ucont  = (sf_ibs_cn2ucn(jsh,basis))
        mytype = infbs_cont(CONT_TYPE,ucont,basis)
        cando_cint = cando_cint .and. (mytype.gt.-1)
      endif
#else
      cando_cint = .false.
#endif
      end
C> @}
