#ifdef USE_SIMINT
      module nwcsim_shell
c      use ISO_FORTRAN_ENV
      use SimintFortran
#include "nwc_const.fh"
#define SIMINT_SCREEN_NONE         0
#define SIMINT_SCREEN_SCHWARZ      1
#define SIMINT_SCREEN_FASTSCHWARZ  2
C     shells 
      integer, parameter :: max_bases=nw_max_basis_sets
      type(c_simint_shell), target :: smnt_sh(nw_max_shells,max_bases)
c dummy shell for 3c- 
      type(c_simint_shell), target :: zero_sh(nw_max_shells,max_bases)
c     shells with l+1 (coefficients 2*alpha*c) and l-1 (coefficients c):
c     d/dA of a cartesian gaussian is 2a*(l+1) - l_x*(l-1); used for the
c     1e derivative integrals built from Simint's 1e integrals
      type(c_simint_shell), target :: smnt_up(nw_max_shells,max_bases)
      type(c_simint_shell), target :: smnt_dn(nw_max_shells,max_bases)
      logical :: nwcsim_hasup(nw_max_shells,max_bases) = .false.
      logical :: nwcsim_hasdn(nw_max_shells,max_bases) = .false.
      type(c_simint_multi_shellpair), target :: bra_msh, ket_msh
      integer :: nwcsim_noshell(max_bases), nwcsim_bas(max_bases)
      integer :: nwcsim_nbas
      logical :: nwcsim_initialized = .false.
c     largest angular momentum of the registered shells; kept so the work
c     space can be re-applied after int_mem_zero()/exact_mem wipe it
      integer :: nwcsim_maxang = 0
c     general contractions: a shell with ngen>1 contracted functions is
c     registered as ngen segmented Simint shells.  smnt_sh holds the first,
c     smnt_gsh(nwcsim_goff(sh,bas)+g-2) holds contraction g>=2.
      integer, parameter :: nwcsim_max_gsub=40000
      type(c_simint_shell), target :: smnt_gsh(nwcsim_max_gsub)
      integer :: nwcsim_ngsub = 0
      logical :: nwcsim_warned = .false.
      integer :: nwcsim_ngen(nw_max_shells,max_bases) = 1
      integer :: nwcsim_goff(nw_max_shells,max_bases) = 0
      double precision, allocatable :: nwcsim_gblk(:)
      integer :: nwcsim_gshift = 0   ! 64-byte alignment offset
      double precision :: smnt_screen_tol 
c      integer (int64) :: smnt_screen_method=SIMINT_SCREEN_FASTSCHWARZ
      integer*8 smnt_screen_method
      integer*4 smnt_deriv
      parameter(smnt_deriv=1)
      end module  nwcsim_shell
#else 
c
c     stubs when simint is not used
c     empty module
c
#endif
      
