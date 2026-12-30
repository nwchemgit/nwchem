      subroutine tddft_check_targetsym(rtdb)
c
c     Check that the irrep given with TARGETSYM exists in the point
c     group of the molecule, before any expensive work is done.
c
c     Without this check a wrong name is only detected at the end of
c     the TDDFT calculation, with the message "target root not found"
c     (or "too many roots requested" when SYMMETRY is set).
c     See https://github.com/nwchemgit/nwchem/issues/149
c
      implicit none
#include "errquit.fh"
#include "global.fh"
#include "geom.fh"
#include "rtdb.fh"
#include "sym.fh"
#include "inp.fh"
#include "stdio.fh"
      integer rtdb             ! [input] Runtime database handle
c
      integer maxireps
      parameter (maxireps=20)
      integer geom             ! Geometry handle
      character*4 targetsym    ! Irrep requested by the user
      character*8 zname        ! Name of the point group
      integer nop              ! Number of symmetry operations
      integer nir              ! Number of irreps
      integer class_dim(maxireps)
      character*8 zir(maxireps)    ! Names of the irreps
      character*8 zclass(maxireps)
      double precision chars(maxireps*maxireps)
      integer i
c
c     Nothing to check when no target symmetry was given
c
      if (.not.rtdb_cget(rtdb,'tddft:targetsym',1,targetsym)) return
      if (targetsym.eq.'none') return
c
c     Get the point group of the molecule and the names of its irreps
c
      if (.not.geom_create(geom,'geometry'))
     &  call errquit('tddft_check_targetsym: geom_create failed',
     &  0,GEOM_ERR)
      if (.not.geom_rtdb_load(rtdb,geom,'geometry'))
     &  call errquit('tddft_check_targetsym: no geometry found',
     &  0,RTDB_ERR)
      call sym_group_name(geom,zname)
      if (.not.sym_char_table(zname,nop,nir,class_dim,
     &  zir,zclass,chars))
     &  call errquit('tddft_check_targetsym: no character table',
     &  0,GEOM_ERR)
      if (.not.geom_destroy(geom))
     &  call errquit('tddft_check_targetsym: geom_destroy failed',
     &  0,GEOM_ERR)
c
c     The name must match one irrep exactly (the names are lowercase)
c
      do i=1,nir
        if (targetsym.eq.zir(i)) return
      enddo
c
c     Not found: tell the user which names are valid, then stop
c
      if (ga_nodeid().eq.0) then
        write(LuOut,9000) targetsym(1:inp_strlen(targetsym)),
     &    zname(1:inp_strlen(zname))
        write(LuOut,9010) (zir(i)(1:inp_strlen(zir(i))),i=1,nir)
        call util_flush(LuOut)
      endif
      call errquit('tddft_check_targetsym: targetsym is not an irrep'
     &  //' of the point group',0,INPUT_ERR)
c
 9000 format(/,' tddft: targetsym "',a,'" is not an irrep of',
     &  ' point group ',a)
 9010 format(' tddft: valid choices are:',20(1x,a))
      end
