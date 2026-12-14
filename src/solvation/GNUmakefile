#
# $Id$
#
   OBJ = mnsol_mem.o\
         mnsol_interface.o\
         mnsol.o\
         solv_data.o\
         cosmo_smd_output.o\
         cosmo_vem_output.o\
	 cosmo_lebedev.o\
	 cosmo_fibonacci.o\
    hnd_cosmo_lib.o hnd_coschg.o\
    cosmo_input.o \
         cosmo_initialize.o\
         cosmo_tidy.o\
         cosmo_def_radii.o\
         cosmo_charges.o\
         gepol_lib.o\
         moist_host.o moist_nw.o moist_ints.o\
         grad_hnd_cos.o\
	 cosmo_thomson.o
   
   OBJ_OPTIMIZE = hnd_cosaxd.o

   LIBRARY = libsolvation.a

# If you add -DJEFF_OUTPUT to LIB_DEFINES, the dipole polarizability will be printed in the same format as the TCE.
# This is very useful (1) if you wrote scripts to parse that particular formatting and (2) if you want the anisotrophy.
#   THE LAPACK CALL ENABLED BY THIS IS BROKEN ON SOME ARCHITECTURES
#   LIB_DEFINES = -DJEFF_OUTPUT

   LIB_INCLUDES = -I../nwdft/include -I../ddscf
ifdef MOIST_HOME
   LIB_INCLUDES += -I$(MOIST_HOME)/include
   LIB_DEFINES  += -DUSE_MOIST
endif

USES_BLAS = hnd_cosmo_lib.F cosmo_lebedev.F cosmo_thomson.F grad_hnd_cos.F hnd_coschg.F

HEADERS = ../property/prop.fh ../property/atomdata.fh cosmoP.fh cosmo_params.fh

include ../config/makefile.h
include ../config/makelib.h

ifdef MOIST_HOME
$(LIBRARY_PATH)(moist_nw.o): $(MOIST_HOME)/include/moist.h
endif

  ifeq ($(FLANG_NEW),true)
            FOPTIONS += -fno-automatic
  endif
#FDEBUG += -O0
