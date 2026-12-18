/* $Id$ */
#include "ga.h"
#include "macdecls.h"
#include "typesf2c.h"
/**
 * NXTVAL Atomic Counter:
 * ----------------------
 * 
 * initalization and termination of atomic counter is collective 
 * operation. The actual get counter operation is atomic RMW.
 *
 * To initialize: If the value of the argument is zero, then nxtval counter 
 * is initialized (In C programs, call as follows)
 *      val=0;
 *      util_gnxtval_(&val); (this is a collective operation)
 *
 * To Terminate: (any negative value passed to the nxtval terminates 
 * this counter)
 *      val=-1;
 *      next_value = util_gnxtval_(&val);
 * 
 * The actual operation (nxtval): If the value is > 0, then nxtval() returns
 * the next value in the counter and increments the counter.
 */
#ifdef NWCHEM_USE_MPI_RMW
/*
 * The same API implemented directly in MPI RMA, bypassing GA and ARMCI: the
 * counter is one 64-bit integer in its own MPI window, on process 0 of the
 * GA default process group; NXTVAL is MPI_Fetch_and_op(MPI_SUM) + flush.
 * Build with -DNWCHEM_USE_MPI_RMW to use it.
 */
#include <mpi.h>
#include "ga-mpi.h"

static MPI_Win  g_win = MPI_WIN_NULL;
static long    *g_ctr = NULL;
static short int initialized = 0;

Integer util_gnxtval_(Integer *val) {

    if(*val > 0) {
       long one = 1, old = 0;
       if(!initialized) GA_Error("nxtval: not yet initialized", 0L);
       MPI_Fetch_and_op(&one, &old, MPI_LONG, 0, 0, MPI_SUM, g_win);
       MPI_Win_flush(0, g_win);
       return (Integer) old;
    }
    else if(*val==0) {
       MPI_Comm comm = GA_MPI_Comm_pgroup_default();
       int me;
       MPI_Comm_rank(comm, &me);
       /* Only MPI_Fetch_and_op on MPI_LONG ever touches this window, so tell MPI
          it may use a native, lock-free atomic instead of its per-window accumulate lock.
	  Unknown keys are ignored silently, so we can set everything that might work. */
       MPI_Info info;
       MPI_Info_create(&info);
       MPI_Info_set(info, "accumulate_ops", "same_op");           // MPI standard - only one access type (RMW)
       MPI_Info_set(info, "mpi_accumulate_granularity", "1");     // MPI standard - rounds up from 1 to element size
       MPI_Info_set(info, "accumulate_noncontig_dtype", "false"); // MPICH
       MPI_Info_set(info, "accumulate_max_bytes", "8");           // MPICH
       MPI_Info_set(info, "which_accumulate_ops", "sum");         // MPICH
       MPI_Info_set(info, "acc_single_intrinsic", "true");        // Open-MPI UCX MCA
       MPI_Win_allocate(me == 0 ? (MPI_Aint) sizeof(long) : 0, (int) sizeof(long), info, comm, &g_ctr, &g_win);
       MPI_Info_free(&info);
       MPI_Win_lock_all(0, g_win);
       if(me == 0) { *g_ctr = 0; MPI_Win_sync(g_win); }
       MPI_Barrier(comm);
       initialized = 1;
       return 0;
    }
    else if (*val < 0) {
       MPI_Comm comm = GA_MPI_Comm_pgroup_default();
       MPI_Barrier(comm);
       MPI_Win_unlock_all(g_win);
       MPI_Win_free(&g_win);
       g_ctr = NULL;
       initialized = 0;
       return 0;
    }

    GA_Error("nxtval: invalid value passed", 0L);
    return -1;
}

#else  /* the original implementation, on GA */

#include "ga.h"
#include "macdecls.h"
#include "typesf2c.h"

static int g_T;
static long initval=0;
static short int initialized=0;
static int subscript = 0;

Integer util_gnxtval_(Integer *val) {

    if(*val > 0) {
       if(!initialized) GA_Error("nxtval: not yet initialized", 0L);
       return (Integer) NGA_Read_inc(g_T, &subscript, 1);
    }
    else if(*val==0) {
       int n = 1;
       initialized=1;

       /* create task array */
       GA_Mask_sync(0, 1);
       g_T = NGA_Create(C_LONG, 1, &n,"Atomic Task", NULL);
       
       /* Initialize the task array */
       if(GA_Nodeid()==0) {
	  int lo=0, hi=0;
	  NGA_Put (g_T, &lo, &hi, &initval, &hi);
	  initval=0;
       }
       GA_Sync();
       return 0;
    }
    else if (*val < 0) { GA_Destroy(g_T); initialized=0; initval=0; return 0;}
    
    GA_Error("nxtval: invalid value passed", 0L);
    return -1;
}

#endif /* NWCHEM_USE_MPI_RMW */

/*void nxtval_initval_(Integer *val) {
    initval=(long) *val;
    }*/
