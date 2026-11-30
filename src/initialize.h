#include <time.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>

#include "define.h"
#include "structs.h"
#include "loadData.h"


////////////////////////////////////////////////////////////////
EXPORT_DLL int initilizeComputationControls(
    t_parameters spar, 
    t_mesh *mesh,
    t_arrays *carrays,
    t_message *msg);
/*----------------------------*/  

////////////////////////////////////////////////////////////////
EXPORT_DLL int allocateMeshArraysMem(
    t_parameters spar, 
    t_mesh *mesh,
    t_arrays *carrays,
    t_message *msg);
/*----------------------------*/

////////////////////////////////////////////////////////////////
EXPORT_DLL int initilizeMeshArrays(
    t_parameters spar, 
    t_mesh *mesh,
    t_arrays *carrays,
    t_message *msg);
/*----------------------------*/

////////////////////////////////////////////////////////////////
EXPORT_DLL int allocateBoundaryArraysMem(
    t_parameters spar, 
    t_mesh *mesh,
    t_arrays *carrays,
    t_message *msg);
/*----------------------------*/

////////////////////////////////////////////////////////////////
EXPORT_DLL int initilizeBoundaryControlArrays(
    t_parameters spar, 
    t_mesh *mesh,
    t_arrays *carrays,
    t_message *msg);
/*----------------------------*/

////////////////////////////////////////////////////////////////
EXPORT_DLL int initilizeBoundaryMeshArrays(
    t_parameters spar, 
    t_mesh *mesh,
    t_arrays *carrays,
    t_message *msg);
/*----------------------------*/


#if SET_SOLUTE
////////////////////////////////////////////////////////////////
EXPORT_DLL int allocateSoluteArraysMem(
    t_parameters spar, 
    t_mesh *mesh,
    t_arrays *carrays,
    t_message *msg);
/*----------------------------*/

////////////////////////////////////////////////////////////////
EXPORT_DLL int initilizeSoluteArrays(
    t_parameters spar, 
    t_mesh *mesh,
    t_arrays *carrays,   
    t_message *msg);
/*----------------------------*/
#endif

#if SET_COUPLING
////////////////////////////////////////////////////////////////
EXPORT_DLL int allocInitCouplingArraysMem(
    t_mesh *mesh,
    t_arrays *carrays,
    t_message *msg);
/*----------------------------*/

////////////////////////////////////////////////////////////////
EXPORT_DLL int identifyCellsInOF(
    t_mesh *mesh,
    t_arrays *carrays,
    t_message *msg);
/*----------------------------*/

#endif
