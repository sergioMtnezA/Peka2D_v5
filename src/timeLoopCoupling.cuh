#ifndef TIMELOOPCOUPLING_CUH_
#define TIMELOOPCOUPLING_CUH_

#include "calculate.cuh"

#if SET_COUPLING

#include <vector>

////////////////////////////////////////////////////////////////
// --- preCICE setup + coupled time loop (timeLoopCoupling.cu)
EXPORT_DLL int computeCouplingLoop(
    t_parameters spar,
    t_mesh *mesh,
    t_arrays *carrays,
    t_arrays *garrays,
    t_cuPtr *cuPtr,
    t_timers *timers,
    double *t,
    t_message *msg);

// --- Functions for preCICE
////////////////////////////////////////////////////////////////
__global__ void readWriteCouplingValues(
    int nTasks,
    int offset,
    char cond,
    t_arrays *arrays);

////////////////////////////////////////////////////////////////
EXPORT_DLL std::vector<double> getCellsCoordinatesAtBC(
    t_mesh *mesh,
    int k);

////////////////////////////////////////////////////////////////
// --- update the arrays in CPU <-> GPU
EXPORT_DLL void updateCouplingArrays(
    t_arrays *carrays,   
    t_cuPtr *cuPtr,
    char cond,
    int offset,
    int n);

////////////////////////////////////////////////////////////////
// --- create a bounding box for preCICE mapping
EXPORT_DLL std::vector<double> CouplingBbox(
    t_mesh *mesh,
    int k,
    double margin);

////////////////////////////////////////////////////////////////
// --- Function to map the nearest PEKA coupling cell for each OF face in x-y plane
EXPORT_DLL void getOFdxdydz(
    t_mesh *mesh,
    int k,
    t_coupInterface &ci);

////////////////////////////////////////////////////////////////
// --- Function to map the nearest PEKA coupling cell for each OF face in x-y plane
EXPORT_DLL void mapOFwithPEKA(
    t_mesh *mesh,
    int k,
    t_coupInterface &ci);

////////////////////////////////////////////////////////////////
// --- Returns the normal direction at the interface
EXPORT_DLL int setInterfaceNormal(
    t_mesh *mesh,
    int k,
    t_coupInterface &ci);

////////////////////////////////////////////////////////////////
// --- Depth integration of the OpenFOAM patch data per Peka cell
EXPORT_DLL int setColumnOverlap(
    t_mesh *mesh,
    t_coupInterface &ci,
    int k);

////////////////////////////////////////////////////////////////
// --- Depth integration of the OpenFOAM patch data per Peka cell
EXPORT_DLL int integrateVariables(
    t_mesh *mesh,
    t_arrays *carrays,
    t_coupInterface &ci,
    int k);

////////////////////////////////////////////////////////////////
// --- Reconstruct variables from 2D to 3D
EXPORT_DLL int reconstructVariables(
    t_mesh *mesh,
    t_arrays *carrays,
    t_coupInterface &ci,
    int k);

EXPORT_DLL int setInterfaceMassCheck(
    t_mesh *mesh,
    t_arrays *carrays,
    int k,
    t_coupInterface &ci);

EXPORT_DLL void checkInterfaceFluxes(
    t_mesh *mesh,
    t_arrays *carrays,
    t_coupInterface &ci,
    int k,
    double t,
    double dt,
    FILE *fp);

#endif // SET_COUPLING
#endif // TIMELOOPCOUPLING_CUH_