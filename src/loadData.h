#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#include <time.h>

#ifdef _WIN32
    #include <sys/types.h>
    #include <assert.h>
#endif

#include "define.h"
#include "structs.h"
#include "mesh.h"

#if SET_SIMGPU
    #include "writeInOut.cuh"
#else
    #include "writeInOut.h"
#endif

#ifndef hy_mesh_
#define hy_mesh_

#define STR_SIZE 1024

// BOUNDARY CONDITIONS
#define HYD_N_OBT 20
#define HYD_N_OBC_TYPES 12

//Boundary labels
#define HYD_CLOSED 0

#define HYD_INFLOW_Q 1
#define HYD_INFLOW_HZ 2
#define HYD_INFLOW_QHZ 3

#define HYD_OUTFLOW_GAUGE 11
#define HYD_OUTFLOW_HZ 12
#define HYD_OUTFLOW_FREE 13
#define HYD_OUTFLOW_FR 14
#define HYD_OUTFLOW_NORMAL 15
//------------------------------------------//
#define HYD_OUTFLOW_FREE_NOCRIT 16 // Free outflow without critical-flow enforcement
#define HYD_OUTFLOW_H 17 // Constant water depth
//------------------------------------------//


typedef struct Peka2D_Setup_ Peka2D_Setup;
typedef struct Peka2D_Run_ Peka2D_Run;
typedef struct Peka2D_NodeBoundary_ Peka2D_NodeBoundary;
typedef struct Peka2D_OBCWalls_ Peka2D_OBCWalls;
typedef struct Peka2D_SoluteGroup_ Peka2D_SoluteGroup;
typedef struct Peka2D_Solute_ Peka2D_Solute;

//------------------------------------------//
// Observation points (probes)
typedef struct Peka2D_ProbeGroup_ Peka2D_ProbeGroup;
typedef struct Peka2D_Probe_ Peka2D_Probe;

// Control sections
typedef struct Peka2D_CrossSectionGroup_ Peka2D_CrossSectionGroup;
typedef struct Peka2D_CrossSection_ Peka2D_CrossSection;

// Polygon rainfall data
typedef struct Peka2D_Rain_ Peka2D_Rain;

struct Peka2D_Rain_ {
    int npoints;    // Number of rainfall time-series points
    double *t;      // Time values [s]
    double *q;      // Rainfall intensity [m/s]

    int nVertices;  // Number of polygon vertices
    double *x;      // Polygon vertex X coordinates [m]
    double *y;      // Polygon vertex Y coordinates [m]
};
//------------------------------------------//

struct Peka2D_Run_{
    int release;      // Release number

    //components
    int rain;         // 1 if there is rain
    int sediment;     // 1 if there is sediment
    int weirs;        /**< 1 if there are weirs*/
    int sources;      /**< 1 if there are source/sink terms*/
    int dambreach;    /**< 1 if there are dambreach*/
    int wind;
    int solutes;    /**< 1 if there are solutes*/

    //controls
    int writeMass;
    int extremes;
    int crossSection; // 1 if there are cross sections
    int profile;      // 1 if there are profiles
    int obs;          // 1 to print out probes

    int nIterOut;
    double CFL;
    double dtDump;    // Should not be used by PEKA
    double dtOut;      // Output times
    double tLimit;    // Max Simulation time
    double tInitial;    // Initial Simulation time

    int iniType;      /**< Initial condition switch*/
    double initialWSE;
    int hotStart;     /**< Hot start switch*/
    int indexHS;

    double XnMan;     // Manning's n multiplier
    double hMin;      // Minimum depth for computations

    int ncores;
    int gdevice;

    char hsfile[STR_SIZE]; 

    int itrash;
    double dtrash;   

};

struct Peka2D_NodeBoundary_{
      int n;      // Nnode
      int countInlet;
      int countOutlet;
      int *type;
      int *obcId;
};

struct Peka2D_OBCWalls_{
      int *wall;
      int n;
};

struct Peka2D_Solute_{
    char name[STR_SIZE];
    int typeDiff;
    double k_xx,k_yy;
    double iniConc;
};

struct Peka2D_SoluteGroup_{
    int nSolutes;
    int flagDiffussion;
    char initialFile[STR_SIZE];
    Peka2D_Solute *solute;
};

//------------------------------------------//
// Observation point read from input file
struct Peka2D_Probe_ {
    char id[STR_SIZE];
    t_node p;
};

// Group of observation points
struct Peka2D_ProbeGroup_ {
    int n;
    int nProbes;
    Peka2D_Probe *probe;
};

// Control section read from input file
struct Peka2D_CrossSection_ {
    char id[STR_SIZE];
    int Nv;
    int Nd;
    t_node *p;
};

// Group of control sections
struct Peka2D_CrossSectionGroup_ {
    int n;
    Peka2D_CrossSection *xs;
};
//------------------------------------------//

struct Peka2D_Setup_{
    Peka2D_Run pkrun;
    //------------------------------------------//
    int nRainPolygons; // Number of rainfall polygons
    Peka2D_Rain *rainGroup; // Rainfall time series and optional polygons
    //------------------------------------------//
    Peka2D_NodeBoundary *pknode;
    Peka2D_OBCWalls *IOBC;
    Peka2D_OBCWalls *OOBC;  
    Peka2D_SoluteGroup *soluteGroup;  
    //------------------------------------------//
    Peka2D_ProbeGroup *probeGroup;
    Peka2D_CrossSectionGroup *secGroup;
    //------------------------------------------//
};


////////////////////////////////////////////////////////////////
/**
 * @brief This function loads control parameters.
 */
EXPORT_DLL int loadControlParameters(
    Peka2D_Setup *pksetup, 
    t_parameters *spar, 
    t_mesh *mesh, 
    t_message *msg);
/*----------------------------*/

////////////////////////////////////////////////////////////////
/**
 * @brief This function reads control parameters from file .DAT.
 * @param filename This variable passes the name of the data file to read in this the function.
 * @param pksetup This variable gets the information file in this function.
 */
EXPORT_DLL int readControlDataFile(
    char *filename,
    Peka2D_Setup *pksetup,
    t_message *msg);
/*----------------------------*/



////////////////////////////////////////////////////////////////
/**
 * @brief Reads polygon-based rainfall data from a .rain file.
 * @param filename Path to the main rainfall input file.
 * @param pksetup Simulation setup that receives rainfall data.
 * @param msg Message handler for errors and notifications.
 * @return 1 on success, 0 on failure.
 */
EXPORT_DLL int ReadRainfallData(
    const char *filename,
    Peka2D_Setup *pksetup,
    t_message *msg);
/*----------------------------*/


////////////////////////////////////////////////////////////////
/**
 * @brief Releases rainfall time series and polygon geometry.
 * @param pksetup Simulation setup containing rainfall data.
 */
EXPORT_DLL void FreeRainfallData(
    Peka2D_Setup *pksetup);
/*----------------------------*/


////////////////////////////////////////////////////////////////
/**
 * @brief Computes the average rainfall intensity over a time interval.
 * @param rain Pointer to the polygon rainfall time series.
 * @param tStart Start time of the interval [s].
 * @param tEnd End time of the interval [s].
 * @return Average rainfall intensity [m/s].
 */
EXPORT_DLL double getAverageRainfallIntensity(
    const Peka2D_Rain *rain,
    double tStart,
    double tEnd);
/*----------------------------*/


////////////////////////////////////////////////////////////////
/**
 * @brief This function passes the simulation execution paramenters from pksetup to spar.
 * @param spar This variable gets the simulation execution paramenters passed from pksetup in this function.
 */
EXPORT_DLL int setControlParameters(
    Peka2D_Setup *pksetup, 
    t_parameters *spar, 
    t_mesh *mesh,
    t_message *msg);
/*----------------------------*/

////////////////////////////////////////////////////////////////
/**
 * @brief This function creates the mesh data structure into variable mesh.
 * @param mesh This variable is created to contain the structure variables of the computational mesh.
 */
EXPORT_DLL int loadMeshData(
    Peka2D_Setup *pksetup, 
    t_parameters *spar, 
    t_mesh *mesh, 
    t_message *msg);
/*----------------------------*/

////////////////////////////////////////////////////////////////
/**
 * @brief This function checks if the mesh is properly allocated.
 * @param e This variable notifies if the mesh is not properly allocated.
 */
int IsMeshAllocated(
    t_mesh *mesh, 
    t_message *e);
/*----------------------------*/

////////////////////////////////////////////////////////////////
/**
 * @brief This function reads the mesh data from file and stores it in variable mesh.
 * @param filename This variable passes the name of the data file to read in this the function.
 * @param mesh This variable receives the mesh data read from file.
 */
int readMeshFile(
    char *filename,
    Peka2D_Setup *pksetup,
    t_mesh *mesh, 
    t_message *e);
/*----------------------------*/

////////////////////////////////////////////////////////////////
/**
 * @brief This function initializes all the computational variables (water depth, water discharge, etc.) in variable mesh.
 * @param mesh In this function, variable mesh receives the initialization of the computational variables.
 */
int setInitialState(
    Peka2D_Setup *pksetup,
    t_parameters *spar,
    t_mesh *mesh, 
    t_message *e);
/*----------------------------*/

////////////////////////////////////////////////////////////////
/**
 * @brief This function initializes all the computational variables (water depth, water discharge, etc.) in variable mesh.
 * @param mesh In this function, variable mesh receives the initialization of the computational variables.
 */
int readHotstartState(
    char *filename,
    t_mesh *mesh, 
    t_message *e);
/*----------------------------*/

////////////////////////////////////////////////////////////////
/**
 * @brief This function loads the general setting of the boundary conditions.
 */
int loadBoundaryConditions(
    Peka2D_Setup *pksetup, 
    t_parameters *spar,    
    t_mesh *mesh, 
    t_message *e);
/*----------------------------*/

////////////////////////////////////////////////////////////////
/**
 * @brief This function reads the number of open boundary nodes.
 * @param filename This variable passes the name of the file to read the open boundary conditions in this the function.
 */
int readOpenBoundaryNodes(
    char *filename,
    int nnodes,
    Peka2D_NodeBoundary *nbc, 
    t_message *e);
/*----------------------------*/

////////////////////////////////////////////////////////////////
/**
 * @brief This function creates the inlet/outlet structure of the open boundaries.
 * @param nbc This structure variable contains all the information of the boundary nodes.
 * @param IOBC This variable contains the information of the inlet open boundary walls.
 * @param OOBC This variable contains the information of the inlet open boundary walls.
 */
int createOpenBounds(
    Peka2D_NodeBoundary *nbc,
    Peka2D_OBCWalls *IOBC,
    Peka2D_OBCWalls *OOBC,
    t_parameters *spar, 
    t_mesh *mesh,    
    t_message *e);
/*----------------------------*/

////////////////////////////////////////////////////////////////
/**
 * @brief This function reads the data of the inlet and outlet open boundaries (hydrographs) from external files and stores it in mesh.
 * @param filename This variable passes the name of the file from which the open boundary data is read.
 */
int readOpenBoundaryFile(
    char *filename,
    Peka2D_NodeBoundary *nbc,
    Peka2D_OBCWalls *IOBC,
    Peka2D_OBCWalls *OOBC,
    t_parameters *spar, 
    t_mesh *mesh,
    t_message *e);
/*----------------------------*/

#if SET_SOLUTE
////////////////////////////////////////////////////////////////
EXPORT_DLL int loadSoluteData(
    Peka2D_Setup *pksetup, 
    t_parameters *spar, 
    t_mesh *mesh, 
    t_message *msg);
/*----------------------------*/

////////////////////////////////////////////////////////////////
int readSoluteFile(
    char *filename,
    Peka2D_SoluteGroup *soluteGroup,   
    t_message *e);
/*----------------------------*/

////////////////////////////////////////////////////////////////
int createSoluteStructures(
    Peka2D_Setup *pksetup, 
    t_parameters *spar, 
    t_mesh *mesh,    
    t_message *e);
/*----------------------------*/

////////////////////////////////////////////////////////////////
int setInitialSoluteState(
    Peka2D_Setup *pksetup,
    t_parameters *spar,
    t_mesh *mesh, 
    t_message *e);
/*----------------------------*/

////////////////////////////////////////////////////////////////
int readHotstartSoluteState(
    char *filename,
    t_mesh *mesh, 
    int nSolutes,
    t_message *e);
/*----------------------------*/

#endif

//------------------------------------------//
// Observation points (probes)
int ReadObservationPointData(
    char *filename,
    Peka2D_ProbeGroup *probeGroup,
    t_message *msg);

// Control sections
int ReadCrossSectionData(
    char *filename,
    Peka2D_CrossSectionGroup *secGroup,
    t_message *e);

// Create observation point structures in the mesh
int createProbeStructures(
    Peka2D_Setup *pksetup,
    t_parameters *spar,
    t_mesh *mesh,
    t_message *e);

// Create control section structures in the mesh
int createCrossSectionStructures(
    Peka2D_Setup *pksetup,
    t_parameters *spar,
    t_mesh *mesh,
    t_message *e);
//------------------------------------------//

#endif //end #ifndef hy_mesh_
