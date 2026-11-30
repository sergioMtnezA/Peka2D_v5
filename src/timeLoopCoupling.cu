#include "timeLoopCoupling.cuh"

#if SET_COUPLING

//--- Include libs
#include <precice/precice.hpp>
#include <cmath>

// --- Diagnostic files defined in calculate.cu
static FILE *s_fpState = NULL;
static FILE *s_itfC = NULL;
static FILE *fpFlux = NULL;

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
    t_message *msg) {

    // --- Local variables
    char temp[1024], filename[1024];
    int nTasks, blocksPerGrid;
    int k, offset;

    clock_t stime1, stime2;

    std::vector<double> pekaOFbbox;

    // --- Creates preCICE participant
    precice::Participant sweParticipant(mesh->participantName, mesh->configFile, 0, 1);

    // --- Coupling interface informations
    std::vector<t_coupInterface> ifaces(mesh->nCoupInterfaces);

    // --- Define one bounding box for each interface
    for (k=0; k<mesh->nCoupInterfaces; k++){
        // Check for ncells == 0
        if (mesh->coupInfo[k].nCells == 0) continue;

        pekaOFbbox = CouplingBbox(mesh, k, 1.0);
        sweParticipant.setMeshAccessRegion(mesh->meshNameReceived[k], pekaOFbbox);
    }

    // --- Initialize preCICE participant
    sweParticipant.initialize();

    // --- OpenFOAM faces, coordinates, buffers and map each interface
    for (k=0; k<mesh->nCoupInterfaces; k++){
        // Access the coupling interface
        t_coupInterface &ci = ifaces[k];

        // Check if nCells == 0
        if (mesh->coupInfo[k].nCells == 0) continue;

        // Get the number of OpenFOAM faces and mesh dimension
        ci.OFFaces = sweParticipant.getMeshVertexSize(mesh->meshNameReceived[k]);
        ci.meshDim = sweParticipant.getMeshDimensions(mesh->meshNameReceived[k]);

        // Vertex IDs and coordinates
        ci.vertexIDs.resize(ci.OFFaces);
        ci.OFCoord.resize(ci.OFFaces*ci.meshDim);
        sweParticipant.getMeshVertexIDsAndCoordinates(mesh->meshNameReceived[k], ci.vertexIDs, ci.OFCoord);

        // Buffers OpenFOAM -> Peka
        ci.alpha2D.resize(ci.OFFaces);
        ci.velocity2D.resize(ci.OFFaces*ci.meshDim);
        ci.pressure2D.resize(ci.OFFaces);

        // Buffers Peka -> OpenFOAM
        ci.alpha3D.resize(ci.OFFaces);
        ci.velocity3D.resize(ci.OFFaces*ci.meshDim);
        ci.pressure3D.resize(ci.OFFaces);

        // Only for diagnostic
        ci.volPK = 0.0;
        ci.volOF = 0.0;
        ci.volOFin = 0.0;

        // Manual nearest-neighbor mapping
        getOFdxdydz(mesh, k, ci);
        mapOFwithPEKA(mesh, k, ci);

        // Interface normal (OF -> Peka) and per-cell buffers
        if (setInterfaceNormal(mesh, k, ci) == 0){
            sprintf(temp, "Interface %d: normal could not be defined", k);
            Notify(temp, MSG_ERROR, msg);
            return 0;
        }

        sprintf(temp, "Interface %d (%s): # %d, %d Peka Cells, %d OpenFOAM Faces, max map dist %.4lf, n = (%d, %d)",
            k, mesh->meshNameReceived[k], mesh->coupInfo[k].interfaceIndex,
            mesh->coupInfo[k].nCells, ci.OFFaces, ci.mapMaxDist, ci.nx, ci.ny);
        Notify(temp, MSG_L1, msg);

        if (setInterfaceMassCheck(mesh, carrays, k, ci) == 0){
            sprintf(temp, "Interface %d: coupling pair without a shared edge", k);
            Notify(temp, MSG_ERROR, msg);
            return 0;
        }

        if (setColumnOverlap(mesh, ci, k) == 0){
            sprintf(temp, "Interface %d: overlap Peka edges / OpenFOAM columns failed", k);
            Notify(temp, MSG_ERROR, msg);
            return 0;
        }

    }

    // --- For diagnostic
    sprintf(filename, "%scouplingFluxes.csv", spar.dir);
    fpFlux = fopen(filename, "w");
    fprintf(fpFlux, "k, t, Q_PK, Q_OF, Q_OFin, V_PK, V_OF, V_OFin\n");

    sprintf(filename, "%scouplingState.csv", spar.dir);
    s_fpState = fopen(filename, "w");
    fprintf(s_fpState, "k, t, branch, hInt, qnInt, FrInt, hAlpha, hP, hExt, qnExt, FrExt, hB, qnB, hS, qnCoup\n");

    sprintf(filename, "%sitfCells.csv", spar.dir);
    s_itfC = fopen(filename, "w");
    fprintf(s_itfC, "t, br, hInt, huInt, hvInt, hExt, huExt, hvExt, Eint, Eext, Ediff\n");

    // --- Finish the simulation if the coupling stops
    while(*t < carrays->tf && sweParticipant.isCouplingOngoing()){

        // --- preCICE max dt
        carrays->preciceDt = sweParticipant.getMaxTimeStepSize();
        
        // --- Send the dt to GPU
        cudaMemcpy(&(garrays->preciceDt), &(carrays->preciceDt), sizeof(double), cudaMemcpyHostToDevice);

        // --- Relative read time: never beyond the current window
        double readDt = fmin(carrays->dt, carrays->preciceDt);

        // --- For each interface get the information (Read the data from OpenFOAM)
        for (k=0; k<mesh->nCoupInterfaces; k++){

            // --- Read the arrays from OpenFOAM
            t_coupInterface &ci = ifaces[k];
            if(mesh->coupInfo[k].nCells == 0) continue;

            // Alpha
            sweParticipant.readData(
                mesh->meshNameReceived[k],
                mesh->alphaWater2D,
                ci.vertexIDs,
                readDt,
                ci.alpha2D);
            
            // Velocity
            sweParticipant.readData(
                mesh->meshNameReceived[k],
                mesh->velocity2D,
                ci.vertexIDs,
                readDt,
                ci.velocity2D);
            
            // Pressure
            sweParticipant.readData(
                mesh->meshNameReceived[k],
                mesh->pressure2D,
                ci.vertexIDs,
                readDt,
                ci.pressure2D);
            
            // --- Integrate the 3D values
            integrateVariables(mesh, carrays, ci, k);

            // --- After updating the fields
            offset = mesh->coupInfo[k].offset;
            nTasks = mesh->coupInfo[k].nCells;
            blocksPerGrid = nTasks/threadsPerBlock + 1;

            // --- Write hCoupExt, huCoupExt and hvCoupExt
            updateCouplingArrays(carrays,  cuPtr, 'w', offset, nTasks);
            readWriteCouplingValues <<<blocksPerGrid,threadsPerBlock>>> (nTasks, offset, 'w', garrays);
        }

        // update carrays to next time step (PEKA SOLVER)
        generateTimeStep(t, carrays, garrays, cuPtr, timers, msg);

        // --- For each interface pass the information (Send the data to OpenFOAM)
        for (k=0; k<mesh->nCoupInterfaces; k++){

            // --- Read the arrays from preCICE
            t_coupInterface &ci = ifaces[k];
            if(mesh->coupInfo[k].nCells == 0) continue;

            // --- After updating the fields
            offset = mesh->coupInfo[k].offset;
            nTasks = mesh->coupInfo[k].nCells;
            blocksPerGrid = nTasks/threadsPerBlock + 1;

            // --- Read hCoupInt, huCoupInt and hvCoupInt with peka values
            readWriteCouplingValues <<<blocksPerGrid,threadsPerBlock>>> (nTasks, offset, 'r', garrays);
            updateCouplingArrays(carrays,  cuPtr, 'r', offset, nTasks);
            
            // --- Reconstruct the hydraulic variables into the 3D domain
            reconstructVariables(mesh, carrays, ci, k);

            checkInterfaceFluxes(mesh, carrays, ci, k, *t, carrays->dt, fpFlux);

            // Pass alpha to OpenFOAM
            sweParticipant.writeData(
                mesh->meshNameReceived[k],
                mesh->alphaWater3D,
                ci.vertexIDs,
                ci.alpha3D);
            
            // Pass velocity to OpenFOAM
            sweParticipant.writeData(
                mesh->meshNameReceived[k],
                mesh->velocity3D,
                ci.vertexIDs,
                ci.velocity3D);

            
            // Pass pressure to OpenFOAM
            sweParticipant.writeData(
                mesh->meshNameReceived[k],
                mesh->pressure3D,
                ci.vertexIDs,
                ci.pressure3D);

        }

        //--- advance preCICE dt
        if (carrays->dt <= 0.0) {
            sprintf(temp, "Peka dt collapsed to %e at t=%.15f", carrays->dt, t);
            Notify(temp, MSG_ERROR, msg);
            return 0;
        }
        sweParticipant.advance(carrays->dt);
        
        //Start IO time .....................................
        stime1=clock();

        //print screen info
        if(carrays->nIter%carrays->nIterOut==0){
            dump_screen_info(carrays, msg);
        }

        //write components results
        if(carrays->dumpComponent){ 
            //mass balance file
            write_massBalance(spar.dir, carrays, msg);  
            carrays->indexDump++;	
        }        

        //write output results
        if(carrays->dumpState){
            //VTK file
            sprintf(filename,"%sstate%d.vtk",spar.dir,carrays->indexOut);
            if(write_vtk_state(filename,mesh,carrays,msg)){
                sprintf(temp,"State%d VTK file written",carrays->indexOut);
                Notify(temp,MSG_L1,msg);	
            } 

            carrays->indexOut++;
        }

        carrays->nIter++;

        stime2=clock();
        timers->writeOut += double(stime2-stime1)/CLOCKS_PER_SEC;
        //End IO time .....................................          

    }
    // --- preCICE end communication
    sweParticipant.finalize();

    // Close diagnostics file
    if (s_fpState) { fclose(s_fpState); s_fpState = NULL; }
    if (s_itfC) { fclose(s_itfC); s_itfC = NULL; }
    if (fpFlux) { fclose(fpFlux); fpFlux = NULL; }

    return 1;
}


////////////////////////////////////////////////////////////////
// --- Copy h, hu, hv of the coupling BC
__global__ void readWriteCouplingValues(
    int nTasks,
    int offset,
    char cond,
    t_arrays *arrays){
/*----------------------------*/

    int idxOF, idxPK;
    int i, j;
    double h, hu, hv;
    int w;
    double qn;
    i = threadIdx.x+(blockIdx.x*blockDim.x);


    if(i<nTasks){
        j = offset + i;
        if (cond == 'r'){
            idxPK = arrays->couplingPEKAIDCells[j];
            arrays->hCoupInt[j]  = arrays->h[idxPK];
            arrays->huCoupInt[j] = arrays->hu[idxPK];
            arrays->hvCoupInt[j] = arrays->hv[idxPK];

            // Save Peka's (Riemann) solution at the ghost cell.
            // If integrateVariables skips this slot, the 'w' pass writes it back unchanged.
            idxOF = arrays->couplingOFIDCells[j];
            arrays->hCoupExt[j]  = arrays->h[idxOF];
            arrays->huCoupExt[j] = arrays->hu[idxOF];
            arrays->hvCoupExt[j] = arrays->hv[idxOF];

            // Peka mass flux across the wall Int|Ext (+ from Int to Ext)
            w  = arrays->couplingWallIDs[j];
            qn = arrays->qnormalL[w];
            if (arrays->idx1[w] != idxPK) qn = -qn;
            if (arrays->h[idxPK] < TOL12 && arrays->h[idxOF] < TOL12) qn = 0.0;
            arrays->qnCoup[j] = qn;

        } else if (cond == 'w'){
            idxOF = arrays->couplingOFIDCells[j];

            h  = arrays->hCoupExt[j];
            hu = arrays->huCoupExt[j];
            hv = arrays->hvCoupExt[j];

            arrays->h[idxOF] = h;

            if (h > TOL12){
                arrays->sqrh[idxOF] = sqrt(h);
            } else {
                arrays->sqrh[idxOF] = 0.0;
            }

            if (h >= arrays->minh){
                if (fabs(hu) < TOL14) {
                    hu = 0.0;
                }
                if (fabs(hv) < TOL14) {
                    hv = 0.0;
                }
                arrays->hu[idxOF] = hu;
                arrays->hv[idxOF] = hv;
                arrays->u[idxOF]  = hu/h;
                arrays->v[idxOF]  = hv/h;
                arrays->modulou[idxOF] = sqrt(arrays->u[idxOF]*arrays->u[idxOF] + arrays->v[idxOF]*arrays->v[idxOF]);
            } else {
                arrays->hu[idxOF] = 0.0;
                arrays->hv[idxOF] = 0.0;
                arrays->u[idxOF]  = 0.0;
                arrays->v[idxOF]  = 0.0;
                arrays->modulou[idxOF] = 0.0;
            }
        }

    }
}

////////////////////////////////////////////////////////////////
// --- Cells coordinates at the preCICE Coupling BC
EXPORT_DLL std::vector<double> getCellsCoordinatesAtBC(
    t_mesh *mesh,
    int k){
/*----------------------------*/
    
    int j;
    int cellID;
    int iOut;
    std::vector<double> coords;
    iOut = mesh->coupInfo[k].interfaceIndex;

    for(j=0; j<mesh->coupInfo[k].nCells; j++){
        cellID = mesh->cibc->cellsIDs[k].cellsIDIn2D[j];
        coords.push_back(mesh->g_cells->cells[cellID].center[0]); // x
        coords.push_back(mesh->g_cells->cells[cellID].center[1]); // y
    }

    return coords;
}

////////////////////////////////////////////////////////////////
// --- Update the arrays in CPU <-> GPU
EXPORT_DLL void updateCouplingArrays(
    t_arrays *carrays,   
    t_cuPtr *cuPtr,
    char cond,
    int offset,
    int n){
/*----------------------------*/
    
    size_t bytes;

    bytes = n*sizeof(double);

    if (cond == 'r'){
        cudaMemcpy(carrays->hCoupInt  + offset,
            cuPtr->hCoupInt  + offset, 
            bytes, 
            cudaMemcpyDeviceToHost);
        cudaMemcpy(carrays->huCoupInt + offset,
            cuPtr->huCoupInt + offset,
            bytes,
            cudaMemcpyDeviceToHost);
        cudaMemcpy(carrays->hvCoupInt + offset,
            cuPtr->hvCoupInt + offset,
            bytes,
            cudaMemcpyDeviceToHost);

        cudaMemcpy(carrays->hCoupExt  + offset,
            cuPtr->hCoupExt  + offset,
            bytes,
            cudaMemcpyDeviceToHost);
        cudaMemcpy(carrays->huCoupExt + offset,
            cuPtr->huCoupExt + offset,
            bytes,
            cudaMemcpyDeviceToHost);
        cudaMemcpy(carrays->hvCoupExt + offset,
            cuPtr->hvCoupExt + offset,
            bytes,
            cudaMemcpyDeviceToHost);

        cudaMemcpy(carrays->qnCoup + offset,
            cuPtr->qnCoup + offset,
            bytes,
            cudaMemcpyDeviceToHost);

    }
    else if (cond == 'w'){
        cudaMemcpy(cuPtr->hCoupExt + offset,
            carrays->hCoupExt + offset,
            bytes, cudaMemcpyHostToDevice);
        cudaMemcpy(cuPtr->huCoupExt + offset,
            carrays->huCoupExt + offset,
            bytes, cudaMemcpyHostToDevice);
        cudaMemcpy(cuPtr->hvCoupExt + offset,
            carrays->hvCoupExt + offset,
            bytes, cudaMemcpyHostToDevice);
    }
}


// --- Create bounding boxes for preCICE direct mesh access
// The margin should be sufficent to include the OpenFOAM patches
// Returns an empty vector if no Cells
EXPORT_DLL std::vector<double> CouplingBbox(
    t_mesh *mesh,
    int k,
    double margin){

    int j;
    int nCells;

    nCells = mesh->coupInfo[k].nCells;
    
    // If nCells == 0 return empty vector
    if (nCells == 0) {
        return std::vector<double>();
    }

    // Get the coordinates
    std::vector<double> coords2D = getCellsCoordinatesAtBC(mesh, k);   // x,y
    
    // Create a bounding box
    std::vector<double> bbox = { 1e30, -1e30, 1e30, -1e30, -1e3, 1e3 };
   
    // Update the limits of the boundingbox
    for (j = 0; j < nCells; j++) {
        bbox[0] = fmin(bbox[0], coords2D[2*j]);   bbox[1] = fmax(bbox[1], coords2D[2*j]);
        bbox[2] = fmin(bbox[2], coords2D[2*j+1]); bbox[3] = fmax(bbox[3], coords2D[2*j+1]);
    }

    // Add and remove the margin value
    bbox[0] -= margin; bbox[1] += margin;
    bbox[2] -= margin; bbox[3] += margin;

    return bbox;
}

// --- Function to map the nearest PEKA coupling cell for each OF face in x-y plane
EXPORT_DLL void mapOFwithPEKA(
    t_mesh *mesh,
    int k,
    t_coupInterface &ci){
    
    // Iterators
    int i, c;
    
    // Aux variables
    int nCells, nCols, best;
    double x, y, zMin, zMax, colTop, dmin, dx, dy, dist;
    
    // Aux Vectors
    std::vector<double> xCol, yCol, pcc;
    std::vector<double> hPf; //OF depth from p_rgh (per column)
    std::vector<int> faceCol, cellCol;
    std::vector<std::vector<int>> colCells;

    // Number of PEKA cells
    nCells = mesh->coupInfo[k].nCells;

    // PEKA cells coordinates
    pcc = getCellsCoordinatesAtBC(mesh, k);

    // Get the cell column coordinates (OpenFOAM)
    faceCol.assign(ci.OFFaces, 0);
    for (i=0; i<ci.OFFaces; i++) {
        x = ci.OFCoord[(i*3)];
        y = ci.OFCoord[(i*3) + 1];
        for (c=0; c<(int)xCol.size(); c++) {
            if (fabs(xCol[c]-x) < TOL6 && fabs(yCol[c]-y) < TOL6) break;
        }
        if (c == (int)xCol.size()) {
            xCol.push_back(x);
            yCol.push_back(y);
        }
        faceCol[i] = c;
    }
    nCols = (int)xCol.size();
    hPf.assign(nCols, -1.0);

    // Get Column height (Verify this. For different column heights)
    {
        zMin = 1e30;
        zMax = -1e30;
        for (i=0; i<ci.OFFaces; i++){
            zMin = fmin(zMin, ci.OFCoord[(i*3) + 2]);
            zMax = fmax(zMax, ci.OFCoord[(i*3) + 2]);
        }
        colTop = zMax - zMin + ci.dz;
    }

    // Peka cell -> nearest column
    // First Look for Cells, than for columns
    ci.mapMaxDist = 0.0;
    cellCol.assign(nCells, 0);
    colCells.assign(nCols, std::vector<int>());

    for (i=0; i<nCells; i++) {
        dmin = 1.0e30;
        for (c=0; c<nCols; c++) {
            dx = pcc[(i*2)] - xCol[c];
            dy = pcc[(i*2) + 1] - yCol[c];
            dist = dx*dx + dy*dy;
            if (dist < dmin){
                dmin = dist;
                cellCol[i] = c;
            }
        }
        if (sqrt(dmin) > ci.mapMaxDist) ci.mapMaxDist = sqrt(dmin);
        colCells[cellCol[i]].push_back(i);
    }

    // Columns without PEKA Cells: nearest cell
    for (c=0; c<nCols; c++) {
        if (!colCells[c].empty()) continue;
        dmin = 1.0e30;
        best = 0;
        for (i=0; i<nCells; i++) {
            dx = pcc[(i*2)] - xCol[c];
            dy = pcc[(i*2) + 1] - yCol[c];
            dist = dx*dx + dy*dy;
            if (dist < dmin){
                dmin = dist;
                best = i;
            }
        }
        if (sqrt(dmin) > ci.mapMaxDist) ci.mapMaxDist = sqrt(dmin);
        colCells[c].push_back(best);
    }

    ci.cellCol = cellCol;
    ci.colTop = colTop;
    ci.hPf = hPf;
    ci.faceCol = faceCol;
    ci.nCols = nCols;
    ci.colCells = colCells;
}

// --- Function to get the OF cells dimensions
EXPORT_DLL void getOFdxdydz(
    t_mesh *mesh,
    int k,
    t_coupInterface &ci){
    
    int i;
    double xOFCell, yOFCell, zOFCell, zGap;

    // dx, dy, and dz of OpenFOAM mesh (should be constant)
    double firstX = -1.0, firstY = -1.0;
    double ofdx = 0.0, ofdy = 0.0, ofdz = 0.0; 

    // --- For every OF Cell
    for (i=0; i<ci.OFFaces; i++){
        // --- OF cell coordinates
        xOFCell = ci.OFCoord[(i*3)];
        yOFCell = ci.OFCoord[(i*3)+1];
        zOFCell = ci.OFCoord[(i*3)+2];

        // --- Get dx, dy, and dz from OpenFOAM mesh
        if (firstX == -1.0){
            firstX = xOFCell;
        }
        if (fabs(firstX - xOFCell) > TOL6 && ofdx == 0.0){
            ofdx = fabs(firstX - xOFCell);
        }
        if (firstY == -1.0){
            firstY = yOFCell;
        }
        if (fabs(firstY - yOFCell) > TOL6 && ofdy == 0.0){
            ofdy = fabs(firstY - yOFCell);
        }
        if (fabs(xOFCell - ci.OFCoord[0]) < TOL6 && fabs(yOFCell - ci.OFCoord[1]) < TOL6){
            zGap = fabs(zOFCell - ci.OFCoord[2]);
            if (zGap > TOL6 && (ofdz == 0.0 || zGap < ofdz)) ofdz = zGap;
        }
    }
        
    ci.dx = round(ofdx * 1.0e6) / 1.0e6;
    ci.dy = round(ofdy * 1.0e6) / 1.0e6;
    ci.dz = round(ofdz * 1.0e6) / 1.0e6;
};

// --- Returns the normal direction at the interface
EXPORT_DLL int setInterfaceNormal(
    t_mesh *mesh,
    int k,
    t_coupInterface &ci){
/*----------------------------*/
    
    // Iterators
    int i, j;
    
    // Aux variables
    double xOF = 0.0, yOF = 0.0;
    double xPK = 0.0, yPK = 0.0;
    double tx = 0.0, ty = 0.0, tn, dMax = 0.0;
    double dxp, dyp, d2;
    double side;
    double nxd, nyd;

    // Number of Peka cells at the coupling interface
    int nCells = mesh->coupInfo[k].nCells;

    // Peka cells coordinates (x,y)
    std::vector<double> pcc = getCellsCoordinatesAtBC(mesh, k);

    // Centroid of the OpenFOAM faces
    for (i=0; i<ci.OFFaces; i++){
        xOF += ci.OFCoord[(i*3)];
        yOF += ci.OFCoord[(i*3)+1];
    }
    xOF /= ci.OFFaces;
    yOF /= ci.OFFaces;

    // Centroid of the Peka coupling cells
    for (j=0; j<nCells; j++){
        xPK += pcc[(j*2)];
        yPK += pcc[(j*2)+1];
    }
    xPK /= nCells;
    yPK /= nCells;

    // Tangent of the patch
    // DeltaX and DeltaY, obtained from the farthest face from face 0 in x-y direction
    for (i=1; i<ci.OFFaces; i++){
        dxp = ci.OFCoord[(i*3)]   - ci.OFCoord[0];
        dyp = ci.OFCoord[(i*3)+1] - ci.OFCoord[1];
        d2  = dxp*dxp + dyp*dyp;
        if (d2 > dMax){
            dMax = d2;
            tx = dxp;
            ty = dyp;
        }
    }
    tn = sqrt(dMax);
    if (tn < TOL6) return 0;   // patch without horizontal extent

    // Unit normal (double precision)
    nxd = -ty / tn;
    nyd =  tx / tn;

    // Uses the centroids to orient the unit vector in relation to Peka
    side = nxd*(xPK - xOF) + nyd*(yPK - yOF);
    if (fabs(side) < TOL6){
        ci.nx = 0;
        ci.ny = 0;
        return 0;
    }
    if (side < 0.0){
        nxd = -nxd;
        nyd = -nyd;
    }

    // Snap to the dominant axis: exactly -1, 0 or 1
    if (fabs(nxd) >= fabs(nyd)){
        ci.nx = (nxd > 0.0) ? 1 : -1;
        ci.ny = 0;
    } else {
        ci.nx = 0;
        ci.ny = (nyd > 0.0) ? 1 : -1;
    }

    return (side < 0.0) ? -1 : 1;
}

// --- Depth integration of the OpenFOAM patch data per Peka cell
EXPORT_DLL int setColumnOverlap(
    t_mesh *mesh,
    t_coupInterface &ci,
    int k){
/*----------------------------*/
    
    // Iterators
    int f, i, c, p;
    
    // Cells IDs
    int id2D, id3D;

    // Aux variables
    int nCells;
    int first;
    double sm, a0, a1, b0, b1, L, lenSum;
    double tx, ty;
    
    std::vector<double> sCol;
    std::vector<int> nF;

    // Number of cells of the interface (Peka)
    nCells = mesh->coupInfo[k].nCells;

    // Unit tangent to the interface
    tx = -ci.ny;
    ty = ci.nx;
    
    // Assign initial values
    sCol.assign(ci.nCols, 0.0);
    nF.assign(ci.nCols, 0);

    // Position of each OF column along the interface lenght (mean of its faces)
    for (f=0; f<ci.OFFaces; f++) {
        c = ci.faceCol[f];
        sCol[c] += tx*ci.OFCoord[(f*3)] + ty*ci.OFCoord[(f*3) + 1];
        nF[c]++;
    }

    for (c=0; c<ci.nCols; c++) {
        sCol[c] /= nF[c];
    }

    ci.ovCell.clear();
    ci.ovCol.clear();
    ci.ovLen.clear();

    for (i=0; i<nCells; i++) {
        // Indices of Peka interface cells (2D and 3D)
        id2D = mesh->cibc->cellsIDs[k].cellsIDIn2D[i];
        id3D = mesh->cibc->cellsIDs[k].cellsIDIn3D[i];

        // Mean position
        sm = 0.5*(tx*(mesh->g_cells->cells[id2D].center[0] + mesh->g_cells->cells[id3D].center[0])
                 + ty*(mesh->g_cells->cells[id2D].center[1] + mesh->g_cells->cells[id3D].center[1]));
        
        // Devide the lenght in two parts
        a0 = sm - 0.5*ci.edgeLen[i];
        a1 = sm + 0.5*ci.edgeLen[i];

        // Shared lenght with every column
        lenSum = 0.0;
        first = ci.ovLen.size();
        for (c=0; c<ci.nCols; c++) {
            b0 = sCol[c] - 0.5*ci.faceWidth;
            b1 = sCol[c] + 0.5*ci.faceWidth;
            // L is the shared lenght
            L = fmin(a1, b1) - fmax(a0, b0);
            if (L > TOL9) {
                ci.ovCell.push_back(i);
                ci.ovCol.push_back(c);
                ci.ovLen.push_back(L);
                lenSum += L;
            }

        }

        if (lenSum < TOL9) {
            ci.ovCell.push_back(i);
            ci.ovCol.push_back(ci.cellCol[i]);
            ci.ovLen.push_back(ci.edgeLen[i]);
        } else {
            // Reescale so that the whole shared lenght is used
            // Guarantee that the integrated quantities are conserved in each interface
            for (p=first; p<ci.ovLen.size(); p++)
            {
                ci.ovLen[p] *= ci.edgeLen[i] / lenSum;
            }
        }

    }

    // Print a check
    double sumEdge = 0.0;
    double sumOv = 0.0;
    double sumOF = 0.0;
    double sMin = 1e30;
    double sMax = -1e30;
    double s = 0.0;
    for (i=0; i<(int)ci.ovLen.size(); i++) {
        sumOv += ci.ovLen[i];
    }

    for (i=0; i<nCells; i++) {
        sumEdge += ci.edgeLen[i];
    }

    for (i=0; i<ci.OFFaces; i++) {
        s = tx*ci.OFCoord[(i*3)] + ty*ci.OFCoord[(i*3)+1];
        if (s>sMax) sMax = s;
        if (s<sMin) sMin = s;
    }

    printf("==========");
    printf("Interface %d length check:\n", k);
    printf("    Peka edge lenght:                       %f\n", sumEdge);
    printf("    Sum of the overlaping cell faces:       %f\n", sumOv);
    printf("    OpenFOAM interface lenght:              %f\n", sMax - sMin + ci.faceWidth);

    return 1;
}

// --- Depth integration of the OpenFOAM patch data per Peka cell
EXPORT_DLL int integrateVariables(
    t_mesh *mesh,
    t_arrays *carrays,
    t_coupInterface &ci,
    int k){
/*----------------------------*/

    // Iterators
    int i, c, j;
    
    // Auxiliary variables
    bool transm;
    int offset, nCells, nCols, slot, br;
    double z, alpha, un, etaF, hConj, hc, L;
    const double g = 9.81;
    const double rhoW = 1000;

    // For each OF column: coordinates, bed, depth, unit discharges, peka cell
    std::vector<double> zBedCol, hACol, etaPCol;
    std::vector<double> hCol, huCol, hvCol;
    std::vector<int> nPCol;
    std::vector<int> nEchoCol;

    // Arrays for OpenFOAM values seen by Peka cells
    std::vector<double> hOF, huOF, hvOF;
    std::vector<double> zBPK, lenPK;

    // Peka interior state
    double hInt, qnInt, qtInt, cI, unI, vtI, FrInt;
    bool wetInt; 

    // OpenFOAM interior state
    double hExt, qnExt, qtExt, vtE, FrExt, cE, unE;
    bool wetExt;

    // Exterior cells state
    double hB, qnB, qtB, hS;

    // Offset in array position from one to another interface.
    offset = mesh->coupInfo[k].offset;

    // Number of cells of the interface (Peka)
    nCells = mesh->coupInfo[k].nCells;

    // Assign initial values in the send arrays (if it is empty)
    if ((int)ci.s_hSnd.size() != nCells) {
        ci.s_hSnd.assign(nCells, 0.0);
        ci.s_qtSnd.assign(nCells, 0.0);
        ci.s_zBed.assign(nCells, 0.0);
    }

    // OpenFOAM column <-> Peka cell map info
    nCols = ci.nCols;
    
    // For each OF column, assign: bed, depth (alpha), level (p_rgh), discharges
    zBedCol.assign(nCols, 1.0e30);
    hACol.assign(nCols, 0.0);
    etaPCol.assign(nCols, 0.0);
    huCol.assign(nCols, 0.0);
    hvCol.assign(nCols, 0.0);
    hCol.assign(nCols, 0.0);
    nPCol.assign(nCols, 0);

    // --- Sum each face flux value into its respective column
    for (i=0; i<ci.OFFaces; i++) { 
        // OF z face coordinate
        z = ci.OFCoord[(i*3) + 2];

        // Column
        c = ci.faceCol[i];

        // Alpha value (received)
        alpha = fmin(fmax(ci.alpha2D[i], 0.0), 1.0);

        // zBed value (min between OF and zBed)
        zBedCol[c] = fmin(zBedCol[c], z - ci.dz/2);

        // Sum the variables
        hACol[c]  += alpha * ci.dz;
        huCol[c]  += alpha * ci.dz * ci.velocity2D[(i*3)];
        hvCol[c]  += alpha * ci.dz * ci.velocity2D[(i*3) + 1];

        // Free surface from p_rgh (Only cells completely filled with water)
        etaF = ci.pressure2D[i] / (rhoW * g);
        if (etaF > z + ci.dz/2) {
            etaPCol[c] += etaF;
            nPCol[c]++;
        }
    }
    
    // First-order low-pass filter for OpenFOAM pressure p_rgh
    const double tauP = 0.25;
    double wP = (tauP > 0.0) ? fmin(fmax(carrays->dt, 0.0)/tauP, 1.0) : 1.0;
    for (c=0; c<nCols; c++) {
        hCol[c] = hACol[c];
        un = huCol[c]*ci.nx + hvCol[c]*ci.ny;
        if (un < 0.0 && nPCol[c] > 0) {        // OF inflow column: alpha is Peka's echo
            double hPraw = fmin(fmax(etaPCol[c]/nPCol[c] - zBedCol[c], 0.0), ci.colTop - ci.dz);
            if (ci.hPf[c] < 0.0) {             // inflow column
                ci.hPf[c] = hACol[c];
            } else {
                ci.hPf[c] += wP * (hPraw - ci.hPf[c]);
            }
            hCol[c] = ci.hPf[c];
        } else {
            ci.hPf[c] = -1.0;                  // not an inflow column
        }
    }

    // OpenFOAM values seen by each Peka cell
    hOF.assign(nCells, 0.0);
    huOF.assign(nCells, 0.0);
    hvOF.assign(nCells, 0.0);
    zBPK.assign(nCells, 0.0);
    lenPK.assign(nCells, 0.0);

    for (j=0; j<ci.ovLen.size(); j++){
        i = ci.ovCell[j];
        c = ci.ovCol[j];
        L = ci.ovLen[j];
        hOF[i]   += L * hCol[c];
        huOF[i]  += L * huCol[c];
        hvOF[i]  += L * hvCol[c];
        zBPK[i]  += L * zBedCol[c];
        lenPK[i] += L;
    }
    for (i=0; i<nCells; i++){
        if (lenPK[i] > 0.0){
            hOF[i]  /= lenPK[i];
            huOF[i] /= lenPK[i];
            hvOF[i] /= lenPK[i];
            zBPK[i] /= lenPK[i];
        }
        ci.s_zBed[i] = zBPK[i];
    }

    // Determine boundary value for each cell (evaluate direction and flow condition)
    for (i=0; i<nCells; i++) {
        slot = offset + i;

        // Peka interior state
        hInt = carrays->hCoupInt[slot];
        qnInt = carrays->huCoupInt[slot]*ci.nx + carrays->hvCoupInt[slot]*ci.ny;
        qtInt = -carrays->huCoupInt[slot]*ci.ny + carrays->hvCoupInt[slot]*ci.nx;
        cI = sqrt(g * fmax(hInt, 0.0));
        wetInt = (hInt > carrays->minh);
        if (wetInt) {
            unI = qnInt/hInt;
            vtI = qtInt/hInt;
            FrInt = fabs(unI) / cI;
        } else {
            unI = 0.0;
            vtI = 0.0;
            FrInt = 0.0;
        }

        // OpenFOAM interior state
        hExt  = hOF[i];
        qnExt = huOF[i]*ci.nx + hvOF[i]*ci.ny;
        qtExt = -huOF[i]*ci.ny + hvOF[i]*ci.nx;
        cE = sqrt(g * fmax(hExt, 0.0));
        wetExt = (hExt > 0.01);
        if (wetExt) {
            unE = qnExt/hExt;
            vtE = qtExt/hExt;
            FrExt = fabs(qnExt/hExt) / sqrt(g*hExt);
        } else {
            vtE = 0.0;
            FrExt = 0.0;
        }

        // Exterior cells state (hB, qnB, qtB, hS)
        br = -1;
        transm = false;

        if (!wetInt && !wetExt) {               // Both Int and Ext cells are dry
            br = 0;
            hB = 0.0;
            qnB = 0.0;
            qtB = 0.0;
            hS = 0.0;
        } else if (!wetInt) {                   // Only Peka cell is dry
            br = 1;
            hB = hExt;
            qnB = qnExt;
            qtB = qtExt;
            hS = hExt;
        } else if (!wetExt) {                   // Only OF cell is dry
            br = 2;
            hB = 0.0;
            qnB = 0.0;
            qtB = 0.0;
            hS = hInt;      // Peka depth (qnCoup/hS)
        } else if (qnInt <= 0.0 && qnExt <= 0.0 && (qnInt < 0.0 || qnExt < 0.0)) {  // 2D->3D
            // In this condition Peka is upstream.
            // Supercritical: OF uses Peka depth and discharge as input boundary condition.
            // Hydraulic jump entering Peka: the OF level is the one moving into Peka.
            // Subcritical: OF level returns to Peka through p_rgh and Eq. 43.
            
            br = 3;
            // Conjugated depth (hydraulic jump)
            hConj = 0.5 * hInt * (sqrt(1.0 + 8.0*FrInt*FrInt) - 1.0);
            if (FrInt > 1.0 && hExt <= 1.05*hConj) { // Supercritical, transmissive
                hB = hInt;
                qnB = qnInt;
                qtB = qtInt;
                transm = true;
            } else if (FrInt > 1.0) { // Hydrulic jump entering Peka
                hB = hExt;
                qnB = qnInt;
                qtB = hB * vtI;
            } else {
                // Subcritical
                // Eq. 43 (Martinez-Aranda et al., 2021)
                hB = hExt;
                qnB = qnInt + (unI + cI) * (hB - hInt);
                qtB = hB * vtI;
            }
            hS = (FrInt > 1.0 && !transm) ? hB : hInt;
        } else if (qnInt >= 0.0 && qnExt >= 0.0 && (qnInt > 0.0 || qnExt > 0.0)) { // 3D->2D
            // In this condition Peka is downstream.
            // Supercritical: Peka uses OF depth and discharge as input boundary condition.
            // Subcritical: Peka uses discharge from OpenFOAM and depth from Eq. 43.
            
            
            br = 4;
            if (FrExt > 1.0) { // Supercritical
                hB = hExt;
                qnB = qnExt;
                qtB = qtExt;
            } else { // Subcritical
                // Inverse Eq. 43 (Martinez-Aranda et al., 2021)
                qnB = qnExt;
                hB  = hInt + (qnB - qnInt) / (unI + cI);
                qtB = hB * vtE;
            }
            hS = hB;
        
        } else if (qnInt < 0.0 && qnExt > 0.0) {    // Converging flow ->|<-
            br = 5;
            // Specific force (Ven te Chow pg 54)
            double MInt = qnInt*qnInt/(9.81*hInt) + (hInt*hInt/2);
            double MExt = qnExt*qnExt/(9.81*hExt) + (hExt*hExt/2);
            if (MInt >= MExt) {
                hB  = hInt;
                qnB = qnInt;
                qtB = qtInt;
            } else {
                hB  = hExt;
                qnB = qnExt;
                qtB = qtExt;
            }
            hS = hInt;
        } else {                                // Diverging flow <-|->
            // In this condition both flos diverges at the interface.
            // Level from OpenFOAM.
            // Discharge using Eq. 43.
            
            br = 6;
            hB  = hExt;            // edge can't go below critical
            qnB = qnInt + (unI + cI) * (hB - hInt);      // Eq. 43
            qtB = hB * vtI;
            hS  = hB;                                     // OF keeps (about) its own level
        }

        // Write the Ext cells (Values sent to OpenFOAM)
        hB = fmax(hB, 0.0);
        if (hB < carrays->minh) {
            qnB = 0.0;
            qtB = 0.0;
        }

        carrays->hCoupExt[slot]  = hB;
        carrays->huCoupExt[slot] = qnB*ci.nx - qtB*ci.ny;
        carrays->hvCoupExt[slot] = qnB*ci.ny + qtB*ci.nx;

        // --- Diagnostic (write to file)
        if (s_fpState && i == nCells/2) {
            c = ci.cellCol[i];
            double hP = nPCol[c] > 0 ? etaPCol[c]/nPCol[c] - zBedCol[c] : -1.0;
            fprintf(s_fpState, "%d, %.6lf, %d, %.5e, %.5e, %.4f, %.5e, %.5e, %.5e, %.5e, %.4f, %.5e, %.5e, %.5e, %.5e\n",
                k, carrays->t, br, hInt, qnInt, FrInt, hACol[c], hP, hExt, qnExt, FrExt,
                hB, qnB, hS, -carrays->qnCoup[slot]);
        }

        // --- Diagnostics
        if (s_itfC && k == 0 && carrays->t > 12.5 && carrays->t < 14.0) {
            double u = carrays->huCoupInt[slot]/carrays->hCoupInt[slot];
            double v = carrays->hvCoupInt[slot]/carrays->hCoupInt[slot];
            double modU = sqrt(u*u + v*v);
            double eInt = carrays->hCoupInt[slot] + (modU*modU)/19.62;

            u = carrays->huCoupExt[slot]/carrays->hCoupExt[slot];
            v = carrays->hvCoupExt[slot]/carrays->hCoupExt[slot];
            modU = sqrt(u*u + v*v);
            double eExt = carrays->hCoupExt[slot] + (modU*modU)/19.62;

            fprintf(s_itfC, "%.6lf, %d, %.5e, %.5e, %.5e, %.5e, %.5e, %.5e, %.5e, %.5e, %.5e\n" , 
                carrays->t, br,
                carrays->hCoupInt[slot], carrays->huCoupInt[slot],
                carrays->hvCoupInt[slot], carrays->hCoupExt[slot], 
                carrays->huCoupExt[slot], carrays->hvCoupExt[slot],
                eInt, eExt, (eInt-eExt)/eInt);
        }

        // State at the interface sent to OpenFOAM after the step
        ci.s_hSnd[i]  = fmax(hS, 0.0);
        ci.s_qtSnd[i] = qtB;


    }

    // --- Diagnostics
    if (s_itfC && k == 0 && carrays->t > 12.5 && carrays->t < 14.0) fprintf(s_itfC, "\n");

    return 1;
}

// --- Reconstruct variables from 2D to 3D
EXPORT_DLL int reconstructVariables(
    t_mesh *mesh,
    t_arrays *carrays,
    t_coupInterface &ci,
    int k
) {

    // Iterators
    int i, c, j;

    // Coordinates
    double z;

    // Auxiliary
    int offset, nCells, nCols;
    double alpha, g, gh, rhoW, rhoA, rho, rhogh, href, p, L;
    double hS, eta, u, v, qnB, qtB;

    // Interface values per OpenFOAM column
    std::vector<double> hSCol, zBCol, qnCol, qtCol;
    std::vector<double> lenCol;

    // Offset in array position from one to another interface.
    offset = mesh->coupInfo[k].offset;

    // Number of cells of the interface (Peka)
    nCells = mesh->coupInfo[k].nCells;

    // Number of columns in OpenFOAM
    nCols = ci.nCols;

    // Assign initial values in the send arrays (if it is empty)
    if ((int)ci.s_hSnd.size() != nCells) {
        ci.s_hSnd.assign(nCells, 0.0);
        ci.s_qtSnd.assign(nCells, 0.0);
        ci.s_zBed.assign(nCells, 0.0);
    }

    // Values from OpenFOAM
    g = -9.81;
    rhoA = 1.0;
    rhoW = 1000.0;
    href = 0.0; // Default href

    // Interface values per OF column from the Peka edges that overlap it
    //   depth, bed, tangential discharge: overlap-weighted mean
    //   normal discharge: Peka flux through the shared lengths / OF column width
    hSCol.assign(nCols, 0.0);
    zBCol.assign(nCols, 0.0);
    qnCol.assign(nCols, 0.0);
    qtCol.assign(nCols, 0.0);
    lenCol.assign(nCols, 0.0);

    for (j=0; j<ci.ovLen.size(); j++){
        i = ci.ovCell[j];
        c = ci.ovCol[j];
        L = ci.ovLen[j];
        hSCol[c]  += L * ci.s_hSnd[i];
        zBCol[c]  += L * ci.s_zBed[i];
        qtCol[c]  += L * ci.s_qtSnd[i];
        qnCol[c]  += L * (-carrays->qnCoup[offset + i]);   // along n (from OF to Peka)
        lenCol[c] += L;
    }

    for (c=0; c<nCols; c++){
        if (lenCol[c] > 0.0){
            hSCol[c] /= lenCol[c];
            zBCol[c] /= lenCol[c];
            qtCol[c] /= lenCol[c];
            qnCol[c] /= ci.faceWidth;
        } else {
            // Column not covered by any Peka edge: take its nearest Peka cell (unit values)
            i = ci.colCells[c][0];
            hSCol[c] = ci.s_hSnd[i];
            zBCol[c] = ci.s_zBed[i];
            qtCol[c] = ci.s_qtSnd[i];
            qnCol[c] = -carrays->qnCoup[offset + i];
        }
    }

    // Water depth sent per column (fractional alpha), and mass-consistent profile:
    // faces where OF flows out (towards Peka) carry OF's own flux, which OF imposes
    // itself; the remaining (inflow) faces carry the rest of Peka's flux, so that
    // the total flux OF passes through the patch equals qnCoup.
    std::vector<double> hWCol(nCols, 0.0), hInCol(nCols, 0.0), qOutCol(nCols, 0.0);
    std::vector<double> aSend(ci.OFFaces, 0.0), unOFf(ci.OFFaces, 0.0);
    std::vector<char>   isOut(ci.OFFaces, 0);
    for (i=0; i<ci.OFFaces; i++) {
        c = ci.faceCol[i];
        z = ci.OFCoord[(i*3)+2];
        double etaC = zBCol[c] + hSCol[c];
        double a;
        if (hSCol[c] < TOL6 || etaC < (z - ci.dz/2)) {
            a = 0.0;
        } else if (etaC < (z + ci.dz/2)) {
            a = (etaC - (z - ci.dz/2)) / ci.dz;
        } else {
            a = 1.0;
        }
        aSend[i] = a;
        hWCol[c] += a * ci.dz;

        // OF state received on this face (OF's own on outflow faces, echo on inflow)
        double aOF = fmin(fmax(ci.alpha2D[i], 0.0), 1.0);
        unOFf[i]   = ci.velocity2D[(i*3)]*ci.nx + ci.velocity2D[(i*3)+1]*ci.ny;
        if (aOF > TOL6 && unOFf[i] > 0.0) {      // OF flows out through it (towards Peka)
            isOut[i] = 1;
            qOutCol[c] += aOF * unOFf[i] * ci.dz;
        } else {
            hInCol[c] += a * ci.dz;
        }
    }


    for (i=0; i<ci.OFFaces; i++) {
    
        // Cell coordinates (center)
        z = ci.OFCoord[(i*3)+2];

        // OpenFOAM column of this face
        c = ci.faceCol[i];

        // --- Alpha
        hS = hSCol[c];
        eta = zBCol[c] + hS;

        if (hS < TOL6 || eta < (z - ci.dz/2)){
            ci.alpha3D[i] = 0.0;
        } else if (eta < (z + ci.dz/2)) {
            ci.alpha3D[i] = (eta - (z - ci.dz/2)) / ci.dz;
        } else {
            ci.alpha3D[i] = 1.0;
        }
        alpha = ci.alpha3D[i];

        // --- Velocity
        // Normal: outflow faces -> OF's own velocity (OF ignores U there anyway);
        //         inflow faces  -> rest of Peka's flux: (qnCoup - qOut)/hIn
        //         no usable inflow depth -> uniform qnCoup/hW (as before)
        // Tangential: boundary state, uniform over the water depth
        double unF = 0.0, qtF = 0.0;
        if (hWCol[c] > 0.0) qtF = qtCol[c] / hWCol[c];
        if (isOut[i]) {
            unF = unOFf[i];
        } else if (hInCol[c] > 0.5*ci.dz) {
            unF = (qnCol[c] - qOutCol[c]) / hInCol[c];
        } else if (hWCol[c] > 0.0) {
            unF = qnCol[c] / hWCol[c];
        }
        u = unF*ci.nx - qtF*ci.ny;
        v = unF*ci.ny + qtF*ci.nx;

        if (alpha > 0.0 || isOut[i]) {
            ci.velocity3D[(i*3)]     = u;
            ci.velocity3D[(i*3) + 1] = v;
            ci.velocity3D[(i*3) + 2] = 0.0;
        } else {
            ci.velocity3D[(i*3)]     = 0.0;
            ci.velocity3D[(i*3) + 1] = 0.0;
            ci.velocity3D[(i*3) + 2] = 0.0;
        }

        
        if (alpha > 0.0) {
            ci.velocity3D[(i*3)] = u;
            ci.velocity3D[(i*3) + 1] = v;
            ci.velocity3D[(i*3) + 2] = 0.0;
        } else {
            ci.velocity3D[(i*3)] = 0.0;
            ci.velocity3D[(i*3) + 1] = 0.0;
            ci.velocity3D[(i*3) + 2] = 0.0;
        }

        // --- Pressure (hydrostatic, p_rgh)
        // p: face-averaged hydrostatic pressure (eta = free surface, z = face centre)
        //   full water face : -g*rhoW*(eta - z)   (p linear in z: centre = face average)
        //   partial face    : water part (face bottom -> eta) + air part (eta -> face top)
        //   air face        : -g*rhoA*(eta - z)
        // p_rgh = p - rho*g*h, with rho the face mixture density (as in OpenFOAM)

        const double kP = 1.0;            // 0: hydrostatic, 1: total head
        double etaP = eta;
        if (hWCol[c] > carrays->minh && qnCol[c] < 0.0) {
            double unP = qnCol[c] / hWCol[c];
            etaP = eta + kP * unP*unP / (2.0*9.81);
        }

        double zb = z - ci.dz/2;
        gh = g * (z - href);
        rho = alpha * rhoW + (1.0 - alpha) * rhoA;
        rhogh = gh * rho;
        if (alpha >= 1.0) {
            p = -g * rhoW * (etaP - z);
        } else if (alpha <= TOL6) {
            p = -g * rhoA * (etaP - z);
        } else {
            p = -g * ( rhoW * alpha         * ((etaP - zb)  - 0.5*alpha*ci.dz)
                     + rhoA * (1.0 - alpha) * ((etaP - eta) - 0.5*(1.0 - alpha)*ci.dz) );
        }
        ci.pressure3D[i] = p - rhogh;



    }

    return 1;
}

// --- Edge lengths and OpenFOAM face width for the mass check
EXPORT_DLL int setInterfaceMassCheck(
    t_mesh *mesh,
    t_arrays *carrays,
    int k,
    t_coupInterface &ci){
/*----------------------------*/

    // Iterators
    int i, w, c;
    
    // Cells IDs
    int id2D, id3D;

    // Aux variables
    int nCells, offset;
    double totalLen, x, y;
    std::vector<double> xCol, yCol;
    
    // Offset in array position from one to another interface.
    offset = mesh->coupInfo[k].offset;

    // Number of cells of the interface (Peka)
    nCells = mesh->coupInfo[k].nCells;
    
    // Total lenght of the interface
    totalLen = 0.0;

    // Peka edge between each coupling pair
    ci.edgeLen.assign(nCells, 0.0);
    for (i=0; i<nCells; i++){
        id2D = carrays->couplingPEKAIDCells[offset + i];
        id3D = carrays->couplingOFIDCells[offset + i];
        // Get the lenght of each interface Int|Ext
        for (w=0; w<carrays->nw_calc; w++){
            if ((carrays->idx1[w] == id2D && carrays->idx2[w] == id3D) ||
                (carrays->idx1[w] == id3D && carrays->idx2[w] == id2D)){
                ci.edgeLen[i] = carrays->length[w];
                break;
            }
        }
        // Verify if the pair is neighbor (cell_2D | cell_3D)
        if (ci.edgeLen[i] == 0.0) return 0;
        totalLen += ci.edgeLen[i];
    }

    // Number of OpenFOAM columns along the patch
    for (i=0; i<ci.OFFaces; i++){
        x = ci.OFCoord[(i*3)],
        y = ci.OFCoord[(i*3)+1];
        for (c=0; c<(int)xCol.size(); c++)
            if (fabs(xCol[c]-x) < TOL6 && fabs(yCol[c]-y) < TOL6) break;
        if (c == (int)xCol.size()){
            xCol.push_back(x);
            yCol.push_back(y);
        }
    }

    // Assuming constant mesh along the interface
    ci.faceWidth = totalLen / (double)xCol.size();

    return 1;
}

// --- Volume flux across the interface seen by Peka and OpenFOAM
EXPORT_DLL void checkInterfaceFluxes(
    t_mesh *mesh,
    t_arrays *carrays,
    t_coupInterface &ci,
    int k,
    double t,
    double dt,
    FILE *fp){
/*----------------------------*/

    int i, slot;
    int offset = mesh->coupInfo[k].offset;
    int nCells = mesh->coupInfo[k].nCells;
    double qPK = 0.0, qOF = 0.0, qOFin = 0.0;
    double a, un;

    // Peka discharge across the edges Int|Ext of the 2D coupling cells
    for (i=0; i<nCells; i++){
        slot = offset + i;
        qPK += -carrays->qnCoup[slot] * ci.edgeLen[i];
    }

    // Sent to OpenFOAM / received from OpenFOAM
    for (i=0; i<ci.OFFaces; i++){
        a  = ci.alpha3D[i];
        un = ci.velocity3D[(i*3)]*ci.nx + ci.velocity3D[(i*3)+1]*ci.ny;
        qOF += a * un * ci.dz * ci.faceWidth;

        a  = fmin(fmax(ci.alpha2D[i], 0.0), 1.0);
        un = ci.velocity2D[(i*3)]*ci.nx + ci.velocity2D[(i*3)+1]*ci.ny;
        qOFin += a * un * ci.dz * ci.faceWidth;
    }

    ci.volPK   += qPK   * dt;
    ci.volOF   += qOF   * dt;
    ci.volOFin += qOFin * dt;

    fprintf(fp, "%d,%.6lf,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
        k, t, qPK, qOF, qOFin, ci.volPK, ci.volOF, ci.volOFin);
}

#endif