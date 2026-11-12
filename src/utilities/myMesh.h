
#ifndef incl_myMesh_h
#define incl_myMesh_h

#include <string.h>
#include <vector>
#include <fstream>
#include <memory>

#include "Domain.h"
#include "BoundaryPatch.h"
#include "util.h"
#include "myMathFunction.h"
#include "petscksp.h"
#include "petscmat.h"
#include "SolverPetsc.h"
#include "TimeFunction.h"


using namespace std;



struct ElementTagsStruct {
  vector<int>  values, indices;
};

extern ElementTagsStruct ElementTags;





class myMesh
{
    //private:

    public:

        string  meshfilename;

        PetscErrorCode  errpetsc;
        PetscInt  n_mpi_procs, this_mpi_proc;
        PetscInt  ndim, numBoundaryPatches, numDomains;
        PetscInt  nElem_global, nNode_global, nElem_local, nNode_local, nNode_owned;
        PetscInt  node_start, node_end, elem_start, elem_end;

        int  bodyForceTimeFunction;
        FemModelBehaviour  modelbehaviour;
        double  thickness;
        myPoint  bodyForce;

        bool  MESH_PREPARED, BEZIER_ELEMENTS;

        vector<int>              elem_proc_id, node_proc_id, node_map_get_old, node_map_get_new;
        vector<myPoint>          NodePosOrig, NodePosNew, NodePosCur;  //!< coordinates of the nodes (or control points)
        vector<vector<int> >     elemConn;           // element-node connectivity array
        vector<vector<int> >     node_elem_conn;     // node-element connectivity array
        vector<vector<int> >     midnodeData;        // array for storing mid-node information for Bezier elements
        vector<int>              domainElemTag;
        vector<int>              nodelist_owned;     // list of nodes owned by the local processor
        vector<int>              nodelist_local;     // list of nodes for the local processor, including the ghost nodes
        vector<int>              nNode_owned_vector; // number of nodes owned by each processor
        vector<int>              elemlist_local;     // list of elements for the local processor
        vector<int>              nElem_local_vector; // number of elements owned by each processor

        vector<unique_ptr<BoundaryPatch> >     BoundaryPatches;
        vector<unique_ptr<Domain> >            Domains;
        unordered_map<string, BoundaryPatch*>  patchesByLabel;

        unique_ptr<SolverPetsc>  solverPetsc;

        vector<unique_ptr<TimeFunction> > timeFunctions;

        vector<double>  meshupdateprops;

    public:

        myMesh();

        ~myMesh();

        ///////////////////////////////////////////////////////////
        //
        // PRE-PROCESSOR PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        int getDimension()
        {  return ndim;}

        int getNumNodeLocal()
        {  return nNode_local;}

        int getNumNodeGlobal()
        {  return nNode_global;}

        int getNumElemLocal()
        {  return nElem_local;}

        int getNumElemGlobal()
        {  return nElem_global;}

        void  setModelBehaviour(FemModelBehaviour sss)
        {
          modelbehaviour = sss;
          return;
        }

        FemModelBehaviour  getModelBehaviour()
        {
          return modelbehaviour;
        }

        void  setThicnkess(double thk)
        {
          thickness = thk;
          return;
        }

        double  getThickness()
        {
          return thickness;
        }

        void  setBodyForce(myPoint& bforce)
        {
          bodyForce = bforce;
          return;
        }

        myPoint  getBodyForce()
        {
          return bodyForce;
        }

        void  setBodyForceTimeFunction(int bftf)
        {
          bodyForceTimeFunction = bftf;
          return;
        }

        int  getBodyForceTimeFunction()
        {
          return bodyForceTimeFunction;
        }

        int  readInputGMSH(string& fname);

        int  readBoundariesData(ifstream& infile, string& line);

        int  prepareInputData();

        int  partitionMesh();

        void  updateNodesAfterPartition();

        int   processForBernsteinElements();

        void  addBubbleNodes();

        void  updateNodePositions(int ndof, VectorXd& disp, VectorXd& dispCur);

        void  computeBasisFunctions1D(double uu, double *N, double *dN_dx);

        void  computeBasisFunctions2D(int deg, double* param, double *N);

        void  computeBasisFunctions2D(bool flag, int eltype, double* param, vector<int>& nodeNum, double *N, double *dN_dx, double *dN_dy, double& Jac);

        void  computeDeformationGradient2D(bool flag, vector<int>& nodeNum, double* dN_dx, double* dN_dy, double* F, double& detF);

        void  computeBasisFunctions3D(int deg, double* param, double *N);

        void  computeBasisFunctions3D(bool flag, int eltype, double* param, vector<int>& nodeNum, double *N, double *dN_dx, double *dN_dy, double* dN_dz, double& Jac);

        void  computeDeformationGradient3D(bool flag, vector<int>& nodeNum, double* dN_dx, double* dN_dy, double* dN_dz, double* F, double& detF);

        ///////////////////////////////////////////////////////////
        //
        // Mesh update/morphing algorithms
        //
        ///////////////////////////////////////////////////////////

        int  meshUpdateLaplacian2D();
        int  meshUpdateLaplacian3D();

        int  meshUpdateElastic2D();
        int  meshUpdateElastic3D();

        int  meshUpdateCircumratio2D();
        int  meshUpdateCircumratio3D();

        ///////////////////////////////////////////////////////////
        //
        // POST-PROCESSOR PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        int  plotMesh();

        int  checkBoundaryElementQuadraturePoints();

        int  plotBoundaryElements();

};






#endif






