
#ifndef incl_femCompressibleFlows_CLASS_h
#define incl_femCompressibleFlows_CLASS_h
#define EIGEN_SUPERLU_SUPPORT

#include <string.h>
#include <vector>
#include <fstream>
#include <memory>
#include "SolverPetsc.h"
#include "BoundaryPatch.h"
#include "util.h"
#include "myMathFunction.h"
#include "myMesh.h"
#include "headersVTK.h"
#include "SimulationConfig.h"
#include "TimeIntegrationSchemeData.h"


using namespace std;


enum  SCHEME_TYPE_ENUM
{
    SCHEME_TYPE_FULLY_IMPLICIT = 0,
    SCHEME_TYPE_LINEARISED     = 1,
    SCHEME_TYPE_EXTRAPOLATED   = 2,
    SCHEME_TYPE_VMS            = 11
};


class femCompressibleFlows
{
    //private:

    public:

        string    PROBLEM_TYPE, dir_name;

        SimulationConfig  config;

        shared_ptr<myMesh>  Mesh;

        std::unordered_map<std::string, BoundaryPatch*> patchesByLabel;

        std::unordered_map<std::string, int>  DofLayout;

        TimeIntegrationSchemeData  tisdata;

        PetscErrorCode  errpetsc;
        enum  SCHEME_TYPE_ENUM  SCHEME_TYPE;
        PetscInt  n_mpi_procs, this_mpi_proc;
        PetscInt  ndim, ndof, row_start, row_end, ntotdofs_local, ntotdofs_global, fileCount;

        bool      firstIteration, BEZIER_ELEMENTS;

        double    computerTimeAssembly, computerTimeSolver, computerTimePostprocess, computerTimePattern, computerTimeTimeLoop;
        double    rhsNorm, rhsNormPrev, timerVal;

        VectorXd  soln, solnPrev, solnPrev2, solnPrev3, solnCur, solnInit, solnApplied, solnPrevIter;
        VectorXd  solnDot, solnDotPrev, solnDotCur, solnExtrap;
        VectorXd  ForceVectorExternal;

        ofstream  fout_convdata;

        vector<int>              dofs_specified;      // list of specified DOFs
        vector<bool>             dofs_specified_bool; // list of specified DOFs in boolean format
        vector<vector<int> >     globalDOFnumsAll;    // list of global DOF numbers for each element
        vector<vector<int> >     forAssyVecAll;       // list of global DOF numbers for assembly for each element
        vector<double>           outputTimes;
        vector<string>           outputFiles;

        unique_ptr<SolverPetsc>  solverPetsc;


    public:

        femCompressibleFlows();

        ~femCompressibleFlows();

        ///////////////////////////////////////////////////////////
        //
        // PRE-PROCESSOR PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        int  readConfiguration(string& fname);

        int  readInputGMSH(string& fname);

        int  prepareInputData();

        ///////////////////////////////////////////////////////////
        //
        // SOLUTION PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        int  setSolver(int, int *parm = NULL, bool cIO = false);

        int  prepareMatrixPattern();

        int  deallocatePetscObjects();

        int  setBoundaryConditions();

        int  setSpecifiedDOFs();

        int  timeUpdate();

        int  updateIterStep();

        int  reset();

        int  saveSolution();

        int  addExternalForces(double loadFact);

        int  setInitialConditions();

        int  solveFullyImplicit();

        int  solveTimeStep();

        int  getVelocity(VectorXd& velocity);

        int  calcStiffnessAndResidual(int iter);

        //int  calcStiffnessAndResidual2D(int iter);
        int  calcStiffnessAndResidual2D_Viscous_Codex(int iter);
        int  calcStiffnessAndResidual2D_Viscous_AutoDiff(int iter);
        int  calcStiffnessAndResidual2D_Viscous_Exact(int iter);
        int  calcStiffnessAndResidual3D(int iter);

        ///////////////////////////////////////////////////////////
        //
        // POST-PROCESSOR PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        int  computeErrors(int);

        double  computeElementErrors(int);

        int  calcForcesOnBoundaries();

        int  printComputerTimes();

        int  postProcess();
};






#endif






