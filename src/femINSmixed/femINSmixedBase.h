
#ifndef incl_femINSmixed_CLASS_h
#define incl_femINSmixed_CLASS_h
#define EIGEN_SUPERLU_SUPPORT

#include <string.h>
#include <vector>
#include <fstream>
#include "ImmersedSolid.h"
#include "ImmersedIntegrationElement.h"
#include "FluidMaterialBase.h"
#include "Domain.h"
#include "BoundaryPatch.h"
#include "SimulationConfig.h"
#include "TimeIntegrationSchemeData.h"

#include <Eigen/SuperLUSupport>
#include <Eigen/SparseExtra>

using std::vector;
using std::cout;
using std::string;
using std::ofstream;


enum SchemeType
{
  SCHEME_TYPE_IMPLICIT = 0, SCHEME_TYPE_SEMIIMPLICIT = 1, SCHEME_TYPE_PROJECTION = 2, SCHEME_TYPE_EXPLICIT = 3
};


class femINSmixedBase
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
        int  ndim, ndof, fileCount;
        int  n_mpi_procs, this_mpi_proc;
        int  row_start, row_end, ntotdofs_local, ntotdofs_global;

        int  veloDOF, presDOF, lambdaDOF, dispDOF, solidDOF, totalDOF;
        int  nNode_Velo, nNode_Pres, npElemVelo, npElemPres;
        int  SCHEME_TYPE;

        bool firstIteration, GRID_CHANGED, IB_MOVED, USER_CFL, BEZIER_ELEMENTS;

        double  timeNow, spectralRadius, am, gamm1, gamm2, CFL, dt, amDgammaDt, dtCrit;
        double  elemData[50], timeData[50], stabilisationFactors[10];

        double    computerTimeAssembly, computerTimeSolver, computerTimePostprocess, computerTimePattern, computerTimeTimeLoop;
        double    rhsNorm, rhsNormPrev, timerVal;

        VectorXd  reacVec;

        vector<int>              dofs_specified_velo, dofs_specified_pres, assyForSolnPres;
        vector<bool>             dofs_specified_velo_bool, dofs_specified_pres_bool;
        vector<int>              pressure_nodes, pressure_nodes_map;
        vector<vector<int> >     forAssyVecVeloAll, globalDOFnumsAll, forAssyVecPresAll, nodeNumsPresAll;

        string  ELEMENT_TYPE;
        string  inputfilename, restartfilename;

        unique_ptr<SolverEigen>  solverEigen;
        unique_ptr<SolverPetsc>  solverPetsc;
        unique_ptr<SolverPetsc>  solverPetscProjSchemeStep1, solverPetscProjSchemeStep2, solverPetscProjSchemeStep3, solverPetscProjSchemeStep4;

        vector<vector<int> >     midNodeData;               //!< data for processing the middle nodes
        vector<vector<double> >  immersed_node_coords;      //!< coordinates of the nodes of immersed boundary
        vector<vector<double> >  DirichletBCsVelo;          //!< Dirichlet BCs for velocity
        vector<vector<double> >  DirichletBCsPres;          //!< Dirichlet BCs for pressure
        vector<vector<double> >  NeumannBCs;                //!< Neumann BCs
        vector<vector<double> >  OutputData;                //!< data for output
        vector<vector<double> >  nodeForcesData;
        vector<vector<double> >  ElemFaceLoadData;
        vector<vector<double> >  fluidProps;

        vector<FluidMaterialBase*>  FluidMatlDataList;

        vector<unique_ptr<ImmersedSolid> >   ImmersedBodyObjects;

        VectorXd  soln, solnInit, ForceVectorExternal;
        VectorXd  totalForce, totalMoment, centroid;
        VectorXd  force, forceCur, forcePrev, forcePrev2;
        VectorXd  pres, presCur, presPrev, presPrev2, presPrev3, presIncr;
        VectorXd  phi, presDot, presDotPrev, presDotCur, presDiff;
        VectorXd  velo, veloCur, veloDiff, veloPrev, veloPrev2, veloPrev3, veloIncr, veloMid1, veloMid2;
        VectorXd  veloDot, veloDotPrev, veloDotCur;
        VectorXd  veloApplied, presApplied;
        VectorXd  globalMassVelo, globalMassPres;
        VectorXd  rhsVecVelo, rhsVecPres, rhsVec;
        VectorXd  lambdas, lambdasPrev, lambdasCur, lambdasIncr;

        VectorXd  rhsVecVeloTemp, rhsVecPresTemp;

    public:

        femINSmixedBase();

        virtual ~femINSmixedBase();

        ///////////////////////////////////////////////////////////
        //
        // DATA related member functions
        //
        ///////////////////////////////////////////////////////////

        int  readConfiguration(string& fname);

        int  readInputGMSH(string& fname);

        int  readImmersedSolids(string& fname);

        ///////////////////////////////////////////////////////////
        //
        // PRE-PROCESSOR PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        int  setSpecifiedDOFs_Velocity();

        int  setSpecifiedDOFs_Pressure();

        int  setBoundaryConditions();

        int  addBoundaryConditions();

        int  prepareInputData();

        int  preparePressureSpaces();

        int  processDataForBernesteinElements();

        int  prepareImmersedSolids();

        int  printInfo();

        int  addTractions();

        int  writeNodalData();

        int  writeReadResult(int, string&);

        int  findElementNumber(myPoint& pt);

        ///////////////////////////////////////////////////////////
        //
        // SOLUTION PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        virtual  int   setSolver() = 0;

        int   prepareMatrixPattern();

        int   applyInterfaceTerms2D();

        int   applyInterfaceTerms3D();

        int   applyInterfaceTerms2D_Penalty();

        int  timeUpdate();

        //int  updateIterStep();

        //int  reset();

        //int  saveSolution();

        int  addExternalForces();

        int  computeElementErrors(int);

        int  setInitialConditions();

        virtual  int  solve() = 0;

        virtual  int  solveStep() = 0;

        int  updateImmersedSolid();

        int  updateImmersedSolid(int id, int ndof, VectorXd&, VectorXd&);

        int  mapLagrangeMultipliesToSolid(int ndof_solid, VectorXd& forceVec);

        ///////////////////////////////////////////////////////////
        //
        // POST-PROCESSOR PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        int  postProcess();
        int  postProcessPressure();
        int  postProcessVelocity();

        int  writeReadResult(int index, string& filename, int stride);

        int  writeOutputDataPatches();

        int  calculateForces();

        virtual  int  deallocatePetscObjects() = 0;

        int  printComputerTimes();
};






#endif






