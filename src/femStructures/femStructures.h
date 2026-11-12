
#ifndef incl_femStructures_CLASS_h
#define incl_femStructures_CLASS_h
#define EIGEN_SUPERLU_SUPPORT

#include <vector>
#include <string>
#include <memory>
#include "SolverPetsc.h"
#include "BoundaryPatch.h"
#include "util.h"
#include "myMathFunction.h"
#include "myMesh.h"
#include "headersVTK.h"
#include "SimulationConfig.h"
#include "TimeIntegrationSchemeData.h"
#include <Eigen/SuperLUSupport>


using namespace std;


enum  SOLVER_TYPE_SOLIDS_ENUM
{
    SOLVER_TYPE_SOLIDS_IMPLICIT = 0,
    SOLVER_TYPE_SOLIDS_ARCLENGH = 1,
    SOLVER_TYPE_SOLIDS_EXPLICIT = 2
};


struct NodalForces
{
    int   timeFunction = -1;     // time function number

    // node_id, dof, value
    std::vector<std::tuple<int, int, double> >  data;
};




struct ElementTypeData
{
    int                  id = -1;
    int                  elemTypeNameNum = -1;
    std::string          behaviour2D = "";
    std::string          elemTypeName;
    double               thickness = 1.0;
    std::vector<double>  elemData;

};



class femStructures
{
    //private:

    public:

        string    PROBLEM_TYPE, dir_name;

        SimulationConfig  config;

        shared_ptr<myMesh>  mesh;
        shared_ptr<myMesh>  mesh_contacts;

        std::unordered_map<std::string, BoundaryPatch*> patchesByLabel;

        TimeIntegrationSchemeData  tisdata;

        PetscErrorCode  errpetsc;
        enum  SOLVER_TYPE_SOLIDS_ENUM  SOLVER_TYPE;
        PetscInt  n_mpi_procs, this_mpi_proc;
        PetscInt  ndim, ndof, row_start, row_end, ntotdofs, fileCount;

        bool      firstIteration, BEZIER_ELEMENTS;

        double    computerTimeAssembly, computerTimeSolver, computerTimePostprocess, computerTimePattern, computerTimeTimeLoop;
        double    rhsNorm, rhsNormPrev, timerVal;

        VectorXd  disp, dispPrev, dispPrev2, dispPrev3, dispCur, dispInit, dispApplied, dispIncr;
        VectorXd  dispDot, dispDotPrev, dispDotCur, dispDotInit;
        VectorXd  velo, veloPrev, veloPrev2, veloCur, veloInit;
        VectorXd  acce, accePrev, accePrev2, acceCur, acceInit;
        VectorXd  Fglobal, forceVectorExternal;

        ofstream  fout_convdata;

        vector<int>              dofs_specified;      // list of specified DOFs
        vector<bool>             dofs_specified_bool; // list of specified DOFs in boolean format
        vector<vector<int> >     globalDOFnumsAll;    // list of global DOF numbers for each element
        vector<vector<int> >     forAssyVecAll;       // list of global DOF numbers for assembly for each element
        vector<double>           outputTimes;
        vector<string>           outputFiles;

        //vector<MaterialBase>    MatlDataList;
        vector<ElementTypeData>   ElementTypeDataList;
        std::unordered_map<int, ElementTypeData> elementTypeMap;
        vector<NodalForces>       nodalForceGroups;

        //unique_ptr<SolverPetsc>  solverPetsc;
        SuperLU<SparseMatrixXd> solver;

        SparseMatrixXd  Kglobal;


    public:

        femStructures();

        ~femStructures();

        ///////////////////////////////////////////////////////////
        //
        // PRE-PROCESSOR PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        int  readConfiguration(string& fname);

        int  readInputGMSH(string& fname);

        int  readElementProps(const YAML::Node& root);

        int  readMaterialProps(const YAML::Node& root);

        int  readNodalForces(const YAML::Node& root);

        int  prepareInputData();

        ///////////////////////////////////////////////////////////
        //
        // SOLUTION PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        int  setSolver();

        int  prepareMatrixPattern();

        int  deallocatePetscObjects();

        int  setBoundaryConditions();

        int  setSpecifiedDOFs();

        int  setTimeParam();

        int  timeUpdate();

        int  updateIterStep();

        int  reset();

        int  saveSolution();

        int  addExternalForces(double loadFact);

        int  setInitialConditions();

        int  solve();

        int  solveImplicitNewton();

        int  solveArcLength();

        int  solveExplicit();

        //int  solveTimeStep();

        int  getVelocity(VectorXd& velocity);

        int  calcMassMatrix();

        int  calcStiffnessAndResidual();

        int  calcResidual();

        ///////////////////////////////////////////////////////////
        //
        // POST-PROCESSOR PHASE member functions
        //
        ///////////////////////////////////////////////////////////

        int  writeOutputData();

        int  printComputerTimes();

        int  postProcess();
};






#endif






