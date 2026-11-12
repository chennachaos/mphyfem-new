#ifndef incl_femSolverBase_h
#define incl_femSolverBase_h


#include "util.h"
#include "myMesh.h"
#include "headersVTK.h"
#include "Domain.h"
#include "BoundaryPatch.h"
#include "TractionCondition.h"
#include "TimeFunction.h"




class femSolverBase
{
    public:

        string    name, timeIntegrationScheme;
        double    rhsNorm, rhsNormPrev, spectralRadius;
        double    fluidProperties[20], stabilisationFactors[10];

        bool      firstIteration, convergedFlag, convergedFlagPrev;

        int       n_mpi_procs, this_mpi_proc;
        int       ndim, ndof, ntotdofs_global, bodyForceTimeFunction;
        int       row_start, row_end, ntotdofs_local;

        vector<int>              assyForSoln, dofs_specified;
        vector<vector<int> >     forAssyVecAll, globalDOFnumsAll;
        vector<bool>             dofs_specified_bool;

        VectorXd  td, soln, solnPrev, solnPrev2, solnPrev3, solnPrev4, solnCur, solnInit, solnApplied;
        VectorXd  solnDot, solnDotPrev, solnDotCur, solnExtrap, solnPrevIter, solnError;

        unique_ptr<SolverPetsc>  solverPetsc;

        vector<myMathFunction>   bodyForce, initialConitions;
        //vector<unique_ptr<BoundaryCondition> >   boundaryConitions;
        //vector<unique_ptr<TractionCondition> >   tractionConitions;


        femSolverBase();

        virtual ~femSolverBase();

        void initialise(int nNode);

        void updateIterStep();

        int  reset();

        int  saveSolution();

        int  setSpecifiedDOFs(const shared_ptr<myMesh>& Mesh);

        void  addDirichletBCs(bool firstIteration);

        int  setBoundaryConditions(const shared_ptr<myMesh>& Mesh, vector<unique_ptr<TimeFunction> >&  timeFunctions);

        int  setInitialConditions(const shared_ptr<myMesh>& Mesh, vector<unique_ptr<TimeFunction> >&  timeFunctions);

        int  solve();

};





#endif






