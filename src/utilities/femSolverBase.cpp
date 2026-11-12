
#include "femSolverBase.h"
#include "MyTime.h"
#include <algorithm>
#include "myIDmaps.h"
#include <boost/algorithm/string.hpp>
#include <unordered_map>

extern MyTime           myTime;
extern bool  debug;


using namespace std;



femSolverBase::femSolverBase()
{
    if(debug) cout << " femSolverBase::femSolverBase() ... constructor " << endl;

    MPI_Comm_size(MPI_COMM_WORLD, &n_mpi_procs);
    MPI_Comm_rank(MPI_COMM_WORLD, &this_mpi_proc);

    ndof = 0;
    ntotdofs_local = ntotdofs_global = 0;

    bodyForceTimeFunction = -1;
    bodyForce.resize(3);

    td.resize(100);

    stabilisationFactors[0] = 1.0; //SUPG
    stabilisationFactors[1] = 1.0; //PSPG
    stabilisationFactors[2] = 0.0; //LSIC

    if(debug) cout << " femSolverBase::femSolverBase() ... constructor " << endl;
}



femSolverBase::~femSolverBase()
{

}




void femSolverBase::initialise(int nNode)
{
    int ind = nNode*ndof;

    soln.resize(ind);
    soln.setZero();

    solnInit  = soln;
    solnPrev  = soln;
    solnPrev2 = soln;
    solnPrev3 = soln;
    solnPrev4 = soln;
    solnCur   = soln;

    solnDot     = soln;
    solnDotPrev = soln;
    solnDotCur  = soln;
    solnApplied = soln;
    solnPrevIter = soln;

    return;
}




void femSolverBase::updateIterStep()
{
    solnDot    = td[9]*soln + td[10]*solnPrev + td[11]*solnPrev2 + td[12]*solnPrev3 + td[13]*solnPrev4 + td[15]*solnDotPrev ;

    solnCur    = td[2]*soln    + (1.0-td[2])*solnPrev;
    solnDotCur = td[1]*solnDot + (1.0-td[1])*solnDotPrev;
}


int  femSolverBase::reset()
{
    soln      = solnPrev;
    solnPrev  = solnPrev2;
    solnPrev2 = solnPrev3;
    solnPrev3 = solnPrev4;

    solnDot   = solnDotPrev;

    return 0;
}





int  femSolverBase::saveSolution()
{
    solnPrev4  = solnPrev3;
    solnPrev3  = solnPrev2;
    solnPrev2  = solnPrev;
    solnPrev   = soln;

    solnDotPrev  = solnDot;

    return 0;
}



int femSolverBase::setSpecifiedDOFs(const shared_ptr<myMesh>& Mesh)
{
    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femSolverBase::setSpecifiedDOFs() ... STARTED \n");
/*
    int  ii, nn, dof;

    dofs_specified.clear();
    dofs_specified_bool.resize(ntotdofs_global, false);

    // set specified DOFs
    for(auto&  bc : boundaryConitions)
    {
        PetscPrintf(MPI_COMM_WORLD, " Patch                 = %20s \n", bc->label.c_str());
        PetscPrintf(MPI_COMM_WORLD, " BCType                = %20s \n", bc->BCType.c_str());
        PetscPrintf(MPI_COMM_WORLD, " dof_specified_string  = %20s \n", bc->dof_specified_string.c_str());
        PetscPrintf(MPI_COMM_WORLD, " dof_specified_int     = %5d  \n", bc->dof_specified_int);
        PetscPrintf(MPI_COMM_WORLD, " expression            = %20s \n", bc->expression.c_str());
        PetscPrintf(MPI_COMM_WORLD, " timeFunctionNum       = %5d  \n", bc->timeFunctionNum);
        PetscPrintf(MPI_COMM_WORLD, "\n\n\n\n");

        // nodeNums contains new node numbers which are used for the solution
        // NodePosOrig contains coordinates of nodes with numbers before domain decompositions

        const auto it = Mesh->patchesByLabel.find(bc->label);
        if(it == Mesh->patchesByLabel.end())
          throw std::runtime_error("Boundary patch not found : " + bc->label);

        const auto& nodeNums = it->second->nodeNums;
        
        //printVector(nodeNums);

        if(bc->BCType == "specified")
        {
            dof = bc->dof_specified_int;

            for(ii=0; ii<nodeNums.size(); ++ii)
            {
                nn = nodeNums[ii];

                dofs_specified.push_back(nn*ndof+dof);
                dofs_specified_bool[nn*ndof+dof] = true;
            }
        }
        else if(bc->BCType == "wall")
        {
            for(ii=0; ii<nodeNums.size(); ++ii)
            {
              for(dof=0; dof<ndim; ++dof)
              {
                nn = nodeNums[ii];

                dofs_specified.push_back(nn*ndof+dof);
                dofs_specified_bool[nn*ndof+dof] = true;
              }
            }
        }
        else
        {
            throw runtime_error("Patch type not available in femSolverBase::setSpecifiedDOFs");
        }
    }
    findUnique(dofs_specified);
    //printVector(dofs_specified);
*/
    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femSolverBase::setSpecifiedDOFs() ... ENDED \n");

    return 0;
}





int femSolverBase::setBoundaryConditions(const shared_ptr<myMesh>& Mesh, vector<unique_ptr<TimeFunction> >&  timeFunctions)
{
    PetscPrintf(MPI_COMM_WORLD, "femSolverBase::setBoundaryConditions() for %s ... STARTED \n", name.c_str());
/*
    int  i, nn, dof, index=-1;
    double xc, yc, zc, value, timeFactor;

    solnApplied.setZero();

    // set boundary conditions
    for(auto&  bc : boundaryConitions)
    {
        if(debug)
        {
          PetscPrintf(MPI_COMM_WORLD, " Patch                 = %20s \n", bc->label.c_str());
          PetscPrintf(MPI_COMM_WORLD, " BCType                = %20s \n", bc->BCType.c_str());
          PetscPrintf(MPI_COMM_WORLD, " dof_specified_string  = %20s \n", bc->dof_specified_string.c_str());
          PetscPrintf(MPI_COMM_WORLD, " dof_specified_int     = %5d  \n", bc->dof_specified_int);
          PetscPrintf(MPI_COMM_WORLD, " expression            = %20s \n", bc->expression.c_str());
          PetscPrintf(MPI_COMM_WORLD, " timeFunctionNum       = %5d  \n", bc->timeFunctionNum);
          PetscPrintf(MPI_COMM_WORLD, "\n\n\n\n");
        }

        const auto it = Mesh->patchesByLabel.find(bc->label);
        if(it == Mesh->patchesByLabel.end())
          throw std::runtime_error("Boundary patch not found : " + bc->label);

        const auto& nodeNums = it->second->nodeNums;
        //printVector(nodeNums);

        if(bc->BCType == "specified")
        {
            myMathFunction  mathfun;
            mathfun.initialise(bc->expression);

            if(bc->timeFunctionNum == -1)
              timeFactor = 1.0;
            else
              timeFactor = timeFunctions[bc->timeFunctionNum]->getValue();

            PetscPrintf(MPI_COMM_WORLD, " bc->label = %10s ...  bc->timeFunctionNum = %d ... time Factor = %12.6f \n", bc->label.c_str(), bc->timeFunctionNum,  timeFactor);

            dof = bc->dof_specified_int;

            for(i=0; i<nodeNums.size(); ++i)
            {
                nn = nodeNums[i];

                xc = Mesh->NodePosOrig[nn][0];
                yc = Mesh->NodePosOrig[nn][1];
                zc = Mesh->NodePosOrig[nn][2];

                value = mathfun.getValue(xc, yc, zc, myTime.cur) * timeFactor;

                //cout << xc << '\t' << yc << '\t' << zc << '\t' << timeFactor << '\t' << value << endl;

                solnApplied[nodeNums[i]*ndof+dof] = value;
            }
        }
        else if(bc->BCType == "wall")
        {
            for(i=0; i<nodeNums.size(); ++i)
            {
              for(dof=0; dof<Mesh->getDimension(); ++dof)
              {
                solnApplied[nodeNums[i]*ndof+dof] = 0.0;
              }
            }
        }
        else
        {
            throw runtime_error("Patch type not available in femSolverBase::setBoundaryConditions");
        }
    }

    for(int ii=0; ii<dofs_specified.size(); ii++)
      solnApplied[dofs_specified[ii]] -= soln[dofs_specified[ii]];
*/
    //printVector(solnApplied);
    PetscPrintf(MPI_COMM_WORLD, "femSolverBase::setBoundaryConditions() for %s ... ENDED \n", name.c_str());

    return 0;
}





int femSolverBase::setInitialConditions(const shared_ptr<myMesh>& Mesh, vector<unique_ptr<TimeFunction> >&  timeFunctions)
{
    PetscPrintf(MPI_COMM_WORLD, "femSolverBase::setInitialConditions() for %s ... STARTED \n", name.c_str());

    double  xx=0.0, yy=0.0, zz=0.0;

    solnPrev.setZero();
    for(int ii=0; ii<Mesh->getNumNodeGlobal(); ++ii)
    {
        xx = Mesh->NodePosOrig[ii][0];
        yy = Mesh->NodePosOrig[ii][1];
        zz = Mesh->NodePosOrig[ii][2];

        for(int dof=0; dof<ndof; ++dof)
        {
            //solnPrev(Mesh->node_map_get_new[ii]*ndof + dof) = initialConitions[dof].getValue(xx, yy, zz, 0.0);
            solnPrev(ii*ndof + dof) = initialConitions[dof].getValue(xx, yy, zz, 0.0);
        }
    }

    // add boundary Conditions
    setBoundaryConditions(Mesh, timeFunctions);

    int ii, jj;
    for(ii=0; ii<dofs_specified.size(); ++ii)
    {
        jj = dofs_specified[ii];

        solnPrev[jj]  = solnApplied[jj];
    }

    soln = solnPrev;

    PetscPrintf(MPI_COMM_WORLD, "femSolverBase::setInitialConditions() for %s ... ENDED \n", name.c_str());

    return 0;
}








void  femSolverBase::addDirichletBCs(bool firstIteration)
{
    //PetscPrintf(MPI_COMM_WORLD, "\n Adding boundary conditions \n");

    // set Ditichlet BCs
    // set diagonal entries as 1.0 for the specified DOFs
    // replace the RHS with the value of the specified DOF
    double  value = 1.0;
    int ii, row;
    for(ii=0; ii<dofs_specified.size(); ii++)
    {
        row = dofs_specified[ii];
        if( row >= row_start && row <= row_end )
        {
            MatSetValue(solverPetsc->mtx, row, row, value, ADD_VALUES);

            if(firstIteration)
                VecSetValue(solverPetsc->rhsVec, row, solnApplied[row], ADD_VALUES);
        }
    }

    MPI_Barrier(MPI_COMM_WORLD);

}



int  femSolverBase::solve()
{
    //PetscPrintf(MPI_COMM_WORLD, "Assembly done. Solving the matrix system. \n");

    PetscScalar *arrayTempSoln;
    Vec            vecseq;
    VecScatter     ctx;

    VecScatterCreateToAll(solverPetsc->solnVec, &ctx, &vecseq);

    double timerVal = MPI_Wtime();
    if( solverPetsc->factoriseAndSolve() )
    {
        PetscPrintf(MPI_COMM_WORLD, " PETSc solver not converged. \n\n");
        return -1;
    }
    timerVal = MPI_Wtime() - timerVal;

    //computerTimeSolver += timerVal;
    //PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for PETSc solver = %f seconds \n\n", timerVal );

    /////////////////////////////////////////////////////////////////////////////
    // get the solution vector onto all the processors
    /////////////////////////////////////////////////////////////////////////////

    VecScatterBegin(ctx, solverPetsc->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(ctx,   solverPetsc->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);

    VecGetArray(vecseq, &arrayTempSoln);

    // update solution vector
    for(int ii=0; ii<ntotdofs_global; ii++)
    {
        soln[ii]   +=  arrayTempSoln[ii];
    }

    VecRestoreArray(vecseq, &arrayTempSoln);

    VecScatterDestroy(&ctx);
    VecDestroy(&vecseq);

    return 0;
}








