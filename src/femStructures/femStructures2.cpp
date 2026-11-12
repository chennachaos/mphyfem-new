#include "femStructures.h"
#include <chrono>
#include "util.h"
#include "MyTime.h"
#include "element_routines.h"

extern  MyTime  myTime;
extern  bool    debug;

using namespace std;



int femStructures::setSolver()
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n     femStructures::setSolver()  .... STARTED ...\n\n");

    Eigen::setNbThreads(0);

    //solverPetsc = make_unique<SolverPetsc>();

    computerTimePattern = MPI_Wtime();
    prepareMatrixPattern();
    computerTimePattern = MPI_Wtime() - computerTimePattern;

    PetscPrintf(MPI_COMM_WORLD, "\n\n     femStructures::setSolver()  .... ENDED ...\n\n");

    return 0;
}




int femStructures::prepareMatrixPattern()
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n     femStructures::prepareMatrixPattern()  .... STARTED ...\n\n");

    ntotdofs = mesh->nNode_global*ndof;

    PetscPrintf(MPI_COMM_WORLD, "\n\n ntotdofs = %d \n\n", ntotdofs);

    // process the specified Dirichlet BCs
    setSpecifiedDOFs();

    /*
    prepareMatrixPatternGeneral(string("femStructures"), mesh, ndof,
                         dofs_specified_bool, globalDOFnumsAll, forAssyVecAll,
                         row_start, row_end, ntotdofs,
                         solverPetsc);
    */


    globalDOFnumsAll.resize(mesh->getNumElemLocal());
    forAssyVecAll.resize(mesh->getNumElemLocal());


    // entries corresponding to fixed DOFs in forAssyVecAll array are set to -1.
    // these entries will be skipped during local-to-global assembly of element
    // stiffness matrices and vectors
    //
    // TODO : generalise calculation of ndofElem
    int  nNode, ndofElem, ind1, ind2;
    vector<int>  vecTemp;

    int  ee, ii, jj, dof, nsize, row, col;
    for(ee=0; ee<mesh->getNumElemLocal(); ee++)
    {
      const auto& nodeNums = mesh->elemConn[ee];

      nNode    = nodeNums.size();
      ndofElem = nNode * ndof;

      vecTemp.resize(ndofElem);

      for(ii=0; ii<nNode; ii++)
      {
        ind1 = ndof*ii;
        ind2 = ndof*nodeNums[ii];

        for(dof=0; dof<ndof; dof++)
          vecTemp[ind1+dof] = ind2+dof;
      }

      globalDOFnumsAll[ee] = vecTemp;
      forAssyVecAll[ee] = vecTemp;

      for(ii=0; ii<ndofElem; ii++)
      {
        dof = vecTemp[ii];
        if(dofs_specified_bool[dof])
          forAssyVecAll[ee][ii] = -1;
      }
      //printVector(forAssyVecAll[ee]);
    }


    vector<vector<int> >  forAssyMat(ntotdofs);
    vector<int>  forAssy;

    for(ee=0; ee<mesh->getNumElemLocal(); ee++)
    {
      const auto& forAssy = globalDOFnumsAll[ee];
      nsize = forAssy.size();

      for(ii=0; ii<nsize; ii++)
      {
        row = forAssy[ii];
        for(jj=0; jj<nsize; jj++)
        {
          forAssyMat[row].push_back( forAssy[jj] );
        }
      }
    }

    // Loop over forAssyMat and find unique values in each row
    // We also create an array of unique values in each row.
    // This is going to be number of non-zeros in each row for the sparse matrix.
    //
    vector<int>  nnzVec(ntotdofs);

    for(ii=0; ii<ntotdofs; ii++)
    {
      findUnique(forAssyMat[ii]);

      //printVector(forAssyMat[ii]);

      nnzVec[ii] = forAssyMat[ii].size();
    }

    cout << " Preparing matrix pattern " << endl;

    Kglobal.resize(ntotdofs, ntotdofs);
    Kglobal.reserve(nnzVec); // reserve memory based on number of non-zeros in each row

    for(ii=0; ii<forAssyMat.size(); ii++)
    {
      for(jj=0; jj<forAssyMat[ii].size(); jj++)
      {
        // coeffRef() checks if the entry exists and inserts if it does not
        Kglobal.coeffRef(ii, forAssyMat[ii][jj]) = 0.0;
      }
    }

    // makeCompressed() releases any unused memory and readies the matrix for further use
    Kglobal.makeCompressed();


    PetscPrintf(MPI_COMM_WORLD, "\n\n     femStructures::prepareMatrixPattern()  .... ENDED ...\n\n");

    return 0;
}



int  femStructures::solve()
{
  if(SOLVER_TYPE == SOLVER_TYPE_SOLIDS_IMPLICIT)
    return solveImplicitNewton();
  else if(SOLVER_TYPE == SOLVER_TYPE_SOLIDS_ARCLENGH)
    return  solveArcLength();
  else if(SOLVER_TYPE == SOLVER_TYPE_SOLIDS_EXPLICIT)
    return  solveExplicit();

  return 0;
}



int  femStructures::solveArcLength()
{
  return 0;
}



int  femStructures::solveImplicitNewton()
{
    PetscPrintf(MPI_COMM_WORLD, " Solving with Newton (Implicit) Solver \n\n\n");

    int  stepsCompleted=1, ii, jj, row, iter, iterPrevStep;

    Fglobal.resize(ntotdofs);

    setInitialConditions();
    //saveSolution();
    postProcess();
    //writeOutputData();

    bool  convergedFlagPrev = false, convergedFlag = false;
    computerTimeTimeLoop = MPI_Wtime();

    //Time loop
    while( (myTime.cur <= (config.solverparams.timeFinal-EPSILON)) && (stepsCompleted <= config.solverparams.stepsMax) )
    {
        // do a time update: reset variables and flags, and prediction step of fields
        timeUpdate();

        PetscPrintf(MPI_COMM_WORLD, " ==================================================================== \n");
        PetscPrintf(MPI_COMM_WORLD, " Time step number     =  %d  \n", stepsCompleted);
        PetscPrintf(MPI_COMM_WORLD, " Time step size       =  %f  \n", myTime.dt);
        PetscPrintf(MPI_COMM_WORLD, " Current time         =  %f  \n", myTime.cur);
        PetscPrintf(MPI_COMM_WORLD, " ==================================================================== \n");

        setBoundaryConditions();

        convergedFlagPrev = convergedFlag;
        convergedFlag = false;

        rhsNormPrev = rhsNorm = -1.0;


        MPI_Barrier(MPI_COMM_WORLD);

        PetscPrintf(MPI_COMM_WORLD, " Iteration loop \n");
        for(iter=1; iter<=config.solverparams.iterationsMax; iter++)
        {
            firstIteration = (iter == 1);

            // Compute the velocity and acceleration and the respective values at n+af, n+am
            updateIterStep();

            timerVal = MPI_Wtime();

            calcStiffnessAndResidual();

            timerVal = MPI_Wtime() - timerVal;
            computerTimeAssembly += timerVal;
            //PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for matrix assembly = %f seconds \n\n", timerVal );
            //MPI_Barrier(MPI_COMM_WORLD);

            if(debug)  PetscPrintf(MPI_COMM_WORLD, "\n Adding boundary conditions \n");

            // Add specified nodal forces
            for (const auto& group : nodalForceGroups)
            {
                int timeFunction = group.timeFunction;
                //cout << "timeFunction = " << timeFunction << endl;

                double  factor = 1.0;
                if(timeFunction != -1) factor = config.timeFunctions[timeFunction]->getValue();
            
                for(const auto& [nodeId, dof, value] : group.data)
                {
                    Fglobal[nodeId*ndof + dof] += value * factor;
                }
            }

            // set Ditichlet BCs
            // set diagonal entries as 1.0 for the specified DOFs
            // replace the RHS with the value of the specified DOF
            double  value = 1.0;
            for(int ii=0; ii<dofs_specified.size(); ii++)
            {
                row = dofs_specified[ii];

                Kglobal.coeffRef(row, row) = 1.0;

                if(firstIteration)
                  Fglobal[row] = dispApplied[row];
                else
                  Fglobal[row] = 0.0;
            }

            rhsNormPrev = rhsNorm;

            //printVector(Fglobal);

            rhsNorm = Fglobal.norm();

            PetscPrintf(MPI_COMM_WORLD, " Iteration = %d  \t RHS norm = %E \n", iter, rhsNorm);

            if(std::isnan(rhsNorm) || std::isinf(rhsNorm))
            {
                convergedFlag = false;
                throw runtime_error("NAN/INF found in RHS in femStructures::solveFullyImplicit() ...");
            }

            if(rhsNorm < config.solverparams.abs_tol)
            {
                PetscPrintf(MPI_COMM_WORLD, " Solution converged below the specified tolerance. \n\n");
                convergedFlag = true;
                break;
            }
            else
            {
                if(debug) PetscPrintf(MPI_COMM_WORLD, "Assembly done. Solving the matrix system. \n");

                timerVal = MPI_Wtime();

                solver.compute(Kglobal);

                dispIncr = solver.solve(Fglobal);
                //printVector(dispIncr);

                //cout << " Solver info   = " << solver.info() << endl;

                //if( ->factoriseAndSolve() )
                //{
                  //PetscPrintf(MPI_COMM_WORLD, " PETSc solver not converged. \n\n");
                  //return -1;
                //}
                timerVal = MPI_Wtime() - timerVal;
                computerTimeSolver += timerVal;
                if(debug) PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for PETSc solver = %f seconds \n\n", timerVal );

                // update solution vector
                disp += dispIncr;
            }
        } //Iteration Loop


        // if the residual is converged, then save the DOFs vectors
        if( convergedFlag )
        {
            PetscPrintf(MPI_COMM_WORLD, " Postprocessing... \n\n");

            timerVal = MPI_Wtime();

            if( stepsCompleted%config.solverparams.outputFrequency == 0 )
              postProcess();

            //writeOutputData();

            computerTimePostprocess += (MPI_Wtime() - timerVal);

            saveSolution();

            if(iterPrevStep == 1 && iter ==1)
            {
              PetscPrintf(MPI_COMM_WORLD, "\n\n ------------------------------- \n");
              PetscPrintf(MPI_COMM_WORLD, "\n\n Load steps converged ... \n");
              PetscPrintf(MPI_COMM_WORLD, " Algorithm terminated ... \n\n");
              PetscPrintf(MPI_COMM_WORLD, "\n ------------------------------- \n");

              break;
            }

            iterPrevStep = iter;

            myTime.stck();

            stepsCompleted++;
        }
        else
        {
            myTime.cut();

            reset();
        }

    } //Time loop


    computerTimeTimeLoop = MPI_Wtime() - computerTimeTimeLoop;

    PetscPrintf(MPI_COMM_WORLD, "\n\n Simulation reached the specified final time or maximum steps specified ... \n\n\n");

    return 0;
}





int femStructures::calcStiffnessAndResidual()
{
    int ii, jj, nsize, row, col;
  
    if(debug) cout << "\n\n Zeroing matrix entries \n\n" << endl;
    Kglobal *= 0.0;
    Fglobal.setZero();

    MatrixXdRM  Klocal;
    VectorXd    Flocal;

    // loop over elements
    for(int ee=0; ee<mesh->getNumElemLocal(); ee++)
    {
        calculate_stiffness_residual_beam_2D_2noded(ElementTypeDataList[0].elemData,
                                                    mesh->elemConn[ee],
                                                    mesh->NodePosOrig,
                                                    tisdata,
                                                    disp,
                                                    dispCur,
                                                    velo,
                                                    veloCur,
                                                    acce,
                                                    acceCur,
                                                    Klocal,
                                                    Flocal);

        //printMatrix(Klocal);
        //printVector(Flocal);

        const auto& forAssy = forAssyVecAll[ee];
        nsize = forAssy.size();
        //printVector(forAssy);

        // Assemble element Klocal and Flocal to global quantities
        for(ii=0; ii<nsize; ii++)
        {
            row = forAssy[ii];
        
            if(row != -1) // We do not assemble the entries corresponding to the specified DOFs
            {
                Fglobal(row) += Flocal(ii);
        
                for(jj=0; jj<nsize; jj++)
                {
                    col = forAssy[jj];
        
                    if(col != -1) // We do not assemble the entries corresponding to the specified DOFs
                      Kglobal.coeffRef(row, col) += Klocal(ii,jj);
                }
            }
        }
    }

    return 0;
}





int femStructures::calcResidual()
{
    int ii, jj, nsize, row, col;
  
    if(debug) cout << "\n\n Zeroing matrix entries \n\n" << endl;

    Fglobal.setZero();

    VectorXd    Flocal;

    // loop over elements
    for(int ee=0; ee<mesh->getNumElemLocal(); ee++)
    {
        calculate_residual_beam_2D_2noded(ElementTypeDataList[0].elemData,
                                          mesh->elemConn[ee],
                                          mesh->NodePosOrig,
                                          tisdata,
                                          dispPrev,
                                          veloPrev,
                                          accePrev,
                                          Flocal);

        //printVector(Flocal);

        const auto& forAssy = forAssyVecAll[ee];
        nsize = forAssy.size();
        //printVector(forAssy);

        // Assemble element Klocal and Flocal to global quantities
        for(ii=0; ii<nsize; ii++)
        {
            row = forAssy[ii];

            if(row != -1) // We do not assemble the entries corresponding to the specified DOFs
            {
                Fglobal(row) += Flocal(ii);
            }
        }
    }

    return 0;
}


int  femStructures::calcMassMatrix()
{
    bool lumped_flag = false;
    //lumped_flag = true;

    MatrixXdRM  Mlocal;

    // We use Kglobal for the explicit scheme as well.
    // This avoids storing multiple global matrices and preparing their patterns.
    Kglobal *= 0.0;

    // loop over elements
    for(int ee=0; ee<mesh->getNumElemLocal(); ee++)
    {
        calculate_massmatrix_beam_2D_2noded(ElementTypeDataList[0].elemData,
                                            mesh->elemConn[ee],
                                            mesh->NodePosOrig,
                                            lumped_flag,
                                            Mlocal);
        //printMatrix(Mlocal);
        const auto& forAssy = forAssyVecAll[ee];

        const int nsize = forAssy.size();
        //printVector(forAssy);
        // Assemble element Mlocal to Kglobal
        for(int ii=0; ii<nsize; ii++)
        {
          const int row = forAssy[ii];

          if(row != -1) // We do not assemble the entries corresponding to the specified DOFs
          {
            for(int jj=0; jj<nsize; jj++)
            {
              const int col = forAssy[jj];
  
              if(col != -1) // We do not assemble the entries corresponding to the specified DOFs
                Kglobal.coeffRef(row, col) += Mlocal(ii,jj);
            }
          }
        }
    }

    // Update the global mass matrix for specified BCs
    for(auto dof : dofs_specified)
    {
      Kglobal.coeffRef(dof, dof) = 1.0;
    }

    //Kglobal.makeCompressed();

    solver.compute(Kglobal);

    return 0;
}




int  femStructures::solveExplicit()
{
    PetscPrintf(MPI_COMM_WORLD, " Solving with Explicit Solver \n\n\n");

    int  stepsCompleted=1, ii, jj, row, iter, iterPrevStep;


    calcMassMatrix();

    // time integration scheme parameters
    double  gamma = 1.5;
    double  beta  = 13.0/12.0; // for 3rd-order scheme

    setInitialConditions();
    //saveSolution();
    postProcess();
    //writeOutputData();

    Fglobal.resize(ntotdofs);

    computerTimeTimeLoop = MPI_Wtime();

    //Time loop
    while( (myTime.cur <= (config.solverparams.timeFinal-EPSILON)) && (stepsCompleted <= config.solverparams.stepsMax) )
    {
        // do a time update: reset variables and flags, and prediction step of fields
        timeUpdate();

        if( stepsCompleted%config.solverparams.outputFrequency == 0 )
        {
          PetscPrintf(MPI_COMM_WORLD, " ==================================================================== \n");
          PetscPrintf(MPI_COMM_WORLD, " Time step number     =  %d  \n", stepsCompleted);
          PetscPrintf(MPI_COMM_WORLD, " Time step size       =  %f  \n", myTime.dt);
          PetscPrintf(MPI_COMM_WORLD, " Current time         =  %f  \n", myTime.cur);
          PetscPrintf(MPI_COMM_WORLD, " ==================================================================== \n");
        }

        setBoundaryConditions();


        // TODO: add iterations at each time step to the explicit scheme
        for(iter=1; iter<=1; iter++)
        {
            calcResidual();

            if(debug)  PetscPrintf(MPI_COMM_WORLD, "\n Adding boundary conditions \n");

            // Add specified nodal forces
            for (const auto& group : nodalForceGroups)
            {
                int timeFunction = group.timeFunction;
                //cout << "timeFunction = " << timeFunction << endl;

                double  factor = 1.0;
                if(timeFunction != -1) factor = config.timeFunctions[timeFunction]->getValue();
            
                for(const auto& [nodeId, dof, value] : group.data)
                {
                    Fglobal[nodeId*ndof + dof] += value * factor;
                }
            }

            // Apply Ditichlet BCs
            // Since we solve for acceleration, we replace the RHS with zero
            for(int ii=0; ii<dofs_specified.size(); ii++)
            {
                row = dofs_specified[ii];

                Fglobal[row] = 0.0;
            }

            rhsNormPrev = rhsNorm;

            //printVector(Fglobal);

            rhsNorm = Fglobal.norm();

            if(std::isnan(rhsNorm) || std::isinf(rhsNorm))
            {
                throw runtime_error("NAN/INF found in RHS in femStructures::solveFullyImplicit() ...");
            }

            acce = solver.solve(Fglobal);

            //cout << " Solver info   = " << solver.info() << endl;

            // update displacement and velocity DOFs
            //disp = dispPrev + myTime.dt*veloPrev + myTime.dt*myTime.dt*(tisdata.beta*acce + (0.5-tisdata.beta)*accePrev);
            //velo = veloPrev + myTime.dt*(tisdata.gamma*acce + (1.0-tisdata.gamma)*accePrev);
            disp = dispPrev + myTime.dt*veloPrev + myTime.dt*myTime.dt*(beta*acce + (0.5-beta)*accePrev);
            velo = veloPrev + myTime.dt*(gamma*acce + (1.0-gamma)*accePrev);

        } //Iteration Loop


        if( stepsCompleted%config.solverparams.outputFrequency == 0 )
        {
            postProcess();

            //writeOutputData();
        }

        saveSolution();

        myTime.stck();

        stepsCompleted++;

    } //Time loop


    computerTimeTimeLoop = MPI_Wtime() - computerTimeTimeLoop;

    PetscPrintf(MPI_COMM_WORLD, "\n\n Simulation reached the specified final time or maximum steps specified ... \n\n\n");

  return 0;
}


