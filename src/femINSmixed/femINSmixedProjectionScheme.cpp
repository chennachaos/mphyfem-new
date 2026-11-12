
#include "femINSmixedProjectionScheme.h"
#include "petsc.h"
#include "petscmat.h"
#include "petscksp.h"
#include "QuadratureUtil.h"
#include "KimMoinFlow.h"
#include "BasisFunctionsLagrange.h"
#include "MyTime.h"
#include "QuadratureUtil.h"
#include "stabilisationRoutines.h"


extern  MyTime  myTime;
extern  bool    debug;




femINSmixedProjectionScheme::femINSmixedProjectionScheme()
{
    SCHEME_TYPE = SCHEME_TYPE_PROJECTION;

}





femINSmixedProjectionScheme::~femINSmixedProjectionScheme()
{

}


int  femINSmixedProjectionScheme::deallocatePetscObjects()
{
  solverPetscProjSchemeStep1->free();
  solverPetscProjSchemeStep2->free();
  solverPetscProjSchemeStep3->free();
  solverPetscProjSchemeStep4->free();

  return 0;
}




int femINSmixedProjectionScheme::setSolver()
{
    //Eigen::initParallel();
    Eigen::setNbThreads(0);

    prepareMatrixPattern();


    solverPetscProjSchemeStep1 = make_unique<SolverPetsc>();
    solverPetscProjSchemeStep2 = make_unique<SolverPetsc>();
    solverPetscProjSchemeStep3 = make_unique<SolverPetsc>();
    solverPetscProjSchemeStep4 = make_unique<SolverPetsc>();

    setSolverDataForProjectionScheme();

    return 0;
}



int femINSmixedProjectionScheme::setSolverDataForProjectionScheme()
{
    cout <<  " femINSmixedProjectionScheme::setSolverDataForProjectionScheme() ... STARTED " << endl;

    PetscPrintf(PETSC_COMM_WORLD, "   Mesh statimeIntegrationSchemetics .....\n");
    PetscPrintf(PETSC_COMM_WORLD, "   nElem                     =  %5d\n", Mesh->nElem_global);
    PetscPrintf(PETSC_COMM_WORLD, "   nNode_Velo                =  %5d\n", nNode_Velo);
    PetscPrintf(PETSC_COMM_WORLD, "   nNode_Pres                =  %5d\n", nNode_Pres);
    PetscPrintf(PETSC_COMM_WORLD, "   npElemVelo                =  %5d\n", npElemVelo);
    PetscPrintf(PETSC_COMM_WORLD, "   npElemPres                =  %5d\n", npElemPres);

    PetscPrintf(PETSC_COMM_WORLD, "   Number of Velocity DOF    =  %5d\n", veloDOF);
    PetscPrintf(PETSC_COMM_WORLD, "   Number of Pressure DOF    =  %5d\n", presDOF);
    PetscPrintf(PETSC_COMM_WORLD, "   Number of Immersed DOF    =  %5d\n", lambdaDOF);
    PetscPrintf(PETSC_COMM_WORLD, "   Number of Solid DOF       =  %5d\n", solidDOF);
    PetscPrintf(PETSC_COMM_WORLD, "   Total number of DOF       =  %5d\n", totalDOF);

    int  ee, ii, jj, size1, size2, r, row, col, nsize;
    vector<int>  vecIntTemp(10);

    vector<int> nodeNums, globalDOFnums, vecTemp, forAssyVecVelo, forAssyVecPres;

    vector<vector<int> > forAssyMat, forAssyMat2;
    vector<int>::iterator it;
    //vector<set<int> > forAssyMat;
    //set<int>::iterator it;

    forAssyMat.resize(veloDOF);
    forAssyMat2.resize(presDOF);

    //for(ii=row_start; ii<=row_end; ii++)
      //forAssyMat[ii].reserve(500);

    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
      //if(Mesh->elem_proc_id[ee] == this_mpi_proc)
      //{
        forAssyVecVelo = forAssyVecVeloAll[ee];
        
        size1 = forAssyVecVelo.size();

        //printVector(forAssyVecVelo);

        for(ii=0; ii<size1; ii++)
        {
          row = forAssyVecVelo[ii];

          if(row != -1)
          {
            //if(r >= row_start && r <= row_end)
            //{
              for(jj=0; jj<size1; jj++)
              {
                col = forAssyVecVelo[jj];

                if(col != -1)
                {
                  forAssyMat[row].push_back(col);
                }
              }
            //}
          }//if(row != -1)
        } //for(ii=0;)


        forAssyVecPres = forAssyVecPresAll[ee];
        //printVector(forAssyVecPres);
        size2 = forAssyVecPres.size();

        for(ii=0; ii<size2; ii++)
        {
          row = forAssyVecPres[ii];

          if(row != -1)
          {
            //if(r >= row_start && r <= row_end)
            //{
            for(jj=0; jj<size2; jj++)
            {
              col = forAssyVecPres[jj];

              if(col != -1)
              {
                forAssyMat2[row].push_back(col);
              }
            }
            //}
          }//if(row != -1)
        } //for(ii=0;)
      //}
    } //for(ee=0;)

    for(ii=0; ii<veloDOF; ii++)
    {
      //if(ii >= row_start && ii <= row_end)
      //{
        forAssyMat[ii].push_back(ii);
      //}
    }

    for(ii=0; ii<presDOF; ii++)
    {
      //if(ii >= row_start && ii <= row_end)
      //{
        forAssyMat2[ii].push_back(ii);
      //}
    }


    PetscPrintf(MPI_COMM_WORLD, "\n\n Preparing matrix pattern DONE \n\n");
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);

    ///////////////////////////////////////////////
    // matrix pattern for step 1 and step 4
    //

    ntotdofs_local  = veloDOF;
    ntotdofs_global = veloDOF;
    row_start       = 0;
    row_end         = ntotdofs_local-1;

    PetscInt  *diag_nnz, *offdiag_nnz;

    errpetsc  = PetscMalloc1(ntotdofs_local,  &diag_nnz);CHKERRQ(errpetsc);
    errpetsc  = PetscMalloc1(ntotdofs_local,  &offdiag_nnz);CHKERRQ(errpetsc);


    int kk = 0;
    int nnz_max_row = 0;
    int count_diag=0, count_offdiag=0, tempInt;
    for(ii=row_start; ii<=row_end; ii++)
    {
      findUnique(forAssyMat[ii]);
      size1 = forAssyMat[ii].size();

      nnz_max_row = max(nnz_max_row, size1);

      count_diag=0, count_offdiag=0;
      for(it=forAssyMat[ii].begin(); it!=forAssyMat[ii].end(); ++it)
      {
        tempInt = *it;

        if(tempInt >= row_start && tempInt <= row_end)
          count_diag++;
        else
          count_offdiag++;
      }

      //cout << " count_diag ..." << ii << '\t' << count_diag << '\t' << count_offdiag << endl;

      diag_nnz[kk]    = count_diag;
      offdiag_nnz[kk] = count_offdiag;
      kk++;
    }

    errpetsc = MPI_Barrier(MPI_COMM_WORLD);
    PetscPrintf(MPI_COMM_WORLD, "\n\n Initialising petsc solver \n\n");

    // Initialize the petsc solver
    solverPetscProjSchemeStep1->initialise(ntotdofs_local, ntotdofs_global, diag_nnz, offdiag_nnz);
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);

    solverPetscProjSchemeStep4->initialise(ntotdofs_local, ntotdofs_global, diag_nnz, offdiag_nnz);
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);

    //Create parallel matrix, specifying only its global dimensions.
    //When using MatCreate(), the matrix format can be specified at
    //runtime. Also, the parallel partitioning of the matrix is
    //determined by Petsc at runtime.
    //Performance tuning note: For problems of substantial size,
    //preallocation of matrix memory is crucial for attaining good
    //performance. See the matrix chapter of the users manual for details.

    PetscPrintf(MPI_COMM_WORLD, " Initialise the Matrix pattern \n", errpetsc);


    PetscScalar  Klocal[nnz_max_row];
    PetscInt  rows[1];
    size1 = 1;
    for(ii=row_start; ii<=row_end; ii++)
    {
      rows[0] = ii;

      vecTemp = forAssyMat[ii];
      size2 = vecTemp.size();

      errpetsc = MatSetValues(solverPetscProjSchemeStep1->mtx, size1, rows, size2, &vecTemp[0], Klocal, INSERT_VALUES);

      errpetsc = MatSetValues(solverPetscProjSchemeStep4->mtx, size1, rows, size2, &vecTemp[0], Klocal, INSERT_VALUES);
    }

    errpetsc = MPI_Barrier(MPI_COMM_WORLD);


    ///////////////////////////////////////////////
    // matrix pattern for step 2
    //

    ntotdofs_local  = veloDOF+lambdaDOF;
    ntotdofs_global = veloDOF+lambdaDOF;
    row_start       = 0;
    row_end         = ntotdofs_local-1;


    // Add entries for the Lagrange multipliers

    int elnum, bb, ime;

    if(lambdaDOF > 0)
    {
      forAssyMat.resize(veloDOF+lambdaDOF);

      for(bb=0;bb<ImmersedBodyObjects.size();bb++)
      {
        for(auto& lme : ImmersedBodyObjects[bb]->ImmIntgElems)
        {
          //cout << bb << '\t' << lme->isActive() << '\t' << lme->gausspoints.size() << endl;

          if( lme->isActive() )
          {
            size1 = lme->forAssyVec.size();
  
            for(int gp=0; gp<lme->gausspoints1.size(); gp++)
            {
              elnum = lme->elemNums[gp];
              size2 = forAssyVecVeloAll[elnum].size();

              //cout << " Lambdas " << ime << '\t' << ee << '\t' << size1 << '\t' << size2 << endl;

              //printVector(lme->forAssyVec);
              //printVector(forAssyVecVeloAll[elnum]);

              for(ii=0; ii<size1; ii++)
              {
                row = lme->forAssyVec[ii];
  
                if(row != -1)
                {
                  row += (veloDOF);

                  for(jj=0; jj<size2; jj++)
                  {
                    col = forAssyVecVeloAll[elnum][jj];

                    if(col != -1)
                    {
                      forAssyMat[row].push_back(col);
                      forAssyMat[col].push_back(row);
                    }
                  }
                }//if(row != -1)
              } //for(ii=0;)
            }
          }
        }
      }
    }
  
    errpetsc  = PetscFree(diag_nnz);   CHKERRQ(errpetsc);
    errpetsc  = PetscFree(offdiag_nnz);   CHKERRQ(errpetsc);

    errpetsc  = PetscMalloc1(ntotdofs_local,  &diag_nnz);CHKERRQ(errpetsc);
    errpetsc  = PetscMalloc1(ntotdofs_local,  &offdiag_nnz);CHKERRQ(errpetsc);


    kk = 0;
    nnz_max_row = 0;
    count_diag=0, count_offdiag=0, tempInt;
    for(ii=row_start; ii<=row_end; ii++)
    {
      findUnique(forAssyMat[ii]);
      size1 = forAssyMat[ii].size();

      nnz_max_row = max(nnz_max_row, size1);

      count_diag=0, count_offdiag=0;
      for(it=forAssyMat[ii].begin(); it!=forAssyMat[ii].end(); ++it)
      {
        tempInt = *it;

        if(tempInt >= row_start && tempInt <= row_end)
          count_diag++;
        else
          count_offdiag++;
      }

      //cout << " count_diag ..." << ii << '\t' << count_diag << '\t' << count_offdiag << endl;

      diag_nnz[kk]    = count_diag;
      offdiag_nnz[kk] = count_offdiag;
      kk++;
    }

    errpetsc = MPI_Barrier(MPI_COMM_WORLD);
    PetscPrintf(MPI_COMM_WORLD, "\n\n Initialising petsc solver \n\n");

    // Initialize the petsc solver
    solverPetscProjSchemeStep2->initialise(ntotdofs_local, ntotdofs_global, diag_nnz, offdiag_nnz);
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);


    //Create parallel matrix, specifying only its global dimensions.
    //When using MatCreate(), the matrix format can be specified at
    //runtime. Also, the parallel partitioning of the matrix is
    //determined by Petsc at runtime.
    //Performance tuning note: For problems of substantial size,
    //preallocation of matrix memory is crucial for attaining good
    //performance. See the matrix chapter of the users manual for details.

    PetscPrintf(MPI_COMM_WORLD, " Initialise the Matrix pattern \n", errpetsc);


    PetscScalar  Klocal2[nnz_max_row];
    size1 = 1;
    for(ii=row_start; ii<=row_end; ii++)
    {
      rows[0] = ii;

      vecTemp = forAssyMat[ii];
      size2 = vecTemp.size();

      errpetsc = MatSetValues(solverPetscProjSchemeStep2->mtx, size1, rows, size2, &vecTemp[0], Klocal2, INSERT_VALUES);
    }

    errpetsc = MPI_Barrier(MPI_COMM_WORLD);



    ///////////////////////////////////////////////
    // matrix pattern for step 3
    //

    errpetsc  = PetscFree(diag_nnz);   CHKERRQ(errpetsc);
    errpetsc  = PetscFree(offdiag_nnz);   CHKERRQ(errpetsc);

    errpetsc  = PetscMalloc1(presDOF,  &diag_nnz);CHKERRQ(errpetsc);
    errpetsc  = PetscMalloc1(presDOF,  &offdiag_nnz);CHKERRQ(errpetsc);


    kk = 0;
    nnz_max_row = 0;
    count_diag=0, count_offdiag=0;

    //for(ii=row_start; ii<=row_end; ii++)
    for(ii=0; ii<presDOF; ii++)
    {
      findUnique(forAssyMat2[ii]);
      size1 = forAssyMat2[ii].size();

      nnz_max_row = max(nnz_max_row, size1);

      count_diag=0, count_offdiag=0;
      for(it=forAssyMat2[ii].begin(); it!=forAssyMat2[ii].end(); ++it)
      {
        tempInt = *it;

        //if(tempInt >= row_start && tempInt <= row_end)
          count_diag++;
        //else
          //count_offdiag++;
      }

      //cout << " count_diag ..." << ii << '\t' << count_diag << '\t' << count_offdiag << endl;

      diag_nnz[kk]    = count_diag;
      offdiag_nnz[kk] = count_offdiag;
      kk++;
    }

    errpetsc = MPI_Barrier(MPI_COMM_WORLD);
    PetscPrintf(MPI_COMM_WORLD, "\n\n Initialising petsc solver \n\n");

    // Initialize the petsc solver
    solverPetscProjSchemeStep3->initialise(presDOF, presDOF, diag_nnz, offdiag_nnz);
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);

    //Create parallel matrix, specifying only its global dimensions.
    //When using MatCreate(), the matrix format can be specified at
    //runtime. Also, the parallel partitioning of the matrix is
    //determined by Petsc at runtime.
    //Performance tuning note: For problems of substantial size,
    //preallocation of matrix memory is crucial for attaining good
    //performance. See the matrix chapter of the users manual for details.

    PetscPrintf(MPI_COMM_WORLD, " Initialise the Matrix pattern \n", errpetsc);


    PetscScalar  Klocal3[nnz_max_row];
    size1 = 1;
    //for(ii=row_start; ii<=row_end; ii++)
    for(ii=0; ii<presDOF; ii++)
    {
      rows[0] = ii;

      vecTemp = forAssyMat2[ii];
      size2 = vecTemp.size();

      errpetsc = MatSetValues(solverPetscProjSchemeStep3->mtx, size1, rows, size2, &vecTemp[0], Klocal3, INSERT_VALUES);
    }

    errpetsc = MPI_Barrier(MPI_COMM_WORLD);

    solverPetscProjSchemeStep1->currentStatus = PATTERN_OK;
    solverPetscProjSchemeStep2->currentStatus = PATTERN_OK;
    solverPetscProjSchemeStep3->currentStatus = PATTERN_OK;
    solverPetscProjSchemeStep4->currentStatus = PATTERN_OK;

    errpetsc  = PetscFree(diag_nnz);   CHKERRQ(errpetsc);
    errpetsc  = PetscFree(offdiag_nnz);   CHKERRQ(errpetsc);

    cout <<  " femINSmixedProjectionScheme::setSolverDataForProjectionScheme() ... ENDED " << endl;

    return 0;
}




int  femINSmixedProjectionScheme::saveSolution()
{
    veloPrev2   = veloPrev;
    veloPrev    = velo;
    veloDotPrev = veloDot;
    presPrev    = pres;
    lambdasPrev = lambdas;
    forcePrev   = force;

    return 0;
}





int  femINSmixedProjectionScheme::solveStep()
{
  return 0;
}





int  femINSmixedProjectionScheme::solve()
{
    cout << " Solving with the Projection Scheme " << endl;

    int  stepsCompleted=1;
    int  aa, bb, ee, ii, jj, kk, count, row, col, ind, n1, n2, size1, size2, dof;
    bool convergedFlagPrev = false, convergedFlag=false;

    velo.resize(veloDOF);
    velo.setZero();

    veloPrev    = velo;
    veloPrev2   = velo;
    veloIncr    = velo;
    veloDot     = velo;
    veloDotPrev = velo;
    veloMid1    = velo;
    veloMid2    = velo;
    veloApplied = velo;


    pres.resize(nNode_Pres);
    pres.setZero();

    phi         = pres;
    presPrev    = pres;
    presPrev2   = pres;
    presIncr    = pres;
    presApplied = pres;


    setInitialConditions();
    postProcess();
    //writeOutputData();
    calculateForces();

    computerTimeSolver = 0.0;

    printVector(dofs_specified_pres);

    //Time loop
    while( (myTime.cur <= (config.solverparams.timeFinal - EPSILON)) && (stepsCompleted <= config.solverparams.stepsMax) )
    {
        // do a time update: reset variables and flags, and prediction step of fields
        timeUpdate();

        PetscPrintf(MPI_COMM_WORLD, " ==================================================================== \n");
        PetscPrintf(MPI_COMM_WORLD, " Time step number     =  %d  \n", stepsCompleted);
        PetscPrintf(MPI_COMM_WORLD, " Time step size       =  %f  \n", myTime.dt);
        PetscPrintf(MPI_COMM_WORLD, " Current time         =  %f  \n", myTime.cur);
        PetscPrintf(MPI_COMM_WORLD, " ==================================================================== \n");

        // set Dirichlet boundary conditions
        setBoundaryConditions();

        // update Immersed Solids
        //updateImmersedSolid();

        // recompute matrix pattern and update the solver
        if(IB_MOVED)
        {
          //prepareImmersedSolids();
          //setSolverDataForFullyImplicit();
        }

        MPI_Barrier(MPI_COMM_WORLD);


        //
        // Step 1 - calculate intermediate velocity
        //

        PetscPrintf(MPI_COMM_WORLD, " Projection scheme Step 1 ... \n\n");

        timerVal = MPI_Wtime();

        solveProjectionSchemeStep1();


        //
        // Step 2 - calculate intermediate velocity if immersed boundaries exist
        // Uses the ficitious domain method where interface velocity is enforced using
        // Lagrange multipliers.
        // Not valid for the standard IBM where distributed force is used on the fluid.
        //

        PetscPrintf(MPI_COMM_WORLD, " Projection scheme Step 2 ... \n\n");

        // when there are no immersed boundaries, no need for Step 2
        if(lambdaDOF > 0)
          solveProjectionSchemeStep2();
        else
        {
          veloMid2 = veloMid1;
        }

        //
        // Step 3 - Pressure-Poisson equation
        //

        PetscPrintf(MPI_COMM_WORLD, " Projection scheme Step 3 ... \n\n");

        solveProjectionSchemeStep3();

        //
        // Step 4 - Correct velocity
        //

        PetscPrintf(MPI_COMM_WORLD, " Projection scheme Step 4 ... \n\n");

        solveProjectionSchemeStep4();


        timerVal = MPI_Wtime() - timerVal;
        computerTimeSolver += timerVal;

        // Post-processing

        PetscPrintf(MPI_COMM_WORLD, " Postprocessing... \n\n");

        timerVal = MPI_Wtime();

        if( stepsCompleted % config.solverparams.outputFrequency == 0 )
          postProcess();

        MPI_Barrier(MPI_COMM_WORLD);

        //writeNodalData();

        calculateForces();

        computerTimePostprocess += (MPI_Wtime() - timerVal);

        saveSolution();

        myTime.stck();

        stepsCompleted++;

        fileCount++;

    } //Time loop


    computerTimeTimeLoop = MPI_Wtime() - computerTimeTimeLoop;

    PetscPrintf(MPI_COMM_WORLD, "\n\n Simulation reached the specified final time or maximum steps specified ... \n\n\n");

    return 0;
}






int femINSmixedProjectionScheme::solveProjectionSchemeStep1()
{
    int  aa, ee, ii, jj, row, col, ind, size1, size2;
    int  gp, nGP, TI, TIp1, TIp2, TJ, TJp1, TJp2;

    int  nsize_velo = rhsVecVelo.rows();
    int  nsize_pres = rhsVecPres.rows();

    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  pres, dp[2], Da, Db, rad, urdr, urdr2, tau[3], CI=4.0;
    double  fact, fact1, fact2, elemVol, charlen, param[2];
    double  xNode[50], yNode[50];

    VectorXd  res(3), res2(2), Du(2), vel(2), velOld(2), velOld2(2), veloConv(2), velDot(2), bforce(2), gradTvel(2), rStab(3);
    VectorXd  velTemp(3);
    MatrixXdRM  Dj(2,3), grad(2,2), gradN(2,2), stress(2,2), gradOld(2,2);
    Dj.setZero();
    MatrixXdRM  matG(3,3);    matG.setZero();
    vector<VectorXd>  Nv, dNvdx, dNvdy, Np, dNpdx, dNpdy;


    double  rho = config.rho;
    double  mu  = config.mu;

    bool axsy = false;

    vector<int> nodeNums, nodeNumsPres, globalDOFnums, forAssyVecVelo, forAssyVecPres, vecTempInt;
    vector<double>  gpts1, gpts2, gwts, elemVolGP;


    solverPetscProjSchemeStep1->zeroMtx();

    // loop over elements and compute matrix and residual
    PetscPrintf(MPI_COMM_WORLD, "\n Step 1 ... Element loop \n\n");
    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
    //if(Mesh->elem_proc_id[ee] == this_mpi_proc)
    //{
        //cout << " ee = " << ee << endl;

        // calculate stiffness and residual
        //
        //
        nodeNums      = Mesh->elemConn[ee];
        nodeNumsPres  = nodeNumsPresAll[ee];

        //printVector(nodeNums);
        //printVector(globalDOFnums);

        npElemVelo = nodeNums.size();
        npElemPres = nodeNumsPres.size();

        for(ii=0;ii<npElemVelo;ii++)
        {
          xNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][0];
          yNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][1];
        }

        nGP      = getGaussPoints2D(npElemVelo, gpts1, gpts2, gwts);

        elShape  = getElementShape2D(npElemVelo);


        elemVolGP.resize(nGP);

        Nv.resize(nGP);
        dNvdx.resize(nGP);
        dNvdy.resize(nGP);

        Np.resize(nGP);
        dNpdx.resize(nGP);
        dNpdy.resize(nGP);

        elemVol=0.0;
        for(gp=0; gp<nGP; gp++)
        {
            Nv[gp].resize(npElemVelo);
            dNvdx[gp].resize(npElemVelo);
            dNvdy[gp].resize(npElemVelo);

            Np[gp].resize(npElemPres);
            dNpdx[gp].resize(npElemPres);
            dNpdy[gp].resize(npElemPres);

            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            // basis functions of pressure space
            computeBasisFunctions2D(false, elShape, npElemPres, param, xNode, yNode, &Np[gp][0], &dNpdx[gp][0], &dNpdy[gp][0], Jac);

            // basis functions of velocity space
            computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[gp][0], &dNvdx[gp][0], &dNvdy[gp][0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedProjectionScheme::calcStiffnessAndResidualLinearised2D' " << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;
            elemVolGP[gp] = dvol;

            elemVol += dvol;
        }//gp

        //cout << "volume = " << elemVol << endl;
        charlen = sqrt(4.0*abs(elemVol)/PI);

        fact = 4.0/charlen/charlen;
        matG(0,0) = fact;
        matG(1,1) = fact;

        ind = npElemVelo*ndim;

        MatrixXdRM  Kuu(ind,ind);
        VectorXd    FlocalVelo(ind);

        Kuu.setZero();
        FlocalVelo.setZero();

        bforce.setZero();
        if(config.bodyForce.timeFunction != -1)
        {
          double factor = config.timeFunctions[config.bodyForce.timeFunction]->getValue();
          bforce[0] = config.bodyForce.fx.getValue(xx, yy, 0.0, myTime.cur) * factor;
          bforce[1] = config.bodyForce.fy.getValue(xx, yy, 0.0, myTime.cur) * factor;
          //bforce[2] = config.bodyForce.fz.getValue(xx, yy, 0.0, myTime.cur) * factor;
        }

        for(gp=0; gp<nGP; gp++)
        {
            // compute the gradient of velocity
            xx = 0.0; yy = 0.0;
            vel[0] = vel[1] = 0.0;
            velOld[0]  = velOld[1]  = 0.0;
            velOld2[0] = velOld2[1] = 0.0;
            velDot[0] = velDot[1] = 0.0;
            grad.setZero();
            gradOld.setZero();
            Du.setZero();

            for(ii=0; ii<npElemVelo; ii++)
            {
                xx += xNode[ii]*Nv[gp][ii];
                yy += yNode[ii]*Nv[gp][ii];

                TI   = nodeNums[ii]*ndof;
                TIp1 = TI+1;

                b1 = veloPrev[TI];
                b2 = veloPrev[TIp1];

                velOld[0] += b1*Nv[gp][ii];
                velOld[1] += b2*Nv[gp][ii];

                gradOld(0,0) += b1*dNvdx[gp][ii];
                gradOld(0,1) += b1*dNvdy[gp][ii];
                gradOld(1,0) += b2*dNvdx[gp][ii];
                gradOld(1,1) += b2*dNvdy[gp][ii];

                velOld2[0] += veloPrev2[TI]*Nv[gp][ii];
                velOld2[1] += veloPrev2[TIp1]*Nv[gp][ii];
            }

            pres = 0.0;
            dp[0] = dp[1] = 0.0;
            for(ii=0; ii<npElemPres; ii++)
            {
                b4 = presPrev[nodeNumsPres[ii]];

                pres       += b4*Np[gp][ii];
                dp[0]      += b4*dNpdx[gp][ii];
                dp[1]      += b4*dNpdy[gp][ii];
            }

            // this is pseudo-stress
            stress = 0.5*mu*gradOld;
            stress(0,0) -= pres;
            stress(1,1) -= pres;


            res2[0] = rho*bforce[0] + (rho/myTime.dt)*velOld[0];
            res2[1] = rho*bforce[1] + (rho/myTime.dt)*velOld[1];

            // linearised version
            //gradTvel = gradOld*velOld;
            //res2[0] += rho*gradTvel[0];
            //res2[1] += rho*gradTvel[1];

            // with Crank-Nicolson scheme
            veloConv = 1.5*velOld-0.5*velOld2;

            // The extrapolated one yields lower-quality solution, for some reason.
            // No time to investigate further
            //veloConv = 2.0*velOld-1.0*velOld2;

            gradTvel = 0.5*gradOld*veloConv;

            res2[0] -= rho*gradTvel[0];
            res2[1] -= rho*gradTvel[1];


            //velTemp(0) = velOld(0);
            //velTemp(1) = velOld(1);
            //velTemp(2) = 0.0;

            //evaluateStabParams_algo1(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
            //evaluateStabParams_algo2(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
            //evaluateStabParams_algo3(velTemp, matG, myTime.dt, rho, mu, CI, tau);

            //tau[0] *= stabilisationFactors[0];  // SUPG
            //tau[1] *= stabilisationFactors[1];  // PSPG
            //tau[2] *= stabilisationFactors[2];  // LSIC

            dvol = elemVolGP[gp];

            for(ii=0; ii<npElemVelo; ii++)
            {
                TI   = ndim*ii;
                TIp1 = TI+1;

                b1 = dNvdx[gp][ii]*dvol;
                b2 = dNvdy[gp][ii]*dvol;
                b4 = Nv[gp][ii]*dvol;


                FlocalVelo(TI)   += (b4*res2(0) - b1*stress(0,0) - b2*stress(0,1));
                FlocalVelo(TIp1) += (b4*res2(1) - b1*stress(1,0) - b2*stress(1,1));

                for(jj=0; jj<npElemVelo; jj++)
                {
                    TJ   = ndim*jj;
                    TJp1 = TJ+1;

                    fact2 = (rho/myTime.dt)*Nv[gp][jj];

                    // time acceleration term
                    fact = b4*fact2 ;

                    // diffusion term
                    fact += 0.5*mu*( b1*dNvdx[gp][jj]+b2*dNvdy[gp][jj] );

                    Kuu(TI,   TJ)   += fact;
                    Kuu(TIp1, TJp1) += fact;

                    // convection term - Crank-Nicolson scheme
                    //
                    Db = 0.5*rho*(veloConv(0)*dNvdx[gp][jj] + veloConv(1)*dNvdy[gp][jj]);

                    Kuu(TI,   TJ)   += (b4*Db);
                    Kuu(TIp1, TJp1) += (b4*Db);

                    // convection term - linearised version
                    /*
                    gradN = gradOld*(rho*Nv[gp][jj]);

                    Db = rho*(velOld(0)*dNvdx[gp][jj] + velOld(1)*dNvdy[gp][jj]);

                    gradN(0,0) += Db;
                    gradN(1,1) += Db;

                    Kuu(TI,   TJ)   += (b4*gradN(0,0));
                    Kuu(TI,   TJp1) += (b4*gradN(0,1));
                    Kuu(TIp1, TJ)   += (b4*gradN(1,0));
                    Kuu(TIp1, TJp1) += (b4*gradN(1,1));
                    */

                }
            }

        } //gp

        // add contributions from boundary conditions

        //printMatrix(Kuu); printf("\n\n\n");
        //printVector(FlocalVelo); printf("\n\n\n");

        forAssyVecVelo = forAssyVecVeloAll[ee];
        globalDOFnums  = globalDOFnumsAll[ee];

        size1 = forAssyVecVelo.size();

        //PetscPrintf(MPI_COMM_WORLD, "\n Applying boundary conditions %d \n ", ee);
        // applied velocity dof
        for(ii=0; ii<size1; ii++)
        {
            //printVector(elems[ee]->forAssyVecVelo);
            //printVector(elems[ee]->globalDOFnums);

            if(forAssyVecVelo[ii] == -1) // this DOF has a prescibed value
            {
                fact = veloApplied[globalDOFnums[ii]];

                // check if fact is zero. We don't need to
                // execute the for loop if fact is zero.
                if( abs(fact) > 1.0e-12)
                {
                    for(jj=0; jj<size1; jj++)
                    {
                        if( forAssyVecVelo[jj] != -1 )
                        {
                            FlocalVelo(jj) -= Kuu(jj, ii) * fact;
                        }
                    }
                }
            }

        } // for(ii=0...)

        //PetscPrintf(MPI_COMM_WORLD, "\n Step 1 - Assembling  %d \n ", ee);
        // assemble matrices and vectors
        MatSetValues(solverPetscProjSchemeStep1->mtx,    size1, &(forAssyVecVelo[0]), size1, &(forAssyVecVelo[0]), &Kuu(0,0), ADD_VALUES);

        VecSetValues(solverPetscProjSchemeStep1->rhsVec, size1, &(forAssyVecVelo[0]), &FlocalVelo[0], ADD_VALUES);

    //} // if(elem_proc_id[ee] == this_proc_id)
    } //Element Loop


    // set Ditichlet BCs
    // set diagonal entries as 1.0 for the specified DOFs
    // replace the RHS with the value of the specified DOF
    double  value = 1.0;
    for(int ii=0; ii<dofs_specified_velo.size(); ii++)
    {
        row = dofs_specified_velo[ii];
        MatSetValue(solverPetscProjSchemeStep1->mtx, row, row, value, ADD_VALUES);

        VecSetValue(solverPetscProjSchemeStep1->rhsVec, row, veloApplied[row], ADD_VALUES);
    }
    MPI_Barrier(MPI_COMM_WORLD);


    solverPetscProjSchemeStep1->currentStatus = ASSEMBLY_OK;

    PetscPrintf(MPI_COMM_WORLD, "Step1: Assembly done. Solving the matrix system. \n");

    if( solverPetscProjSchemeStep1->factoriseAndSolve() )
    {
        PetscPrintf(MPI_COMM_WORLD, " PETSc solver not converged. \n\n");
        return -1;
    }
    PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for PETSc solver = %f seconds \n\n", timerVal );


    /////////////////////////////////////////////////////////////////////////////
    // get the solution vector onto all the processors
    /////////////////////////////////////////////////////////////////////////////

    PetscScalar *arrayTempSoln;
    Vec            vecseq;
    VecScatter     ctx;

    VecScatterCreateToAll(solverPetscProjSchemeStep1->solnVec, &ctx, &vecseq);

    VecScatterBegin(ctx, solverPetscProjSchemeStep1->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(ctx,   solverPetscProjSchemeStep1->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);

    VecGetArray(vecseq, &arrayTempSoln);

    // update solution vector
    for(ii=0; ii<veloDOF; ii++)
    {
        veloMid1[ii] = arrayTempSoln[ii];
    }

    VecRestoreArray(vecseq, &arrayTempSoln);
    //printVector(velo);

    VecScatterDestroy(&ctx);
    VecDestroy(&vecseq);

    return 0;
}






int femINSmixedProjectionScheme::solveProjectionSchemeStep2()
{

    int  aa, ee, ii, jj, row, col, ind, size1, size2;
    int  gp, nGP, TI, TIp1, TIp2, TJ, TJp1, TJp2;

    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  presGP, rad, urdr, urdr2;
    double  fact, fact1, fact2, elemVol, param[2];
    double  xNode[50], yNode[50], veloMidGP[2], dp[2], resi[2];

    vector<VectorXd>  Nv, dNvdx, dNvdy, Np, dNpdx, dNpdy;


    double  rho = config.rho;
    double  mu  = config.mu;

    bool axsy = false;

    vector<int> nodeNums, nodeNumsPres, globalDOFnums, forAssyVecVelo, forAssyVecPres, vecTempInt;
    vector<double>  gpts1, gpts2, gwts, elemVolGP;


    solverPetscProjSchemeStep2->zeroMtx();

    // loop over elements and compute matrix and residual
    PetscPrintf(MPI_COMM_WORLD, "\n Element loop \n\n");
    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
    //if(Mesh->elem_proc_id[ee] == this_mpi_proc)
    //{
        //cout << " ee = " << ee << endl;

        // calculate stiffness and residual
        //
        //
        nodeNums      = Mesh->elemConn[ee];
        nodeNumsPres  = nodeNumsPresAll[ee];
  
        //printVector(nodeNums);
        //printVector(globalDOFnums);

        npElemVelo = nodeNums.size();
        npElemPres = nodeNumsPres.size();

        for(ii=0;ii<npElemVelo;ii++)
        {
          xNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][0];
          yNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][1];
        }

        nGP      = getGaussPoints2D(npElemVelo, gpts1, gpts2, gwts);

        elShape  = getElementShape2D(npElemVelo);


        elemVolGP.resize(nGP);

        Nv.resize(nGP);
        dNvdx.resize(nGP);
        dNvdy.resize(nGP);

        Np.resize(nGP);
        dNpdx.resize(nGP);
        dNpdy.resize(nGP);

        elemVol=0.0;
        for(gp=0; gp<nGP; gp++)
        {
            Nv[gp].resize(npElemVelo);
            dNvdx[gp].resize(npElemVelo);
            dNvdy[gp].resize(npElemVelo);

            Np[gp].resize(npElemPres);
            dNpdx[gp].resize(npElemPres);
            dNpdy[gp].resize(npElemPres);

            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            // basis functions of pressure space
            computeBasisFunctions2D(false, elShape, npElemPres, param, xNode, yNode, &Np[gp][0], &dNpdx[gp][0], &dNpdy[gp][0], Jac);

            // basis functions of velocity space
            computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[gp][0], &dNvdx[gp][0], &dNvdy[gp][0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedProjectionScheme::calcStiffnessAndResidualLinearised2D' " << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;
            elemVolGP[gp] = dvol;

            elemVol += dvol;
        }//gp

        //cout << "volume = " << elemVol << endl;

        MatrixXdRM  Kuu(npElemVelo*ndim, npElemVelo*ndim);
        VectorXd    FlocalVelo(npElemVelo*ndim);

        Kuu.setZero();
        FlocalVelo.setZero();


        for(gp=0; gp<nGP; gp++)
        {

            veloMidGP[0] = veloMidGP[1] = 0.0;
            for(ii=0; ii<npElemVelo; ii++)
            {
                TI   = nodeNums[ii]*ndim;
                TIp1 = TI+1;

                b1 = veloMid1[TI];
                b2 = veloMid1[TIp1];

                veloMidGP[0] += b1*Nv[gp][ii];
                veloMidGP[1] += b2*Nv[gp][ii];
            }

            presGP = 0.0;
            dp[0] = dp[1] = 0.0;
            for(ii=0; ii<npElemPres; ii++)
            {
                b4 = pres[nodeNumsPres[ii]] - presPrev[nodeNumsPres[ii]];

                presGP     += b4*Np[gp][ii];
                dp[0]      += b4*dNpdx[gp][ii];
                dp[1]      += b4*dNpdy[gp][ii];
            }

            resi[0] = veloMidGP[0] - dp[0]*(myTime.dt/rho);
            resi[1] = veloMidGP[1] - dp[1]*(myTime.dt/rho);

            dvol = elemVolGP[gp];


            for(ii=0; ii<npElemVelo; ii++)
            {
                TI   = ndim*ii;
                TIp1 = TI+1;

                b1 = dNvdx[gp][ii]*dvol;
                b2 = dNvdy[gp][ii]*dvol;
                b4 = Nv[gp][ii]*dvol;

                FlocalVelo(TI)   += (b4*resi[0]);
                FlocalVelo(TIp1) += (b4*resi[1]);

                for(jj=0; jj<npElemVelo; jj++)
                {
                    TJ   = ndim*jj;
                    TJp1 = TJ+1;

                    fact = b4*Nv[gp][jj];

                    Kuu(TI,   TJ)   += fact;
                    Kuu(TIp1, TJp1) += fact;
                }
            }

        } //gp

        // add contributions from boundary conditions

        //printMatrix(Kuu); printf("\n\n\n");
        //printVector(FlocalVelo); printf("\n\n\n");

        forAssyVecVelo = forAssyVecVeloAll[ee];
        globalDOFnums  = globalDOFnumsAll[ee];

        size1 = forAssyVecVelo.size();

        //PetscPrintf(MPI_COMM_WORLD, "\n Applying boundary conditions %d \n ", ee);
        // applied velocity dof
        for(ii=0; ii<size1; ii++)
        {
            //printVector(elems[ee]->forAssyVecVelo);
            //printVector(elems[ee]->globalDOFnums);

            if(forAssyVecVelo[ii] == -1) // this DOF has a prescibed value
            {
                fact = veloApplied[globalDOFnums[ii]];

                // check if fact is zero. We don't need to
                // execute the for loop if fact is zero.
                if( abs(fact) > 1.0e-12)
                {
                    for(jj=0; jj<size1; jj++)
                    {
                        if( forAssyVecVelo[jj] != -1 )
                        {
                            FlocalVelo(jj) -= Kuu(jj, ii) * fact;
                        }
                    }
                }
            }
        } // for(ii=0;)

        // assemble matrices and vectors
        MatSetValues(solverPetscProjSchemeStep2->mtx,    size1, &(forAssyVecVelo[0]), size1, &(forAssyVecVelo[0]), &Kuu(0,0), ADD_VALUES);

        VecSetValues(solverPetscProjSchemeStep2->rhsVec, size1, &(forAssyVecVelo[0]), &FlocalVelo[0], ADD_VALUES);

    //} // if(elem_proc_id[ee] == this_proc_id)
    } //Element Loop

    if(lambdaDOF > 0)
    {
      firstIteration = true;
      applyInterfaceTerms2D();
    }


    // set Ditichlet BCs
    // set diagonal entries as 1.0 for the specified DOFs
    // replace the RHS with the value of the specified DOF
    double  value = 1.0;
    for(int ii=0; ii<dofs_specified_velo.size(); ii++)
    {
        row = dofs_specified_velo[ii];
        MatSetValue(solverPetscProjSchemeStep2->mtx, row, row, value, ADD_VALUES);

        VecSetValue(solverPetscProjSchemeStep2->rhsVec, row, veloApplied[row], ADD_VALUES);
    }
    MPI_Barrier(MPI_COMM_WORLD);

    VecAssemblyBegin(solverPetscProjSchemeStep2->rhsVec);
    VecAssemblyEnd(solverPetscProjSchemeStep2->rhsVec);
    MPI_Barrier(MPI_COMM_WORLD);

    solverPetscProjSchemeStep2->currentStatus = ASSEMBLY_OK;

    PetscPrintf(MPI_COMM_WORLD, "Step3: Assembly done. Solving the matrix system. \n");

    if( solverPetscProjSchemeStep2->factoriseAndSolve() )
    {
        PetscPrintf(MPI_COMM_WORLD, " PETSc solver not converged. \n\n");
        return -1;
    }
    PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for PETSc solver = %f seconds \n\n", timerVal );


    /////////////////////////////////////////////////////////////////////////////
    // get the solution vector onto all the processors
    /////////////////////////////////////////////////////////////////////////////

    PetscScalar *arrayTempSoln;
    Vec            vecseq;
    VecScatter     ctx;

    VecScatterCreateToAll(solverPetscProjSchemeStep2->solnVec, &ctx, &vecseq);

    VecScatterBegin(ctx, solverPetscProjSchemeStep2->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(ctx,   solverPetscProjSchemeStep2->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);

    VecGetArray(vecseq, &arrayTempSoln);

    // update solution vector
    for(ii=0; ii<veloDOF; ii++)
    {
        veloMid2[ii] = arrayTempSoln[ii];
    }
    for(ii=0; ii<lambdaDOF; ii++)
    {
        lambdas[ii] = arrayTempSoln[veloDOF+ii];
    }

    VecRestoreArray(vecseq, &arrayTempSoln);
    //printVector(velo);

    VecScatterDestroy(&ctx);
    VecDestroy(&vecseq);

    return 0;
}







int femINSmixedProjectionScheme::solveProjectionSchemeStep3()
{
    int  aa, ee, ii, jj, row, col, ind, size1, size2, gp, nGP, TI, TIp1;

    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  presGP, dp[2], veloDiv;
    double  fact, fact1, fact2, elemVol, param[2];
    double  xNode[50], yNode[50];

    vector<VectorXd>  Nv, dNvdx, dNvdy, Np, dNpdx, dNpdy;

    double  rho = config.rho;
    double  mu  = config.mu;

    bool axsy = false;

    vector<int> nodeNums, nodeNumsPres, globalDOFnums, forAssyVecVelo, forAssyVecPres, vecTempInt;
    vector<double>  gpts1, gpts2, gwts, elemVolGP;


    solverPetscProjSchemeStep3->zeroMtx();

    // loop over elements and compute matrix and residual
    PetscPrintf(MPI_COMM_WORLD, "\n Step 3 ... Element loop \n\n");
    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
    //if(Mesh->elem_proc_id[ee] == this_mpi_proc)
    //{
        //cout << " ee = " << ee << endl;

        // calculate stiffness and residual
        //
        //
        nodeNums      = Mesh->elemConn[ee];
        nodeNumsPres  = nodeNumsPresAll[ee];
  
        //printVector(nodeNums);
        //printVector(globalDOFnums);

        npElemVelo = nodeNums.size();
        npElemPres = nodeNumsPres.size();

        for(ii=0; ii<npElemVelo; ii++)
        {
          xNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][0];
          yNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][1];
        }

        nGP      = getGaussPoints2D(npElemVelo, gpts1, gpts2, gwts);

        elShape  = getElementShape2D(npElemVelo);


        elemVolGP.resize(nGP);

        Nv.resize(nGP);
        dNvdx.resize(nGP);
        dNvdy.resize(nGP);

        Np.resize(nGP);
        dNpdx.resize(nGP);
        dNpdy.resize(nGP);

        elemVol=0.0;
        for(gp=0; gp<nGP; gp++)
        {
            Nv[gp].resize(npElemVelo);
            dNvdx[gp].resize(npElemVelo);
            dNvdy[gp].resize(npElemVelo);

            Np[gp].resize(npElemPres);
            dNpdx[gp].resize(npElemPres);
            dNpdy[gp].resize(npElemPres);

            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            // basis functions of pressure space
            computeBasisFunctions2D(false, elShape, npElemPres, param, xNode, yNode, &Np[gp][0], &dNpdx[gp][0], &dNpdy[gp][0], Jac);

            // basis functions of velocity space
            computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[gp][0], &dNvdx[gp][0], &dNvdy[gp][0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedProjectionScheme::calcStiffnessAndResidualLinearised2D' " << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;
            elemVolGP[gp] = dvol;

            elemVol += dvol;
        }//gp

        //cout << "volume = " << elemVol << endl;


        MatrixXdRM  Kpp(npElemPres,npElemPres);
        VectorXd    FlocalPres(npElemPres);

        Kpp.setZero();
        FlocalPres.setZero();

        for(gp=0; gp<nGP; gp++)
        {
            // compute the divergence of velocity
            veloDiv = 0.0;

            for(ii=0; ii<npElemVelo; ii++)
            {
                TI   = nodeNums[ii]*ndim;
                TIp1 = TI+1;

                b1 = veloMid2[TI];
                b2 = veloMid2[TIp1];

                veloDiv += b1*dNvdx[gp][ii];
                veloDiv += b2*dNvdy[gp][ii];
            }

            presGP = 0.0;
            dp[0] = dp[1] = 0.0;
            for(ii=0; ii<npElemPres; ii++)
            {
                b4 = presPrev[nodeNumsPres[ii]];

                presGP     += b4*Np[gp][ii];
                dp[0]      += b4*dNpdx[gp][ii];
                dp[1]      += b4*dNpdy[gp][ii];
            }


            dvol = elemVolGP[gp];


            for(ii=0; ii<npElemPres; ii++)
            {
                b1 = dNpdx[gp][ii]*dvol;
                b2 = dNpdy[gp][ii]*dvol;
                b4 = Np[gp][ii]*dvol;

                //FlocalPres(ii)  += ( b1*dp[0] + b2*dp[1] - b4*(rho/myTime.dt)*veloDiv );
                FlocalPres(ii)  -= b4*(rho/myTime.dt)*veloDiv;

                for(jj=0; jj<npElemPres; jj++)
                {
                    Kpp(ii, jj) += b1*dNpdx[gp][jj] + b2*dNpdy[gp][jj];
                }
            }

        } //gp

        // add contributions from boundary conditions

        //printMatrix(Kpp); printf("\n\n\n");
        //printVector(FlocalPres); printf("\n\n\n");

        forAssyVecPres = forAssyVecPresAll[ee];

        size1 = forAssyVecPres.size();

        //PetscPrintf(MPI_COMM_WORLD, "\n Applying boundary conditions %d \n ", ee);
        // applied pressure
        for(ii=0; ii<size1; ii++)
        {
            if(forAssyVecPres[ii] == -1)  // this DOF has a prescribed value
            {
                fact = presApplied[nodeNumsPres[ii]];

                // check if fact is zero. We don't need to
                // execute the for loop if fact is zero.
                if( abs(fact) > 1.0e-12)
                {
                    for(jj=0; jj<size1; jj++)
                    {
                        if( forAssyVecPres[jj] != -1 )
                        {
                            FlocalPres(jj) -= Kpp(jj, ii) * fact;
                        }
                    }
                }
            }
        } // for(ii=0...

        //PetscPrintf(MPI_COMM_WORLD, "\n Step 2 - Assembling  %d \n ", ee);
        // assemble matrices and vectors
        MatSetValues(solverPetscProjSchemeStep3->mtx,    size1, &(forAssyVecPres[0]), size1, &(forAssyVecPres[0]), &Kpp(0,0), ADD_VALUES);

        VecSetValues(solverPetscProjSchemeStep3->rhsVec, size1, &(forAssyVecPres[0]), &FlocalPres[0], ADD_VALUES);

    //} // if(elem_proc_id[ee] == this_proc_id)
    } //Element Loop


    // set Ditichlet BCs
    // set diagonal entries as 1.0 for the specified DOFs
    // replace the RHS with the value of the specified DOF
    double  value = 1.0;
    for(int ii=0; ii<dofs_specified_pres.size(); ii++)
    {
        row = dofs_specified_pres[ii];
        MatSetValue(solverPetscProjSchemeStep3->mtx, row, row, value, ADD_VALUES);

        VecSetValue(solverPetscProjSchemeStep3->rhsVec, row, presApplied[row], ADD_VALUES);
    }
    MPI_Barrier(MPI_COMM_WORLD);


    solverPetscProjSchemeStep3->currentStatus = ASSEMBLY_OK;

    PetscPrintf(MPI_COMM_WORLD, "Assembly done. Solving the matrix system. \n");

    if( solverPetscProjSchemeStep3->factoriseAndSolve() )
    {
        PetscPrintf(MPI_COMM_WORLD, " PETSc solver not converged. \n\n");
        return -1;
    }
    PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for PETSc solver = %f seconds \n\n", timerVal );


    /////////////////////////////////////////////////////////////////////////////
    // get the solution vector onto all the processors
    /////////////////////////////////////////////////////////////////////////////

    PetscScalar *arrayTempSoln;
    Vec            vecseq;
    VecScatter     ctx;

    VecScatterCreateToAll(solverPetscProjSchemeStep3->solnVec, &ctx, &vecseq);

    VecScatterBegin(ctx, solverPetscProjSchemeStep3->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(ctx,   solverPetscProjSchemeStep3->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);

    VecGetArray(vecseq, &arrayTempSoln);

    // update solution vector
    for(int ii=0; ii<presDOF; ii++)
    {
        //cout << ii << '\t' << arrayTempSoln[ii] << endl;
        phi[assyForSolnPres[ii]] = arrayTempSoln[ii];

        pres[assyForSolnPres[ii]] += arrayTempSoln[ii];
    }

    VecRestoreArray(vecseq, &arrayTempSoln);

    VecScatterDestroy(&ctx);
    VecDestroy(&vecseq);

    return 0;
}





int femINSmixedProjectionScheme::solveProjectionSchemeStep4()
{
    int  aa, ee, ii, jj, row, col, ind, size1, size2;
    int  gp, nGP, TI, TIp1, TIp2, TJ, TJp1, TJp2;

    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  fact, fact1, fact2, elemVol, param[2];
    double  xNode[50], yNode[50], veloMidGP[2], dphi[2], resi[2];

    vector<VectorXd>  Nv, dNvdx, dNvdy, Np, dNpdx, dNpdy;


    double  rho = config.rho;
    double  mu  = config.mu;

    bool axsy = false;

    vector<int> nodeNums, nodeNumsPres, globalDOFnums, forAssyVecVelo, forAssyVecPres, vecTempInt;
    vector<double>  gpts1, gpts2, gwts, elemVolGP;


    solverPetscProjSchemeStep4->zeroMtx();

    // loop over elements and compute matrix and residual
    PetscPrintf(MPI_COMM_WORLD, "\n Element loop \n\n");
    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
    //if(Mesh->elem_proc_id[ee] == this_mpi_proc)
    //{
        //cout << " ee = " << ee << endl;

        // calculate stiffness and residual
        //
        //
        nodeNums      = Mesh->elemConn[ee];
        nodeNumsPres  = nodeNumsPresAll[ee];
  
        //printVector(nodeNums);
        //printVector(globalDOFnums);

        npElemVelo = nodeNums.size();
        npElemPres = nodeNumsPres.size();

        for(ii=0;ii<npElemVelo;ii++)
        {
          xNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][0];
          yNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][1];
        }

        nGP      = getGaussPoints2D(npElemVelo, gpts1, gpts2, gwts);

        elShape  = getElementShape2D(npElemVelo);


        elemVolGP.resize(nGP);

        Nv.resize(nGP);
        dNvdx.resize(nGP);
        dNvdy.resize(nGP);

        Np.resize(nGP);
        dNpdx.resize(nGP);
        dNpdy.resize(nGP);

        elemVol=0.0;
        for(gp=0; gp<nGP; gp++)
        {
            Nv[gp].resize(npElemVelo);
            dNvdx[gp].resize(npElemVelo);
            dNvdy[gp].resize(npElemVelo);

            Np[gp].resize(npElemPres);
            dNpdx[gp].resize(npElemPres);
            dNpdy[gp].resize(npElemPres);

            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            // basis functions of pressure space
            computeBasisFunctions2D(false, elShape, npElemPres, param, xNode, yNode, &Np[gp][0], &dNpdx[gp][0], &dNpdy[gp][0], Jac);

            // basis functions of velocity space
            computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[gp][0], &dNvdx[gp][0], &dNvdy[gp][0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedProjectionScheme::calcStiffnessAndResidualLinearised2D' " << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;
            elemVolGP[gp] = dvol;

            elemVol += dvol;
        }//gp

        //cout << "volume = " << elemVol << endl;

        MatrixXdRM  Kuu(npElemVelo*ndim, npElemVelo*ndim);
        VectorXd    FlocalVelo(npElemVelo*ndim);

        Kuu.setZero();
        FlocalVelo.setZero();


        for(gp=0; gp<nGP; gp++)
        {

            veloMidGP[0] = veloMidGP[1] = 0.0;
            for(ii=0; ii<npElemVelo; ii++)
            {
                TI   = nodeNums[ii]*ndim;
                TIp1 = TI+1;

                b1 = veloMid2[TI];
                b2 = veloMid2[TIp1];

                veloMidGP[0] += b1*Nv[gp][ii];
                veloMidGP[1] += b2*Nv[gp][ii];
            }

            dphi[0] = dphi[1] = 0.0;
            for(ii=0; ii<npElemPres; ii++)
            {
                //b4 = pres[nodeNumsPres[ii]] - presPrev[nodeNumsPres[ii]];
                b4 = phi[nodeNumsPres[ii]];

                dphi[0] += b4*dNpdx[gp][ii];
                dphi[1] += b4*dNpdy[gp][ii];
            }

            resi[0] = veloMidGP[0] - dphi[0]*(myTime.dt/rho);
            resi[1] = veloMidGP[1] - dphi[1]*(myTime.dt/rho);

            dvol = elemVolGP[gp];


            for(ii=0; ii<npElemVelo; ii++)
            {
                TI   = ndim*ii;
                TIp1 = TI+1;

                b1 = dNvdx[gp][ii]*dvol;
                b2 = dNvdy[gp][ii]*dvol;
                b4 = Nv[gp][ii]*dvol;

                FlocalVelo(TI)   += (b4*resi[0]);
                FlocalVelo(TIp1) += (b4*resi[1]);

                for(jj=0; jj<npElemVelo; jj++)
                {
                    TJ   = ndim*jj;
                    TJp1 = TJ+1;

                    fact = b4*Nv[gp][jj];

                    Kuu(TI,   TJ)   += fact;
                    Kuu(TIp1, TJp1) += fact;
                }
            }

        } //gp

        // add contributions from boundary conditions

        //printMatrix(Kuu); printf("\n\n\n");
        //printVector(FlocalVelo); printf("\n\n\n");

        forAssyVecVelo = forAssyVecVeloAll[ee];
        globalDOFnums  = globalDOFnumsAll[ee];

        size1 = forAssyVecVelo.size();

        //PetscPrintf(MPI_COMM_WORLD, "\n Applying boundary conditions %d \n ", ee);
        // applied velocity dof
        for(ii=0; ii<size1; ii++)
        {
            //printVector(elems[ee]->forAssyVecVelo);
            //printVector(elems[ee]->globalDOFnums);

            if(forAssyVecVelo[ii] == -1) // this DOF has a prescibed value
            {
                fact = veloApplied[globalDOFnums[ii]];

                // check if fact is zero. We don't need to
                // execute the for loop if fact is zero.
                if( abs(fact) > 1.0e-12)
                {
                    for(jj=0; jj<size1; jj++)
                    {
                        if( forAssyVecVelo[jj] != -1 )
                        {
                            FlocalVelo(jj) -= Kuu(jj, ii) * fact;
                        }
                    }
                }
            }
        } // for(ii=0;)

        // assemble matrices and vectors
        MatSetValues(solverPetscProjSchemeStep4->mtx,    size1, &(forAssyVecVelo[0]), size1, &(forAssyVecVelo[0]), &Kuu(0,0), ADD_VALUES);

        VecSetValues(solverPetscProjSchemeStep4->rhsVec, size1, &(forAssyVecVelo[0]), &FlocalVelo[0], ADD_VALUES);

    //} // if(elem_proc_id[ee] == this_proc_id)
    } //Element Loop


    // set Ditichlet BCs
    // set diagonal entries as 1.0 for the specified DOFs
    // replace the RHS with the value of the specified DOF
    double  value = 1.0;
    for(int ii=0; ii<dofs_specified_velo.size(); ii++)
    {
        row = dofs_specified_velo[ii];
        MatSetValue(solverPetscProjSchemeStep4->mtx, row, row, value, ADD_VALUES);

        VecSetValue(solverPetscProjSchemeStep4->rhsVec, row, veloApplied[row], ADD_VALUES);
    }
    MPI_Barrier(MPI_COMM_WORLD);

    VecAssemblyBegin(solverPetscProjSchemeStep4->rhsVec);
    VecAssemblyEnd(solverPetscProjSchemeStep4->rhsVec);
    MPI_Barrier(MPI_COMM_WORLD);

    solverPetscProjSchemeStep4->currentStatus = ASSEMBLY_OK;

    PetscPrintf(MPI_COMM_WORLD, "Step3: Assembly done. Solving the matrix system. \n");

    if( solverPetscProjSchemeStep4->factoriseAndSolve() )
    {
        PetscPrintf(MPI_COMM_WORLD, " PETSc solver not converged. \n\n");
        return -1;
    }
    PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for PETSc solver = %f seconds \n\n", timerVal );


    /////////////////////////////////////////////////////////////////////////////
    // get the solution vector onto all the processors
    /////////////////////////////////////////////////////////////////////////////

    PetscScalar *arrayTempSoln;
    Vec            vecseq;
    VecScatter     ctx;

    VecScatterCreateToAll(solverPetscProjSchemeStep4->solnVec, &ctx, &vecseq);

    VecScatterBegin(ctx, solverPetscProjSchemeStep4->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(ctx,   solverPetscProjSchemeStep4->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);

    VecGetArray(vecseq, &arrayTempSoln);

    // update solution vector
    for(ii=0; ii<veloDOF; ii++)
    {
        velo[ii] = arrayTempSoln[ii];
    }

    VecRestoreArray(vecseq, &arrayTempSoln);
    //printVector(velo);

    VecScatterDestroy(&ctx);
    VecDestroy(&vecseq);

    return 0;
}
























