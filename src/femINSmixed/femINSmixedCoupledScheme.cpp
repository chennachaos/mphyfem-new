#include "femINSmixedCoupledScheme.h"
#include "util.h"
#include <chrono>
#include "KimMoinFlow.h"
#include "BasisFunctionsLagrange.h"
#include "MyTime.h"
#include "QuadratureUtil.h"
#include "stabilisationRoutines.h"


extern  MyTime  myTime;
extern  bool    debug;




femINSmixedCoupledScheme::femINSmixedCoupledScheme()
{
    SCHEME_TYPE = SCHEME_TYPE_IMPLICIT;

    stabilisationFactors[0] = 0.0; //SUPG
    stabilisationFactors[1] = 0.0; //PSPG
    stabilisationFactors[2] = 0.0; //LSIC

}





femINSmixedCoupledScheme::~femINSmixedCoupledScheme()
{

}




int  femINSmixedCoupledScheme::deallocatePetscObjects()
{
  solverPetsc->free();

  return 0;
}




int femINSmixedCoupledScheme::setSolver()
{
    //Eigen::initParallel();
    Eigen::setNbThreads(0);

    prepareMatrixPattern();

    solverPetsc = make_unique<SolverPetsc>();

    setSolverDataForFullyImplicit();

    return 0;
}





// set the off-diagonal terms for the solver
int femINSmixedCoupledScheme::setSolverDataForFullyImplicit()
{
    cout <<  " femINSmixedCoupledScheme::setSolverDataForFullyImplicit() ... STARTED " << endl;

    if(IB_MOVED)
      solverPetsc->free();

    int  ee, ii, jj, size1, size2, r, row, col, nsize;
    vector<int>  vecIntTemp(10);

    cout << " Total DOF   = " << '\t' << totalDOF << endl;

    vector<int> nodeNums, globalDOFnums, vecTemp, forAssyVec;

    vector<vector<int> > forAssyMat;
    vector<int>::iterator it;
    //vector<set<int> > forAssyMat;
    //set<int>::iterator it;

    forAssyMat.resize(ntotdofs_global);

    //for(ii=row_start; ii<=row_end; ii++)
      //forAssyMat[ii].reserve(500);

    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
      //if(Mesh->elem_proc_id[ee] == this_mpi_proc)
      //{
        size1 = globalDOFnumsAll[ee].size();
        size2 = forAssyVecPresAll[ee].size();

        //printVector(forAssyVecVeloAll[ee]);
        //printVector(forAssyVecPresAll[ee]);

        for(ii=0; ii<size1; ii++)
        {
          row = globalDOFnumsAll[ee][ii];

          if(row != -1)
          {
            //if(r >= row_start && r <= row_end)
            //{
            for(jj=0; jj<size1; jj++)
            {
              col = globalDOFnumsAll[ee][jj];

              if(col != -1)
              {
                forAssyMat[row].push_back(col);
              }
            }

            for(jj=0; jj<size2; jj++)
            {
              col = forAssyVecPresAll[ee][jj];

              if(col != -1)
              {
                col += veloDOF;

                forAssyMat[row].push_back(col);
                forAssyMat[col].push_back(row);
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
    for(ii=0; ii<dofs_specified_pres.size(); ii++)
    {
      r = veloDOF+dofs_specified_pres[ii];
      forAssyMat[r].push_back(r);
    }

    cout << " setSolverDataForFullyImplicit() ... adding matrix entries for Lambdas " << endl;

    
    int offset = veloDOF+presDOF;

    int elnum, bb, ime;

    if(lambdaDOF > 0)
    {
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
                row += (offset);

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



    PetscPrintf(MPI_COMM_WORLD, "\n\n Preparing matrix pattern DONE \n\n");
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);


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
    solverPetsc->initialise(ntotdofs_local, ntotdofs_global, diag_nnz, offdiag_nnz);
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

      errpetsc = MatSetValues(solverPetsc->mtx, size1, rows, size2, &vecTemp[0], Klocal, INSERT_VALUES);
    }

    errpetsc = MPI_Barrier(MPI_COMM_WORLD);


    solverPetsc->currentStatus = PATTERN_OK;

    errpetsc  = PetscFree(diag_nnz);   CHKERRQ(errpetsc);
    errpetsc  = PetscFree(offdiag_nnz);   CHKERRQ(errpetsc);

    cout <<  " femINSmixedCoupledScheme::setSolverDataForFullyImplicit() ... ENDED " << endl;

    return 0;
}





int femINSmixedCoupledScheme::updateIterStep()
{
  auto& coeffs = tisdata.coeffs;

  veloDot    = coeffs[9]*velo + coeffs[10]*veloPrev + coeffs[11]*veloPrev2 + coeffs[15]*veloDotPrev ;

  const  double  af = tisdata.alpha_f;
  const  double  am = tisdata.alpha_m;

  veloCur    = af*velo    + (1.0-af)*veloPrev; // velocity
  presCur    = af*pres    + (1.0-af)*presPrev; // pressure
  lambdasCur = af*lambdas + (1.0-af)*lambdasPrev; // Lagrange multipliers
  veloDotCur = am*veloDot + (1.0-am)*veloDotPrev;

  return 0;
}





int  femINSmixedCoupledScheme::saveSolution()
{
    veloPrev2   = veloPrev;
    veloPrev    = velo;
    veloDotPrev = veloDot;
    presPrev    = pres;
    lambdasPrev = lambdas;
    forcePrev   = force;

    return 0;
}



int femINSmixedCoupledScheme::reset()
{
    velo      = veloPrev;
    veloPrev  = veloPrev2;
    veloDot   = veloDotPrev;
    pres      = presPrev;
    lambdas   = lambdasPrev;
    force     = forcePrev;

    return 0;
}





int  femINSmixedCoupledScheme::solve()
{
    cout << " Solving with the Fully-Implicit Scheme " << endl;

    ///////////////////////////////////////////////////////////////

    int  stepsCompleted=1;
    int  aa, bb, ee, ii, jj, kk, count, row, col, ind, n1, n2, size1, size2, dof;
    bool convergedFlagPrev = false, convergedFlag=false;

    PetscScalar *arrayTempSoln;
    Vec            vecseq;
    VecScatter     ctx;

    VecScatterCreateToAll(solverPetsc->solnVec, &ctx, &vecseq);


    velo.resize(veloDOF);
    velo.setZero();

    veloPrev    = velo;
    veloPrev2   = velo;
    veloCur     = velo;
    veloPrev2   = velo;
    veloApplied = velo;

    veloDot     = velo;
    veloDotPrev = veloDot;
    veloDotCur  = veloDot;

    pres.resize(nNode_Pres);
    pres.setZero();

    presPrev    = pres;
    presPrev2   = pres;
    presCur     = pres;
    presApplied = pres;


    setInitialConditions();
    postProcess();
    //writeOutputData();
    calculateForces();

    //reacVec.resize(nNode_Velo*ndim+nNode_Pres);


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


        convergedFlagPrev = convergedFlag;
        convergedFlag = false;

        rhsNormPrev = rhsNorm = -1.0;

        // update Immersed Solids
        //updateImmersedSolid();

        // recompute matrix pattern and update the solver
        if(IB_MOVED)
        {
          prepareImmersedSolids();
          setSolverDataForFullyImplicit();
        }

        MPI_Barrier(MPI_COMM_WORLD);

        PetscPrintf(MPI_COMM_WORLD, " Iteration loop \n");
        for(int iter=1; iter<=config.solverparams.iterationsMax; iter++)
        {
            firstIteration = (iter == 1);

            // Compute the velocity and acceleration and the respective values at n+af, n+am
            updateIterStep();

            //printVector(veloDotCur);

            solverPetsc->zeroMtx();

            errpetsc = MPI_Barrier(MPI_COMM_WORLD);

            calcStiffnessAndResidual();

            errpetsc = MPI_Barrier(MPI_COMM_WORLD);

            addTractions();

            errpetsc = MPI_Barrier(MPI_COMM_WORLD);

            // set Ditichlet BCs
            // set diagonal entries as 1.0 for the specified DOFs
            // replace the RHS with the value of the specified DOF
            double  value = 1.0;
            for(int ii=0; ii<dofs_specified_velo.size(); ii++)
            {
              row = dofs_specified_velo[ii];
              MatSetValue(solverPetsc->mtx, row, row, value, ADD_VALUES);

              if(firstIteration)
                VecSetValue(solverPetsc->rhsVec, row, veloApplied[row], INSERT_VALUES);
              else
                VecSetValue(solverPetsc->rhsVec, row, 0.0, INSERT_VALUES);
            }

            for(int ii=0; ii<dofs_specified_pres.size(); ii++)
            {
              row = veloDOF + dofs_specified_pres[ii];
              MatSetValue(solverPetsc->mtx, row, row, value, ADD_VALUES);

              if(firstIteration)
                VecSetValue(solverPetsc->rhsVec, row, presApplied[assyForSolnPres[dofs_specified_pres[ii]]], INSERT_VALUES);
              else
                VecSetValue(solverPetsc->rhsVec, row, 0.0, INSERT_VALUES);
            }

            MPI_Barrier(MPI_COMM_WORLD);

            rhsNormPrev = rhsNorm;

            VecAssemblyBegin(solverPetsc->rhsVec);
            VecAssemblyEnd(solverPetsc->rhsVec);

            VecNorm(solverPetsc->rhsVec, NORM_2, &rhsNorm);
            solverPetsc->currentStatus = ASSEMBLY_OK;

            MPI_Barrier(MPI_COMM_WORLD);

            //VecView(solverPetsc->rhsVec, PETSC_VIEWER_STDOUT_WORLD);

            PetscPrintf(MPI_COMM_WORLD, " Iteration = %d  \t RHS norm = %E \n", iter, rhsNorm);

            if(rhsNorm < config.solverparams.abs_tol)
            {
                PetscPrintf(MPI_COMM_WORLD, " Solution converged below the specified tolerance. \n\n");

                convergedFlag = true;

                break;
            }
            else
            {
                PetscPrintf(MPI_COMM_WORLD, "Assembly done. Solving the matrix system. \n");

                timerVal = MPI_Wtime();
                if( solverPetsc->factoriseAndSolve() )
                {
                  PetscPrintf(MPI_COMM_WORLD, " PETSc solver not converged. \n\n");
                  return -1;
                }
                timerVal = MPI_Wtime() - timerVal;
                computerTimeSolver += timerVal;
                PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for PETSc solver = %f seconds \n\n", timerVal );

                /////////////////////////////////////////////////////////////////////////////
                // get the solution vector onto all the processors
                /////////////////////////////////////////////////////////////////////////////

                VecScatterBegin(ctx, solverPetsc->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);
                VecScatterEnd(ctx,   solverPetsc->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);

                VecGetArray(vecseq, &arrayTempSoln);

                // update solution vector
                for(ii=0; ii<veloDOF; ii++)
                {
                  velo[ii]   +=  arrayTempSoln[ii];
                }

                for(ii=0; ii<presDOF; ii++)
                {
                  pres[assyForSolnPres[ii]]   +=  arrayTempSoln[veloDOF+ii];
                }

                int offset = veloDOF + presDOF;

                for(ii=0; ii<lambdaDOF; ii++)
                {
                  lambdas[ii]   +=  arrayTempSoln[offset+ii];
                }

                VecRestoreArray(vecseq, &arrayTempSoln);
                //printVector(velo);
                //printf("\n\n");
                //printVector(pres);
                //printf("\n\n");
                //printVector(lambdas);
                //for(ii=0; ii<totalDOF_Lambda/2; ii++)
                    //cout << ii << '\t' << lambdas(2*ii) << '\t' << lambdas(2*ii+1) << endl;
                //printf("\n\n");
            }
        } //Iteration Loop

        // if the residual is converged, then save the DOFs vectors
        if( convergedFlag )
        {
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
        }
        else
        {
            myTime.cut();

            reset();
        }

    } //Time loop

    VecScatterDestroy(&ctx);
    VecDestroy(&vecseq);

    computerTimeTimeLoop = MPI_Wtime() - computerTimeTimeLoop;

    PetscPrintf(MPI_COMM_WORLD, "\n\n Simulation reached the specified final time or maximum steps specified ... \n\n\n");

    return 0;
}





int femINSmixedCoupledScheme::calcStiffnessAndResidual()
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n femINSmixedCoupledScheme::calcStiffnessAndResidual ... STARTED \n\n");

    int returnval=1;
    if(Mesh->getDimension() == 2)
      returnval = calcStiffnessAndResidualLinearised2D();
    else
      returnval = calcStiffnessAndResidualLinearised3D();

    PetscPrintf(MPI_COMM_WORLD, "\n\n femINSmixedCoupledScheme::calcStiffnessAndResidual ... ENDED \n\n");

    return returnval;
}




// This subroutine is for the implicit scheme.
int femINSmixedCoupledScheme::calcStiffnessAndResidualLinearised2D()
{
    int  aa, ee, ii, jj, row, col, ind, size1, size2;
    int  gp, nGP, TI, TIp1, TIp2, TJ, TJp1, TJp2;

    int  nsize_velo = rhsVecVelo.rows();
    int  nsize_pres = rhsVecPres.rows();

    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  pres, Da, Db, rad, urdr, urdr2, tau[3], CI=4.0;
    double  fact, fact1, fact2, elemVol, charlen, param[2];
    double  xNode[50], yNode[50];

    VectorXd  reacVec(nNode_Velo*ndim+nNode_Pres);

    VectorXd  res(3), res2(2), dp(2), Du(2), vel(2), velOld(2), velDot(2), bforce(2), gradTvel(2), rStab(3);
    VectorXd  velTemp(3);
    MatrixXdRM  Dj(2,3), grad(2,2), gradN(2,2), stress(2,2), gradOld(2,2);
    Dj.setZero();
    MatrixXdRM  matG(3,3);    matG.setZero();
    vector<VectorXd>  Nv, dNvdx, dNvdy, Np, dNpdx, dNpdy;


    double  rho = config.rho;
    double  mu  = config.mu;
    double  af  = tisdata.alpha_f;
    double  acceFact = tisdata.acceFact;
    bool    axsy = false;

    vector<int> nodeNums, nodeNumsPres, globalDOFnums, forAssyVecVelo, forAssyVecPres, vecTempInt;
    vector<double>  gpts1, gpts2, gwts, elemVolGP;


    // loop over elements and compute matrix and residual
    PetscPrintf(MPI_COMM_WORLD, "\n Element loop \n\n");
    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
    //if(Mesh->elem_proc_id[ee] == this_mpi_proc)
    //{
        //cout << " ee = " << ee << endl;

        nodeNums      = Mesh->elemConn[ee];
        nodeNumsPres  = nodeNumsPresAll[ee];

        //printVector(nodeNums);
        //printVector(nodeNumsPres);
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

            if(Jac < 0.0)
            {
              cout << " Jac 1 = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedCoupledScheme::calcStiffnessAndResidualLinearised2D' " << endl;
              exit(1);
            }

            // basis functions of velocity space
            computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[gp][0], &dNvdx[gp][0], &dNvdy[gp][0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac 2 = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedCoupledScheme::calcStiffnessAndResidualLinearised2D' " << endl;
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

        MatrixXdRM  Kuu(ind,ind), Kup(ind,npElemPres), Kpu(npElemPres,ind);
        VectorXd    FlocalVelo(ind), FlocalPres(npElemPres);

        Kuu.setZero();
        Kup.setZero();
        Kpu.setZero();
        FlocalVelo.setZero();
        FlocalPres.setZero();


        for(gp=0; gp<nGP; gp++)
        {
            // compute the gradient of velocity
            xx = 0.0; yy = 0.0;
            vel[0] = vel[1] = 0.0;
            velOld[0] = velOld[1] = 0.0;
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

                b1 = veloCur[TI];
                b2 = veloCur[TIp1];

                vel[0]     += b1*Nv[gp][ii];
                vel[1]     += b2*Nv[gp][ii];

                grad(0,0)  += b1*dNvdx[gp][ii];
                grad(0,1)  += b1*dNvdy[gp][ii];
                grad(1,0)  += b2*dNvdx[gp][ii];
                grad(1,1)  += b2*dNvdy[gp][ii];

                velDot[0] += veloDotCur[TI]  *Nv[gp][ii];
                velDot[1] += veloDotCur[TIp1]*Nv[gp][ii];
            }

            pres = 0.0;
            dp.setZero();
            for(ii=0; ii<npElemPres; ii++)
            {
                b4 = presCur[nodeNumsPres[ii]];

                pres       += b4*Np[gp][ii];
                dp[0]      += b4*dNpdx[gp][ii];
                dp[1]      += b4*dNpdy[gp][ii];
            }

            // this is pseudo-stress
            stress = mu*grad;
            stress(0,0) -= pres;
            stress(1,1) -= pres;

            bforce.setZero();
            if(config.bodyForce.timeFunction != -1)
            {
              double factor = config.timeFunctions[config.bodyForce.timeFunction]->getValue();
              bforce[0] = config.bodyForce.fx.getValue(xx, yy, 0.0, myTime.cur) * factor;
              bforce[1] = config.bodyForce.fy.getValue(xx, yy, 0.0, myTime.cur) * factor;
            }

            //gradTvel.setZero();
            gradTvel = gradOld*vel + grad*velOld - gradOld*velOld;

            res2(0) = rho*(velDot(0) + gradTvel(0) - bforce(0)) ;
            res2(1) = rho*(velDot(1) + gradTvel(1) - bforce(1)) ;

            rStab(0) = res2(0) - mu*Du(0) + dp(0);
            rStab(1) = res2(1) - mu*Du(1) + dp(1);

            dvol = elemVolGP[gp];

            velTemp(0) = velOld(0);
            velTemp(1) = velOld(1);
            velTemp(2) = 0.0;

            //evaluateStabParams_algo1(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
            //evaluateStabParams_algo2(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
            evaluateStabParams_algo3(velTemp, matG, myTime.dt, rho, mu, CI, tau);

            tau[0] *= stabilisationFactors[0];  // SUPG
            tau[1] *= stabilisationFactors[1];  // PSPG
            tau[2] *= stabilisationFactors[2];  // LSIC

            for(ii=0; ii<npElemVelo; ii++)
            {
                TI   = ndim*ii;
                TIp1 = TI+1;

                b1 = dNvdx[gp][ii]*dvol;
                b2 = dNvdy[gp][ii]*dvol;
                b4 = Nv[gp][ii]*dvol;

                b5 = mu*af*b1;
                b6 = mu*af*b2;
                b8 = af*b4;

                Da = rho*(velOld(0)*b1 + velOld(1)*b2)*tau[0];


                FlocalVelo(TI)   -= (b4*res2(0) + b1*stress(0,0) + b2*stress(0,1));
                FlocalVelo(TIp1) -= (b4*res2(1) + b1*stress(1,0) + b2*stress(1,1));

                // SUPG stabilisation terms
                FlocalVelo(TI)   -= Da*rStab(0);
                FlocalVelo(TIp1) -= Da*rStab(1);

                for(jj=0; jj<npElemVelo; jj++)
                {
                    TJ   = ndim*jj;
                    TJp1 = TJ+1;

                    fact2 = rho*acceFact*Nv[gp][jj];

                    // time acceleration term
                    fact = b4*fact2 ;

                    // diffusion term
                    fact += ( b5*dNvdx[gp][jj]+b6*dNvdy[gp][jj] );

                    Kuu(TI,   TJ)   += fact;
                    Kuu(TIp1, TJp1) += fact;

                    // convection term

                    gradN = gradOld*(rho*Nv[gp][jj]);

                    Db = rho*(velOld(0)*dNvdx[gp][jj] + velOld(1)*dNvdy[gp][jj]);

                    gradN(0,0) += Db;
                    gradN(1,1) += Db;

                    Kuu(TI,   TJ)   += (b8*gradN(0,0));
                    Kuu(TI,   TJp1) += (b8*gradN(0,1));
                    Kuu(TIp1, TJ)   += (b8*gradN(1,0));
                    Kuu(TIp1, TJp1) += (b8*gradN(1,1));


                    // SUPG and PSPG stabilisation terms
                    gradN *= af;

                    Dj(0,0) = gradN(0,0) + fact2;
                    Dj(0,1) = gradN(0,1);

                    Dj(1,0) = gradN(1,0);
                    Dj(1,1) = gradN(1,1) + fact2;

                    // SUPG
                    Kuu(TI, TJ)     += Da*Dj(0,0);
                    Kuu(TI, TJp1)   += Da*Dj(0,1);

                    Kuu(TIp1, TJ)   += Da*Dj(1,0);
                    Kuu(TIp1, TJp1) += Da*Dj(1,1);

                    // PSPG stabilisation
                    //Kup(TIp2, TJ)   += (b1*Dj(0,0) + b2*Dj(1,0))*tau[1];
                    //Kup(TIp2, TJp1) += (b1*Dj(0,1) + b2*Dj(1,1))*tau[1];
                    //Kup(TIp2, TJp2) += (b1*Dj(0,2) + b2*Dj(1,2))*tau[1];
                }

                // Kup pressure term
                for(jj=0; jj<npElemPres; jj++)
                {
                    Kup(TI,   jj) -= (b1*af*Np[gp][jj]);
                    Kup(TIp1, jj) -= (b2*af*Np[gp][jj]);

                    Dj(0,2) = af*dNpdx[gp][jj];
                    Dj(1,2) = af*dNpdy[gp][jj];

                    // SUPG
                    Kup(TI,   jj)   += Da*Dj(0,2);
                    Kup(TIp1, jj)   += Da*Dj(1,2);
                }
            }

            // Kpu, Kpp and Rp terms
            for(ii=0; ii<npElemPres; ii++)
            {
              b8 = Np[gp][ii]*dvol;

              FlocalPres(ii) -= (b8*grad.trace());

              for(jj=0; jj<npElemVelo; jj++)
              {
                 TJ   = 2*jj;
                 TJp1 = TJ+1;

                 Kpu(ii, TJ)   += (b8*dNvdx[gp][jj]);
                 Kpu(ii, TJp1) += (b8*dNvdy[gp][jj]);
              }
            }

        } //gp

        // add contributions from boundary conditions

        //printMatrix(Kuu); printf("\n\n\n");
        //printMatrix(Kup); printf("\n\n\n");
        //printMatrix(Kpu); printf("\n\n\n");
        //printVector(FlocalVelo); printf("\n\n\n");
        //printVector(FlocalPres); printf("\n\n\n");

        //forAssyVecVelo = forAssyVecAll[ee];
        forAssyVecVelo = forAssyVecVeloAll[ee];
        forAssyVecPres = forAssyVecPresAll[ee];
        globalDOFnums  = globalDOFnumsAll[ee];
        nodeNumsPres   = nodeNumsPresAll[ee];

        size1 = forAssyVecVelo.size();
        size2 = forAssyVecPres.size();

        //PetscPrintf(MPI_COMM_WORLD, "\n Applying boundary conditions %d \n ", ee);
        if(firstIteration)
        {
            // applied velocity dof
            for(ii=0; ii<size1; ii++)
            {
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

                      for(jj=0; jj<size2; jj++)
                      {
                        if( forAssyVecPres[jj] != -1 )
                        {
                            FlocalPres(jj) -= Kpu(jj, ii) * fact;
                        }
                      }
                    }
                }
            }

            // applied pressure
            for(ii=0; ii<size2; ii++)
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
                        if( forAssyVecVelo[jj] != -1 )
                        {
                            FlocalVelo(jj) -= Kup(jj, ii) * fact;
                        }
                      }
                    }
                }
            }
        } // if(firstIteration)

        // assemble matrices and vectors
        vecTempInt.resize(size2);
        for(ii=0; ii<size2; ii++)
          vecTempInt[ii] = veloDOF + forAssyVecPres[ii];

        MatSetValues(solverPetsc->mtx,    size1, &(forAssyVecVelo[0]), size1, &(forAssyVecVelo[0]), &Kuu(0,0), ADD_VALUES);
        MatSetValues(solverPetsc->mtx,    size1, &(forAssyVecVelo[0]), size2, &(vecTempInt[0]),     &Kup(0,0), ADD_VALUES);
        MatSetValues(solverPetsc->mtx,    size2, &(vecTempInt[0]),     size1, &(forAssyVecVelo[0]), &Kpu(0,0), ADD_VALUES);

        VecSetValues(solverPetsc->rhsVec, size1, &(forAssyVecVelo[0]), &FlocalVelo[0], ADD_VALUES);
        VecSetValues(solverPetsc->rhsVec, size2, &(vecTempInt[0]),     &FlocalPres[0], ADD_VALUES);

        // add to reaction vector
        //for(ii=0; ii<size1; ii++)
          //reacVec[globalDOFnums[ii]] += Flocal[ii];

    //} // if(elem_proc_id[ee] == this_proc_id)
    } //Element Loop


    cout << "Adding Lagrange multipliers " << endl;

    if(lambdaDOF > 0)
      applyInterfaceTerms2D();
      //applyInterfaceTerms2D_Penalty();

    return 0;
}





/*
// This is the subroutine for the semi-implicit scheme.
// To test if the scheme works by using the coupled matrix form
// before implementing an efficient version using Schur complement.
int femINSmixedCoupledScheme::calcStiffnessAndResidualLinearised2D()
{
    int  aa, ee, ii, jj, row, col, ind, size1, size2;
    int  gp, nGP, TI, TIp1, TIp2, TJ, TJp1, TJp2;

    int  nsize_velo = rhsVecVelo.rows();
    int  nsize_pres = rhsVecPres.rows();

    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  presGP, Da, Db, rad, urdr, urdr2, tau[3], CI=4.0;
    double  fact, fact1, fact2, elemVol, charlen, param[2];
    double  xNode[50], yNode[50];

    VectorXd  reacVec(nNode_Velo*ndim+nNode_Pres);

    VectorXd  res(3), res2(2), dp(2), Du(2), vel(2), velOld(2), velDot(2), force(2), gradTvel(2), rStab(3);
    VectorXd  velTemp(3);
    MatrixXdRM  Dj(2,3), grad(2,2), gradN(2,2), stress(2,2), gradOld(2,2);
    Dj.setZero();
    MatrixXdRM  matG(3,3);    matG.setZero();
    vector<VectorXd>  Nv, dNvdx, dNvdy, Np, dNpdx, dNpdy;


    double  rho = config.rho;
    double  mu  = config.mu;
    double  af  = td[2];
    double  acceFact = td[8];

    cout << " rho = " << rho << endl;
    cout << " mu = " << mu << endl;
    cout << " af = " << af << endl;
    cout << " acceFact = " << acceFact << endl;

    bool axsy = false;

    vector<int> nodeNums, nodeNumsPres, globalDOFnums, forAssyVecVelo, forAssyVecPres, vecTempInt;
    vector<double>  gpts1, gpts2, gwts, elemVolGP;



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
        //printVector(nodeNumsPres);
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
        //elShape  = ELEM_SHAPE_TRIA_BERNSTEIN;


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

            if(Jac < 0.0)
            {
              cout << " Jac 1 = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedCoupledScheme::calcStiffnessAndResidualLinearised2D' " << endl;
              exit(1);
            }

            // basis functions of velocity space
            computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[gp][0], &dNvdx[gp][0], &dNvdy[gp][0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac 2 = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedCoupledScheme::calcStiffnessAndResidualLinearised2D' " << endl;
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

        MatrixXdRM  Kuu(ind,ind), Kup(ind,npElemPres), Kpu(npElemPres,ind);
        VectorXd    FlocalVelo(ind), FlocalPres(npElemPres);

        Kuu.setZero();
        Kup.setZero();
        Kpu.setZero();
        FlocalVelo.setZero();
        FlocalPres.setZero();

        force.setZero();
        if(bodyForceTimeFunction > -1)
        {
          force[0] = bodyForce[0]*timeFunctions[bodyForceTimeFunction]->getValue();
          force[1] = bodyForce[1]*timeFunctions[bodyForceTimeFunction]->getValue();
        }

        for(gp=0; gp<nGP; gp++)
        {
            // compute the gradient of velocity
            xx = 0.0; yy = 0.0;
            vel[0] = vel[1] = 0.0;
            velOld[0] = velOld[1] = 0.0;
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

                b1 = velo[TI];
                b2 = velo[TIp1];

                vel[0]     += b1*Nv[gp][ii];
                vel[1]     += b2*Nv[gp][ii];

                grad(0,0)  += b1*dNvdx[gp][ii];
                grad(0,1)  += b1*dNvdy[gp][ii];
                grad(1,0)  += b2*dNvdx[gp][ii];
                grad(1,1)  += b2*dNvdy[gp][ii];

                velDot[0] += veloDotCur[TI]  *Nv[gp][ii];
                velDot[1] += veloDotCur[TIp1]*Nv[gp][ii];
            }

            presGP = 0.0;
            dp.setZero();
            for(ii=0; ii<npElemPres; ii++)
            {
                b4 = pres[nodeNumsPres[ii]];

                presGP     += b4*Np[gp][ii];
                dp[0]      += b4*dNpdx[gp][ii];
                dp[1]      += b4*dNpdy[gp][ii];
            }

            // this is pseudo-stress
            stress = mu*gradOld;
            stress(0,0) -= presGP;
            stress(1,1) -= presGP;


            //gradTvel.setZero();
            gradTvel = gradOld*velOld;
            gradTvel.setZero();

            res2(0) = rho*(velDot(0) + gradTvel(0) - force(0)) ;
            res2(1) = rho*(velDot(1) + gradTvel(1) - force(1)) ;

            rStab(0) = res2(0) - mu*Du(0) + dp(0);
            rStab(1) = res2(1) - mu*Du(1) + dp(1);

            dvol = elemVolGP[gp];

            velTemp(0) = velOld(0);
            velTemp(1) = velOld(1);
            velTemp(2) = 0.0;

            //evaluateStabParams_algo1(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
            //evaluateStabParams_algo2(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
            //evaluateStabParams_algo3(velTemp, matG, myTime.dt, rho, mu, CI, tau);

            //tau[0] *= stabilisationFactors[0];  // SUPG
            //tau[1] *= stabilisationFactors[1];  // PSPG
            //tau[2] *= stabilisationFactors[2];  // LSIC

            for(ii=0; ii<npElemVelo; ii++)
            {
                TI   = ndim*ii;
                TIp1 = TI+1;

                b1 = dNvdx[gp][ii]*dvol;
                b2 = dNvdy[gp][ii]*dvol;
                b4 = Nv[gp][ii]*dvol;


                FlocalVelo(TI)   -= (b4*res2(0) + b1*stress(0,0) + b2*stress(0,1));
                FlocalVelo(TIp1) -= (b4*res2(1) + b1*stress(1,0) + b2*stress(1,1));


                for(jj=0; jj<npElemVelo; jj++)
                {
                    TJ   = ndim*jj;
                    TJp1 = TJ+1;

                    fact2 = rho*acceFact*Nv[gp][jj];

                    // time acceleration term
                    fact = b4*fact2 ;

                    Kuu(TI,   TJ)   += fact;
                    Kuu(TIp1, TJp1) += fact;
                }

                // Kup pressure term
                for(jj=0; jj<npElemPres; jj++)
                {
                    Kup(TI,   jj) -= (b1*Np[gp][jj]);
                    Kup(TIp1, jj) -= (b2*Np[gp][jj]);
                }
            }

            // Kpu, Kpp and Rp terms
            for(ii=0; ii<npElemPres; ii++)
            {
              b8 = Np[gp][ii]*dvol;

              FlocalPres(ii) -= (b8*grad.trace());

              for(jj=0; jj<npElemVelo; jj++)
              {
                 TJ   = 2*jj;
                 TJp1 = TJ+1;

                 Kpu(ii, TJ)   += (b8*dNvdx[gp][jj]);
                 Kpu(ii, TJp1) += (b8*dNvdy[gp][jj]);
              }
            }

        } //gp

        // add contributions from boundary conditions

        //printMatrix(Kuu); printf("\n\n\n");
        //printMatrix(Kup); printf("\n\n\n");
        //printMatrix(Kpu); printf("\n\n\n");
        //printVector(FlocalVelo); printf("\n\n\n");
        //printVector(FlocalPres); printf("\n\n\n");

        //forAssyVecVelo = forAssyVecAll[ee];
        forAssyVecVelo = forAssyVecVeloAll[ee];
        forAssyVecPres = forAssyVecPresAll[ee];
        globalDOFnums  = globalDOFnumsAll[ee];
        nodeNumsPres   = nodeNumsPresAll[ee];

        size1 = forAssyVecVelo.size();
        size2 = forAssyVecPres.size();

        //PetscPrintf(MPI_COMM_WORLD, "\n Applying boundary conditions %d \n ", ee);
        if(firstIteration)
        {
            // applied velocity dof
            for(ii=0; ii<size1; ii++)
            {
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

                      for(jj=0; jj<size2; jj++)
                      {
                        if( forAssyVecPres[jj] != -1 )
                        {
                            FlocalPres(jj) -= Kpu(jj, ii) * fact;
                        }
                      }
                    }
                }
            }

            // applied pressure
            for(ii=0; ii<size2; ii++)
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
                        if( forAssyVecVelo[jj] != -1 )
                        {
                            FlocalVelo(jj) -= Kup(jj, ii) * fact;
                        }
                      }
                    }
                }
            }
        } // if(firstIteration)

        //printVector(FlocalVelo);
        //printVector(FlocalPres);

        // assemble matrices and vectors
        vecTempInt.resize(size2);
        for(ii=0; ii<size2; ii++)
          vecTempInt[ii] = veloDOF + forAssyVecPres[ii];

        MatSetValues(solverPetsc->mtx,    size1, &(forAssyVecVelo[0]), size1, &(forAssyVecVelo[0]), &Kuu(0,0), ADD_VALUES);
        MatSetValues(solverPetsc->mtx,    size1, &(forAssyVecVelo[0]), size2, &(vecTempInt[0]),     &Kup(0,0), ADD_VALUES);
        MatSetValues(solverPetsc->mtx,    size2, &(vecTempInt[0]),     size1, &(forAssyVecVelo[0]), &Kpu(0,0), ADD_VALUES);

        VecSetValues(solverPetsc->rhsVec, size1, &(forAssyVecVelo[0]), &FlocalVelo[0], ADD_VALUES);
        VecSetValues(solverPetsc->rhsVec, size2, &(vecTempInt[0]),     &FlocalPres[0], ADD_VALUES);

        // add to reaction vector
        //for(ii=0; ii<size1; ii++)
          //reacVec[globalDOFnums[ii]] += Flocal[ii];

    //} // if(elem_proc_id[ee] == this_proc_id)
    } //Element Loop


    cout << "Adding Lagrange multipliers " << endl;

    if(lambdaDOF > 0)
      applyInterfaceTerms2D();
      //applyInterfaceTerms2D_Penalty();

    return 0;
}
*/






int femINSmixedCoupledScheme::calcStiffnessAndResidualLinearised3D()
{
  int  aa, ee, ii, jj, row, col, ind, size1, size2;
  int  gp, nGP, TI, TIp1, TIp2, TJ, TJp1, TJp2;

  int  nsize_velo = rhsVecVelo.rows();
  int  nsize_pres = rhsVecPres.rows();

  ElementShape  elShape;

  double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, zz, Jac;
  double  pres, Da, Db, rad, urdr, urdr2, tau[3], CI=7.0;
  double  fact, fact1, fact2, elemVol, charlen, param[3];
  double  xNode[50], yNode[50], zNode[50];

  VectorXd  reacVec(nNode_Velo*ndim+nNode_Pres);

  VectorXd  res(3), res2(3), dp(3), Du(3), vel(3), velOld(3), velDot(3), bforce(3), gradTvel(3), rStab(4);
  VectorXd  velTemp(3);
  MatrixXdRM  Dj(3,4), grad(3,3), gradN(3,3), stress(3,3), gradOld(3,3);
  Dj.setZero();
  MatrixXdRM  matG(3,3);    matG.setZero();
  vector<VectorXd>  Nv, dNvdx, dNvdy, dNvdz, Np, dNpdx, dNpdy, dNpdz;


  double  rho = config.rho;
  double  mu  = config.mu;
  double  af  = tisdata.alpha_f;
  double  acceFact = tisdata.acceFact;

  vector<int> nodeNums, nodeNumsPres, globalDOFnums, forAssyVecVelo, forAssyVecPres, vecTempInt;
  vector<double>  gpts1, gpts2, gpts3, gwts, elemVolGP;


  // loop over elements and compute matrix and residual
  PetscPrintf(MPI_COMM_WORLD, "\n Element loop \n\n");
  for(ee=0; ee<Mesh->nElem_global; ee++)
  {
  //if(Mesh->elem_proc_id[ee] == this_mpi_proc)
  //{
      //cout << " ee = " << ee << endl;

      nodeNums      = Mesh->elemConn[ee];
      nodeNumsPres  = nodeNumsPresAll[ee];

      //printVector(nodeNums);
      //printVector(nodeNumsPres);
      //printVector(globalDOFnums);

      npElemVelo = nodeNums.size();
      npElemPres = nodeNumsPres.size();

      for(ii=0;ii<npElemVelo;ii++)
      {
        xNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][0];
        yNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][1];
        zNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][2];
      }

      nGP      = getGaussPoints3D(npElemVelo, gpts1, gpts2, gpts3, gwts);
      elShape  = getElementShape3D(npElemVelo);

      elemVolGP.resize(nGP);

      Nv.resize(nGP);
      dNvdx.resize(nGP);
      dNvdy.resize(nGP);
      dNvdz.resize(nGP);

      Np.resize(nGP);
      dNpdx.resize(nGP);
      dNpdy.resize(nGP);
      dNpdz.resize(nGP);

      elemVol=0.0;
      for(gp=0; gp<nGP; gp++)
      {
          Nv[gp].resize(npElemVelo);
          dNvdx[gp].resize(npElemVelo);
          dNvdy[gp].resize(npElemVelo);
          dNvdz[gp].resize(npElemVelo);

          Np[gp].resize(npElemPres);
          dNpdx[gp].resize(npElemPres);
          dNpdy[gp].resize(npElemPres);
          dNpdz[gp].resize(npElemPres);

          param[0] = gpts1[gp];
          param[1] = gpts2[gp];
          param[2] = gpts3[gp];

          // basis functions of pressure space
          computeBasisFunctions3D(false, elShape, npElemPres, param, xNode, yNode, zNode, &Np[gp][0], &dNpdx[gp][0], &dNpdy[gp][0], &dNpdz[gp][0], Jac);

          if(Jac < 0.0)
          {
            cout << " Jac 1 = " << Jac << endl;
            cout << " Negative Jacobian in 'femINSmixedCoupledScheme::calcStiffnessAndResidualLinearised3D' " << endl;
            exit(1);
          }

          // basis functions of velocity space
          computeBasisFunctions3D(false, elShape, npElemVelo, param, xNode, yNode, zNode, &Nv[gp][0], &dNvdx[gp][0], &dNvdy[gp][0], &dNvdz[gp][0], Jac);

          if(Jac < 0.0)
          {
            cout << " Jac 2 = " << Jac << endl;
            cout << " Negative Jacobian in 'femINSmixedCoupledScheme::calcStiffnessAndResidualLinearised3D' " << endl;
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
      matG(2,2) = fact;

      ind = npElemVelo*ndim;

      MatrixXdRM  Kuu(ind,ind), Kup(ind,npElemPres), Kpu(npElemPres,ind);
      VectorXd    FlocalVelo(ind), FlocalPres(npElemPres);

      Kuu.setZero();
      Kup.setZero();
      Kpu.setZero();
      FlocalVelo.setZero();
      FlocalPres.setZero();


      for(gp=0; gp<nGP; gp++)
      {
          // compute the gradient of velocity
          xx = 0.0; yy = 0.0; zz = 0.0;
          vel.setZero();
          velOld.setZero();
          velDot.setZero();
          grad.setZero();
          gradOld.setZero();
          Du.setZero();

          for(ii=0; ii<npElemVelo; ii++)
          {
              xx += xNode[ii]*Nv[gp][ii];
              yy += yNode[ii]*Nv[gp][ii];
              zz += zNode[ii]*Nv[gp][ii];

              TI   = nodeNums[ii]*ndim;
              TIp1 = TI+1;
              TIp2 = TI+2;

              b1 = veloPrev[TI];
              b2 = veloPrev[TIp1];
              b3 = veloPrev[TIp2];

              velOld[0] += b1*Nv[gp][ii];
              velOld[1] += b2*Nv[gp][ii];
              velOld[2] += b3*Nv[gp][ii];

              gradOld(0,0) += b1*dNvdx[gp][ii];
              gradOld(0,1) += b1*dNvdy[gp][ii];
              gradOld(0,2) += b1*dNvdz[gp][ii];

              gradOld(1,0) += b2*dNvdx[gp][ii];
              gradOld(1,1) += b2*dNvdy[gp][ii];
              gradOld(1,2) += b2*dNvdz[gp][ii];

              gradOld(2,0) += b3*dNvdx[gp][ii];
              gradOld(2,1) += b3*dNvdy[gp][ii];
              gradOld(2,2) += b3*dNvdz[gp][ii];

              b1 = veloCur[TI];
              b2 = veloCur[TIp1];
              b3 = veloCur[TIp2];

              vel[0]     += b1*Nv[gp][ii];
              vel[1]     += b2*Nv[gp][ii];
              vel[2]     += b3*Nv[gp][ii];

              grad(0,0)  += b1*dNvdx[gp][ii];
              grad(0,1)  += b1*dNvdy[gp][ii];
              grad(0,2)  += b1*dNvdz[gp][ii];

              grad(1,0)  += b2*dNvdx[gp][ii];
              grad(1,1)  += b2*dNvdy[gp][ii];
              grad(1,2)  += b2*dNvdz[gp][ii];

              grad(2,0)  += b3*dNvdx[gp][ii];
              grad(2,1)  += b3*dNvdy[gp][ii];
              grad(2,2)  += b3*dNvdz[gp][ii];

              velDot[0] += veloDotCur[TI]  *Nv[gp][ii];
              velDot[1] += veloDotCur[TIp1]*Nv[gp][ii];
              velDot[2] += veloDotCur[TIp2]*Nv[gp][ii];
          }

          pres = 0.0;
          dp.setZero();
          for(ii=0; ii<npElemPres; ii++)
          {
              b4 = presCur[nodeNumsPres[ii]];

              pres       += b4*Np[gp][ii];
              dp[0]      += b4*dNpdx[gp][ii];
              dp[1]      += b4*dNpdy[gp][ii];
              dp[2]      += b4*dNpdz[gp][ii];
          }

          // this is pseudo-stress
          stress = mu*grad;
          stress(0,0) -= pres;
          stress(1,1) -= pres;
          stress(2,2) -= pres;

          bforce.setZero();
          if(config.bodyForce.timeFunction != -1)
          {
            double factor = config.timeFunctions[config.bodyForce.timeFunction]->getValue();
            bforce[0] = config.bodyForce.fx.getValue(xx, yy, 0.0, myTime.cur) * factor;
            bforce[1] = config.bodyForce.fy.getValue(xx, yy, 0.0, myTime.cur) * factor;
            bforce[2] = config.bodyForce.fz.getValue(xx, yy, 0.0, myTime.cur) * factor;
          }
          //gradTvel.setZero();
          gradTvel = gradOld*vel + grad*velOld - gradOld*velOld;

          res2(0) = rho*(velDot(0) + gradTvel(0) - bforce(0)) ;
          res2(1) = rho*(velDot(1) + gradTvel(1) - bforce(1)) ;
          res2(2) = rho*(velDot(2) + gradTvel(2) - bforce(2)) ;

          //printVector(Nv[gp]);
          //printVector(vel);
          //printVector(velOld);
          //printVector(gradTvel);
          //printVector(bforce);
          //printVector(velDot);
          //printVector(res2);

          rStab(0) = res2(0) - mu*Du(0) + dp(0);
          rStab(1) = res2(1) - mu*Du(1) + dp(1);
          rStab(2) = res2(2) - mu*Du(2) + dp(2);

          dvol = elemVolGP[gp];

          velTemp(0) = velOld(0);
          velTemp(1) = velOld(1);
          velTemp(2) = velOld(2);

          //evaluateStabParams_algo1(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
          //evaluateStabParams_algo2(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
          //evaluateStabParams_algo3(velTemp, matG, myTime.dt, rho, mu, CI, tau);

          //tau[0] *= stabilisationFactors[0];  // SUPG
          //tau[1] *= stabilisationFactors[1];  // PSPG
          //tau[2] *= stabilisationFactors[2];  // LSIC

          for(ii=0; ii<npElemVelo; ii++)
          {
              TI   = ndim*ii;
              TIp1 = TI+1;
              TIp2 = TI+2;

              b1 = dNvdx[gp][ii]*dvol;
              b2 = dNvdy[gp][ii]*dvol;
              b3 = dNvdz[gp][ii]*dvol;
              b4 = Nv[gp][ii]*dvol;

              b5 = mu*af*b1;
              b6 = mu*af*b2;
              b7 = mu*af*b3;
              b8 = af*b4;

              Da = rho*(velOld(0)*b1 + velOld(1)*b2 + velOld(2)*b3)*tau[0];


              FlocalVelo(TI)   -= (b4*res2(0) + b1*stress(0,0) + b2*stress(0,1) + b3*stress(0,2));
              FlocalVelo(TIp1) -= (b4*res2(1) + b1*stress(1,0) + b2*stress(1,1) + b3*stress(1,2));
              FlocalVelo(TIp2) -= (b4*res2(2) + b1*stress(2,0) + b2*stress(2,1) + b3*stress(2,2));

              // SUPG stabilisation terms
              //FlocalVelo(TI)   -= Da*rStab(0);
              //FlocalVelo(TIp1) -= Da*rStab(1);
              //FlocalVelo(TIp2) -= Da*rStab(2);

              for(jj=0; jj<npElemVelo; jj++)
              {
                  TJ   = ndim*jj;
                  TJp1 = TJ+1;
                  TJp2 = TJ+2;

                  fact2 = rho*acceFact*Nv[gp][jj];

                  // time acceleration term
                  fact = b4*fact2 ;

                  // diffusion term
                  fact += ( b5*dNvdx[gp][jj]+b6*dNvdy[gp][jj]+b7*dNvdz[gp][jj] );

                  Kuu(TI,   TJ)   += fact;
                  Kuu(TIp1, TJp1) += fact;
                  Kuu(TIp2, TJp2) += fact;

                  // convection term
                  gradN = gradOld*(rho*Nv[gp][jj]);

                  Db = rho*(velOld(0)*dNvdx[gp][jj] + velOld(1)*dNvdy[gp][jj] + velOld(2)*dNvdz[gp][jj]);

                  gradN(0,0) += Db;
                  gradN(1,1) += Db;
                  gradN(2,2) += Db;

                  Kuu(TI,   TJ)   += (b8*gradN(0,0));
                  Kuu(TI,   TJp1) += (b8*gradN(0,1));
                  Kuu(TI,   TJp2) += (b8*gradN(0,2));

                  Kuu(TIp1, TJ)   += (b8*gradN(1,0));
                  Kuu(TIp1, TJp1) += (b8*gradN(1,1));
                  Kuu(TIp1, TJp2) += (b8*gradN(1,2));

                  Kuu(TIp2, TJ)   += (b8*gradN(2,0));
                  Kuu(TIp2, TJp1) += (b8*gradN(2,1));
                  Kuu(TIp2, TJp2) += (b8*gradN(2,2));

                  // SUPG and PSPG stabilisation terms
                  gradN *= af;

                  Dj(0,0) = gradN(0,0) + fact2;
                  Dj(0,1) = gradN(0,1);
                  Dj(0,2) = gradN(0,2);

                  Dj(1,0) = gradN(1,0);
                  Dj(1,1) = gradN(1,1) + fact2;
                  Dj(1,2) = gradN(1,2);

                  Dj(2,0) = gradN(2,0);
                  Dj(2,1) = gradN(2,1);
                  Dj(2,2) = gradN(2,2) + fact2;

                  // SUPG
                  Kuu(TI, TJ)     += Da*Dj(0,0);
                  Kuu(TI, TJp1)   += Da*Dj(0,1);
                  Kuu(TI, TJp2)   += Da*Dj(0,2);

                  Kuu(TIp1, TJ)   += Da*Dj(1,0);
                  Kuu(TIp1, TJp1) += Da*Dj(1,1);
                  Kuu(TIp1, TJp2) += Da*Dj(1,2);

                  Kuu(TIp2, TJ)   += Da*Dj(2,0);
                  Kuu(TIp2, TJp1) += Da*Dj(2,1);
                  Kuu(TIp2, TJp2) += Da*Dj(2,2);

                  // PSPG stabilisation
                  //Kup(TIp2, TJ)   += (b1*Dj(0,0) + b2*Dj(1,0))*tau[1];
                  //Kup(TIp2, TJp1) += (b1*Dj(0,1) + b2*Dj(1,1))*tau[1];
                  //Kup(TIp2, TJp2) += (b1*Dj(0,2) + b2*Dj(1,2))*tau[1];
              }

              // Kup pressure term
              for(jj=0; jj<npElemPres; jj++)
              {
                  Kup(TI,   jj) -= (b1*af*Np[gp][jj]);
                  Kup(TIp1, jj) -= (b2*af*Np[gp][jj]);
                  Kup(TIp2, jj) -= (b3*af*Np[gp][jj]);

                  Dj(0,2) = af*dNpdx[gp][jj];
                  Dj(1,2) = af*dNpdy[gp][jj];
                  Dj(2,2) = af*dNpdz[gp][jj];

                  // SUPG
                  Kup(TI,   jj)   += Da*Dj(0,2);
                  Kup(TIp1, jj)   += Da*Dj(1,2);
                  Kup(TIp2, jj)   += Da*Dj(2,2);
              }
          }

          // Kpu, Kpp and Rp terms
          for(ii=0; ii<npElemPres; ii++)
          {
            b8 = Np[gp][ii]*dvol;

            FlocalPres(ii) -= (b8*grad.trace());

            for(jj=0; jj<npElemVelo; jj++)
            {
               TJ   = ndim*jj;
               TJp1 = TJ+1;
               TJp2 = TJ+2;

               Kpu(ii, TJ)   += (b8*dNvdx[gp][jj]);
               Kpu(ii, TJp1) += (b8*dNvdy[gp][jj]);
               Kpu(ii, TJp2) += (b8*dNvdz[gp][jj]);
            }
          }

      } //gp

      // add contributions from boundary conditions

      //printMatrix(Kuu); printf("\n\n\n");
      //printMatrix(Kup); printf("\n\n\n");
      //printMatrix(Kpu); printf("\n\n\n");
      //printVector(FlocalVelo); printf("\n\n\n");
      //printVector(FlocalPres); printf("\n\n\n");

      forAssyVecVelo = forAssyVecVeloAll[ee];
      forAssyVecPres = forAssyVecPresAll[ee];
      globalDOFnums  = globalDOFnumsAll[ee];
      nodeNumsPres   = nodeNumsPresAll[ee];

      size1 = forAssyVecVelo.size();
      size2 = forAssyVecPres.size();

      //PetscPrintf(MPI_COMM_WORLD, "\n Applying boundary conditions %d \n ", ee);
      if(firstIteration)
      {
          // applied velocity dof
          for(ii=0; ii<size1; ii++)
          {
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

                    for(jj=0; jj<size2; jj++)
                    {
                      if( forAssyVecPres[jj] != -1 )
                      {
                          FlocalPres(jj) -= Kpu(jj, ii) * fact;
                      }
                    }
                  }
              }
          }

          // applied pressure
          for(ii=0; ii<size2; ii++)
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
                      if( forAssyVecVelo[jj] != -1 )
                      {
                          FlocalVelo(jj) -= Kup(jj, ii) * fact;
                      }
                    }
                  }
              }
          }
      } // if(firstIteration)

      // assemble matrices and vectors
      vecTempInt.resize(size2);
      for(ii=0; ii<size2; ii++)
        vecTempInt[ii] = veloDOF + forAssyVecPres[ii];

      MatSetValues(solverPetsc->mtx,    size1, &(forAssyVecVelo[0]), size1, &(forAssyVecVelo[0]), &Kuu(0,0), ADD_VALUES);
      MatSetValues(solverPetsc->mtx,    size1, &(forAssyVecVelo[0]), size2, &(vecTempInt[0]),     &Kup(0,0), ADD_VALUES);
      MatSetValues(solverPetsc->mtx,    size2, &(vecTempInt[0]),     size1, &(forAssyVecVelo[0]), &Kpu(0,0), ADD_VALUES);

      VecSetValues(solverPetsc->rhsVec, size1, &(forAssyVecVelo[0]), &FlocalVelo[0], ADD_VALUES);
      VecSetValues(solverPetsc->rhsVec, size2, &(vecTempInt[0]),     &FlocalPres[0], ADD_VALUES);

      // add to reaction vector
      //for(ii=0; ii<size1; ii++)
        //reacVec[globalDOFnums[ii]] += Flocal[ii];

  //} // if(elem_proc_id[ee] == this_proc_id)
  } //Element Loop


  cout << "Adding Lagrange multipliers " << endl;

  if(lambdaDOF > 0)
    applyInterfaceTerms3D();
    //applyInterfaceTerms2D_Penalty();

    return 0;
}








int  femINSmixedCoupledScheme::solveStep()
{
    cout << " femINSmixedCoupledScheme::solveStep() " << endl;

    int  aa, bb, ee, ii, jj, kk, count, row, col, ind, n1, n2, size1, size2, dof;
    bool convergedFlagPrev = false, convergedFlag=false;


    PetscScalar *arrayTempSoln;
    Vec            vecseq;
    VecScatter     ctx;

    VecScatterCreateToAll(solverPetsc->solnVec, &ctx, &vecseq);

        convergedFlagPrev = convergedFlag = false;

        rhsNormPrev = rhsNorm = -1.0;

        // update Immersed Solids
        //updateImmersedSolid();

        // recompute matrix pattern and update the solver
        if(IB_MOVED)
        {
          prepareImmersedSolids();
          setSolverDataForFullyImplicit();
        }

        MPI_Barrier(MPI_COMM_WORLD);

        PetscPrintf(MPI_COMM_WORLD, " Iteration loop \n");
        for(int iter=1; iter<=config.solverparams.iterationsMax; iter++)
        {
            firstIteration = (iter == 1);

            // Compute the velocity and acceleration and the respective values at n+af, n+am
            updateIterStep();

            solverPetsc->zeroMtx();

            errpetsc = MPI_Barrier(MPI_COMM_WORLD);

            calcStiffnessAndResidual();

            errpetsc = MPI_Barrier(MPI_COMM_WORLD);

            addTractions();

            errpetsc = MPI_Barrier(MPI_COMM_WORLD);

            // set Ditichlet BCs
            // set diagonal entries as 1.0 for the specified DOFs
            // replace the RHS with the value of the specified DOF
            double  value = 1.0;
            for(int ii=0; ii<dofs_specified_velo.size(); ii++)
            {
              row = dofs_specified_velo[ii];
              MatSetValue(solverPetsc->mtx, row, row, value, ADD_VALUES);

              if(firstIteration)
                VecSetValue(solverPetsc->rhsVec, row, veloApplied[row], INSERT_VALUES);
              else
                VecSetValue(solverPetsc->rhsVec, row, 0.0, INSERT_VALUES);
            }

            for(int ii=0; ii<dofs_specified_pres.size(); ii++)
            {
              row = veloDOF + dofs_specified_pres[ii];
              MatSetValue(solverPetsc->mtx, row, row, value, ADD_VALUES);

              if(firstIteration)
                VecSetValue(solverPetsc->rhsVec, row, presApplied[assyForSolnPres[dofs_specified_pres[ii]]], INSERT_VALUES);
              else
                VecSetValue(solverPetsc->rhsVec, row, 0.0, INSERT_VALUES);
            }

            MPI_Barrier(MPI_COMM_WORLD);

            rhsNormPrev = rhsNorm;

            VecAssemblyBegin(solverPetsc->rhsVec);
            VecAssemblyEnd(solverPetsc->rhsVec);

            VecNorm(solverPetsc->rhsVec, NORM_2, &rhsNorm);
            solverPetsc->currentStatus = ASSEMBLY_OK;

            MPI_Barrier(MPI_COMM_WORLD);

            //VecView(solverPetsc->rhsVec, PETSC_VIEWER_STDOUT_WORLD);

            PetscPrintf(MPI_COMM_WORLD, " Iteration = %d  \t RHS norm = %E \n", iter, rhsNorm);

            if(rhsNorm < config.solverparams.abs_tol)
            {
                PetscPrintf(MPI_COMM_WORLD, " Solution converged below the specified tolerance. \n\n");

                convergedFlag = true;

                break;
            }
            else
            {
                PetscPrintf(MPI_COMM_WORLD, "Assembly done. Solving the matrix system. \n");

                timerVal = MPI_Wtime();
                if( solverPetsc->factoriseAndSolve() )
                {
                  PetscPrintf(MPI_COMM_WORLD, " PETSc solver not converged. \n\n");
                  return -1;
                }
                timerVal = MPI_Wtime() - timerVal;
                computerTimeSolver += timerVal;
                PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for PETSc solver = %f seconds \n\n", timerVal );

                /////////////////////////////////////////////////////////////////////////////
                // get the solution vector onto all the processors
                /////////////////////////////////////////////////////////////////////////////

                VecScatterBegin(ctx, solverPetsc->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);
                VecScatterEnd(ctx,   solverPetsc->solnVec, vecseq, INSERT_VALUES, SCATTER_FORWARD);

                VecGetArray(vecseq, &arrayTempSoln);

                // update solution vector
                for(ii=0; ii<veloDOF; ii++)
                {
                  velo[ii]   +=  arrayTempSoln[ii];
                }

                for(ii=0; ii<presDOF; ii++)
                {
                  pres[assyForSolnPres[ii]]   +=  arrayTempSoln[veloDOF+ii];
                }

                int offset = veloDOF + presDOF;

                for(ii=0; ii<lambdaDOF; ii++)
                {
                  lambdas[ii]   +=  arrayTempSoln[offset+ii];
                }

                VecRestoreArray(vecseq, &arrayTempSoln);
                //printVector(velo);
                //printf("\n\n");
                //printVector(pres);
                //printf("\n\n");
                //printVector(lambdas);
                //for(ii=0; ii<totalDOF_Lambda/2; ii++)
                    //cout << ii << '\t' << lambdas(2*ii) << '\t' << lambdas(2*ii+1) << endl;
                //printf("\n\n");
            }
        } //Iteration Loop



    VecScatterDestroy(&ctx);
    VecDestroy(&vecseq);

    computerTimeTimeLoop = MPI_Wtime() - computerTimeTimeLoop;

    PetscPrintf(MPI_COMM_WORLD, "\n\n Simulation reached the specified final time or maximum steps specified ... \n\n\n");

    return 0;
}

