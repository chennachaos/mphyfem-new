#include "femINSstabilised.h"
#include "util.h"
#include <chrono>
#include "KimMoinFlow.h"
#include "metis.h"
#include "QuadratureUtil.h"
#include "BasisFunctionsLagrange.h"
#include "stabilisationRoutines.h"
#include "MyTime.h"
#include "TimeFunction.h"
#include "matrixpattern.h"


extern  MyTime  myTime;
extern  bool    debug;



int femINSstabilised::setSolver(int slv, int *parm, bool cIO)
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n     femINSstabilised::setSolver()  .... STARTED ...\n\n");

    Eigen::setNbThreads(0);

    solverPetsc = make_unique<SolverPetsc>();

    computerTimePattern = MPI_Wtime();
    prepareMatrixPattern();
    computerTimePattern = MPI_Wtime() - computerTimePattern;

    PetscPrintf(MPI_COMM_WORLD, "\n\n     femINSstabilised::setSolver()  .... ENDED ...\n\n");

    return 0;
}




int femINSstabilised::prepareMatrixPattern()
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n     femINSstabilised::prepareMatrixPattern()  .... STARTED ...\n\n");

    ntotdofs_global = Mesh->nNode_global*ndof;

    PetscPrintf(MPI_COMM_WORLD, "\n\n ntotdofs_global = %d \n\n", ntotdofs_global);

    // process the specified Dirichlet BCs
    setSpecifiedDOFs();

    MPI_Barrier(MPI_COMM_WORLD);

    prepareMatrixPatternGeneral(string("femINSstabilised"), Mesh, ndof,
                         dofs_specified_bool, globalDOFnumsAll, forAssyVecAll,
                         row_start, row_end, ntotdofs_local,
                         solverPetsc);

    MPI_Barrier(MPI_COMM_WORLD);

    PetscPrintf(MPI_COMM_WORLD, "\n\n     femINSstabilised::prepareMatrixPattern()  .... ENDED ...\n\n");

    return 0;
}







int  femINSstabilised::solveFullyImplicit()
{
    PetscPrintf(MPI_COMM_WORLD, " Solving with the Fully-Implicit Scheme \n\n\n");

    int  stepsCompleted=1, ii, jj, row, iter, iterPrevStep;

    PetscScalar *arrayTempSoln;
    Vec            vecseq;
    VecScatter     ctx;

    VecScatterCreateToAll(solverPetsc->solnVec, &ctx, &vecseq);


    //timeUpdate();
    setInitialConditions();
    saveSolution();
    postProcess();
    //writeOutputData();
    calcForcesOnBoundaries();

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

        // set Dirichlet boundary conditions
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

            PetscPrintf(MPI_COMM_WORLD, "\n\n Zeroing matrix entries \n\n");
            solverPetsc->zeroMtx();

            MPI_Barrier(MPI_COMM_WORLD);

            timerVal = MPI_Wtime();

            calcStiffnessAndResidual(iter);

            timerVal = MPI_Wtime() - timerVal;
            computerTimeAssembly += timerVal;
            PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for matrix assembly = %f seconds \n\n", timerVal );
            MPI_Barrier(MPI_COMM_WORLD);

            if(debug)  PetscPrintf(MPI_COMM_WORLD, "\n Adding boundary conditions \n");

            // set Ditichlet BCs
            // set diagonal entries as 1.0 for the specified DOFs
            // replace the RHS with the value of the specified DOF
            double  value = 1.0;
            for(int ii=0; ii<dofs_specified.size(); ii++)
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

            rhsNormPrev = rhsNorm;

            VecAssemblyBegin(solverPetsc->rhsVec);
            VecAssemblyEnd(solverPetsc->rhsVec);

            VecNorm(solverPetsc->rhsVec, NORM_2, &rhsNorm);
            solverPetsc->currentStatus = ASSEMBLY_OK;

            MPI_Barrier(MPI_COMM_WORLD);

            //VecView(solverPetsc->rhsVec, PETSC_VIEWER_STDOUT_WORLD);

            PetscPrintf(MPI_COMM_WORLD, " Iteration = %d  \t RHS norm = %E \n", iter, rhsNorm);

            if(std::isnan(rhsNorm) || std::isinf(rhsNorm))
            {
                convergedFlag = false;
                throw runtime_error("NAN/INF found in RHS in femINSstabilised::solveFullyImplicit() ...");
            }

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
                for(ii=0; ii<ntotdofs_global; ii++)
                {
                  soln[ii]   +=  arrayTempSoln[ii];
                }

                VecRestoreArray(vecseq, &arrayTempSoln);
            }
        } //Iteration Loop


        // if the residual is converged, then save the DOFs vectors
        if( convergedFlag )
        {
            PetscPrintf(MPI_COMM_WORLD, " Postprocessing... \n\n");

            timerVal = MPI_Wtime();

            if( stepsCompleted%config.solverparams.outputFrequency == 0 )
              postProcess();

            MPI_Barrier(MPI_COMM_WORLD);

            calcForcesOnBoundaries();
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


    VecScatterDestroy(&ctx);
    VecDestroy(&vecseq);

    computerTimeTimeLoop = MPI_Wtime() - computerTimeTimeLoop;

    PetscPrintf(MPI_COMM_WORLD, "\n\n Simulation reached the specified final time or maximum steps specified ... \n\n\n");

    return 0;
}





int femINSstabilised::calcStiffnessAndResidual(int iter)
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n femINSstabilised::calcStiffnessAndResidual ... STARTED \n\n");

/*
    if(SCHEME_TYPE == 1)
    {
        if(Mesh->getDimension() == 2)
          return calcStiffnessAndResidualImplicit2D(iter);
        else
          return calcStiffnessAndResidualImplicit3D(iter);
    }
    else if(SCHEME_TYPE == 2)
    {
        if(Mesh->getDimension() == 2)
          return calcStiffnessAndResidualLinearised2D(iter);
        else
          return calcStiffnessAndResidualLinearised3D(iter);
    }
    else if(SCHEME_TYPE == 3)
    {
        if(Mesh->getDimension() == 2)
          return calcStiffnessAndResidualExtrapolated2D(iter);
        else
          return calcStiffnessAndResidualExtrapolated3D(iter);
    }
    else if(SCHEME_TYPE == 11)
    {
        if(Mesh->getDimension() == 2)
          return calcStiffnessAndResidualVMS2D(iter);
        else
          return calcStiffnessAndResidualVMS3D(iter);
    }
*/

    if(SCHEME_TYPE < 10)
    {
        if(Mesh->getDimension() == 2)
          return calcStiffnessAndResidual2D(iter);
        else
          return calcStiffnessAndResidual3D(iter);
    }
    else
    {
        if(Mesh->getDimension() == 2)
          return calcStiffnessAndResidualVMS2D(iter);
        else
          return calcStiffnessAndResidualVMS3D(iter);
    }

    PetscPrintf(MPI_COMM_WORLD, "\n\n femINSstabilised::calcStiffnessAndResidual ... ENDED \n\n");

    return 0;
}






int femINSstabilised::calcStiffnessAndResidual2D(int iter)
{
    int  aa, ee, ii, jj, nn, row, col, ind, size1, size2, npElem;
    int  gp, nGP, TI, TIp1, TIp2, TJ, TJp1, TJp2;
    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  pres, Da, Db, rad, urdr, urdr2, tau[3], CI=4.0;
    double  fact, fact1, fact2, elemVol, charlen, param[2];
    double  xNode[50], yNode[50];

    VectorXd  vel(2), velPrev(2), velPrev2(2), velExtr(2), velDot(2), velStar(2), velTemp(3);
    VectorXd  res(3), res2(2), dp(2), Du(2), bforce(2), gradTvel(2), rStab(3);

    MatrixXdRM  Dj(2,3), grad(2,2), gradN(2,2), stress(2,2), gradPrev(2,2), gradStar(2,2);
    Dj.setZero();

    double  rho = config.rho;
    double  mu  = config.mu;
    double  af  = tisdata.alpha_f;
    double  acceFact = tisdata.acceFact;

    bool axsy = false;

    //KimMoinFlowUnsteadyNavierStokes  analy(rho, mu, 1.0);

    vector<int> nodeNums, globalDOFnums, forAssyVec;
    vector<double>  gpts1, gpts2, gwts, elemVolGP;

    MatrixXdRM  matG(3,3);    matG.setZero();
    vector<VectorXd>  Nv, dNvdx, dNvdy;


    // loop over elements and compute matrix and residual
    PetscPrintf(MPI_COMM_WORLD, "\n Element loop \n\n");
    assert(Mesh->elemlist_local.size() == Mesh->nElem_local);

    for(int le=0; le<Mesh->getNumElemLocal(); ++le) // loop over local elements
    {
        ee = Mesh->elemlist_local[le]; // global element number

        //cout << " ee = " << ee << endl;
        assert(ee >= 0 && ee < Mesh->nElem_global);
        assert(Mesh->elem_proc_id[ee] == this_mpi_proc);
        assert(!globalDOFnumsAll[le].empty());
        assert(!forAssyVecAll[le].empty());

        // calculate stiffness and residual
        //
        nodeNums      = Mesh->elemConn[ee];
        globalDOFnums = globalDOFnumsAll[le];
        forAssyVec    = forAssyVecAll[le];

        npElem = nodeNums.size();

        for(ii=0;ii<npElem;ii++)
        {
          nn = nodeNums[ii];
          xNode[ii] = Mesh->NodePosOrig[nn][0];
          yNode[ii] = Mesh->NodePosOrig[nn][1];
        }
        nGP      = getGaussPoints2D(npElem, gpts1, gpts2, gwts);
        elShape  = getElementShape2D(npElem);

        elemVolGP.resize(nGP);
        Nv.resize(nGP);
        dNvdx.resize(nGP);
        dNvdy.resize(nGP);

        elemVol=0.0;
        for(gp=0; gp<nGP; gp++)
        {
            Nv[gp].resize(npElem);
            dNvdx[gp].resize(npElem);
            dNvdy[gp].resize(npElem);

            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            computeBasisFunctions2D(false, elShape, npElem, param, xNode, yNode, &Nv[gp][0], &dNvdx[gp][0], &dNvdy[gp][0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSstabilised::calcStiffnessAndResidual2D' for element " << ee << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;
            elemVolGP[gp] = dvol;

            elemVol += dvol;
        }//gp

        charlen = sqrt(4.0*abs(elemVol)/PI);

        fact = 4.0/charlen/charlen;
        matG(0,0) = fact;
        matG(1,1) = fact;

        ind = npElem*ndof;

        VectorXd    Flocal(ind);
        MatrixXdRM  Klocal(ind, ind);

        Klocal.setZero();
        Flocal.setZero();
        for(gp=0; gp<nGP; gp++)
        {
            // compute the gradient of velocity
            xx = 0.0; yy = 0.0;
            vel[0] = vel[1] = 0.0;
            velPrev[0] = velPrev[1] = 0.0;
            velPrev2[0] = velPrev2[1] = 0.0;
            velDot[0] = velDot[1] = 0.0;
            grad.setZero();
            gradPrev.setZero();
            Du.setZero();
            pres = 0.0;
            dp.setZero();

            for(ii=0; ii<npElem; ii++)
            {
                xx += xNode[ii]*Nv[gp][ii];
                yy += yNode[ii]*Nv[gp][ii];

                TI   = nodeNums[ii]*ndof;
                TIp1 = TI+1;
                TIp2 = TI+2;

                b1 = solnPrev2[TI];
                b2 = solnPrev2[TIp1];

                velPrev2[0] += b1*Nv[gp][ii];
                velPrev2[1] += b2*Nv[gp][ii];

                b1 = solnPrev[TI];
                b2 = solnPrev[TIp1];

                velPrev[0] += b1*Nv[gp][ii];
                velPrev[1] += b2*Nv[gp][ii];

                gradPrev(0,0) += b1*dNvdx[gp][ii];
                gradPrev(0,1) += b1*dNvdy[gp][ii];
                gradPrev(1,0) += b2*dNvdx[gp][ii];
                gradPrev(1,1) += b2*dNvdy[gp][ii];

                b1 = solnCur[TI];
                b2 = solnCur[TIp1];

                vel[0]     += b1*Nv[gp][ii];
                vel[1]     += b2*Nv[gp][ii];

                grad(0,0)  += b1*dNvdx[gp][ii];
                grad(0,1)  += b1*dNvdy[gp][ii];
                grad(1,0)  += b2*dNvdx[gp][ii];
                grad(1,1)  += b2*dNvdy[gp][ii];

                b4 = solnCur[TIp2];

                pres       += b4*Nv[gp][ii];
                dp[0]      += b4*dNvdx[gp][ii];
                dp[1]      += b4*dNvdy[gp][ii];

                velDot[0] += solnDotCur[TI]  *Nv[gp][ii];
                velDot[1] += solnDotCur[TIp1]*Nv[gp][ii];
            }

            bforce.setZero();
            if(config.bodyForce.timeFunction != -1)
            {
              double factor = config.timeFunctions[config.bodyForce.timeFunction]->getValue();
              bforce[0] = config.bodyForce.fx.getValue(xx, yy, 0.0, myTime.cur) * factor;
              bforce[1] = config.bodyForce.fy.getValue(xx, yy, 0.0, myTime.cur) * factor;
            }

            // this is pseudo-stress
            stress = mu*grad;
            stress(0,0) -= pres;
            stress(1,1) -= pres;

            if(SCHEME_TYPE == SCHEME_TYPE_FULLY_IMPLICIT) // Nonlinear convection term
            {
              gradTvel = grad*vel;

              gradStar = grad;
              velStar  = vel;
            }
            else if (SCHEME_TYPE == SCHEME_TYPE_LINEARISED) // Linearised convection term
            {
              gradTvel = gradPrev*vel + grad*velPrev - gradPrev*velPrev;

              gradStar = gradPrev;
              velStar  = velPrev;
            }
            else if (SCHEME_TYPE == SCHEME_TYPE_EXTRAPOLATED) // Extrapolated convection term
            {
              velExtr = af*(2.0*velPrev - velPrev2) + (1.0-af)*velPrev;

              gradTvel = grad*velExtr;

              gradStar.setZero();
              velStar  = velExtr;
            }

            res2(0) = rho*(velDot(0) + gradTvel(0) - bforce(0)) ;
            res2(1) = rho*(velDot(1) + gradTvel(1) - bforce(1)) ;

            rStab(0) = res2(0) - mu*Du(0) + dp(0);
            rStab(1) = res2(1) - mu*Du(1) + dp(1);

            dvol = elemVolGP[gp];
            if(axsy)
            {
                rad = xx;

                urdr  = vel(0)/rad;
                urdr2 = urdr/rad;
                dvol *= (2.0*PI*rad);

                rStab(0) -= mu*(grad(0,0)/rad - urdr2 );
                rStab(1) -= mu*(grad(1,0)/rad );
            }

            velTemp(0) = velPrev(0);
            velTemp(1) = velPrev(1);
            velTemp(2) = 0.0;

            //evaluateStabParams_algo1(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
            //evaluateStabParams_algo2(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
            evaluateStabParams_algo3(velTemp, matG, myTime.dt, rho, mu, CI, tau);

            tau[0] *= config.stabilisation.tauSUPG;   // SUPG
            tau[1] *= config.stabilisation.tauPSPG;   // PSPG
            tau[2] *= config.stabilisation.tauLSIC;   // LSIC

            for(ii=0;ii<npElem;ii++)
            {
                TI   = ndof*ii;
                TIp1 = TI+1;
                TIp2 = TI+2;

                b1 = dNvdx[gp][ii]*dvol;
                b2 = dNvdy[gp][ii]*dvol;
                b4 = Nv[gp][ii]*dvol;

                b5 = mu*af*b1;
                b6 = mu*af*b2;
                b8 = af*b4;

                Da = rho*(velPrev(0)*b1 + velPrev(1)*b2)*tau[0];

                for(jj=0;jj<npElem;jj++)
                {
                    TJ   = ndof*jj;
                    TJp1 = TJ+1;
                    TJp2 = TJ+2;

                    fact2 = rho*acceFact*Nv[gp][jj];

                    // time acceleration term
                    fact = b4*fact2 ;

                    // diffusion term
                    fact += ( b5*dNvdx[gp][jj]+b6*dNvdy[gp][jj] );

                    Klocal(TI,   TJ)   += fact;
                    Klocal(TIp1, TJp1) += fact;

                    // convection term
                    gradN = gradStar*(rho*Nv[gp][jj]);

                    Db = rho*(velStar(0)*dNvdx[gp][jj] + velStar(1)*dNvdy[gp][jj]);

                    gradN(0,0) += Db;
                    gradN(1,1) += Db;

                    Klocal(TI,   TJ)   += (b8*gradN(0,0));
                    Klocal(TI,   TJp1) += (b8*gradN(0,1));
                    Klocal(TIp1, TJ)   += (b8*gradN(1,0));
                    Klocal(TIp1, TJp1) += (b8*gradN(1,1));

                    // pressure term
                    Klocal(TI,   TJp2) -= (b1*af*Nv[gp][jj]);
                    Klocal(TIp1, TJp2) -= (b2*af*Nv[gp][jj]);

                    // continuity equation
                    Klocal(TIp2, TJ)   += (b8*dNvdx[gp][jj]);
                    Klocal(TIp2, TJp1) += (b8*dNvdy[gp][jj]);

                    // SUPG and PSPG stabilisation terms
                    gradN *= af;

                    Dj(0,0) = gradN(0,0) + fact2;
                    Dj(0,1) = gradN(0,1);
                    Dj(0,2) = af*dNvdx[gp][jj];

                    Dj(1,0) = gradN(1,0);
                    Dj(1,1) = gradN(1,1) + fact2;
                    Dj(1,2) = af*dNvdy[gp][jj];

                    if(axsy)
                    {
                      Dj(0,0) -= mu*af*(dNvdx[gp][jj]/rad - Nv[gp][jj]/rad/rad);
                      Dj(1,1) -= mu*af*(dNvdx[gp][jj]/rad);
                    }

                    // SUPG
                    Klocal(TI, TJ)     += Da*Dj(0,0);
                    Klocal(TI, TJp1)   += Da*Dj(0,1);
                    Klocal(TI, TJp2)   += Da*Dj(0,2);

                    Klocal(TIp1, TJ)   += Da*Dj(1,0);
                    Klocal(TIp1, TJp1) += Da*Dj(1,1);
                    Klocal(TIp1, TJp2) += Da*Dj(1,2);

                    // PSPG stabilisation
                    Klocal(TIp2, TJ)   += (b1*Dj(0,0) + b2*Dj(1,0))*tau[1];
                    Klocal(TIp2, TJp1) += (b1*Dj(0,1) + b2*Dj(1,1))*tau[1];
                    Klocal(TIp2, TJp2) += (b1*Dj(0,2) + b2*Dj(1,2))*tau[1];

                    // LSIC stabilisation

                    //fact = af*rho*tau[2];

                    //Klocal(TI,   TJ)   += (b1*fact*dN_dx[jj]);
                    //Klocal(TI,   TJp1) += (b1*fact*dN_dy[jj]);

                    //Klocal(TIp1, TJ)   += (b2*fact*dN_dx[jj]);
                    //Klocal(TIp1, TJp1) += (b2*fact*dN_dy[jj]);

                    if(axsy)
                    {
                      // diffusion term
                      Klocal(TI, TJ)     += (b4 * (mu/rad/rad) * (af*Nv[gp][jj]) );
                      Klocal(TI, TJp2)   -= (b4 * Nv[gp][jj]/rad);

                      // continuity equation
                      Klocal(TIp2, TJ)   += (b4 * af*Nv[gp][jj]/rad);
                    }
                }

                Flocal(TI)   -= (b4*res2(0) + b1*stress(0,0) + b2*stress(0,1));
                Flocal(TIp1) -= (b4*res2(1) + b1*stress(1,0) + b2*stress(1,1));
                Flocal(TIp2) -= (b4*grad.trace());

                // SUPG stabilisation terms
                Flocal(TI)   -= Da*rStab(0);
                Flocal(TIp1) -= Da*rStab(1);

                // PSPG stabilisation terms
                Flocal(TIp2) -= (tau[1]*(b1*rStab(0)+b2*rStab(1)));

                // LSIC stabilisation terms
                //fact2 = tau[2]*rho*grad.trace();
                //Flocal(TI)   -= b1*fact2;
                //Flocal(TIp1) -= b2*fact2;

                if(axsy)
                {
                    Flocal(TI)   -= (b4 * (mu/rad/rad) * vel(0) );
                    Flocal(TI)   += (b4 * pres/rad);
                    Flocal(TIp2) -= (b4 * vel(0)/rad);
                }
            }
        } //gp

        //printMatrix(Klocal); printf("\n\n\n");
        //printVector(Flocal); printf("\n\n\n");

        // add contributions from boundary conditions
        size1 = globalDOFnums.size();

        //PetscPrintf(MPI_COMM_WORLD, "\n Applying boundary conditions %d \n ", ee);
        if(firstIteration)
        {
            // apply boundary conditions
            for(ii=0; ii<size1; ii++)
            {
                aa = forAssyVec[ii];

                if(aa == -1) // this DOF has a prescribed value
                {
                    fact = solnApplied[globalDOFnums[ii]];

                    // check if fact is zero. We don't need to
                    // execute the for loop if fact is zero.
                    if( abs(fact) > 1.0e-12)
                    {
                        for(jj=0; jj<size1; jj++)
                        {
                            if( forAssyVec[jj] != -1)
                            {
                                Flocal(jj) -= Klocal(jj, ii) * fact;
                            }
                        }
                    }
                }
            }
        } // if(firstIteration)

        // assemble matrices and vectors
        //PetscPrintf(MPI_COMM_WORLD, "\n Assembling matrices and vectors \n");
        solverPetsc->assembleMatrixAndVectorSerial(forAssyVec, Klocal, Flocal);

        VecSetValues(solverPetsc->reacVec, size1, &globalDOFnums[0], &Flocal[0], ADD_VALUES);

    } //Element Loop

    return 0;
}






int femINSstabilised::addExternalForces(double loadFact)
{
    int  nn, dof, ii, ind;
    double specVal=0.0;

    VectorXd  vecTemp, Flocal;
    vecTemp.setZero();
/*
    // specified nodal forces
    for(ii=0;ii<nodeForcesData.size();++ii)
    {
      nn  = (int) (nodeForcesData[ii][0] - 1);
      dof = (int) (nodeForcesData[ii][1] - 1);
      specVal = nodeForcesData[ii][2];

      ind = nn*ndof+dof;

      vecTemp[ind] += specVal;
    }
    //printVector(vecTemp);
*/
    return 0;
}




int femINSstabilised::computeErrors(int ind)
{
    if(this_mpi_proc != 0)
      return 0;

    cout << " Computing errors \n " << endl;

    double totalError = 0.0;

    //cout << " index = " << index << endl;
    for(int index=0; index<4; index++)
    {
      totalError = computeElementErrors(index);

      if(index == 0)
        printf(" \n\n \t L2 Error in X-velocity = %12.6E \n\n " , totalError);
      else if(index == 1)
        printf(" \n\n \t L2 Error in Y-velocity = %12.6E \n\n " , totalError);
      else if(index == 2)
        printf(" \n\n \t L2 Error in pressure   = %12.6E \n\n " , totalError);
      else
        printf(" \n\n \t H1 Error in velocity   = %12.6E \n\n " , totalError);
    }

    return 0;
}








double femINSstabilised::computeElementErrors(int index)
{
    //cout << " Error ... " << endl;

    // computing error for Navier-Stokes
    ///////////////////////////////////////////////////////////

    //Stokes2DEx1  analy;
    //Stokes2DEx2  analy;

    //Stokes2DEx3  analy;
    //Kovasznay  analy;
    //analy.SetPressure(0.0);

    //PearsonVortex analy;

    double  rho = config.rho;
    double  mu  = config.mu;

    KimMoinFlowUnsteadyNavierStokes  analy(rho, mu, 1.0);
    //Kovasznay  analy;

    ElementShape  elShape;
    int      ii, jj, gp, TI, TIp1, TIp2, nGP, npElem;
    double   Jac, dvol, diff, fact, val, elemError, pres, b1, b2, b3, b4;
    double  param[2], geom[2], vel[2], v[2];
    // don't use row-major matrix as the computation of gradients will be incorrect for the analytical solution
    MatrixXd  grad(2,2), gradExact(2,2);

    vector<double>  gpts1, gpts2, gwts;
    vector<int>  nodeNums;

    double  totalError = 0.0;
    for(int ee=0; ee<Mesh->getNumElemGlobal(); ee++)
    {
        nodeNums      = Mesh->elemConn[ee];

        //printVector(nodeNums);
        //printVector(globalDOFnums);

        npElem = nodeNums.size();

        double  Nv[npElem], dNvdx[npElem], dNvdy[npElem];
        double  xNode[npElem], yNode[npElem];

        for(ii=0;ii<npElem;ii++)
        {
          xNode[ii] = Mesh->NodePosOrig[Mesh->node_map_get_old[nodeNums[ii]]][0];
          yNode[ii] = Mesh->NodePosOrig[Mesh->node_map_get_old[nodeNums[ii]]][1];
        }

        nGP      = getGaussPoints2D(npElem, gpts1, gpts2, gwts);

        elShape  = getElementShape2D(npElem);


        elemError = 0.0;

        for(gp=0; gp<nGP; gp++)
        {
            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            computeBasisFunctions2D(false, elShape, npElem, param, xNode, yNode, Nv, dNvdx, dNvdy, Jac);

            dvol = gwts[gp] * Jac;


            // compute the variables
            geom[0] = 0.0; geom[1] = 0.0;
            vel[0] = vel[1] = 0.0;
            grad.setZero();
            pres = 0.0;

            for(ii=0; ii<npElem; ii++)
            {
                geom[0] += xNode[ii]*Nv[ii];
                geom[1] += yNode[ii]*Nv[ii];

                TI   = nodeNums[ii]*ndof;
                TIp1 = TI+1;
                TIp2 = TI+2;

                b1 = soln[TI];
                b2 = soln[TIp1];

                vel[0]     += b1*Nv[ii];
                vel[1]     += b2*Nv[ii];

                grad(0,0)  += b1*dNvdx[ii];
                grad(0,1)  += b1*dNvdy[ii];
                grad(1,0)  += b2*dNvdx[ii];
                grad(1,1)  += b2*dNvdy[ii];

                b4 = soln[TIp2];

                pres       += b4*Nv[ii];
                //cout << ndof << '\t' << nodeNums[ii] << '\t' << TI << '\t' << TIp1 << '\t' << soln[TI] << '\t' << soln[TIp1] << endl;
                //printf(" %12.8f \t %12.8f \t %12.8f \t %12.8f \n", Nv[ii], b1, b2, b4);
            }


            if(index < 3) // L2 norm in x-velocity (index=0), y-velocity (index=1) and pressure (index=2)
            {
                val = analy.computeValue(index, geom[0], geom[1], 0.0, myTime.cur);

                if(index == 0)
                {
                  //printf(" %12.8f \t %12.8f \t\t %12.8f \t %12.8f \t %12.8f \t %12.8f \n", geom[0], geom[1], Nv[0], Nv[1], Nv[2], Nv[3]);
                  //printf(" exact = %12.8f \t computed = %12.8f \n", val, vel[0]);
                  val -= vel[0];
                }
                else if(index == 1)
                  val -= vel[1];
                else if(index == 2)
                  val -= pres;

                elemError += ( (val*val) * dvol );
            }
            else
            {
                v[0] = analy.computeValue(0, geom[0], geom[1], 0.0, myTime.cur);
                v[1] = analy.computeValue(1, geom[0], geom[1], 0.0, myTime.cur);

                v[0] -= vel[0];
                v[1] -= vel[1];

                gradExact.setZero();
                analy.computeDerivatives(geom[0], geom[1], 0.0, myTime.cur, &(gradExact(0,0)));

                grad -= gradExact;

                val = v[0]*v[0]+v[1]*v[1] + grad(0,0)*grad(0,0)+grad(0,1)*grad(0,1)+grad(1,0)*grad(1,0)+grad(1,1)*grad(1,1);

                //printf(" computed, exact and difference \t %12.8f \t %12.8f \t %12.8f \n", dx, dy, diff);

                elemError += ( val * dvol );
            }
        }//gp

        totalError += elemError;
    }

    totalError = sqrt(totalError);

    return totalError;
}









int femINSstabilised::calcStiffnessAndResidual3D(int iter)
{
    int  aa, ee, ii, jj, nn, row, col, ind, size1, size2, npElem;
    int  gp, nGP, TI, TIp1, TIp2, TIp3, TJ, TJp1, TJp2, TJp3;
    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, zz, Jac;
    double  pres, Da, Db, rad, urdr, urdr2, tau[3], CI=10.0;
    double  fact, fact1, fact2, elemVol, charlen, param[3];
    double  xNode[50], yNode[50], zNode[50];

    VectorXd  res(4), res2(3), dp(3), Du(3), vel(3), velPrev(3), velDot(3), bforce(3), gradTvel(3), rStab(4);
    MatrixXdRM  Dj(3,4), grad(3,3), gradN(3,3), stress(3,3), gradPrev(3,3);
    Dj.setZero();
    VectorXd  velTemp(3);


    double  rho = config.rho;
    double  mu  = config.mu;
    double  af  = tisdata.alpha_f;
    double  am  = tisdata.alpha_m;
    double  acceFact = tisdata.acceFact;
    double  muTaf = mu*af;

    vector<double>  gpts1, gpts2, gpts3, gwts, elemVolGP;

    MatrixXdRM  matG(3,3);    matG.setZero();
    vector<VectorXd>  Nv, dNvdx, dNvdy, dNvdz;


    // loop over elements and compute matrix and residual
    PetscPrintf(MPI_COMM_WORLD, "\n Element loop \n\n");
    assert(Mesh->elemlist_local.size() == Mesh->nElem_local);

    for(int le=0; le<Mesh->getNumElemLocal(); ++le) // loop over local elements
    {
        const int ee = Mesh->elemlist_local[le]; // global element number

        //cout << " ee = " << ee << endl;
        assert(ee >= 0 && ee < Mesh->nElem_global);
        assert(Mesh->elem_proc_id[ee] == this_mpi_proc);
        assert(!globalDOFnumsAll[le].empty());
        assert(!forAssyVecAll[le].empty());

        const  auto&  nodeNums      = Mesh->elemConn[ee];
        const  auto&  globalDOFnums = globalDOFnumsAll[le];
        const  auto&  forAssyVec    = forAssyVecAll[le];

        //printVector(nodeNums);
        //printVector(globalDOFnums);
        //printVector(forAssyVec);

        npElem = nodeNums.size();

        for(ii=0;ii<npElem;ii++)
        {
          nn = nodeNums[ii];
          xNode[ii] = Mesh->NodePosOrig[nn][0];
          yNode[ii] = Mesh->NodePosOrig[nn][1];
          zNode[ii] = Mesh->NodePosOrig[nn][2];
        }

        if(npElem == 4)
        {
            nGP     = 1;
            elShape = ELEM_SHAPE_TETRA;
            getGaussPointsTetra(nGP, gpts1, gpts2, gpts3, gwts);
        }
        else if(npElem == 10)
        {
            nGP     = 4;
            elShape = ELEM_SHAPE_TETRA;
            getGaussPointsTetra(nGP, gpts1, gpts2, gpts3, gwts);
        }
        else if(npElem == 6)
        {
            nGP     = 2;
            elShape = ELEM_SHAPE_WEDGE;
            getGaussPointsWedge(nGP, gpts1, gpts2, gpts3, gwts);
        }
        else if(npElem == 18)
        {
            nGP     = 9;
            elShape = ELEM_SHAPE_WEDGE;
            getGaussPointsWedge(nGP, gpts1, gpts2, gpts3, gwts);
        }
        else if(npElem == 8)
        {
            nGP     = 8;
            elShape = ELEM_SHAPE_HEXA;
            getGaussPointsHexa(nGP, gpts1, gpts2, gpts3, gwts);
        }
        else if(npElem == 27)
        {
            nGP     = 27;
            elShape = ELEM_SHAPE_HEXA;
            getGaussPointsHexa(nGP, gpts1, gpts2, gpts3, gwts);
        }


        elemVolGP.resize(nGP);

        Nv.resize(nGP);
        dNvdx.resize(nGP);
        dNvdy.resize(nGP);
        dNvdz.resize(nGP);

        elemVol=0.0;
        for(gp=0; gp<nGP; gp++)
        {
            Nv[gp].resize(npElem);
            dNvdx[gp].resize(npElem);
            dNvdy[gp].resize(npElem);
            dNvdz[gp].resize(npElem);

            param[0] = gpts1[gp];
            param[1] = gpts2[gp];
            param[2] = gpts3[gp];

            computeBasisFunctions3D(false, elShape, npElem, param, xNode, yNode, zNode, &Nv[gp][0], &dNvdx[gp][0], &dNvdy[gp][0], &dNvdz[gp][0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSstabilised::calcStiffnessAndResidualLinearised3D' " << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;
            elemVolGP[gp] = dvol;

            elemVol += dvol;
        }//gp

        charlen = pow(6.0*abs(elemVol)/PI, 1.0/3.0);

        fact = 4.0/charlen/charlen;
        matG(0,0) = fact;
        matG(1,1) = fact;
        matG(2,2) = fact;

        ind = npElem*ndof;

        VectorXd    Flocal(ind);
        MatrixXdRM  Klocal(ind, ind);

        Klocal.setZero();
        Flocal.setZero();
        for(gp=0; gp<nGP; gp++)
        {
            // compute the gradient of velocity
            xx = yy = zz = 0.0;
            vel[0] = vel[1] = vel[2] = 0.0;
            velPrev[0] = velPrev[1] = velPrev[2] = 0.0;
            velDot[0] = velDot[1] = velDot[2] = 0.0;
            grad.setZero();
            gradPrev.setZero();
            Du.setZero();
            pres = 0.0;
            dp.setZero();

            for(ii=0; ii<npElem; ii++)
            {
                xx += xNode[ii]*Nv[gp][ii];
                yy += yNode[ii]*Nv[gp][ii];
                zz += zNode[ii]*Nv[gp][ii];

                TI   = nodeNums[ii]*ndof;
                TIp1 = TI+1;
                TIp2 = TI+2;
                TIp3 = TI+3;

                b1 = solnPrev[TI];
                b2 = solnPrev[TIp1];
                b3 = solnPrev[TIp2];

                velPrev[0] += b1*Nv[gp][ii];
                velPrev[1] += b2*Nv[gp][ii];
                velPrev[2] += b3*Nv[gp][ii];

                gradPrev(0,0) += b1*dNvdx[gp][ii];
                gradPrev(0,1) += b1*dNvdy[gp][ii];
                gradPrev(0,2) += b1*dNvdz[gp][ii];

                gradPrev(1,0) += b2*dNvdx[gp][ii];
                gradPrev(1,1) += b2*dNvdy[gp][ii];
                gradPrev(1,2) += b2*dNvdz[gp][ii];

                gradPrev(2,0) += b3*dNvdx[gp][ii];
                gradPrev(2,1) += b3*dNvdy[gp][ii];
                gradPrev(2,2) += b3*dNvdz[gp][ii];

                b1 = solnCur[TI];
                b2 = solnCur[TIp1];
                b3 = solnCur[TIp2];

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

                b4 = solnCur[TIp3];

                pres      += b4*Nv[gp][ii];
                dp[0]     += b4*dNvdx[gp][ii];
                dp[1]     += b4*dNvdy[gp][ii];
                dp[2]     += b4*dNvdz[gp][ii];

                velDot[0] += solnDotCur[TI]  *Nv[gp][ii];
                velDot[1] += solnDotCur[TIp1]*Nv[gp][ii];
                velDot[2] += solnDotCur[TIp2]*Nv[gp][ii];
            }

            // this is pseudo-stress
            stress = mu*grad;
            stress(0,0) -= pres;
            stress(1,1) -= pres;
            stress(2,2) -= pres;

            bforce.setZero();
            if(config.bodyForce.timeFunction > -1)
            {
              double factor = config.timeFunctions[config.bodyForce.timeFunction]->getValue();
              bforce[0] = config.bodyForce.fx.getValue(xx, yy, zz, myTime.cur) * factor;
              bforce[1] = config.bodyForce.fy.getValue(xx, yy, zz, myTime.cur) * factor;
              bforce[2] = config.bodyForce.fz.getValue(xx, yy, zz, myTime.cur) * factor;
            }

            gradTvel = gradPrev*vel + grad*velPrev - gradPrev*velPrev;

            res2(0) = rho*(velDot(0) + gradTvel(0) - bforce(0)) ;
            res2(1) = rho*(velDot(1) + gradTvel(1) - bforce(1)) ;
            res2(2) = rho*(velDot(2) + gradTvel(2) - bforce(2)) ;

            rStab(0) = res2(0) - mu*Du(0) + dp(0) ;
            rStab(1) = res2(1) - mu*Du(1) + dp(1) ;
            rStab(2) = res2(2) - mu*Du(2) + dp(2) ;


            //evaluateStabParams_algo1(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
            //evaluateStabParams_algo2(&velTemp(0), h, rho, mu, myTime.dt,  beta, tau);
            evaluateStabParams_algo3(velPrev, matG, myTime.dt, rho, mu, CI, tau);

            tau[0] *= config.stabilisation.tauSUPG;  // SUPG
            tau[1] *= config.stabilisation.tauPSPG;  // PSPG
            tau[2] *= config.stabilisation.tauLSIC;  // LSIC

            dvol = elemVolGP[gp];

            for(ii=0;ii<npElem;ii++)
            {
                TI   = 4*ii;
                TIp1 = TI+1;
                TIp2 = TI+2;
                TIp3 = TI+3;

                b1 = dNvdx[gp][ii]*dvol;
                b2 = dNvdy[gp][ii]*dvol;
                b3 = dNvdz[gp][ii]*dvol;
                b4 = Nv[gp][ii]*dvol;

                b5 = muTaf*b1;
                b6 = muTaf*b2;
                b7 = muTaf*b3;
                b8 = af*b4;

                Da = rho*(velPrev(0)*b1 + velPrev(1)*b2 + velPrev(2)*b3)*tau[0];

                for(jj=0;jj<npElem;jj++)
                {
                    TJ   = 4*jj;
                    TJp1 = TJ+1;
                    TJp2 = TJ+2;
                    TJp3 = TJ+3;

                    fact2 = rho*acceFact*Nv[gp][jj];

                    // time acceleration term
                    fact = b4*fact2 ;

                    // diffusion term
                    fact += (b5*dNvdx[gp][jj]+b6*dNvdy[gp][jj]+b7*dNvdz[gp][jj]);

                    Klocal(TI,   TJ)   += fact;
                    Klocal(TIp1, TJp1) += fact;
                    Klocal(TIp2, TJp2) += fact;

                    // convection term - semi-implicit type B

                    gradN = gradPrev*(rho*Nv[gp][jj]);

                    Db = rho*(velPrev(0)*dNvdx[gp][jj] + velPrev(1)*dNvdy[gp][jj] + velPrev(2)*dNvdz[gp][jj]);

                    gradN(0,0) += Db;
                    gradN(1,1) += Db;
                    gradN(2,2) += Db;

                    Klocal(TI,   TJ)   += (b8*gradN(0,0));
                    Klocal(TI,   TJp1) += (b8*gradN(0,1));
                    Klocal(TI,   TJp2) += (b8*gradN(0,2));

                    Klocal(TIp1, TJ)   += (b8*gradN(1,0));
                    Klocal(TIp1, TJp1) += (b8*gradN(1,1));
                    Klocal(TIp1, TJp2) += (b8*gradN(1,2));

                    Klocal(TIp2, TJ)   += (b8*gradN(2,0));
                    Klocal(TIp2, TJp1) += (b8*gradN(2,1));
                    Klocal(TIp2, TJp2) += (b8*gradN(2,2));

                    // pressure term
                    Klocal(TI,   TJp3) -= (b1*af*Nv[gp][jj]);
                    Klocal(TIp1, TJp3) -= (b2*af*Nv[gp][jj]);
                    Klocal(TIp2, TJp3) -= (b3*af*Nv[gp][jj]);

                    // continuity equation
                    Klocal(TIp3, TJ)   += (b8*dNvdx[gp][jj]);
                    Klocal(TIp3, TJp1) += (b8*dNvdy[gp][jj]);
                    Klocal(TIp3, TJp2) += (b8*dNvdz[gp][jj]);

                    // SUPG and PSPG stabilisation terms
                    //fact2 -= mu*d2N(jj);

                    gradN *= af;

                    Dj(0,0) = gradN(0,0) + fact2;
                    Dj(0,1) = gradN(0,1);
                    Dj(0,2) = gradN(0,2);
                    Dj(0,3) = af*dNvdx[gp][jj];

                    Dj(1,0) = gradN(1,0);
                    Dj(1,1) = gradN(1,1) + fact2;
                    Dj(1,2) = gradN(1,2);
                    Dj(1,3) = af*dNvdy[gp][jj];

                    Dj(2,0) = gradN(2,0);
                    Dj(2,1) = gradN(2,1);
                    Dj(2,2) = gradN(2,2) + fact2;
                    Dj(2,3) = af*dNvdz[gp][jj];

                    // SUPG
                    Klocal(TI, TJ)     += Da*Dj(0,0);
                    Klocal(TI, TJp1)   += Da*Dj(0,1);
                    Klocal(TI, TJp2)   += Da*Dj(0,2);
                    Klocal(TI, TJp3)   += Da*Dj(0,3);

                    Klocal(TIp1, TJ)   += Da*Dj(1,0);
                    Klocal(TIp1, TJp1) += Da*Dj(1,1);
                    Klocal(TIp1, TJp2) += Da*Dj(1,2);
                    Klocal(TIp1, TJp3) += Da*Dj(1,3);

                    Klocal(TIp2, TJ)   += Da*Dj(2,0);
                    Klocal(TIp2, TJp1) += Da*Dj(2,1);
                    Klocal(TIp2, TJp2) += Da*Dj(2,2);
                    Klocal(TIp2, TJp3) += Da*Dj(2,3);

                    // PSPG
                    Klocal(TIp3, TJ)   += (b1*Dj(0,0) + b2*Dj(1,0) + b3*Dj(2,0))*tau[1];
                    Klocal(TIp3, TJp1) += (b1*Dj(0,1) + b2*Dj(1,1) + b3*Dj(2,1))*tau[1];
                    Klocal(TIp3, TJp2) += (b1*Dj(0,2) + b2*Dj(1,2) + b3*Dj(2,2))*tau[1];
                    Klocal(TIp3, TJp3) += (b1*Dj(0,3) + b2*Dj(1,3) + b3*Dj(2,3))*tau[1];

                    // LSIC stabilisation
                    fact2 = rho*af*tau[2];

                    //Klocal(TI,   TJ)   += (b1*dNvdx[gp][jj])*fact2;
                    //Klocal(TI,   TJp1) += (b1*dNvdy[gp][jj])*fact2;
                    //Klocal(TI,   TJp2) += (b1*dNvdz[gp][jj])*fact2;

                    //Klocal(TIp1, TJ)   += (b2*dNvdx[gp][jj])*fact2;
                    //Klocal(TIp1, TJp1) += (b2*dNvdy[gp][jj])*fact2;
                    //Klocal(TIp1, TJp2) += (b2*dNvdz[gp][jj])*fact2;

                    //Klocal(TIp2, TJ)   += (b3*dNvdx[gp][jj])*fact2;
                    //Klocal(TIp2, TJp1) += (b3*dNvdy[gp][jj])*fact2;
                    //Klocal(TIp2, TJp2) += (b3*dNvdz[gp][jj])*fact2;
                }

                Flocal(TI)   -= (b4*res2(0) + b1*stress(0,0) + b2*stress(0,1) + b3*stress(0,2) );
                Flocal(TIp1) -= (b4*res2(1) + b1*stress(1,0) + b2*stress(1,1) + b3*stress(1,2) );
                Flocal(TIp2) -= (b4*res2(2) + b1*stress(2,0) + b2*stress(2,1) + b3*stress(2,2) );
                Flocal(TIp3) -= (b4*grad.trace());

                // SUPG stabilisation terms
                Flocal(TI)   -= Da*rStab(0);
                Flocal(TIp1) -= Da*rStab(1);
                Flocal(TIp2) -= Da*rStab(2);

                // PSPG stabilisation terms
                Flocal(TIp3) -= (tau[1]*(b1*rStab(0)+b2*rStab(1)+b3*rStab(2)));

                // LSIC stabilisation terms
                //fact2 = tau[2]*rho*grad.trace();

                //Flocal(TI)   -= b1*fact2;
                //Flocal(TIp1) -= b2*fact2;
                //Flocal(TIp2) -= b3*fact2;
            }
        } //gp

        //printMatrix(Klocal); printf("\n\n\n");
        //printVector(Flocal); printf("\n\n\n");

        // add contributions from boundary conditions

        size1 = forAssyVec.size();

        //PetscPrintf(MPI_COMM_WORLD, "\n Applying boundary conditions %d \n ", ee);
        if(firstIteration)
        {
            // apply boundary conditions
            for(ii=0; ii<size1; ii++)
            {
                aa = forAssyVec[ii];

                if(aa == -1) // this DOF has a prescribed value
                {
                    fact = solnApplied[globalDOFnums[ii]];

                    // check if fact is zero. We don't need to
                    // execute the for loop if fact is zero.
                    if( abs(fact) > 1.0e-10)
                    {
                        for(jj=0; jj<size1; jj++)
                        {
                            if( forAssyVec[jj] != -1 )
                            {
                                Flocal(jj) -= Klocal(jj, ii) * fact;
                            }
                        }
                    }
                }
            }
        } // if(firstIteration)

        // assemble matrices and vectors
        //PetscPrintf(MPI_COMM_WORLD, "\n Assembling matrices and vectors \n");
        solverPetsc->assembleMatrixAndVectorSerial(forAssyVec, Klocal, Flocal);

        VecSetValues(solverPetsc->reacVec, size1, &globalDOFnums[0], &Flocal[0], ADD_VALUES);

    } //Element Loop

    return 0;
}







int femINSstabilised::solveTimeStep()
{
    int  ii, jj;


    PetscScalar *arrayTempSoln;
    Vec            vecseq;
    VecScatter     ctx;

    VecScatterCreateToAll(solverPetsc->solnVec, &ctx, &vecseq);


        bool  convergedFlagPrev = false, convergedFlag = false;
        convergedFlag = false;

        rhsNormPrev = rhsNorm = -1.0;


        MPI_Barrier(MPI_COMM_WORLD);

        PetscPrintf(MPI_COMM_WORLD, " Iteration loop \n");
        for(int iter=1; iter<=config.solverparams.iterationsMax; iter++)
        {
            firstIteration = (iter == 1);

            // Compute the velocity and acceleration and the respective values at n+af, n+am
            updateIterStep();

            PetscPrintf(MPI_COMM_WORLD, "\n solverPetsc->zeroMtx() \n");

            solverPetsc->zeroMtx();

            MPI_Barrier(MPI_COMM_WORLD);

            timerVal = MPI_Wtime();

            calcStiffnessAndResidual(iter);

            timerVal = MPI_Wtime() - timerVal;
            computerTimeAssembly += timerVal;
            PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time for matrix assembly = %f seconds \n\n", timerVal );

            MPI_Barrier(MPI_COMM_WORLD);

            //PetscPrintf(MPI_COMM_WORLD, "\n Adding boundary conditions \n");

            // add boundary conditions
            if(firstIteration)
            {
              int nDBC = dofs_specified.size();
              for(ii=0; ii<nDBC; ++ii)
              {
                jj = dofs_specified[ii];

                soln[jj]  += solnApplied[jj];
              }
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
                PetscPrintf(MPI_COMM_WORLD, " Navier-Stokes : Solution converged below the specified tolerance. \n\n");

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
                for(ii=0; ii<ntotdofs_global; ii++)
                {
                  soln[ii]   +=  arrayTempSoln[ii];
                }

                VecRestoreArray(vecseq, &arrayTempSoln);
            }
        } //Iteration Loop

    VecScatterDestroy(&ctx);
    VecDestroy(&vecseq);

    return 0;
}











