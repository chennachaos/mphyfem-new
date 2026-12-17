#include "femCompressibleFlows.h"
#include "CompressibleFlow2D.h"
#include <limits>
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



int femCompressibleFlows::setSolver(int slv, int *parm, bool cIO)
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n     femCompressibleFlows::setSolver()  .... STARTED ...\n\n");

    Eigen::setNbThreads(0);

    solverPetsc = make_unique<SolverPetsc>();

    computerTimePattern = MPI_Wtime();
    prepareMatrixPattern();
    computerTimePattern = MPI_Wtime() - computerTimePattern;

    PetscPrintf(MPI_COMM_WORLD, "\n\n     femCompressibleFlows::setSolver()  .... ENDED ...\n\n");

    return 0;
}




int femCompressibleFlows::prepareMatrixPattern()
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n     femCompressibleFlows::prepareMatrixPattern()  .... STARTED ...\n\n");

    ntotdofs_global = Mesh->nNode_global*ndof;

    PetscPrintf(MPI_COMM_WORLD, "\n\n ntotdofs_global = %d \n\n", ntotdofs_global);

    // process the specified Dirichlet BCs
    setSpecifiedDOFs();

    MPI_Barrier(MPI_COMM_WORLD);

    prepareMatrixPatternGeneral(string("femCompressibleFlows"), Mesh, ndof,
                         dofs_specified_bool, globalDOFnumsAll, forAssyVecAll,
                         row_start, row_end, ntotdofs_local,
                         solverPetsc);

    MPI_Barrier(MPI_COMM_WORLD);

    PetscPrintf(MPI_COMM_WORLD, "\n\n     femCompressibleFlows::prepareMatrixPattern()  .... ENDED ...\n\n");

    return 0;
}







int  femCompressibleFlows::solveFullyImplicit()
{
    PetscPrintf(MPI_COMM_WORLD, " Solving with the Fully-Implicit Scheme \n\n\n");

    int  stepsCompleted=1, ii, jj, row, iter, iterPrevStep=0;

    PetscScalar *arrayTempSoln;
    Vec            vecseq;
    VecScatter     ctx;

    VecScatterCreateToAll(solverPetsc->solnVec, &ctx, &vecseq);


    setInitialConditions();
    saveSolution();
    postProcess();
    //writeOutputData();
    calcForcesOnBoundaries();

    double  rhsNorm0 = -1.0;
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

            if(iter == 1)
                rhsNorm0 = rhsNorm;

            PetscPrintf(MPI_COMM_WORLD, " Iteration = %d  \t RHS norm = %E \n", iter, rhsNorm);

            if(std::isnan(rhsNorm) || std::isinf(rhsNorm))
            {
                convergedFlag = false;
                throw runtime_error("NAN/INF found in RHS in femCompressibleFlows::solveFullyImplicit() ...");
            }

            if( (rhsNorm < config.solverparams.abs_tol) || (rhsNorm/rhsNorm0 < config.solverparams.rel_tol) )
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

                VectorXd correction(ntotdofs_global);
                for(ii=0; ii<ntotdofs_global; ++ii)
                    correction[ii] = arrayTempSoln[ii];
                VecRestoreArray(vecseq, &arrayTempSoln);

                soln += correction;

                /*
                if(!correction.allFinite())
                    throw runtime_error("Nonfinite Newton correction in compressible flow solver");
                if(ndim != 2 || !config.solverparams.newtonLineSearch)
                {
                    soln += correction;
                    continue;
                }
                const VectorXd before = soln;
                const bool wasFirstIteration = firstIteration;
                firstIteration = false;
                bool accepted = false;
                double stepLength = 1.0;
                for(int ls=0; ls<20; ++ls, stepLength*=0.5)
                {
                    soln = before + stepLength*correction;
                    for(const int dof : dofs_specified)
                        soln[dof] = before[dof] + (wasFirstIteration ? solnApplied[dof] : 0.0);
                    updateIterStep();
                    bool admissible = true;
                    for(int node=0; node<Mesh->getNumNodeGlobal(); ++node)
                        if(!(solnCur[4*node]>0.0 && solnCur[4*node+3]>0.0
                             && soln[4*node]>0.0 && soln[4*node+3]>0.0)
                           || !solnCur.segment<4>(4*node).allFinite())
                            admissible = false;
                    double trialNorm = std::numeric_limits<double>::infinity();
                    if(admissible)
                    {
                        solverPetsc->zeroMtx();
                        int localValid=1, globallyValid=1;
                        try { calcStiffnessAndResidual(iter); }
                        catch(const std::runtime_error& error)
                        {
                            if(std::string(error.what()).find("Nonpositive/nonfinite pressure or temperature") == std::string::npos)
                                throw;
                            localValid=0;
                        }
                        MPI_Allreduce(&localValid,&globallyValid,1,MPI_INT,MPI_MIN,MPI_COMM_WORLD);
                        if(globallyValid)
                        {
                            VecAssemblyBegin(solverPetsc->rhsVec);
                            VecAssemblyEnd(solverPetsc->rhsVec);
                            VecNorm(solverPetsc->rhsVec,NORM_2,&trialNorm);
                        }
                    }
                    if(std::isfinite(trialNorm) &&
                       (trialNorm <= (1.0-1.e-4*stepLength)*rhsNorm || trialNorm < config.solverparams.abs_tol))
                    {
                        accepted=true;
                        PetscPrintf(MPI_COMM_WORLD," Newton step length = %g, trial residual = %E\n",stepLength,trialNorm);
                        break;
                    }
                }
                firstIteration=wasFirstIteration;
                if(!accepted)
                {
                    soln=before;
                    updateIterStep();
                    PetscPrintf(MPI_COMM_WORLD," Newton line search failed; retrying time step.\n");
                    break;
                }
                */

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

            const double acceptedDt = myTime.dt;

            myTime.stck();

            /*
            if(myTime.cur > 0.1)
            {
              cout << "\n\n Time step size = " << myTime.dt << '\t' << myTime.dtMin << '\t' << myTime.dtMax << endl;
              myTime.dt = std::min(myTime.dtMax, acceptedDt*2.0);
            }

            if(ndim == 2 && tisdata.scheme_type == "BDF1")
            {
                // Grow cautiously after easy solves; retain the reduced step
                // after a retry instead of immediately restoring the failed dt.
                myTime.dt = std::min(myTime.dtMax, acceptedDt*(iter <= 5 ? 1.25 : 1.0));
                myTime.stack.assign(1, myTime.dt);
            }
            */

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





int femCompressibleFlows::calcStiffnessAndResidual(int iter)
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n femCompressibleFlows::calcStiffnessAndResidual ... STARTED \n\n");

    if(Mesh->getDimension() == 2)
    {
        //return calcStiffnessAndResidual2D_Viscous_Codex(iter);
        return calcStiffnessAndResidual2D_Viscous_Exact(iter);
        //return calcStiffnessAndResidual2D_Viscous_AutoDiff(iter);
    }
    else
        return calcStiffnessAndResidual3D(iter);

    PetscPrintf(MPI_COMM_WORLD, "\n\n femCompressibleFlows::calcStiffnessAndResidual ... ENDED \n\n");

    return 0;
}


/*
            A1n.setZero();
            A1n(0,0) = 0.0;
            A1n(0,1) = 1.0;
            A1n(0,2) = 0.0;
            A1n(0,3) = 0.0;

            A1n(1,0) = -((3.0-gamma)/2.0)*(q2/q1)*(q2/q1) + 0.5*(gamma-1.0)*(q3/q1)*(q3/q1);
            A1n(1,1) = (3.0-gamma)*q2/q1;
            A1n(1,2) = -(gamma-1.0)*q3/q1;
            A1n(1,3) = gamma-1.0;

            A1n(2,0) = -q2*q3/q1/q1;
            A1n(2,1) = q3/q1;
            A1n(2,2) = q2/q1;
            A1n(2,3) = 0.0;

            A1n(3,0) = (gamma-1.0)*(q2*q2*q2+q2*q3*q3)/q1/q1/q1 - gamma*q2*q4/q1/q1;
            A1n(3,1) = gamma*q4/q1-0.5*(gamma-1.0)*(3*q2*q2+q3*q3)/q1/q1;
            A1n(3,2) = -(gamma-1.0)*q2*q3/q1/q1;
            A1n(3,3) = gamma*q2/q1;

            A2n.setZero();
            A2n(0,0) = 0.0;
            A2n(0,1) = 0.0;
            A2n(0,2) = 1.0;
            A2n(0,3) = 0.0;

            A2n(1,0) = -q2*q3/q1/q1;
            A2n(1,1) = q3/q1;
            A2n(1,2) = q2/q1;
            A2n(1,3) = 0.0;

            A2n(2,0) = -((3.0-gamma)/2.0)*(q3/q1)*(q3/q1) + 0.5*(gamma-1.0)*(q2/q1)*(q2/q1);
            A2n(2,1) = -(gamma-1.0)*q2/q1;
            A2n(2,2) = (3.0-gamma)*q3/q1;
            A2n(2,3) = gamma-1.0;

            A2n(3,0) = (gamma-1.0)*(q2*q2*q3+q3*q3*q3)/q1/q1/q1 - gamma*q3*q4/q1/q1;
            A2n(3,1) = -(gamma-1.0)*q2*q3/q1/q1;
            A2n(3,2) = gamma*q4/q1-0.5*(gamma-1.0)*(3*q3*q3+q2*q2)/q1/q1;
            A2n(3,3) = gamma*q3/q1;
*/



int femCompressibleFlows::calcStiffnessAndResidual2D_Viscous_Exact(int iter)
{
    int  aa, ee, ii, jj, nn, row, col, ind, size1, size2, npElem;
    int  gp, nGP, TI, TIp1, TIp2, TIp3, TJ, TJp1, TJp2, TJp3;
    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  CI=4.0, Pres, ux, uy, Temp;
    double  fact, fact1, fact2, elemVol, charlen, param[2];
    double  xNode[50], yNode[50];
    double  tau1, tau2, tau3, tau_SUPG, tau_DC, veloMagn, acous_speed;

    VectorXd  bforce(2);

    VectorXd  Y(ndof);
    VectorXd  Yn(ndof);
    VectorXd  Ydot(ndof);
    VectorXd  dYdx(ndof);
    VectorXd  dYdy(ndof);
    VectorXd  dYndx(ndof);
    VectorXd  dYndy(ndof);

    MatrixXdRM  A0(4,4), A0n(4,4), A0n_Inv(4,4), A1n(4,4), A1(4,4), A2n(4,4), A2(4,4);
    MatrixXdRM  I4(4,4);  I4.setZero();  I4(0,0)=1.0;  I4(1,1)=1.0;  I4(2,2)=1.0;  I4(3,3)=1.0;
    MatrixXdRM  K_Conv(4,4), K_Diff(4,4), K_DC, W_SUPG;

    double  rho = config.rho;
    double  mu  = config.mu;
    double  lambda = -2.0*mu/3.0;
    //double  R = 0.714286;

    double  gamma = 1.4;
    double  Tinf  = 1.0;
    double  cv    = config.gasConstant/(gamma-1.0);
    double  cp    = cv + config.gasConstant;


    double  af  = tisdata.alpha_f;
    double  acceFact = tisdata.acceFact;

    bool axsy = false;

    vector<int> nodeNums, globalDOFnums, forAssyVec;
    vector<double>  gpts1, gpts2, gwts, elemVolGP;

    MatrixXdRM  matG(3,3);    matG.setZero();
    vector<VectorXd>  Nv, dNvdx, dNvdy;
    VectorXd  N, dNdx, dNdy;

    VectorXd  FconvX(4), FconvY(4), FviscX(4), FviscY(4), FpX(4), FpY(4), FtotalX(4), FtotalY(4);
    MatrixXdRM  grad_velo(2,2);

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
              cout << " Negative Jacobian in 'femCompressibleFlows::calcStiffnessAndResidual2D' for element " << ee << endl;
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

        N.resize(npElem);
        dNdx.resize(npElem);
        dNdy.resize(npElem);

        Klocal.setZero();
        Flocal.setZero();
        for(gp=0; gp<nGP; gp++)
        {
            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            computeBasisFunctions2D(false, elShape, npElem, param, xNode, yNode, N.data(), dNdx.data(), dNdy.data(), Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femCompressibleFlows::calcStiffnessAndResidual2D' for element " << ee << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;

            // compute solution and its derivative at the GP
            Y.setZero();
            Yn.setZero();
            Ydot.setZero();
            dYdx.setZero();
            dYdy.setZero();
            dYndx.setZero();
            dYndy.setZero();
            xx = 0.0; yy = 0.0;

            for(ii=0; ii<npElem; ii++)
            {
                xx += xNode[ii]*N[ii];
                yy += yNode[ii]*N[ii];

                nn = nodeNums[ii];
                TI   = nn*ndof;
                TIp1 = TI+1;
                TIp2 = TI+2;
                TIp3 = TI+3;

                b1 = solnCur[TI];
                b2 = solnCur[TIp1];
                b3 = solnCur[TIp2];
                b4 = solnCur[TIp3];

                Y[0]  += N[ii]*b1;
                Y[1]  += N[ii]*b2;
                Y[2]  += N[ii]*b3;
                Y[3]  += N[ii]*b4;

                dYdx[0] += dNdx[ii]*b1;
                dYdx[1] += dNdx[ii]*b2;
                dYdx[2] += dNdx[ii]*b3;
                dYdx[3] += dNdx[ii]*b4;

                dYdy[0] += dNdy[ii]*b1;
                dYdy[1] += dNdy[ii]*b2;
                dYdy[2] += dNdy[ii]*b3;
                dYdy[3] += dNdy[ii]*b4;

                Ydot[0] += N[ii]*solnDotCur[TI];
                Ydot[1] += N[ii]*solnDotCur[TIp1];
                Ydot[2] += N[ii]*solnDotCur[TIp2];
                Ydot[3] += N[ii]*solnDotCur[TIp3];

                b1 = solnPrev[TI];
                b2 = solnPrev[TIp1];
                b3 = solnPrev[TIp2];
                b4 = solnPrev[TIp3];

                Yn[0] += N[ii]*b1;
                Yn[1] += N[ii]*b2;
                Yn[2] += N[ii]*b3;
                Yn[3] += N[ii]*b4;

                dYndx[0] += dNdx[ii]*b1;
                dYndx[1] += dNdx[ii]*b2;
                dYndx[2] += dNdx[ii]*b3;
                dYndx[3] += dNdx[ii]*b4;

                dYndy[0] += dNdy[ii]*b1;
                dYndy[1] += dNdy[ii]*b2;
                dYndy[2] += dNdy[ii]*b3;
                dYndy[3] += dNdy[ii]*b4;
            }

            Pres = Y[0];    ux = Y[1];    uy = Y[2];    Temp = Y[3];

            if( (Pres <= 0.0) || (Temp <= 0.0) )
            {
              cout << " Pres = " << Pres << endl;
              cout << " Temp = " << Temp << endl;
              cout << " Negative pressure or temperature in 'femCompressibleFlows::calcStiffnessAndResidual2D' for element " << ee << endl;
              exit(1);
            }

            double  rho = Pres/(config.gasConstant*Temp);
            //double  e = cv*Temp + 0.5*(ux*ux + uy*uy);
            double  e = cv*Temp ;
            double  rDp = rho/Pres;
            double  rDT = rho/Temp;

            A0.setZero();
            A0(0,0) = rDp;                     A0(0,3) = -rDT;
            A0(1,0) = rDp*ux;  A0(1,1) = rho;  A0(1,3) = -rDT*ux;
            A0(2,0) = rDp*uy;  A0(2,2) = rho;  A0(2,3) = -rDT*uy;
            A0(3,0) = rDp*e;

            A1.setZero();
            A1(0,0) = rDp*ux;         A1(0,1) = rho;          A1(0,2) = 0.0;         A1(0,3) = -rDT*ux;
            A1(1,0) = rDp*ux*ux;      A1(1,1) = 2.0*rho*ux;   A1(1,2) = 0.0;         A1(1,3) = -rDT*ux*ux;
            A1(2,0) = rDp*ux*uy;      A1(2,1) = rho*uy;       A1(2,2) = rho*ux;      A1(2,3) = -rDT*ux*uy;
            A1(3,0) = rDp*ux*e;       A1(3,1) = rho*e;        A1(3,2) = 0.0;         A1(3,3) = 0.0;

            A2.setZero();
            A2(0,0) = rDp*uy;         A2(0,1) = 0.0;          A2(0,2) = rho;         A2(0,3) = -rDT*uy;
            A2(1,0) = rDp*uy*ux;      A2(1,1) = rho*uy;       A2(1,2) = rho*ux;      A2(1,3) = -rDT*uy*ux;
            A2(2,0) = rDp*uy*uy;      A2(2,1) = 0.0;          A2(2,2) = 2.0*rho*uy;  A2(2,3) = -rDT*uy*uy;
            A2(3,0) = rDp*uy*e;       A2(3,1) = 0.0;          A2(3,2) = rho*e;       A2(3,3) = 0.0;


            const double  pres_n = Yn[0];
            const double  ux_n   = Yn[1];
            const double  uy_n   = Yn[2];
            const double  Temp_n = Yn[3];

            const double  rho_n = pres_n/(config.gasConstant*Temp_n);
            const double  e_n   = cv*Temp_n + 0.5*(ux_n*ux_n + uy_n*uy_n);
            const double  rDp_n = rho_n/pres_n;
            const double  rDT_n = rho_n/Temp_n;

            A0n.setZero();
            A0n(0,0) = rDp_n;                          A0n(0,3) = -rDT_n;
            A0n(1,0) = rDp_n*ux_n;  A0n(1,1) = rho_n;  A0n(1,3) = -rDT_n*ux_n;
            A0n(2,0) = rDp_n*uy_n;  A0n(2,2) = rho_n;  A0n(2,3) = -rDT_n*uy_n;
            A0n(3,0) = rDp_n*e_n;

            A1n.setZero();
            A1n(0,0) = rDp_n*ux_n;           A1n(0,1) = rho_n;            A1n(0,2) = 0.0;         A1n(0,3) = -rDT_n*ux_n;
            A1n(1,0) = rDp_n*ux_n*ux_n;      A1n(1,1) = 2.0*rho_n*ux_n;   A1n(1,2) = 0.0;         A1n(1,3) = -rDT_n*ux_n*ux_n;
            A1n(2,0) = rDp_n*ux_n*uy_n;      A1n(2,1) = rho_n*uy_n;       A1n(2,2) = rho_n*ux_n;  A1n(2,3) = -rDT_n*ux_n*uy_n;
            A1n(3,0) = rDp_n*ux_n*e_n;       A1n(3,1) = rho_n*e_n;        A1n(3,2) = 0.0;         A1n(3,3) = 0.0;

            A2n.setZero();
            A2n(0,0) = rDp_n*uy_n;           A2n(0,1) = 0.0;          A2n(0,2) = rho_n;           A2n(0,3) = -rDT_n*uy_n;
            A2n(1,0) = rDp_n*uy_n*ux_n;      A2n(1,1) = rho_n*uy_n;   A2n(1,2) = rho_n*ux_n;      A2n(1,3) = -rDT_n*uy_n*ux_n;
            A2n(2,0) = rDp_n*uy_n*uy_n;      A2n(2,1) = 0.0;          A2n(2,2) = 2.0*rho_n*uy_n;  A2n(2,3) = -rDT_n*uy_n*uy_n;
            A2n(3,0) = rDp_n*uy_n*e_n;       A2n(3,1) = 0.0;          A2n(3,2) = rho_n*e_n;       A2n(3,3) = 0.0;


            //printMatrix(A1);
            //printMatrix(A2);

            acous_speed = sqrt(gamma*config.gasConstant*Temp_n);

            veloMagn = sqrt(ux_n*ux_n + uy_n*uy_n);

            // A gradient-based length resolves stretched elements conservatively.
            const double h = 2.0/sqrt(dNdx.squaredNorm()+dNdy.squaredNorm());
            const double diffusivity = std::max(4.0*mu/(3.0*rho_n),config.thermalConductivity/(rho_n*cp));

            const double invTauSpace = 2.0*(veloMagn+acous_speed)/h;
            const double invTauDiff  = 4.0*diffusivity/(h*h);
            const double invTauTime  = tisdata.scheme_type == "STEADY" ? 0.0 : 2.0/myTime.dt;

            tau_SUPG = config.stabilisation.tauSUPG/hypot(invTauTime,invTauSpace,invTauDiff);


            if( 2 < 1)
            {
            cout << " charlen = " << charlen << endl;
            cout << " veloMagn = " << veloMagn << endl;
            cout << " acous_speed = " << acous_speed << endl;
            cout << " tau1 = " << tau1 << endl;
            cout << " tau2 = " << tau2 << endl;
            cout << " tau_SUPG = " << tau_SUPG << endl;
            }

            tau_DC = 0.0*tau_SUPG;
            //tau_DC = config.stabilisation.tauDC * charlen * (veloMagn + acous_speed);


            bforce.setZero();
            if(config.bodyForce.timeFunction != -1)
            {
              double factor = config.timeFunctions[config.bodyForce.timeFunction]->getValue();
              bforce[0] = config.bodyForce.fx.getValue(xx, yy, 0.0, myTime.cur) * factor;
              bforce[1] = config.bodyForce.fy.getValue(xx, yy, 0.0, myTime.cur) * factor;
            }


            // Convective flux
            FconvX[0] = rho*ux;        FconvY[0] = rho*uy;
            FconvX[1] = rho*ux*ux;     FconvY[1] = rho*ux*uy;
            FconvX[2] = rho*uy*ux;     FconvY[2] = rho*uy*uy;
            FconvX[3] = rho*e*ux;      FconvY[3] = rho*e*uy;

            // Viscous flux
            grad_velo(0,0) = dYdx[1];    grad_velo(0,1) = dYdy[1];
            grad_velo(1,0) = dYdx[2];    grad_velo(1,1) = dYdy[2];

            FviscX[0] = 0.0;
            FviscX[1] = (2.0*mu+lambda)*grad_velo(0,0) + lambda*grad_velo(1,1);
            FviscX[2] = mu*(grad_velo(1,0)+grad_velo(0,1));
            FviscX[3] = config.thermalConductivity*dYdx[3];

            FviscY[0] = 0.0;
            FviscY[1] = mu*(grad_velo(0,1)+grad_velo(1,0));
            FviscY[2] = (2.0*mu+lambda)*grad_velo(1,1) + lambda*grad_velo(0,0);
            FviscY[3] = config.thermalConductivity*dYdy[3];

            // Pressure flux
            FpX[0] = 0.0;    FpY[0] = 0.0;
            FpX[1] = Pres;   FpY[1] = 0.0;
            FpX[2] = 0.0;    FpY[2] = Pres;
            FpX[3] = 0.0;    FpY[3] = 0.0;

            // Total flux
            //FtotalX = FconvX + FpX - FviscX;
            //FtotalY = FconvY + FpY - FviscY;
            FtotalX = FviscX - FpX;
            FtotalY = FviscY - FpY;

            A0n_Inv = A0n.inverse();


            for(ii=0;ii<npElem;ii++)
            {
                TI   = ndof*ii;
                TIp1 = TI+1;
                TIp2 = TI+2;
                TIp3 = TI+3;

                b1 = dNdx[ii]*dvol;
                b2 = dNdy[ii]*dvol;
                b4 = N[ii]*dvol;

                // Galerkin terms
                /////////////////////////////
                // Acceleration term + Convection term
                Flocal.segment(TI, 4) -= b4 * ( A0*Ydot + A1*dYdx+A2*dYdy );
                // Diffusion term
                // flux term
                Flocal.segment(TI, 4) += (b1*FtotalX+b2*FtotalY);

                // SUPG terms
                ///////////////////////////////
                W_SUPG = tau_SUPG * (A1n*b1+A2n*b2) * A0n_Inv;

                Flocal.segment(TI, 4) -= W_SUPG * ( A0*Ydot + A1*dYdx+A2*dYdy );

                // Discontinuity capturing term
                Flocal.segment(TI, 4) -= tau_DC * A0 * (b1*dYdx+b2*dYdy);

                for(jj=0;jj<npElem;jj++)
                {
                    TJ   = ndof*jj;
                    TJp1 = TJ+1;
                    TJp2 = TJ+2;
                    TJp3 = TJ+3;

                    // Galerkin terms
                    K_Conv = A1*dNdx(jj)+A2*dNdy(jj);

                    // Acceleration + Convection term
                    Klocal.block(TI, TJ, 4, 4) += b4 * (acceFact*A0*N(jj) + af*K_Conv );

                    // Diffusion term
                    K_Diff.setZero();
                    K_Diff(1,1) += b1 * dNdx(jj) * (lambda+2.0*mu);
                    K_Diff(1,2) += b1 * dNdy(jj) * lambda;
                    K_Diff(2,1) += b1 * dNdy(jj) * mu;
                    K_Diff(2,2) += b1 * dNdx(jj) * mu;
                    K_Diff(3,3) += b1 * dNdx(jj) * config.thermalConductivity;


                    K_Diff(1,1) += b2 * dNdy(jj) * mu;
                    K_Diff(1,2) += b2 * dNdx(jj) * mu;
                    K_Diff(2,1) += b2 * dNdx(jj) * lambda;
                    K_Diff(2,2) += b2 * dNdy(jj) * (lambda+2.0*mu);
                    K_Diff(3,3) += b2 * dNdy(jj) * config.thermalConductivity;

                    // Pressure term
                    K_Diff(1,0) -= b1*N(jj);
                    K_Diff(2,0) -= b1*N(jj);

                    Klocal.block(TI, TJ, 4, 4) += (af*K_Diff);

                    // SUPG terms
                    // Acceleration + Convection term
                    Klocal.block(TI, TJ, 4, 4) += W_SUPG * ( acceFact*A0*N(jj) + af*K_Conv );

                    // Discontinuity capturing term
                    //K_DC = tau_DC * A0 * (b1*dNdx(jj)+b2*dNdy(jj)) *af;

                    //Klocal.block(TI, TJ, 4, 4) += K_DC;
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






// Subroutine to compute the stiffness matrix and residual vector for 2D viscous compressible flows
// using automatic differentiation feature in the Eigen library.
int femCompressibleFlows::calcStiffnessAndResidual2D_Viscous_AutoDiff(int iter)
{
    int  aa, ee, ii, jj, nn, row, col, ind, size1, size2, npElem;
    int  gp, nGP, TI, TIp1, TIp2, TIp3, TJ, TJp1, TJp2, TJp3;
    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  CI=4.0, ux, uy, Temp, Pres;
    double  fact, fact1, fact2, elemVol, charlen, param[2];
    double  xNode[50], yNode[50];
    double  q1, q2, q3, q4, tau1, tau2, tau3, tau_SUPG, tau_DC, veloMagn, acous_speed;

    VectorXd  vel(2), velPrev(2), velPrev2(2), velExtr(2), velDot(2), velStar(2), velTemp(3);
    VectorXd  res(3), res2(2), dp(2), Du(2), bforce(2), gradTvel(2), rStab(3);

    VectorXd  U(ndof);
    VectorXd  Un(ndof);
    VectorXd  Udot(ndof);
    VectorXd  dUdx(ndof);
    VectorXd  dUdy(ndof);
    VectorXd  dUndx(ndof);
    VectorXd  dUndy(ndof);


    MatrixXdRM  gradPrev(2,2), gradStar(2,2);

    MatrixXdRM  A0n(4,4), A1n(4,4), A2n(4,4);
    MatrixXdRM  I4(4,4);  I4.setZero();  I4(0,0)=1.0;  I4(1,1)=1.0;  I4(2,2)=1.0;  I4(3,3)=1.0;

    double  rho = config.rho;
    double  mu  = config.mu;
    double  lambda = 2.0*mu/3.0;
    //double  R = 0.714286;

    double  gamma = 1.4;
    double  Tinf  = 1.0;
    double  cv    = config.gasConstant/(gamma-1.0);
    double  cp    = cv + config.gasConstant;


    double  af  = tisdata.alpha_f;
    double  acceFact = tisdata.acceFact;

    bool axsy = false;

    vector<int> nodeNums, globalDOFnums, forAssyVec;
    vector<double>  gpts1, gpts2, gwts, elemVolGP;

    MatrixXdRM  matG(3,3);    matG.setZero();
    vector<VectorXd>  Nv, dNvdx, dNvdy;
    VectorXd  N, dNdx, dNdy;

    // AD scalar with four derivative components
    using Derivatives = Eigen::Matrix<double, 16, 1>;
    using ADScalar    = Eigen::AutoDiffScalar<Derivatives>;
    using ADVector    = Eigen::Matrix<ADScalar, 16, 1>;

    using ADState = Eigen::Matrix<ADScalar, 4, 1>;
    using ADMatrix4 = Eigen::Matrix<ADScalar, 4, 4>;
    using ADMatrix2 = Eigen::Matrix<ADScalar, 2, 2>;

    ADVector  nodalU, nodalUdot;

    ADVector  rAD;

    ADState  FconvX, FconvY, FviscX, FviscY, FpX, FpY, FtotalX, FtotalY;
    ADMatrix4  A0, A1, A2;
    ADMatrix2  grad_velo, tau;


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

        for(int i=0; i<npElem; ++i)
        {
            for (int k=0; k<ndof; ++k)
            {
                const int local = i * ndof + k;
                const int global = nodeNums[i] * ndof + k;

                nodalU(local) = ADScalar(solnCur[global]);
                nodalU(local).derivatives()(local) = af;

                nodalUdot(local) = ADScalar(solnDotCur[global]);
                nodalUdot(local).derivatives()(local) = acceFact;
            }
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
              cout << " Negative Jacobian in 'femCompressibleFlows::calcStiffnessAndResidual2D' for element " << ee << endl;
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

        N.resize(npElem);
        dNdx.resize(npElem);
        dNdy.resize(npElem);

        Klocal.setZero();
        Flocal.setZero();


        for(int i=0; i<16; ++i)
        {
            rAD(i).value() = 0.0;
            rAD(i).derivatives().setZero();
        }


        for(gp=0; gp<nGP; gp++)
        {
            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            computeBasisFunctions2D(false, elShape, npElem, param, xNode, yNode, N.data(), dNdx.data(), dNdy.data(), Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femCompressibleFlows::calcStiffnessAndResidual2D' for element " << ee << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;

            // compute solution and its derivative at the GP
            //
            Un.setZero();
            dUndx.setZero();
            dUndy.setZero();
            xx = 0.0; yy = 0.0;

            for(ii=0; ii<npElem; ii++)
            {
                xx += xNode[ii]*Nv[gp][ii];
                yy += yNode[ii]*Nv[gp][ii];

                nn = nodeNums[ii];
                TI   = nn*ndof;
                TIp1 = TI+1;
                TIp2 = TI+2;
                TIp3 = TI+3;

                b1 = solnCur[TI];
                b2 = solnCur[TIp1];
                b3 = solnCur[TIp2];
                b4 = solnCur[TIp3];

                U[0]  += N[ii]*b1;
                U[1]  += N[ii]*b2;
                U[2]  += N[ii]*b3;
                U[3]  += N[ii]*b4;

                dUdx[0] += dNdx[ii]*b1;
                dUdx[1] += dNdx[ii]*b2;
                dUdx[2] += dNdx[ii]*b3;
                dUdx[3] += dNdx[ii]*b4;

                dUdy[0] += dNdy[ii]*b1;
                dUdy[1] += dNdy[ii]*b2;
                dUdy[2] += dNdy[ii]*b3;
                dUdy[3] += dNdy[ii]*b4;

                Udot[0] += N[ii]*solnDotCur[TI];
                Udot[1] += N[ii]*solnDotCur[TIp1];
                Udot[2] += N[ii]*solnDotCur[TIp2];
                Udot[3] += N[ii]*solnDotCur[TIp3];

                b1 = solnPrev[TI];
                b2 = solnPrev[TIp1];
                b3 = solnPrev[TIp2];
                b4 = solnPrev[TIp3];

                Un[0] += N[ii]*b1;
                Un[1] += N[ii]*b2;
                Un[2] += N[ii]*b3;
                Un[3] += N[ii]*b4;

                dUndx[0] += dNdx[ii]*b1;
                dUndx[1] += dNdx[ii]*b2;
                dUndx[2] += dNdx[ii]*b3;
                dUndx[3] += dNdx[ii]*b4;

                dUndy[0] += dNdy[ii]*b1;
                dUndy[1] += dNdy[ii]*b2;
                dUndy[2] += dNdy[ii]*b3;
                dUndy[3] += dNdy[ii]*b4;
            }

            double  pres_n = Un[0];
            double  ux_n   = Un[1];
            double  uy_n   = Un[2];
            double  Temp_n = Un[3];

            double  rho_n = pres_n/(config.gasConstant*Temp_n);
            double  e_n = cv*Temp_n + 0.5*(ux_n*ux_n + uy_n*uy_n);
            double  rDp_n = rho_n/pres_n;
            double  rDT_n = rho_n/Temp_n;

            A0n.setZero();
            A0n(0,0) = rDp_n;                     A0n(0,3) = -rDT_n;
            A0n(1,0) = rDp_n*ux_n;  A0n(1,1) = rho_n;  A0n(1,3) = -rDT_n*ux_n;
            A0n(2,0) = rDp_n*uy_n;  A0n(2,2) = rho_n;  A0n(2,3) = -rDT_n*uy_n;
            A0n(3,0) = rDp_n*e_n;

            A1n.setZero();
            A1n(0,0) = rDp_n*ux_n;           A1n(0,1) = rho_n;            A1n(0,2) = 0.0;         A1n(0,3) = -rDT_n*ux_n;
            A1n(1,0) = rDp_n*ux_n*ux_n+1.0;  A1n(1,1) = 2.0*rho_n*ux_n;   A1n(1,2) = 0.0;         A1n(1,3) = -rDT_n*ux_n*ux_n;
            A1n(2,0) = rDp_n*ux_n*uy_n;      A1n(2,1) = rho_n*uy_n;       A1n(2,2) = rho_n*ux_n;  A1n(2,3) = -rDT_n*ux_n*uy_n;
            A1n(3,0) = rDp_n*ux_n*e_n;       A1n(3,1) = rho_n*e_n;        A1n(3,2) = 0.0;         A1n(3,3) = 0.0;

            A2n.setZero();
            A2n(0,0) = rDp_n*uy_n;           A2n(0,1) = 0.0;          A2n(0,2) = rho_n;           A2n(0,3) = -rDT_n*uy_n;
            A2n(1,0) = rDp_n*uy_n*ux_n;      A2n(1,1) = rho_n*uy_n;   A2n(1,2) = rho_n*ux_n;      A2n(1,3) = -rDT_n*uy_n*ux_n;
            A2n(2,0) = rDp_n*uy_n*uy_n+1.0;  A2n(2,1) = 0.0;          A2n(2,2) = 2.0*rho_n*uy_n;  A2n(2,3) = -rDT_n*uy_n*uy_n;
            A2n(3,0) = rDp_n*uy_n*e_n;       A2n(3,1) = 0.0;          A2n(3,2) = rho_n*e_n;       A2n(3,3) = 0.0;


            ADState U, Udot, dUdx, dUdy;
            U.setConstant(ADScalar(0.0));
            Udot.setConstant(ADScalar(0.0));
            dUdx.setConstant(ADScalar(0.0));
            dUdy.setConstant(ADScalar(0.0));
            
            for (int i = 0; i < npElem; ++i)
            {
                for (int k = 0; k < ndof; ++k)
                {
                    const int local = i * ndof + k;
                    U(k)    += nodalU(local) * N(i);
                    Udot(k) += nodalUdot(local) * N(i);
                    dUdx(k) += nodalU(local) * dNdx(i);
                    dUdy(k) += nodalU(local) * dNdy(i);
                }
            }
            
            const ADScalar& Pres = U(0);
            const ADScalar& ux   = U(1);
            const ADScalar& uy   = U(2);
            const ADScalar& Temp = U(3);
            
            const ADScalar rho = Pres / (config.gasConstant * Temp);
            const ADScalar e   = cv * Temp + 0.5 * (ux * ux + uy * uy);
            const ADScalar rDp = rho / Pres;
            const ADScalar rDT = rho / Temp;

            //Pres = U[0];    ux = U[1];    uy = U[2];    Temp = U[3];

            if( (Pres.value() <= 0.0) || (Temp.value() <= 0.0) )
            {
              cout << " Pres = " << Pres.value() << endl;
              cout << " Temp = " << Temp.value() << endl;
              cout << " Negative pressure or temperature in 'femCompressibleFlows::calcStiffnessAndResidual2D' for element " << ee << endl;
              exit(1);
            }

            A0.setZero();
            A0(0,0) = rDp;                     A0(0,3) = -rDT;
            A0(1,0) = rDp*ux;  A0(1,1) = rho;  A0(1,3) = -rDT*ux;
            A0(2,0) = rDp*uy;  A0(2,2) = rho;  A0(2,3) = -rDT*uy;
            A0(3,0) = rDp*e;

            A1.setZero();
            A1(0,0) = rDp*ux;         A1(0,1) = rho;          A1(0,2) = 0.0;     A1(0,3) = -rDT*ux;
            A1(1,0) = rDp*ux*ux+1.0;  A1(1,1) = 2.0*rho*ux;   A1(1,2) = 0.0;     A1(1,3) = -rDT*ux*ux;
            A1(2,0) = rDp*ux*uy;      A1(2,1) = rho*uy;       A1(2,2) = rho*ux;  A1(2,3) = -rDT*ux*uy;
            A1(3,0) = rDp*ux*e;       A1(3,1) = rho*e;        A1(3,2) = 0.0;     A1(3,3) = 0.0;

            A2.setZero();
            A2(0,0) = rDp*uy;         A2(0,1) = 0.0;          A2(0,2) = rho;         A2(0,3) = -rDT*uy;
            A2(1,0) = rDp*uy*ux;      A2(1,1) = rho*uy;       A2(1,2) = rho*ux;      A2(1,3) = -rDT*uy*ux;
            A2(2,0) = rDp*uy*uy+1.0;  A2(2,1) = 0.0;          A2(2,2) = 2.0*rho*uy;  A2(2,3) = -rDT*uy*uy;
            A2(3,0) = rDp*uy*e;       A2(3,1) = 0.0;          A2(3,2) = rho*e;       A2(3,3) = 0.0;

            bforce.setZero();
            if(config.bodyForce.timeFunction != -1)
            {
              double factor = config.timeFunctions[config.bodyForce.timeFunction]->getValue();
              bforce[0] = config.bodyForce.fx.getValue(xx, yy, 0.0, myTime.cur) * factor;
              bforce[1] = config.bodyForce.fy.getValue(xx, yy, 0.0, myTime.cur) * factor;
            }

            //printMatrix(A1);
            //printMatrix(A2);

            // Convective flux
            FconvX[0] = rho*ux;        FconvY[0] = rho*uy;
            FconvX[1] = rho*ux*ux;     FconvY[1] = rho*ux*uy;
            FconvX[2] = rho*uy*ux;     FconvY[2] = rho*uy*uy;
            FconvX[3] = rho*e*ux;      FconvY[3] = rho*e*uy;

            // Viscous flux
            grad_velo(0,0) = dUdx[1];    grad_velo(0,1) = dUdy[1];
            grad_velo(1,0) = dUdx[2];    grad_velo(1,1) = dUdy[2];
            tau = mu*(grad_velo + grad_velo.transpose());
            tau(0,0) += lambda * (grad_velo(0,0)+grad_velo(1,1));
            tau(1,1) += lambda * (grad_velo(0,0)+grad_velo(1,1));

            FviscX[0] = 0.0;         FviscY[0] = 0.0;
            FviscX[1] = tau(0,0);    FviscY[1] = tau(1,0);
            FviscX[2] = tau(0,1);    FviscY[2] = tau(1,1);
            FviscX[3] = -config.thermalConductivity*dUdx[3];    FviscY[3] = -config.thermalConductivity*dUdy[3];
            
            // Pressure flux
            FpX[0] = 0.0;    FpY[0] = 0.0;
            FpX[1] = Pres;   FpY[1] = 0.0;
            FpX[2] = 0.0;    FpY[2] = Pres;
            FpX[3] = 0.0;    FpY[3] = 0.0;

            // Total flux
            FtotalX = FconvX + FpX - FviscX; 
            FtotalY = FconvY + FpY - FviscY;


            const ADScalar acous_speed = sqrt(gamma*config.gasConstant/rho_n);

            const ADScalar veloMagn = sqrt(ux_n*ux_n + uy_n*uy_n);

            const ADScalar tau1 = 2.0*(veloMagn + acous_speed)/charlen;

            const ADScalar tau2 = 2.0/myTime.dt;

            const ADScalar tau_SUPG = 1.0/sqrt(tau1*tau1 + tau2*tau2);
            //tau_SUPG *= config.stabilisation.tauSUPG;
            /*
            cout << " charlen = " << charlen << endl;
            cout << " veloMagn = " << veloMagn << endl;
            cout << " acous_speed = " << acous_speed << endl;
            cout << " tau1 = " << tau1 << endl;
            cout << " tau2 = " << tau2 << endl;
            cout << " tau_SUPG = " << tau_SUPG << endl;
            */

            //tau_DC = tau_SUPG;
            tau_DC = 0.0;

            for(ii=0;ii<npElem;ii++)
            {
                TI   = ndof*ii;
                TIp1 = TI+1;
                TIp2 = TI+2;
                TIp3 = TI+3;

                b1 = dNvdx[gp][ii]*dvol;
                b2 = dNvdy[gp][ii]*dvol;
                b4 = Nv[gp][ii]*dvol;

                // Galerkin terms
                /////////////////////////////
                // Acceleration term
                rAD.segment(TI, 4) += b4*A0*Udot;
                // flux term
                rAD.segment(TI, 4) += (b1*FtotalX+b2*FtotalY);

                // SUPG terms
                ///////////////////////////////
                rAD.segment(TI, 4) += (tau_SUPG*(A1n*b1+A2n*b2)) * ( A0*Udot + A1*dUdx + A2*dUdy );

                // Discontinuity capturing term
                //fact = tau_DC*dNdx(ii)*dvol;
                //rAD.segment(TI, 4) -= fact*dUdx;
            }
        } //gp

        for(int i=0; i<16; ++i)
        {
            Flocal(i) = -1.0 * rAD(i).value();
            for(int j=0; j<16; ++j)
            {
                Klocal(i,j) = rAD(i).derivatives()(j);
            }
        }
        if(ee == -10)
        {
          printMatrix(Klocal); printf("\n\n\n");
          printVector(Flocal); printf("\n\n\n");
        }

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




// Subroutine generated by Codex.
// Uses Eigen's auto-differentiation to compute the Jacobian and residual for the compressible flow equations in 2D.
// This implementation is more modern and leverages automatic differentiation for better accuracy and maintainability.
int femCompressibleFlows::calcStiffnessAndResidual2D_Viscous_Codex(int iter)
{
    using namespace CompressibleFlow2D;
    if(ndof != 4 || Mesh->getDimension() != 2)
        throw runtime_error("Primitive compressible assembly requires 2D and (p,ux,uy,T)");

    const double gasR=config.gasConstant, gamma=config.heatCapacityRatio;
    const double mu=config.mu, cp=gamma*gasR/(gamma-1.0);
    const double conductivity=config.thermalConductivity > 0.0 ? config.thermalConductivity : mu*cp/config.prandtl;
    const double af=tisdata.alpha_f, acceFact=tisdata.acceFact;
    if(config.stabilisation.tauSUPG < 0.0 || !std::isfinite(config.stabilisation.tauSUPG))
        throw runtime_error("tau_SUPG must be finite and nonnegative");

    if(config.stabilisation.tauDC < 0.0 || !std::isfinite(config.stabilisation.tauDC))
        throw runtime_error("tau_DC must be finite and nonnegative");


    for(int le=0; le<Mesh->getNumElemLocal(); ++le)
    {
        const int ee = Mesh->elemlist_local[le];

        const auto& nodeNums      = Mesh->elemConn[ee];
        const auto& globalDOFnums = globalDOFnumsAll[le];
        const auto& forAssyVec    = forAssyVecAll[le];

        const int npElem = nodeNums.size();
        const int size1 = npElem*ndof;

        const ElementShape elShape = getElementShape2D(npElem);

        vector<double> xNode(npElem), yNode(npElem), gpts1, gpts2, gwts;

        for(int ii=0;ii<npElem;++ii)
        {
            xNode[ii]=Mesh->NodePosOrig[nodeNums[ii]][0];
            yNode[ii]=Mesh->NodePosOrig[nodeNums[ii]][1];
        }

        const int nGP = getGaussPoints2D(npElem, gpts1, gpts2, gwts);

        MatrixXdRM Klocal = MatrixXdRM::Zero(size1,size1);

        VectorXd Flocal = VectorXd::Zero(size1);
        VectorXd N(npElem), dNdx(npElem), dNdy(npElem);
        MatrixXd hessian(npElem,3); // xx,xy,yy in physical coordinates

        for(int gp=0;gp<nGP;++gp)
        {
            double param[2]={gpts1[gp],gpts2[gp]},Jac;

            computeBasisFunctions2D(false,elShape,npElem,param,xNode.data(),yNode.data(),N.data(),dNdx.data(),dNdy.data(),Jac);
            
            if(!(Jac > 0.0) || !std::isfinite(Jac))
                throw runtime_error("Invalid Jacobian in compressible element "+to_string(ee));
            
            const double dvol = gwts[gp]*Jac;

            // Differentiate mapped first derivatives in reference coordinates,
            // then apply the inverse geometry mapping. This includes mapping
            // curvature, unlike simply transforming reference Hessians.
            // The existing basis API supplies only first derivatives.
            const double eps=1.0e-5;
            MatrixXd gxParam(npElem,2),gyParam(npElem,2);
            Eigen::Matrix2d mapping;
            for(int dir=0;dir<2;++dir)
            {
                double plus[2]={param[0],param[1]},minus[2]={param[0],param[1]},jacTmp;
                plus[dir]+=eps; minus[dir]-=eps;
                VectorXd Np(npElem),Nm(npElem),xp(npElem),xm(npElem),yp(npElem),ym(npElem);
                computeBasisFunctions2D(false,elShape,npElem,plus,xNode.data(),yNode.data(),Np.data(),xp.data(),yp.data(),jacTmp);
                computeBasisFunctions2D(false,elShape,npElem,minus,xNode.data(),yNode.data(),Nm.data(),xm.data(),ym.data(),jacTmp);
                gxParam.col(dir)=(xp-xm)/(2.0*eps);
                gyParam.col(dir)=(yp-ym)/(2.0*eps);
                mapping.col(dir).setZero();
                for(int ii=0;ii<npElem;++ii)
                {
                    mapping(0,dir)+=xNode[ii]*(Np[ii]-Nm[ii])/(2.0*eps);
                    mapping(1,dir)+=yNode[ii]*(Np[ii]-Nm[ii])/(2.0*eps);
                }
            }

            const Eigen::Matrix2d invMapping=mapping.inverse();
            const MatrixXd hx=gxParam*invMapping,hy=gyParam*invMapping;

            hessian.col(0) = hx.col(0);
            hessian.col(1) = 0.5*(hx.col(1)+hy.col(0));
            hessian.col(2) = hy.col(1);

            State<double> state;
            for(auto& field:state) field.setZero();
            State<double> previousState;
            for(auto& field:previousState) field.setZero();
            Vec4& previous=previousState[0];
            double xx=0.0,yy=0.0;
            for(int ii=0;ii<npElem;++ii)
            {
                const int TI=4*nodeNums[ii];
                const Vec4 yi=solnCur.segment<4>(TI);

                state[0]+=N[ii]*yi;
                state[1]+=N[ii]*solnDotCur.segment<4>(TI);
                state[2]+=dNdx[ii]*yi;
                state[3]+=dNdy[ii]*yi;
                state[4]+=hessian(ii,0)*yi;
                state[5]+=hessian(ii,1)*yi;
                state[6]+=hessian(ii,2)*yi;

                const Vec4 yn=solnPrev.segment<4>(TI);
                previous+=N[ii]*yn;
                previousState[1]+=N[ii]*solnDotPrev.segment<4>(TI);
                previousState[2]+=dNdx[ii]*yn;
                previousState[3]+=dNdy[ii]*yn;
                previousState[4]+=hessian(ii,0)*yn;
                previousState[5]+=hessian(ii,1)*yn;
                previousState[6]+=hessian(ii,2)*yn;

                xx+=N[ii]*xNode[ii]; yy+=N[ii]*yNode[ii];
            }

            if(debug) cout << " Element " << ee << " Gauss point " << gp << " at (" << xx << "," << yy << ") has state = " << state[0].transpose() << endl;

            if(!(state[0][0]>0.0 && state[0][3]>0.0 && previous[0]>0.0 && previous[3]>0.0)
                || !state[0].allFinite() || !previous.allFinite())
            {
                throw runtime_error("Nonpositive/nonfinite pressure or temperature in compressible element "+to_string(ee)
                                    +", gp="+to_string(gp)+", p="+to_string(state[0][0])+", T="+to_string(state[0][3])
                                    +", previous p="+to_string(previous[0])+", previous T="+to_string(previous[3]));
            }

            Eigen::Vector2d body = Eigen::Vector2d::Zero();
            const double factor = config.bodyForce.timeFunction >= 0 ? config.timeFunctions.at(config.bodyForce.timeFunction)->getValue() : 1.0;
            body[0] = factor*config.bodyForce.fx.getValue(xx,yy,0.0,myTime.cur);
            body[1] = factor*config.bodyForce.fy.getValue(xx,yy,0.0,myTime.cur);

            // Freeze only the SUPG test operator and tau at the preceding time
            // step. The physical Navier-Stokes residual is fully nonlinear.
            Mat4 ax,ay;
            inviscidOperators(previous,gasR,gamma,ax,ay);
            const double rho=previous[0]/(gasR*previous[3]);
            const double sound=sqrt(gamma*gasR*previous[3]);
            const double speed=hypot(previous[1],previous[2]);
            // A gradient-based length resolves stretched elements conservatively.
            const double h=2.0/sqrt(dNdx.squaredNorm()+dNdy.squaredNorm());
            const double diffusivity=std::max(4.0*mu/(3.0*rho),conductivity/(rho*cp));
            const double invTauSpace=2.0*(speed+sound)/h;
            const double invTauDiff=4.0*diffusivity/(h*h);
            const double invTauTime=tisdata.scheme_type == "STEADY" ? 0.0 : 2.0/myTime.dt;
            const double tau_SUPG=config.stabilisation.tauSUPG/hypot(hypot(invTauTime,invTauSpace),invTauDiff);

            // Automatic differentiation gives the exact physical-residual
            // tangent, including EOS, viscous work, heat flux and body force.
            State<AD> stateAD;
            for(int field=0;field<7;++field)
                for(int k=0;k<4;++k)
                {
                    stateAD[field][k].value()=state[field][k];
                    stateAD[field][k].derivatives().setZero();
                    stateAD[field][k].derivatives()[4*field+k]=1.0;
                }
            const auto r=evaluate(stateAD,gasR,gamma,mu,conductivity,body);
            // DC acts on conserved quantities; dimensional equation scaling
            // prevents energy from overwhelming the residual/gradient sensor.
            const double referenceSpeed=hypot(speed,sound);
            Vec4 dcScales;
            dcScales << rho,rho*referenceSpeed,rho*referenceSpeed,rho*referenceSpeed*referenceSpeed;
            // Lag the sensor with the SUPG operator. The diffusion flux still
            // uses the current conservative gradient, with its exact tangent.
            double nu_DC=0.0;
            if(config.stabilisation.tauDC>0.0)
            {
                const auto previousResidual=evaluate(previousState,gasR,gamma,mu,conductivity,body);
                nu_DC=discontinuityCapturing(previousState,previousResidual.strong,gasR,gamma,h,
                                            speed+sound,dcScales,config.stabilisation.tauDC).diffusivity;
            }
            //nu_DC = 0.0;
            const auto dc=conservativeDiffusion(stateAD,gasR,gamma,nu_DC);
            Vec4 ri,rx,ry,rs;
            for(int k=0;k<4;++k)
            {
                ri[k]=r.inviscid[k].value(); rx[k]=r.viscousX[k].value()+dc.x[k].value();
                ry[k]=r.viscousY[k].value()+dc.y[k].value(); rs[k]=r.strong[k].value();
            }
            for(int ii=0;ii<npElem;++ii)
            {
                const int TI=4*ii;
                const Mat4 Wi=tau_SUPG*(dNdx[ii]*ax+dNdy[ii]*ay);
                // Integrate only viscous fluxes by parts. Omitting their boundary
                // flux gives zero natural viscous traction/heat flux; at a stationary
                // no-slip wall the energy condition is therefore adiabatic.
                Flocal.segment<4>(TI)-=dvol*(N[ii]*ri+dNdx[ii]*rx+dNdy[ii]*ry+Wi*rs);
                for(int jj=0;jj<npElem;++jj)
                {
                    const double weights[7]={af*N[jj],acceFact*N[jj],af*dNdx[jj],af*dNdy[jj],af*hessian(jj,0),af*hessian(jj,1),af*hessian(jj,2)};
                    for(int k=0;k<4;++k)
                    {
                        Vec4 di=Vec4::Zero(),dx=Vec4::Zero(),dy=Vec4::Zero(),ds=Vec4::Zero();
                        for(int row=0;row<4;++row)
                            for(int field=0;field<7;++field)
                            {
                                const int index=4*field+k;
                                di[row]+=weights[field]*r.inviscid[row].derivatives()[index];
                                dx[row]+=weights[field]*(r.viscousX[row].derivatives()[index]+dc.x[row].derivatives()[index]);
                                dy[row]+=weights[field]*(r.viscousY[row].derivatives()[index]+dc.y[row].derivatives()[index]);
                                ds[row]+=weights[field]*r.strong[row].derivatives()[index];
                            }
                        Klocal.block<4,1>(TI,4*jj+k)+=dvol*(N[ii]*di+dNdx[ii]*dx+dNdy[ii]*dy+Wi*ds);
                    }
                }
            }
        } // Gauss points

        if(firstIteration)
        {
            for(int ii=0;ii<size1;++ii)
            {
                if(forAssyVec[ii] == -1)
                {
                    const double increment=solnApplied[globalDOFnums[ii]];
                    for(int jj=0;jj<size1;++jj)
                    {
                        if(forAssyVec[jj] != -1)
                          Flocal[jj]-=Klocal(jj,ii)*increment;
                    }
                }
            }
        }
        solverPetsc->assembleMatrixAndVectorSerial(forAssyVec,Klocal,Flocal);
        VecSetValues(solverPetsc->reacVec,size1,globalDOFnums.data(),Flocal.data(),ADD_VALUES);
    } // elements
    return 0;
}





int femCompressibleFlows::addExternalForces(double loadFact)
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




int femCompressibleFlows::computeErrors(int ind)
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








double femCompressibleFlows::computeElementErrors(int index)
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









int femCompressibleFlows::calcStiffnessAndResidual3D(int iter)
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
              cout << " Negative Jacobian in 'femCompressibleFlows::calcStiffnessAndResidualLinearised3D' " << endl;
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







int femCompressibleFlows::solveTimeStep()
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











