
#include "femINSmixedSemiImplicitScheme.h"
#include "util.h"
#include <chrono>
#include "KimMoinFlow.h"
#include "BasisFunctionsLagrange.h"
#include "MyTime.h"
#include "TimeFunction.h"
#include "QuadratureUtil.h"


extern  MyTime  myTime;
extern  bool    debug;




femINSmixedSemiImplicitScheme::femINSmixedSemiImplicitScheme()
{
    SCHEME_TYPE = SCHEME_TYPE_SEMIIMPLICIT;

    stabilisationFactors[0] = 0.0; //SUPG
    stabilisationFactors[1] = 0.0; //PSPG
    stabilisationFactors[2] = 0.0; //LSIC

}





femINSmixedSemiImplicitScheme::~femINSmixedSemiImplicitScheme()
{

}


int  femINSmixedSemiImplicitScheme::deallocatePetscObjects()
{

  return 0;
}




int femINSmixedSemiImplicitScheme::setSolver()
{
    //Eigen::initParallel();
    Eigen::setNbThreads(0);

    prepareMatrixPattern();

    setSolverDataForSemiImplicit();

    return 0;
}




int femINSmixedSemiImplicitScheme::calcMassMatrixForExplicitDynamics()
{
    cout << " femINSmixedSemiImplicitScheme::calcMassMatrixForExplicitDynamics() STARTED " << endl;

    ElementShape  elShape;
    int  dd, ee, ii, jj, nGP, gp;
    vector<int> nodeNums, nodeNumsPres, globalDOFnums, forAssyVecVelo, forAssyVecPres, vecTempInt;

    double  dvol, Jac, fact, elemVol, charlen, param[2];
    double  xNode[50], yNode[50];

    VectorXd  Nv(npElemVelo), dNvdx(npElemVelo), dNvdy(npElemVelo), Np(npElemPres), dNpdx(npElemPres), dNpdy(npElemPres);


    double  rho = config.rho;
    double  mu  = config.mu;


    vector<double>  gpts1, gpts2, gwts, elemVolGP;

    VectorXd  MlocalVelo(200), MlocalPres(30);

    // Compute global mass matrices
    //The Mass is assumed to be lumped so that the mass matrix is diagonal

    globalMassVelo.resize(nNode_Velo*ndim);
    globalMassVelo.setZero();

    globalMassPres.resize(nNode_Velo);
    globalMassPres.setZero();

    for(ee=0; ee<Mesh->nElem_global; ++ee)
    {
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

        elemVol=0.0;
        for(gp=0; gp<nGP; gp++)
        {
            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            // basis functions of pressure space
            computeBasisFunctions2D(false, elShape, npElemPres, param, xNode, yNode, &Np[0], &dNpdx[0], &dNpdy[0], Jac);

            // basis functions of velocity space
            computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[0], &dNvdx[0], &dNvdy[0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedSemiImplicitScheme::calcStiffnessAndResidualLinearised2D' " << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;

            elemVol += dvol;
        }//gp

        MlocalVelo.setZero();
        MlocalPres.setZero();

        fact = rho*elemVol/npElemVelo;
        for(ii=0; ii<npElemVelo; ii++)
        {
          jj = ii*ndim;
          MlocalVelo[jj]   = fact;
          MlocalVelo[jj+1] = fact;
        }

        fact = rho*elemVol/npElemPres;
        for(ii=0; ii<npElemPres; ii++)
        {
          MlocalPres[ii] = fact;
        }

        nodeNumsPres  = nodeNumsPresAll[ee];
        globalDOFnums = globalDOFnumsAll[ee];

        //Assemble the element mass to the global mass
        for(ii=0; ii<globalDOFnums.size(); ++ii)
        {
            globalMassVelo(globalDOFnums[ii])   +=  MlocalVelo(ii);
        }

        for(ii=0; ii<npElemPres; ++ii)
        {
            globalMassPres(nodeNumsPres[ii]) += MlocalPres(ii);
        }
    }

    //printVector(globalMassVelo);
    //printVector(globalMassPres);

    cout << " femINSmixedSemiImplicitScheme::calcMassMatrixForExplicitDynamics() FINISHED " << endl;

    return 0;
}




int femINSmixedSemiImplicitScheme::setSolverDataForSemiImplicit()
{
    cout << " femINSmixedSemiImplicitScheme::setSolverDataForSemiImplicit() ... STARTED " << endl;


    int  ee, ii, jj, size1, size2, row, col;
    vector<int>  vecIntTemp(10);

    // inverse of Kuu matrix
    matMuuInv.setZero();
    matMuuInv.resize(veloDOF, veloDOF);
    matMuuInv.reserve(veloDOF);

    for(ii=0; ii<veloDOF; ii++)
    {
      matMuuInv.coeffRef(ii,ii) = 0.0;
    }

    VectorXi  nnzVec(veloDOF);

    // Kup matrix
    matKup.setZero();
    matKup.resize(veloDOF, presDOF+lambdaDOF);
    matKup.reserve(ceil(presDOF*veloDOF*0.1));
    jj = ceil(presDOF*0.2);

    for(ii=0; ii<veloDOF; ii++)
      nnzVec(ii) = jj;
    matKup.reserve(nnzVec);

    // Kpu matrix
    matKpu.setZero();
    matKpu.resize(presDOF+lambdaDOF, veloDOF);
    matKpu.reserve(ceil(presDOF*veloDOF*0.1));
    matKpu.reserve(nnzVec);

    // Schur complement matrix
    matSchur.setZero();
    matSchur.resize(presDOF+lambdaDOF, presDOF+lambdaDOF);
    matSchur.reserve(ceil(presDOF*presDOF*0.2));
    matSchur.reserve(nnzVec);

    vector<int>  forAssyVecVelo, forAssyVecPres, globalDOFnums;

    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
        globalDOFnums  = globalDOFnumsAll[ee];
        forAssyVecVelo = forAssyVecVeloAll[ee];
        forAssyVecPres = forAssyVecPresAll[ee];

        size1 = forAssyVecVelo.size();
        size2 = forAssyVecPres.size();

        for(ii=0; ii<size2; ii++)
        {
          row = forAssyVecPres[ii];

          if(row != -1)
          {
            for(jj=0; jj<size1; jj++)
            {
              col = globalDOFnums[jj];

              if(col != -1)
              {
                matKup.coeffRef(col, row) = 0.0;
                matKpu.coeffRef(row, col) = 0.0;
              }
            }
            for(jj=0; jj<size2; jj++)
            {
              col = forAssyVecPres[jj];

              if(col != -1)
              {
                matSchur.coeffRef(row, col) = 0.0;
              }
            }
          }//if(row != -1)
        } //for(ii=0;)
    } //for(ee=0;)


    cout << " setSolverDataForSemiImplicit () ... adding matrix entries for Lambdas " << endl;
/*
    ImmersedIntegrationElement *lme;

    for(int bb=0;bb<ImmersedBodyObjects.size();bb++)
    {
      for(int iie=0; iie<ImmersedBodyObjects[bb]->getNumberOfElements(); iie++)
      {
        lme = ImmersedBodyObjects[bb]->ImmIntgElems[iie];

        size1 = lme->forAssyVec.size();

        ee = ImmersedElements[iie]->elemNums[0];

        size2 = elems[ee]->forAssyVecVelo.size();

        cout << " Lambdas " << iie << '\t' << size1 << '\t' << size2 << endl;

        printVector(ImmersedElements[iie]->forAssyVec);
        printVector(elems[ee]->forAssyVecVelo);

        for(ii=0; ii<size1; ii++)
        {
          row = ImmersedElements[iie]->forAssyVec[ii];

          if(row != -1)
          {
            row += presDOF;

            for(jj=0; jj<size2; jj++)
            {
              col = elems[ee]->forAssyVecVelo[jj];

              if(col != -1)
              {
                matKpu.coeffRef(row, col) = 0.0;
                matKup.coeffRef(col, row) = 0.0;
              }
            }

            for(jj=0; jj<size1; jj++)
            {
              col = ImmersedElements[iie]->forAssyVec[jj];
              if(col != -1)
              {
                col += presDOF;

                matSchur.coeffRef(row, col) = 0.0;
              }
            }

          }//if(row != -1)
        } //for(ii=0;)
      }
    } //for(ee=0;)
*/

    matMuuInv.makeCompressed();
    matKup.makeCompressed();
    matKpu.makeCompressed();
    matSchur.makeCompressed();

    cout << " setSolverDataForSemiImplicit() ... ENDED " << endl;

    return 0;
}




int femINSmixedSemiImplicitScheme::updateMatricesSemiImplicit()
{
    PetscPrintf(MPI_COMM_WORLD, "\n femINSmixedSemiImplicitScheme::updateMatricesSemiImplicit() \n\n");

    int  aa, ee, ii, jj, row, col, ind, size1, size2;
    int  gp, nGP, TI, TIp1, TIp2, TJ, TJp1, TJp2;

    int  nsize_velo = rhsVecVelo.rows();
    int  nsize_pres = rhsVecPres.rows();

    ElementShape  elShape;

    double  b1, b2, b3, b4, dvol, Jac, elemVol, param[2];
    double  xNode[50], yNode[50];

    VectorXd  Nv(npElemVelo), dNvdx(npElemVelo), dNvdy(npElemVelo), Np(npElemPres), dNpdx(npElemPres), dNpdy(npElemPres);

    vector<int> nodeNums, nodeNumsPres, globalDOFnums, forAssyVecVelo, forAssyVecPres, vecTempInt;
    vector<double>  gpts1, gpts2, gwts;

    MatrixXdRM  Kup(ndim*npElemVelo,npElemPres);

    matKup *= 0.0;
    matKpu *= 0.0;

    // loop over elements and compute matrix and residual
    //PetscPrintf(MPI_COMM_WORLD, "\n Element loop \n\n");
    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
    //if(Mesh->elem_proc_id[ee] == this_mpi_proc)
    //{
        //cout << " ee = " << ee << endl;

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

        //elShape  = getElementShape2D(npElemVelo);
        elShape = ELEM_SHAPE_TRIA_BERNSTEIN;

        Kup.setZero();

        for(gp=0; gp<nGP; gp++)
        {
            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            // basis functions of pressure space
            computeBasisFunctions2D(false, elShape, npElemPres, param, xNode, yNode, &Np[0], &dNpdx[0], &dNpdy[0], Jac);

            // basis functions of velocity space
            computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[0], &dNvdx[0], &dNvdy[0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedSemiImplicitScheme::calcStiffnessAndResidualLinearised2D' " << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;

            for(ii=0; ii<npElemVelo; ii++)
            {
                TI   = ndim*ii;
                TIp1 = TI+1;

                b1 = dNvdx[ii]*dvol;
                b2 = dNvdy[ii]*dvol;
                b4 = Nv[ii]*dvol;

                for(jj=0; jj<npElemPres; jj++)
                {
                    Kup(TI,   jj) += (b1*Np[jj]);
                    Kup(TIp1, jj) += (b2*Np[jj]);
                }
            }

        } //gp

        // add contributions from boundary conditions

        //printMatrix(Kuu); printf("\n\n\n");
        //printVector(FlocalVelo); printf("\n\n\n");

        forAssyVecVelo = forAssyVecVeloAll[ee];
        forAssyVecPres = forAssyVecPresAll[ee];

        size1 = forAssyVecVelo.size();
        size2 = forAssyVecPres.size();

        for(ii=0; ii<size1; ii++)
        {
            row = forAssyVecVelo[ii];
            if( row != -1 )
            {
                for(jj=0; jj<size2; jj++)
                {
                    col = forAssyVecPres[jj];
                    if( col != -1 )
                    {
                        matKup.coeffRef(row, col) -= Kup(ii,jj);
                        matKpu.coeffRef(col, row) += Kup(ii,jj);
                    }
                }
            }
        }

        //PetscPrintf(MPI_COMM_WORLD, "\n Step 1 - Assembling  %d \n ", ee);
        // assemble matrices and vectors
        //MatSetValues(solverPetscProjSchemeStep1->mtx,    size1, &(forAssyVecVelo[0]), size1, &(forAssyVecVelo[0]), &Kuu(0,0), ADD_VALUES);
        //VecSetValues(solverPetscProjSchemeStep1->rhsVec, size1, &(forAssyVecVelo[0]), &FlocalVelo[0], ADD_VALUES);

    //} // if(elem_proc_id[ee] == this_proc_id)
    } //Element Loop


    cout << " adding matrix entries for Lambdas " << endl;
/*
    myPoint coords_global, coords_local;
    vector<double>  Nf(9), dNf_du1(9), dNf_du2(9);
    MatrixXdRM  Khorz(2, 18);
    Khorz.setZero();

    for(int ime=0; ime<nImmersedElems; ime++)
    {
        size1 = ImmersedElements[ime]->forAssyVec.size();

        int elnum = ImmersedElements[ime]->elemNums[0];

        size2 = elems[elnum]->forAssyVecVelo.size();

        //cout << " Lambdas " << ime << '\t' << size1 << '\t' << size2 << endl;

        //elems[elnum]->findLocalCoordinates(nodeCoords, ImmersedElements[ime]->coords, coords_local);

        BernsteinBasisFunsQuad(2, coords_local(0), coords_local(1), &Nf[0], &dNf_du1[0], &dNf_du2[0]);

        for(ii=0; ii<9; ii++)
        {
            Khorz(0, ii*2)   = Nf[ii];
            Khorz(1, ii*2+1) = Nf[ii];
        }

        //printMatrix(Khorz);

        for(ii=0; ii<size1; ii++)
        {
          row = ImmersedElements[ime]->forAssyVec[ii];

          if(row != -1)
          {
            row += presDOF;

            //cout << "row = " << ii << '\t' << row << endl;

            for(jj=0; jj<size2; jj++)
            {
              col = elems[elnum]->forAssyVecVelo[jj];

              if(col != -1)
              {
                matKpu.coeffRef(row, col) += Khorz(ii, jj);
                matKup.coeffRef(col, row) += Khorz(ii, jj);
              }
            }
          }//if(row != -1)
        } //for(ii=0;)
    } //for(ee=0;)
*/


    return 0;
}


//
int  femINSmixedSemiImplicitScheme::solveSchurComplementProblem()
{
    //cout << " SolverEigen::solverSchurExplicitDirect() ... STARTED " << endl;
    //  Kuu*x1 + Kup*x2 = f1
    //  Kpu*x1 + Kpp*x2 = f2
    //
    //  Kuu*x1 = f1 - Kup*x2
    //  S*x2 = f2 - Kpu*KuuInv*f1
    //
    //  S = Kpp - Kpu*KuuInv*Kup,  Schur complement

    // compute the Schur complement
    //if( (count % frequency) == 0 )
    //{
      //cout <<  "Updating the Schur complement solver " <<  endl;
//       matSchur = matKpp - matKpu*(matMuuInv*matKup);
//       matSchur.makeCompressed();
//
//       solverSchur.compute(matSchur);
    //}

    //cout << matS << endl;

    //auto  time1 = chrono::steady_clock::now();

    //printVector(rhsVecVelo);
    //printVector(rhsVecPres);

    VectorXd  r2 = matKpu*(matMuuInv*rhsVecVelo) - rhsVecPres;
    //printVector(r2);
    //solverSchur.compute(matSchur);
    VectorXd  presTemp = solverSchur.solve(r2);

    //presIncr = solverSchur.solveWithGuess(r2, presIncr);
    //printVector(presIncr);

    velo = matMuuInv*(rhsVecVelo - matKup*presTemp);
    //printVector(veloIncr);


    for(int ii=0; ii<presDOF; ii++)
    {
      pres[assyForSolnPres[ii]]   =  presTemp[ii];
    }

    for(int ii=0; ii<lambdaDOF; ii++)
    {
      lambdas[ii]   =  presTemp[presDOF+ii];
    }


    //cout << solverSchur.info() << '\t' << solverSchur.error() << '\t' << solverSchur.iterations() << endl;

    //cout << " SolverEigen::solverSchurExplicitDirect() ... FINISHED " << endl;

    return 0;
}
//







/*
int  femINSmixedSemiImplicitScheme::solveSchurComplementProblem()
{
    cout << " SolverEigen::solverSchurExplicitDirect() ... STARTED " << endl;

    //printf("\n \t   Number of Velocity DOF    =  %5d\n\n", veloDOF);
    //printf("\n \t   Number of Pressure DOF    =  %5d\n\n", presDOF);
    //printf("\n \t   Number of Immersed DOF    =  %5d\n\n", lambdaDOF);
    //printf("\n \t   Number of Solid DOF       =  %5d\n\n", totalDOF_Solid);
    //printf("\n \t   Total number of DOF       =  %5d\n\n", totalDOF);

    int  ii, jj, k;

    //SparseMatrixXd  matK;

    matK.resize(totalDOF, totalDOF);                        //    matK.reserve(totalDOF*totalDOF*0.2);

    VectorXi  nnzVec(totalDOF);

    jj = ceil(veloDOF*0.1);
    //cout << " jj = " << jj << endl;

    for(ii=0; ii<totalDOF; ii++)
      nnzVec(ii) = jj;

    matK.reserve(nnzVec);

    for(k=0; k<matMuuInv.outerSize(); ++k)
    {
      for(SparseMatrixXd::InnerIterator it(matMuuInv,k); it; ++it)
      {
        ii = it.row();
        jj = it.col();

        matK.coeffRef(ii, jj) = amDgammaDt/it.value();
      }
    }


    for(k=0; k<matKpu.outerSize(); ++k)
    {
      for(SparseMatrixXd::InnerIterator it(matKpu,k); it; ++it)
      {
        ii = it.row()+veloDOF;
        jj = it.col();

        matK.coeffRef(ii, jj) = it.value();
        matK.coeffRef(jj, ii) = it.value();
      }
    }
    matK.makeCompressed();

    //cout << "bbbbbbbbbbbbbbbb" << endl;

    //VectorXd  rhsTemp(totalDOF),  solnTemp(totalDOF);
    rhsVec.resize(totalDOF),  soln.resize(totalDOF);

    for(ii=0; ii<veloDOF; ii++)
      rhsVec(ii) = rhsVecVelo(ii);

    for(ii=0; ii<presDOF+lambdaDOF; ii++)
      rhsVec(veloDOF+ii) = rhsVecPres(ii);

    //cout << "ccccccccccccccccc" << endl;

    //SuperLU<SparseMatrixXd > solverSchur;
    //SparseLU<SparseMatrix<double> > solverSchur;
    //solverSchur.compute(matK);

    //solnTemp = solverSchur.solve(rhsTemp);

    initialise_pardiso();
    factoriseAndSolve_pardiso();

    //cout << "ccccccccccccccccc" << endl;

    if (veloIncr.rows() != veloDOF)
        veloIncr.resize(veloDOF);

    if (presIncr.rows() != presDOF)
        presIncr.resize(presDOF);

    if (lambdasIncr.rows() != lambdaDOF)
        lambdasIncr.resize(lambdaDOF);

    for(ii=0; ii<veloDOF; ii++)
    {
      veloIncr[ii] = soln[ii];
    }

    //cout << "bbbbbbbbbbbbbbbb" << endl;

    for(ii=0; ii<presDOF; ii++)
    {
      presIncr[ii] = soln[veloDOF+ii];
    }

    for(ii=0; ii<lambdaDOF; ii++)
    {
        lambdasIncr[ii] = soln[veloDOF+presDOF+ii];
    }

    //printVector(veloIncr);
    //printVector(presIncr);
    //printVector(lambdasIncr);


    //cout << " SolverEigen::solverSchurExplicitDirect() ... FINISHED " << endl;

    return 0;
}
*/




int  femINSmixedSemiImplicitScheme::solveStep()
{
  return 0;
}





int  femINSmixedSemiImplicitScheme::solve()
{
    cout << " Solving with the Semi-Implicit Scheme " << endl;

    velo.setZero();      veloPrev.setZero();      veloCur.setZero();
    veloDot.setZero();   veloDotPrev.setZero();   veloDotCur.setZero();
    pres.setZero();      presPrev.setZero();      presCur.setZero();
    presDot.setZero();   presDotPrev.setZero();   presDotCur.setZero();

    int  stepsCompleted=1;
    int  aa, bb, dd, ee, ii, jj, kk, count, row, col, ind, n1, n2;

    double  norm_velo=1.0, norm_pres=1.0, norm_velo_rel=1.0, norm_pres_rel=1.0;
    double  fact, fact1, fact2;
    double  dtgamma11, dtgamma12, norm_velo_diff, norm_pres_diff;
    double  am = 1.0;
    //double  gamma = 0.5+am;
    double  gamma = 1.5;

    vector<int>  nodeNums, nodeNumsPres, globalDOFnums;

    VectorXd  FlocalVelo(npElemVelo*ndof), FlocalPres(npElemPres);
    VectorXd  TotalForce(3), rhsVecVeloMid1, veloMid(nNode_Velo*ndim);


    double tstart = 0.0;//omp_get_wtime();

    amDgammaDt = am/(gamma*myTime.dt);


    matMuuInv *= 0.0;
    calcMassMatrixForExplicitDynamics();

    //printVector(globalMassVelo);

    for(ii=0; ii<veloDOF; ii++)
    {
      //globalMassVelo[ii] = globalMassVelo[ii]*amDgammaDt;

      matMuuInv.coeffRef(ii,ii) = 1.0/(globalMassVelo[ii]*amDgammaDt);
      //cout << ii << '\t' << matMuuInv.coeffRef(ii,ii) << endl;
    }

    for(ii=0; ii<dofs_specified_velo.size(); ii++)
    {
      row = dofs_specified_velo[ii];

      matMuuInv.coeffRef(row, row) = 1.0;
    }


    matMuuInv.makeCompressed();

    updateMatricesSemiImplicit();

    matSchur = matKpu*(matMuuInv*matKup);
    matSchur.makeCompressed();

    /*
    cout << " matKpu " << endl;
    cout << matKpu << endl;
    cout << endl;    cout << endl;    cout << endl;
    cout << "matKup " << endl;
    cout << matKup << endl;
    cout << endl;    cout << endl;    cout << endl;
    cout << "matSchur "<< endl;
    cout << matSchur << endl;
    cout << endl;    cout << endl;    cout << endl;

    cout << "matSchur.rows()" << '\t' << "matSchur.cols()" << endl;
    cout << matSchur.rows() << '\t' << matSchur.cols() << endl;
    */

    //solverSchur.preconditioner().setDroptol(1.0e-2);
    //solverSchur.preconditioner().setFillfactor(2);
    //solverSchur.setTolerance(1.0e-8);

    solverSchur.compute(matSchur);

    //velo=veloApplied;
    //setInitialConditions();
    postProcess();

    timeNow=0.0;


    // resize and initialise rhs vectors
    // global full size vector
    rhsVecVeloTemp.resize(nNode_Velo*ndim);
    rhsVecVeloTemp.setZero();

    rhsVecVeloMid1 = rhsVecVeloTemp;

    if( (npElemVelo == 7) || (npElemVelo == 11) || (npElemVelo == 20) )
      rhsVecPresTemp.resize(npElemPres*Mesh->nElem_global);
    else
      rhsVecPresTemp.resize(nNode_Velo);
    rhsVecPresTemp.setZero();

    // used for the solution
    rhsVecVelo.resize(veloDOF);
    rhsVecVelo.setZero();

    rhsVecPres.resize(presDOF+lambdaDOF);
    rhsVecPres.setZero();


    //Time loop
    while( (myTime.cur <= (config.solverparams.timeFinal - EPSILON)) && (stepsCompleted <= config.solverparams.stepsMax) )
    {
        myTime.update();

        // update time functions
        for(auto& tmf : config.timeFunctions)
          tmf->update();

        //double  time1 = omp_get_wtime();
        //printf(" ==================================================================== \n");
        //printf(" Time step number     =  %d  \n", stepsCompleted);
        //printf(" Time step size       =  %f  \n", myTime.dt);
        //printf(" Current time         =  %f  \n", myTime.cur);
        //printf(" ==================================================================== \n");

        // set Dirichlet boundary conditions
        setBoundaryConditions();

        rhsVecVeloTemp.setZero();
        rhsVecVeloMid1.setZero();
        rhsVecPresTemp.setZero();

        calcResidualForSemiImplicitScheme();

        //printVector(rhsVecVeloTemp);
        //printVector(rhsVecPresTemp);

        // Actual time, critical time step scaled by used-specified CFL number
        //cout << "dtCrit = " << dtCrit << endl;
        //myTime.dt = dtCrit*CFL;

        //#pragma omp parallel private(ee, ii, jj, kk, dd) default(shared)
        //{

          amDgammaDt = am/(gamma*myTime.dt);

          if(lambdaDOF > 0)
            applyInterfaceTerms2D();

          // Add specified nodal force
          //addExternalForces(loadFactor);

          // add contribution from terms in acceleration
          fact1 = 1.0-am/gamma;
          for(ii=0; ii<rhsVecVeloTemp.size(); ii++)
          {
            rhsVecVeloTemp[ii] += ( globalMassVelo[ii]*(amDgammaDt*veloPrev[ii] - fact1*veloDotPrev[ii]) );
          }

          //printVector(rhsVecVeloTemp);
          //printVector(rhsVecPresTemp);

          rhsVecVelo.setZero();
          rhsVecPres.setZero();

          for(ii=0; ii<veloDOF; ii++)
          {
            //jj = assyForSolnVelo[ii];

            rhsVecVelo[ii]   =  rhsVecVeloTemp[ii];
            //rhsVecVelo[ii]  +=  (fact*globalMassVelo[jj])*veloDotPrev[jj];
          }

          for(ii=0; ii<presDOF; ii++)
          {
            rhsVecPres[ii]  =  rhsVecPresTemp[assyForSolnPres[ii]];
          }

          for(ii=0; ii<lambdaDOF; ii++)
          {
            rhsVecPres[presDOF+ii]  =  rhsVecPresTemp[presDOF+ii];
          }


          // set Ditichlet BCs
          // set diagonal entries as 1.0 for the specified DOFs
          // replace the RHS with the value of the specified DOF
          double  value = 1.0;
          for(int ii=0; ii<dofs_specified_velo.size(); ii++)
          {
            row = dofs_specified_velo[ii];

            rhsVecVelo[row]  =  veloApplied[row];
            //VecSetValue(solverPetsc->rhsVec, row, veloApplied[row], ADD_VALUES);
          }

          for(int ii=0; ii<dofs_specified_pres.size(); ii++)
          {
            row = dofs_specified_pres[ii];

            rhsVecPres[row]  =  presApplied[assyForSolnPres[row]];

            //row = veloDOF + dofs_specified_pres[ii];
            //VecSetValue(solverPetsc->rhsVec, row, presApplied[assyForSolnPres[dofs_specified_pres[ii]]], ADD_VALUES);
          }


          // compute the solution at t_{n+1}
          solveSchurComplementProblem();

          //printVector(pres);


          // calculate acceleration
          veloDot = (1.0/gamma/myTime.dt)*(velo-veloPrev) + ((gamma-1.0)/gamma)*veloDotPrev;

          // compute the norms and store the variables
          norm_velo = 0.0;
          norm_velo_diff = 0.0;
          for(ii=0; ii<velo.size(); ii++)
          {
            norm_velo += velo[ii]*velo[ii];

            fact1 = velo[ii]-veloPrev[ii];
            norm_velo_diff += fact1*fact1;
          }

          norm_pres = 0.0;
          norm_pres_diff = 0.0;
          for(ii=0; ii<pres.size(); ii++)
          {
            norm_pres += pres[ii]*pres[ii];

            fact1 = pres[ii]-presPrev[ii];
            norm_pres_diff += fact1*fact1;
          }
        //}

        if( std::isnan(norm_velo) || std::isnan(norm_pres) )
        {
          cerr << " NAN encountered in the solution ... " << endl;
          cerr << " Program has been terminated ... " << endl;
          exit(-1);
        }

        if(stepsCompleted > 1)
        {
          norm_velo_rel = sqrt(norm_velo_diff/norm_velo);
          norm_pres_rel = sqrt(norm_pres_diff/norm_pres);
        }

        // store the variables
        //veloPrev3  = veloPrev2;
        veloPrev2   = veloPrev;
        veloPrev    = velo;
        veloDotPrev = veloDot;

        //presPrev3  = presPrev2;
        presPrev2  = presPrev;
        presPrev   = pres;

        if( (stepsCompleted % config.solverparams.outputFrequency == 0) || (norm_velo_rel < config.solverparams.abs_tol) )
        {
          cout << " Steps completed = " << stepsCompleted << '\t'
             << "Time step = " << myTime.dt << '\t'
             << "Current time = " << myTime.cur << '\t'
             << " velocity norm = " << norm_velo_rel << '\t'
             << " pressure norm = " << '\t' << norm_pres_rel << endl;


            postProcess();
        }

        reacVec = rhsVecVeloTemp;
        //writeOutputDataPatches();
        calculateForces();

        if(norm_velo_rel < config.solverparams.abs_tol)
        {
          cout << " Solution convdataged below the specified tolerance " << endl;
          break;
        }

        stepsCompleted++;
    } //Time loop


    //double tend = omp_get_wtime(), duration=tend-tstart;
    double tend = 0.0, duration=tend-tstart;

    cout << " \n \n Total time taken = " << duration << " seconds \n\n" << endl;

    return 0;
}




int femINSmixedSemiImplicitScheme::calcResidualForSemiImplicitScheme()
{
    int  aa, ee, ii, jj, row, col, ind, size1, size2;
    int  gp, nGP, TI, TIp1, TIp2, TJ, TJp1, TJp2;

    int  nsize_velo = rhsVecVelo.rows();
    int  nsize_pres = rhsVecPres.rows();

    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  presGP, Da, Db, rad, urdr, urdr2, tau[3], CI=4.0;
    double  fact, fact1, fact2, elemVol, charlen, param[2], resi[2];
    double  xNode[50], yNode[50];
    double  velo_conv, dtCrit_visc, dtCrit_conv;

    VectorXd  reacVec(nNode_Velo*ndim+nNode_Pres);

    VectorXd    dp(2), vel(2), velDot(2), bforce(2), gradTvel(2);
    MatrixXdRM  grad(2,2), stress(2,2);
    VectorXd    Nv(npElemVelo), dNvdx(npElemVelo), dNvdy(npElemVelo), Np(npElemPres), dNpdx(npElemPres), dNpdy(npElemPres);


    double  rho = config.rho;
    double  mu  = config.mu;

    //cout << " rho = " << rho << endl;
    //cout << " mu = " << mu << endl;

    bool axsy = false;

    vector<int> nodeNums, nodeNumsPres, globalDOFnums, forAssyVecVelo, forAssyVecPres, vecTempInt;
    vector<double>  gpts1, gpts2, gwts;

    ind = npElemVelo*ndim;

    dtCrit=1.0e10;

    //PetscPrintf(MPI_COMM_WORLD, "\n Element loop \n\n");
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

        //npElemVelo = nodeNums.size();
        //npElemPres = nodeNumsPres.size();

        for(ii=0;ii<npElemVelo;ii++)
        {
          xNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][0];
          yNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][1];
        }

        nGP      = getGaussPoints2D(npElemVelo, gpts1, gpts2, gwts);

        elShape  = getElementShape2D(npElemVelo);
        elShape  = ELEM_SHAPE_TRIA_BERNSTEIN;

        ind = npElemVelo*ndim;

        MatrixXdRM  Kuu(ind,ind), Kup(ind,npElemPres), Kpu(npElemPres,ind);
        VectorXd    FlocalVelo(ind), FlocalPres(npElemPres);

        Kuu.setZero();
        Kup.setZero();
        Kpu.setZero();

        FlocalVelo.setZero();
        FlocalPres.setZero();

        bforce.setZero();
        if(config.bodyForce.timeFunction != -1)
        {
          double factor = config.timeFunctions[config.bodyForce.timeFunction]->getValue();
          bforce[0] = config.bodyForce.fx.getValue(xx, yy, 0.0, myTime.cur) * factor;
          bforce[1] = config.bodyForce.fy.getValue(xx, yy, 0.0, myTime.cur) * factor;
          //bforce[2] = config.bodyForce.fz.getValue(xx, yy, 0.0, myTime.cur) * factor;
        }


        velo_conv = -1.0;

        elemVol=0.0;
        for(gp=0; gp<nGP; gp++)
        {
            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            // basis functions of pressure space
            computeBasisFunctions2D(false, elShape, npElemPres, param, xNode, yNode, &Np[0], &dNpdx[0], &dNpdy[0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac 1 = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedSemiImplicitScheme::calcStiffnessAndResidualLinearised2D' " << endl;
              exit(1);
            }

            // basis functions of velocity space
            computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[0], &dNvdx[0], &dNvdy[0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac 2 = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSmixedSemiImplicitScheme::calcStiffnessAndResidualLinearised2D' " << endl;
              exit(1);
            }

            dvol = gwts[gp]*Jac;

            elemVol += dvol;


            // compute the gradient of velocity
            xx = 0.0; yy = 0.0;
            vel[0] = vel[1] = 0.0;
            velDot[0] = velDot[1] = 0.0;
            grad.setZero();

            for(ii=0; ii<npElemVelo; ii++)
            {
                xx += xNode[ii]*Nv[ii];
                yy += yNode[ii]*Nv[ii];

                TI   = nodeNums[ii]*ndof;
                TIp1 = TI+1;

                b1 = veloPrev[TI];
                b2 = veloPrev[TIp1];

                //b1 = 1.5*veloVec[TI]-0.5*veloVecPrev[TI];
                //b2 = 1.5*veloVec[TIp1]-0.5*veloVecPrev[TIp1];

                vel[0] += b1*Nv[ii];
                vel[1] += b2*Nv[ii];

                grad(0,0) += b1*dNvdx[ii];
                grad(0,1) += b1*dNvdy[ii];
                grad(1,0) += b2*dNvdx[ii];
                grad(1,1) += b2*dNvdy[ii];
            }

            presGP = 0.0;
            dp.setZero();
            for(ii=0; ii<npElemPres; ii++)
            {
                b4 = pres[nodeNumsPres[ii]];

                presGP     += b4*Np[ii];
                dp[0]      += b4*dNpdx[ii];
                dp[1]      += b4*dNpdy[ii];
            }

            // this is pseudo-stress
            stress = mu*grad;
            //stress(0,0) -= presGP;
            //stress(1,1) -= presGP;

            //gradTvel.setZero();
            gradTvel = grad*vel;

            resi[0] = rho*(bforce[0] - gradTvel[0]) ;
            resi[1] = rho*(bforce[1] - gradTvel[1]) ;

            for(ii=0; ii<npElemVelo; ii++)
            {
                TI   = ndim*ii;
                TIp1 = TI+1;

                b1 = dNvdx[ii]*dvol;
                b2 = dNvdy[ii]*dvol;
                b4 = Nv[ii]*dvol;

                FlocalVelo(TI)   += (b4*resi[0] - b1*stress(0,0) - b2*stress(0,1));
                FlocalVelo(TIp1) += (b4*resi[1] - b1*stress(1,0) - b2*stress(1,1));

                // Kup pressure term
                for(jj=0; jj<npElemPres; jj++)
                {
                    Kup(TI,   jj) -= (b1*Np[jj]);
                    Kup(TIp1, jj) -= (b2*Np[jj]);
                }
            }

            // Kpu, Kpp and Rp terms
            for(ii=0; ii<npElemPres; ii++)
            {
              b8 = Np[ii]*dvol;

              //FlocalPres(ii) += (0.0-b8*grad.trace());

              for(jj=0; jj<npElemVelo; jj++)
              {
                 TJ   = 2*jj;
                 TJp1 = TJ+1;

                 Kpu(ii, TJ)   += (b8*dNvdx[jj]);
                 Kpu(ii, TJp1) += (b8*dNvdy[jj]);
              }
            }

            velo_conv = max(velo_conv, vel[0]*vel[0]+vel[1]*vel[1]);

        } //gp

        //cout << "volume = " << elemVol << endl;
        charlen = sqrt(4.0*abs(elemVol)/PI);

        dtCrit_visc = charlen*charlen*rho/mu/4.0;

        dtCrit_conv = charlen/sqrt(velo_conv);

        dtCrit = min(dtCrit, min(dtCrit_visc, dtCrit_conv));

        // add contributions from boundary conditions

        forAssyVecVelo = forAssyVecVeloAll[ee];
        forAssyVecPres = forAssyVecPresAll[ee];
        globalDOFnums  = globalDOFnumsAll[ee];
        nodeNumsPres   = nodeNumsPresAll[ee];

        size1 = forAssyVecVelo.size();
        size2 = forAssyVecPres.size();

        //PetscPrintf(MPI_COMM_WORLD, "\n Applying boundary conditions %d \n ", ee);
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
                      //FlocalVelo(ii) -= (amDgammaDt * globalMassVelo(ii) * fact);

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

        //printVector(FlocalVelo); printf("\n\n\n");
        //printVector(FlocalPres); printf("\n\n\n");

        //int ii, jj, kk, dd;
        //Assemble the element vector
        //#pragma omp critical
        //{
          for(ii=0; ii<globalDOFnums.size(); ii++)
          {
            //cout << ii << '\t' << globalDOFnums[ii] << '\t' << FlocalVelo(ii) << endl;
            rhsVecVeloTemp(globalDOFnums[ii]) += FlocalVelo(ii);
          }

          for(ii=0; ii<nodeNumsPres.size(); ii++)
          {
            //cout << ii << '\t' << nodeNumsPres[ii] << '\t' << FlocalPres(ii) << endl;
            rhsVecPresTemp(nodeNumsPres[ii])  += FlocalPres(ii);
          }

        // add to reaction vector
        //for(ii=0; ii<size1; ii++)
          //reacVec[globalDOFnums[ii]] += Flocal[ii];

    //} // if(elem_proc_id[ee] == this_proc_id)
    } //Element Loop


    //cout << "Adding Lagrange multipliers " << endl;

    if(lambdaDOF > 0)
      applyInterfaceTerms2D();
      //applyInterfaceTerms2D_Penalty();

    return 0;
}






