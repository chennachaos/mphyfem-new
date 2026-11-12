#include "femINSstabilised.h"
#include "util.h"
#include "QuadratureUtil.h"
#include "BasisFunctionsLagrange.h"
#include "stabilisationRoutines.h"
#include "MyTime.h"
#include "TimeFunction.h"


extern  MyTime  myTime;
extern  bool    debug;



int femINSstabilised::calcStiffnessAndResidualVMS2D(int iter)
{
    int  aa, ee, ii, jj, row, col, ind, size1, size2, npElem;
    int  gp, nGP, TI, TIp1, TIp2, TJ, TJp1, TJp2;
    ElementShape  elShape;

    double  dvol, b1, b2, b3, b4, b5, b6, b7, b8, xx, yy, Jac;
    double  pres, Da, Db, rad, urdr, urdr2, tau[3], CI=4.0;
    double  fact, fact1, fact2, elemVol, charlen, param[2], temp;
    double  xNode[50], yNode[50];

    VectorXd  resi(3), dp(2), Du(2), vel(2), velPrev(2), velDot(2), velDollar(2), velStar(2), force(2), gradTvel(2), resiStab(3);
    MatrixXdRM  grad(2,2), gradN(2,2), stress(2,2), gradPrev(2,2), resiMat(2,3), Dc1(2,2), Dc2(2,2), Dc3(2,2), Dc;
    resiMat.setZero();
    Dc1.setZero();
    Dc2.setZero();
    Dc3.setZero();
    VectorXd  velTemp(3);


    double  rho = config.rho;
    double  mu  = config.mu;
    double  af  = tisdata.alpha_f;
    double  acceFact = tisdata.acceFact;

    bool axsy = false;

    //KimMoinFlowUnsteadyNavierStokes  analy(rho, mu, 1.0);

    vector<int> nodeNums, globalDOFnums, forAssyVec;
    vector<double>  gpts1, gpts2, gwts, elemVolGP;

    MatrixXdRM  matG(3,3);    matG.setZero();
    vector<VectorXd>  Nv, dNvdx, dNvdy, d2N;


    // loop over elements and compute matrix and residual
    PetscPrintf(MPI_COMM_WORLD, "\n Element loop \n\n");
    for(ee=0; ee<Mesh->getNumElemGlobal(); ee++)
    {
    if(Mesh->elem_proc_id[ee] == this_mpi_proc)
    {
        //cout << " ee = " << ee << endl;

        // calculate stiffness and residual
        //
        //
        nodeNums      = Mesh->elemConn[ee];

        //printVector(nodeNums);
        //printVector(globalDOFnums);

        npElem = nodeNums.size();

        for(ii=0;ii<npElem;ii++)
        {
          xNode[ii] = Mesh->NodePosOrig[Mesh->node_map_get_old[nodeNums[ii]]][0];
          yNode[ii] = Mesh->NodePosOrig[Mesh->node_map_get_old[nodeNums[ii]]][1];
        }

        nGP      = getGaussPoints2D(npElem, gpts1, gpts2, gwts);

        elShape  = getElementShape2D(npElem);


        elemVolGP.resize(nGP);

        Nv.resize(nGP);
        dNvdx.resize(nGP);
        dNvdy.resize(nGP);
        d2N.resize(nGP);

        elemVol=0.0;
        for(gp=0; gp<nGP; gp++)
        {
            Nv[gp].resize(npElem);
            dNvdx[gp].resize(npElem);
            dNvdy[gp].resize(npElem);
            d2N[gp].resize(npElem);
            d2N[gp].setZero();

            param[0] = gpts1[gp];
            param[1] = gpts2[gp];

            computeBasisFunctions2D(false, elShape, npElem, param, xNode, yNode, &Nv[gp][0], &dNvdx[gp][0], &dNvdy[gp][0], Jac);

            if(Jac < 0.0)
            {
              cout << " Jac = " << Jac << endl;
              cout << " Negative Jacobian in 'femINSstabilised::calcStiffnessAndResidualVMS2D' for element " << ee << endl;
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

            force.setZero();
            if(config.bodyForce.timeFunction != -1)
            {
              force[0] = config.bodyForce.fx.getValue(xx, yy, 0.0, myTime.cur) * config.timeFunctions[config.bodyForce.timeFunction]->getValue();
              force[1] = config.bodyForce.fy.getValue(xx, yy, 0.0, myTime.cur) * config.timeFunctions[config.bodyForce.timeFunction]->getValue();
            }


            //force(0) = af*analy.computeForce(0, xx, yy, 0.0, myTime.cur)+(1.0-af)*analy.computeForce(0, xx, yy, 0.0, myTime.prev);
            //force(1) = af*analy.computeForce(1, xx, yy, 0.0, myTime.cur)+(1.0-af)*analy.computeForce(1, xx, yy, 0.0, myTime.prev);


            // this is pseudo-stress
            stress = mu*grad;
            stress(0,0) -= pres;
            stress(1,1) -= pres;

            velDollar = vel;
            velStar   = vel;

            gradTvel = grad*vel;

            resi(0) = rho*(velDot(0) + gradTvel(0) - force(0)) ;
            resi(1) = rho*(velDot(1) + gradTvel(1) - force(1)) ;

            resiStab(0) = resi(0) - mu*Du(0) + dp(0);
            resiStab(1) = resi(1) - mu*Du(1) + dp(1);

            dvol = elemVolGP[gp];
            if(axsy)
            {
                rad = xx;

                urdr  = vel(0)/rad;
                urdr2 = urdr/rad;
                dvol *= (2.0*PI*rad);

                resiStab(0) -= mu*(grad(0,0)/rad - urdr2 );
                resiStab(1) -= mu*(grad(1,0)/rad );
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

                Da = rho*tau[0]*(vel(0)*b1 + vel(1)*b2);

                Dc1(0,0) = rho*tau[0]*b1*velDollar(0);
                Dc1(0,1) = rho*tau[0]*b2*velDollar(0);
                Dc1(1,0) = rho*tau[0]*b1*velDollar(1);
                Dc1(1,1) = rho*tau[0]*b2*velDollar(1);

                Dc2(0,0) = rho*tau[0]*b1*resiStab(0);
                Dc2(0,1) = rho*tau[0]*b2*resiStab(0);
                Dc2(1,0) = rho*tau[0]*b1*resiStab(1);
                Dc2(1,1) = rho*tau[0]*b2*resiStab(1);

                Dc3(0,0) = rho*tau[0]*tau[0]*(b1*2.0*resiStab(0)+b2*resiStab(1));
                Dc3(1,1) = rho*tau[0]*tau[0]*(b1*    resiStab(0)+b2*2.0*resiStab(1));


                for(jj=0;jj<npElem;jj++)
                {
                    TJ   = ndof*jj;
                    TJp1 = TJ+1;
                    TJp2 = TJ+2;

                    // time acceleration term
                    fact = b4*rho*acceFact*Nv[gp][jj];

                    // diffusion term
                    fact += ( b5*dNvdx[gp][jj]+b6*dNvdy[gp][jj] );

                    Klocal(TI,   TJ)   += fact;
                    Klocal(TIp1, TJp1) += fact;

                    // convection term

                    gradN = grad*(rho*Nv[gp][jj]);

                    Db = rho*(vel(0)*dNvdx[gp][jj] + vel(1)*dNvdy[gp][jj]);

                    gradN(0,0) += Db;
                    gradN(1,1) += Db;

                    gradN *= af;

                    Klocal(TI,   TJ)   += (b4*gradN(0,0));
                    Klocal(TI,   TJp1) += (b4*gradN(0,1));
                    Klocal(TIp1, TJ)   += (b4*gradN(1,0));
                    Klocal(TIp1, TJp1) += (b4*gradN(1,1));

                    // pressure term
                    Klocal(TI,   TJp2) -= (b1*af*Nv[gp][jj]);
                    Klocal(TIp1, TJp2) -= (b2*af*Nv[gp][jj]);

                    // continuity equation
                    Klocal(TIp2, TJ)   += (b4*af*dNvdx[gp][jj]);
                    Klocal(TIp2, TJp1) += (b4*af*dNvdy[gp][jj]);

                    // stabilisation terms

                    fact2 = rho*acceFact*Nv[gp][jj] - mu*af*d2N[gp][jj];

                    resiMat(0,0) = gradN(0,0) + fact2;
                    resiMat(0,1) = gradN(0,1);
                    resiMat(0,2) = af*dNvdx[gp][jj];

                    resiMat(1,0) = gradN(1,0);
                    resiMat(1,1) = gradN(1,1) + fact2;
                    resiMat(1,2) = af*dNvdy[gp][jj];

                    if(axsy)
                    {
                      resiMat(0,0) -= mu*af*(dNvdx[gp][jj]/rad - Nv[gp][jj]/rad/rad);
                      resiMat(1,1) -= mu*af*(dNvdx[gp][jj]/rad);
                    }

                    //
                    // -b(wh,p')  // similar to LSIC stabilisation
                    fact = af*tau[2];

                    Klocal(TI,   TJ)   += (b1*fact*dNvdx[gp][jj]);
                    Klocal(TI,   TJp1) += (b1*fact*dNvdy[gp][jj]);

                    Klocal(TIp1, TJ)   += (b2*fact*dNvdx[gp][jj]);
                    Klocal(TIp1, TJp1) += (b2*fact*dNvdy[gp][jj]);

                    //
                    // b(w', qh)  // similar to PSPG stabilisation
                    Klocal(TIp2, TJ)   += tau[1]*(b1*resiMat(0,0) + b2*resiMat(1,0));
                    Klocal(TIp2, TJp1) += tau[1]*(b1*resiMat(0,1) + b2*resiMat(1,1));
                    Klocal(TIp2, TJp2) += tau[1]*(b1*resiMat(0,2) + b2*resiMat(1,2));


                    //
                    // c(wh, vh, v')
                    //
                    Dc = Dc1*resiMat;

                    Klocal(TI, TJ)     += Dc(0,0);
                    Klocal(TI, TJp1)   += Dc(0,1);
                    Klocal(TI, TJp2)   += Dc(0,2);

                    Klocal(TIp1, TJ)   += Dc(1,0);
                    Klocal(TIp1, TJp1) += Dc(1,1);
                    Klocal(TIp1, TJp2) += Dc(1,2);

                    temp = rho*tau[0]* (resiStab(0)*b1+resiStab(1)*b2) *af*Nv[gp][jj];

                    Klocal(TI, TJ)     += temp;
                    Klocal(TIp1, TJp1) += temp;
                    //

                    //
                    // c(wh, v', vh)

                    //
                    temp = rho*tau[0]* (velDollar(0)*b1+velDollar(1)*b2);

                    Klocal(TI, TJ)     += temp*resiMat(0,0);
                    Klocal(TI, TJp1)   += temp*resiMat(0,1);
                    Klocal(TI, TJp2)   += temp*resiMat(0,2);

                    Klocal(TIp1, TJ)   += temp*resiMat(1,0);
                    Klocal(TIp1, TJp1) += temp*resiMat(1,1);
                    Klocal(TIp1, TJp2) += temp*resiMat(1,2);

                    Dc = Dc2*af*Nv[gp][jj];

                    Klocal(TI, TJ)     += Dc(0,0);
                    Klocal(TI, TJp1)   += Dc(0,1);

                    Klocal(TIp1, TJ)   += Dc(1,0);
                    Klocal(TIp1, TJp1) += Dc(1,1);
                    //

                    //
                    // c(wh, v', v')

                    //
                    Dc = Dc3*resiMat;

                    Klocal(TI, TJ)     -= Dc(0,0);
                    Klocal(TI, TJp1)   -= Dc(0,1);
                    Klocal(TI, TJp2)   -= Dc(0,2);

                    Klocal(TIp1, TJ)   -= Dc(1,0);
                    Klocal(TIp1, TJp1) -= Dc(1,1);
                    Klocal(TIp1, TJp2) -= Dc(1,2);
                    //


                    if(axsy)
                    {
                      // diffusion term
                      Klocal(TI, TJ)     += (b4 * (mu/rad/rad) * (af*Nv[gp][jj]) );
                      Klocal(TI, TJp2)   -= (b4 * Nv[gp][jj]/rad);

                      // continuity equation
                      Klocal(TIp2, TJ)   += (b4 * af*Nv[gp][jj]/rad);
                    }
                }

                Flocal(TI)   -= (b4*resi(0) + b1*stress(0,0) + b2*stress(0,1));
                Flocal(TIp1) -= (b4*resi(1) + b1*stress(1,0) + b2*stress(1,1));
                Flocal(TIp2) -= (b4*grad.trace());

                //
                // -b(wh,p')  // similar to LSIC stabilisation
                fact2 = tau[2]*grad.trace();

                Flocal(TI)   -= b1*fact2;
                Flocal(TIp1) -= b2*fact2;

                //
                // b(w', qh)  // similar to PSPG stabilisation
                Flocal(TIp2) -= (tau[1]*(b1*resiStab(0)+b2*resiStab(1)));

                //
                // c(wh, vh, v')
                Flocal(TI)   -= rho*tau[0]*( b1*velDollar(0)*resiStab(0) + b2*velDollar(0)*resiStab(1) );
                Flocal(TIp1) -= rho*tau[0]*( b1*velDollar(1)*resiStab(0) + b2*velDollar(1)*resiStab(1) );

                //
                // c(wh, v', vh)
                Flocal(TI)   -= rho*tau[0]*( b1*resiStab(0)*velDollar(0) + b2*resiStab(0)*velDollar(1) );
                Flocal(TIp1) -= rho*tau[0]*( b1*resiStab(1)*velDollar(0) + b2*resiStab(1)*velDollar(1) );

                //
                // c(wh, v', v')
                Flocal(TI)   += rho*tau[0]*tau[0]*( b1*resiStab(0)*resiStab(0) + b2*resiStab(0)*resiStab(1) );
                Flocal(TIp1) += rho*tau[0]*tau[0]*( b1*resiStab(1)*resiStab(0) + b2*resiStab(1)*resiStab(1) );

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

        globalDOFnums = globalDOFnumsAll[ee];
        forAssyVec    = forAssyVecAll[ee];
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
        //solverPetsc->assembleMatrixAndVector(0, 0, dofs_specified_bool, forAssyVec, Klocal, Flocal);

        VecSetValues(solverPetsc->reacVec, size1, &globalDOFnums[0], &Flocal[0], ADD_VALUES);

        // add to reaction vector
        //for(ii=0; ii<size1; ii++)
          //reacVec[globalDOFnums[ii]] += Flocal[ii];

    } // if(elem_proc_id[ee] == this_proc_id)
    } //Element Loop

    return 0;
}





int femINSstabilised::calcStiffnessAndResidualVMS3D(int iter)
{

    return 0;
}





