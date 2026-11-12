#include "femINSmixedBase.h"
#include "headersVTK.h"
#include "BasisFunctionsBernstein.h"
#include "BasisFunctionsLagrange.h"
#include "MyTime.h"
#include "elementutilitiescfd.h"


extern  MyTime  myTime;
extern  bool    debug;



int  femINSmixedBase::applyInterfaceTerms2D_Penalty()
{
  if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::applyInterfaceTerms2D_Penalty() ... STARTED \n");
  ////////////////////////////////////////////////////////
  //
  // stiffness and residual for the immersed boundary points
  // using Lagrange multipliers
  //
  ////////////////////////////////////////////////////////

  myPoint coords_global, coords_local;
  vector<int>  elemforAssyVecVelo, lmenodeNums, lmeforAssyVec, nodeNumsCell, globalDOFnums;
  vector<double>  Nf(npElemVelo), dNf_du1(npElemVelo), dNf_du2(npElemVelo);
  MatrixXdRM  Kuu(npElemVelo*ndim,npElemVelo*ndim);
  VectorXd  Flocal(npElemVelo*ndim);
  myPoint geom, velFluid, velSolid, velDiff, res;

  ImmersedIntegrationElement  *lme;
  //ElementBase *elemCur;

  int  ii, jj, ee, row, col, ind, ind1, ind2, r, c, c1, c2, nlb, gp, nGP, elnum, iie;
  double  fact, fact1, fact2, dvol, af = 1.0, detJ, param[2], normal[2], curvature, PENALTY=1.0e6;

  nlb = ImmersedBodyObjects[0]->ImmIntgElems[0]->nodeNums.size();

  //VectorXd  Nb, dNb_dx, dNb_dy, xNodesIIE, yNodesIIE, specValx, specValy;
  //Nb.resize(nlb);
  //dNb.resize(nlb);
  //xNodesIIE.resize(nlb);
  //yNodesIIE.resize(nlb);
  //specValx.resize(nlb);
  //specValy.resize(nlb);

  double  Nb[nlb], dNb_dx[nlb], dNb_dy[nlb], xNodesIIE[nlb], yNodesIIE[nlb], specValx[nlb], specValy[nlb];
  double xNodeCell[4], yNodeCell[4];
  myPoint  pt;

  cout << " aaaaaaaaaaa " << nlb << endl;
  for(ii=0;ii<nlb;ii++)
  {
    pt = ImmersedBodyObjects[0]->specVelocity[ii];
    //cout << pt[0] << '\t' << pt[1] << '\t' << pt[2] << endl;
  }

  for(int bb=0;bb<ImmersedBodyObjects.size();bb++)
  {
    cout << " bbbbbbbbbbb " << endl;

    iie = 0;
    for(auto& lme : ImmersedBodyObjects[bb]->ImmIntgElems)
    {
      //cout << " cccccccccc " << endl;

      lmenodeNums  = lme->nodeNums;
      lmeforAssyVec = lme->forAssyVec;
      //printVector(lmeforAssyVec);

      for(ii=0;ii<nlb;ii++)
      {
        ind = lmenodeNums[ii];

        xNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][0];
        yNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][1];

        specValx[ii] = ImmersedBodyObjects[bb]->specVelocity[ind][0];
        specValy[ii] = ImmersedBodyObjects[bb]->specVelocity[ind][1];
      }

      //cout << bb << '\t' << lme->gausspoints.size() << endl;
      
      for(gp=0; gp<lme->gausspoints1.size(); gp++)
      {
         param[0] = lme->gausspoints1[gp];

         LagrangeBasisFunsEdge2D(nlb, param, xNodesIIE, yNodesIIE, Nb, dNb_dx, dNb_dy, normal, curvature, detJ);

         dvol = lme->gaussweights[gp] * detJ;

         elnum   = lme->elemNums[gp];
         nodeNumsCell = Mesh->elemConn[elnum];
         //printVector(nodeNumsCell);
         //elemCur = elems[elnum];


            geom.setZero();
            velSolid.setZero();

            for(ii=0;ii<nlb;ii++)
            {
              geom[0]      +=  Nb[ii] * xNodesIIE[ii];
              geom[1]      +=  Nb[ii] * yNodesIIE[ii];

              velSolid[0]  +=  Nb[ii] * specValx[ii];
              velSolid[1]  +=  Nb[ii] * specValy[ii];
            }

            //cout << " iie            " << iie << '\t' << lme->gausspoints[gp] << endl;
            ImmersedBodyObjects[bb]->computePointAtGP(iie, param, geom);

            //cout << " Nb            " << Nb[0] << '\t' << Nb[1] << endl;
            //cout << "global coordinates ... " << '\t' << geom[0] << '\t' <<  geom[1] << endl;
            //cout << " dvol          " << dvol << endl;

            //elemCur->findLocalCoordinates(nodeCoords, geom, coords_local);
            if( (npElemVelo == 6) || (npElemVelo == 7) || (npElemVelo == 10) )
            {
              for(int ii=0; ii<3; ii++)
              {
                xNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][0];
                yNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][1];
              }

              pointInverseTria3node(xNodeCell, yNodeCell, &geom[0], &coords_local[0]);
            }
            else if( (npElemVelo == 4) || (npElemVelo == 9) || (npElemVelo == 16) )
            {
              for(int ii=0; ii<4; ii++)
              {
                xNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][0];
                yNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][1];
              }

              pointInverseQuad4node(xNodeCell, yNodeCell, &geom[0], &coords_local[0]);
            }


            //cout << "local coordinates ... " << '\t' << coords_local[0] << '\t' <<  coords_local[1] << endl;

            if( (npElemVelo == 6) || (npElemVelo == 7) || (npElemVelo == 10) )
              LagrangeBasisFunsTria(npElemVelo, coords_local(0), coords_local(1), &Nf[0]);
            else if( (npElemVelo == 4) || (npElemVelo == 9) || (npElemVelo == 16) )
              LagrangeBasisFunsQuad(npElemVelo, coords_local(0), coords_local(1), &Nf[0]);

            //cout << "local coordinates ... " << '\t' << coords_local[0] << '\t' <<  coords_local[1] << endl;
            //printVector(Nf);

            velFluid.setZero();
            for(ii=0;ii<npElemVelo;ii++)
            {
              jj = ndim*nodeNumsCell[ii];

              velFluid(0) += (Nf[ii]*velo[jj]);
              velFluid(1) += (Nf[ii]*velo[jj+1]);
            }

            cout << " velFluid " << '\t' << velFluid(0) << '\t' << velFluid(1) << endl;
            cout << " velSolid " << '\t' << velSolid(0) << '\t' << velSolid(1) << endl;
            //cout << endl;  cout << endl;

            velDiff = velFluid - velSolid;

            ind2 = nodeNumsCell.size();

            //Khorz.resize(ind1*ndim, ind2*ndof);
            //Flocal.resize(ind2*ndim);
            Kuu.setZero();
            Flocal.setZero();

            //cout << " aaaaaaaaaaa " << endl;
            
            for(ii=0;ii<ind2;ii++)
            {
              r = ndim*ii;
              fact1 = Nf[ii]*dvol*PENALTY;

              Flocal(r)   -= fact1*velDiff(0);
              Flocal(r+1) -= fact1*velDiff(1);

              fact1 = af*fact1;
              //cout << ii << '\t' << r << '\t' << fact1 << endl;

              for(jj=0;jj<ind2;jj++)
              {
                c = ndim*jj;

                fact2 = fact1*Nf[jj];
                //cout << jj << '\t' << c << '\t' << fact2 << endl;
                Kuu(r,   c)   += fact2;
                Kuu(r+1, c+1) += fact2;
              }
            }

            //printMatrix(Kuu);
            //printf("\n\n");
            //printVector(Flocal);
            //printf("\n\n");
            //printVector(Flocal2);
            //printf("\n\n");

            elemforAssyVecVelo = forAssyVecVeloAll[elnum];
            globalDOFnums      = globalDOFnumsAll[elnum];

            ind2 = elemforAssyVecVelo.size();

            //printVector(lme->forAssyVec);
            //printVector(globalDOFnums);
            //printVector(elemforAssyVecVelo);
            //printf("\n\n");

            /*
            if(firstIteration)
            {
                // applied velocity dof
                for(ii=0; ii<ind2; ii++)
                {
                    if(elemforAssyVecVelo[ii] == -1) // this DOF has a prescibed value
                    {
                        fact = veloApplied[globalDOFnums[ii]];
    
                        // check if fact is zero. We don't need to
                        // execute the for loop if fact is zero.
                        if( abs(fact) > 1.0e-12)
                        {
                          for(jj=0; jj<ind2; jj++)
                          {
                            if( elemforAssyVecVelo[jj] != -1 )
                            {
                              Flocal(jj) -= Kuu(jj, ii) * fact;
                            }
                          }
                        }
                    }
                }
            } // if(firstIteration)
            */

            for(ii=0;ii<ind2;ii++)
            {
              //r = globalDOFnums[ii];
              r = elemforAssyVecVelo[ii];

              if( r != -1)
              {
                VecSetValue(solverPetsc->rhsVec, r, Flocal[ii], ADD_VALUES);

                for(jj=0;jj<ind2;jj++)
                {
                  //c = globalDOFnums[jj];
                  c = elemforAssyVecVelo[jj];

                  fact = Kuu(ii, jj);

                  if(c != -1)
                  {
                    MatSetValue(solverPetsc->mtx,  r, c, fact, ADD_VALUES);
                  }
                }
              }
            }
      }

  iie++;
  } //for(ime=0;)
  } //for(bb=0;)

  if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::applyInterfaceTerms2D() ... ENDED \n");

  return 0;
}




int  femINSmixedBase::applyInterfaceTerms2D()
{
    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::applyInterfaceTerms2D() ... STARTED \n");
    ////////////////////////////////////////////////////////
    //
    // stiffness and residual for the immersed boundary points
    // using Lagrange multipliers
    //
    ////////////////////////////////////////////////////////

    int offset;
    if(SCHEME_TYPE == SCHEME_TYPE_IMPLICIT)
      offset = veloDOF + presDOF;
    else
      offset = veloDOF;


    myPoint coords_global, coords_local;
    vector<int>  elemforAssyVecVelo, lmenodeNums, lmeforAssyVec, nodeNumsCell, globalDOFnums;
    vector<double>  Nf(npElemVelo), dNf_du1(npElemVelo), dNf_du2(npElemVelo);
    MatrixXdRM  Khorz;
    VectorXd  Flocal, Flocal2;
    myPoint geom, lagmults, velFluid, velSolid, velDiff, res;

    ImmersedIntegrationElement  *lme;
    //ElementBase *elemCur;

    int  ii, jj, ee, row, col, ind, ind1, ind2, r, c, c1, c2, nlb, gp, nGP, elnum, iie;
    double  fact, fact1, fact2, dvol, af = 1.0, detJ, param[2], normal[2], curvature;

    nlb = ImmersedBodyObjects[0]->ImmIntgElems[0]->nodeNums.size();

    //VectorXd  Nb, dNb_dx, dNb_dy, xNodesIIE, yNodesIIE, specValx, specValy;
    //Nb.resize(nlb);
    //dNb.resize(nlb);
    //xNodesIIE.resize(nlb);
    //yNodesIIE.resize(nlb);
    //specValx.resize(nlb);
    //specValy.resize(nlb);

    double  Nb[nlb], dNb_dx[nlb], dNb_dy[nlb], xNodesIIE[nlb], yNodesIIE[nlb], specValx[nlb], specValy[nlb];
    double xNodeCell[4], yNodeCell[4];
    myPoint  pt;

    cout << " aaaaaaaaaaa " << nlb << endl;
    for(ii=0;ii<nlb;ii++)
    {
      pt = ImmersedBodyObjects[0]->specVelocity[ii];
      cout << pt[0] << '\t' << pt[1] << '\t' << pt[2] << endl;
    }

    for(int bb=0;bb<ImmersedBodyObjects.size();bb++)
    {
      cout << " bbbbbbbbbbb " << endl;

      iie = 0;
      for(auto& lme : ImmersedBodyObjects[bb]->ImmIntgElems)
      {
        //cout << " cccccccccc " << endl;

        lmenodeNums  = lme->nodeNums;
        lmeforAssyVec = lme->forAssyVec;
        //printVector(lmeforAssyVec);

        for(ii=0;ii<nlb;ii++)
        {
          ind = lmenodeNums[ii];

          xNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][0];
          yNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][1];

          specValx[ii] = ImmersedBodyObjects[bb]->specVelocity[ind][0];
          specValy[ii] = ImmersedBodyObjects[bb]->specVelocity[ind][1];
        }

        //cout << bb << '\t' << lme->gausspoints.size() << endl;
        
        for(gp=0; gp<lme->gausspoints1.size(); gp++)
        {
           param[0] = lme->gausspoints1[gp];

           LagrangeBasisFunsEdge2D(nlb, param, xNodesIIE, yNodesIIE, Nb, dNb_dx, dNb_dy, normal, curvature, detJ);

           dvol = lme->gaussweights[gp] * detJ;

           elnum   = lme->elemNums[gp];
           nodeNumsCell = Mesh->elemConn[elnum];
           //printVector(nodeNumsCell);
           //elemCur = elems[elnum];


              lagmults.setZero();
              geom.setZero();
              velSolid.setZero();

              for(ii=0;ii<nlb;ii++)
              {
                geom[0]      +=  Nb[ii] * xNodesIIE[ii];
                geom[1]      +=  Nb[ii] * yNodesIIE[ii];

                velSolid[0]  +=  Nb[ii] * specValx[ii];
                velSolid[1]  +=  Nb[ii] * specValy[ii];

                lagmults[0]  +=  Nb[ii] * lambdasCur(lmenodeNums[ii]*ndim);
                lagmults[1]  +=  Nb[ii] * lambdasCur(lmenodeNums[ii]*ndim+1);
              }

              //cout << " iie            " << iie << '\t' << lme->gausspoints[gp] << endl;
              ImmersedBodyObjects[bb]->computePointAtGP(iie, param, geom);

              //cout << " Nb            " << Nb[0] << '\t' << Nb[1] << endl;
              //cout << "global coordinates ... " << '\t' << geom[0] << '\t' <<  geom[1] << endl;
              //cout << " dvol          " << dvol << endl;

              //elemCur->findLocalCoordinates(nodeCoords, geom, coords_local);
              if( (npElemVelo == 6) || (npElemVelo == 7) || (npElemVelo == 10) )
              {
                for(int ii=0; ii<3; ii++)
                {
                  xNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][0];
                  yNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][1];
                }

                pointInverseTria3node(xNodeCell, yNodeCell, &geom[0], &coords_local[0]);
              }
              else if( (npElemVelo == 4) || (npElemVelo == 9) || (npElemVelo == 16) )
              {
                for(int ii=0; ii<4; ii++)
                {
                  xNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][0];
                  yNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][1];
                }

                pointInverseQuad4node(xNodeCell, yNodeCell, &geom[0], &coords_local[0]);
              }


              //cout << "local coordinates ... " << '\t' << coords_local[0] << '\t' <<  coords_local[1] << endl;

              if( (npElemVelo == 6) || (npElemVelo == 7) || (npElemVelo == 10) )
                LagrangeBasisFunsTria(npElemVelo, coords_local(0), coords_local(1), &Nf[0]);
              else if( (npElemVelo == 4) || (npElemVelo == 9) || (npElemVelo == 16) )
                LagrangeBasisFunsQuad(npElemVelo, coords_local(0), coords_local(1), &Nf[0]);

              //cout << "local coordinates ... " << '\t' << coords_local[0] << '\t' <<  coords_local[1] << endl;
              //printVector(Nf);

              velFluid.setZero();
              for(ii=0;ii<npElemVelo;ii++)
              {
                jj = ndim*nodeNumsCell[ii];

                velFluid(0) += (Nf[ii]*velo[jj]);
                velFluid(1) += (Nf[ii]*velo[jj+1]);
              }

              //cout << " Lambdas  " << '\t' << lagmults[0] << '\t' << lagmults[1] << endl;
              //cout << " velFluid " << '\t' << velFluid(0) << '\t' << velFluid(1) << endl;
              //cout << " velSolid " << '\t' << velSolid(0) << '\t' << velSolid(1) << endl;
              //cout << endl;  cout << endl;

              velDiff = velFluid - velSolid;

              ind1 = lme->nodeNums.size();
              ind2 = nodeNumsCell.size();

              //cout << " ime " << ime << '\t' << ind1 << '\t' << ind2 << endl;
              //cout << " Lambdas " << lagmults[0] << '\t' << lagmults[1] << endl;
              //cout << " npElem = " << npElem << endl;

              Khorz.resize(ind1*ndim, ind2*ndof);    Khorz.setZero();

              Flocal.resize(ind2*ndim);   Flocal.setZero();
              Flocal2.resize(ind1*ndim);   Flocal2.setZero();

              for(ii=0;ii<ind2;ii++)
              {
                r = ndim*ii;

                fact = Nf[ii]*dvol;

                //cout << ii << '\t' << r << '\t' << fact << endl;

                Flocal(r)   -= fact*lagmults[0];
                Flocal(r+1) -= fact*lagmults[1];
              }

              //cout << " aaaaaaaaaaa " << endl;
              
              for(ii=0;ii<ind1;ii++)
              {
                r = ndim*ii;
                fact1 = Nb[ii]*dvol;

                Flocal2(r)   -= fact1*velDiff(0);
                Flocal2(r+1) -= fact1*velDiff(1);

                fact1 = af*fact1;
                //cout << ii << '\t' << r << '\t' << fact1 << endl;

                for(jj=0;jj<ind2;jj++)
                {
                  c = ndim*jj;

                  fact2 = fact1*Nf[jj];
                  //cout << jj << '\t' << c << '\t' << fact2 << endl;
                  Khorz(r,   c)   += fact2;
                  Khorz(r+1, c+1) += fact2;
                }
              }

              //printMatrix(Khorz);
              //printf("\n\n");
              //printVector(Flocal);
              //printf("\n\n");
              //printVector(Flocal2);
              //printf("\n\n");

              ind1 = lme->forAssyVec.size();

              elemforAssyVecVelo = forAssyVecVeloAll[elnum];
              globalDOFnums      = globalDOFnumsAll[elnum];

              ind2 = elemforAssyVecVelo.size();

              //printVector(lme->forAssyVec);
              //printf("\n\n");

              //
              if(firstIteration)
              {
                  // applied velocity dof
                  for(ii=0; ii<ind2; ii++)
                  {
                      if(elemforAssyVecVelo[ii] == -1) // this DOF has a prescibed value
                      {
                          fact = veloApplied[globalDOFnums[ii]];
      
                          // check if fact is zero. We don't need to
                          // execute the for loop if fact is zero.
                          if( abs(fact) > 1.0e-12)
                          {
                            for(jj=0; jj<ind1; jj++)
                            {
                              if( lme->forAssyVec[jj] != -1 )
                              {
                                Flocal2(jj) -= Khorz(jj, ii) * fact;
                              }
                            }

                          }
                      }
                  }
              } // if(firstIteration)
              //

              for(ii=0;ii<ind2;ii++)
              {
                r = elemforAssyVecVelo[ii];
                //r = globalDOFnums[ii];

                if( r != -1)
                  VecSetValue(solverPetsc->rhsVec, r, Flocal[ii], ADD_VALUES);
              }

              //printVector(elemforAssyVecVelo);
              //printf("\n\n");


              for(ii=0;ii<ind1;ii++)
              {
                r = offset + lme->forAssyVec[ii];

                //cout << ii << '\t' << "r " << '\t' << r << endl;

                VecSetValue(solverPetsc->rhsVec, r, Flocal2[ii], ADD_VALUES);

                for(jj=0;jj<ind2;jj++)
                {
                  c = elemforAssyVecVelo[jj];
                  //c = globalDOFnums[jj];

                  fact = Khorz(ii, jj);

                  if(c != -1)
                  {
                    MatSetValue(solverPetsc->mtx,  r, c, fact, ADD_VALUES);
                    MatSetValue(solverPetsc->mtx,  c, r, fact, ADD_VALUES);
                  }
                }
              }
              
        }

    iie++;
    } //for(ime=0;)
    } //for(bb=0;)

    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::applyInterfaceTerms2D() ... ENDED \n");

    return 0;
}



int  femINSmixedBase::applyInterfaceTerms3D()
{
    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::applyInterfaceTerms3D() ... STARTED \n");

    myPoint coords_global, coords_local;
    vector<int>  elemforAssyVecVelo, lmenodeNums, lmeforAssyVec, nodeNumsCell, globalDOFnums;
    vector<double>  Nf(npElemVelo), dNf_du1(npElemVelo), dNf_du2(npElemVelo);
    MatrixXdRM  Khorz;
    VectorXd  Flocal, Flocal2;
    myPoint geom, lagmults, velFluid, velSolid, velDiff, res;

    ImmersedIntegrationElement  *lme;

    int  ii, jj, ee, row, col, ind, ind1, ind2, r, c, c1, c2, nlb, gp, nGP, elnum, iie;
    double  fact, fact1, fact2, dvol, af = 1.0, detJ, param[3], normal[3], tangent1[3], tangent2[3];

    nlb = ImmersedBodyObjects[0]->ImmIntgElems[0]->nodeNums.size();

    //VectorXd  Nb, dNb_dx, dNb_dy, xNodesIIE, yNodesIIE, specValx, specValy;
    //Nb.resize(nlb);
    //dNb.resize(nlb);
    //xNodesIIE.resize(nlb);
    //yNodesIIE.resize(nlb);
    //specValx.resize(nlb);
    //specValy.resize(nlb);

    double  Nb[nlb], dNb_dx[nlb], dNb_dy[nlb], xNodesIIE[nlb], yNodesIIE[nlb], zNodesIIE[nlb];
    double  specValx[nlb], specValy[nlb], specValz[nlb];
    double  xNodeCell[8], yNodeCell[8], zNodeCell[8];
    myPoint  pt;

    cout << " aaaaaaaaaaa " << nlb << endl;

    for(int bb=0;bb<ImmersedBodyObjects.size();bb++)
    {
      cout << " bbbbbbbbbbb " << endl;

      iie = 0;
      for(auto& lme : ImmersedBodyObjects[bb]->ImmIntgElems)
      {
        //cout << " cccccccccc " << endl;

        lmenodeNums  = lme->nodeNums;
        lmeforAssyVec = lme->forAssyVec;
        //printVector(lmeforAssyVec);

        for(ii=0;ii<nlb;ii++)
        {
          ind = lmenodeNums[ii];

          xNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][0];
          yNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][1];
          zNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][2];

          specValx[ii] = ImmersedBodyObjects[bb]->specVelocity[ind][0];
          specValy[ii] = ImmersedBodyObjects[bb]->specVelocity[ind][1];
          specValz[ii] = ImmersedBodyObjects[bb]->specVelocity[ind][2];
        }

        //cout << bb << '\t' << lme->gausspoints.size() << endl;
        
        for(gp=0; gp<lme->gausspoints1.size(); gp++)
        {
           param[0] = lme->gausspoints1[gp];
           param[1] = lme->gausspoints2[gp];

           LagrangeBasisFunsFace(nlb, param, xNodesIIE, yNodesIIE, zNodesIIE, Nb, normal, tangent1, tangent2, detJ);

           dvol = lme->gaussweights[gp] * detJ;

           elnum   = lme->elemNums[gp];
           nodeNumsCell = Mesh->elemConn[elnum];
           //printVector(nodeNumsCell);
           //elemCur = elems[elnum];


              lagmults.setZero();
              geom.setZero();
              velSolid.setZero();

              for(ii=0;ii<nlb;ii++)
              {
                geom[0]      +=  Nb[ii] * xNodesIIE[ii];
                geom[1]      +=  Nb[ii] * yNodesIIE[ii];
                geom[2]      +=  Nb[ii] * zNodesIIE[ii];

                velSolid[0]  +=  Nb[ii] * specValx[ii];
                velSolid[1]  +=  Nb[ii] * specValy[ii];
                velSolid[2]  +=  Nb[ii] * specValz[ii];

                lagmults[0]  +=  Nb[ii] * lambdasCur(lmenodeNums[ii]*ndim);
                lagmults[1]  +=  Nb[ii] * lambdasCur(lmenodeNums[ii]*ndim+1);
                lagmults[2]  +=  Nb[ii] * lambdasCur(lmenodeNums[ii]*ndim+2);
              }

              //cout << " iie            " << iie << '\t' << lme->gausspoints[gp] << endl;
              ImmersedBodyObjects[bb]->computePointAtGP(iie, param, geom);

              //cout << " elnum         " << elnum << endl;
              //cout << " Nb            " << Nb[0] << '\t' << Nb[1] << '\t' << Nb[2] << '\t' << Nb[3] << endl;
              //cout << "global coordinates ... " << '\t' << geom[0] << '\t' <<  geom[1] << '\t' <<  geom[2] << endl;
              //cout << " dvol          " << dvol << endl;

              //elemCur->findLocalCoordinates(nodeCoords, geom, coords_local);
              if( (npElemVelo == 10) || (npElemVelo == 11) || (npElemVelo == 20) )
              {
                for(int ii=0; ii<4; ii++)
                {
                  xNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][0];
                  yNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][1];
                  zNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][2];
                }

                pointInverseTetra4node(xNodeCell, yNodeCell, zNodeCell, &geom[0], &coords_local[0]);

                LagrangeBasisFunsTetra(npElemVelo, coords_local(0), coords_local(1), coords_local(2), &Nf[0]);
              }
              else if( (npElemVelo == 27) || (npElemVelo == 81) )
              {
                for(int ii=0; ii<8; ii++)
                {
                  xNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][0];
                  yNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][1];
                  zNodeCell[ii] = Mesh->NodePosOrig[nodeNumsCell[ii]][2];
                }

                //pointInverseHexa8node(xNodeCell, yNodeCell, zNodeCell, &geom[0], &coords_local[0]);

                LagrangeBasisFunsHexa(npElemVelo, coords_local(0), coords_local(1), coords_local(2), &Nf[0]);
              }

              //cout << "local coordinates ... " << '\t' << coords_local[0] << '\t' <<  coords_local[1] << '\t' <<  coords_local[2] << endl;
              //cout << endl;  cout << endl;
              //printVector(Nf);

              velFluid.setZero();
              for(ii=0;ii<npElemVelo;ii++)
              {
                jj = ndim*nodeNumsCell[ii];

                velFluid(0) += (Nf[ii]*velo[jj]);
                velFluid(1) += (Nf[ii]*velo[jj+1]);
                velFluid(2) += (Nf[ii]*velo[jj+2]);
              }

              //cout << " Lambdas  " << '\t' << lagmults[0] << '\t' << lagmults[1] << '\t' << lagmults[2] << endl;
              //cout << " velFluid " << '\t' << velFluid(0) << '\t' << velFluid(1) << '\t' << velFluid(2) << endl;
              //cout << " velSolid " << '\t' << velSolid(0) << '\t' << velSolid(1) << '\t' << velSolid(2) << endl;
              //cout << endl;  cout << endl;

              velDiff = velFluid - velSolid;

              ind1 = lme->nodeNums.size();
              ind2 = nodeNumsCell.size();

              //cout << " ime " << ime << '\t' << ind1 << '\t' << ind2 << endl;
              //cout << " Lambdas " << lagmults[0] << '\t' << lagmults[1] << endl;
              //cout << " npElem = " << npElem << endl;

              Khorz.resize(ind1*ndim, ind2*ndof);    Khorz.setZero();

              Flocal.resize(ind2*ndim);   Flocal.setZero();
              Flocal2.resize(ind1*ndim);   Flocal2.setZero();

              for(ii=0;ii<ind2;ii++)
              {
                r = ndim*ii;

                fact = Nf[ii]*dvol;

                //cout << ii << '\t' << r << '\t' << fact << endl;

                Flocal(r)   -= fact*lagmults[0];
                Flocal(r+1) -= fact*lagmults[1];
                Flocal(r+2) -= fact*lagmults[2];
              }

              //cout << " aaaaaaaaaaa " << endl;
              
              for(ii=0;ii<ind1;ii++)
              {
                r = ndim*ii;
                fact1 = Nb[ii]*dvol;

                Flocal2(r)   -= fact1*velDiff(0);
                Flocal2(r+1) -= fact1*velDiff(1);
                Flocal2(r+2) -= fact1*velDiff(2);

                fact1 = af*fact1;
                //cout << ii << '\t' << r << '\t' << fact1 << endl;

                for(jj=0;jj<ind2;jj++)
                {
                  c = ndim*jj;

                  fact2 = fact1*Nf[jj];
                  //cout << jj << '\t' << c << '\t' << fact2 << endl;
                  Khorz(r,   c)   += fact2;
                  Khorz(r+1, c+1) += fact2;
                  Khorz(r+2, c+2) += fact2;
                }
              }

              //printMatrix(Khorz);
              //printf("\n\n");
              //printVector(Flocal);
              //printf("\n\n");
              //printVector(Flocal2);
              //printf("\n\n");

              ind1 = lme->forAssyVec.size();

              elemforAssyVecVelo = forAssyVecVeloAll[elnum];
              globalDOFnums      = globalDOFnumsAll[elnum];

              ind2 = elemforAssyVecVelo.size();

              //printVector(lme->forAssyVec);
              //printf("\n\n");

              //
              if(firstIteration)
              {
                  // applied velocity dof
                  for(ii=0; ii<ind2; ii++)
                  {
                      if(elemforAssyVecVelo[ii] == -1) // this DOF has a prescibed value
                      {
                          fact = veloApplied[globalDOFnums[ii]];
      
                          // check if fact is zero. We don't need to
                          // execute the for loop if fact is zero.
                          if( abs(fact) > 1.0e-12)
                          {
                            for(jj=0; jj<ind1; jj++)
                            {
                              if( lme->forAssyVec[jj] != -1 )
                              {
                                Flocal2(jj) -= Khorz(jj, ii) * fact;
                              }
                            }

                          }
                      }
                  }
              } // if(firstIteration)
              //

              for(ii=0;ii<ind2;ii++)
              {
                r = elemforAssyVecVelo[ii];
                //r = globalDOFnums[ii];

                if( r != -1)
                  VecSetValue(solverPetsc->rhsVec, r, Flocal[ii], ADD_VALUES);
              }

              //printVector(elemforAssyVecVelo);
              //printf("\n\n");

              for(ii=0;ii<ind1;ii++)
              {
                r = veloDOF + presDOF + lme->forAssyVec[ii];

                //cout << ii << '\t' << "r " << '\t' << r << endl;

                VecSetValue(solverPetsc->rhsVec, r, Flocal2[ii], ADD_VALUES);

                for(jj=0;jj<ind2;jj++)
                {
                  c = elemforAssyVecVelo[jj];
                  //c = globalDOFnums[jj];

                  fact = Khorz(ii, jj);

                  if(c != -1)
                  {
                    MatSetValue(solverPetsc->mtx,  r, c, fact, ADD_VALUES);
                    MatSetValue(solverPetsc->mtx,  c, r, fact, ADD_VALUES);
                  }
                }
              }
              
        }

    iie++;
    } //for(ime=0;)
    } //for(bb=0;)

    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::applyInterfaceTerms3D() ... ENDED \n");

    return 0;
}






int  femINSmixedBase::writeReadResult(int index, string& filename, int stride)
{
    if( (fileCount % config.solverparams.outputFrequency) !=  0)
      return 0;

    cout << "  femINSmixedBase::writeReadResult  " << endl;

    int  ii, jj, ind, ee, bb, count;
    double  val1, val2;

    if(index == 1)                                          // write result to a file
    {
        char tmp[500], ff[500];
        sprintf(ff, "%s%s%06d%s", filename.c_str(), "-", fileCount, ".rst");

        ofstream  fout;
        fout.open(filename);

        if(!fout)
        {
            runtime_error("femINSmixedBase::writeReadResult ... could not open file for writing!");
            return 0;
        }

        fout << "Dimension" << endl;
        fout << Mesh->ndim << endl;
        fout << "NumberOfNodes" << endl;
        fout << Mesh->nNode_global << endl;
        fout << "NumberOfElements" << endl;
        fout << Mesh->nElem_global << endl;
        fout << "Time" << endl;
        fout << timeNow << endl;

        /*
        fout << "Node coordinates" << endl;
        for(ii=0; ii<nNode_global; ii++)
        {
            sprintf(tmp,                " %6d", (ii+1) );
            sprintf(&(tmp[strlen(tmp)])," %16.12f", nodeCoords[ii][0]);
            sprintf(&(tmp[strlen(tmp)])," %16.12f", nodeCoords[ii][1]);
            fout << tmp << "\n";
        }
        */

        fout << "NodalSolutions" << endl;
        if(ndim == 2)
        {
          //fout << '\t' << "Number" << '\t' << "X-Velocity" << '\t' << "Y-Velocity" << '\t' << "Pressure" << '\t' << "X-Acceleration" << '\t' <<  "Y-Acceleration" << endl;
          for(ii=0; ii<Mesh->nNode_global; ii++)
          {
            ind = ii*ndim;

            sprintf(tmp,                " %6d", (ii+1) );
            sprintf(&(tmp[strlen(tmp)])," %16.12f", velo(ind));
            sprintf(&(tmp[strlen(tmp)])," %16.12f", velo(ind+1));
            sprintf(&(tmp[strlen(tmp)])," %16.12f", pres(ii));

            sprintf(&(tmp[strlen(tmp)])," %16.12f", veloDot(ind));
            sprintf(&(tmp[strlen(tmp)])," %16.12f", veloDot(ind+1));
            fout << tmp << "\n";
          }
        }

        /*
        fout << "Element Node Connectivity" << endl;
        fout << '\t' << "Number" << '\t' << "Node1" << '\t' << "Node2" << '\t' << "Node3" << '\t' << "Node4" << '\t' << "Node5" << '\t' <<  "Node6" << endl;
        for(ee=0; ee<nElem; ee++)
        {
            sprintf(tmp,                " %6d", ee+1);
            for(ii=0; ii<npElem; ii++)
              sprintf(&(tmp[strlen(tmp)])," %6d", (elemConn[ee][ii]+1) );

            fout << tmp << "\n";
        }
        */

        fout.close();
    }
    else                                                    // read result from a file
    {
        cout << "Input file: " << filename.c_str() << endl;
        ifstream  infile(filename);

        if(!infile)
        {
            cout << "femINSmixedBase::writeReadResult ... could not open file for reading! \n" << endl;
            exit(1);
        }

        string  line, stringVal, stringVec[10];
        int  ii, arrayInt[100], valInt;
        double  tempDbl, arrayDbl[10];
        std::stringstream   linestream(filename);
        vector<string>  stringlist;


        // read the dimension
        infile >> stringVal;
        infile >> valInt;
        assert(ndim ==  valInt);

        // read the number of nodes
        infile >> stringVal;
        infile >> valInt;
        cout << "valInt=" << valInt << endl;
        assert(Mesh->nNode_global ==  valInt);

        // read the number of nodes
        infile >> stringVal;
        infile >> valInt;
        assert(Mesh->nElem_global ==  valInt);

        // read the Time instant
        infile >> stringVal;
        infile >> tempDbl;
        timeNow = tempDbl;

        // read the nodal solutions
        infile >> stringVal;
        //getline(infile, line);
        //getline(infile, line);

        if(ndim == 2)
        {
          for(ii=0; ii<Mesh->nNode_global; ii++)
          {
            infile >> arrayDbl[0] >> arrayDbl[1] >> arrayDbl[2] >> arrayDbl[3] >> arrayDbl[4] >> arrayDbl[5];

            ind = ii*ndim;

            veloPrev(ind)      = arrayDbl[1];
            veloPrev(ind+1)    = arrayDbl[2];

            presPrev(ii)       = arrayDbl[3];

            veloDotPrev(ind)   = arrayDbl[4];
            veloDotPrev(ind+1) = arrayDbl[5];
          }
        }
        else   //if(ndim == 2)
        {
          for(ii=0; ii<Mesh->nNode_global; ii++)
          {
            infile >> arrayDbl[0] >> arrayDbl[1] >> arrayDbl[2] >> arrayDbl[3] >> arrayDbl[4] >> arrayDbl[5] >> arrayDbl[6] >> arrayDbl[7];

            ind = ii*ndim;

            veloPrev(ind)      = arrayDbl[1];
            veloPrev(ind+1)    = arrayDbl[2];
            veloPrev(ind+2)    = arrayDbl[3];

            presPrev(ii)       = arrayDbl[4];

            veloDotPrev(ind)   = arrayDbl[5];
            veloDotPrev(ind+1) = arrayDbl[6];
            veloDotPrev(ind+2) = arrayDbl[7];
          }
        }

        infile.close();

        //fileCount--;
        //timeUpdate();
    }

    return 0;
}



