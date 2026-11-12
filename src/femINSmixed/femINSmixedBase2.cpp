#include "femINSmixedBase.h"
#include "util.h"
#include <chrono>
#include "KimMoinFlow.h"
#include "BasisFunctionsLagrange.h"
#include "MyTime.h"
#include "QuadratureUtil.h"
#include "stabilisationRoutines.h"


extern  MyTime  myTime;
extern  bool    debug;




int femINSmixedBase::prepareMatrixPattern()
{
    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::prepareMatrixPattern() ... STARTED \n");


    veloDOF = Mesh->nNode_global*ndim;
    setSpecifiedDOFs_Velocity();


    int  ee, ii, jj, kk, nn, dof, ind, r, npElem, nsize;

    vector<int> nodeNums, nodeNumsPres, globalDOFnums, vecTemp, forAssyVec;


    for(ee=0; ee<Mesh->nElem_global; ++ee)
    {
      //if(Mesh->elem_proc_id[ee] == this_mpi_proc)
      //{
        globalDOFnums = globalDOFnumsAll[ee];
        forAssyVec    = globalDOFnums;

        for(ii=0; ii<globalDOFnums.size(); ii++)
        {
          r = globalDOFnums[ii];

          if( dofs_specified_velo_bool[r] )
            r = -1;

          forAssyVec[ii] = r;
        }
        forAssyVecVeloAll[ee] = forAssyVec;
      //}
    }

    setSpecifiedDOFs_Pressure();
    preparePressureSpaces();

    // Immersed solids
    lambdaDOF = 0;
    if(ImmersedBodyObjects.size())
    {
      prepareImmersedSolids();

      lambdaDOF = ImmersedBodyObjects[0]->getNumberOfNodes()*ndim;
    }

    printf("\n element DOF values initialised \n\n");

    totalDOF = veloDOF + presDOF + lambdaDOF + solidDOF;

    ntotdofs_global = totalDOF;
    ntotdofs_local  = ntotdofs_global;
    row_start       =  0;
    row_end         = ntotdofs_global-1;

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


    velo.resize(veloDOF);
    velo.setZero();

    veloPrev    = velo;
    veloCur     = velo;
    veloPrev2   = velo;
    veloApplied = velo;
    veloMid1    = velo;
    veloMid2    = velo;

    veloDot     = velo;
    veloDotPrev = veloDot;
    veloDotCur  = veloDot;

    pres.resize(nNode_Pres);
    pres.setZero();

    presPrev    = pres;
    presPrev2   = pres;
    presCur     = pres;
    presApplied = pres;
    presDot     = velo;
    presDotPrev = pres;


    lambdas.resize(lambdaDOF);
    lambdas.setZero();
    lambdasPrev = lambdas;
    lambdasIncr = lambdas;
    lambdasCur  = lambdas;


    PetscPrintf(PETSC_COMM_WORLD, "\n     femINSmixedBase::prepareMatrixPattern()  .... FINISHED ...\n\n");

    return 0;
}






int femINSmixedBase::updateImmersedSolid()
{
    if( ImmersedBodyObjects.size() > 0)
    {
      for(int bb=0; bb<ImmersedBodyObjects.size(); bb++)
      {
        ImmersedBodyObjects[0]->updatePointPositions(timeNow);
      }
      IB_MOVED = true;
    }

    return 0;
}





int femINSmixedBase::updateImmersedSolid(int id, int ndof, VectorXd& disp, VectorXd& velo)
{
    if(debug) PetscPrintf(MPI_COMM_WORLD, "\n\n femINSmixedBase::updateImmersedSolid ... STARTED \n\n");

    ImmersedBodyObjects[id]->updatePointPositions(ndof, disp);

    ImmersedBodyObjects[id]->updatePointVelocities(ndof, velo);

    IB_MOVED = true;

    if(debug) PetscPrintf(MPI_COMM_WORLD, "\n\n femINSmixedBase::updateImmersedSolid ... ENDED \n\n");

    return 0;
}






int femINSmixedBase::addExternalForces()
{
    int  nn, dof, ii, ind;
    double specVal=0.0;

    VectorXd  vecTemp, Flocal;
    vecTemp.setZero();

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

    return 0;
}





int femINSmixedBase::mapLagrangeMultipliesToSolid(int ndof_solid, VectorXd& forceTemp)
{
    if(debug) {PetscPrintf(MPI_COMM_WORLD, "     femSolidmechanics::mapLagrangeMultipliesToSolid ... STARTED \n\n");}

    forceTemp.setZero();


    myPoint coords_global, coords_local;
    vector<int>  lmenodeNums;
    myPoint geom;

    ImmersedIntegrationElement  *lme;

    int  ii, jj, ind, gp, nGP, iie;
    double  fact, dvol, detJ, param[3], normal[3], curvature, tangent1[3], tangent2[3], lamX, lamY, lamZ;

    int nlb = ImmersedBodyObjects[0]->ImmIntgElems[0]->nodeNums.size();


    double  Nb[nlb], dNb_dx[nlb], dNb_dy[nlb], dNb_dz[nlb], xNodesIIE[nlb], yNodesIIE[nlb], zNodesIIE[nlb];
    myPoint  pt;

    if(ndim == 2)
    {
      for(int bb=0;bb<ImmersedBodyObjects.size();bb++)
      {
        cout << " bbbbbbbbbbb ... " << bb << endl;

        iie = 0;
        for(auto& lme : ImmersedBodyObjects[bb]->ImmIntgElems)
        {
          lmenodeNums  = lme->nodeNums;
  
          for(ii=0;ii<nlb;ii++)
          {
            ind = lmenodeNums[ii];
  
            xNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][0];
            yNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][1];
          }

          for(gp=0; gp<lme->gausspoints1.size(); gp++)
          {
             param[0] = lme->gausspoints1[gp];
  
             LagrangeBasisFunsEdge2D(nlb, param, xNodesIIE, yNodesIIE, Nb, dNb_dx, dNb_dy, normal, curvature, detJ);
  
             dvol = lme->gaussweights[gp] * detJ;
  
                lamX = 0.0; // force in X-direction
                lamY = 0.0; // force in Y-direction
  
                geom.setZero();
                for(ii=0;ii<nlb;ii++)
                {
                  geom[0] +=  Nb[ii] * xNodesIIE[ii];
                  geom[1] +=  Nb[ii] * yNodesIIE[ii];
  
                  lamX    +=  Nb[ii] * lambdasCur(lmenodeNums[ii]*ndim);
                  lamY    +=  Nb[ii] * lambdasCur(lmenodeNums[ii]*ndim+1);
                }
  
                //cout << " iie            " << iie << '\t' << lme->gausspoints[gp] << endl;
  
                //cout << " Nb            " << Nb[0] << '\t' << Nb[1] << endl;
                //cout << "global coordinates ... " << '\t' << geom[0] << '\t' <<  geom[1] << endl;
                //cout << " Lambdas " << lagmults[0] << '\t' << lagmults[1] << endl;
                //cout << " npElem = " << npElem << endl;
  
                for(ii=0; ii<lmenodeNums.size(); ii++)
                {
                  fact = Nb[ii]*dvol;
  
                  ind = lmenodeNums[ii]*ndof_solid;
  
                  forceTemp(ind)   += fact*lamX;
                  forceTemp(ind+1) += fact*lamY;
                }
          }
  
      iie++;
      } //for(ime=0;)
      } //for(bb=0;)
    }
    else
    {
      for(int bb=0;bb<ImmersedBodyObjects.size();bb++)
      {
        cout << " bbbbbbbbbbb ... " << bb << endl;

        iie = 0;
        for(auto& lme : ImmersedBodyObjects[bb]->ImmIntgElems)
        {
          lmenodeNums  = lme->nodeNums;
  
          for(ii=0;ii<nlb;ii++)
          {
            ind = lmenodeNums[ii];
  
            xNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][0];
            yNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][1];
            zNodesIIE[ii] = ImmersedBodyObjects[bb]->Mesh->NodePosCur[ind][2];
          }

          for(gp=0; gp<lme->gausspoints1.size(); gp++)
          {
             param[0] = lme->gausspoints1[gp];
             param[1] = lme->gausspoints2[gp];
  
             LagrangeBasisFunsFace(nlb, param, xNodesIIE, yNodesIIE, zNodesIIE, Nb, normal, tangent1, tangent2, detJ);

             dvol = lme->gaussweights[gp] * detJ;
  
                lamX = 0.0; // force in X-direction
                lamY = 0.0; // force in Y-direction
                lamZ = 0.0; // force in Z-direction
  
                geom.setZero();
                for(ii=0;ii<nlb;ii++)
                {
                  geom[0] +=  Nb[ii] * xNodesIIE[ii];
                  geom[1] +=  Nb[ii] * yNodesIIE[ii];
                  geom[2] +=  Nb[ii] * zNodesIIE[ii];
  
                  lamX    +=  Nb[ii] * lambdasCur(lmenodeNums[ii]*ndim);
                  lamY    +=  Nb[ii] * lambdasCur(lmenodeNums[ii]*ndim+1);
                  lamZ    +=  Nb[ii] * lambdasCur(lmenodeNums[ii]*ndim+2);
                }
  
                //cout << " iie            " << iie << '\t' << lme->gausspoints[gp] << endl;
  
                //cout << " Nb            " << Nb[0] << '\t' << Nb[1] << endl;
                //cout << "global coordinates ... " << '\t' << geom[0] << '\t' <<  geom[1] << endl;
                //cout << " Lambdas " << lagmults[0] << '\t' << lagmults[1] << endl;
                //cout << " npElem = " << npElem << endl;
  
                for(ii=0; ii<lmenodeNums.size(); ii++)
                {
                  fact = Nb[ii]*dvol;
  
                  ind = lmenodeNums[ii]*ndof_solid;
  
                  forceTemp(ind)   += fact*lamX;
                  forceTemp(ind+1) += fact*lamY;
                  forceTemp(ind+2) += fact*lamZ;
                }
          }
  
      iie++;
      } //for(ime=0;)
      } //for(bb=0;)
    }

    //printf("\n\n");    printVector(SolnData.forceTemp);

    if(debug) {PetscPrintf(MPI_COMM_WORLD, "     femSolidmechanics::mapLagrangeMultipliesToSolid ... ENDED \n\n");}

    return 0;
}





int femINSmixedBase::computeElementErrors(int ind)
{
    cout << " Computing errors \n " << endl;

    VectorXd  solnVTK(nNode_Velo*(ndim+1));
    int  n1, n2, dd;
    for(int ii=0; ii<Mesh->nNode_global; ++ii)
    {
      n1 = ii*ndof;
      n2 = ii*ndim;

      for(dd=0; dd<ndim; dd++)
        solnVTK(n1+dd) = velo(n2+dd);

      solnVTK(n1+ndim) = pres(ii);
    }

    double totalError = 0.0, timeNow;
    for(int index=0; index<4; index++)
    {
      totalError = 0.0;
      for(int ee=0; ee<Mesh->nElem_global; ++ee)
      {
        //totalError += elems[ee]->CalculateError(nodeCoords, elemData, timeData, solnVTK, veloDot, pres, timeNow, index);
      }

      totalError = sqrt(totalError);

      if(index == 0)
        printf(" \n\n \t L2 Error in X-velocity = %12.6E \n\n " , totalError);
      else if(index == 1)
        printf(" \n\n \t L2 Error in Y-velocity = %12.6E \n\n " , totalError);
      else if(index == 2)
        printf(" \n\n \t L2 Error in pressure   = %12.6E \n\n " , totalError);
      else
        printf(" \n\n \t H1 Error in velocity   = %12.6E \n\n " , totalError);
    }


    /*
    cout << " Computing errors \n " << endl;
    double totalError = 0.0;
    //cout << " index = " << index << endl;
    for(int index=0; index<4; index++)
    {
      totalError = 0.0;
      for(ee=0; ee<nElem; ee++)
      {
        //Compute the element force vector, including residual force
        totalError += elems[ee]->CalculateError(nodeCoords, elemData, timeData, velo, veloDot, pres, 5.0, index);
      }

      totalError = sqrt(totalError);

      if(index == 0)
        printf(" \n\n \t L2 Error in X-velocity = %12.6E \n\n " , totalError);
      else if(index == 1)
        printf(" \n\n \t L2 Error in Y-velocity = %12.6E \n\n " , totalError);
      else if(index == 2)
        printf(" \n\n \t L2 Error in pressure   = %12.6E \n\n " , totalError);
      else
        printf(" \n\n \t H1 Error in velocity   = %12.6E \n\n " , totalError);
    }
    */

    return 0;
}



