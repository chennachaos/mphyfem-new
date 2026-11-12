
#include "headersVTK.h"
#include "myMesh.h"
#include "util.h"
#include <chrono>
#include "metis.h"
#include "MyTime.h"
#include "TimeFunction.h"
#include "BasisFunctionsLagrange.h"
#include "BasisFunctionsBernstein.h"
#include "QuadratureUtil.h"


extern  std::vector<unique_ptr<TimeFunction> > timeFunction;
extern  MyTime                 myTime;



void  myMesh::addBubbleNodes()
{
    int ee, ii, npElem;
    vector<int>  nodeNums;
    myPoint pt;

    int maxNodeCount = nNode_global + nElem_global;
    NodePosOrig.resize(maxNodeCount);
    NodePosCur.resize(maxNodeCount);
    NodePosNew.resize(maxNodeCount);

    for(ee=0; ee<nElem_global; ee++)
    {
      nodeNums = elemConn[ee];
      npElem   = nodeNums.size();

      int numCornerNodes = 0;
      if(ndim == 2)
      {
        if(npElem == 6)        numCornerNodes = 3;
        else if(npElem == 9)   numCornerNodes = 4;
      }
      else if(ndim == 3)
      {
        if(npElem == 10)       numCornerNodes = 4;
      }

      if(numCornerNodes <= 0)
      {
        throw runtime_error("myMesh::addBubbleNodes unsupported element connectivity size: " + to_string(npElem));
      }

      pt.setZero();
      for(ii=0; ii<numCornerNodes; ii++)
      {
        pt += NodePosOrig[nodeNums[ii]];
      }
      pt /= numCornerNodes;

      int newNode = nNode_global + ee;
      elemConn[ee].push_back(newNode);

      NodePosOrig[newNode] = pt;
      NodePosCur[newNode]  = pt;
      NodePosNew[newNode]  = pt;
    }

    nNode_global = NodePosCur.size();

    return;
}





void myMesh::computeBasisFunctions1D(double uu, double *N, double *dN_dx)
{
    int  ROWS = 2, ii=0;
/*
    double** ders = new double*[ROWS], du_dx;

    for(ii=0;ii<ROWS;ii++)
       ders[ii] = new double[degree[0]+1];

    //HB_DersBasisFuns(degree[0], start, incr, uu, 1, ders);

    //  dx_du = J;
    //  du_dx = 1.0/dx_du

    //double  du_dx = 1.0/Jacobian[0];

    for(ii=0; ii<=degree[0]; ii++)
    {
        N[ii]     =  ders[0][ii];
        dN_dx[ii] =  ders[1][ii] * du_dx;
    }

    for(ii=0;ii<ROWS;ii++)
      delete [] ders[ii];

    delete [] ders;
*/
    return;
}




void myMesh::computeBasisFunctions2D(int deg, double* param, double *N)
{
    int  ii=0, jj=0, count = deg + 1;

    vector<double>  N1(count), N2(count);

    Lagrange_BasisFuns1D(deg, param[0], &N1[0]);
    Lagrange_BasisFuns1D(deg, param[1], &N2[0]);

    count = 0;
    for(jj=0; jj<=deg; jj++)
    {
      for(ii=0; ii<=deg; ii++)
        N[count++]   =  N2[jj] *  N1[ii];
    }

    return;
}




void  myMesh::computeBasisFunctions2D(bool flag, int eltype, double* param, vector<int>& nodeNums, double *N, double *dN_dx, double *dN_dy, double& Jac)
{
    int  npElem = nodeNums.size();
    if(npElem == 0)
        throw runtime_error("myMesh::computeBasisFunctions2D called with empty nodeNums");

    vector<double> dN_du1(npElem), dN_du2(npElem);

    if(eltype == ELEM_SHAPE_TRIA) // triangular elements
    {
      LagrangeBasisFunsTria(npElem, param[0], param[1], N, dN_du1.data(), dN_du2.data());
    }
    else if(eltype == ELEM_SHAPE_TRIA_BERNSTEIN) // triangular elements
    {
      BernsteinBasisFunsTria(npElem, param[0], param[1], N, dN_du1.data(), dN_du2.data());
    }
    else  if(eltype == ELEM_SHAPE_QUAD) // Lagrange quad elements
    {
      LagrangeBasisFunsQuad(npElem, param[0], param[1], N, dN_du1.data(), dN_du2.data());
    }
    else  if(eltype == ELEM_SHAPE_QUAD_BERNSTEIN) // Bernstein quad elements
    {
      BernsteinBasisFunsQuad(npElem, param[0], param[1], N, dN_du1.data(), dN_du2.data());
    }
    else
    {
      throw runtime_error("myMesh::computeBasisFunctions2D ... Invalid element type");
    }


    // Gradient of mapping from parameter space to physical space
    double  xx, yy;
    MatrixXdRM  B(2,2), Binv(2,2);
    B.setZero();

    if(flag)
    {
       for(int ii=0; ii<npElem; ii++)
       {
          xx = NodePosCur[nodeNums[ii]][0];
          yy = NodePosCur[nodeNums[ii]][1];

          B(0,0) +=  (xx * dN_du1[ii]) ;
          B(1,0) +=  (xx * dN_du2[ii]) ;
          B(0,1) +=  (yy * dN_du1[ii]) ;
          B(1,1) +=  (yy * dN_du2[ii]) ;
       }
    }
    else
    {
       for(int ii=0; ii<npElem; ii++)
       {
          xx = NodePosOrig[nodeNums[ii]][0];
          yy = NodePosOrig[nodeNums[ii]][1];

          B(0,0) +=  (xx * dN_du1[ii]) ;
          B(1,0) +=  (xx * dN_du2[ii]) ;
          B(0,1) +=  (yy * dN_du1[ii]) ;
          B(1,1) +=  (yy * dN_du2[ii]) ;
       }
    }

    Jac  = B.determinant();
    if( fabs(Jac) < 1.0e-14 )
        throw runtime_error("myMesh::computeBasisFunctions2D singular Jacobian");
    Binv = B.inverse();

    // Compute derivatives of basis functions w.r.t physical coordinates
    for(int ii=0; ii<npElem; ii++)
    {
      dN_dx[ii] = dN_du1[ii] * Binv(0,0) + dN_du2[ii] * Binv(0,1);
      dN_dy[ii] = dN_du1[ii] * Binv(1,0) + dN_du2[ii] * Binv(1,1);
    }

    return;
}



void  myMesh::computeDeformationGradient2D(bool flag, vector<int>& nodeNums, double* dN_dx, double* dN_dy, double* F, double& detF)
{
    /////////////////////////////////////////////
    //                                         //
    //    F(1,1) = F[0]   //   F(1,2) = F[1]   //
    //                                         //
    //    F(2,1) = F[2]   //   F(2,2) = F[3]   //
    //                                         //
    /////////////////////////////////////////////

    //   confflag = 1 --> coordiantes from current configuration
    //                    shape function derivatives w.r.t reference configuration

    //   confflag = 2 ==> coordiantes from reference configuration
    //                    shape function derivatives w.r.t current configuration

    double  xx=0.0, yy=0.0;

    F[0] = F[1] = F[2] = F[3] = 0.0;

    for(int ii=0; ii<nodeNums.size(); ii++)
    {
      //xx = NodePosCur[node_map_new_to_old[nodeNums[ii]]][0];
      //yy = NodePosCur[node_map_new_to_old[nodeNums[ii]]][1];

      xx = NodePosCur[nodeNums[ii]][0];
      yy = NodePosCur[nodeNums[ii]][1];

      F[0] += xx * dN_dx[ii];
      F[2] += xx * dN_dy[ii];
      F[1] += yy * dN_dx[ii];
      F[3] += yy * dN_dy[ii];
    }

    detF = F[0]*F[3] - F[1]*F[2];

    return;
}





void myMesh::computeBasisFunctions3D(int deg, double* param, double *N)
{
    int  ii=0, jj=0, kk=0, count = deg + 1;

    vector<double>  N1(count), N2(count), N3(count);

    Lagrange_BasisFuns1D(deg, param[0], &N1[0]);
    Lagrange_BasisFuns1D(deg, param[1], &N2[0]);
    Lagrange_BasisFuns1D(deg, param[2], &N3[0]);

    count = 0;
    for(kk=0; kk<=deg; kk++)
    {
      for(jj=0; jj<=deg; jj++)
      {
        for(ii=0; ii<=deg; ii++)
          N[count++]   =  N3[kk] * N2[jj] * N1[ii];
      }
    }

    return;
}





void  myMesh::computeBasisFunctions3D(bool flag, int eltype, double* param, vector<int>& nodeNums, double *N, double *dN_dx, double *dN_dy, double *dN_dz, double& Jac)
{
    int  npElem = nodeNums.size();
    if(npElem == 0)
        throw runtime_error("myMesh::computeBasisFunctions3D called with empty nodeNums");

    vector<double> dN_du1(npElem), dN_du2(npElem), dN_du3(npElem);

    if(eltype == ELEM_SHAPE_TETRA) // Lagrange tetrahedral elements
    {
      LagrangeBasisFunsTetra(npElem, param[0], param[1], param[2], N, dN_du1.data(), dN_du2.data(), dN_du3.data());
    }
    else if(eltype == ELEM_SHAPE_TETRA_BERNSTEIN) // Bernstein tetrahedral elements
    {
      BernsteinBasisFunsTetra(npElem, param[0], param[1], param[2], N, dN_du1.data(), dN_du2.data(), dN_du3.data());
    }
    else if(eltype == ELEM_SHAPE_PYRAMID) // pyramid elements
    {
      LagrangeBasisFunsPyramid(npElem, param[0], param[1], param[2], N, dN_du1.data(), dN_du2.data(), dN_du3.data());
    }
    else if(eltype == ELEM_SHAPE_WEDGE_BERNSTEIN) // wedge elements
    {
      BernsteinBasisFunsWedge(npElem, param[0], param[1], param[2], N, dN_du1.data(), dN_du2.data(), dN_du3.data());
    }
    else if(eltype == ELEM_SHAPE_HEXA) // hex elements
    {
      LagrangeBasisFunsHexa(npElem, param[0], param[1], param[2], N, dN_du1.data(), dN_du2.data(), dN_du3.data());
    }
    else if(eltype == ELEM_SHAPE_HEXA_BERNSTEIN) // hex elements
    {
      BernsteinBasisFunsHexa(npElem, param[0], param[1], param[2], N, dN_du1.data(), dN_du2.data(), dN_du3.data());
    }
    else
    {
      throw runtime_error("myMesh::computeBasisFunctions3D ... Invalid element type");
    }


    double  xx=0.0, yy=0.0, zz=0.0;
    MatrixXdRM  B(3,3), Binv(3,3);

    // Gradient of mapping from parameter space to physical space
    B.setZero();

    if(flag)
    {
       for(int ii=0; ii<npElem; ii++)
       {
          xx = NodePosCur[nodeNums[ii]][0];
          yy = NodePosCur[nodeNums[ii]][1];
          zz = NodePosCur[nodeNums[ii]][2];

          B(0,0) +=  (xx * dN_du1[ii]) ;
          B(1,0) +=  (xx * dN_du2[ii]) ;
          B(2,0) +=  (xx * dN_du3[ii]) ;

          B(0,1) +=  (yy * dN_du1[ii]) ;
          B(1,1) +=  (yy * dN_du2[ii]) ;
          B(2,1) +=  (yy * dN_du3[ii]) ;

          B(0,2) +=  (zz * dN_du1[ii]) ;
          B(1,2) +=  (zz * dN_du2[ii]) ;
          B(2,2) +=  (zz * dN_du3[ii]) ;
      }
    }
    else
    {
       for(int ii=0; ii<npElem; ii++)
      {
          xx = NodePosOrig[nodeNums[ii]][0];
          yy = NodePosOrig[nodeNums[ii]][1];
          zz = NodePosOrig[nodeNums[ii]][2];

          B(0,0) +=  (xx * dN_du1[ii]) ;
          B(1,0) +=  (xx * dN_du2[ii]) ;
          B(2,0) +=  (xx * dN_du3[ii]) ;

          B(0,1) +=  (yy * dN_du1[ii]) ;
          B(1,1) +=  (yy * dN_du2[ii]) ;
          B(2,1) +=  (yy * dN_du3[ii]) ;

          B(0,2) +=  (zz * dN_du1[ii]) ;
          B(1,2) +=  (zz * dN_du2[ii]) ;
          B(2,2) +=  (zz * dN_du3[ii]) ;
      }
    }

    //printMatrix(B);

    Jac  = B.determinant();
    if( fabs(Jac) < 1.0e-14 )
        throw runtime_error("myMesh::computeBasisFunctions3D singular Jacobian");
    Binv = B.inverse();

    // Compute derivatives of basis functions w.r.t physical coordinates
    for(int ii=0; ii<npElem; ii++)
    {
      dN_dx[ii] = dN_du1[ii] * Binv(0,0) + dN_du2[ii] * Binv(0,1) + dN_du3[ii] * Binv(0,2);
      dN_dy[ii] = dN_du1[ii] * Binv(1,0) + dN_du2[ii] * Binv(1,1) + dN_du3[ii] * Binv(1,2);
      dN_dz[ii] = dN_du1[ii] * Binv(2,0) + dN_du2[ii] * Binv(2,1) + dN_du3[ii] * Binv(2,2);
    }

    return;
}




void  myMesh::computeDeformationGradient3D(bool flag, vector<int>& nodeNums, double* dN_dx, double* dN_dy, double* dN_dz, double* F, double& detF)
{
    double  xx=0.0, yy=0.0, zz=0.0;

    F[0] = F[1] = F[2] = 0.0;
    F[3] = F[4] = F[5] = 0.0;
    F[6] = F[7] = F[8] = 0.0;

    for(int ii=0; ii<nodeNums.size(); ii++)
    {
        xx = NodePosCur[nodeNums[ii]][0];
        yy = NodePosCur[nodeNums[ii]][1];
        zz = NodePosCur[nodeNums[ii]][2];

        F[0] += xx * dN_dx[ii];
        F[3] += xx * dN_dy[ii];
        F[6] += xx * dN_dz[ii];

        F[1] += yy * dN_dx[ii];
        F[4] += yy * dN_dy[ii];
        F[7] += yy * dN_dz[ii];

        F[2] += zz * dN_dx[ii];
        F[5] += zz * dN_dy[ii];
        F[8] += zz * dN_dz[ii];
    }

    detF = F[0]*(F[4]*F[8] - F[5]*F[7]) - F[3]*(F[1]*F[8] - F[2]*F[7]) + F[6]*(F[1]*F[5] - F[2]*F[4]);

    return;
}








