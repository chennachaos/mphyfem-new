/*
! Subroutines for calculating the stiffness
! and residual (or force) for the simple
! Lagrange family of elements for
!
! Incompressible Navier-Stokes using
! the stabilised formulation
!
! Author: Dr. Chennakesava Kadapa
! Date  : 17-May-2018
! Place : Swansea, UK
!
!
*/

#include "headersBasic.h"
#include "elementutilitiescfd.h"
#include "BasisFunctionsBernstein.h"
#include "BasisFunctionsLagrange.h"
#include <algorithm>

using namespace std;



bool  pointInsideTria3Node(double* xNode, double* yNode, double* target)
{
    if( ( target[0] < min(min(xNode[0],xNode[1]),xNode[2]) ) ||
        ( target[1] < min(min(yNode[0],yNode[1]),yNode[2]) ) ||
        ( target[0] > max(max(xNode[0],xNode[1]),xNode[2]) ) ||
        ( target[1] > max(max(yNode[0],yNode[1]),yNode[2]) ) )
    {
      return false;
    }

    bool flag = false;

    //cout << "pointInverseTria3node    " << endl;
    double param[3];
    pointInverseTria3node(xNode, yNode, target, param);
    //cout << "params ... " << param[0] << '\t' << param[1] << endl;
    param[2] = 1.0-param[0]-param[1];

    if( ( (param[0] >= 0) && (param[0] <= 1) ) && ( (param[1] >= 0) && (param[1] <= 1) ) && ( (param[2] >= 0) && (param[2] <= 1) ) )
    {
      //cout << " matched " << endl;
      flag = true;
    }

    return flag;
}



int  pointInverseTria3node(double* xNode, double* yNode, double* target, double* param)
{
    double  denom = (yNode[2]-yNode[0])*(xNode[1]-xNode[0])-(yNode[1]-yNode[0])*(xNode[2]-xNode[0]);
        
    param[1] = ( (xNode[1]-xNode[0])*(target[1]-yNode[0])-(yNode[1]-yNode[0])*(target[0]-xNode[0]) )/denom;
    param[0] = (target[0]-xNode[0])/(xNode[1]-xNode[0]) - (xNode[2]-xNode[0])*param[1]/(xNode[1]-xNode[0]);

    return 0;
}




int  pointInverseTria6node(double* xNode, double* yNode, double* target, double* param)
{
    MatrixXdRM  J(2,2), Jinv(2,2);
    VectorXd  xi(2), f(2);

    double  fnorm;
    vector<double>  N(6), dN_du1(6), dN_du2(6);
    int ii, iter;

    xi.setZero();

    xi(0) = param[0];  xi(1) = param[1];
    for(iter=0; iter<10; iter++)
    {
      //BernsteinBasisFunsTria(6, xi(0), xi(1), &N[0], &dN_du1[0], &dN_du2[0]);
      LagrangeBasisFunsTria(6, xi(0), xi(1), &N[0], &dN_du1[0], &dN_du2[0]);

      //J(0,0) = -2.0*xi3*xNode[0] + 2.0*xi1*xNode[1] + 2.0*(xi3-xi1)*xNode[3] + 2.0*xi2*xNode[4] - 2.0*xi2*xNode[5];
      //J(0,1) = -2.0*xi3*xNode[0] + 2.0*xi2*xNode[2] - 2.0*xi1*xNode[3] + 2.0*xi1*xNode[4] - 2.0*(xi3-xi2)*xNode[5];

      //J(1,0) = -2.0*xi3*yNode[0] + 2.0*xi1*yNode[1] + 2.0*(xi3-xi1)*yNode[3] + 2.0*xi2*yNode[4] - 2.0*xi2*yNode[5];
      //J(1,1) = -2.0*xi3*yNode[0] + 2.0*xi2*yNode[2] - 2.0*xi1*yNode[3] + 2.0*xi1*yNode[4] - 2.0*(xi3-xi2)*yNode[5];

      f.setZero();
      J.setZero();
      for(ii=0; ii<6; ii++)
      {
        f(0) += xNode[ii]*N[ii];
        f(1) += yNode[ii]*N[ii];

        J(0,0) +=  xNode[ii]*dN_du1[ii] ;
        J(0,1) +=  xNode[ii]*dN_du2[ii] ;
        J(1,0) +=  yNode[ii]*dN_du1[ii] ;
        J(1,1) +=  yNode[ii]*dN_du2[ii] ;
      }

      f(0) -= target[0];
      f(1) -= target[1];

      fnorm = f.norm();

      //cout << iter << '\t' << fnorm << '\t' << xi(0) << '\t' << xi(1) << endl;

      if( fnorm < 1.0e-8 )
      {
        break;
      }

      Jinv = J.inverse();

      xi -= Jinv*f;
    }

    //cout << " xcoord = " << target[0] << '\t' << xi(0) << endl;
    //cout << " ycoord = " << target[1] << '\t' << xi(1) << endl;

    param[0] = xi(0);
    param[1] = xi(1);

    return 0;
}





bool  pointInsideQuad4Node(double* xNode, double* yNode, double* target)
{
    if( ( target[0] < min(min(xNode[0], xNode[1]), min(xNode[2], xNode[3])) ) ||
        ( target[1] < min(min(yNode[0], yNode[1]), min(yNode[2], yNode[3])) ) ||
        ( target[0] > max(max(xNode[0], xNode[1]), max(xNode[2], xNode[3])) ) ||
        ( target[1] > max(max(yNode[0], yNode[1]), max(yNode[2], yNode[3])) ) )
    {
      return false;
    }

    bool flag = false;
    //cout << "pointInverseQuad4node    " << endl;
    double param[3];
    pointInverseQuad4node(xNode, yNode, target, param);
    //cout << "params ... " << param[0] << '\t' << param[1] << endl;

    if( ( (param[0] >= -1.0) && (param[0] <= 1.0) ) &&
        ( (param[1] >= -1.0) && (param[1] <= 1.0) ) )
    {
        //cout << " matched " << endl;
        flag = true;
    }

    return flag;
}




int  pointInverseQuad4node(double* xNode, double* yNode, double* target, double* param)
{
    MatrixXdRM  J(2,2), Jinv(2,2);
    VectorXd  xi(2), f(2);

    double  fnorm;
    vector<double>  N(4), dN_du1(4), dN_du2(4);
    int ii, iter;

    //cout << target[0] << '\t' << target[1] << endl;

    xi.setZero();

    //xi(0) = param[0];  xi(1) = param[1];
    xi(0) = 0.5;  xi(1) = 0.5;
    for(iter=0; iter<10; iter++)
    {
      //BernsteinBasisFunsQuad(4, xi(0), xi(1), &N[0], &dN_du1[0], &dN_du2[0]);
      LagrangeBasisFunsQuad(4, xi(0), xi(1), &N[0], &dN_du1[0], &dN_du2[0]);

      f.setZero();
      J.setZero();
      for(ii=0; ii<4; ii++)
      {
        f(0) += xNode[ii]*N[ii];
        f(1) += yNode[ii]*N[ii];

        J(0,0) +=  xNode[ii]*dN_du1[ii] ;
        J(0,1) +=  xNode[ii]*dN_du2[ii] ;
        J(1,0) +=  yNode[ii]*dN_du1[ii] ;
        J(1,1) +=  yNode[ii]*dN_du2[ii] ;
      }

      f(0) -= target[0];
      f(1) -= target[1];

      fnorm = f.norm();

      if( fnorm < 1.0e-8 )
      {
        break;
      }

      Jinv = J.inverse();

      //printMatrix(J);
      //printMatrix(Jinv);

      xi -= Jinv*f;

      //cout << iter << '\t' << fnorm << '\t' << f(0) << '\t' << f(1) << '\t' << xi(0) << '\t' << xi(1) << endl;
    }

    //cout << " xcoord = " << target[0] << '\t' << xi(0) << endl;
    //cout << " ycoord = " << target[1] << '\t' << xi(1) << endl; cout << endl;

    param[0] = xi(0);
    param[1] = xi(1);

    return 0;
}



bool pointInsideTetra4Node(double* xNode, double* yNode, double* zNode, double* target)
{
  if( ( target[0] < min(min(xNode[0],xNode[1]), min(xNode[2],xNode[3])) ) ||
      ( target[1] < min(min(yNode[0],yNode[1]), min(yNode[2],yNode[3])) ) ||
      ( target[2] < min(min(zNode[0],zNode[1]), min(zNode[2],zNode[3])) ) ||
      ( target[0] > max(max(xNode[0],xNode[1]), max(xNode[2],xNode[3])) ) ||
      ( target[1] > max(max(yNode[0],yNode[1]), max(yNode[2],yNode[3])) ) ||
      ( target[2] > max(max(zNode[0],zNode[1]), max(zNode[2],zNode[3])) ) )
  {
    return false;
  }

  bool flag = false;

  //cout << "pointInverseTria3node    " << endl;
  double param[4];
  pointInverseTetra4node(xNode, yNode, zNode, target, param);
  //cout << "params ... " << param[0] << '\t' << param[1] << '\t' << param[2] << endl;
  param[3] = 1.0-param[0]-param[1]-param[2];

  if( ( (param[0] >= 0) && (param[0] <= 1) ) &&
      ( (param[1] >= 0) && (param[1] <= 1) ) &&
      ( (param[2] >= 0) && (param[2] <= 1) ) &&
      ( (param[3] >= 0) && (param[3] <= 1) ) )
  {
    //cout << " matched " << endl;
    flag = true;
  }

  return flag;
}



int  pointInverseTetra4node(double* xNode, double* yNode, double* zNode, double* target, double* param)
{
    MatrixXdRM  J(3,3), Jinv(3,3);
    VectorXd  xi(3), f(3);

    double  fnorm;
    int  npElem = 4;
    vector<double>  N(npElem), dN_du1(npElem), dN_du2(npElem), dN_du3(npElem);
    int ii, iter;

    xi.setZero();

    //xi(0) = param[0];  xi(1) = param[1];  xi(2) = param[2];
    xi(0) = 0.3;  xi(1) = 0.3;  xi(2) = 0.3;
    for(iter=0; iter<10; iter++)
    {
      LagrangeBasisFunsTetra(npElem, xi(0), xi(1), xi(2), &N[0], &dN_du1[0], &dN_du2[0], &dN_du3[0]);

      f.setZero();
      J.setZero();
      for(ii=0; ii<npElem; ii++)
      {
        f(0) += xNode[ii]*N[ii];
        f(1) += yNode[ii]*N[ii];
        f(2) += zNode[ii]*N[ii];

        J(0,0) +=  xNode[ii]*dN_du1[ii] ;
        J(0,1) +=  xNode[ii]*dN_du2[ii] ;
        J(0,2) +=  xNode[ii]*dN_du3[ii] ;
        
        J(1,0) +=  yNode[ii]*dN_du1[ii] ;
        J(1,1) +=  yNode[ii]*dN_du2[ii] ;
        J(1,2) +=  yNode[ii]*dN_du3[ii] ;

        J(2,0) +=  zNode[ii]*dN_du1[ii] ;
        J(2,1) +=  zNode[ii]*dN_du2[ii] ;
        J(2,2) +=  zNode[ii]*dN_du3[ii] ;
      }

      //cout << f(0) << '\t' << f(1) << '\t' << f(2) << endl;
      //cout << target[0] << '\t' << target[1] << '\t' << target[2] << endl;

      f(0) -= target[0];
      f(1) -= target[1];
      f(2) -= target[2];

      fnorm = f.norm();

      //cout << iter << '\t' << fnorm << '\t' << xi(0) << '\t' << xi(1) << '\t' << xi(2) << endl;

      if( fnorm < 1.0e-8 )
      {
        break;
      }

      Jinv = J.inverse();

      xi -= Jinv*f;
    }

    //cout << " xcoord = " << target[0] << '\t' << xi(0) << endl;
    //cout << " ycoord = " << target[1] << '\t' << xi(1) << endl;
    //cout << " zcoord = " << target[2] << '\t' << xi(2) << endl;

    param[0] = xi(0);
    param[1] = xi(1);
    param[2] = xi(2);

    return 0;
}






int  pointInverseTetra10node(double* xNode, double* yNode, double* zNode, double* target, double* param)
{
    MatrixXdRM  J(3,3), Jinv(3,3);
    VectorXd  xi(3), f(3);

    double  fnorm;
    vector<double>  N(10), dN_du1(10), dN_du2(10), dN_du3(10);
    int ii, iter;

    xi.setZero();

    xi(0) = param[0];  xi(1) = param[1];  xi(2) = param[2];
    for(iter=0; iter<10; iter++)
    {
      BernsteinBasisFunsTetra(2, xi(0), xi(1), xi(2), &N[0], &dN_du1[0], &dN_du2[0], &dN_du3[0]);

      f.setZero();
      J.setZero();
      for(ii=0; ii<10; ii++)
      {
        f(0) += xNode[ii]*N[ii];
        f(1) += yNode[ii]*N[ii];
        f(2) += zNode[ii]*N[ii];

        J(0,0) +=  xNode[ii]*dN_du1[ii] ;
        J(0,1) +=  xNode[ii]*dN_du2[ii] ;
        J(0,2) +=  xNode[ii]*dN_du3[ii] ;
        
        J(1,0) +=  yNode[ii]*dN_du1[ii] ;
        J(1,1) +=  yNode[ii]*dN_du2[ii] ;
        J(1,2) +=  yNode[ii]*dN_du3[ii] ;

        J(2,0) +=  zNode[ii]*dN_du1[ii] ;
        J(2,1) +=  zNode[ii]*dN_du2[ii] ;
        J(2,2) +=  zNode[ii]*dN_du3[ii] ;
      }

      f(0) -= target[0];
      f(1) -= target[1];
      f(2) -= target[2];

      fnorm = f.norm();

      //cout << iter << '\t' << fnorm << '\t' << xi(0) << '\t' << xi(1) << endl;

      if( fnorm < 1.0e-8 )
      {
        break;
      }

      Jinv = J.inverse();

      xi -= Jinv*f;
    }

    //cout << " xcoord = " << target[0] << '\t' << xi(0) << endl;
    //cout << " ycoord = " << target[1] << '\t' << xi(1) << endl;
    //cout << " zcoord = " << target[2] << '\t' << xi(2) << endl;

    param[0] = xi(0);
    param[1] = xi(1);
    param[2] = xi(2);

    return 0;
}



