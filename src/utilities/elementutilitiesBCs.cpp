
#include "util.h"
#include <vector>

using namespace std;




int  applyDirichletBCs(vector<int>& globalDOFnums, vector<int>& forAssyVec, VectorXd& solnApplied, MatrixXdRM& Klocal, VectorXd& Flocal)
{
  // add contributions to the rhs vector
  // from nodes with specified displacement BCs

  int ii, jj, nsize = forAssyVec.size();
  double fact=0.0;

  for(ii=0; ii<nsize; ii++)
  {
    if( forAssyVec[ii] == -1) // this DOF has a prescibed value
    {
      fact = solnApplied[globalDOFnums[ii]];

      if( abs(fact) > 1.0e-12 ) // no need to carryout the loop if the specified value is zero
      {
        for(jj=0; jj<nsize; jj++)
        {
          if( forAssyVec[jj] != -1)
          {
            Flocal(jj) -= Klocal(jj, ii) * fact;
          }
        }
      }
    }
  }

  return 0;
}






int  applyDirichletBCs2field(MatrixXdRM& K11, MatrixXdRM& K12, MatrixXdRM& K21, MatrixXdRM& K22, VectorXd& Flocal1, VectorXd& Flocal2, vector<int>& forAssyVar1, vector<int>& dofnumsVar1, VectorXd& solnAppliedVar1, vector<int>& forAssyVar2, vector<int>& dofnumsVar2, VectorXd& solnAppliedVar2)
{
  // add contributions to the rhs vector
  // from nodes with specified displacement BCs
/*
  int aa, bb, ii, jj, size1 = forAssyVar1.size(), size2 = forAssyVar2.size();
  double fact=0.0;

  //printVector(globalDOFnums);

    // applied displacement dof for the solid
    for(ii=0; ii<size1; ii++)
    {
      aa = forAssyVar1[ii];
      if(aa == -1) // this DOF has a prescibed value
      {
        fact = var1Applied[globalDOFnums[ii]];

        for(jj=0; jj<size1; jj++)
        {
          if( forAssyVar1[jj] != -1 )
          {
            Flocal1(jj) -= K11(jj, ii) * fact;
          }
        }

        for(jj=0; jj<size2; jj++)
        {
          if( forAssyVar2[jj] != -1 )
          {
            Flocal2(jj) -= K21(jj, ii) * fact;
          }
        }
      }
    }

    // applied pressure
    for(ii=0; ii<size2; ii++)
    {
      aa = forAssyVar2[ii];
      if(aa == -1) // this DOF has a prescribed value
      {
        fact = var2Applied[nodeNums[ii]];

        //cout <<  ii <<  '\t' <<  fact <<  endl;

        for(jj=0; jj<size1; jj++)
        {
          if( forAssyVar1[jj] != -1 )
          {
            Flocal1(jj) -= K12(jj, ii) * fact;
          }
        }

        for(jj=0; jj<size2; jj++)
        {
          if( forAssyVar2[jj] != -1 )
          {
            Flocal2(jj) -= K22(jj, ii) * fact;
          }
        }
      }
    }
*/
    return 0;
}






