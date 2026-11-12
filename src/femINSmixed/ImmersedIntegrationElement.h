#ifndef incl_ImmersedIntegrationElement_h
#define incl_ImmersedIntegrationElement_h


#include "util.h"
//#include "ElementBase.h"
#include "SolutionDataSolid.h"
#include "GeomDataLagrange.h"
#include "myMesh.h"

using namespace std;
using namespace Eigen;




class ImmersedIntegrationElement
{
    private:

        static  int  itemcount;

        int ndim, npElem, id, nGP;

        bool  IS_ACTIVE;

    public:

        vector<int>  nodeNums, forAssyVec, elemNums;
        vector<double>  gausspoints1, gausspoints2, gaussweights;

        myPoint coords, param;

        VectorXd  Flocal, Flocal2;

        MatrixXdRM  Khorz, Kvert;

        //vector<ElementBase*>  elems;

        SolutionDataSolid  *SolnData;
        //myMesh             *meshImmersedSolid;
        //myMesh             *meshBackgroundGrid;

        shared_ptr<myMesh>  meshImmersedSolid, meshBackgroundGrid;


        ImmersedIntegrationElement();

        ~ImmersedIntegrationElement();

        int getID()
        {  return id; }

        static int  getCount()
        { return itemcount; }

        void setDimension(int dd)
        {  ndim = dd; return;  }

        int getDimension()
        {  return ndim;  }

        bool isActive()
        {  return (IS_ACTIVE == true);  }

        void deactivate()
        {  IS_ACTIVE = false;  return ;  }

        void activate()
        {  IS_ACTIVE = true;  return ;  }

        void  printSelf();

        void  findElements();

        void  initialiseDOFvalues();

        void  resetMatrixAndVector();
        
        void  computePointAtGP(int ind, myPoint& pt);

        void  integrateForceAndMoment(VectorXd& vectemp, myPoint& centLoc);

        void  integrateForceFlexible(int ind1, int ind2, VectorXd& vectemp);

        void  computeKhorzKvertRigid(MatrixXdRM& tempMat, MatrixXdRM& tempMat2);

        void  computeKhorzKvertFlexible(int ind1, int ind2, MatrixXdRM& tempMat, MatrixXdRM& tempMat2);

        void  calcStiffnessAndResidual(int ind1=0, int ind2=0, double inp1=0.0, double inp2=0.0);

        void  assembleElementMatrix(int, SparseMatrixXd&);

        void  assembleElementVector(int ind, bool flag, double* rhs);

        void  assembleMatrixAndVector(int, SparseMatrixXd&, double*);

        void  prepareElemData();

        void  getDataFromGlobalSolutionVector(bool flag);

        void  reset();

        void  computeVelocity(const VectorXd& NN, myPoint&  velSpec);

        void  computeVelocityCur(const VectorXd& NN, myPoint&  velSpec);

        void  computeAcceleration(const VectorXd& NN, myPoint&  velSpec);

        void  computeAccelerationCur(const VectorXd& NN, myPoint&  velSpec);
};






#endif


