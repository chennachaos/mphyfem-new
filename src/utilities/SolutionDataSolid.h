
#ifndef incl_SolutionDataSolid_h
#define incl_SolutionDataSolid_h

#include "headersBasic.h"
#include "headersEigen.h"
#include "TimeIntegrationSchemeData.h"

using namespace std;

class  SolutionDataSolid
{
  private:
    int  size1, size2, size3, size4, size5;

  public:

    TimeIntegrationSchemeData  tisdata;

    bool firstIter, TRULY_INCOMPRESSIBLE;
    int  timeStepCount;

    VectorXd  disp, dispPrev, dispCur, dispDot, dispDotPrev, dispDotCur, dispIncr, dispExtrap;
    VectorXd  velo, veloPrev, veloCur, veloIncr;
    VectorXd  acce, accePrev, acceCur, acceIncr;
    VectorXd  mpot, mpotPrev, mpotCur, mpotIncr;
    VectorXd  dispInit, veloInit, acceInit, dispDotInit, mpotInit;
    VectorXd  dispApplied, mpotApplied;
    VectorXd  dispPrev2, veloPrev2, accePrev2, mpotPrev2, dispPrev3;
    VectorXd  pres, presPrev, presPrev2, presCur, presIncr, presInit, presApplied;

    VectorXd  rhsVec, force, forcePrev, reac;


    SolutionDataSolid();

    ~SolutionDataSolid(){}

    void  setTimeIncrementScheme(string& ttt);

    string  getTimeIncrementScheme()
    {
      return  tisdata.scheme_type;
    }

    double  getSpectralRadius()
    {
      return  tisdata.rho_inf;
    }

    void  setSpectralRadius(double ttt);

    void  initialise(int size1=0, int size2=0, int size3=0, int size4=0);

    void  setTimeParameters();

    void  predictSolution();

    void  updateIterStep();

    void  reset();

    void  saveSolution();
};





#endif


