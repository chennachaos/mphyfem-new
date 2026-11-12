
#ifndef incl_FsiParameters_h
#define incl_FsiParameters_h


#include  <string>


class FsiParameters
{
  public:

    int  STAGGERED_SCHEME_TYPE, stepsMax, outputFreq, iterationsMin, iterationsMax;
    double  beta, timeFinal, dt, conv_tol;


    FsiParameters();

    ~FsiParameters();

    void readInput(std::string& fname);
};



#endif

