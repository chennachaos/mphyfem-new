
#include <iostream>

#include "TimeFunction.h"
#include "MyTime.h"
#include <assert.h>
#include <cmath>

extern MyTime myTime;


TimeFunction::TimeFunction()
{
  id = -1;
  tol = 1.e-12;
}



TimeFunction::~TimeFunction()
{
}


void  TimeFunction::addTimeBlock(const std::vector<double> & params)
{
    if(params.size() < 10)
    {
      throw std::invalid_argument("Invalid number of parameters in TimeFunction::addTimeBlock");
    }

    t0.push_back(params[0]);
    tf.push_back(params[1]);

    /*
    int size = params.size()-2;
    std::vector<double>  doublelist(size);

    for(int ii=0; ii<size; ++ii)
        doublelist[ii] = params[ii+2];
    coeffs.push_back(doublelist);
    */
    coeffs.emplace_back(params.begin() + 2, params.end());

    return;
}



void TimeFunction::update()
{
  double t = myTime.cur, tmt0;

  factor = 0.;
  for(int ii=0; ii<coeffs.size(); ++ii)
  {
      //if( (t < t0[ii]-tol)  || (t > tf[ii]+tol) )
      if( (t < t0[ii])  || (t >= tf[ii]) )
        continue;

      const auto& p = coeffs[ii];

      tmt0 = t-t0[ii];

      factor += ( p[0] + p[1]*tmt0 + p[2]*sin(p[3]*tmt0+p[4]) + p[5]*cos(p[6]*tmt0+p[7]) );

      break;
  }

  return;
}



void TimeFunction::printSelf()
{
  for(int i=0; i<coeffs.size(); i++)
  {
    std::cout << id << '\t' <<  t0[i] << '\t' << tf[i] << '\t'
    << coeffs[i][0] << '\t' << coeffs[i][1] << '\t' << coeffs[i][2] << '\t' << coeffs[i][3]
    << coeffs[i][4] << '\t' << coeffs[i][5] << '\t' << coeffs[i][6] << '\t' << coeffs[i][7] << std::endl;
  }
  std::cout << "\n\n\n" << std::endl;

  return;
}




double TimeFunction::evalFirstDerivative(double tcur)
{
    return 0.0;
}




double TimeFunction::evalSecondDerivative(double tcur)
{
    return 0.0;
}




