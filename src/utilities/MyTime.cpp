
#include "MyTime.h"
#include <iostream>
#include "util.h"


using namespace std;


void MyTime::set(double dt_, double dtMin_, double dtMax_)
{
    dt    = dt_;
    dtMin = dtMin_;
    dtMax = dtMax_;

    stack.push_back(dt);

    dtPrev2 = dt;
    dtPrev  = dt;

    cur  = 0.0;

    return;
}



void MyTime::update()
{
    prev2 = prev;
    prev  = cur;

    cur  += dt;

    return;
}



void MyTime::cut()
{
  if(stack.empty())
  {
      throw runtime_error("Time step stack is empty in MyTime::cut()");
  }

  cur -= dt;

  dtPrev2 = dtPrev;
  dtPrev  = dt;

  dt *= 0.5;

  if(dtMin > 0.0 && dt < dtMin)
  {
      throw runtime_error("Time step size is less than dtMin in MyTime::cut(): dt=" + to_string(dt) + " dtMin=" + to_string(dtMin));
  }
  if(stack[0] > 0.0 && dt < stack[0]*0.01)
  {
      throw runtime_error("Time step size is less than 1% of initial dt in MyTime::cut(): dt=" + to_string(dt) + " initial=" + to_string(stack[0]));
  }

  stack.push_back(dt);

  return;
}



void MyTime::stck()
{ 
  //cout << "time step stack" << endl;
  //printVector(stack);

  int m = stack.size();

  if(m == 0)
  {
    throw runtime_error("Time step stack is empty in MyTime::stck()");
  }

  dtPrev2 = dtPrev;
  dtPrev  = dt;

  if(m == 1)
  {
    dt = stack[0];
    return;
  }

  dt = stack[m-1];
  stack.pop_back();

  return; 
}



void MyTime::reset()
{
  dtPrev = -1.0;
  dt     = -1.0;
  dtMin  = -1.0;
  dtMax  = -1.0;
  cur    =  0.0;
  prev   = -1.0;
  prev2  = -2.0;
  write  =  1.0e9;
  dtOK   = false;
  stack.clear();

  return; 
}



