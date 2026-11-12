#ifndef incl_myMathFunction_h
#define incl_myMathFunction_h


//https://github.com/ArashPartow/exprtk/tree/master
//https://www.partow.net/programming/exprtk/index.html
#include "exprtk.hpp"

#include <vector>
#include <iostream>

using namespace std;



class myMathFunction
{
  public:

    //member variables
    double  x, y, z, t;

    exprtk::expression<double>   expression;

    string          expr;

    //member functions

    myMathFunction();

    ~myMathFunction();

    myMathFunction(const string& expr_);

    // Compiled expressions bind variables by address; copies must recompile.
    myMathFunction(const myMathFunction& other);
    myMathFunction& operator=(const myMathFunction& other);

    void initialise(const string& expr_);

    double getValue(const double x_=0, const double y_=0, const double z_=0, const double t_=0);

    string  getExpression()
    { return expr; }
};

#endif

