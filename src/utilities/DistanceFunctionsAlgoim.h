
#ifndef incl_DistanceFunctionsAlgoim_h
#define incl_DistanceFunctionsAlgoim_h


#include "headersBasic.h"
#include "quadrature_general.hpp"


using namespace Eigen;
using namespace std;

typedef Vector2d point2d;
typedef Vector3d point3d;
typedef Vector3d myPoint;




class DistanceFunctionAlgoim
{
    public:
      double  fact=1.0;

    template<typename T>
    T  operator() (const algoim::uvector<T,2>& x);

    template<typename T>
    algoim::uvector<T,2> grad(const algoim::uvector<T,2>& x);
};



//template<int N>
class Ellipsoid2D : public DistanceFunctionAlgoim
{
    double  x0=0.0, y0=0.0, z0=0.0, rX=0.5, rY=0.5, rZ=0.5;

    template<typename T>
    T  operator() (const algoim::uvector<T,2>& x) const
    {
        return fact*( (x(0)-x0)*(x(0)-x0)/rX/rX + (x(1)-y0)*(x(1)-y0)/rY/rY - 1.0);
    }

    template<typename T>
    algoim::uvector<T,2> grad(const algoim::uvector<T,2>& x) const
    {
        return algoim::uvector<T,2>(fact*2.0*(x(0)-x0)/rX/rX, fact*2.0*(x(1)-y0)/rY/rY );
    }
};




class Schwarz22 : public DistanceFunctionAlgoim
{
    double  k=4.0;

    template<typename T>
    T  operator() (const algoim::uvector<T,2>& x) const
    {
        return fact*(cos(k*x(0))*sin(k*x(0))+sin(k*x(0))+cos(k*x(1)));
    }

    template<typename T>
    algoim::uvector<T,2> grad(const algoim::uvector<T,2>& x) const
    {
        return algoim::uvector<T,2>( fact*(-k*sin(k*x(0))*sin(k*x(0))+cos(k*x(0))*k*cos(k*x(0))+k*cos(k*x(0)) ), fact*(-k*sin(k*x(1)))  );
    }
};




/*
struct Ellipsoid3D : public DistanceFunction<3>
{
    double  x0=0.0, y0=0.0, z0=0.0, rX=0.5, rY=0.5, rZ=0.5, fact=1.0;

    template<typename T>
    T  operator() (const algoim::uvector<T,3>& x) const
    {
       return fact*( (x(0)-x0)*(x(0)-x0)/rX/rX + (x(1)-y0)*(x(1)-y0)/rY/rY + (x(2)-z0)*(x(2)-z0)/rZ/rZ - 1.0);
    }

    template<typename T>
    algoim::uvector<T,3> grad(const algoim::uvector<T,3>& x) const
    {
       return algoim::uvector<T,3>(fact*2.0*(x(0)-x0)/rX/rX, fact*2.0*(x(1)-y0)/rY/rY, fact*2.0*(x(2)-z0)/rZ/rZ );
    }
};
*/



//
template<int N>
struct Ellipsoid
{
    double  x0=0.0, y0=0.0, z0=0.0, rX=0.5, rY=0.5, rZ=0.5, fact=1.0;

    template<typename T>
    T  operator() (const algoim::uvector<T,N>& x) const
    {
        if constexpr (N == 2)
            return fact*( (x(0)-x0)*(x(0)-x0)/rX/rX + (x(1)-y0)*(x(1)-y0)/rY/rY - 1.0);
        else
            return fact*( (x(0)-x0)*(x(0)-x0)/rX/rX + (x(1)-y0)*(x(1)-y0)/rY/rY + (x(2)-z0)*(x(2)-z0)/rZ/rZ - 1.0);
    }

    template<typename T>
    algoim::uvector<T,N> grad(const algoim::uvector<T,N>& x) const
    {
        if constexpr (N == 2)
            return algoim::uvector<T,N>(fact*2.0*(x(0)-x0)/rX/rX, fact*2.0*(x(1)-y0)/rY/rY );
        else
            return algoim::uvector<T,N>(fact*2.0*(x(0)-x0)/rX/rX, fact*2.0*(x(1)-y0)/rY/rY, fact*2.0*(x(2)-z0)/rZ/rZ );
    }
};
//





template<int N>
struct Schwarz2
{
    double  k=4.0, fact=1.0;

    template<typename T>
    T  operator() (const algoim::uvector<T,N>& x) const
    {
        if constexpr (N == 2)
            return fact*(cos(k*x(0))*sin(k*x(0))+sin(k*x(0))+cos(k*x(1)));
        else
            return fact*(cos(k*x(0))*sin(k*x(0))+sin(k*x(0))+cos(k*x(1)));
    }

    template<typename T>
    algoim::uvector<T,N> grad(const algoim::uvector<T,N>& x) const
    {
        if constexpr (N == 2)
            return algoim::uvector<T,N>( fact*(-k*sin(k*x(0))*sin(k*x(0))+cos(k*x(0))*k*cos(k*x(0))+k*cos(k*x(0)) ), fact*(-k*sin(k*x(1)))  );
        else
            return algoim::uvector<T,N>( fact*(-k*sin(k*x(0))*sin(k*x(0))+cos(k*x(0))*k*cos(k*x(0))+k*cos(k*x(0)) ), fact*(-k*sin(k*x(1)))  );
    }
};



/*

template<int N>
struct Schwarz2
{
    double  k=4.0;

    template<typename T>
    T  operator() (const algoim::uvector<T,N>& x) const
    {
        if constexpr (N == 2)
            return (cos(k*x(0))*sin(k*x(0))+sin(k*x(0))+cos(k*x(1)));
        else
            return (cos(k*x(0))*sin(k*x(0))+sin(k*x(0))+cos(k*x(1)));
    }

    template<typename T>
    algoim::uvector<T,N> grad(const algoim::uvector<T,N>& x) const
    {
        if constexpr (N == 2)
            return algoim::uvector<T,N>( -k*sin(k*x(0))*sin(k*x(0))+cos(k*x(0))*k*cos(k*x(0))+k*cos(k*x(0)) , -k*sin(k*x(1))  );
        else
            return algoim::uvector<T,N>( -k*sin(k*x(0))*sin(k*x(0))+cos(k*x(0))*k*cos(k*x(0))+k*cos(k*x(0)) , -k*sin(k*x(1))  );
    }
};
*/


#endif
