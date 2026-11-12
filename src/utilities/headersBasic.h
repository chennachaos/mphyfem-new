
#ifndef incl_headersBasic_h
#define incl_headersBasic_h


#include <iostream>
#include <limits.h>
#include <float.h>
#include <vector>
#include <assert.h>
#include <math.h>
#include <cmath>
#include <stdio.h>
#include <set>
#include <fstream>
#include <string.h>
#include <iomanip>
#include <stdlib.h>
#include <algorithm>
#include <memory>
#include <stdexcept>

#include <numeric>
#include <iterator>
#include <functional>

using std::vector;



typedef  vector<int>  vecIntSTL;
typedef  vector<float>  vecFltSTL;
typedef  vector<double>  vecDblSTL;


enum  PhysicsType  {PHYSICS_TYPE_FLUID=0, PHYSICS_TYPE_SOLID=1};

enum  SolverLibrary  {SOLVER_LIB_EIGEN=0, SOLVER_LIB_EIGEN_PARDISO=1, SOLVER_LIB_PETSC=2, SOLVER_LIB_PETSC_PARDISO=3};

enum  SolverType  {SOLVER_TYPE_NEWTONRAPHSON=0, SOLVER_TYPE_ARCLENGTH=1, SOLVER_TYPE_DEFLATION=2};

enum  FemModelBehaviour  {PSTRESS=1, PSTRAIN=2, AXISYM=3};

enum MeshConfiguration
{
  CONFIG_ORIGINAL=0, CONFIG_DEFORMED=1
};


namespace my_numbers
{
  static  int invalid_dof_index = -1;
  
  static  int invalid_subdomain_id = -1;
}


enum ElementShape
{
  ELEM_SHAPE_TRIA    = 1,
  ELEM_SHAPE_QUAD    = 2,
  ELEM_SHAPE_TETRA   = 4,
  ELEM_SHAPE_PYRAMID = 5,
  ELEM_SHAPE_WEDGE   = 6,
  ELEM_SHAPE_HEXA    = 8,
  ELEM_TRIA_P2bP1dc  = 21,
  ELEM_SHAPE_TRIA_BERNSTEIN    = 101,
  ELEM_SHAPE_QUAD_BERNSTEIN    = 102,
  ELEM_SHAPE_TETRA_BERNSTEIN   = 103,
  ELEM_SHAPE_PYRAMID_BERNSTEIN = 104,
  ELEM_SHAPE_WEDGE_BERNSTEIN   = 105,
  ELEM_SHAPE_HEXA_BERNSTEIN    = 106,
  ELEM_SHAPE_UNDEFINED         = -1
};


inline ElementShape  getElementShape2D(int npElem)
{
    ElementShape  elShape;

    if( (npElem == 3) || (npElem == 6) || (npElem == 7) || (npElem == 10) || (npElem == 11) )
    {
        elShape = ELEM_SHAPE_TRIA;
    }
    else if( (npElem == 4) || (npElem == 9) || (npElem == 16) )
    {
        elShape = ELEM_SHAPE_QUAD;
    }
    else
    {
        std::cerr << " Element shape is undefined for npElem =" << npElem << std::endl;
        elShape = ELEM_SHAPE_UNDEFINED;
        exit(-2);
    }

    return  elShape;
}



inline ElementShape  getElementShape3D(int npElem)
{
    ElementShape  elShape;

    if( (npElem == 4) || (npElem == 10) || (npElem == 11) || (npElem == 13) || (npElem == 20) )
    {
        elShape = ELEM_SHAPE_TETRA;
    }
    else if( (npElem == 8) || (npElem == 27) || (npElem == 64) )
    {
        elShape = ELEM_SHAPE_HEXA;
    }
    else
    {
        std::cerr << " Element shape is undefined for npElem =" << npElem << std::endl;
        elShape = ELEM_SHAPE_UNDEFINED;
        exit(-2);
    }

    return  elShape;
}






#endif


