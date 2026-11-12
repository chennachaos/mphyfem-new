
#ifndef incl_femINSmixedCoupledScheme_CLASS_h
#define incl_femINSmixedCoupledScheme_CLASS_h
#define EIGEN_SUPERLU_SUPPORT

#include <string.h>
#include <vector>
#include <fstream>
#include "femINSmixedBase.h"

#include <Eigen/SuperLUSupport>
#include <Eigen/SparseExtra>


using std::vector;
using std::cout;
using std::string;
using std::ofstream;



class femINSmixedCoupledScheme  : public  femINSmixedBase
{
    //private:

    public:

        unique_ptr<SolverPetsc>  solverPetsc;


    public:

        femINSmixedCoupledScheme();

        ~femINSmixedCoupledScheme();

        virtual  int  setSolver();

        virtual  int  solve();

        virtual  int  solveStep();

        int  updateIterStep();

        int  saveSolution();

        int  reset();

        int  setSolverDataForFullyImplicit();

        int  calcStiffnessAndResidual();

        int  calcStiffnessAndResidualLinearised2D();

        int  calcStiffnessAndResidualLinearised3D();

        virtual  int  deallocatePetscObjects();

};






#endif






