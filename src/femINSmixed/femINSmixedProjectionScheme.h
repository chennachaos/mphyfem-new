
#ifndef incl_femINSmixedProjectionScheme_CLASS_h
#define incl_femINSmixedProjectionScheme_CLASS_h
#define EIGEN_SUPERLU_SUPPORT

#include <string.h>
#include <vector>
#include <fstream>
#include "femINSmixedBase.h"

#include <Eigen/SuperLUSupport>
#include <Eigen/SparseExtra>




class femINSmixedProjectionScheme  :  public  femINSmixedBase
{
    //private:

    public:

        unique_ptr<SolverPetsc>  solverPetscProjSchemeStep1, solverPetscProjSchemeStep2, solverPetscProjSchemeStep3, solverPetscProjSchemeStep4;

    public:

        femINSmixedProjectionScheme();

        ~femINSmixedProjectionScheme();

        virtual  int  setSolver();

        virtual  int  solve();

        virtual  int  solveStep();

        int  saveSolution();

        int  setSolverDataForProjectionScheme();

        int  solveProjectionSchemeStep1();
        int  solveProjectionSchemeStep2();
        int  solveProjectionSchemeStep3();
        int  solveProjectionSchemeStep4();

        virtual  int  deallocatePetscObjects();

};






#endif






