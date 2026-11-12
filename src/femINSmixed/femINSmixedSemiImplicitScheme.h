
#ifndef incl_femINSmixedSemiImplicitScheme_CLASS_h
#define incl_femINSmixedSemiImplicitScheme_CLASS_h
#define EIGEN_SUPERLU_SUPPORT

#include <string.h>
#include <vector>
#include <fstream>
#include "femINSmixedBase.h"
#include <Eigen/SuperLUSupport>
#include <Eigen/SparseExtra>


class femINSmixedSemiImplicitScheme  :  public  femINSmixedBase
{
    //private:

    public:

        unique_ptr<SolverEigen>  solverEigen;

        SparseMatrixXd  matK, matMuuInv, matKup, matKpu, matSchur;

        //SimplicialLLT<SparseMatrix<double> > solverSchur;
        //SimplicialLDLT<SparseMatrix<double> > solverSchur;
        SuperLU<SparseMatrixXd > solverSchur;
        //ConjugateGradient<SparseMatrixXd, Lower|Upper >   solverSchur;
        //ConjugateGradient<SparseMatrixXd, Lower|Upper, IncompleteLUT<double>  >   solverSchur;
        //BiCGSTAB<SparseMatrixXd> solverSchur;
        //BiCGSTAB<SparseMatrixXd, IncompleteLUT<double> > solverSchur;

        SuperLU<SparseMatrixXd > solver;

    public:

        femINSmixedSemiImplicitScheme();

        ~femINSmixedSemiImplicitScheme();

        virtual  int  setSolver();

        virtual  int  solve();

        virtual  int  solveStep();

        int  calcMassMatrixForExplicitDynamics();

        int  setSolverDataForSemiImplicit();

        int  updateMatricesSemiImplicit();

        int  solveSchurComplementProblem();

        int  calcResidualForSemiImplicitScheme();

        int  factoriseSolveAndUpdate();

        virtual  int  deallocatePetscObjects();

};






#endif






