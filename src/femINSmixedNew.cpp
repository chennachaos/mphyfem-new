/*
! Program for 2D explicit finite element analysis of incompressible Navier-Stokes
!
!
! Author: Dr. Chennakesava Kadapa
! Date  : 17-May-2018
! Place : Swansea, UK
!
!
*/


#include "headersVTK.h"
#include "headersBasic.h"
#include "headersEigen.h"
#include "femINSmixedCoupledScheme.h"
#include "femINSmixedProjectionScheme.h"
#include "femINSmixedSemiImplicitScheme.h"
#include <unistd.h>
#include "Global.h"


using namespace std;



int main(int argc, char* argv[])
{
    string  petscfname     = "./inputs/petsc_options.dat";

    ifstream  petscfile(petscfname);

    if(petscfile.fail())
    {
       cout << "\n\n ERROR: Could not open the petsc_options.dat file \n\n" << endl;
       exit(1);
    }
    petscfile.close();

    //Set default config file name
    string  configfname    = "./inputs/config.yaml";

    ifstream  configfile(configfname);

    if(configfile.fail())
    {
        cout << "\n\n ERROR: Could not open the config file \n\n" << endl;
        exit(1);
    }
    configfile.close();


    PetscInitialize(NULL, NULL, petscfname.c_str(), NULL);
    PetscMemorySetGetMaximumUsage();


    PetscPrintf(MPI_COMM_WORLD, "\n    Working directory       = %s \n ", get_current_dir_name());
    //PetscPrintf(MPI_COMM_WORLD, "\n    Input mesh file         = %s \n ", meshfile.c_str());
    //PetscPrintf(MPI_COMM_WORLD, "\n    Configuration file      = %s \n ", configfile.c_str());
    //PetscPrintf(MPI_COMM_WORLD, "\n    PETSc options file      = %s \n ", petscfile.c_str());


    //femINSmixedCoupledScheme  cfdfem;
    femINSmixedProjectionScheme  cfdfem;

    cfdfem.readConfiguration(configfname);

    cfdfem.prepareInputData();

    cfdfem.setSolver();

    cfdfem.solve();

    MPI_Barrier(MPI_COMM_WORLD);

    cfdfem.printComputerTimes();
    MPI_Barrier(MPI_COMM_WORLD);


    PetscPrintf(MPI_COMM_WORLD, "\n\n\n Program is successful \n\n\n ");

    // this needs to done explicitly. Otherwise all the allocated PETSc objects will not be destroyed.
    cfdfem.deallocatePetscObjects();
    MPI_Barrier(MPI_COMM_WORLD);

    PetscFinalize();

    return 0;
}










