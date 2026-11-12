/*
! Program for solid mechanics using FEM
!
!
! Author: Dr. Chennakesava Kadapa
! Date  : 30-March-2023
! Place : Edinburgh, UK
!
!
*/


#include "headersVTK.h"
#include "headersBasic.h"
#include "headersEigen.h"
#include "femStructures.h"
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
    //PetscPrintf(MPI_COMM_WORLD, "\n    Configuration file      = %s \n ", configfname.c_str());
    //PetscPrintf(MPI_COMM_WORLD, "\n    PETSc options file      = %s \n ", petscfname.c_str());


    femStructures  solidfem;

    //solidfem.readInputGMSH(meshfile);    
    //PetscPrintf(MPI_COMM_WORLD, "\n    Reading configuration file  \n ");
    solidfem.readConfiguration(configfname);

    solidfem.prepareInputData();

    //solidfem.setInitialConditions();
    //solidfem.postProcess();

    double timerStart, timerEnd;

    timerStart = MPI_Wtime();

    solidfem.setSolver();

    timerEnd = MPI_Wtime();

    PetscPrintf(MPI_COMM_WORLD, "\n\n Elapsed time = %f seconds \n\n", timerEnd - timerStart );

    solidfem.solve();
    MPI_Barrier(MPI_COMM_WORLD);

    //solidfem.computeErrors(0);
    //MPI_Barrier(MPI_COMM_WORLD);

    solidfem.printComputerTimes();
    MPI_Barrier(MPI_COMM_WORLD);

    PetscPrintf(MPI_COMM_WORLD, "\n\n\n Program is successful \n\n\n ");

    // this needs to done explicitly. Otherwise all the allocated PETSc objects will not be destroyed.
    solidfem.deallocatePetscObjects();
    MPI_Barrier(MPI_COMM_WORLD);

    PetscFinalize();

    return 0;
}
