
#ifndef incl_element_routines_h
#define incl_element_routines_h

#include <string>
#include <vector>
#include "util.h"
#include "TimeIntegrationSchemeData.h"


using namespace std;




int calculate_stiffness_residual_beam_2D_2noded(const vector<double>& elem_props,
                                                const vector<int>& nodeNums,
                                                const vector<myPoint>& node_coords,
                                                const TimeIntegrationSchemeData& tisdata,
                                                const VectorXd& disp,
                                                const VectorXd& dispCur,
                                                const VectorXd& velo,
                                                const VectorXd& veloCur,
                                                const VectorXd& acce,
                                                const VectorXd& acceCur,
                                                MatrixXdRM& Klocal,
                                                VectorXd& Flocal);



int calculate_residual_beam_2D_2noded(const vector<double>& elem_props,
                                      const vector<int>& nodeNums,
                                      const vector<myPoint>& node_coords,
                                      const TimeIntegrationSchemeData& tisdata,
                                      const VectorXd& dispPrev,
                                      const VectorXd& veloPrev,
                                      const VectorXd& accePrev,
                                      VectorXd& Flocal);


int calculate_massmatrix_beam_2D_2noded(const vector<double>& elem_props,
                                        const vector<int>& nodeNums,
                                        const vector<myPoint>& node_coords,
                                        const bool lumped_flag,
                                        MatrixXdRM& Mlocal);


#endif






