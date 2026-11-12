
#include "TimeIntegrationSchemeData.h"
#include <iostream>
#include "util.h"


using namespace std;

TimeIntegrationSchemeData::TimeIntegrationSchemeData()
{

}



int  TimeIntegrationSchemeData::setPhysicsType(const std::string& physics_)
{
  cout << "physics_ = " << physics_ << endl;
  if( (physics_ != "solid") && (physics_ != "fluid") )
  {
      throw runtime_error("Unsupported physics type in TimeIntegrationSchemeData::setPhysicsType...");
      return -1;
  }

  physics = physics_;

  return 0;
}



int  TimeIntegrationSchemeData::setTimeParameters(double dt)
{
  if(physics == "solid")
    setTimeParametersSolid(dt);
  else if(physics == "fluid")
    setTimeParametersFluid(dt);
  else
  {
      throw runtime_error("Unsupported physics type in TimeIntegrationSchemeData::setTimeParameters...");
  }


  return 0;
}




int TimeIntegrationSchemeData::setTimeParametersFluid(double dt)
{
  switch(convert2TISFLUID(scheme_type))
  {
      case  TISFLUID::STEADY: // quasi static

            alpha_f = 1.0;
            alpha_m = 1.0;
            gamma   = 1.0;

       break;

      case  TISFLUID::Midpoint: // generalised midpoint rule

            alpha_f = 1.0/(1.0 + rho_inf);
            alpha_m = 1.0;
            gamma   = 1.0;

            coeffs[5]  = alpha_f*dt; //af*dt
            coeffs[6]  = alpha_m/gamma;
            coeffs[7]  = 1.0-alpha_m/gamma;
            coeffs[8]  = 1.0/dt;

            coeffs[9]  = 1.0/dt;  // v_{n+1}
            coeffs[10] = -coeffs[9];  // v_n
            coeffs[11] = 0.0;     // v_{n-1}
            coeffs[12] = 0.0;     // v_{n-2}
            coeffs[15] = 0.0;     // a_n

        break;

      case  TISFLUID::Galpha: // generalised alpha-method

            alpha_f = 1.0/(1.0 + rho_inf);
            alpha_m = 0.5*(3.0 - rho_inf)/(1.0 + rho_inf);
            gamma = 0.5 + alpha_m - alpha_f;

            coeffs[5]  = alpha_f*dt;
            coeffs[6]  = alpha_m/gamma;
            coeffs[7]  = 1.0-alpha_m/gamma;
            coeffs[8]  = alpha_m/gamma/dt;

            coeffs[9]  = 1.0/gamma/dt;     // v_{n+1}
            coeffs[10] = -coeffs[9];          // v_n
            coeffs[11] = 0.0;             // v_{n-1}
            coeffs[12] = 0.0;             // v_{n-2}
            coeffs[15] = 1.0 - 1.0/gamma;  // a_n

         break;

         case  TISFLUID::GalphaExpl: // generalised alpha-method - explicit version

         alpha_f = 0.0;
         alpha_m = 1.0;
         gamma   = 0.5 + alpha_m - alpha_f;

         coeffs[5]  = alpha_f*dt;
         coeffs[6]  = alpha_m/gamma;
         coeffs[7]  = 1.0-alpha_m/gamma;
         coeffs[8]  = alpha_m/gamma/dt;

         coeffs[9]  = 1.0/gamma/dt;     // v_{n+1}
         coeffs[10] = -coeffs[9];          // v_n
         coeffs[11] = 0.0;             // v_{n-1}
         coeffs[12] = 0.0;             // v_{n-2}
         coeffs[15] = 1.0 - 1.0/gamma;  // a_n

      break;

      case  TISFLUID::BDF1: // Backward Euler or BDF1

            alpha_f = 1.0;
            alpha_m = 1.0;
            gamma   = 1.0;

            coeffs[5]  = dt;
            coeffs[6]  = 1.0;
            coeffs[7]  = 0.0;
            coeffs[8]  = 1.0/dt;

            coeffs[9]  =  1.0/dt;    // v_{n+1}
            coeffs[10] = -1.0/dt;    // v_n
            coeffs[11] =  0.0;       // v_{n-1}
            coeffs[12] =  0.0;       // v_{n-2}
            coeffs[13] =  0.0;       // v_{n-3}
            coeffs[15] =  0.0;       // a_n

         break;

      case  TISFLUID::BDF2: // BDF2

            alpha_f = 1.0;
            alpha_m = 1.0;
            gamma   = 1.0;

            coeffs[5]  = dt;
            coeffs[6]  = 1.0;
            coeffs[7]  = 0.0;
            coeffs[8]  = 1.5/dt;

            coeffs[9]  =  1.5/dt;    // v_{n+1}
            coeffs[10] = -2.0/dt;    // v_n
            coeffs[11] =  0.5/dt;    // v_{n-1}
            coeffs[12] =  0.0;       // v_{n-2}
            coeffs[13] =  0.0;       // v_{n-3}
            coeffs[15] =  0.0;       // a_n

         break;

      case  TISFLUID::BDF3: // BDF3

            alpha_f = 1.0;
            alpha_m = 1.0;
            gamma   = 1.0;

            coeffs[5]  = dt;
            coeffs[6]  = 1.0;
            coeffs[7]  = 0.0;
            coeffs[8]  = (11.0/6.0)/dt;

            coeffs[9]  =  (11.0/6.0)/dt;    // v_{n+1}
            coeffs[10] = -3.0/dt;           // v_n
            coeffs[11] =  1.5/dt;           // v_{n-1}
            coeffs[12] = -(1.0/3.0)/dt;     // v_{n-2}
            coeffs[13] =  0.0;              // v_{n-3}
            coeffs[15] =  0.0;              // a_n

         break;

      case  TISFLUID::BDF4: // BDF4

            alpha_f = 1.0;
            alpha_m = 1.0;
            gamma   = 1.0;

            coeffs[5]  = dt;
            coeffs[6]  = 1.0;
            coeffs[7]  = 0.0;
            coeffs[8]  = (25.0/12.0)/dt;

            coeffs[9]  =  (25.0/12.0)/dt;    // v_{n+1}
            coeffs[10] = -4.0/dt;           // v_n
            coeffs[11] =  3.0/dt;           // v_{n-1}
            coeffs[12] = -(4.0/3.0)/dt;     // v_{n-2}
            coeffs[13] =  (1.0/4.0)/dt;     // v_{n-3}
            coeffs[15] =  0.0;              // a_n

         break;

      default:
            cerr << " SetTimeParametersFluid ... invalid scheme_type!" << scheme_type << endl;

         break;
  }

  acceFact = coeffs[8];

  return 0;
}





int TimeIntegrationSchemeData::setTimeParametersSolid(double dt)
{
  switch( convert2TISSOLID(scheme_type) )
  {
      case  TISSOLID::STATIC: // quasi static

            alpha_f = 1.0;
            alpha_m = 1.0;
            gamma   = 1.0;

            coeffs[1]  = alpha_m;
            coeffs[2]  = alpha_f;
            coeffs[3]  = alpha_m;
            coeffs[4]  = gamma;
            coeffs[7]  = alpha_f;

            // velocity is used as the primary variable for
            // solid dynamics problem
            // coeffs[10] is the multiplication when converting from
            // displacement based formulation to velocity based formulation
            // It is set to ONE for static problem
            coeffs[10] = 1.0;

            // for displacement-based formulation
            coeffs[10] = 0.0;

      break;

      case  TISSOLID::BDF1: // Backward Euler

            alpha_f = 1.0;
            alpha_m = 1.0;
            gamma   = 1.0;

            coeffs[1]  = alpha_m;
            coeffs[2]  = alpha_f;
            coeffs[3]  = alpha_m;
            coeffs[4]  = gamma;

            coeffs[5]  = 1.0/dt/dt;
            coeffs[6]  = 1.0/dt;
            coeffs[7]  = alpha_f;

            //displacement as the primary variable
            //v_{n+1}    = coeffs[10]*d_{n+1} + coeffs[11]*d_n + coeffs[12]*v_n + coeffs[13]*a_n + coeffs[14]*ddot_n;
            //a_{n+1}    = coeffs[15]*d_{n+1} + coeffs[16]*d_n + coeffs[17]*v_n + coeffs[18]*a_n + coeffs[19]*ddot_n;
            //ddot_{n+1} = coeffs[20]*d_{n+1} + coeffs[21]*d_n + coeffs[22]*v_n + coeffs[23]*a_n + coeffs[24]*ddot_n;

            coeffs[10] = 1.0/dt;       // d_{n+1}
            coeffs[11] = -coeffs[10];  // d_n
            coeffs[12] = 0.0;          // v_n
            coeffs[13] = 0.0;          // a_n
            coeffs[14] = 0.0;          // ddot_n

            coeffs[15] = 1.0/dt/dt;    // d_{n+1}
            coeffs[16] = -coeffs[15];  // d_n
            coeffs[17] = -1.0/dt;      // vn
            coeffs[18] = 0.0;          // an
            coeffs[19] = 0.0;          // ddot_n

            coeffs[20] = 1.0/dt;       // d_{n+1}
            coeffs[21] = -coeffs[20];  // d_n
            coeffs[22] = 0.0;          // v_n
            coeffs[23] = 0.0;          // a_n
            coeffs[24] = 0.0;          // ddot_n

            //velocity as the primary variable
            //d_{n+1}    = coeffs[20]*v_{n+1} + coeffs[21]*d_n + coeffs[22]*v_n + coeffs[23]*a_n + coeffs[24]*ddot_n ;
            //a_{n+1}    = coeffs[25]*v_{n+1} + coeffs[26]*d_n + coeffs[27]*v_n + coeffs[28]*a_n + coeffs[29]*ddot_n ;
            //ddot_{n+1} = coeffs[30]*v_{n+1} + coeffs[31]*d_n + coeffs[32]*v_n + coeffs[33]*a_n + coeffs[34]*ddot_n;

            coeffs[40] = dt;           // v_{n+1}
            coeffs[41] = 1.0;          // d_n
            coeffs[42] = 0.0;          // v_n
            coeffs[43] = 0.0;          // a_n
            coeffs[44] = 0.0;          // ddot_n

            coeffs[45] = 1.0/dt;       // v_{n+1}
            coeffs[46] = 0.0;          // d_n
            coeffs[47] = -coeffs[45];  // v_n
            coeffs[48] = 0.0;          // a_n
            coeffs[49] = 0.0;          // ddot_n

            coeffs[50] = 1.0;          // v_{n+1}
            coeffs[51] = 0.0;          // d_n
            coeffs[52] = 0.0;          // v_n
            coeffs[53] = 0.0;          // a_n
            coeffs[54] = 0.0;          // ddot_n

      break;

      case  TISSOLID::CHalpha: // generalised alpha-method --- CH-alpha one

            alpha_m = (2.0-rho_inf)/(rho_inf+1.0);
            alpha_f = 1.0/(rho_inf+1.0);

            gamma   = 0.5 + alpha_m - alpha_f;
            beta    = 0.25*(1.0+alpha_m-alpha_f)*(1.0+alpha_m-alpha_f);

            coeffs[1]  = alpha_m;
            coeffs[2]  = alpha_f;
            coeffs[3]  = alpha_m;
            coeffs[4]  = gamma;

            coeffs[5]  = alpha_m/beta/dt/dt;
            coeffs[6]  = alpha_f*gamma/beta/dt;
            coeffs[7]  = alpha_f;

            //displacement as the primary variable
            //v_{n+1}  = coeffs[10]*d_{n+1} + coeffs[11]*d_n + coeffs[12]*v_n + coeffs[13]*a_n + coeffs[14]*ddot_n;
            //a_{n+1}  = coeffs[15]*d_{n+1} + coeffs[16]*d_n + coeffs[17]*v_n + coeffs[18]*a_n + coeffs[19]*ddot_n;

            coeffs[10] = gamma/beta/dt;           // d_{n+1}
            coeffs[11] = -coeffs[10];                // d_n
            coeffs[12] = 1.0-gamma/beta;          // v_n
            coeffs[13] = dt*(1.0-gamma/2.0/beta); // a_n
            coeffs[14] = 0.0;                    // ddot_n

            coeffs[15] = 1.0/beta/dt/dt;         // d_{n+1}
            coeffs[16] = -coeffs[15];                // d_n
            coeffs[17] = -1.0/beta/dt;           // v_n
            coeffs[18] = 1.0-1.0/2.0/beta;       // a_n
            coeffs[19] = 0.0;                    // ddot_n

            //velocity as the primary variable
            //d_{n+1}  = coeffs[20]*v_{n+1} + coeffs[21]*d_n + coeffs[22]*v_n + coeffs[23]*a_n + coeffs[24]*ddot_n ;
            //a_{n+1}  = coeffs[25]*v_{n+1} + coeffs[26]*d_n + coeffs[27]*v_n + coeffs[28]*a_n + coeffs[29]*ddot_n ;

            coeffs[40] = dt*beta/gamma;                     // v_{n+1}
            coeffs[41] = 1.0;                              // d_n
            coeffs[42] = dt*(gamma-beta)/gamma;              // v_n
            coeffs[43] = dt*dt*(gamma-2.0*beta)/(2.0*gamma); // a_n
            coeffs[44] = 0.0;                              // ddot_n

            coeffs[45] = 1.0/(gamma*dt);                    // v_{n+1}
            coeffs[46] = 0.0;                              // d_n
            coeffs[47] = -coeffs[45];                          // v_n
            coeffs[48] = (gamma-1.0)/gamma;                  // a_n
            coeffs[49] = 0.0;                              // ddot_n

      break;

      case  TISSOLID::KDPalpha: // generalised alpha-method --- state-space formulation

            alpha_f = 1.0/(1.0 + rho_inf);
            alpha_m = 0.5*(3.0 - rho_inf)/(1.0 + rho_inf);
            gamma   = 0.5 + alpha_m - alpha_f;

            coeffs[1]  = alpha_m;
            coeffs[2]  = alpha_f;
            coeffs[3]  = alpha_m;
            coeffs[4]  = gamma;

            coeffs[5]  = (alpha_m*alpha_m)/(alpha_f*gamma*gamma*dt*dt);
            coeffs[6]  = alpha_m/gamma/dt;
            coeffs[7]  = alpha_f;

            //displacement as the primary variable
            //v_{n+1}    = coeffs[10]*d_{n+1} + coeffs[11]*d_n + coeffs[12]*v_n + coeffs[13]*a_n + coeffs[14]*ddot_n;
            //a_{n+1}    = coeffs[15]*d_{n+1} + coeffs[16]*d_n + coeffs[17]*v_n + coeffs[18]*a_n + coeffs[19]*ddot_n;
            //ddot_{n+1} = coeffs[20]*d_{n+1} + coeffs[21]*d_n + coeffs[22]*v_n + coeffs[23]*a_n + coeffs[24]*ddot_n;

            coeffs[10] = alpha_m/(alpha_f*gamma*dt);             // d_{n+1}
            coeffs[11] = -coeffs[10];                         // d_n
            coeffs[12] = (alpha_f-1.0)/alpha_f;                 // v_n
            coeffs[13] = 0.0;                             // a_n
            coeffs[14] = (gamma-alpha_m)/alpha_f/gamma;           // ddot_n

            coeffs[15] = alpha_m/(alpha_f*gamma*gamma*dt*dt);     // d_{n+1}
            coeffs[16] = -coeffs[15];                         // d_n
            coeffs[17] = -1.0/(alpha_f*gamma*dt);             // v_n
            coeffs[18] = (gamma-1.0)/gamma;                 // a_n
            coeffs[19] = (gamma-alpha_m)/(alpha_f*gamma*gamma*dt); // ddot_n

            coeffs[20] = 1.0/(gamma*dt);                   // d_{n+1}
            coeffs[21] = -coeffs[20];                         // d_n
            coeffs[22] = 0.0;                             // v_n
            coeffs[23] = 0.0;                             // a_n
            coeffs[24] = (gamma-1.0)/gamma;                 // ddot_n

            //velocity as the primary variable
            //d_{n+1}    = coeffs[20]*v_{n+1} + coeffs[21]*d_n + coeffs[22]*v_n + coeffs[23]*a_n + coeffs[24]*ddot_n ;
            //a_{n+1}    = coeffs[25]*v_{n+1} + coeffs[26]*d_n + coeffs[27]*v_n + coeffs[28]*a_n + coeffs[29]*ddot_n ;
            //ddot_{n+1} = coeffs[30]*v_{n+1} + coeffs[31]*d_n + coeffs[32]*v_n + coeffs[33]*a_n + coeffs[34]*ddot_n;

            coeffs[40] = alpha_f*gamma*dt/alpha_m;           // v_{n+1}
            coeffs[41] = 1.0;                         // d_n
            coeffs[42] = (1.0-alpha_f)*gamma*dt/alpha_m;     // v_n
            coeffs[43] = 0.0;                         // a_n
            coeffs[44] = (alpha_m-gamma)*dt/alpha_m;        // ddot_n

            coeffs[45] = 1.0/gamma/dt;                 // v_{n+1}
            coeffs[46] = 0.0;                         // d_n
            coeffs[47] = -coeffs[45];                     // v_n
            coeffs[48] = 1.0-1.0/gamma;                // v_n
            coeffs[49] = 0.0;                         // ddot_n

            coeffs[50] = alpha_f/alpha_m;                   // v_{n+1}
            coeffs[51] = 0.0;                         // d_n
            coeffs[52] = (1.0-alpha_f)/alpha_m;             // v_n
            coeffs[53] = 0.0;                         // a_n
            coeffs[54] = (alpha_m-1.0)/alpha_m;             // ddot_n

      break;

      case TISSOLID::Newmark: // Newmark-beta

            alpha_m = 1.0;
            alpha_f = 1.0;

            gamma   = 0.5;
            beta    = 0.5*gamma;

            coeffs[1]  = alpha_m;
            coeffs[2]  = alpha_f;
            coeffs[3]  = alpha_m;
            coeffs[4]  = gamma;

            coeffs[5]  = alpha_m/beta/dt/dt;
            coeffs[6]  = alpha_f*gamma/beta/dt;
            coeffs[7]  = alpha_f;

            //displacement as the primary variable
            //v_{n+1}  = coeffs(10)*d_{n+1} + coeffs(11)*d_n + coeffs(12)*v_n + coeffs(13)*a_n + coeffs(14)*ddot_n;
            //a_{n+1}  = coeffs(15)*d_{n+1} + coeffs(16)*d_n + coeffs(17)*v_n + coeffs(18)*a_n + coeffs(19)*ddot_n;

            coeffs[10] = gamma/beta/dt;           // d_{n+1}
            coeffs[11] = -coeffs[10];                // d_n
            coeffs[12] = 1.0-gamma/beta;          // v_n
            coeffs[13] = dt*(1.0-gamma/2.0/beta); // a_n
            coeffs[14] = 0.0;                    // ddot_n

            coeffs[15] = 1.0/beta/dt/dt;         // d_{n+1}
            coeffs[16] = -coeffs[15];                // d_n
            coeffs[17] = -1.0/beta/dt;           // v_n
            coeffs[18] = 1.0-1.0/2.0/beta;       // a_n
            coeffs[19] = 0.0;                    // ddot_n

            //velocity as the primary variable
            //d_{n+1}  = coeffs(20)*v_{n+1} + coeffs(21)*d_n + coeffs(22)*v_n + coeffs(23)*a_n + coeffs(24)*ddot_n ;
            //a_{n+1}  = coeffs(25)*v_{n+1} + coeffs(26)*d_n + coeffs(27)*v_n + coeffs(28)*a_n + coeffs(29)*ddot_n ;

            coeffs[40] = dt*beta/gamma;                     // v_{n+1}
            coeffs[41] = 1.0;                              // d_n
            coeffs[42] = dt*(gamma-beta)/gamma;              // v_n
            coeffs[43] = dt*dt*(gamma-2.0*beta)/(2.0*gamma); // a_n
            coeffs[44] = 0.0;                              // ddot_n

            coeffs[45] = 1.0/(gamma*dt);                    // v_{n+1}
            coeffs[46] = 0.0;                              // d_n
            coeffs[47] = -coeffs[45];                          // v_n
            coeffs[48] = (gamma-1.0)/gamma;                  // a_n
            coeffs[49] = 0.0;                              // ddot_n

      break;

      case TISSOLID::CHalphaExplicit:

            coeffs[1]  = 1.0;
            coeffs[2]  = 1.0;
            coeffs[3]  = 1.0;
            coeffs[4]  = 1.0;

      break;

      default:

            cerr << "SetTimeParametersSolid ... invalid value of tis!"  << endl;
            return -1;

      break;
  }

  acceFact = coeffs[5];

  return 0;
}



