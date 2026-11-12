
#ifndef incl_TimeIntSchemeData_h
#define incl_TimeIntSchemeData_h


#include <vector>
#include <string>
#include <stdexcept>


enum  class  TISFLUID {STEADY      = 0,
                        BE         = 1,
                        BDF1       = 1,
                        BDF2       = 2,
                        BDF3       = 3,
                        BDF4       = 4,
                        Midpoint   = 5,
                        Galpha     = 6,
                        GalphaExpl = 7};


enum  class  TISSOLID {STEADY          = 0,
                       STATIC          = 0,
                       BE              = 1,
                       BDF1            = 1,
                       BDF2            = 2,
                       Midpoint        = 5,
                       Newmark         = 11,
                       HHTalpha        = 12,
                       CHalpha         = 13,
                       KDPalpha        = 14,
                       SEMIIMPL        = 400,
                       CHalphaExplicit = 500};




inline TISFLUID convert2TISFLUID(std::string& str)
{
         if(str == "STEADY")       return  TISFLUID::STEADY;
    else if(str == "BDF1")         return  TISFLUID::BDF1;
    else if(str == "BDF2")         return  TISFLUID::BDF2;
    else if(str == "BDF3")         return  TISFLUID::BDF3;
    else if(str == "BDF4")         return  TISFLUID::BDF4;
    else if(str == "Midpoint")     return  TISFLUID::Midpoint;
    else if(str == "Galpha")       return  TISFLUID::Galpha;
    else if(str == "GalphaExpl")   return  TISFLUID::GalphaExpl;
    else
    {
        throw std::runtime_error("Option not available in convert2TISFLUID");
    }
}





inline TISSOLID convert2TISSOLID(std::string& str)
{
         if( (str == "static") || (str == "STATIC") || (str == "STEADY") )        return  TISSOLID::STATIC;
    else if(str == "BDF1")     return  TISSOLID::BDF1;
    else if(str == "Newmark")  return  TISSOLID::Newmark;
    else if(str == "HHTalpha") return  TISSOLID::HHTalpha;
    else if(str == "CHalpha")  return  TISSOLID::CHalpha;
    else if(str == "KDPalpha") return  TISSOLID::KDPalpha;
    else if(str == "CHalphaExplicit")  return  TISSOLID::CHalphaExplicit;
    else
    {
        throw std::runtime_error("Option not available in convert2TISSOLID");
    }
}


class TimeIntegrationSchemeData
{ 
  public:

    std::string  physics, scheme_type;

    double  rho_inf = 0.0;
    double  alpha_f = 1.0;
    double  alpha_m = 1.0;
    double  gamma   = 0.0;
    double  beta    = 0.0;
    double  acceFact = 0.0;

    std::vector<double>  coeffs = std::vector<double>(100, 0.0);

    TimeIntegrationSchemeData();

    ~TimeIntegrationSchemeData() = default;

    int  setPhysicsType(const std::string& physics_);

    int  setTimeParametersFluid(double dt);

    int  setTimeParametersSolid(double dt);

    int  setTimeParameters(double dt);

};

#endif

