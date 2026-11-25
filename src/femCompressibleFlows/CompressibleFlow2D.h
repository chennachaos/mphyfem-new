#ifndef MPHYFEM_COMPRESSIBLE_FLOW_2D_H
#define MPHYFEM_COMPRESSIBLE_FLOW_2D_H

#include <Eigen/Dense>
#include <unsupported/Eigen/AutoDiff>
#include <array>

// Primitive trial variables Y=(p,u,v,T); conservative test equations
// (mass, x-momentum, y-momentum, total energy). Constant mu and conductivity.
namespace CompressibleFlow2D
{
using Vec4 = Eigen::Matrix<double,4,1>;
using Mat4 = Eigen::Matrix<double,4,4>;
using AD = Eigen::AutoDiffScalar<Eigen::Matrix<double,28,1>>;
template<class Scalar> using Vector = Eigen::Matrix<Scalar,4,1>;
template<class Scalar> using State = std::array<Vector<Scalar>,7>; // Y,Ydot,Yx,Yy,Yxx,Yxy,Yyy

template<class Scalar> struct Residual
{
    Vector<Scalar> inviscid, viscousX, viscousY, strong;
};

template<class Scalar>
Residual<Scalar> evaluate(const State<Scalar>& s, double gasR, double gamma,
                          double mu, double conductivity, const Eigen::Vector2d& body)
{
    const auto& y=s[0]; const auto& dt=s[1];
    const auto& dx=s[2]; const auto& dy=s[3];
    const auto& dxx=s[4]; const auto& dxy=s[5]; const auto& dyy=s[6];
    const Scalar p=y[0], u=y[1], v=y[2], T=y[3];
    const Scalar rho=p/(gasR*T), speed2=u*u+v*v;
    const Scalar rhot=rho*(dt[0]/p-dt[3]/T);
    const Scalar rhox=rho*(dx[0]/p-dx[3]/T);
    const Scalar rhoy=rho*(dy[0]/p-dy[3]/T);
    const Scalar div=dx[1]+dy[2];
    const Scalar massAdv=u*rhox+v*rhoy+rho*div;
    const Scalar enthalpy=gamma*p/(gamma-1.0)+0.5*rho*speed2;
    const Scalar hx=gamma*dx[0]/(gamma-1.0)+0.5*rhox*speed2+rho*(u*dx[1]+v*dx[2]);
    const Scalar hy=gamma*dy[0]/(gamma-1.0)+0.5*rhoy*speed2+rho*(u*dy[1]+v*dy[2]);
    Residual<Scalar> r;
    r.inviscid[0]=rhot+massAdv;
    r.inviscid[1]=u*rhot+rho*dt[1]+u*massAdv+rho*(u*dx[1]+v*dy[1])+dx[0]-rho*body[0];
    r.inviscid[2]=v*rhot+rho*dt[2]+v*massAdv+rho*(u*dx[2]+v*dy[2])+dy[0]-rho*body[1];
    r.inviscid[3]=dt[0]/(gamma-1.0)+0.5*rhot*speed2+rho*(u*dt[1]+v*dt[2])
                  +u*hx+v*hy+enthalpy*div-rho*(u*body[0]+v*body[1]);
    // Newtonian stress with Stokes' hypothesis (three-dimensional gas, w=0).
    const Scalar txx=2.0*mu*(dx[1]-div/3.0);
    const Scalar tyy=2.0*mu*(dy[2]-div/3.0);
    const Scalar txy=mu*(dy[1]+dx[2]);
    r.viscousX[0]=0.0; r.viscousX[1]=txx; r.viscousX[2]=txy;
    r.viscousX[3]=u*txx+v*txy+conductivity*dx[3];
    r.viscousY[0]=0.0; r.viscousY[1]=txy; r.viscousY[2]=tyy;
    r.viscousY[3]=u*txy+v*tyy+conductivity*dy[3];
    const Scalar divtx=mu*(4.0/3.0*dxx[1]+dyy[1]+dxy[2]/3.0);
    const Scalar divty=mu*(dxx[2]+4.0/3.0*dyy[2]+dxy[1]/3.0);
    const Scalar dissipation=txx*dx[1]+txy*(dy[1]+dx[2])+tyy*dy[2];
    r.strong=r.inviscid;
    r.strong[1]-=divtx;
    r.strong[2]-=divty;
    r.strong[3]-=u*divtx+v*divty+dissipation+conductivity*(dxx[3]+dyy[3]);
    return r;
}

// Residual-based isotropic conservative diffusion. Its coefficient has units
// L^2/time; strength is dimensionless. Reference scales are frozen at U^n.
// The physical strong residual excludes this artificial diffusion (no recursion).
template<class Scalar> struct DiscontinuityFlux
{
    Vector<Scalar> x,y;
    Scalar diffusivity;
};
inline double scalarValue(double value) { return value; }
template<class Derivatives>
inline double scalarValue(const Eigen::AutoDiffScalar<Derivatives>& value) { return value.value(); }

template<class Scalar>
std::array<Vector<Scalar>,2> conservativeGradients(const State<Scalar>& s,double gasR,double gamma)
{
    const auto& y=s[0];
    const Scalar rho=y[0]/(gasR*y[3]);
    const Scalar speed2=y[1]*y[1]+y[2]*y[2];
    std::array<Vector<Scalar>,2> gradients;
    for(int dir=0;dir<2;++dir)
    {
        const auto& gradient=s[2+dir];
        auto& ugrad=gradients[dir];
        const Scalar rhograd=rho*(gradient[0]/y[0]-gradient[3]/y[3]);
        ugrad[0]=rhograd;
        ugrad[1]=rhograd*y[1]+rho*gradient[1];
        ugrad[2]=rhograd*y[2]+rho*gradient[2];
        ugrad[3]=gradient[0]/(gamma-1.0)+0.5*rhograd*speed2
                  +rho*(y[1]*gradient[1]+y[2]*gradient[2]);
    }
    return gradients;
}

template<class Scalar>
DiscontinuityFlux<Scalar> conservativeDiffusion(const State<Scalar>& s,double gasR,double gamma,double nu)
{
    DiscontinuityFlux<Scalar> flux;
    flux.x.setZero(); flux.y.setZero(); flux.diffusivity=nu;
    if(nu==0.0) return flux;
    const auto gradients=conservativeGradients(s,gasR,gamma);
    flux.x=nu*gradients[0]; flux.y=nu*gradients[1];
    return flux;
}

template<class Scalar>
DiscontinuityFlux<Scalar> discontinuityCapturing(
    const State<Scalar>& s, const Vector<Scalar>& physicalResidual,
    double gasR, double gamma, double h, double waveSpeed,
    const Vec4& scales, double strength)
{
    DiscontinuityFlux<Scalar> flux;
    flux.x.setZero(); flux.y.setZero(); flux.diffusivity=0.0;
    if(strength==0.0) return flux;
    const auto gradients=conservativeGradients(s,gasR,gamma);
    const auto& ux=gradients[0]; const auto& uy=gradients[1];
    Scalar residual2=Scalar(0.0),gradient2=Scalar(0.0);
    for(int k=0;k<4;++k)
    {
        const Scalar rk=physicalResidual[k]/scales[k];
        const Scalar gx=ux[k]/scales[k],gy=uy[k]/scales[k];
        residual2+=rk*rk;
        gradient2+=gx*gx+gy*gy;
    }
    // Smooth norms avoid undefined derivatives at uniform/exact solutions.
    // The rationalised numerator is exactly zero when the residual is zero.
    using std::sqrt;
    const double residualFloor=1.e-12*waveSpeed/h;
    const double gradientFloor=1.e-12/h;
    const Scalar residualNorm=residual2/(sqrt(residual2+residualFloor*residualFloor)+residualFloor);
    const Scalar gradientNorm=sqrt(gradient2+gradientFloor*gradientFloor);
    Scalar nu=0.5*strength*h*residualNorm/gradientNorm;
    const double cap=0.5*h*waveSpeed;
    if(scalarValue(nu)>cap) nu=cap;
    flux.diffusivity=nu;
    flux.x=nu*ux; flux.y=nu*uy;
    return flux;
}

// Inviscid characteristic operators in conservative equation space:
// Ax = (dFx/dY)(dU/dY)^(-1), likewise Ay. Thus the SUPG term is
// (Ni,x Ax + Ni,y Ay) tau R, even though the trial variables are primitive.
inline void inviscidOperators(const Vec4& y, double gasR, double gamma, Mat4& ax, Mat4& ay)
{
    using D = Eigen::AutoDiffScalar<Eigen::Matrix<double,4,1>>;
    Eigen::Matrix<D,4,1> z, U, fx, fy;
    for(int k=0;k<4;++k) { z[k].value()=y[k]; z[k].derivatives().setZero(); z[k].derivatives()[k]=1.0; }
    const D rho=z[0]/(gasR*z[3]);
    U[0]=rho; U[1]=rho*z[1]; U[2]=rho*z[2];
    U[3]=z[0]/(gamma-1.0)+0.5*rho*(z[1]*z[1]+z[2]*z[2]);
    fx[0]=U[1]; fx[1]=U[1]*z[1]+z[0]; fx[2]=U[2]*z[1]; fx[3]=(U[3]+z[0])*z[1];
    fy[0]=U[2]; fy[1]=U[1]*z[2]; fy[2]=U[2]*z[2]+z[0]; fy[3]=(U[3]+z[0])*z[2];
    Mat4 m,bx,by;
    for(int k=0;k<4;++k) { m.row(k)=U[k].derivatives().transpose(); bx.row(k)=fx[k].derivatives().transpose(); by.row(k)=fy[k].derivatives().transpose(); }
    ax=bx*m.inverse(); ay=by*m.inverse();
}
}
#endif
