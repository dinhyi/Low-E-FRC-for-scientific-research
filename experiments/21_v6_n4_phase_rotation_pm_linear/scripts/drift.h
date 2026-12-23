#include <AMReX_ParmParse.H>
#include <iomanip>
struct Drift21 {
    double amp, alpha;
    std::ofstream out;
    Drift21(int block) {
        amrex::ParmParse pp("phase21");
        double eps, deg, norm; int polarity;
        pp.get("epsilon",eps); pp.get("angle",deg); pp.get("polarity",polarity); pp.get("scale",norm);
        amp=eps*norm*polarity;
        alpha=deg*std::acos(-1.)/180.;
        out.open("pair"+std::to_string(block),std::ios::binary);
    }
    std::array<double,3> operator()(double x,double y,double z){
        double a=(x*x+y*y)/.16,b=1-a-z*z/.16;
        if(b<=0||a<=0||amp==0)return {0,0,0};
        double r=std::hypot(x,y),p=4*(std::atan2(y,x)-alpha);
        double u=4*a*b,F=amp*u*u*u*a*std::sqrt(a);
        double vr=F*std::cos(p),vt=-.25*F*(10-6*a/b)*std::sin(p);
        return {(x*vr-y*vt)/r,(y*vr+x*vt)/r,0};
    }
};
