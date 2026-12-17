#include <array>
#include <cmath>
#include <cassert>
#include <iostream>
#define AMREX_GPU_HOST_DEVICE
#define AMREX_FORCE_INLINE inline
namespace amrex { using Real=double; template<class T, int N> using GpuArray=std::array<T,N>; }
using namespace amrex;
/*WEIGHT*/
int main(){
    const GpuArray<Real,3> lo={-.8,-.8,-.8}, h={.01,.01,.01};
    const GpuArray<int,3> node={1,1,1};
    for (double x:{.50,.53,.56}) {
        double w=peripheral_weight({x,0,0},h,node,0,0,0);
        assert(x==.53 ? std::abs(w-.5)<1e-13 : w==(x==.56?1.:0.));
    }
    for(int a=0;a<3;a++){
        auto st=node; st[a]=0;
        int core=0, shell=0, outer=0;
        for(int i=0;i<160+st[0];i++)
        for(int j=0;j<160+st[1];j++)
        for(int k=0;k<160+st[2];k++){
            double w=peripheral_weight(lo,h,st,i,j,k);
            int x=2*i-160+(a==0), y=2*j-160+(a==1), z=2*k-160+(a==2);
            int rr=x*x+y*y+z*z;
            if(rr<=10000){assert(w==0);core++;}
            else if(rr>=12544){assert(w==1);outer++;}
            else {
                double u=(std::sqrt(rr)-100.)/12.;
                double v=1.-std::pow(1.-u,3)*(1.+3.*u+6.*u*u);
                assert(w>0 && w<1 && std::abs(w-v)<1.e-13);
                shell++;
            }
        }
        std::cout<<"E"<<"xyz"[a]<<" zero/transition/full "<<core<<" "<<shell<<" "<<outer<<"\n";
    }
}
