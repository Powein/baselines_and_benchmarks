// Periodic flat-cell witness, in dx and gamma*dx^2 units. Equal particle volumes.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {
constexpr double pi = 3.14159265358979323846;
struct Kernel { double w, slope; };
Kernel kernel(double r, double h) {
    const double q=r/h, k=8/(pi*h*h*h);
    if (q>=1) return {0,0};
    if (q<.5) return {k*(1+q*q*(-6+6*q)), k*q*(-12+18*q)/h};
    const double u=1-q;
    return {2*k*u*u*u,-6*k*u*u/h};
}
struct Bond {
    int i,j;
    double x,y,z,r,pressure_slope,surface_slope;
};
}

// Components are pressure, repulsion, liquid-gas. Work is dE/d(log A)
// under diag(exp(s/2),exp(s/2),exp(-s)), with the particle reference volumes fixed.
extern "C" __declspec(dllexport) void cell_energy(
        int n,const double* x,double side,double height,int periodic_z,double support,
        double cutoff,double d0,double c_area,double normalization,double q0,int pair_law,
        double bulk_modulus,double repulsion_modulus,double* energies,double* work,double* gradient) {
    const double range=std::max({2.,support,cutoff}), epsilon=.05;
    std::vector<double> rho(n,kernel(0,2).w), number(n,kernel(0,support).w/normalization);
    std::vector<Bond> bonds;
    std::fill(energies,energies+3,0);
    std::fill(work,work+3,0);
    std::fill(gradient,gradient+3*n,0);
    const int images=int(std::ceil(range/side));
    for(int i=0;i<n;++i) for(int j=i;j<n;++j) {
        double dz=x[3*i+2]-x[3*j+2];
        if(periodic_z) dz-=height*std::nearbyint(dz/height);
        if(std::abs(dz)>=range) continue;
        double dx=x[3*i]-x[3*j],dy=x[3*i+1]-x[3*j+1];
        dx-=side*std::nearbyint(dx/side);
        dy-=side*std::nearbyint(dy/side);
        for(int iy=-images;iy<=images;++iy) for(int ix=-images;ix<=images;++ix) {
            if(i==j && (iy<0 || (iy==0 && ix<=0))) continue;
            const double bx=dx+ix*side, by=dy+iy*side, r=std::sqrt(bx*bx+by*by+dz*dz);
            if(r>=range) continue;
            const auto p=kernel(r,2), k=kernel(r,support);
            rho[i]+=p.w; rho[j]+=p.w;
            number[i]+=k.w/normalization; number[j]+=k.w/normalization;
            bonds.push_back({i,j,bx,by,dz,r,p.slope,k.slope/normalization});
        }
    }
    std::vector<double> pressure(n,0), surface(n,0);
    for(int i=0;i<n;++i) {
        const double e=std::max(rho[i]-1,0.), width=.002;
        if(e<width) {
            energies[0]+=bulk_modulus*e*e*e/(6*width);
            pressure[i]=bulk_modulus*e*e/(2*width);
        } else {
            energies[0]+=bulk_modulus*(.5*e*(e-width)+width*width/6);
            pressure[i]=bulk_modulus*(e-.5*width);
        }
        if(!pair_law) {
            const double u=std::max(0.,1-number[i]-d0), h=std::hypot(u,epsilon);
            energies[2]+=c_area*u*(u/(h+epsilon));
            surface[i]=c_area*u/h;
        }
    }
    for(const auto& b:bonds) {
        double radial[3]={(pressure[b.i]+pressure[b.j])*b.pressure_slope,0,
                          -(surface[b.i]+surface[b.j])*b.surface_slope};
        if(b.r<cutoff) {
            const double t=b.r/cutoff, g=1-t;
            energies[1]+=repulsion_modulus*g*g*g/(3*t);
            radial[1]=-repulsion_modulus*g*g*(1+2*t)/(3*t*t*cutoff);
        }
        if(pair_law && b.r<support) {
            const double q=b.r/support, h=1-q;
            energies[2]-=c_area*h*h*h*((1-q0)/3-(2-q0)*h/4+h*h/5);
            radial[2]=c_area*q*(q-q0)*h*h/support;
        }
        const double total=(radial[0]+radial[1]+radial[2])/b.r;
        const double virtual_length=(.5*(b.x*b.x+b.y*b.y)-b.z*b.z)/b.r;
        for(int k=0;k<3;++k) work[k]+=radial[k]*virtual_length;
        const std::array<double,3> delta{b.x,b.y,b.z};
        for(int k=0;k<3;++k) {
            gradient[3*b.i+k]+=total*delta[k]; gradient[3*b.j+k]-=total*delta[k];
        }
    }
}
