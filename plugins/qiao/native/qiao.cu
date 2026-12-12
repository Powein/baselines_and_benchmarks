// Independent FP64 CUDA implementation of Qiao, Wei & Xu, arXiv:2607.16670.
// Parameters and wall interpolation follow the authors' static example
// (10.5281/zenodo.21404140, ContactAngle_on_solid.py). No contact projection.
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using V = double3;
struct State { V x, v; double rho; };
struct EOS { double p, cs; };
struct Config {
    int n, nx, nz;
    double d, m, rho, c, mu, g, x0, y0, z0, R, h, wq, cs, ll, ls;
};
__constant__ Config k;

void check(cudaError_t err) {
    if (err != cudaSuccess) throw std::runtime_error(cudaGetErrorString(err));
}
template<class T> T* alloc(size_t n) {
    T* p;
    check(cudaMalloc(&p, n*sizeof(T)));
    return p;
}
__device__ V operator-(V a, V b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
__device__ V operator+(V a, V b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
__device__ V operator*(double a, V b) { return {a*b.x,a*b.y,a*b.z}; }
__device__ double dot(V a,V b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
__device__ double sum32(double a) {
    for(int i=16;i;i>>=1) a+=__shfl_down_sync(0xffffffffu,a,i);
    return a;
}
__device__ V sum32(V a) { return {sum32(a.x),sum32(a.y),sum32(a.z)}; }

// 8 x 8 candidate sites in each plane. The published example starts at
// -2h, increments by d and excludes y=0. The deepest site is outside R
// for fluid above the plate. Only the top two layers enter the pressure kernel.
__device__ int ghost(V x, int j, V& r) {
    int a=int(floor((x.x-k.x0)/k.d))+(j&7)-3;
    int b=int(floor((x.z-k.z0)/k.d))+((j>>3)&7)-3;
    int depth=j>>6;
    if (a<0 || b<0 || a>=k.nx || b>=k.nz) return -1;
    r=x-V{k.x0+a*k.d,k.y0-2*k.h+(4-depth)*k.d,k.z0+b*k.d};
    return (depth*k.nx+a)*k.nz+b;
}
__global__ void prepare(const State* a, EOS* eos, double2* press) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=k.n) return;
    State u=a[i];
    double t=u.rho/k.rho, t3=t*t*t;
    double p=k.rho*k.c*k.c/7*(t3*t3*t-1);
    eos[i]={p,k.c*t3};
    if(u.x.y-k.y0>=k.R) return;
    for(int j=0;j<128;++j) {
        V r;
        int id=ghost(u.x,j,r);
        if(id<0 || dot(r,r)>=k.R*k.R) continue;
        double q=sqrt(dot(r,r))/k.R,s=1-q;
        double w=q>.5?2*s*s*s:1-6*q*q*s;
        atomicAdd(&press[id].x,w*(p-u.rho*k.g*r.y));
        atomicAdd(&press[id].y,w);
    }
}

// One warp per fluid particle. Evaluate the two radial derivatives divided
// by distance. The -20q and 6q(3q-2) factors have removable zeros at r=0.
template<bool wall>
__device__ inline void pair_rhs(State u, EOS pi, V r, double r2, V dv,
                                double rho, EOS pj, State& out) {
    double q=sqrt(r2)/k.R, s=1-q;
    double mass=wall ? k.rho*k.d*k.d*k.d : k.m;
    double gcs=k.cs/(k.R*k.R)*(q>.5 ? -6*s*s/q : 6*(3*q-2));
    double f=(wall?k.ls:k.ll)*gcs/(u.rho*rho);
    double t=1-1.8*q;
    if(t>0) {
        double gw=-20*k.wq*t*t*t/(k.h*k.h);
        double vr=dot(dv,r), den=r2+.01*k.h*k.h;
        double avg=.5*(u.rho+rho);
        double av=vr<0 ? -.08*.5*(pi.cs+pj.cs)*k.h*vr/(den*avg) : 0;
        f-=(pi.p/(u.rho*u.rho)+pj.p/(rho*rho)+av)*gw;
        out.rho+=mass*vr*gw;
        if(!wall) {
            out.v=out.v+(mass*2*k.mu*gw*r2/(den*u.rho*rho))*dv;
            out.x=out.x+(-.5*mass*k.wq*t*t*t*t*(1+7.2*q)/avg)*dv;
        }
    }
    out.v=out.v+(mass*f)*r;
}
__global__ void evaluate(const State* a, const EOS* eos, const double2* press, State* rate) {
    int tid=blockIdx.x*blockDim.x+threadIdx.x, i=tid>>5,lane=tid&31;
    if(i>=k.n) return;
    State u=a[i], out{};
    EOS pi=eos[i];
    for(int j=lane;j<k.n;j+=32) {
        V r=u.x-a[j].x;
        double r2=dot(r,r);
        if(r2<k.R*k.R && j!=i) pair_rhs<false>(u,pi,r,r2,u.v-a[j].v,a[j].rho,eos[j],out);
    }
    if(u.x.y-k.y0<k.R) {
        for(int j=lane;j<256;j+=32) {
            V r;
            int id=ghost(u.x,j,r);
            if(id<0 || dot(r,r)>=k.R*k.R) continue;
            double p=0;
            if(j<128) {
                double2 w=press[id];
                if(w.y>0) p=w.x/w.y;
            }
            pair_rhs<true>(u,pi,r,dot(r,r),u.v,k.rho,{p,0.},out);
        }
    }
    V adv=u.v+sum32(out.x);
    V accel=V{0,k.g,0}+sum32(out.v);
    double drho=sum32(out.rho);
    if(lane==0) rate[i]={adv,accel,drho};
}
__global__ void advance(const State* from, const State* rate, State* to, double dt, int* bad) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=k.n) return;
    State u=from[i], v=rate[i];
    State next{u.x+dt*v.x,u.v+dt*v.v,u.rho+dt*v.rho};
    if(!(next.rho>0) || !isfinite(next.rho+dot(next.x,next.x)+dot(next.v,next.v))
       || next.x.y<k.y0) atomicExch(bad,1);
    to[i]=next;
}

template<class T> void read(const std::string& name, std::vector<T>& v) {
    std::ifstream f("input/"+name+".bin",std::ios::binary);
    if(!f.read(reinterpret_cast<char*>(v.data()),v.size()*sizeof(T)) || f.peek()!=EOF)
        throw std::runtime_error("Unexpected input length: "+name);
}
template<class T> void write(std::ofstream& f, const std::vector<T>& v) {
    if(!f.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(T)))
        throw std::runtime_error("Failed to write trajectory");
}
int main(int argc, char** argv) try {
    static_assert(sizeof(V)==24 && sizeof(State)==56);
    cudaDeviceProp device{};
    check(cudaGetDeviceProperties(&device,0));
    if(argc==2 && std::string(argv[1])=="--version") {
        std::cout<<"{\"method\":\"qiao26\",\"revision\":1,\"device\":\""<<device.name
                 <<"\",\"backend\":\"cuda\",\"precision\":\"double\",\"cuda\":"<<CUDART_VERSION<<"}\n";
        return 0;
    }
    int frames, sub;
    Config p{};
    double sigma, angle, outer;
    std::ifstream in("qiao.txt");
    if(!(in>>p.n>>p.d>>p.rho>>p.c>>p.mu>>p.g>>sigma>>angle>>p.x0>>p.y0>>p.z0
        >>p.nx>>p.nz>>frames>>outer>>sub) || p.n<1 || sub<1 || frames<1 || outer<=0)
        throw std::runtime_error("Invalid qiao.txt");
    const double dt=outer/sub, pi=acos(-1.);
    const int n=p.n, nodes=n+4;
    std::vector<V> x(nodes),v(nodes);
    std::vector<double> mass(nodes),rho(n);
    read("x_initial",x); read("v_initial",v); read("mass",mass);
    p.m=mass[0]; p.R=4*p.d; p.h=p.R/1.8;
    p.wq=10.5/(pi*p.h*p.h*p.h);
    p.cs=8/(pi*p.R*p.R*p.R);
    p.ll=8*sigma/(31*p.R/70);
    p.ls=p.ll*(1+cos(angle*pi/180))*.5;
    double total=0;
    std::vector<State> a(n);
    for(int i=0;i<n;++i) {
        if(mass[i]!=p.m) throw std::runtime_error("Nonuniform mass");
        total+=mass[i];
        a[i]={x[i],v[i],p.rho};
    }
    check(cudaMemcpyToSymbol(k,&p,sizeof(p)));
    auto u=alloc<State>(n), mid=alloc<State>(n), rhs=alloc<State>(n);
    auto eos=alloc<EOS>(n);
    size_t ns=2*p.nx*p.nz;
    auto press=alloc<double2>(ns);
    auto bad=alloc<int>(1);
    check(cudaMemset(bad,0,sizeof(int)));
    check(cudaMemcpy(u,a.data(),n*sizeof(State),cudaMemcpyHostToDevice));
    size_t free_mem,all_mem;
    check(cudaMemGetInfo(&free_mem,&all_mem));
    int blocks=(n+127)/128;
    auto eval=[&](const State* src) {
        check(cudaMemset(press,0,ns*sizeof(double2)));
        prepare<<<blocks,128>>>(src,eos,press);
        evaluate<<<(n+3)/4,128>>>(src,eos,press,rhs);
        check(cudaGetLastError());
    };
    std::ofstream tx("accepted_x.f64",std::ios::binary),tv("accepted_v.f64",std::ios::binary),
                  tr("accepted_rho.f64",std::ios::binary),steps("steps.csv"),
                  trace("accepted_trace.csv"),clock("outer_frames.csv");
    trace<<std::setprecision(17)<<"step,time_s,pairs\n";
    clock<<std::setprecision(17)<<"frame,time_s,segment,substeps\n";
    steps<<std::setprecision(17)<<"step,time_start_s,time_end_s,actual_dt_s,accepted\n";
    eval(u);
    std::ofstream first("initial_rhs.f64",std::ios::binary);
    check(cudaMemcpy(a.data(),rhs,n*sizeof(State),cudaMemcpyDeviceToHost));
    write(first,a);
    for(int j=1;j<=frames*sub;++j) {
        advance<<<blocks,128>>>(u,rhs,mid,.5*dt,bad);
        eval(mid);
        advance<<<blocks,128>>>(u,rhs,u,dt,bad);
        check(cudaMemcpy(a.data(),u,n*sizeof(State),cudaMemcpyDeviceToHost));
        int failed;
        check(cudaMemcpy(&failed,bad,sizeof(int),cudaMemcpyDeviceToHost));
        if(failed) throw std::runtime_error("Non-positive density, non-finite state or plane crossing at step "+std::to_string(j));
        for(int i=0;i<n;++i) { x[i]=a[i].x; v[i]=a[i].v; rho[i]=a[i].rho; }
        write(tx,x); write(tv,v); write(tr,rho);
        trace<<j<<','<<j*dt<<",0\n";
        steps<<j<<','<<(j-1)*dt<<','<<j*dt<<','<<dt<<",1\n";
        if(j%sub==0) {
            clock<<j/sub<<','<<j*dt<<','<<j<<','<<sub<<std::endl;
            steps.flush(); trace.flush(); tx.flush(); tv.flush(); tr.flush();
        }
    }
    std::ofstream ledger("fluid_mass.json");
    ledger<<std::setprecision(17)<<"{\"initial_kg\":"<<total<<",\"final_kg\":"<<total
          <<",\"max_particle_change_kg\":0}\n";
    std::cout<<"State allocations in bytes: "<<3*n*sizeof(State)+n*sizeof(EOS)+ns*sizeof(double2)+sizeof(int)<<'\n';
    check(cudaFree(u)); check(cudaFree(mid)); check(cudaFree(rhs));
    check(cudaFree(eos)); check(cudaFree(press)); check(cudaFree(bad));
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
