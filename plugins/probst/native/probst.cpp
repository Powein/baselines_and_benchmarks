// Independent single-phase, free-surface implementation of Probst & Teschner
// (TOG 44(1), article 7, DOI 10.1145/3708034). All input and output use SI.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <omp.h>

namespace {
constexpr double pi = 3.14159265358979323846;
constexpr double eps = .05, relaxation = .5;
constexpr double skin = 1.;  // in units of particle spacing

struct V {
    double x{}, y{}, z{};
    V operator+(V a) const { return {x+a.x, y+a.y, z+a.z}; }
    V operator-(V a) const { return {x-a.x, y-a.y, z-a.z}; }
    V operator*(double a) const { return {x*a, y*a, z*a}; }
    double dot(V a) const { return x*a.x+y*a.y+z*a.z; }
    double square() const { return dot(*this); }
    double norm() const { return std::sqrt(square()); }
};
using Field = std::vector<V>;
using Scalar = std::vector<double>;

struct Config {
    int n, steps, parts, limit;
    double dt, h, rho0, nu, gamma, gravity, tolP, tolST;
    double volume() const { return h*h*h; }
    double mass() const { return rho0*volume(); }
    double area() const { return pi*.25*h*h; }
};

template<class T> void write(std::ostream& stream, const std::vector<T>& data) {
    stream.write(reinterpret_cast<const char*>(data.data()), data.size()*sizeof(T));
}

// Monaghan 3D cubic spline, multiplied by V0. Radius is k*h.
struct Spline {
    double inv, self;
    Spline(double h, double k): inv(1/(k*h)), self(8/(pi*k*k*k)) {}
    double value(double r) const {
        double q = r*inv;
        if (q >= 1) return 0;
        return self*(q < .5 ? 1-6*q*q*(1-q) : 2*(1-q)*(1-q)*(1-q));
    }
    V grad(V d, double r) const {
        double q = r*inv;
        if (q >= 1 || !r) return {};
        return d*(self*inv/r*(q < .5 ? q*(18*q-12) : -6*(1-q)*(1-q)));
    }
};

double slope(double c) {
    return c > 0 ? c/std::sqrt(c*c+eps*eps) : 0;
}

struct Link { V grad; int j; };
struct Stencil {
    std::vector<int> predicted;
    std::vector<Link> pressure, surface;
    double deficit, derivative;
    V sumST;
};
using Cell = std::array<int,3>;
struct Hash {
    size_t operator()(const Cell& c) const {
        return (73856093u*c[0]) ^ (19349663u*c[1]) ^ (83492791u*c[2]);
    }
};

class Fluid {
    const Config cfg;
    const Spline wp, ws;
    const int n;
    const double dt, h, mass, energyScale;
    std::vector<Stencil> st;
    Scalar diagonal, s;
    Field guess, star, tension;
    double alpha, surfaceEnergy;

    // Equations 3, 8a and 30-38. Lists include all entering support pairs
    // if the predicted displacements clear the conservative skin check.
    void rebuild() {
        const double width = (3 + skin)*h;
        auto index = [width](V a) -> Cell {
            return {int(std::floor(a.x/width)),int(std::floor(a.y/width)),int(std::floor(a.z/width))};
        };
        std::unordered_map<Cell, std::vector<int>, Hash> grid;
        for (int i=0; i<n; ++i) grid[index(x[i])].push_back(i);
        const auto& cells = grid;
        double energy = 0;
        #pragma omp parallel for reduction(+:energy) schedule(static)
        for (int i=0; i<n; ++i) {
            auto& a = st[i];
            a.predicted.clear();
            a.pressure.clear();
            a.surface.clear();
            V sumP{};
            a.sumST = {};
            double eta = wp.self, c = 1-ws.self, normP = 0;
            auto cell = index(x[i]);
            for (int k=-1; k<=1; ++k)
            for (int l=-1; l<=1; ++l)
            for (int m=-1; m<=1; ++m) {
                auto it = cells.find({cell[0]+k, cell[1]+l, cell[2]+m});
                if (it == cells.end()) continue;
                for (int j : it->second) {
                    if (i==j) continue;
                    V d = x[i]-x[j];
                    if (d.square() >= width*width) continue;
                    double r = d.norm();
                    a.predicted.push_back(j);
                    if (r < 3*h) {
                        V g = ws.grad(d,r);
                        a.surface.push_back({g,j});
                        c -= ws.value(r);
                        a.sumST = a.sumST+g;
                    }
                    if (r < 2*h) {
                        V g = wp.grad(d,r);
                        a.pressure.push_back({g,j});
                        eta += wp.value(r);
                        normP += g.square();
                        sumP = sumP+g;
                    }
                }
            }
            rho[i] = cfg.rho0*eta;
            diagonal[i] = dt*dt/cfg.rho0*(sumP.square()+normP);
            a.deficit = c;
            a.derivative = c < 0 ? 0 : eps*eps/((c*c+eps*eps)*std::sqrt(c*c+eps*eps));
            if (c > 0) energy += std::sqrt(c*c+eps*eps)-eps;
        }
        surfaceEnergy = energyScale*energy;
        double maxTrace = 0;
        #pragma omp parallel for reduction(max:maxTrace) schedule(static)
        for (int i=0; i<n; ++i) {
            double trace = st[i].derivative*st[i].sumST.square();
            for (const auto& e : st[i].surface) trace += st[e.j].derivative*e.grad.square();
            maxTrace = std::max(maxTrace, trace);
        }
        // Differentiate the residual F - target(F) in (34b), with gradients
        // frozen at x^n in (22) and S' evaluated at C^n as in (37).
        alpha = 1/(1+energyScale*dt*dt/(3*mass)*maxTrace);
    }

    // Weiler et al. 2018, fluid-only velocity Laplacian. Equal masses make
    // I - dt L symmetric positive definite for mu = rho0*nu >= 0.
    void viscousMatrix(const Field& u, Field& result) const {
        #pragma omp parallel for schedule(static)
        for (int i=0; i<n; ++i) {
            V acc{};
            for (const auto& e : st[i].pressure) {
                V d = x[i]-x[e.j];
                double factor = (u[i]-u[e.j]).dot(d)/(rho[e.j]*(d.square()+.04*h*h));
                acc = acc+e.grad*factor;
            }
            result[i] = u[i]-acc*(dt*10*cfg.nu*cfg.rho0*cfg.rho0/rho[i]);
        }
    }
    static double squared(const Field& u) {
        double r = 0;
        for (V a : u) r += a.square();
        return r;
    }
    int predict() {
        star = v;
        for (auto& u : star) u.y += dt*cfg.gravity;
        if (!cfg.nu) return 0;
        const double target = 1e-18*squared(star);
        Field r(n), Ap(n);
        viscousMatrix(star, Ap);
        for (int i=0; i<n; ++i) r[i] = star[i]-Ap[i];
        Field dir = r;
        double r2 = squared(r);
        int iter = 0;
        while (r2 > target) {
            if (++iter > 256) throw std::runtime_error("viscosity CG iteration limit");
            viscousMatrix(dir, Ap);
            double den = 0;
            for (int i=0; i<n; ++i) den += dir[i].dot(Ap[i]);
            if (!(den > 0)) throw std::runtime_error("invalid viscosity curvature");
            double step = r2/den;
            for (int i=0; i<n; ++i) {
                star[i] = star[i]+dir[i]*step;
                r[i] = r[i]-Ap[i]*step;
            }
            double next = squared(r);
            for (int i=0; i<n; ++i) dir[i] = r[i]+dir[i]*(next/r2);
            r2 = next;
        }
        return iter;
    }
    V targetForce(int i) const {
        V f{};
        for (const auto& e : st[i].surface) f = f+e.grad*(s[i]+s[e.j]);
        return f*energyScale;
    }

public:
    Field x, v;
    Scalar rho, pressure;
    explicit Fluid(Config c) : cfg(c), wp(c.h,2), ws(c.h,3), n(c.n), dt(c.dt/c.parts), h(c.h),
        mass(c.mass()), energyScale(c.area()*c.gamma), st(n), diagonal(n), s(n), guess(n), star(n),
        tension(n), x(n), v(n), rho(n), pressure(n) {
        static_assert(sizeof(V) == 3*sizeof(double));
        std::ifstream in("initial.bin",std::ios::binary);
        in.exceptions(std::ios::badbit | std::ios::failbit);
        for (auto field : {&x,&v}) in.read(reinterpret_cast<char*>(field->data()), n*sizeof(V));
        rebuild();
    }
    void probe() {
        for (int i=0; i<n; ++i) s[i] = slope(st[i].deficit);
        predict();
        std::cout << std::setprecision(17) << surfaceEnergy << ' ' << alpha << '\n';
        for (int i=0; i<n; ++i) {
            V f = targetForce(i);
            std::cout << f.x << ' ' << f.y << ' ' << f.z << ' ' << rho[i] << ' ' << diagonal[i]
                      << ' ' << star[i].x << ' ' << star[i].y << ' ' << star[i].z << '\n';
        }
    }
    void save(std::ostream& out) const {
        write(out,x); write(out,v); write(out,rho); write(out,pressure);
        out.flush();
    }
    void advance(int step, std::ostream& log) {
        int cg = predict();
        std::fill(pressure.begin(),pressure.end(),0);
        std::fill(tension.begin(),tension.end(),V{});
        const double usedAlpha = alpha;
        V translation{};
        for (V u : star) translation = translation+u*(1./n);
        for (int iter=0; ; ++iter) {
            // Algorithm 1. Evaluate all predictions before any Jacobi updates.
            double maxTravel = 0;
            #pragma omp parallel for reduction(max:maxTravel) schedule(static)
            for (int i=0; i<n; ++i) {
                V grad{};
                for (const auto& e : st[i].pressure) grad = grad+e.grad*(pressure[i]+pressure[e.j]);
                guess[i] = star[i]+tension[i]*(dt/mass)-grad*(dt/cfg.rho0);
                maxTravel = std::max(maxTravel, (guess[i]-translation).norm()*dt/h);
            }
            if (energyScale && 2*maxTravel >= skin)
                throw std::runtime_error("surface support skin exhausted, increase substeps");
            if (energyScale) {
                #pragma omp parallel for schedule(static)
                for (int i=0; i<n; ++i) {
                    double c = 1-ws.self;
                    for (int j : st[i].predicted)
                        c -= ws.value((x[i]-x[j]+(guess[i]-guess[j])*dt).norm());
                    s[i] = slope(c);
                }
            }
            double compression = 0, comp = 0, force = 0;
            // Evaluate residuals for the current iterate. Keep the converged
            // p and force (and hence v) consistent with the accepted state.
            #pragma omp parallel for reduction(+:compression,comp,force) schedule(static)
            for (int i=0; i<n; ++i) {
                double error = 1-rho[i]/cfg.rho0;
                for (const auto& e : st[i].pressure)
                    error -= dt*(guess[i]-guess[e.j]).dot(e.grad);
                compression += std::max(0.,-error);
                comp += std::abs(std::min(error,pressure[i]*diagonal[i]));
                residualP[i] = error;
                residualF[i] = energyScale ? targetForce(i)-tension[i] : V{};
                force += residualF[i].norm();
            }
            compression /= n;
            comp /= n;
            force /= n;
            double relative = energyScale ? force/(cfg.gamma*h) : 0;
            if (!std::isfinite(comp+force)) throw std::runtime_error("nonfinite residual");
            if (compression+force <= .001 && comp <= cfg.tolP && relative <= cfg.tolST) {
                v = guess;
                for (int i=0; i<n; ++i) {
                    x[i] = x[i]+v[i]*dt;
                    if (!std::isfinite(x[i].square()) || x[i].norm() > 1e9*h)
                        throw std::runtime_error("invalid position");
                }
                rebuild();
                double meanP = 0, kinetic = 0, vmax = 0;
                V momentum{};
                for (int i=0; i<n; ++i) {
                    meanP += pressure[i]/n;
                    kinetic += .5*mass*v[i].square();
                    vmax = std::max(vmax, v[i].norm());
                    momentum = momentum+v[i]*mass;
                }
                log << step << ',' << step*dt << ',' << iter << ',' << cg << ',' << usedAlpha << ','
                    << compression << ',' << comp << ',' << force << ',' << relative << ',' << meanP
                    << ',' << surfaceEnergy << ',' << kinetic << ',' << momentum.norm() << ','
                    << vmax*dt/h << ',' << *std::max_element(rho.begin(),rho.end())/cfg.rho0 << '\n';
                log.flush();
                return;
            }
            if (iter >= cfg.limit) {
                std::cerr << "pressure residual " << comp << " scaled force residual " << relative << '\n';
                throw std::runtime_error("projected Jacobi iteration limit");
            }
            for (int i=0; i<n; ++i) {
                if (diagonal[i] > 0)
                    pressure[i] = std::max(0.,pressure[i]-relaxation*residualP[i]/diagonal[i]);
                tension[i] = tension[i]+residualF[i]*(relaxation*alpha);
            }
        }
    }

private:
    Scalar residualP = Scalar(n);
    Field residualF = Field(n);
};
}  // namespace

int main(int argc, char** argv) try {
    const std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "--version") {
        std::cout << "{\"solver\":\"probst24_free\",\"version\":\"1\",\"threads\":"
                  << omp_get_max_threads() << ",\"openmp\":" << _OPENMP << "}\n";
        return 0;
    }
    Config c{};
    std::ifstream cfg("config.txt");
    if (!(cfg >> c.n >> c.steps >> c.parts >> c.limit >> c.dt >> c.h >> c.rho0 >> c.nu
            >> c.gamma >> c.gravity >> c.tolP >> c.tolST) ||
            c.n<1 || c.steps<1 || c.parts<1 || c.limit<1 || c.dt<=0 || c.h<=0 ||
            c.rho0<=0 || c.nu<0 || c.gamma<0 || c.tolP<=0 || c.tolST<=0)
        throw std::runtime_error("invalid config.txt");
    Fluid fluid(c);
    if (mode=="--probe") { fluid.probe(); return 0; }
    std::ofstream out("frames.bin", std::ios::binary), log("steps.csv");
    out.exceptions(std::ios::badbit | std::ios::failbit);
    log.exceptions(std::ios::badbit | std::ios::failbit);
    log << "step,t_s,jacobi,cg,alpha_st,compression,complementarity,force_N,force_scaled,"
           "mean_pressure_Pa,surface_J,kinetic_J,momentum_kg_m_s,cfl,max_density_ratio\n" << std::setprecision(17);
    fluid.save(out);
    for (int step=1; step<=c.steps*c.parts; ++step) {
        try { fluid.advance(step, log); }
        catch (...) { std::cerr << "failed substep " << step << '\n'; throw; }
        if (step%c.parts==0) fluid.save(out);
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
