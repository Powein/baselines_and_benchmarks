// Fixed-step experiment for closed, stationary-clamp assets from lagged_surface.py.
#include "adapter_io.hpp"
#include "material_trace.hpp"
#include <sphipc/surface_energy.hpp>
#include <oneapi/tbb/global_control.h>
#include <iostream>

using namespace sphipc;
using namespace sphipc::bench;

struct Trace : SolveObserver {
    MaterialTrace material;
    Vec initial_rhs;
    void newton_operator(const Integrator&, int iteration, const Vec&, const Vec&,
                         const Vec& rhs, const StepOperator&) override {
        if (!iteration && !initial_rhs.size()) initial_rhs = rhs;
    }
    void solved(int, const LinearResult&) override {}
    void accepted_contacts(const std::vector<LocalTerm>& terms, int n) override {
        material.sample(terms, n);
    }
};

int main(int argc, char** argv) try {
    if (argc != 3 || (std::string(argv[1]) != "joint" && std::string(argv[1]) != "lagged"))
        throw std::runtime_error("Usage: lagged_surface joint|lagged RUN_DIR");
    const bool lagged = std::string(argv[1]) == "lagged";
    const fs::path job = argv[2], asset = job / "input";
    check_asset_format(asset);
    int n, nf, nt, ns, steps, observe;
    double ax, az;
    std::ifstream setup(job / "adapter.txt");
    const Config wet = read_config((job / "physics.ini").string());
    if (!(setup >> n >> nf >> nt >> ns >> steps >> observe >> ax >> az) ||
        nf < 1 || n <= nf || nt < 1 || ns < 1 || steps < 1 || steps != wet.steps ||
        ax || az || wet.adaptive_cfl || wet.max_step_retries || fs::exists(asset / "active_initial.bin") ||
        fs::exists(job / "emitters.txt") || fs::exists(job / "outflows.txt") ||
        fs::exists(job / "prescribed_supports.txt") || fs::exists(job / "applied_loads.txt"))
        throw std::runtime_error("Expected a closed fluid/P1 job with static clamps and no retries");

    Eigen::setNbThreads(1);
    oneapi::tbb::global_control threads(oneapi::tbb::global_control::max_allowed_parallelism, 1);
    State rest = read_rest_state(asset, n, nf, nt, ns);
    const Vec expected_mass = rest.mass;
    Integrator sim(std::move(rest), wet);
    State& s = sim.state;
    if (!s.mass.isApprox(expected_mass, 1e-11))
        throw std::runtime_error("Rest mass mismatch");
    const Vec initial_mass = s.mass;
    s.x = load_vec(asset, "x_initial", 3*n);
    // Only remove the nonlinear potential inside the lagged solve. Its entire
    // first variation, including both wall and particle loads, is applied below.
    if (lagged) sim.cfg.surface_tension = 0;
    Trace trace;
    trace.material.enable(job, s);
    auto log = csv(job / "steps.csv",
        "step,time_s,newton,sf_terms,ss_terms,liquid_gas_start_J,wetting_start_J,"
        "fluid_surface_norm_N,solid_surface_norm_N,net_surface_N,surface_work_defect_J");
    for (int step = 1; step <= steps; ++step) {
        const FrozenWallVisibility sight(s, s.x, sim.fluid.material_rule);
        const auto start = surface_potential(s, wet, s.x, sight, true);
        const Vec initial_force = -start.gradient;
        V3 net = V3::Zero();
        for (int i = 0; i < n; ++i) net += at(initial_force, i);
        // One attempt per interval. A StepRejected terminates the run with
        // only the accepted prefix on disk. No force spans a hidden substep.
        const auto stats = sim.step(lagged ? initial_force : Vec(), &trace);
        if (stats.actual_dt != wet.dt || s.mass != initial_mass)
            throw std::runtime_error("Unexpected step size or mass change");
        trace.material.accept(step, step*wet.dt, s);
        // Both energies use the same step-start visibility, even if contacts
        // change at the next step. This is a work quadrature defect, not the
        // total mechanical energy change.
        const auto end = surface_potential(s, wet, s.x, sight, true);
        const double work = lagged ? stats.applied_work : -end.gradient.dot(s.x - sight.frozen_positions());
        log << step << ',' << step*wet.dt << ',' << stats.newton << ',' << stats.contacts << ','
            << stats.solid_contacts << ',' << start.liquid_gas << ',' << start.wetting << ','
            << initial_force.head(3*nf).norm() << ',' << initial_force.tail(3*(n-nf)).norm() << ','
            << net.norm() << ',' << work + end.energy() - start.energy() << '\n' << std::flush;
    }
    vector_file(job, "initial_rhs", trace.initial_rhs);
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
