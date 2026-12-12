// Headless observer for Fei et al.'s libWetCloth. Keep the upstream parser,
// initialisation, solver, seeding and outer time step, replacing only App/Main.
#include "TwoDSceneXMLParser.h"
#include <oneapi/tbb/global_control.h>
#include <iomanip>
#include <stdexcept>
#include <thread>

bool g_rendering_enabled = false;

// Little-endian frame header (step, cloth count, free count) then float64
// (x,y,z,vx,vy,vz,liquid volume) per vertex and per current free particle.
// Resampling can change free IDs. Never assume correspondence across frames.
static void write_frame(std::ofstream& output, const TwoDScene& scene, int step) {
  const int n = scene.getNumSoftElastoParticles();
  const auto& ids = scene.getFluidIndices();
  const int header[] = {step, n, static_cast<int>(ids.size())};
  static_assert(sizeof(int) == 4 && sizeof(scalar) == 8, "trace layout");
  output.write(reinterpret_cast<const char*>(header), sizeof header);
  const auto& x = scene.getX();
  auto write_entry = [&](int i, const VectorXs& velocity) {
    const double row[] = {x[4*i], x[4*i+1], x[4*i+2],
                          velocity[4*i], velocity[4*i+1], velocity[4*i+2],
                          scene.getFluidVol()[i]};
    output.write(reinterpret_cast<const char*>(row), sizeof row);
  };
  for (int i = 0; i < n; ++i) write_entry(i, scene.getV());
  for (int i : ids) write_entry(i, scene.getFluidV());
  output.flush();
}

int main(int argc, char** argv) {
  if (argc != 5) {
    std::cerr << "usage: wetcloth_trace scene.xml steps threads trace.bin\n";
    return 2;
  }
  int steps = std::stoi(argv[2]), threads = std::stoi(argv[3]);
  if (steps < 1 || threads < 1) return 2;
  oneapi::tbb::global_control workers(
      oneapi::tbb::global_control::max_allowed_parallelism, threads);
  Eigen::initParallel();
  Eigen::setNbThreads(std::thread::hardware_concurrency());
  srand(0x0108170F);
  std::shared_ptr<ParticleSimulation> simulation;
  Camera camera;
  scalar dt, duration, cap = 100;
  renderingutils::Color background(1., 1., 1.);
  std::string description, tag;
  bool camera_loaded = false;
  TwoDSceneXMLParser parser;
  {
    // Serialise random sampling so the paired initial condition is identical.
    oneapi::tbb::global_control serial(
        oneapi::tbb::global_control::max_allowed_parallelism, 1);
    parser.loadExecutableSimulation(argv[1], false, simulation, camera, dt, duration,
                                    cap, background, description, tag, camera_loaded, "");
  }
  if (camera_loaded) simulation->setCamera(camera);
  else simulation->centerCamera(false);
  simulation->finalInit();
  if (!(dt > 0 && steps * dt <= duration)) return 3;
  const auto& scene = simulation->observedScene();
  const auto& liq = scene.getLiquidInfo();
  std::ofstream output;
  output.exceptions(std::ios::badbit | std::ios::failbit);
  output.open(argv[4], std::ios::binary);
  output << std::setprecision(17) << "WC1 " << dt << " " << scene.getCellSize()
         << " " << scene.getNumFaces() << " " << liq.rest_contact_angle
         << " " << liq.rest_volume_fraction << " " << liq.surf_tension_coeff
         << " " << liq.use_surf_tension << " " << liq.use_drag
         << " " << liq.solve_solid << " " << liq.apply_pressure_solid
         << " " << liq.elasto_capture_rate << " " << threads << "\n";
  write_frame(output, scene, 0);
  for (int step = 1; step <= steps; ++step) {
    simulation->stepSystem(dt);
    write_frame(output, scene, step);
  }
  output.close();
}
