// Headless launcher for the free-surface branch of PeriDyno SIUnifiedFluid.
// Kernels, vectors, matrices and SpikyKernel are compiled from the pinned checkout.
#include "Matrix/Matrix3x3.h"
#include "Kernel.h"
#include <fstream>
#include <iomanip>

#define STR_HELPER(x) #x
#define STR(x) STR_HELPER(x)

namespace dyno {
void check(cudaError_t e) {
    if (e != cudaSuccess) throw std::runtime_error(cudaGetErrorString(e));
}

template<class T>
struct DArray {
    T* data;
    int count;
    __device__ int size() const { return count; }
    __device__ T& operator[](int i) { return data[i]; }
};
template<class T> using List = DArray<T>;
template<class T> using DArrayList = DArray<List<T>>;

#include "fluid.cuh"

template<class T>
struct Buffer {
    DArray<T> a;
    explicit Buffer(int n): a{nullptr, n} { check(cudaMalloc(&a.data, bytes())); }
    ~Buffer() { cudaFree(a.data); }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    size_t bytes() const { return size_t(a.count) * sizeof(T); }
    void clear(int value = 0) { check(cudaMemset(a.data, value, bytes())); }
    void copy(const Buffer<T>& src) {
        check(cudaMemcpyAsync(a.data, src.a.data, bytes(), cudaMemcpyDeviceToDevice));
    }
};

struct Weight {
    __device__ Real operator()(Real r, Real h, Real scale) const {
        return SpikyKernel<Real>::weight(r, h, scale);
    }
};
struct Gradient {
    __device__ Real operator()(Real r, Real h, Real scale) const {
        return SpikyKernel<Real>::gradient(r, h, scale);
    }
};

// ParticleApproximation::calculateScalingFactor, specialized to KT_Spiky.
Real latticeScale(Real dx, Real h) {
    int m = int(h / dx + 1);
    Real total = 0;
    for (int i = -m; i <= m; ++i)
        for (int j = -m; j <= m; ++j)
            for (int k = -m; k <= m; ++k) {
                Real x = i * dx, y = j * dx, z = k * dx;
                total += dx * dx * dx * SpikyKernel<Real>::weight(std::sqrt(x*x + y*y + z*z), h, 1);
            }
    return 1 / total;
}

// Preserve particle IDs. Match NeighborPointQuery's d < h, including self.
// Hash collisions are resolved by the exact cell key. Fail rather than truncate.
constexpr int capacity = 256;
__device__ unsigned bucket(int3 p, unsigned n) {
    return ((p.x * 73856093u) ^ (p.y * 19349663u) ^ (p.z * 83492791u)) % n;
}

__global__ void indexGrid(DArray<Vec3f> p, Real h, DArray<int3> cell, DArray<int> head, DArray<int> next) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= p.size()) return;
    int3 c = make_int3(int(floorf(p[i][0]/h)), int(floorf(p[i][1]/h)), int(floorf(p[i][2]/h)));
    cell[i] = c;
    next[i] = atomicExch(&head[bucket(c, head.size())], i);
}

__global__ void neighbors(DArray<Vec3f> p, Real h, DArray<int3> cell, DArray<int> head,
                          DArray<int> next, DArrayList<int> lists, int* ids, int* overflow) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= p.size()) return;
    int3 a = cell[i];
    int n = 0;
    for (int x = -1; x <= 1; ++x)
        for (int y = -1; y <= 1; ++y)
            for (int z = -1; z <= 1; ++z) {
                int3 c = make_int3(a.x + x, a.y + y, a.z + z);
                for (int j = head[bucket(c, head.size())]; j != -1; j = next[j]) {
                    int3 b = cell[j];
                    if (b.x != c.x || b.y != c.y || b.z != c.z || (p[i] - p[j]).norm() >= h) continue;
                    if (n == capacity) {
                        atomicExch(overflow, 1);
                        lists[i] = {ids + i * capacity, 0};
                        return;
                    }
                    ids[i * capacity + n++] = j;
                }
            }
    lists[i] = {ids + i * capacity, n};
}

void solve() {
    int n, steps, iters;
    Real dt, dx, rho0, gravity, lambda, mu, kappa, gamma;
    std::ifstream config("config.txt");
    if (!(config >> n >> steps >> iters >> dt >> dx >> rho0 >> gravity >> lambda >> mu >> kappa >> gamma)
            || n < 1 || n > INT_MAX / capacity || steps < 1 || iters < 1 || dt <= 0 || dx <= 0 || rho0 <= 0)
        throw std::runtime_error("Invalid config.txt");
    static_assert(sizeof(Vec3f) == 3 * sizeof(float));
    const int blocks = cudaGridSize(n, BLOCK_SIZE);
    const Real h = 3 * dx, mass = dx * dx * dx * rho0, scale = latticeScale(dx, h);
    std::cout << std::setprecision(9) << "dx " << dx << " dt " << dt << " scale " << scale
              << " mass " << mass << " iterations " << iters << '\n';
    Buffer<Vec3f> pos(n), vel(n), X(n), Y(n), star(n), src(n);
    Buffer<Mat3f> mat(n);
    Buffer<Real> rho(n);
    Buffer<int> head(2*n + 1), next(n), ids(n*capacity), overflow(1);
    Buffer<int3> cells(n);
    Buffer<List<int>> lists(n);
    std::vector<float> host(7 * n);
    std::ifstream input("initial.bin", std::ios::binary);
    input.exceptions(std::ios::failbit | std::ios::badbit);
    for (auto a: {pos.a, vel.a}) {
        input.read(reinterpret_cast<char*>(host.data()), pos.bytes());
        check(cudaMemcpy(a.data, host.data(), pos.bytes(), cudaMemcpyHostToDevice));
    }
    std::ofstream output("frames.bin", std::ios::binary);
    output.exceptions(std::ios::failbit | std::ios::badbit);
    auto density = [&] {
        SD_ComputeDensity<<<blocks, BLOCK_SIZE>>>(rho.a, pos.a, lists.a, h, mass, Weight{}, scale);
    };
    overflow.clear();
    for (int frame = 0; frame <= steps; ++frame) {
        head.clear(-1);
        indexGrid<<<blocks, BLOCK_SIZE>>>(pos.a, h, cells.a, head.a, next.a);
        neighbors<<<blocks, BLOCK_SIZE>>>(pos.a, h, cells.a, head.a, next.a, lists.a, ids.a.data, overflow.a.data);
        int failed;
        check(cudaMemcpy(&failed, overflow.a.data, sizeof(int), cudaMemcpyDeviceToHost));
        if (failed) throw std::runtime_error("Neighbor capacity exceeded at frame " + std::to_string(frame));
        density(); // Export endpoint density, not the previous fixed point iterate's value.
        check(cudaMemcpy(host.data(), pos.a.data, pos.bytes(), cudaMemcpyDeviceToHost));
        check(cudaMemcpy(host.data()+3*n, vel.a.data, vel.bytes(), cudaMemcpyDeviceToHost));
        check(cudaMemcpy(host.data()+6*n, rho.a.data, rho.bytes(), cudaMemcpyDeviceToHost));
        if (!std::all_of(host.begin(), host.end(), [](float f){ return std::isfinite(f); }))
            throw std::runtime_error("Non-finite output at frame " + std::to_string(frame));
        output.write(reinterpret_cast<char*>(host.data()), host.size()*sizeof(float));
        output.flush();
        if (frame == steps) break;

        // Host order follows SemiImplicitUnifiedFluidSolver::compute. Iteration 0
        // uses density at X and the predicted Y. Keep neighbors fixed for this step.
        X.copy(pos);
        SIUFS_PredictVelocity<<<blocks, BLOCK_SIZE>>>(star.a, X.a, vel.a, Vec3f(0, gravity, 0), dt);
        Y.copy(star);
        for (int iter = 0; iter < iters; ++iter) {
            if (iter) density();
            mat.clear();
            src.clear();
            SIUFS_CalculateSourceForIncompressibility<<<blocks, BLOCK_SIZE>>>(
                mat.a, src.a, Y.a, star.a, X.a, rho.a, lists.a, rho0, kappa, h, dx, dt, Gradient{}, scale);
            SIUFS_CalculateSourceForViscosity<<<blocks, BLOCK_SIZE>>>(
                mat.a, src.a, Y.a, star.a, X.a, lists.a, rho0, lambda, mu, h, dt, Weight{}, scale);
            SIUFS_ComputeSourceForSurfaceTension<<<blocks, BLOCK_SIZE>>>(
                mat.a, src.a, Y.a, star.a, lists.a, gamma, dx, h, dt, 1);
            SIUFS_CalculateNewPosition<<<blocks, BLOCK_SIZE>>>(
                pos.a, Y.a, star.a, X.a, mat.a, src.a, rho.a, rho0, dt, mass);
            Y.copy(pos);
        }
        SIUFS_UpdateVelocity<<<blocks, BLOCK_SIZE>>>(vel.a, pos.a, X.a, dt);
        check(cudaGetLastError());
    }
    output.close();
}
}  // namespace dyno

int main(int argc, char** argv) try {
    dyno::check(cudaSetDevice(0));
    cudaDeviceProp gpu;
    dyno::check(cudaGetDeviceProperties(&gpu, 0));
    if (argc == 2 && std::string(argv[1]) == "--version") {
        std::cout << "{\"version\":\"1.5.0\",\"commit\":\"" STR(UPSTREAM_COMMIT)
                  << "\",\"backend\":\"CUDA FP32\",\"gpu\":\"" << gpu.name
                  << "\",\"cuda\":" << CUDART_VERSION << ",\"protocol\":1}\n";
        return 0;
    }
    dyno::solve();
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
