#pragma once
// mp-iterative benchmarking -- the linear systems of the ten Krylov
// applications described in docs/applications/.
//
// Each generator assembles, in double, a small but honest instance of the
// system its application solves: the same discretization, symmetry class and
// source of ill-conditioning. They are the prototypes the application epics
// start from, and what benchmarks/krylov/application_probe measures. `m` is the
// number of grid cells per dimension.
//
// The two 2D problems come first; the other eight are 3D.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <mtl/mat/compressed2D.hpp>
#include <mtl/mat/inserter.hpp>
#include <mtl/vec/dense_vector.hpp>

#include <sw/mp_iterative/benchmark/cost_model.hpp>
#include <sw/mp_iterative/benchmark/problems.hpp>

namespace sw::mp_iterative::benchmark {

/// A sparse matrix under assembly; duplicate entries add.
class assembly {
public:
    assembly(std::size_t rows, std::size_t cols) : cols_(cols), rows_(rows) {}
    void add(std::size_t i, std::size_t j, double v) { rows_[i][j] += v; }

    std::size_t num_rows() const { return rows_.size(); }
    std::size_t num_cols() const { return cols_; }
    std::size_t nnz() const {
        std::size_t c = 0;
        for (const auto& r : rows_) c += r.size();
        return c;
    }
    const std::map<std::size_t, double>& row(std::size_t i) const { return rows_[i]; }
    double diagonal(std::size_t i) const {
        const auto it = rows_[i].find(i);
        return it == rows_[i].end() ? 0.0 : it->second;
    }

    template <typename T>
    mtl::mat::compressed2D<T> matrix() const {
        mtl::mat::compressed2D<T> A(num_rows(), num_cols());
        {   // the inserter writes A when it is destroyed, so before the return
            mtl::mat::inserter<mtl::mat::compressed2D<T>> ins(A);
            for (std::size_t i = 0; i < num_rows(); ++i)
                for (const auto& [j, v] : rows_[i]) ins[i][j] << T(v);
        }
        return A;
    }

private:
    std::size_t cols_;
    std::vector<std::map<std::size_t, double>> rows_;
};

struct application_problem {
    std::string name;
    assembly A;                       ///< the operator; for tomography, the projector
    std::vector<double> b;            ///< right-hand side
    krylov_method method;             ///< the solver the application leads with
    int param = 0;
    precond pc = precond::none;
    std::vector<double> diag{};       ///< Jacobi diagonal when it is not A's own
    std::vector<std::pair<std::size_t, std::size_t>> nullspace{};  ///< index ranges whose constant is free
    bool normal_equations = false;    ///< solve (A^T A + shift I) x = b, matrix-free
    double shift = 0;
    std::array<std::size_t, 3> grid{};  ///< cells of the field below (nz = 1 in 2D)
    std::size_t field_offset = 0;     ///< where the plotted scalar field starts in x
    std::size_t field_stride = 1;

    std::size_t n() const { return b.size(); }
};

namespace detail {

struct grid3 {
    std::size_t nx, ny, nz;
    std::size_t size() const { return nx * ny * nz; }
    std::size_t operator()(std::size_t i, std::size_t j, std::size_t k) const { return (k * ny + j) * nx + i; }
};

/// Calls f(cell, neighbour) once per interior face, the neighbour on the high side.
template <typename F>
void for_each_face(const grid3& g, F f) {
    for (std::size_t k = 0; k < g.nz; ++k)
        for (std::size_t j = 0; j < g.ny; ++j)
            for (std::size_t i = 0; i < g.nx; ++i) {
                if (i + 1 < g.nx) f(std::array{i, j, k}, std::array{i + 1, j, k}, 0);
                if (j + 1 < g.ny) f(std::array{i, j, k}, std::array{i, j + 1, k}, 1);
                if (k + 1 < g.nz) f(std::array{i, j, k}, std::array{i, j, k + 1}, 2);
            }
}

/// Bernoulli function x / (e^x - 1), the Scharfetter-Gummel weight.
inline double bernoulli(double x) { return std::abs(x) < 1e-8 ? 1 - x / 2 : x / std::expm1(x); }

} // namespace detail

// --- 1. 2D heat: a chip, its interface layer and a finned heat sink ---

/// Materials, heat and geometry of the cross-section. Lengths are fractions of
/// `width`; the layers from the bottom are die, interface, base and fins.
struct heat_sink_params {
    double k_die = 150, k_interface = 5, k_sink = 400, k_air = 0.026;   ///< W/mK
    double power = 1e4;      ///< heat in the two hot spots, W/m^3
    double width = 1;        ///< m
    std::size_t fins = 5;    ///< as wide as the gaps between them
    /// When set, the heat at (x, y) in place of the hot spots, W/m^3.
    std::function<double(double, double)> source{};

    /// One conductivity everywhere.
    static heat_sink_params uniform(double k) { return {.k_die = k, .k_interface = k, .k_sink = k, .k_air = k}; }
    /// Copper solids, and air `contrast` times less conductive.
    static heat_sink_params with_contrast(double contrast) {
        return {.k_die = 400, .k_interface = 400, .k_sink = 400, .k_air = 400 / contrast};
    }
};

/// Steady conduction: the temperature above ambient, which the fin tips have;
/// the other sides are insulated. SPD, 5-point, harmonic means at the faces.
inline application_problem heat_sink_2d(std::size_t m, const heat_sink_params& s = {}) {
    for (const double v : {s.k_die, s.k_interface, s.k_sink, s.k_air, s.width})
        if (!(v > 0 && std::isfinite(v))) throw std::invalid_argument("heat sink: conductivities and width must be positive");
    if (m == 0 || s.fins == 0) throw std::invalid_argument("heat sink: needs cells and fins");
    const detail::grid3 g{m, m, 1};
    std::vector<double> k(g.size());
    std::vector<double> q(g.size(), 0.0);
    for (std::size_t j = 0; j < m; ++j)
        for (std::size_t i = 0; i < m; ++i) {
            const double x = (i + 0.5) / m, y = (j + 0.5) / m;
            double c = s.k_air;                                             // between the fins
            if (y < 0.15) c = s.k_die;
            else if (y < 0.20) c = s.k_interface;
            else if (y < 0.35) c = s.k_sink;                                // base
            else if (std::fmod(std::floor(x * (2.0 * s.fins)), 2) == 0) c = s.k_sink;   // fins
            k[g(i, j, 0)] = c;
            if (s.source) q[g(i, j, 0)] = s.source(x, y);
            else if ((j == 0 || y < 0.05) && ((x > 0.2 && x < 0.35) || (x > 0.6 && x < 0.7))) q[g(i, j, 0)] = s.power;
        }
    application_problem p{"heat_sink_2d", assembly(g.size(), g.size()), q, krylov_method::cg, 0, precond::jacobi};
    const double h = s.width / m;
    if (!std::isnormal(h * h)) throw std::invalid_argument("heat sink: the area of a cell is out of range");
    for (auto& v : p.b)
        if (v != 0 && !std::isnormal(v *= h * h)) throw std::invalid_argument("heat sink: the heat in a cell is out of range");
    detail::for_each_face(g, [&](auto a, auto b, int) {
        const std::size_t r = g(a[0], a[1], a[2]), o = g(b[0], b[1], b[2]);
        // 2 lo hi / (lo + hi), each scaled by its own power of two, which is exact:
        // the product would leave the range of double for extreme conductivities.
        const double lo = std::min(k[r], k[o]), hi = std::max(k[r], k[o]);
        const int el = std::ilogb(lo), eh = std::ilogb(hi);
        const double t = std::scalbn(2 * std::scalbn(lo, -el) * std::scalbn(hi, -eh) / (std::scalbn(lo, -eh) + std::scalbn(hi, -eh)), el);
        p.A.add(r, r, t); p.A.add(o, o, t); p.A.add(r, o, -t); p.A.add(o, r, -t);
    });
    for (std::size_t i = 0; i < m; ++i) p.A.add(g(i, m - 1, 0), g(i, m - 1, 0), 2 * k[g(i, m - 1, 0)]);
    for (std::size_t i = 0; i < p.n(); ++i)   // every off-diagonal is at most the diagonal
        if (!std::isfinite(p.A.row(i).at(i))) throw std::invalid_argument("heat sink: the matrix is out of range");
    p.grid = {m, m, 1};
    return p;
}

// --- 2. 2D double glazing: heat carried by a recirculating flow ---

struct double_glazing_params {
    double eps = 1.0 / 200;   ///< diffusion; the cavity is 2 wide
    double wind = 1;          ///< speed of the vortex; 0 is still air, and negative turns the other way
    /// When set, the heat per unit area at (x, y), and the temperature of the
    /// walls in place of 1 at x = 1 and 0 elsewhere.
    std::function<double(double, double)> source{}, wall{};
};

/// -eps lap u + w . grad u = 0 on (-1,1)^2, w = (2y(1-x^2), -2x(1-y^2)), a hot
/// wall at x = 1. First-order upwind: nonsymmetric M-matrix.
inline application_problem double_glazing_2d(std::size_t m, const double_glazing_params& s) {
    const double eps = s.eps;
    if (!(eps > 0 && std::isfinite(eps)) || !std::isfinite(s.wind)) throw std::invalid_argument("double glazing: the diffusion must be positive, the wind finite");
    if (m == 0) throw std::invalid_argument("double glazing: needs cells");
    const detail::grid3 g{m, m, 1};
    const double h = 2.0 / m;
    application_problem p{"double_glazing_2d", assembly(g.size(), g.size()),
                          std::vector<double>(g.size(), 0.0), krylov_method::gmres, 30, precond::ilu0};
    const auto wx = [](double x, double y) { return 2 * y * (1 - x * x); };
    const auto wy = [](double x, double y) { return -2 * x * (1 - y * y); };
    detail::for_each_face(g, [&](auto a, auto b, int d) {
        const std::size_t r = g(a[0], a[1], 0), t = g(b[0], b[1], 0);
        const double x = -1 + h * (a[0] + (d == 0 ? 1.0 : 0.5)), y = -1 + h * (a[1] + (d == 1 ? 1.0 : 0.5));
        const double f = s.wind * (h * (d == 0 ? wx(x, y) : wy(x, y)));   // flux r -> t
        p.A.add(r, r, eps + std::max(f, 0.0));  p.A.add(r, t, -eps + std::min(f, 0.0));
        p.A.add(t, t, eps - std::min(f, 0.0));  p.A.add(t, r, -eps - std::max(f, 0.0));
    });
    for (std::size_t j = 0; j < m; ++j)
        for (std::size_t i = 0; i < m; ++i) {
            const std::size_t r = g(i, j, 0);
            const int walls = (i == 0) + (i + 1 == m) + (j == 0) + (j + 1 == m);
            p.A.add(r, r, 2 * eps * walls);
            const double x = -1 + h * (i + 0.5), y = -1 + h * (j + 0.5);
            const auto wall = [&](double at_x, double at_y) { return s.wall ? s.wall(at_x, at_y) : at_x == 1 ? 1.0 : 0.0; };
            if (i == 0) p.b[r] += 2 * eps * wall(-1, y);
            if (i + 1 == m) p.b[r] += 2 * eps * wall(1, y);
            if (j == 0) p.b[r] += 2 * eps * wall(x, -1);
            if (j + 1 == m) p.b[r] += 2 * eps * wall(x, 1);
            if (s.source) p.b[r] += h * h * s.source(x, y);
        }
    p.grid = {m, m, 1};
    return p;
}

inline application_problem double_glazing_2d(std::size_t m, double eps = 1.0 / 200) {
    return double_glazing_2d(m, double_glazing_params{.eps = eps});
}

// --- 3. 3D reservoir: Darcy flow through layered, channelled rock ---

/// Permeability (mD) in a box of cells, x fastest and z downwards.
struct rock {
    std::array<std::size_t, 3> cells{};
    std::vector<double> k{};                 ///< horizontal
    std::vector<double> k_vertical{};        ///< when empty, k
    double anisotropy = 1;                   ///< multiplies the vertical one
    std::array<double, 3> size{1, 1, 1};     ///< of a cell

    std::size_t n() const { return cells[0] * cells[1] * cells[2]; }
};

enum class shale { hole, closed, none };

/// The synthetic geology: random layers, winding sand channels, and a barrier
/// of shale across the middle. Its cells are random numbers, so a finer grid is
/// another reservoir of the same kind, not the same one in more detail.
struct reservoir_params {
    double contrast = 0;            ///< largest over smallest permeability; 0 keeps the one drawn, about 1e8 to 1e10
    double vertical = 0.1;          ///< vertical over horizontal permeability
    shale barrier = shale::hole;
    bool upper_wells = false;       ///< the wells end at the barrier, not at the bottom
    std::uint32_t seed = 7;
};

/// Five wells in a box of rock: an injector in the middle, producers in the corners.
struct five_spot {
    double well = 1;                ///< transmissibility of a well cell, over k times the cell's height
    std::size_t depth = 0;          ///< layers the wells reach; 0 is all
    /// When set, flow per volume at (x, y, z), and the pressure in the wells
    /// there, in place of 1 in the injector and 0 in the producers.
    std::function<double(double, double, double)> source{}, pressure{};
};

struct reservoir {
    struct perforation { std::size_t cell; double transmissibility, pressure; };
    application_problem problem;
    std::array<std::vector<perforation>, 5> wells;   ///< the injector first

    /// Flow from well w into the rock at pressures x; negative for a producer.
    double rate(std::size_t w, const std::vector<double>& x) const {
        long double q = 0;
        for (const auto& p : wells.at(w)) q += static_cast<long double>(p.transmissibility) * (p.pressure - static_cast<long double>(x[p.cell]));
        return static_cast<double>(q);
    }
};

/// -div(K grad p) = q with no flow through the sides of the box. SPD, 7-point,
/// harmonic means at the faces.
inline reservoir darcy_flow(const rock& r, const five_spot& w = {}) {
    const detail::grid3 g{r.cells[0], r.cells[1], r.cells[2]};
    const auto& kv = r.k_vertical.empty() ? r.k : r.k_vertical;
    const auto most = std::numeric_limits<std::size_t>::max();
    if (g.nx == 0 || g.ny == 0 || g.nz == 0 || g.nx > most / g.ny || g.nx * g.ny > most / g.nz || r.k.size() != g.size() || kv.size() != g.size()) throw std::invalid_argument("reservoir: a permeability for every cell");
    const auto positive = [](double v) { return v > 0 && std::isfinite(v); };
    if (!std::all_of(r.k.begin(), r.k.end(), positive) || !std::all_of(kv.begin(), kv.end(), positive) ||
        !std::all_of(r.size.begin(), r.size.end(), positive) || !positive(r.anisotropy) || !positive(w.well))
        throw std::invalid_argument("reservoir: permeabilities and sizes must be positive");

    reservoir out{{"reservoir_3d", assembly(g.size(), g.size()), std::vector<double>(g.size(), 0.0), krylov_method::cg, 0, precond::ic0}, {}};
    auto& p = out.problem;
    const auto [dx, dy, dz] = r.size;
    const std::array<double, 3> shape{dy * dz / dx, dx * dz / dy, r.anisotropy * (dx * dy / dz)};
    detail::for_each_face(g, [&](auto a, auto b, int d) {
        const std::size_t i = g(a[0], a[1], a[2]), j = g(b[0], b[1], b[2]);
        const auto& k = d == 2 ? kv : r.k;
        const double t = shape[d] * 2 * k[i] * k[j] / (k[i] + k[j]);
        if (!positive(t)) throw std::invalid_argument("reservoir: the matrix is out of range");
        p.A.add(i, i, t); p.A.add(j, j, t); p.A.add(i, j, -t); p.A.add(j, i, -t);
    });
    const auto at = [&](std::size_t x, std::size_t y, std::size_t z) { return std::array{(x + 0.5) * dx, (y + 0.5) * dy, (z + 0.5) * dz}; };
    const std::size_t depth = w.depth == 0 ? g.nz : std::min(w.depth, g.nz), ex = g.nx - 1, ey = g.ny - 1;
    const std::array<std::array<std::size_t, 2>, 5> places{{{g.nx / 2, g.ny / 2}, {0, 0}, {ex, 0}, {0, ey}, {ex, ey}}};
    for (std::size_t v = 0; v < places.size(); ++v)
        for (std::size_t z = 0; z < depth; ++z) {
            const auto [x, y] = places[v];
            const std::size_t i = g(x, y, z);
            const auto c = at(x, y, z);
            const double t = w.well * dz * r.k[i], pressure = w.pressure ? w.pressure(c[0], c[1], c[2]) : v == 0 ? 1.0 : 0.0;
            const double rock_only = p.A.diagonal(i);
            p.A.add(i, i, t);
            // A well that rounding loses leaves the matrix singular.
            if (!positive(t) || !(p.A.diagonal(i) > rock_only)) throw std::invalid_argument("reservoir: a well is out of range");
            p.b[i] += t * pressure;
            out.wells[v].push_back({i, t, pressure});
        }
    if (w.source)
        for (std::size_t z = 0; z < g.nz; ++z)
            for (std::size_t y = 0; y < g.ny; ++y)
                for (std::size_t x = 0; x < g.nx; ++x) {
                    const auto c = at(x, y, z);
                    p.b[g(x, y, z)] += dx * dy * dz * w.source(c[0], c[1], c[2]);
                }
    for (std::size_t i = 0; i < p.n(); ++i)
        if (!std::isfinite(p.A.diagonal(i)) || !std::isfinite(p.b[i])) throw std::invalid_argument("reservoir: the system is out of range");
    p.grid = r.cells;
    return out;
}

inline rock reservoir_rock(std::size_t m, const reservoir_params& s = {}) {
    if (m == 0) throw std::invalid_argument("reservoir: needs cells");
    if (!(s.contrast == 0 || (s.contrast >= 1 && std::isfinite(s.contrast)))) throw std::invalid_argument("reservoir: the contrast must be at least 1");
    const detail::grid3 g{m, m, m};
    std::mt19937 gen(s.seed);
    const auto normal = [&gen] {   // Box-Muller, the same on every standard library
        const double u = (gen() + 1.0) / 4294967297.0, v = gen() / 4294967296.0;
        return std::sqrt(-2 * std::log(u)) * std::cos(2 * pi * v);
    };
    constexpr double sand = 7, tight = -12;   // log mD
    std::vector<double> k(g.size());
    for (std::size_t z = 0; z < m; ++z) {
        const double layer = 2.5 * normal();
        for (std::size_t y = 0; y < m; ++y)
            for (std::size_t x = 0; x < m; ++x) {
                double lk = layer + 1.5 * normal();
                const double c = 0.5 * m + 0.25 * m * std::sin(2 * pi * x / m + 0.5 * z);
                if (z % 4 < 2 && std::abs(y - c) < 1.0) lk = sand;                     // channel
                const bool hole = s.barrier == shale::hole && x < m / 4 && y < m / 4;
                if (z == m / 2 && s.barrier != shale::none && !hole) lk = tight;
                k[g(x, y, z)] = lk;
            }
    }
    if (s.contrast > 0) {
        const auto [lo, hi] = std::minmax_element(k.begin(), k.end());
        const double top = *hi, stretch = top > *lo ? std::log(s.contrast) / (top - *lo) : 0;
        for (double& lk : k) lk = sand + stretch * (lk - top);
    }
    for (double& lk : k) lk = std::exp(lk);
    return {.cells = {m, m, m}, .k = std::move(k), .anisotropy = s.vertical};
}

inline reservoir reservoir_case(std::size_t m, const reservoir_params& s = {}) {
    return darcy_flow(reservoir_rock(m, s), {.depth = s.upper_wells ? std::max<std::size_t>(1, m / 2) : 0});
}

inline application_problem reservoir_3d(std::size_t m, const reservoir_params& s = {}) { return reservoir_case(m, s).problem; }

// --- 4. 3D elasticity: a loaded cantilever ---

/// Stiffness of the unit-cube trilinear hexahedron, E = 1, by 2x2x2 Gauss.
inline std::array<std::array<double, 24>, 24> hex_stiffness(double nu) {
    std::array<std::array<double, 24>, 24> K{};
    const double lambda = nu / ((1 + nu) * (1 - 2 * nu)), mu = 1 / (2 * (1 + nu));
    const double gp = 0.5 / std::sqrt(3.0);
    for (int q = 0; q < 8; ++q) {
        const std::array<double, 3> x{0.5 + (q & 1 ? gp : -gp), 0.5 + (q & 2 ? gp : -gp), 0.5 + (q & 4 ? gp : -gp)};
        std::array<std::array<double, 3>, 8> dN{};
        for (int a = 0; a < 8; ++a)
            for (int d = 0; d < 3; ++d) {
                double v = 1;
                for (int e = 0; e < 3; ++e) {
                    const bool hi = (a >> e) & 1;
                    v *= e == d ? (hi ? 1.0 : -1.0) : (hi ? x[e] : 1 - x[e]);
                }
                dN[a][d] = v;
            }
        for (int a = 0; a < 8; ++a)
            for (int b = 0; b < 8; ++b) {
                double dot = 0;
                for (int d = 0; d < 3; ++d) dot += dN[a][d] * dN[b][d];
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        K[3 * a + i][3 * b + j] += 0.125 * (lambda * dN[a][i] * dN[b][j] + mu * dN[a][j] * dN[b][i]
                                                            + (i == j ? mu * dot : 0.0));
            }
    }
    return K;
}

/// A box of unit-cube trilinear elements, each with a stiffness of its own, held
/// at some nodes and loaded at others. Lengths are in elements, forces in Young's
/// modulus times an element's face.
struct elastic_body {
    using vector3 = std::array<double, 3>;
    std::array<std::size_t, 3> elements{};
    double nu = 0.3;                                                              ///< Poisson's ratio
    std::function<double(std::size_t, std::size_t, std::size_t)> stiffness{};     ///< Young's modulus of an element; 1 when empty
    /// The displacement a node is held at, if it is. Without rigid motions left
    /// free the matrix is SPD; checking that is the caller's.
    std::function<std::optional<vector3>(std::size_t, std::size_t, std::size_t)> held{};
    std::function<vector3(std::size_t, std::size_t, std::size_t)> load{};         ///< the force on a node
};

struct elastic_system {
    application_problem problem;
    std::array<std::size_t, 3> nodes{};
    std::vector<std::ptrdiff_t> unknown;   ///< of each node, x fastest: where its three are in x, or -1 when held
};

/// The stiffness matrix over the free nodes, three displacements each, up to 81
/// entries per row.
inline elastic_system elasticity(const elastic_body& body) {
    const auto [ex, ey, ez] = body.elements;
    constexpr std::size_t most = 100000;   // along a side: products stay far from overflow
    if (ex == 0 || ey == 0 || ez == 0 || ex > most || ey > most || ez > most) throw std::invalid_argument("elasticity: needs elements, at most 1e5 along a side");
    if (!(body.nu > -1 && body.nu < 0.5)) throw std::invalid_argument("elasticity: Poisson's ratio must be between -1 and 0.5");
    if (!body.held) throw std::invalid_argument("elasticity: a body that is not held");
    const detail::grid3 g{ex + 1, ey + 1, ez + 1};
    elastic_system out{{"elasticity_3d", assembly(0, 0), {}, krylov_method::cg, 0, precond::jacobi}, {g.nx, g.ny, g.nz}, std::vector<std::ptrdiff_t>(g.size(), -1)};
    std::vector<elastic_body::vector3> at(g.size());
    std::size_t n = 0;
    const auto each = [](const detail::grid3& box, auto f) {
        for (std::size_t z = 0; z < box.nz; ++z)
            for (std::size_t y = 0; y < box.ny; ++y)
                for (std::size_t x = 0; x < box.nx; ++x) f(x, y, z);
    };
    each(g, [&](std::size_t x, std::size_t y, std::size_t z) {
        if (const auto u = body.held(x, y, z)) at[g(x, y, z)] = *u;
        else {
            out.unknown[g(x, y, z)] = static_cast<std::ptrdiff_t>(n);
            n += 3;
        }
    });
    if (n == 0 || n == 3 * g.size()) throw std::invalid_argument("elasticity: some nodes must be held, and some free");
    auto& p = out.problem;
    p.A = assembly(n, n);
    p.b.assign(n, 0.0);
    const auto K = hex_stiffness(body.nu);
    each({ex, ey, ez}, [&](std::size_t x, std::size_t y, std::size_t z) {
        const double E = body.stiffness ? body.stiffness(x, y, z) : 1.0;
        if (!(E > 0 && std::isfinite(E))) throw std::invalid_argument("elasticity: a stiffness must be positive");
        std::array<std::size_t, 8> node{};
        for (std::size_t a = 0; a < 8; ++a) node[a] = g(x + (a & 1), y + ((a >> 1) & 1), z + ((a >> 2) & 1));
        for (std::size_t r = 0; r < 24; ++r) {
            const auto row = out.unknown[node[r / 3]];
            if (row < 0) continue;
            for (std::size_t s = 0; s < 24; ++s) {
                const auto column = out.unknown[node[s / 3]];
                if (column >= 0) p.A.add(static_cast<std::size_t>(row) + r % 3, static_cast<std::size_t>(column) + s % 3, E * K[r][s]);
                else p.b[static_cast<std::size_t>(row) + r % 3] -= E * K[r][s] * at[node[s / 3]][s % 3];
            }
        }
    });
    if (body.load)
        each(g, [&](std::size_t x, std::size_t y, std::size_t z) {
            const auto row = out.unknown[g(x, y, z)];
            if (row < 0) return;
            const auto f = body.load(x, y, z);
            for (std::size_t d = 0; d < 3; ++d) p.b[static_cast<std::size_t>(row) + d] += f[d];
        });
    for (std::size_t i = 0; i < n; ++i)
        if (!(p.A.diagonal(i) > 0) || !std::isfinite(p.A.diagonal(i)) || !std::isfinite(p.b[i])) throw std::invalid_argument("elasticity: the system is out of range");
    return out;
}

/// A beam of square section with a soft sphere in every cube of it.
struct beam_params {
    std::size_t length = 3;      ///< over the height
    double nu = 0.3;
    double softness = 1e-3;      ///< stiffness of the spheres over that of the beam
    double pore = 0.3;           ///< their radius over the height; 0 for a solid beam
};

struct cantilever {
    application_problem problem;
    static constexpr double force = 1e-3;   ///< in all, downwards, spread over the nodes of the tip

    /// How far the tip goes down on average, in elements.
    double deflection(const std::vector<double>& x) const {
        long double work = 0;                // of the load, which is -force at the tip and 0 elsewhere
        for (std::size_t i = 0; i < problem.n(); ++i) work += static_cast<long double>(problem.b[i]) * x[i];
        return static_cast<double>(work / force);
    }
};

/// The beam clamped at x = 0 and pulled down at its tip, m elements high. SPD;
/// `nu` near 0.5 locks it. A common factor changes neither the iterations nor the
/// relative residual, so units are left to whoever reports the deflection.
inline cantilever cantilever_case(std::size_t m, const beam_params& s = {}) {
    if (m == 0 || m > 1000 || s.length == 0 || s.length > 1000) throw std::invalid_argument("elasticity: the beam needs 1 to 1000 elements in its height, and a length of 1 to 1000 heights");
    if (!(s.softness > 0 && std::isfinite(s.softness))) throw std::invalid_argument("elasticity: the spheres need a positive stiffness");
    if (!(s.pore >= 0 && s.pore <= 0.5)) throw std::invalid_argument("elasticity: a sphere's radius is at most half the height");
    const std::size_t tip = s.length * m;
    elastic_body body{.elements = {tip, m, m}, .nu = s.nu};
    body.stiffness = [&](std::size_t x, std::size_t y, std::size_t z) {
        const double u = std::fmod((x + 0.5) / m, 1.0) - 0.5, v = (y + 0.5) / m - 0.5, w = (z + 0.5) / m - 0.5;
        return u * u + v * v + w * w < s.pore * s.pore ? s.softness : 1.0;
    };
    body.held = [](std::size_t x, std::size_t, std::size_t) { return x == 0 ? std::optional(elastic_body::vector3{}) : std::nullopt; };
    body.load = [&](std::size_t x, std::size_t, std::size_t) {
        return elastic_body::vector3{0, 0, x == tip ? -cantilever::force / static_cast<double>((m + 1) * (m + 1)) : 0.0};
    };
    cantilever out{elasticity(body).problem};
    out.problem.grid = {tip, m + 1, m + 1};   // the free nodes
    out.problem.field_offset = 2;
    out.problem.field_stride = 3;
    return out;
}

/// The deflection Timoshenko's theory gives the solid beam: bending and shear,
/// with Cowper's shear coefficient of a square section. In elements, as above.
inline double timoshenko_deflection(std::size_t m, const beam_params& s) {
    const double h = static_cast<double>(m), L = h * static_cast<double>(s.length);
    const double bending = L * L * L / (3 * (h * h * h * h / 12)), G = 1 / (2 * (1 + s.nu)), shape = 10 * (1 + s.nu) / (12 + 11 * s.nu);
    return cantilever::force * (bending + L / (shape * G * h * h));
}

inline application_problem elasticity_3d(std::size_t m, const beam_params& s) { return cantilever_case(m, s).problem; }
inline application_problem elasticity_3d(std::size_t m, double nu = 0.3) { return elasticity_3d(m, beam_params{.nu = nu}); }

// --- 5. 3D pressure projection: a buoyant plume in a closed box ---

struct projection_params {
    double obstacle = 0;     ///< radius of a solid sphere above the plume, over the side of the box
    double leak = 0;         ///< net inflow, which a closed box cannot have: the mean of b over its root mean square without it
};

/// The pressure of a closed box of cells, one unknown to a fluid cell.
struct projection {
    application_problem problem;                      ///< A p = -div u, with unit cells
    std::array<std::size_t, 3> cells{};
    std::vector<std::ptrdiff_t> unknown;              ///< of each cell, x fastest; -1 in the solid
    std::vector<std::array<std::size_t, 3>> cell;     ///< of each unknown
};

/// The box without the cells `solid` names. Throws std::invalid_argument when
/// the fluid is not one connected region: each region has a constant of its own.
/// The right-hand side is zero.
inline projection closed_box(std::array<std::size_t, 3> cells, const std::function<bool(std::size_t, std::size_t, std::size_t)>& solid = {}) {
    std::size_t total = 1;
    for (const std::size_t n : cells) {
        if (n == 0 || total > std::numeric_limits<std::ptrdiff_t>::max() / n) throw std::invalid_argument("pressure projection: no cells, or too many");
        total *= n;
    }
    const detail::grid3 g{cells[0], cells[1], cells[2]};
    projection out{.problem = {"pressure_projection_3d", assembly(0, 0), {}, krylov_method::cg, 0, precond::jacobi}, .cells = cells, .unknown = {}, .cell = {}};
    out.unknown.assign(g.size(), -1);
    for (std::size_t k = 0; k < g.nz; ++k)
        for (std::size_t j = 0; j < g.ny; ++j)
            for (std::size_t i = 0; i < g.nx; ++i)
                if (!solid || !solid(i, j, k)) {
                    out.unknown[g(i, j, k)] = static_cast<std::ptrdiff_t>(out.cell.size());
                    out.cell.push_back({i, j, k});
                }
    const std::size_t n = out.cell.size();
    auto& p = out.problem;
    p.A = assembly(n, n);
    p.b.assign(n, 0.0);
    detail::for_each_face(g, [&](auto a, auto b, int) {
        const auto from = out.unknown[g(a[0], a[1], a[2])], to = out.unknown[g(b[0], b[1], b[2])];
        if (from < 0 || to < 0) return;
        const auto r = static_cast<std::size_t>(from), s = static_cast<std::size_t>(to);
        p.A.add(r, r, 1); p.A.add(s, s, 1); p.A.add(r, s, -1); p.A.add(s, r, -1);
    });
    std::vector<bool> reached(n, false);
    std::vector<std::size_t> next{0};
    std::size_t count = 0;
    if (n > 0) reached[0] = true;
    while (n > 0 && !next.empty()) {
        const std::size_t i = next.back();
        next.pop_back();
        ++count;
        for (const auto& [j, v] : p.A.row(i))
            if (!reached[j]) { reached[j] = true; next.push_back(j); }
    }
    if (n < 2 || count != n) throw std::invalid_argument("pressure projection: the fluid must be one region of at least two cells");
    p.nullspace = {{0, n}};
    if (n == g.size()) p.grid = cells;
    return out;
}

/// The pressure equation of an incompressible flow step, all walls solid: SPD
/// but singular, the constant pressure is free. b is a velocity divergence.
inline projection projection_case(std::size_t m, const projection_params& s = {}) {
    if (m < 2 || m > 1000) throw std::invalid_argument("pressure projection: 2 to 1000 cells per side");
    if (!(s.obstacle >= 0 && s.obstacle <= 0.3)) throw std::invalid_argument("pressure projection: the sphere's radius is at most 0.3 of the side");
    if (!(s.leak >= 0 && std::isfinite(s.leak))) throw std::invalid_argument("pressure projection: the leak must not be negative");
    const double h = 1.0 / m;
    auto out = closed_box({m, m, m}, [&](std::size_t i, std::size_t j, std::size_t k) {
        const double x = (i + 0.5) * h - 0.5, y = (j + 0.5) * h - 0.5, z = (k + 0.5) * h - 0.65;
        return x * x + y * y + z * z < s.obstacle * s.obstacle;
    });
    const auto up = [&](double x, double y, double z) {   // the unprojected rising plume
        const double r2 = (x - 0.5) * (x - 0.5) + (y - 0.45) * (y - 0.45);
        return std::exp(-40 * r2) * std::exp(-20 * (z - 0.35) * (z - 0.35));
    };
    auto& p = out.problem;
    const detail::grid3 g{m, m, m};
    detail::for_each_face(g, [&](auto a, auto b, int d) {
        const auto r = out.unknown[g(a[0], a[1], a[2])], t = out.unknown[g(b[0], b[1], b[2])];
        if (d != 2 || r < 0 || t < 0) return;
        const double w = up((a[0] + 0.5) * h, (a[1] + 0.5) * h, (a[2] + 1.0) * h);
        p.b[static_cast<std::size_t>(r)] -= w;
        p.b[static_cast<std::size_t>(t)] += w;
    });
    if (s.leak > 0) {
        long double squares = 0;
        for (const double v : p.b) squares += static_cast<long double>(v) * v;
        const double mean = s.leak * static_cast<double>(std::sqrt(squares / static_cast<long double>(p.n())));
        for (double& v : p.b) v += mean;
    }
    return out;
}

inline application_problem pressure_projection_3d(std::size_t m) { return projection_case(m).problem; }

// --- 6. 3D Stokes: a lid-driven cavity of viscous fluid ---

/// Staggered (MAC) velocities and pressure, [L G; G^T 0]: symmetric
/// indefinite, one block with a zero diagonal. The preconditioner is
/// diag(L) and the identity on the scaled pressure.
inline application_problem stokes_3d(std::size_t m) {
    const std::array<detail::grid3, 3> f{detail::grid3{m - 1, m, m}, detail::grid3{m, m - 1, m}, detail::grid3{m, m, m - 1}};
    const detail::grid3 g{m, m, m};
    const std::array<std::size_t, 4> off{0, f[0].size(), 2 * f[0].size(), 3 * f[0].size()};
    const std::size_t n = off[3] + g.size();
    application_problem p{"stokes_3d", assembly(n, n), std::vector<double>(n, 0.0), krylov_method::minres, 0, precond::jacobi};
    for (int c = 0; c < 3; ++c) {
        const auto& q = f[c];
        const std::array<std::size_t, 3> dims{q.nx, q.ny, q.nz};
        for (std::size_t k = 0; k < q.nz; ++k)
            for (std::size_t j = 0; j < q.ny; ++j)
                for (std::size_t i = 0; i < q.nx; ++i) {
                    const std::size_t r = off[c] + q(i, j, k);
                    const std::array<std::size_t, 3> at{i, j, k};
                    double diag = 0;
                    for (int d = 0; d < 3; ++d)
                        for (int s = -1; s <= 1; s += 2) {
                            const bool wall = s < 0 ? at[d] == 0 : at[d] + 1 == dims[d];
                            diag += wall && d != c ? 2 : 1;   // a tangential wall is half a cell away
                            if (!wall) {
                                auto nb = at;
                                nb[d] = s < 0 ? nb[d] - 1 : nb[d] + 1;
                                p.A.add(r, off[c] + q(nb[0], nb[1], nb[2]), -1);
                            } else if (c == 0 && d == 2 && s > 0) {
                                p.b[r] += 2;                  // the lid moves in x
                            }
                        }
                    p.A.add(r, r, diag);
                    auto hi = at;
                    ++hi[c];
                    const std::size_t lo_p = off[3] + g(i, j, k), hi_p = off[3] + g(hi[0], hi[1], hi[2]);
                    p.A.add(r, hi_p, 1);  p.A.add(hi_p, r, 1);
                    p.A.add(r, lo_p, -1); p.A.add(lo_p, r, -1);
                }
    }
    p.diag.resize(n, 1.0);
    for (std::size_t i = 0; i < off[3]; ++i) p.diag[i] = p.A.diagonal(i);
    p.nullspace = {{off[3], n}};
    p.grid = {m, m, m};
    p.field_offset = off[3];
    return p;
}

// --- 7. 3D Helmholtz: a time-harmonic source in a lossy, layered medium ---

/// -lap u - (1 + 0.1 i) k^2 u = f, split into real and imaginary parts:
/// [R -S; S R], nonsymmetric and indefinite. k h = 0.7 in the slow layer.
inline application_problem helmholtz_3d(std::size_t m) {
    const detail::grid3 g{m, m, m};
    const std::size_t N = g.size();
    application_problem p{"helmholtz_3d", assembly(2 * N, 2 * N), std::vector<double>(2 * N, 0.0), krylov_method::idr_s, 4};
    for (std::size_t z = 0; z < m; ++z)
        for (std::size_t y = 0; y < m; ++y)
            for (std::size_t x = 0; x < m; ++x) {
                const std::size_t r = g(x, y, z);
                const double kh = z < m / 2 ? 0.7 : 0.5, kh2 = kh * kh;
                p.A.add(r, r, 6 - kh2);          p.A.add(r, N + r, 0.1 * kh2);
                p.A.add(N + r, r, -0.1 * kh2);   p.A.add(N + r, N + r, 6 - kh2);
            }
    detail::for_each_face(g, [&](auto a, auto b, int) {
        const std::size_t r = g(a[0], a[1], a[2]), s = g(b[0], b[1], b[2]);
        for (std::size_t o : {std::size_t{0}, N}) { p.A.add(o + r, o + s, -1); p.A.add(o + s, o + r, -1); }
    });
    p.b[g(m / 3, m / 2, m / 3)] = 1.0;
    p.grid = {m, m, m};
    return p;
}

// --- 8. 3D semiconductor: electrons across a p-n junction ---

/// Electron continuity in densities, Scharfetter-Gummel fluxes over a junction
/// of `drop` thermal voltages, with recombination and a light spot. The
/// solution spans about e^drop. `unit` is the density called 1, in cm^-3: 1 for
/// raw densities, 1e17 (the doping) for the usual scaling. Nonsymmetric
/// M-matrix.
inline application_problem semiconductor_3d(std::size_t m, double drop = 28.0, double unit = 1.0) {
    const detail::grid3 g{m, m, m};
    application_problem p{"semiconductor_3d", assembly(g.size(), g.size()),
                          std::vector<double>(g.size(), 0.0), krylov_method::bicgstab, 0, precond::ilu0};
    const auto psi = [&](std::array<std::size_t, 3> c) {   // n-type well in a p-type block
        const double x = (c[0] + 0.5) / m - 0.5, y = (c[1] + 0.5) / m - 0.5, z = (c[2] + 0.5) / m;
        const double depth = 0.55 - 0.25 * std::exp(-12 * (x * x + y * y));
        return drop / (1 + std::exp(-(z - depth) * 25));
    };
    detail::for_each_face(g, [&](auto a, auto b, int) {
        const std::size_t r = g(a[0], a[1], a[2]), s = g(b[0], b[1], b[2]);
        const double d = psi(b) - psi(a);
        const double out = detail::bernoulli(d), in = detail::bernoulli(-d);
        // flux r -> s = B(-(psi_s - psi_r)) n_r - B(psi_s - psi_r) n_s
        p.A.add(r, r, in);  p.A.add(r, s, -out);
        p.A.add(s, s, out); p.A.add(s, r, -in);
    });
    const double n_plus = 1e17 / unit, n_minus = n_plus * std::exp(-drop);
    for (std::size_t z = 0; z < m; ++z)
        for (std::size_t y = 0; y < m; ++y)
            for (std::size_t x = 0; x < m; ++x) {
                const std::size_t r = g(x, y, z);
                p.A.add(r, r, 1e-3);                                         // recombination
                p.b[r] += 1e-3 * n_plus * std::exp(psi({x, y, z}) - drop);   // equilibrium generation
                if (z == 0)     { p.A.add(r, r, 2); p.b[r] += 2 * n_minus; }
                if (z + 1 == m) { p.A.add(r, r, 2); p.b[r] += 2 * n_plus; }
            }
    p.b[g(m / 2, m / 2, m / 5)] += 1e8 / unit;                                     // absorbed light
    p.grid = {m, m, m};
    return p;
}

// --- 9. 3D quantum: one shift-and-invert step for an excited orbital ---

/// (H - sigma I) x = b for hydrogen in a box, H = -1/2 lap - 1/r (Hartree
/// units), sigma next to the 2p level: symmetric indefinite, nearly singular.
inline application_problem quantum_orbital_3d(std::size_t m, double sigma = -0.13) {
    const detail::grid3 g{m, m, m};
    const double L = 24.0, h = L / m;
    application_problem p{"quantum_orbital_3d", assembly(g.size(), g.size()),
                          std::vector<double>(g.size(), 0.0), krylov_method::minres};
    for (std::size_t z = 0; z < m; ++z)
        for (std::size_t y = 0; y < m; ++y)
            for (std::size_t x = 0; x < m; ++x) {
                const double X = (x + 0.5) * h - L / 2, Y = (y + 0.5) * h - L / 2, Z = (z + 0.5) * h - L / 2;
                const double r = std::max(std::sqrt(X * X + Y * Y + Z * Z), h / 2);   // odd m: a cell on the nucleus
                const std::size_t i = g(x, y, z);
                p.A.add(i, i, 3 / (h * h) - 1 / r - sigma);
                p.b[i] = (Z + 0.3 * X + 0.5) * std::exp(-r / 3);   // a rough guess with p and s parts
            }
    detail::for_each_face(g, [&](auto a, auto b, int) {
        const std::size_t r = g(a[0], a[1], a[2]), s = g(b[0], b[1], b[2]);
        p.A.add(r, s, -0.5 / (h * h)); p.A.add(s, r, -0.5 / (h * h));
    });
    p.grid = {m, m, m};
    return p;
}

// --- 10. 3D tomography: a volume from its projections ---

/// The density the scan is of: a shell, two inclusions and a dense marker.
inline double tomography_phantom(double x, double y, double z) {
    const auto in = [&](double a, double b, double c, double r) {
        return (x - a) * (x - a) + (y - b) * (y - b) + (z - c) * (z - c) < r * r;
    };
    double v = 0;
    if (in(0, 0, 0, 0.85)) v = 1.0;
    if (in(0, 0, 0, 0.70)) v = 0.3;
    if (in(0.25, 0.1, 0.1, 0.25)) v = 0.8;
    if (in(-0.3, -0.2, -0.2, 0.2)) v = 0.0;
    if (in(-0.1, 0.35, 0.2, 0.12)) v = 2.0;
    return v;
}

/// Parallel-beam rays about the z axis, sampled with bilinear weights, plus 1%
/// noise. Solved as (A^T A + shift I) x = A^T d, so the condition number is
/// the square of the projector's. `p.b` is A^T d.
inline application_problem tomography_3d(std::size_t m, double shift = 1e-4) {
    const detail::grid3 g{m, m, m};
    const std::size_t angles = m;
    assembly P(angles * m * m, g.size());
    const double c = 0.5 * (static_cast<double>(m) - 1);
    for (std::size_t a = 0; a < angles; ++a) {
        const double th = pi * a / angles, ct = std::cos(th), st = std::sin(th);
        for (std::size_t z = 0; z < m; ++z)
            for (std::size_t u = 0; u < m; ++u)
                for (std::size_t t = 0; t < m; ++t) {
                    const double x = c + (u - c) * ct - (t - c) * st, y = c + (u - c) * st + (t - c) * ct;
                    if (x < 0 || y < 0 || x > 2 * c || y > 2 * c) continue;
                    const std::size_t i = std::min(static_cast<std::size_t>(x), m - 2), j = std::min(static_cast<std::size_t>(y), m - 2);
                    const double fx = x - i, fy = y - j;
                    const std::size_t ray = (a * m + z) * m + u;
                    const double w[4] = {(1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy};
                    for (std::size_t q = 0; q < 4; ++q)
                        if (w[q] > 1e-12) P.add(ray, g(i + (q & 1), j + (q >> 1), z), w[q] / m);
                }
    }
    std::vector<double> b(g.size(), 0.0);
    std::mt19937 gen(11);
    for (std::size_t r = 0; r < P.num_rows(); ++r) {
        double d = 0;
        for (const auto& [j, w] : P.row(r)) {
            const double x = (j % m - c) / (c + 0.5), y = (j / m % m - c) / (c + 0.5), z = (j / (m * m) - c) / (c + 0.5);
            d += w * tomography_phantom(x, y, z);
        }
        d *= 1 + 0.01 * (2.0 * gen() / 4294967295.0 - 1);
        for (const auto& [j, w] : P.row(r)) b[j] += w * d;
    }
    application_problem p{"tomography_3d", std::move(P), std::move(b), krylov_method::cg};
    p.normal_equations = true;
    p.shift = shift;
    p.grid = {m, m, m};
    return p;
}

/// All ten, at sizes an emulated type can solve in seconds to minutes.
/// `scale` multiplies the grid cells per dimension; `only` keeps one problem.
/// Throws std::invalid_argument for a scale outside (0, 100] or an unknown name.
inline std::vector<std::pair<std::string, std::function<application_problem()>>> application_suite(double scale = 1.0,
                                                                                                   const std::string& only = "all") {
    if (!(scale > 0 && scale <= 100)) throw std::invalid_argument("the scale must be above 0 and at most 100");
    const auto s = [scale](double m) { return std::max<std::size_t>(4, static_cast<std::size_t>(std::lround(m * scale))); };
    std::vector<std::pair<std::string, std::function<application_problem()>>> suite{
        {"heat_sink_2d",           [=] { return heat_sink_2d(s(48)); }},
        {"double_glazing_2d",      [=] { return double_glazing_2d(s(48)); }},
        {"reservoir_3d",           [=] { return reservoir_3d(s(16)); }},
        {"elasticity_3d",          [=] { return elasticity_3d(s(6)); }},
        {"pressure_projection_3d", [=] { return pressure_projection_3d(s(16)); }},
        {"stokes_3d",              [=] { return stokes_3d(s(10)); }},
        {"helmholtz_3d",           [=] { return helmholtz_3d(s(14)); }},
        {"semiconductor_3d",       [=] { return semiconductor_3d(s(16)); }},
        {"quantum_orbital_3d",     [=] { return quantum_orbital_3d(s(18)); }},
        {"tomography_3d",          [=] { return tomography_3d(s(12)); }},
    };
    if (only == "all") return suite;
    for (auto& entry : suite)
        if (entry.first == only) return {entry};
    throw std::invalid_argument("unknown problem: " + only);
}

} // namespace sw::mp_iterative::benchmark
