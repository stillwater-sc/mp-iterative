#pragma once
// mp-iterative benchmarking -- a rising plume of smoke, one projection a step.
//
// Stam's stable fluids on a staggered grid of unit cells and unit time steps:
// warm smoke at the bottom of a closed box is lifted, everything is carried
// along with the flow, and a projection makes the velocity free of divergence.
// All of it is in double except the projection, which the caller solves. So the
// precision of the pressure is the only difference between two runs.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <utility>
#include <vector>

#include <sw/mp_iterative/benchmark/application_problems.hpp>

namespace sw::mp_iterative::benchmark {

class smoke_plume {
public:
    /// Returns p with A p = b to an absolute residual of `tolerance`.
    using projector = std::function<std::vector<double>(const std::vector<double>& b, double tolerance)>;

    /// `box` is copied. The smoke enters below its middle with every step.
    explicit smoke_plume(const projection& box, double lift = 0.05)
        : box_(box), lift_(lift), smoke_(box.unknown.size(), 0.0), pressure_(box.problem.n(), 0.0) {
        for (std::size_t d = 0; d < 3; ++d) velocity_[d].assign(faces(d).size(), 0.0);
        enter();
    }

    /// One time step. The projection is to `rtol` of the divergence it finds. A
    /// warm start takes the gradient of the last pressure off first, in double, and
    /// has the caller solve for the change only, which to first order is the same as
    /// a first guess. When that alone meets the tolerance nothing is solved.
    ///
    /// With `each` above 0 the caller solves to no less than `each` of what is left,
    /// and is called again until the tolerance is met or a call fails to halve the
    /// divergence. Since that is measured in double, this is iterative refinement.
    void step(double rtol, bool warm, const projector& solve, double each = 0) {
        for (std::size_t k = 1; k < box_.cells[2]; ++k)
            for (std::size_t j = 0; j < box_.cells[1]; ++j)
                for (std::size_t i = 0; i < box_.cells[0]; ++i)
                    if (open(2, {i, j, k})) velocity_[2][faces(2)(i, j, k)] += lift_ * (smoke_[cell(i, j, k - 1)] + smoke_[cell(i, j, k)]) / 2;
        carry();
        enter();
        auto b = inflow();
        unprojected_ = norm(b);
        if (!warm) std::fill(pressure_.begin(), pressure_.end(), 0.0);
        else if (norm(pressure_) > 0) {
            push(pressure_);
            b = inflow();
        }
        const double tolerance = rtol * unprojected_;
        double left = norm(b);
        while (!(left <= tolerance)) {
            const auto change = solve(b, std::max(tolerance, each * left));
            push(change);
            for (std::size_t i = 0; i < change.size(); ++i) pressure_[i] += change[i];
            if (!(each > 0)) return;
            b = inflow();
            const double before = left;
            left = norm(b);
            if (!(left < 0.5 * before)) return;
        }
    }

    /// -div u in each fluid cell: the right-hand side.
    std::vector<double> inflow() const {
        std::vector<double> b(box_.problem.n());
        for (std::size_t n = 0; n < b.size(); ++n) {
            const auto [i, j, k] = box_.cell[n];
            b[n] = velocity_[0][faces(0)(i, j, k)] - velocity_[0][faces(0)(i + 1, j, k)]
                 + velocity_[1][faces(1)(i, j, k)] - velocity_[1][faces(1)(i, j + 1, k)]
                 + velocity_[2][faces(2)(i, j, k)] - velocity_[2][faces(2)(i, j, k + 1)];
        }
        return b;
    }
    /// What the last projection left, over what it found.
    double divergence_left() const { return unprojected_ > 0 ? norm(inflow()) / unprojected_ : 0; }
    double fastest() const {
        double v = 0;
        for (const auto& part : velocity_)
            for (const double u : part) v = std::max(v, std::abs(u));
        return v;
    }
    const std::vector<double>& smoke() const { return smoke_; }   ///< in every cell, x fastest
    const std::array<std::vector<double>, 3>& velocity() const { return velocity_; }
    const std::vector<double>& pressure() const { return pressure_; }

private:
    static double norm(const std::vector<double>& v) {
        double s = 0;
        for (const double x : v) s += x * x;
        return std::sqrt(s);
    }
    /// The faces across direction d, walls included.
    detail::grid3 faces(std::size_t d) const {
        auto n = box_.cells;
        ++n[d];
        return {n[0], n[1], n[2]};
    }
    std::size_t cell(std::size_t i, std::size_t j, std::size_t k) const { return detail::grid3{box_.cells[0], box_.cells[1], box_.cells[2]}(i, j, k); }
    bool fluid(std::size_t i, std::size_t j, std::size_t k) const { return box_.unknown[cell(i, j, k)] >= 0; }
    /// Fluid on both sides of the face.
    bool open(std::size_t d, std::array<std::size_t, 3> f) const {
        if (f[d] == 0 || f[d] == box_.cells[d] || !fluid(f[0], f[1], f[2])) return false;
        --f[d];
        return fluid(f[0], f[1], f[2]);
    }
    template <typename F>
    static void each(const detail::grid3& g, F f) {
        for (std::size_t k = 0; k < g.nz; ++k)
            for (std::size_t j = 0; j < g.ny; ++j)
                for (std::size_t i = 0; i < g.nx; ++i) f(std::array<std::size_t, 3>{i, j, k}, g(i, j, k));
    }

    void enter() {
        const auto [nx, ny, nz] = box_.cells;
        each({nx, ny, nz}, [&](const auto& c, std::size_t n) {
            const double x = (c[0] + 0.5) / nx - 0.5, y = (c[1] + 0.5) / ny - 0.45, z = (c[2] + 0.5) / nz;
            if (x * x + y * y < 0.0225 && z > 0.05 && z < 0.25 && box_.unknown[n] >= 0) smoke_[n] = 1;
        });
    }
    /// u -= grad p.
    void push(const std::vector<double>& p) {
        for (std::size_t d = 0; d < 3; ++d)
            each(faces(d), [&](auto f, std::size_t at) {
                if (!open(d, f)) return;
                const double above = p[static_cast<std::size_t>(box_.unknown[cell(f[0], f[1], f[2])])];
                --f[d];
                velocity_[d][at] += p[static_cast<std::size_t>(box_.unknown[cell(f[0], f[1], f[2])])] - above;
            });
    }
    /// v at a point in units of its own grid's points, linear in between.
    static double at(const std::vector<double>& v, const detail::grid3& g, std::array<double, 3> x) {
        const std::array<std::size_t, 3> n{g.nx, g.ny, g.nz};
        std::array<std::size_t, 3> low{}, high{};
        for (std::size_t d = 0; d < 3; ++d) {
            x[d] = std::clamp(x[d], 0.0, static_cast<double>(n[d] - 1));
            low[d] = static_cast<std::size_t>(x[d]);
            high[d] = std::min(low[d] + 1, n[d] - 1);
            x[d] -= static_cast<double>(low[d]);
        }
        double s = 0;
        for (int c = 0; c < 8; ++c)
            s += (c & 1 ? x[0] : 1 - x[0]) * (c & 2 ? x[1] : 1 - x[1]) * (c & 4 ? x[2] : 1 - x[2])
               * v[g(c & 1 ? high[0] : low[0], c & 2 ? high[1] : low[1], c & 4 ? high[2] : low[2])];
        return s;
    }
    /// The velocity at a point, in cells from the corner of the box.
    std::array<double, 3> flow(const std::array<double, 3>& x) const {
        std::array<double, 3> u{};
        for (std::size_t d = 0; d < 3; ++d) {
            auto on = x;
            for (std::size_t a = 0; a < 3; ++a)
                if (a != d) on[a] -= 0.5;
            u[d] = at(velocity_[d], faces(d), on);
        }
        return u;
    }
    /// Every value is that of the place the flow comes from, one step back.
    void carry() {
        const auto from = [&](std::array<double, 3> x) {
            const auto u = flow(x);
            for (std::size_t d = 0; d < 3; ++d) x[d] -= u[d];
            return x;
        };
        auto velocity = velocity_;
        auto smoke = smoke_;
        for (std::size_t d = 0; d < 3; ++d)
            each(faces(d), [&](const auto& f, std::size_t n) {
                velocity[d][n] = 0;
                if (!open(d, f)) return;
                std::array<double, 3> x{f[0] + 0.5, f[1] + 0.5, f[2] + 0.5};
                x[d] -= 0.5;
                velocity[d][n] = flow(from(x))[d];
            });
        each({box_.cells[0], box_.cells[1], box_.cells[2]}, [&](const auto& c, std::size_t n) {
            if (box_.unknown[n] < 0) return;
            auto x = from({c[0] + 0.5, c[1] + 0.5, c[2] + 0.5});
            for (double& v : x) v -= 0.5;
            smoke[n] = at(smoke_, {box_.cells[0], box_.cells[1], box_.cells[2]}, x);
        });
        velocity_ = std::move(velocity);
        smoke_ = std::move(smoke);
    }

    projection box_;
    double lift_;
    std::array<std::vector<double>, 3> velocity_;
    std::vector<double> smoke_, pressure_;
    double unprojected_ = 0;
};

} // namespace sw::mp_iterative::benchmark
