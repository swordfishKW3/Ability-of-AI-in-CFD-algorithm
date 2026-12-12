#pragma once
#include "gas.hpp"

struct Gradient {
    V dx, dy;
    XY temp, nu;
    XY grad(int k) const { return {dx[k], dy[k]}; }
    V along(XY d) const { return dx * d[0] + dy * d[1]; }
    void add(XY w, V dv, double dt, double ds) {
        dx += dv * w[0];
        dy += dv * w[1];
        temp += w * dt;
        nu += w * ds;
    }
};

struct Node {
    XY x;
    double vol, dist;
    bool boundary = false, wall = false;
    int degree = 0;
    double temp, mu, eddy, lambda, sensor, soundSpeed, stretch;
    V lap, hq;
    Gradient g;
};

struct Edge {
    int i, j, ij, ji;
    XY n, d, wi, wj;
    double len, inv2, stretch;
    // Average gradients, replacing their projection on the edge by a secant.
    XY corrected(XY l, XY r, double jump) const {
        XY v = (l + r) * .5;
        return v + d * ((jump - v.dot(d)) * inv2);
    }
};

inline XY stress(XY gu, XY gv, XY n) {
    double div = (2. / 3) * (gu[0] + gv[1]), shear = gu[1] + gv[0];
    return {(2 * gu[0] - div) * n[0] + shear * n[1], shear * n[0] + (2 * gv[1] - div) * n[1]};
}

[[gnu::always_inline]] inline V viscous(const Edge &e, const Node &l, const Node &r, const V &a,
                                        const V &b, B *left, B *right) {
    double mu = .5 * (l.mu + r.mu), mt = .5 * (l.eddy + r.eddy);
    double k = cp * (mu / .72 + mt / .9);
    mu += mt;
    XY gu = e.corrected(l.g.grad(U), r.g.grad(U), b[U] - a[U]);
    XY gv = e.corrected(l.g.grad(W), r.g.grad(W), b[W] - a[W]);
    XY gt = e.corrected(l.g.temp, r.g.temp, r.temp - l.temp);
    XY tau = stress(gu, gv, e.n) * mu;
    double u = .5 * (a[U] + b[U]), v = .5 * (a[W] + b[W]);
    if (left) {
        XY s = e.d * (mu * e.inv2);
        XY tx = stress(s, {}, e.n), ty = stress({}, s, e.n);
        double kt = k * e.d.dot(e.n) * e.inv2;
        // Nearest-neighbor part of d(F_inviscid - F_viscous)/dw.
        B d;
        d[1] = {0, tx[0], ty[0], 0};
        d[2] = {0, tx[1], ty[1], 0};
        d[3] = d[1] * u + d[2] * v;
        d[3][R] = -kt * l.temp / a[R];
        d[3][P] = kt / a[R];
        *left += d;
        d[3][R] = -kt * r.temp / b[R];
        d[3][P] = kt / b[R];
        *right -= d;
    }
    return {0, tau[0], tau[1], tau[0] * u + tau[1] * v + k * gt.dot(e.n)};
}

// Fully turbulent Spalart-Allmaras (no ft2). s = nu_tilde / nu_infinity.
namespace sa {
constexpr double sigma = 2. / 3, k2 = .41 * .41, cb1 = .1355, cb2 = .622;
constexpr double cw1 = cb1 / k2 + (1 + cb2) / sigma, cw2 = .3, cw3to6 = 64;
constexpr double cv13 = 7.1 * 7.1 * 7.1, ambient = 3.;
inline double fv1(double chi) {
    double c = chi * chi * chi;
    return c / (c + cv13);
}
inline double pow6(double x) {
    double z = x * x * x;
    return z * z;
}

inline double source(const Node &pt, double rho, double s, double scale) {
    double nt = s * scale, chi = nt * rho / pt.mu;
    double fv2 = 1 - chi / (1 + chi * fv1(chi));
    double omega = std::abs(pt.g.dx[W] - pt.g.dy[U]);
    double nd2 = nt / (pt.dist * pt.dist);
    double st = std::max(.3 * omega, omega + nd2 * fv2 / k2);
    double r = std::min(10., nd2 / (k2 * std::max(st, 1.e-20)));
    double g = r + cw2 * (pow6(r) - r);
    double fw = g * std::pow((1 + cw3to6) / (pow6(g) + cw3to6), 1. / 6);
    double production = cb1 * st, destruction = cw1 * fw * nd2;
    return ((production - destruction) * s + (cb2 / sigma) * scale * pt.g.nu.dot(pt.g.nu)) * pt.vol;
}
} // namespace sa
