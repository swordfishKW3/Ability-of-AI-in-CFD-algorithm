#pragma once
#include "linear.hpp"

using V = Vec<4>;
using B = Mat<4>;
using XY = Vec<2>;
constexpr double gammaAir = 1.4, gm = 0.4, cp = 3.5;
constexpr int R = 0, U = 1, W = 2, P = 3; // primitive order rho, velocity x, velocity y, pressure

inline double speed2(const V &w) {
    return w[U] * w[U] + w[W] * w[W];
}
inline double vn(const V &w, XY n) {
    return w[U] * n[0] + w[W] * n[1];
}
inline double sound(const V &w) {
    return std::sqrt(gammaAir * w[P] / w[R]);
}
inline double enthalpy(const V &w) {
    return cp * w[P] / w[R] + .5 * speed2(w);
}
inline V conserved(const V &w) {
    return {w[R], w[R] * w[U], w[R] * w[W], w[P] / gm + .5 * w[R] * speed2(w)};
}
inline V euler(const V &w, XY n) {
    const double m = w[R] * vn(w, n);
    return {m, m * w[U] + n[0] * w[P], m * w[W] + n[1] * w[P], m * enthalpy(w)};
}
inline B dQ(const V &w) {
    B b;
    b[0] = {1, 0, 0, 0};
    b[1] = {w[U], w[R], 0, 0};
    b[2] = {w[W], 0, w[R], 0};
    b[3] = {.5 * speed2(w), w[R] * w[U], w[R] * w[W], 1 / gm};
    return b;
}
inline B dF(const V &w, XY n) {
    double v = vn(w, n), m = w[R] * v, h = enthalpy(w) * w[R];
    B b;
    b[0] = {v, w[R] * n[0], w[R] * n[1], 0};
    b[1] = b[0] * w[U] + V{0, m, 0, n[0]};
    b[2] = b[0] * w[W] + V{0, 0, m, n[1]};
    b[3] = {.5 * speed2(w) * v, h * n[0] + m * w[U], h * n[1] + m * w[W], cp * v};
    return b;
}

// Roe dissipation in primitive increments. Apply the entropy fix to acoustics only.
struct Roe {
    double u, v, h, rho, q, a, z, b, c;
    XY n;
    Roe(const V &l, const V &r, XY normal) : n(normal) {
        double x = std::sqrt(l[R]), y = std::sqrt(r[R]), d = 1 / (x + y);
        rho = x * y;
        u = (x * l[U] + y * r[U]) * d;
        v = (x * l[W] + y * r[W]) * d;
        h = (x * enthalpy(l) + y * enthalpy(r)) * d;
        q = u * n[0] + v * n[1];
        a = std::sqrt(gm * (h - .5 * (u * u + v * v)));
        z = std::abs(q);
        auto fix = [&](double e) {
            double t = .05 * a;
            return std::abs(e) < t ? .5 * (e * e / t + t) : std::abs(e);
        };
        double plus = fix(q + a), minus = fix(q - a);
        b = .5 * (plus + minus) - z;
        c = .5 * (plus - minus);
    }
    V flux(const V &l, const V &r) const {
        double dp = r[P] - l[P], dn = vn(r - l, n);
        double dr = b * dp / (a * a) + c * rho * dn / a, dm = b * rho * dn + c * dp / a;
        V diss = (conserved(r) - conserved(l)) * z + V{1, u, v, h} * dr + V{0, n[0], n[1], q} * dm;
        return (euler(l, n) + euler(r, n) - diss) * .5;
    }
    B jacobian() const {
        V dr = {0, c * rho * n[0] / a, c * rho * n[1] / a, b / (a * a)};
        V dm = {0, b * rho * n[0], b * rho * n[1], c / a};
        B d = dQ({rho, u, v, 1}) * z;
        d[0] += dr;
        d[1] += dr * u + dm * n[0];
        d[2] += dr * v + dm * n[1];
        d[3] += dr * h + dm * q;
        return d;
    }
};

inline V hllc(const V &l, const V &r, XY n) {
    double u = vn(l, n), v = vn(r, n), a = sound(l), b = sound(r);
    double sl = std::min(u - a, v - b), sr = std::max(u + a, v + b);
    if (sl >= 0)
        return euler(l, n);
    if (sr <= 0)
        return euler(r, n);
    double fl = l[R] * (sl - u), fr = r[R] * (sr - v);
    double sm = (r[P] - l[P] + fl * u - fr * v) / (fl - fr);
    const V &w = sm > 0 ? l : r;
    double s = sm > 0 ? sl : sr, f = sm > 0 ? fl : fr, dq = sm - vn(w, n);
    double rho = f / (s - sm);
    V y = conserved(w);
    V star = {rho, rho * (w[U] + dq * n[0]), rho * (w[W] + dq * n[1]),
              rho * (y[3] / w[R] + dq * (sm + w[P] / f))};
    return euler(w, n) + (star - y) * s;
}

enum Kind { Slip, Reflect, Wall, Far, Inlet, Supersonic, Outlet };
struct Boundary {
    int i;
    XY n; // outward unit normal
    double len;
    Kind kind;
    double pressure, temperature, velocity;

    // Normal momentum flux of HLLC with a mirror state (wedge only).
    double wallPressure(const V &w) const {
        if (kind != Reflect)
            return w[P];
        double q = vn(w, n);
        return w[P] + w[R] * q * (sound(w) + 2 * std::max(0., q));
    }

    V flux(const V &w, const V &inf) const {
        if (kind == Slip || kind == Reflect || kind == Wall) {
            double p = wallPressure(w);
            if (!(p > 0))
                throw std::runtime_error("nonpositive wall flux pressure");
            return {0, p * n[0], p * n[1], 0};
        }
        if (kind == Supersonic)
            return euler({pressure / temperature, velocity, 0, pressure}, n);
        double q = vn(w, n), a = sound(w);
        if (q >= a)
            return euler(w, n);
        double plus = q + 2 * a / gm;
        if (kind == Outlet) {
            double rho = w[R] * std::pow(pressure / w[P], 1 / gammaAir);
            double dq = plus - 2 * std::sqrt(gammaAir * pressure / rho) / gm - q;
            return euler({rho, w[U] + dq * n[0], w[W] + dq * n[1], pressure}, n);
        }
        if (kind == Inlet) {
            // Stagnation T,p and prescribed +x direction. Solve outgoing invariant.
            double k = 2 / gm + n[0] * n[0], b = plus * n[0];
            double c = plus * plus - 4 * gammaAir * temperature / (gm * gm);
            double u = std::max(0., (b + std::sqrt(std::max(0., b * b - k * c))) / k);
            double t = temperature - .5 * u * u / cp;
            double p = pressure * std::pow(t / temperature, cp);
            return euler({p / t, u, 0, p}, n);
        }
        if (q <= -a)
            return euler(inf, n);
        double minus = vn(inf, n) - 2 * sound(inf) / gm;
        double qb = .5 * (plus + minus), ab = .25 * gm * (plus - minus);
        const V &src = qb > 0 ? w : inf;
        double dq = qb - vn(src, n), t = ab * ab / gammaAir;
        double rho = src[R] * std::pow(t * src[R] / src[P], 1 / gm);
        return euler({rho, src[U] + dq * n[0], src[W] + dq * n[1], rho * t}, n);
    }
    B jacobian(const V &w, const V &inf, V f) const {
        B j;
        if (kind == Slip || kind == Wall) {
            j[1][P] = n[0];
            j[2][P] = n[1];
        } else if (kind != Supersonic)
            for (int k = 0; k < 4; k++) {
                V wp = w;
                wp[k] += 1e-7;
                V df = (flux(wp, inf) - f) * 1.e7;
                for (int m = 0; m < 4; m++)
                    j[m][k] = df[m];
            }
        return j;
    }
};
