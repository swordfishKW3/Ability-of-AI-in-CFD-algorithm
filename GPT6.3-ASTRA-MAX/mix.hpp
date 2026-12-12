#pragma once
#include "linear.hpp"

// Anderson extrapolation on preconditioned nonlinear residuals z = -M^-1 R.
// Minimize ||z - sum c_i delta z_i||. Apply the same combination to x+z.
// Keep a sliding Gram matrix instead of recomputing all inner products.
class Mixer {
    using Field = std::vector<double>;
    static constexpr int cap = 40;
    int m, n = 0, next = 0;
    Field lastZ, lastG;
    std::vector<Field> dz, dg;
    double gram[cap][cap]{};
    static double dot(const Field &a, const Field &b) {
        double sum = 0;
#pragma omp simd reduction(+ : sum)
        for (size_t k = 0; k < a.size(); k++)
            sum += a[k] * b[k];
        return sum;
    }

  public:
    explicit Mixer(int depth) : m(depth) {
        if (depth < 0 || depth > cap)
            throw std::invalid_argument("mixing depth");
        dz.resize(m);
        dg.resize(m);
    }
    void apply(const Field &x, Field &z) {
        if (lastZ.empty()) {
            lastZ = z;
            lastG = x;
            for (size_t k = 0; k < x.size(); k++)
                lastG[k] += z[k];
            return;
        }
        int j = next;
        next = (next + 1) % m;
        n = std::min(m, n + 1);
        dz[j].resize(x.size());
        dg[j].resize(x.size());
        for (size_t k = 0; k < x.size(); k++) {
            dz[j][k] = z[k] - lastZ[k];
            lastZ[k] = z[k];
            dg[j][k] = x[k] + z[k] - lastG[k];
            lastG[k] = x[k] + z[k];
        }
        double c[cap], a[cap][cap];
        for (int i = 0; i < n; i++) {
            gram[j][i] = gram[i][j] = dot(dz[j], dz[i]);
            c[i] = dot(dz[i], z);
        }
        // Small Tikhonov term relative to each column's squared norm.
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < n; k++)
                a[i][k] = gram[i][k];
            a[i][i] += 1.e-8 * a[i][i] + 1.e-40;
        }
        for (int i = 0; i < n; i++) {
            for (int k = i + 1; k < n; k++) {
                double f = a[k][i] / a[i][i];
                for (int l = i + 1; l < n; l++)
                    a[k][l] -= f * a[i][l];
                c[k] -= f * c[i];
            }
        }
        for (int i = n - 1; i >= 0; i--) {
            for (int k = i + 1; k < n; k++)
                c[i] -= a[i][k] * c[k];
            c[i] /= a[i][i];
            if (!(std::abs(c[i]) < 50))
                return;
        }
        for (int i = 0; i < n; i++) {
            const double *direction = dg[i].data();
#pragma omp simd
            for (size_t k = 0; k < x.size(); k++)
                z[k] -= c[i] * direction[k];
        }
    }
};
