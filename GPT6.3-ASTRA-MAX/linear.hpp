#pragma once
#include <algorithm>
#include <map>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

// Fixed-size blocks keep the edge and triangular sweeps allocation free.
template <int N> struct Vec {
    double a[N]{};
    double &operator[](int i) { return a[i]; }
    double operator[](int i) const { return a[i]; }
    Vec &operator+=(const Vec &b) {
        for (int i = 0; i < N; i++)
            a[i] += b[i];
        return *this;
    }
    Vec &operator-=(const Vec &b) {
        for (int i = 0; i < N; i++)
            a[i] -= b[i];
        return *this;
    }
    Vec operator+(const Vec &b) const { return Vec(*this) += b; }
    Vec operator-(const Vec &b) const { return Vec(*this) -= b; }
    Vec operator*(double x) const {
        Vec b;
        for (int i = 0; i < N; i++)
            b[i] = a[i] * x;
        return b;
    }
    double dot(const Vec &b) const {
        double s = 0;
        for (int i = 0; i < N; i++)
            s += a[i] * b[i];
        return s;
    }
};

template <int N> struct Mat {
    Vec<N> row[N]{};
    Vec<N> &operator[](int i) { return row[i]; }
    const Vec<N> &operator[](int i) const { return row[i]; }
    Mat &operator+=(const Mat &b) {
        for (int i = 0; i < N; i++)
            row[i] += b[i];
        return *this;
    }
    Mat &operator-=(const Mat &b) {
        for (int i = 0; i < N; i++)
            row[i] -= b[i];
        return *this;
    }
    Mat operator*(double s) const {
        Mat b;
        for (int i = 0; i < N; i++)
            b[i] = row[i] * s;
        return b;
    }
    Vec<N> operator*(const Vec<N> &v) const {
        Vec<N> b;
        for (int i = 0; i < N; i++)
            b[i] = row[i].dot(v);
        return b;
    }
    Mat operator*(const Mat &b) const {
        Mat c;
        for (int i = 0; i < N; i++)
            for (int k = 0; k < N; k++)
                c[i] += b[k] * row[i][k];
        return c;
    }
    Mat inverse() const {
        Mat m = *this, b;
        for (int i = 0; i < N; i++)
            b[i][i] = 1;
        for (int i = 0; i < N; i++) {
            int k = i;
            for (int j = i + 1; j < N; j++)
                if (std::abs(m[j][i]) > std::abs(m[k][i]))
                    k = j;
            std::swap(m[k], m[i]);
            std::swap(b[k], b[i]);
            if (!(std::abs(m[i][i]) > 1e-40))
                throw std::runtime_error("singular ILU pivot");
            double s = 1 / m[i][i];
            m[i] = m[i] * s;
            b[i] = b[i] * s;
            for (int j = 0; j < N; j++)
                if (i != j) {
                    double w = m[j][i];
                    b[j] -= b[i] * w;
                    m[j] -= m[i] * w;
                }
        }
        return b;
    }
};

struct Graph {
    int n;
    std::vector<int> ptr, col, diag, row, node;
    struct Product {
        int target, source;
    };
    std::vector<Product> products;
    std::vector<int> offset;
    template <class Edges> void build(int size, Edges &edges, int fill) {
        n = size;
        // Symbolic ILU(k): retain paths through previously eliminated rows
        // with at most k eliminated intermediate nodes.
        std::vector<std::map<int, int>> links(n);
        for (auto &e : edges) {
            links[row[e.i]][row[e.j]] = 0;
            links[row[e.j]][row[e.i]] = 0;
        }
        for (int i = 0; i < n; i++) {
            auto &l = links[i];
            l[i] = 0;
            for (auto [j, level] : l) {
                if (j >= i)
                    break;
                if (level >= fill)
                    continue;
                for (auto [k, other] : links[j])
                    if (k > j && level + other < fill) {
                        int v = level + other + 1;
                        auto it = l.emplace(k, v).first;
                        it->second = std::min(it->second, v);
                    }
            }
            ptr.push_back(col.size());
            for (auto [j, level] : l) {
                if (i == j)
                    diag.push_back(col.size());
                col.push_back(j);
            }
        }
        ptr.push_back(col.size());
        // The sparse row intersections never change during a solve.
        offset.resize(col.size() + 1);
        for (int i = 0; i < n; i++) {
            for (int l = ptr[i]; l < diag[i]; l++) {
                offset[l] = products.size();
                int j = col[l], r = l + 1, s = diag[j] + 1;
                while (r < ptr[i + 1] && s < ptr[j + 1]) {
                    if (col[r] < col[s])
                        ++r;
                    else if (col[r] > col[s])
                        ++s;
                    else {
                        products.push_back({r, s});
                        ++r;
                        ++s;
                    }
                }
                offset[l + 1] = products.size();
            }
        }
        auto find = [&](int i, int j) {
            return std::lower_bound(col.begin() + ptr[i], col.begin() + ptr[i + 1], j) - col.begin();
        };
        for (auto &e : edges) {
            e.ij = find(row[e.i], row[e.j]);
            e.ji = find(row[e.j], row[e.i]);
        }
    }
};

// Block incomplete LU. Diagonal stores the inverse U_ii.
template <int N> struct ILU {
    const Graph &g;
    std::vector<Mat<N>> a;
    // Keep factorizations and residuals in double. Store only the approximate
    // inverse application in transposed 32-bit blocks for bandwidth and SIMD.
    struct alignas(N == 4 ? 64 : 4) Packed {
        float col[N][N];
        Vec<N> operator*(const Vec<N> &v) const {
            Vec<N> out;
            for (int j = 0; j < N; j++)
                for (int i = 0; i < N; i++)
                    out[i] += v[j] * col[j][i];
            return out;
        }
    };
    std::vector<Packed> lu;
    std::vector<int> index;
    std::vector<Vec<N>> tmp;
    explicit ILU(const Graph &graph) : g(graph) {}
    Mat<N> &diag(int i) { return a[g.diag[g.row[i]]]; }
    void clear() { a.assign(g.col.size(), {}); }
    void constrain(int i, int k) {
        int r = g.row[i];
        for (int p = g.ptr[r]; p < g.ptr[r + 1]; p++)
            a[p][k] = {};
        diag(i)[k][k] = 1.;
    }
    void factor() {
        const auto &p = g.ptr, &c = g.col, &d = g.diag;
        for (int i = 0; i < g.n; i++) {
            for (int l = p[i]; l < d[i]; l++) {
                int j = c[l];
                a[l] = a[l] * a[d[j]];
                for (int k = g.offset[l]; k < g.offset[l + 1]; k++) {
                    auto t = g.products[k];
                    a[t.target] -= a[l] * a[t.source];
                }
            }
            a[d[i]] = a[d[i]].inverse();
        }
        // The two triangular sweeps use disjoint blocks. Pack them in
        // traversal order so both passes over the factors stream forward.
        lu.resize(a.size());
        index.resize(a.size());
        int k = 0;
        auto pack = [&](int slot) {
            index[k] = g.col[slot];
            for (int j = 0; j < N; j++)
                for (int i = 0; i < N; i++)
                    lu[k].col[j][i] = float(a[slot][i][j]);
            ++k;
        };
        for (int i = 0; i < g.n; i++)
            for (int slot = p[i]; slot < d[i]; slot++)
                pack(slot);
        for (int i = g.n - 1; i >= 0; i--) {
            for (int slot = d[i] + 1; slot < p[i + 1]; slot++)
                pack(slot);
            pack(d[i]);
        }
    }
    void solve(std::vector<Vec<N>> &result) {
        tmp.resize(g.n);
        auto &x = tmp;
        int k = 0;
        for (int i = 0; i < g.n; i++) {
            Vec<N> v = result[g.node[i]];
            int end = k + g.diag[i] - g.ptr[i];
            for (; k < end; k++)
                v -= lu[k] * x[index[k]];
            x[i] = v;
        }
        for (int i = g.n - 1; i >= 0; i--) {
            Vec<N> v = x[i];
            int end = k + g.ptr[i + 1] - g.diag[i] - 1;
            for (; k < end; k++)
                v -= lu[k] * x[index[k]];
            result[g.node[i]] = x[i] = lu[k++] * v;
        }
    }
};
