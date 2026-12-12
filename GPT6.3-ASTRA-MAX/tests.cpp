#include "transport.hpp"
#include "mix.hpp"
#include <iostream>

static void check(bool ok, const char *what) {
    if (!ok)
        throw std::runtime_error(what);
}

template <int N> static void near(Vec<N> a, Vec<N> b, double tol = 1.e-12) {
    for (int i = 0; i < N; i++)
        check(std::abs(a[i] - b[i]) < tol, "vector mismatch");
}

void fluxChecks() {
    V a = {1.4, .2, -.1, 1.2}, b = {.9, .25, .15, .7};
    XY n = {.6, .8}, rev = n * (-1);
    // Consistency and conservation under exchange of the two states.
    near(hllc(a, a, n), euler(a, n));
    near(Roe(a, a, n).flux(a, a), euler(a, n));
    near(hllc(a, b, n) + hllc(b, a, rev), V{});
    near(Roe(a, b, n).flux(a, b) + Roe(b, a, rev).flux(b, a), V{});
    V l = {1., 0, 2., 1.}, r = {.125, 0, -1., 1.};
    near(hllc(l, r, {1, 0}), V{0, 1, 0, 0});
    near(Roe(l, r, {1, 0}).flux(l, r), V{0, 1, 0, 0});
    // An analytic reflected-wall flux must agree with a full two-state Riemann solve.
    for (XY norm : {n, rev}) {
        V mirror = a;
        mirror[U] -= 2 * vn(a, norm) * norm[0];
        mirror[W] -= 2 * vn(a, norm) * norm[1];
        Boundary wall{0, norm, 1, Reflect, 0, 0, 0};
        near(wall.flux(a, a), hllc(a, mirror, norm));
        Boundary far{0, norm, 1, Far, 0, 0, 0};
        near(far.flux(a, a), euler(a, norm));
    }
    for (int j = 0; j < 4; j++) {
        V v;
        v[j] = 1;
        double h = 1.e-6;
        near((conserved(a + v * h) - conserved(a - v * h)) * (.5 / h), dQ(a) * v, 1.e-8);
        near((euler(a + v * h, n) - euler(a - v * h, n)) * (.5 / h), dF(a, n) * v, 1.e-8);
    }
}

void transportChecks() {
    Edge e{};
    e.n = {0, 1};
    e.d = {.1, .2};
    e.inv2 = 1 / e.d.dot(e.d);
    XY slope = {2, -1.5};
    near(e.corrected(slope, slope, slope.dot(e.d)), slope);
    // Linear shear u=2y at constant T, unit viscosity, normal along y.
    Node l{}, r{};
    l.temp = r.temp = 1;
    l.mu = r.mu = 1;
    l.g.dy[U] = r.g.dy[U] = 2;
    near(viscous(e, l, r, {1, 0, 0, 1}, {1, .4, 0, 1}, nullptr, nullptr), V{0, 2, 0, .4});
    // Linear temperature, zero velocity. Fourier conduction is the only flux.
    l.g = {};
    r.g = {};
    l.g.temp = r.g.temp = {0, 1};
    r.temp = 1.2;
    near(viscous(e, l, r, {1, 0, 0, 1}, {1, 0, 0, 1.2}, nullptr, nullptr), V{0, 0, 0, cp / .72});
    l.dist = .25;
    l.vol = 1;
    check(sa::source(l, 1, 0, 1) == 0, "zero SA source");
    check(sa::source(l, 1, 1, 1) < 0, "quiescent near-wall SA destruction");
    check(std::abs(sa::fv1(7.1) - .5) < 1.e-12, "SA damping");
}

void linearChecks() {
    Graph graph;
    graph.node = {1, 0, 2};
    graph.row = {1, 0, 2};
    std::vector<Edge> edges(2);
    edges[0].i = 0;
    edges[0].j = 1;
    edges[1].i = 1;
    edges[1].j = 2;
    graph.build(3, edges, 1);
    // Eliminating the middle vertex first requires one level of fill.
    check(graph.col.size() == 9, "symbolic ILU fill");
    ILU<4> mat(graph);
    mat.clear();
    std::vector<V> exact = {{1, 2, 3, 4}, {2, -1, .5, 9}, {0, 1, -2, 1}}, rhs(3);
    for (int i = 0; i < 3; i++) {
        for (int k = 0; k < 4; k++) {
            mat.diag(i)[k][k] = 5;
            mat.diag(i)[k][(k + 1) % 4] = .25;
        }
        rhs[i] = mat.diag(i) * exact[i];
    }
    for (const Edge &e : edges) {
        for (int k = 0; k < 4; k++) {
            mat.a[e.ij][k][k] = -1;
            mat.a[e.ji][k][k] = -2;
        }
        rhs[e.i] -= exact[e.j];
        rhs[e.j] -= exact[e.i] * 2;
    }
    mat.factor();
    mat.solve(rhs);
    for (int i = 0; i < 3; i++)
        near(rhs[i], exact[i], 1.e-6);
    Mixer mixer(2);
    std::vector<double> x = {0}, z = {1};
    mixer.apply(x, z);
    x[0] += z[0];
    z[0] = .5;
    mixer.apply(x, z);
    check(std::abs(x[0] + z[0] - 2) < 1.e-6, "Anderson secant step");
}

int main() {
    fluxChecks();
    transportChecks();
    linearChecks();
    std::cout << "Passed flux, wall, Jacobian, transport, SA, ILU and Anderson checks.\n";
}
