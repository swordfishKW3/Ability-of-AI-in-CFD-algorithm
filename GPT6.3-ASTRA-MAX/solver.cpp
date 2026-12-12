// Steady, vertex-centred compressible flow on median duals.
#include "transport.hpp"
#include "mix.hpp"
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>

using std::max;
using std::min;
using std::string;
using std::vector;
using S = Vec<1>;

struct Stats {
    double rms = 0, rho = 0, sa = 0, net = 0, gross = 0, fx = 0, fy = 0;
    double energy = 0, through = 0;
    double rmin = 1e30, pmin = 1e30, smax = 0, cl = 0, cd = 0;
    int fallback = 0;
};

struct Options {
    double cfl, omega;
    int reuse, depth, fill;
    int limit = 1000, extra = 0;
    bool rebuild = false;
    static Options defaults(const string &name) {
        // Maximum local CFL, relaxation, late refresh interval, Anderson depth, ILU level.
        if (name == "wedge")
            return {500, 1.05, 100, 3, 2};
        if (name == "flatplate")
            return {50000, 1.05, 100, 5, 3};
        if (name == "naca0012")
            return {1000, 1.05, 100, 0, 3};
        if (name == "rae2822")
            return {1500, .85, 80, 4, 2};
        throw std::invalid_argument("unknown case");
    }

    void parse(int argc, char **argv) {
        for (int i = 3; i < argc; i++) {
            string key = argv[i];
            if (key == "--rebuild") {
                rebuild = true;
                continue;
            }
            if (++i >= argc)
                throw std::invalid_argument("missing value for " + key);
            if (key == "--limit")
                limit = std::stoi(argv[i]);
            else if (key == "--extra")
                extra = std::stoi(argv[i]);
            else if (key == "--omega")
                omega = std::stod(argv[i]);
            else if (key == "--cfl")
                cfl = std::stod(argv[i]);
            else if (key == "--reuse")
                reuse = std::stoi(argv[i]);
            else if (key == "--depth")
                depth = std::stoi(argv[i]);
            else if (key == "--fill")
                fill = std::stoi(argv[i]);
            else
                throw std::invalid_argument("unknown option " + key);
        }
        if (!(omega > 0 && omega < 2 && cfl > 0 && std::isfinite(cfl)) || extra < 0 || limit < 1 ||
            reuse < 1 || fill < 0 || fill > 6 || depth < 0 || depth > 40)
            throw std::invalid_argument("invalid solver parameters");
    }
};

struct Solver {
    string name;
    int count;
    double mach, alpha, T0, mu0, area, qInf, fluxScale, logLimit;
    bool turbulent, jst, visc;
    V inf;
    vector<Node> nodes;
    vector<Edge> edges;
    vector<Boundary> bounds;
    vector<string> tags;
    Graph graph;
    ILU<4> flow{graph};
    ILU<1> turb{graph};
    vector<V> w, dw;
    vector<S> s, ds;
    vector<double> rad;

    Options opt;
    Solver(int argc, char **argv) {
        const string file = argv[1];
        std::ifstream f(file);
        f.exceptions(std::ios::failbit | std::ios::badbit);
        int ne, nb;
        f >> name >> mach >> alpha >> T0 >> mu0 >> area >> fluxScale >> logLimit >> count >> ne >> nb;
        if (count <= 0 || ne <= 0 || nb <= 0 || !(T0 > 0 && area > 0 && fluxScale > 0))
            throw std::runtime_error("invalid input header");
        opt = Options::defaults(name);
        opt.parse(argc, argv);
        turbulent = name == "rae2822";
        jst = turbulent || name == "naca0012";
        visc = mu0 > 0;
        alpha *= std::acos(-1.) / 180;
        double vel = mach * std::sqrt(gammaAir);
        qInf = .5 * vel * vel;
        inf = {1, vel * std::cos(alpha), vel * std::sin(alpha), 1};
        // Uniform freestream at every node, also at the walls for residual 0.
        // The first implicit update enforces the no-slip and SA constraints.
        w.assign(count, inf);
        dw.resize(count);
        s.assign(count, S{turbulent ? sa::ambient : 0.});
        ds.resize(count);
        rad.resize(count);
        nodes.resize(count);
        edges.resize(ne);
        for (auto &p : nodes)
            f >> p.x[0] >> p.x[1] >> p.vol >> p.dist;
        // Fit each scalar gradient with weight 1 / distance^2. Cache the
        // products of the inverse normal matrices with the edge direction.
        vector<Mat<2>> ls(count);
        for (auto &e : edges) {
            f >> e.i >> e.j >> e.n[0] >> e.n[1];
            if (e.i < 0 || e.i >= count || e.j < 0 || e.j >= count || e.i == e.j)
                throw std::runtime_error("invalid edge indices");
            e.len = std::sqrt(e.n.dot(e.n));
            e.n = e.n * (1 / e.len);
            if (jst)
                e.stretch = 4 * std::pow(4 * e.len, -.3);
            e.d = nodes[e.j].x - nodes[e.i].x;
            if (!(e.n.dot(e.d) > 0))
                throw std::runtime_error("inverted dual edge");
            e.inv2 = 1 / e.d.dot(e.d);
            for (int i : {e.i, e.j}) {
                nodes[i].degree++;
                for (int k = 0; k < 2; k++)
                    ls[i][k] += e.d * (e.d[k] * e.inv2);
            }
        }
        for (auto &a : ls)
            a = a.inverse();
        for (auto &e : edges) {
            e.wi = ls[e.i] * (e.d * e.inv2);
            e.wj = ls[e.j] * (e.d * e.inv2);
        }
        std::map<string, Kind> kinds = {{"slip", Slip},
                                        {"wall", Wall},
                                        {"far", Far},
                                        {"inlet", Inlet},
                                        {"supersonic", Supersonic},
                                        {"outlet", Outlet}};
        for (int k = 0; k < nb; k++) {
            Boundary b;
            string tag, kind;
            f >> b.i >> b.n[0] >> b.n[1] >> tag >> kind >> b.pressure >> b.temperature >> b.velocity;
            b.len = std::sqrt(b.n.dot(b.n));
            if (b.i < 0 || b.i >= count || !(b.len > 0))
                throw std::runtime_error("invalid boundary");
            b.n = b.n * (1 / b.len);
            b.kind = kinds.at(kind);
            if (name == "wedge" && b.kind == Slip)
                b.kind = Reflect;
            nodes[b.i].boundary = true;
            if (b.kind == Wall) {
                nodes[b.i].wall = true;
            }
            bounds.push_back(b);
            tags.push_back(tag);
        }
        for (const auto &p : nodes)
            if (!(p.vol > 0) || (turbulent && !p.wall && !(p.dist > 0)))
                throw std::runtime_error("invalid volume or wall distance");
        // Only linear unknowns use this permutation, all fields retain the
        // supplied SU2 vertex numbering.
        graph.node.resize(count);
        graph.row.assign(count, -1);
        for (int r = 0; r < count; r++) {
            int i;
            f >> i;
            if (i < 0 || i >= count || graph.row[i] != -1)
                throw std::runtime_error("invalid permutation");
            graph.node[r] = i;
            graph.row[i] = r;
        }
        graph.build(count, edges, opt.fill);
        // Traverse neighbouring edge tiles together without renumbering any node.
        if (jst) {
            auto tile = [](const Edge &e) {
                return std::pair<int, int>(min(e.i, e.j) / 64, max(e.i, e.j) / 64);
            };
            std::stable_sort(edges.begin(), edges.end(),
                             [&](auto &a, auto &b) { return tile(a) < tile(b); });
        }
    }

    // Inverse-distance weighted least squares, plus pressure switch and
    // enthalpy-variable graph Laplacian on the two centred-scheme meshes.
    template <bool build, bool jst, bool visc> void prepare() {
        constexpr bool turbulent = jst && visc;
        for (int i = 0; i < count; i++) {
            auto &l = nodes[i];
            l.temp = w[i][P] / w[i][R];
            l.g = {};
            l.lambda = 0;
            if (jst || build)
                l.soundSpeed = std::sqrt(gammaAir * l.temp);
            if (visc) {
                double t = l.temp, c = 110.4 / T0;
                l.mu = mu0 * t * std::sqrt(t) * (1 + c) / (t + c);
                double nt = mu0 * s[i][0];
                l.eddy = turbulent ? w[i][R] * nt * sa::fv1(w[i][R] * nt / l.mu) : 0.;
            }
            if (jst) {
                l.hq = conserved(w[i]);
                l.hq[3] += w[i][P];
                l.lap = {};
                l.sensor = 0;
            }
        }
        for (const auto &e : edges) {
            int i = e.i, j = e.j;
            auto &l = nodes[i];
            auto &r = nodes[j];
            if (!jst || visc) {
                V delta = w[j] - w[i];
                double dt = r.temp - l.temp, dnu = s[j][0] - s[i][0];
                l.g.add(e.wi, delta, dt, dnu);
                r.g.add(e.wj, delta, dt, dnu);
            }
            if (jst) {
                double dp = w[j][P] - w[i][P];
                // Boundary values use tangential neighbors in the graph
                // Laplacian to avoid mixing through a thin boundary layer.
                if (!l.boundary || r.boundary) {
                    l.lap += r.hq - l.hq;
                    l.sensor += dp;
                }
                if (!r.boundary || l.boundary) {
                    r.lap -= r.hq - l.hq;
                    r.sensor -= dp;
                }
            }
            if (jst || build) {
                double lam =
                    (std::abs(vn(w[i] + w[j], e.n)) + l.soundSpeed + r.soundSpeed) * (.5 * e.len);
                l.lambda += lam;
                r.lambda += lam;
            }
        }
        for (const auto &b : bounds) {
            const V &a = w[b.i];
            nodes[b.i].lambda += (std::abs(vn(a, b.n)) + sound(a)) * b.len;
        }
        for (int i = 0; i < count; i++) {
            Node &l = nodes[i];
            if (jst) {
                l.sensor = std::abs(l.sensor) / (2 * l.degree * w[i][P] + l.sensor);
                l.stretch = std::pow(l.lambda, -.3);
            }
            rad[i] = l.lambda;
        }
    }

    template <bool turbulent>
    [[gnu::always_inline]] inline V central(const Edge &e, const V &a, const V &b, B *jac) const {
        const Node &l = nodes[e.i];
        const Node &r = nodes[e.j];
        V avg = (a + b) * .5;
        double lam = std::abs(vn(avg, e.n)) + .5 * (l.soundSpeed + r.soundSpeed);
        double scale = 3. * (l.degree + r.degree) / (l.degree * r.degree);
        double ep2 = .25 * (l.sensor + r.sensor) * scale;
        double ep4 = max(0., .02 - ep2) * .25 * scale * scale;
        // Factored harmonic mean of the two JST stretching factors.
        double diss = e.stretch * std::pow(lam, .7) / (l.stretch + r.stretch);
        if (jac) {
            *jac = dQ(avg);
            (*jac)[3][P] += 1;
            *jac = (*jac) *
                   (diss * (ep2 + ep4 * (.5 * (l.degree + r.degree) + 1)) * (turbulent ? 1.5 : 1.25));
        }
        V flux = euler(avg, e.n);
        flux[3] = flux[0] * .5 * (enthalpy(a) + enthalpy(b));
        return flux + ((l.hq - r.hq) * ep2 - (l.lap - r.lap) * ep4) * diss;
    }

    template <bool visc>
    [[gnu::always_inline]] inline V upwind(const Edge &e, const V &a, const V &b, Stats &stat,
                                           B *jac) const {
        if (jac)
            *jac = Roe(a, b, e.n).jacobian() * .5;
        V dl = nodes[e.i].g.along(e.d), dr = nodes[e.j].g.along(e.d);
        if (!visc) {
            // Suppress extrapolation on both sides of a large pressure curvature.
            double jump = b[P] - a[P];
            double t = (dl[P] - dr[P]) / (.08 * (a[P] + b[P]));
            double y = jump / (.20 * (a[P] + b[P]));
            double k = 1 / (1 + t * t + y * y);
            dl = dl * k;
            dr = dr * k;
        }
        V l = a + dl * .5, r = b - dr * .5;
        if (l[R] <= 0 || l[P] <= 0 || r[R] <= 0 || r[P] <= 0) {
            l = a;
            r = b;
            ++stat.fallback;
        }
        return visc ? Roe(l, r, e.n).flux(l, r) : hllc(l, r, e.n);
    }

    // Nonconservative SA advection written as div(m*s) - s div(m),
    // divided locally by density. Use the actual mean-flow mass flux.
    template <bool build> void scalar(const Edge &e, double mass) {
        int i = e.i, j = e.j;
        const auto &l = nodes[i];
        const auto &r = nodes[j];
        double ai = s[i][0], aj = s[j][0];
        double nu = .5 * (l.mu / w[i][R] + r.mu / w[j][R] + mu0 * (ai + aj)) / sa::sigma;
        XY grad = e.corrected(l.g.nu, r.g.nu, aj - ai);
        double diff = nu * grad.dot(e.n) * e.len;
        double al = max(-mass, 0.) / w[i][R], ar = max(mass, 0.) / w[j][R];
        ds[i][0] += al * (aj - ai) + diff;
        ds[j][0] -= ar * (aj - ai) + diff;
        if (build) {
            double k = nu * e.n.dot(e.d) * e.inv2 * e.len;
            turb.diag(i)[0][0] += al + k;
            turb.a[e.ij][0][0] -= al + k;
            turb.diag(j)[0][0] += ar + k;
            turb.a[e.ji][0][0] -= ar + k;
        }
    }

    XY friction(const Boundary &b) const {
        const auto &l = nodes[b.i];
        XY t = stress(l.g.grad(U), l.g.grad(W), b.n) * (-l.mu / qInf);
        return t - b.n * t.dot(b.n);
    }

    // Instantiate one edge kernel per equation set. The compiler removes
    // unused gradients, physics and all Jacobian work on reuse steps.
    template <bool build> Stats residual(double cfl) {
        if (jst)
            return visc ? assemble<build, true, true>(cfl) : assemble<build, true, false>(cfl);
        return visc ? assemble<build, false, true>(cfl) : assemble<build, false, false>(cfl);
    }

    template <bool build, bool jst, bool visc> Stats assemble(double cfl) {
        constexpr bool turbulent = visc && jst;
        prepare<build, jst, visc>();
        Stats stat;
        std::fill(dw.begin(), dw.end(), V{});
        if (turbulent)
            std::fill(ds.begin(), ds.end(), S{});
        if (build) {
            flow.clear();
            if (turbulent)
                turb.clear();
        }
        for (const Edge &e : edges) {
            int i = e.i, j = e.j;
            const V &a = w[i];
            const V &b = w[j];
            B d, left, right;
            V f = jst ? central<turbulent>(e, a, b, build ? &d : nullptr)
                      : upwind<visc>(e, a, b, stat, build ? &d : nullptr);
            if (build) {
                // Compact approximate Jacobian in primitive variables. Lag
                // reconstruction, sensors and higher-order neighbor couplings.
                left = dF(a, e.n) * .5;
                right = dF(b, e.n) * .5;
                left += d;
                right -= d;
            }
            if (visc) {
                auto &l = nodes[i];
                auto &r = nodes[j];
                f -= viscous(e, l, r, a, b, build ? &left : nullptr, build ? &right : nullptr);
                if (build) {
                    double nu = (l.mu + l.eddy + r.mu + r.eddy) * e.len * std::sqrt(e.inv2);
                    rad[i] += nu / a[R];
                    rad[j] += nu / b[R];
                }
            }
            f = f * e.len;
            // A single integrated numerical flux enters both conservative
            // residuals with opposite signs. dw is the negative residual.
            dw[i] -= f;
            dw[j] += f;
            if (turbulent)
                scalar<build>(e, f[0]);
            if (build) {
                left = left * e.len;
                right = right * e.len;
                flow.diag(i) += left;
                flow.a[e.ij] = right;
                flow.diag(j) -= right;
                flow.a[e.ji] = left * (-1);
            }
        }
        for (const Boundary &b : bounds) {
            int i = b.i;
            V f = b.flux(w[i], inf);
            if (build)
                flow.diag(i) += b.jacobian(w[i], inf, f) * b.len;
            f = f * b.len;
            dw[i] -= f;
            stat.net += f[0];
            stat.gross += std::abs(f[0]);
            stat.energy += f[3];
            stat.through += std::abs(f[3]);
            if (turbulent && f[0] < 0) {
                double k = -f[0] / w[i][R];
                ds[i][0] += k * (sa::ambient - s[i][0]);
                if (build)
                    turb.diag(i)[0][0] += k;
            }
            if (b.kind == Wall || b.kind == Reflect || (b.kind == Slip && !visc)) {
                XY cf = b.kind == Wall ? friction(b) : XY{};
                XY force = (b.n * ((b.wallPressure(w[i]) - 1) / qInf) + cf) * (b.len / area);
                stat.fx += force[0];
                stat.fy += force[1];
            }
        }
        for (int i = 0; i < count; i++) {
            const Node &p = nodes[i];
            if (build)
                flow.diag(i) += dQ(w[i]) * (rad[i] / cfl);
            if (p.wall) {
                dw[i][U] = dw[i][W] = 0;
                if (build) {
                    flow.constrain(i, U);
                    flow.constrain(i, W);
                }
                if (turbulent) {
                    ds[i][0] = 0;
                    if (build)
                        turb.constrain(i, 0);
                }
            } else if (turbulent) {
                double src = sa::source(p, w[i][R], s[i][0], mu0);
                ds[i][0] += src;
                if (build) {
                    // Retain the dissipative part of the SA source derivative
                    // (including the nonlinear wall function) on the diagonal.
                    double h = 1.e-6 * (1 + s[i][0]);
                    double diag = (src - sa::source(p, w[i][R], s[i][0] + h, mu0)) / h;
                    turb.diag(i)[0][0] += max(0., diag) + rad[i] / cfl;
                }
            }
            // Exclude Dirichlet rows from the PDE norm. Their exact algebraic
            // increments replace the RHS only after measuring that norm.
            stat.rms += dw[i].dot(dw[i]);
            stat.rho += dw[i][0] * dw[i][0];
            stat.sa += ds[i][0] * ds[i][0];
            if (p.wall) {
                dw[i][U] = -w[i][U];
                dw[i][W] = -w[i][W];
                ds[i][0] = -s[i][0];
            }
            stat.rmin = min(stat.rmin, w[i][R]);
            stat.pmin = min(stat.pmin, w[i][P]);
            stat.smax = max(stat.smax, s[i][0]);
        }
        stat.rms = std::sqrt(stat.rms / count);
        stat.rho = std::sqrt(stat.rho / count);
        stat.sa = std::sqrt(stat.sa / count);
        stat.cl = stat.fy * std::cos(alpha) - stat.fx * std::sin(alpha);
        stat.cd = stat.fx * std::cos(alpha) + stat.fy * std::sin(alpha);
        return stat;
    }

    void save(const string &path) const {
        std::ofstream f(path + ".csv");
        f.exceptions(std::ios::badbit | std::ios::failbit);
        f << "x,y,rho,u,v,p,Mach,Cp,nu_ratio,mut_ratio\n" << std::setprecision(17);
        for (int i = 0; i < count; i++) {
            const auto &p = nodes[i];
            f << p.x[0] << ',' << p.x[1] << ',';
            for (double x : w[i].a)
                f << x << ',';
            f << std::sqrt(speed2(w[i])) / sound(w[i]) << ',' << (w[i][P] - 1) / qInf << ',' << s[i][0]
              << ',' << (visc ? p.eddy / p.mu : 0) << '\n';
        }
        std::ofstream wall(path + ".wall.csv");
        wall.exceptions(std::ios::badbit | std::ios::failbit);
        wall << "marker,node,x,y,Cp,Cfx,Cfy,CpFlux\n" << std::setprecision(17);
        for (size_t k = 0; k < bounds.size(); k++) {
            const auto &b = bounds[k];
            if (b.kind != Wall && b.kind != Slip && b.kind != Reflect)
                continue;
            XY cf = b.kind == Wall ? friction(b) : XY{}, x = nodes[b.i].x;
            wall << tags[k] << ',' << b.i << ',' << x[0] << ',' << x[1] << ',' << (w[b.i][P] - 1) / qInf
                 << ',' << cf[0] << ',' << cf[1] << ',' << (b.wallPressure(w[b.i]) - 1) / qInf << '\n';
        }
    }

    // Update the preconditioner frequently while gradients form. Hold CFL
    // fixed between scheduled refreshes, even for the --rebuild control run.
    bool refresh(int it) const {
        // Fixed startup schedules from timings of cold solves. The plate
        // settles quickly. On the airfoils we follow the moving shock longer.
        if (it == 0 || it == 1 || it == 3 || it % opt.reuse == 0)
            return true;
        if (!jst)
            return !visc && (it == 6 || it == 9);
        if (it <= 9)
            return it == 4 || it == 6 || it == 8 || it == 9;
        if (!turbulent)
            return (it <= 25 && (it - 9) % 4 == 0) || it == 40;
        return it == 10 || (it <= 56 && it % 4 == 0);
    }

    bool solve(const string &path) {
        Mixer mix(opt.depth);
        vector<double> x(opt.depth ? count * (4 + turbulent) : 0), z(x.size());
        constexpr double weight = .0001;
        const double tol = std::pow(10., logLimit) / fluxScale;
        std::ofstream log(path + ".history.csv");
        log.exceptions(std::ios::badbit | std::ios::failbit);
        log << "step,cpu,rms,rho,sa,mass,CL,CD,minrho,minp,maxnu,fallback,cfl,energy,"
               "logRho,forceDrift,rebuild,damped,projected,converged\n"
            << std::setprecision(12);
        std::cout << name << " nodes " << count << " edges " << edges.size() << " fluxScale "
                  << fluxScale << " cfl " << opt.cfl << " omega " << opt.omega << " reuse " << opt.reuse
                  << " depth " << opt.depth << " fill " << opt.fill << " rebuild " << opt.rebuild
                  << '\n';
        double cfl = 0;
        int first = -1, damped = 0, projected = 0;
        std::array<XY, 10> forces{};
        auto start = std::clock();
        for (int it = 0; it <= opt.limit; it++) {
            bool build = refresh(it) || opt.rebuild;
            if (refresh(it))
                cfl = min(opt.cfl, (jst ? 8. : (visc ? 10000. : 25.)) *
                                       std::pow(turbulent ? 1.7 : 2., min(it, 25)));
            Stats st = build ? residual<true>(cfl) : residual<false>(cfl);
            double mass = 2 * st.net / st.gross, energy = 2 * st.energy / st.through;
            double drift = 0;
            for (auto f : forces)
                drift = max({drift, std::abs(st.cl - f[0]), std::abs(st.cd - f[1])});
            forces[it % forces.size()] = {st.cl, st.cd};
            if (!std::isfinite(st.rms + st.sa + mass + energy + st.cl + st.cd) || st.rms > 100)
                throw std::runtime_error("diverged at step " + std::to_string(it));
            bool done = it >= 10 && st.rho < tol && st.rms < 10 * tol && st.sa < 1000 * tol &&
                        std::abs(mass) < 1.e-8 && std::abs(energy) < 1.e-8 && drift < 1.e-6;
            if (done && first < 0)
                first = it;
            double cpu = double(std::clock() - start) / CLOCKS_PER_SEC;
            double logRho = std::log10(max(1.e-300, st.rho * fluxScale));
            log << it << ',' << cpu << ',' << st.rms << ',' << st.rho << ',' << st.sa << ',' << mass
                << ',' << st.cl << ',' << st.cd << ',' << st.rmin << ',' << st.pmin << ',' << st.smax
                << ',' << st.fallback << ',' << cfl << ',' << energy << ',' << logRho << ',' << drift
                << ',' << build << ',' << damped << ',' << projected << ',' << done << '\n';
            bool stop = (first >= 0 && it - first >= opt.extra);
            if (it % 50 == 0 || it == opt.limit || it == first || stop)
                std::cout << name << " " << it << " cpu " << cpu << " logRho " << logRho << " rms "
                          << st.rms << " sa " << st.sa << " mass " << mass << " CL " << st.cl << " CD "
                          << st.cd << '\n';
            if (stop || it == opt.limit) {
                save(path);
                if (!done || !stop)
                    std::cerr << "Convergence or extra iterations incomplete\n";
                return done && stop;
            }
            if (build) {
                flow.factor();
                if (turbulent)
                    turb.factor();
            }
            flow.solve(dw);
            if (turbulent)
                turb.solve(ds);
            // Mix the coupled flow and scaled SA correction, keeping all
            // true residual evaluations and the stopping check in double.
            if (opt.depth && it >= 10) {
                for (int i = 0; i < count; i++) {
                    for (int k = 0; k < 4; k++) {
                        x[4 * i + k] = w[i][k];
                        z[4 * i + k] = opt.omega * dw[i][k];
                    }
                    if (turbulent) {
                        x[4 * count + i] = s[i][0] * weight;
                        z[4 * count + i] = ds[i][0] * (opt.omega * weight);
                    }
                }
                mix.apply(x, z);
                for (int i = 0; i < count; i++) {
                    for (int k = 0; k < 4; k++)
                        dw[i][k] = z[4 * i + k] / opt.omega;
                    if (turbulent)
                        ds[i][0] = z[4 * count + i] / (opt.omega * weight);
                }
            }
            damped = projected = 0;
            for (int i = 0; i < count; i++) {
                // Limit the complete local update when either thermodynamic
                // increment exceeds 25%. A limited iterate must still meet
                // the original residual, balance and force tolerances.
                double step = opt.omega;
                for (int k : {R, P})
                    if (std::abs(dw[i][k]) * step > .25 * w[i][k])
                        step = .25 * w[i][k] / std::abs(dw[i][k]);
                damped += (step < opt.omega);
                w[i] += dw[i] * step;
                if (!(w[i][R] > 0 && w[i][P] > 0))
                    throw std::runtime_error("nonpositive state");
                if (nodes[i].wall)
                    w[i][U] = w[i][W] = s[i][0] = 0;
                else if (turbulent) {
                    double trial = s[i][0] + opt.omega * ds[i][0];
                    if (!std::isfinite(trial))
                        throw std::runtime_error("invalid SA state");
                    projected += (trial < 0);
                    s[i][0] = max(0., trial);
                }
            }
        }
        return false;
    }
};

int main(int argc, char **argv) try {
    if (argc < 3) {
        std::cerr << "usage: flow MESH OUTPUT_PREFIX [--limit N] [--extra N] [--rebuild]"
                     " [--cfl X] [--omega X] [--reuse N] [--depth N] [--fill N]\n";
        return 1;
    }
    Solver solver(argc, argv);
    return solver.solve(argv[2]) ? 0 : 2;
} catch (const std::exception &error) {
    std::cerr << "flow: " << error.what() << '\n';
    return 1;
}
