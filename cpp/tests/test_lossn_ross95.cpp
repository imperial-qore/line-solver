/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * Port of matlab/src/api/lossn/test_lossn_ross95.m: the multirate link,
 * asymptotic, per-link and revenue-sensitivity functions of the lossn API
 * against the worked examples of K. W. Ross, "Multiservice Loss Models for
 * Broadband Telecommunication Networks", Springer, 1995, and against exact
 * references. The 41 checks and their tolerances are those of the reference.
 *
 * The mci checks use the C++ engine (mt19937_64) with the reference's seeds;
 * the sample paths differ from MATLAB's, the tolerances are statistical.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "doctest.h"
#include "line/api/lossn/lossn_asy.h"
#include "line/api/lossn/lossn_erlangfp.h"
#include "line/api/lossn/lossn_kr.h"
#include "line/api/lossn/lossn_links.h"
#include "line/api/lossn/lossn_manjunath.h"
#include "line/api/lossn/lossn_revsens.h"

using namespace line;
using namespace line::lossn;

namespace {

using Vec = std::vector<double>;
using Mat = Matrix<double>;

double maxabsdiff(const Vec& a, const Vec& b) {
    double m = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) m = std::max(m, std::fabs(a[i] - b[i]));
    return m;
}

double maxabsdiff(const Mat& a, const Mat& b) {
    double m = 0.0;
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < a.cols(); ++j) m = std::max(m, std::fabs(a(i, j) - b(i, j)));
    return m;
}

double erlangB_ref(double rho, int C) {
    double B = 1.0;
    for (int n = 1; n <= C; ++n) B = rho * B / (n + rho * B);
    return B;
}

/** Normalization constant by enumeration of the box {0..N_1} x ... x {0..N_R}. */
double enum_G(const Vec& nu, const Mat& A, const Vec& C) {
    for (double c : C)
        if (c < 0) return 0.0;
    const std::size_t R = nu.size(), J = C.size();
    std::vector<int> N(R, 0);
    for (std::size_t k = 0; k < R; ++k) {
        double best = 1e300;
        for (std::size_t j = 0; j < J; ++j)
            if (A(j, k) > 0) best = std::min(best, C[j] / A(j, k));
        N[k] = static_cast<int>(std::floor(best));
    }
    std::vector<int> n(R, 0);
    double G = 0.0;
    while (true) {
        bool feas = true;
        for (std::size_t j = 0; j < J && feas; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k < R; ++k) s += A(j, k) * n[k];
            if (s > C[j]) feas = false;
        }
        if (feas) {
            double l = 0.0;
            for (std::size_t k = 0; k < R; ++k) l += n[k] * std::log(nu[k]) - std::lgamma(n[k] + 1.0);
            G += std::exp(l);
        }
        std::size_t k = 0;
        while (k < R && n[k] == N[k]) n[k++] = 0;
        if (k == R) break;
        ++n[k];
    }
    return G;
}

/** The star network of Ross Table 5.1. */
Mat star_A() {
    const int pairs[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    Mat A(4, 12, 0.0);
    for (int p = 0; p < 6; ++p)
        for (int e = 0; e < 2; ++e) {
            A(pairs[p][e], p) = 1.0;
            A(pairs[p][e], p + 6) = 5.0;
        }
    return A;
}
const Vec Cstar = {90, 100, 110, 120};
Vec star_nu() {
    Vec v(12, 15.0);
    for (int k = 6; k < 12; ++k) v[k] = 3.0;
    return v;
}

const Vec nu2 = {3, 1.5};
const Mat A2 = {{1, 1}, {1, 2}};
const Vec C2 = {4, 5};

}  // namespace

TEST_CASE("lossn_ross95 T1: Ross Table 2.2, Kaufman-Roberts and critical loading") {
    const Vec b = {1, 6, 24};
    const int Cs[3] = {10, 100, 1000};
    const double exact[3][3] = {{0.073, 0.467, 1.000}, {0.022, 0.135, 0.544}, {0.008, 0.046, 0.183}};
    const double approx[3][3] = {{0.078, 0.471, 1.000}, {0.025, 0.149, 0.596}, {0.008, 0.047, 0.188}};
    for (int i = 0; i < 3; ++i) {
        Vec rho(3);
        for (int k = 0; k < 3; ++k) rho[k] = Cs[i] / (3.0 * b[k]);
        const auto kr = lossn_kr(rho, b, static_cast<long>(Cs[i]));
        const auto as = lossn_kr_asy(rho, b, static_cast<double>(Cs[i]));
        CAPTURE(Cs[i]);
        CHECK(maxabsdiff(kr.B, Vec(exact[i], exact[i] + 3)) < 5e-4 + 1e-12);
        CHECK(maxabsdiff(as.B, Vec(approx[i], approx[i] + 3)) < 5e-4 + 1e-12);
        CHECK((std::fabs(as.alpha) < 1e-12 && std::fabs(as.sigma * as.sigma - 31.0 / 3.0) < 1e-12));
        double sq = 0.0;
        for (double v : kr.q) sq += v;
        Vec ql(3);
        for (int k = 0; k < 3; ++k) ql[k] = rho[k] * (1 - kr.B[k]);
        CHECK((std::fabs(sq - 1) < 1e-12 && kr.q.size() == static_cast<std::size_t>(Cs[i] + 1) &&
               maxabsdiff(kr.QLen, ql) < 1e-12));
    }
}

TEST_CASE("lossn_ross95 T2: single class is Erlang B; zero-size and oversize classes") {
    const auto kr = lossn_kr(Vec{8, 2, 1}, Vec{1, 0, 11}, 10L);
    const double eb = erlangB_ref(8, 10);
    CHECK(std::fabs(kr.B[0] - eb) < 1e-12);
    CHECK((kr.B[1] == 0 && kr.B[2] == 1));
}

TEST_CASE("lossn_ross95 T3: dimensioning returns the smallest feasible capacity") {
    const Vec b = {1, 6, 24};
    Vec rho(3);
    for (int k = 0; k < 3; ++k) rho[k] = 1000.0 / (3 * b[k]);
    const Vec target = {0.01, 0.05, 0.2};
    const auto d = lossn_kr_dim(rho, b, target);
    MESSAGE("T3 dimensioning C=" << d.C);
    const auto prev = lossn_kr(rho, b, d.C - 1);
    const auto at = lossn_kr(rho, b, d.C);
    bool allle = true, anygt = false;
    for (int k = 0; k < 3; ++k) {
        allle = allle && d.B[k] <= target[k];
        anygt = anygt || prev.B[k] > target[k];
    }
    CHECK((allle && anygt));
    CHECK(maxabsdiff(d.B, at.B) < 1e-12);
    const double eb = erlangB_ref(8, 10);
    CHECK(lossn_kr_dim(Vec{8}, Vec{1}, eb).C == 10);
}

TEST_CASE("lossn_ross95 T4: Kelly limit") {
    const Mat A = star_A();
    const Vec nustar = star_nu();
    {
        const auto r = lossn_asy(nustar, A, Cstar);
        bool zero = true;
        for (double v : r.Loss) zero = zero && v == 0;
        for (double v : r.a) zero = zero && v == 0;
        CHECK((zero && maxabsdiff(r.QLen, nustar) == 0));
    }
    {
        const auto r = lossn_asy(Vec{15}, Mat{{1}}, Vec{10});
        CHECK((std::fabs(r.Loss[0] - 1.0 / 3) < 1e-12 && std::fabs(r.a[0] - 1.0 / 3) < 1e-12));
    }
    {
        Vec nu3 = nustar;
        for (double& v : nu3) v *= 3;
        const auto r = lossn_asy(nu3, A, Cstar);
        bool ok = true;
        for (std::size_t j = 0; j < 4; ++j) {
            double s = -Cstar[j];
            for (std::size_t k = 0; k < 12; ++k) s += A(j, k) * r.QLen[k];
            ok = ok && s <= 1e-8 && (!(r.a[j] > 0) || std::fabs(s) < 1e-8);
        }
        CHECK(ok);
        Vec lref(12);
        for (std::size_t k = 0; k < 12; ++k) {
            double p = 1.0;
            for (std::size_t j = 0; j < 4; ++j) p *= std::pow(1 - r.a[j], A(j, k));
            lref[k] = 1 - p;
        }
        CHECK(maxabsdiff(r.Loss, lref) < 1e-12);
    }
    {
        const Vec nuS = {2, 1};
        const Mat AS = {{1, 2}, {1, 0}};
        const Vec CS = {2, 1};
        const auto lim = lossn_asy(nuS, AS, CS);
        const auto ex60 = lossn_manjunath(Vec{120, 60}, AS, Vec{120, 60});
        const auto ex120 = lossn_manjunath(Vec{240, 120}, AS, Vec{240, 120});
        MESSAGE("T4 heavy traffic: Kelly " << lim.Loss[0] << " " << lim.Loss[1] << " exact N=60 "
                << ex60.Loss[0] << " " << ex60.Loss[1] << " N=120 " << ex120.Loss[0] << " "
                << ex120.Loss[1]);
        CHECK(maxabsdiff(lim.Loss, Vec{0.5, 0.5}) < 1e-12);
        const double d120 = maxabsdiff(lim.Loss, ex120.Loss), d60 = maxabsdiff(lim.Loss, ex60.Loss);
        CHECK((d120 < 0.01 && d120 < 0.6 * d60));
    }
    {
        const auto r = lossn_asy(Vec{1, 1}, Mat{{1, 0}, {1, 1}}, Vec{0, 2});
        CHECK((r.Loss == Vec{1, 0} && r.a[0] == 1));
    }
}

TEST_CASE("lossn_ross95 T5: per-link blocking and occupancy") {
    const auto ex = lossn_links(nu2, A2, C2, "exact");
    const auto rc = lossn_links(nu2, A2, C2, "rec");
    const auto mj = lossn_manjunath(nu2, A2, C2);
    const double Gref = enum_G(nu2, A2, C2);
    Mat Eref(2, 2, 0.0);
    for (std::size_t j = 0; j < 2; ++j)
        for (std::size_t r = 0; r < 2; ++r) {
            Vec Cj = C2;
            Cj[j] -= A2(j, r);
            Eref(j, r) = 1 - enum_G(nu2, A2, Cj) / Gref;
        }
    MESSAGE("T5 link blocking exact [" << ex.E(0, 0) << " " << ex.E(0, 1) << ";" << ex.E(1, 0)
            << " " << ex.E(1, 1) << "]");
    CHECK(maxabsdiff(ex.E, Eref) < 1e-10);
    CHECK((maxabsdiff(rc.E, ex.E) < 1e-10 && maxabsdiff(rc.Occ, ex.Occ) < 1e-10 &&
           maxabsdiff(rc.Loss, ex.Loss) < 1e-10));
    Vec occ(2, 0.0);
    for (std::size_t j = 0; j < 2; ++j)
        for (std::size_t r = 0; r < 2; ++r) occ[j] += A2(j, r) * ex.QLen[r];
    CHECK((maxabsdiff(ex.Loss, mj.Loss) < 1e-12 && maxabsdiff(ex.Occ, occ) < 1e-12));
    bool ge = true;
    for (std::size_t r = 0; r < 2; ++r)
        ge = ge && ex.Loss[r] >= std::max(ex.E(0, r), ex.E(1, r)) - 1e-12;
    CHECK(ge);
    const double eb = erlangB_ref(8, 10);
    const auto e1 = lossn_links(Vec{8}, Mat{{1}}, Vec{10}, "exact");
    CHECK((std::fabs(e1.E(0, 0) - eb) < 1e-12 && std::fabs(e1.Loss[0] - eb) < 1e-12));
    const auto ef = lossn_links(nu2, A2, C2, "erlangfp");
    const auto fp = lossn_erlangfp(nu2, A2, C2);
    CHECK((maxabsdiff(ef.E, fp.E) == 0 && ef.Loss == fp.Loss));
    LossnMciOptions<double> mo;
    mo.samples = 200000;
    const auto em = lossn_links(nu2, A2, C2, "mci", mo, 1);
    CHECK((maxabsdiff(em.E, ex.E) < 0.01 && maxabsdiff(em.Loss, ex.Loss) < 0.01));
    const auto ea = lossn_links(nu2, A2, C2, "asy");
    const auto aa = lossn_asy(nu2, A2, C2);
    Mat Eaa(2, 2, 0.0);
    for (std::size_t j = 0; j < 2; ++j)
        for (std::size_t r = 0; r < 2; ++r)
            Eaa(j, r) = A2(j, r) > 0 ? 1 - std::pow(1 - aa.a[j], A2(j, r)) : 0.0;
    CHECK(maxabsdiff(ea.E, Eaa) < 1e-12);
}

TEST_CASE("lossn_ross95 T6: revenue sensitivity against central differences") {
    const Vec w2 = {1, 2};
    const auto ex = lossn_revsens(nu2, A2, C2, w2, "exact");
    const auto rc = lossn_revsens(nu2, A2, C2, w2, "rec");
    const double h = 1e-5;
    Vec fd(2);
    auto rev = [&](const Vec& nu) {
        const auto q = lossn_manjunath(nu, A2, C2).QLen;
        return w2[0] * q[0] + w2[1] * q[1];
    };
    for (std::size_t k = 0; k < 2; ++k) {
        Vec np = nu2, nm = nu2;
        np[k] += h;
        nm[k] -= h;
        fd[k] = (rev(np) - rev(nm)) / (2 * h);
    }
    MESSAGE("T6 dW exact " << ex.dW[0] << " " << ex.dW[1] << "  central differences " << fd[0]
            << " " << fd[1]);
    CHECK(maxabsdiff(ex.dW, fd) < 1e-7);
    CHECK(std::max({maxabsdiff(rc.dW, ex.dW), maxabsdiff(rc.c, ex.c), std::fabs(rc.W - ex.W),
                    maxabsdiff(rc.clink, ex.clink)}) < 1e-10);
    const auto lk = lossn_links(nu2, A2, C2, "exact");
    Vec idn(2);
    for (std::size_t k = 0; k < 2; ++k) idn[k] = (1 - lk.Loss[k]) * (w2[k] - ex.c[k]);
    CHECK((std::fabs(ex.W - (w2[0] * lk.QLen[0] + w2[1] * lk.QLen[1])) < 1e-12 &&
           maxabsdiff(ex.dW, idn) < 1e-12));
    LossnMciOptions<double> mo;
    mo.samples = 400000;
    const auto mc = lossn_revsens(nu2, A2, C2, w2, "mci", mo, 3);
    MESSAGE("T6 mci " << mc.dW[0] << " " << mc.dW[1] << "  CI [" << mc.revsensCI(0, 0) << " "
            << mc.revsensCI(0, 1) << ";" << mc.revsensCI(1, 0) << " " << mc.revsensCI(1, 1) << "]");
    bool inside = true;
    for (std::size_t k = 0; k < 2; ++k)
        inside = inside && mc.revsensCI(k, 0) <= ex.dW[k] + 1e-3 && ex.dW[k] - 1e-3 <= mc.revsensCI(k, 1);
    CHECK(inside);
    CHECK((std::fabs(mc.W - ex.W) < 0.01 && maxabsdiff(mc.c, ex.c) < 0.05 &&
           maxabsdiff(mc.clink, ex.clink) < 0.05));
    const auto nf = lossn_revsens(Vec{1, 1}, Mat{{1, 3}}, Vec{2}, Vec{1, 1}, "exact");
    CHECK((nf.dW[1] == 0 && std::isnan(nf.c[1])));
}

TEST_CASE("lossn_ross95 T7: Ross Table 5.1, erlangfp revenue sensitivities of the star") {
    const Vec wstar = {1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 3.0, 3.6, 4.2, 4.8, 5.4, 6.0};
    const Vec book = {0.34, 0.66, 0.94, 1.12, 1.41, 1.76, -0.29, 0.64, 1.51, 2.00, 3.02, 4.44};
    const auto r = lossn_revsens(star_nu(), star_A(), Cstar, wstar, "erlangfp");
    std::string line;
    for (double v : r.dW) line += " " + std::to_string(v);
    MESSAGE("T7 LINE" << line);
    CHECK(maxabsdiff(Vec(r.dW.begin(), r.dW.begin() + 7), Vec(book.begin(), book.begin() + 7)) <
          0.005 + 1e-12);
    CHECK(maxabsdiff(r.dW, book) < 0.03);
    CHECK(r.dW[6] < 0);
}
