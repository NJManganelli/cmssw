// The refit engine against hand-computed cases and invariants of its own definitions. The payload cases need the
// refit payload on the CMSSW search path and are skipped without it.
#include "catch2/catch_all.hpp"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsRefitV3.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

using namespace smartpixels::v3;

namespace {
  constexpr const char* kManifest = "L1Trigger/Phase3SmartPixels/data/refit_v3/v1/manifest.json";

  const Payloads& payloads() {
    static const Payloads p = [] {
      std::string path;
      try {
        path = edm::FileInPath(kManifest).fullPath();
      } catch (...) {
        SKIP("the refit payload " << kManifest << " is not on the CMSSW search path");
      }
      Payloads q;
      q.load(path);
      return q;
    }();
    return p;
  }

  bool close(double a, double b, double rel = 1e-12, double abs = 0.) {
    return std::abs(a - b) <= std::max(rel * std::max(std::abs(a), std::abs(b)), abs);
  }
}  // namespace

TEST_CASE("innovation chi2 of hand-computed residuals", "[refitV3]") {
  const std::array<bool, 4> all{{true, true, true, true}};
  Mat4 S{};
  S[0][0] = 1.;
  S[1][1] = 2.;
  S[2][2] = 3.;
  S[3][3] = 4.;
  const Vec4 sig{{1., 1., 1., 2.}};
  const Vec4 r{{1., 2., 3., 4.}};
  REQUIRE(close(Engine::innovationChi2(r, S, sig, all), 1. / 2. + 4. / 3. + 9. / 4. + 16. / 8.));

  Vec4 rMasked = r;
  rMasked[3] = kNaN;
  REQUIRE(close(Engine::innovationChi2(rMasked, S, sig, {{true, true, true, false}}), 1. / 2. + 4. / 3. + 9. / 4.));
  Vec4 rNaN = r;
  rNaN[2] = kNaN;
  REQUIRE(close(Engine::innovationChi2(rNaN, S, sig, all), 1. / 2. + 4. / 3. + 16. / 8.));

  Mat4 C{};
  C[0][0] = C[1][1] = C[0][1] = C[1][0] = 1.;
  REQUIRE(close(Engine::innovationChi2({{1., 1., 0., 0.}}, C, {{1., 1., 1., 1.}}, {{true, true, false, false}}),
                2. / 3.));

  // r = M x with M = S + 1 symmetric positive definite: chi2 = r . x
  const Mat4 M{{{{4., 1., 0., 0.}}, {{1., 3., 1., 0.}}, {{0., 1., 2., 0.5}}, {{0., 0., 0.5, 1.}}}};
  const Vec4 x{{1., -1., 2., 0.5}};
  Mat4 Sfull = M;
  Vec4 rFull{};
  for (int i = 0; i < 4; ++i) {
    Sfull[i][i] -= 1.;
    for (int k = 0; k < 4; ++k)
      rFull[i] += M[i][k] * x[k];
  }
  REQUIRE(close(Engine::innovationChi2(rFull, Sfull, {{1., 1., 1., 1.}}, all), 10.25));
}

TEST_CASE("two-layer scores", "[refitV3]") {
  const std::array<double, 2> x1{{1., 2.}};
  const double P = 5.;
  REQUIRE(Engine::tree2Scores(x1, nullptr, P) == std::array<double, 3>{{1., 2., 5.}});
  std::array<std::array<double, 2>, 3> x2{{{{4., 3.}}, {{7., 8.}}, {{kInf, kInf}}}};
  REQUIRE(Engine::tree2Scores(x1, &x2, P) == std::array<double, 3>{{4., 7., 10.}});
  x2[0] = {{kInf, kInf}};
  x2[2] = {{9., 6.}};
  REQUIRE(Engine::tree2Scores(x1, &x2, P) == std::array<double, 3>{{6., 7., 11.}});
}

TEST_CASE("Highland scattering angle", "[refitV3]") {
  const double c0 = 0.0136, c1 = 0.038;
  // (0.0136 sqrt(0.01) (1 + 0.038 ln 0.01))^2
  REQUIRE(close(Engine::highlandTheta2(0.01, 1., 0., c0, c1), 1.258894781967662e-06, 1e-12));
  REQUIRE(close(Engine::highlandTheta2(0.01, 2., 0., c0, c1), Engine::highlandTheta2(0.01, 1., 0., c0, c1) / 4.));
  REQUIRE(
      close(Engine::highlandTheta2(0.01, 3., std::sqrt(3.), c0, c1), Engine::highlandTheta2(0.02, 3., 0., c0, c1)));
  REQUIRE(Engine::highlandTheta2(1e-12, 1., 0., c0, c1) == 0.);
}

TEST_CASE("angle-table entries and keys", "[refitV3]") {
  double m = 0.1, sig = 0.02;
  applyAngleEntry({0, 0.5, 1.5}, m, sig);
  REQUIRE((m == 0.1 && sig == 0.02));
  applyAngleEntry({1, 0.5, 1.5}, m, sig);
  REQUIRE((close(m, 0.09) && close(sig, 0.03)));
  applyAngleEntry({2, 0.5, 1.5}, m, sig);
  REQUIRE((std::isnan(m) && std::isnan(sig)));
  REQUIRE(close(barrelKey(-1, std::sqrt(3.), 0.4), -0.2));
  REQUIRE(close(discKey(0.3, -0.4), -0.5));
  REQUIRE(discKey(0.3, 0.) == 0.);
}

TEST_CASE("seed model: block structure, correlations and linearity in 1/p^2", "[refitV3]") {
  const auto& seed = payloads().seed;
  const std::pair<double, std::array<double, 3>> points[] = {{0.1, {{3., 5., 9.}}},
                                                             {0.8, {{3., 5., 9.}}},
                                                             {1.2, {{4., 6., 9.}}},
                                                             {1.6, {{5., 8., 12.}}},
                                                             {2.0, {{8., 12., 20.}}},
                                                             {2.4, {{12., 16., 24.}}}};
  const int T[3] = {0, 1, 4}, L[2] = {2, 3};
  for (const auto& [eta, ps] : points) {
    std::array<Mat5, 3> M;
    for (int j = 0; j < 3; ++j) {
      bool clipped = true;
      M[j] = seed.dC(eta, ps[j], &clipped);
      REQUIRE(!clipped);
    }
    const Mat5& A = M[0];
    for (int i = 0; i < 5; ++i) {
      REQUIRE(A[i][i] > 0.);
      for (int k = 0; k < 5; ++k) {
        INFO("|eta| " << eta << " (" << i << "," << k << ")");
        REQUIRE(close(A[i][k], A[k][i]));
        if (i != k)
          REQUIRE(std::abs(A[i][k]) < std::sqrt(A[i][i] * A[k][k]));
      }
    }
    for (int t : T)
      for (int l : L)
        REQUIRE(A[t][l] == 0.);
    const double u0 = 1. / (ps[0] * ps[0]), u1 = 1. / (ps[1] * ps[1]), u2 = 1. / (ps[2] * ps[2]);
    for (int i = 0; i < 5; ++i)
      for (int k = 0; k < 5; ++k) {
        const double lin = M[0][i][k] + (M[1][i][k] - M[0][i][k]) * (u2 - u0) / (u1 - u0);
        REQUIRE(close(M[2][i][k], lin, 1e-9, 1e-12 * std::sqrt(A[i][i] * A[k][k])));
      }
    bool clipped = false;
    const Mat5 far = seed.dC(eta, 1e6, &clipped);
    if (clipped)
      for (int i = 0; i < 5; ++i)
        REQUIRE(far[i][i] < M[2][i][i] * (1. + 1e-12));
  }
}

TEST_CASE("payload tables: finite positive widths, skip prices and angle corrections", "[refitV3]") {
  const auto& p = payloads();
  for (int size = 1; size <= 12; ++size)
    for (double c : {0., 0.07, 0.3, 1.0, 2.0, 120.}) {
      INFO("size " << size << " |cot| " << c);
      REQUIRE((std::isfinite(p.rU(size, c)) && p.rU(size, c) > 0.));
      REQUIRE((std::isfinite(p.rV(size, c)) && p.rV(size, c) > 0.));
    }
  for (const char* dims : {"xy", "xya", "xyb", "xyab"})
    for (int code : {1, 2, 3, 4, 11, 12, 13, 14, 101, 102, 103, 104})
      for (bool first : {false, true}) {
        INFO(dims << " code " << code << " first " << first);
        const double price = p.skipPrice(dims, code, first);
        REQUIRE((std::isfinite(price) && price > 0.));
        const int level = p.skipPriceLevel(dims, code, first);
        REQUIRE((level >= 0 && level <= 4));
      }
  for (double key : {-3., -1., -0.45, 0., 0.45, 1., 3.})
    for (bool beta : {false, true}) {
      for (int S : {1, 2, 3, 4})
        for (int sign : {-1, 1}) {
          const auto e = p.barrelAngle(S, sign, key, beta);
          REQUIRE((e.mode >= 0 && e.mode <= 2));
          if (e.mode == 1)
            REQUIRE((std::isfinite(e.c) && e.w > 0.));
        }
      for (int S : {11, 12, 13, 14}) {
        const auto e = p.discAngle(S, key, beta);
        REQUIRE((e.mode >= 0 && e.mode <= 2));
        if (e.mode == 1)
          REQUIRE((std::isfinite(e.c) && e.w > 0.));
      }
    }
  REQUIRE(p.barrelAngle(1, 0, 0.3, false).mode == 0);
  REQUIRE(p.discAngle(11, kNaN, true).mode == 0);
}
