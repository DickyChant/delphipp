// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>

#include "delphipp/helix.hpp"
#include "delphipp/magnetic_field.hpp"

namespace {

void require(bool cond, const char* expr, const char* file, int line) {
  if (!cond) {
    std::cerr << file << ':' << line << ": Check failed: " << expr << '\n';
    std::abort();
  }
}

}  // namespace

#define CHECK(expr) require((expr), #expr, __FILE__, __LINE__)

int main() {
  using namespace delphipp;

  constexpr float kPi = std::numbers::pi_v<float>;

  // 1. MagneticField inside solenoid (B0 = 1.2 T)
  MagneticField field;
  const auto center = field.evaluate({0.0f, 0.0f, 0.0f});
  CHECK(std::fabs(center.bz_tesla() - 1.2f) < 1e-4f);
  CHECK(std::fabs(center.bz - 1.2f * kFieldConvGeVPerCmT) < 1e-6f);

  // Outside solenoid
  const auto outside = field.evaluate({300.0f, 0.0f, 0.0f});
  CHECK(std::fabs(outside.bz_tesla()) < 1e-6f);

  // SAT superconducting quadrupole region
  field.set_sat_quad_gradient(0.01f);
  const auto sat = field.evaluate({3.0f, 4.0f, 450.0f});
  CHECK(std::fabs(sat.bx - 0.04f) < 1e-6f);
  CHECK(std::fabs(sat.by - 0.03f) < 1e-6f);
  CHECK(sat.bz == 0.0f);

  // 2. PerigeeTrack momentum & exact TOF cylinder propagation (311.25 cm)
  const float p_t = 10.0f;  // 10 GeV/c transverse momentum
  PerigeeTrack trk{
      .eps = 0.5f,
      .z0 = 2.0f,
      .theta = 1.2f,
      .phi0 = 0.4f,
      .inv_r = center.bz / p_t,
  };
  CHECK(std::fabs(trk.pt_gev(center.bz) - p_t) < 1e-4f);

  constexpr float kTofRadiusCm = 311.25f;
  const auto at_tof = propagate_to_cylinder(trk, kTofRadiusCm);
  CHECK(at_tof.has_value());
  const float r_hit = std::hypot(at_tof->xyz[0], at_tof->xyz[1]);
  CHECK(std::fabs(r_hit - kTofRadiusCm) < 1e-3f);
  const float dir_norm = std::sqrt(at_tof->dir[0] * at_tof->dir[0] +
                                   at_tof->dir[1] * at_tof->dir[1] +
                                   at_tof->dir[2] * at_tof->dir[2]);
  CHECK(std::fabs(dir_norm - 1.0f) < 1e-5f);
  const auto at_tof_arc = propagate_arc(trk, at_tof->arc_xy_cm);
  CHECK(std::fabs(at_tof_arc.xyz[0] - at_tof->xyz[0]) < 1e-5f);
  CHECK(std::fabs(at_tof_arc.xyz[1] - at_tof->xyz[1]) < 1e-5f);
  CHECK(std::fabs(at_tof_arc.xyz[2] - at_tof->xyz[2]) < 1e-5f);

  // 3. Sign coverage: both signs of curvature (k > 0, k < 0) and impact parameter (eps > 0, eps < 0)
  for (const float k : std::array<float, 2>{0.002f, -0.002f}) {
    for (const float eps : std::array<float, 2>{12.5f, -12.5f}) {
      const PerigeeTrack signed_trk{
          .eps = eps,
          .z0 = -3.5f,
          .theta = 1.15f,
          .phi0 = 0.7f,
          .inv_r = k,
      };
      for (const float r_target : std::array<float, 3>{50.0f, 150.0f, kTofRadiusCm}) {
        const auto hit = propagate_to_cylinder(signed_trk, r_target);
        CHECK(hit.has_value());
        CHECK(hit->arc_xy_cm >= 0.0f);
        CHECK(std::fabs(std::hypot(hit->xyz[0], hit->xyz[1]) - r_target) < 1e-3f);

        const auto arc_pt = propagate_arc(signed_trk, hit->arc_xy_cm);
        CHECK(std::fabs(std::hypot(arc_pt.xyz[0], arc_pt.xyz[1]) - r_target) < 1e-3f);
        CHECK(std::fabs(arc_pt.xyz[0] - hit->xyz[0]) < 1e-5f);
        CHECK(std::fabs(arc_pt.xyz[1] - hit->xyz[1]) < 1e-5f);
        CHECK(std::fabs(arc_pt.xyz[2] - hit->xyz[2]) < 1e-5f);
      }
    }
  }

  // 4. Straight-line limit (k == 0 and |k| < 1e-9)
  for (const float k : std::array<float, 3>{0.0f, 1e-11f, -1e-11f}) {
    for (const float eps : std::array<float, 2>{10.0f, -10.0f}) {
      const PerigeeTrack line_trk{
          .eps = eps,
          .z0 = 1.0f,
          .theta = 1.3f,
          .phi0 = 0.5f,
          .inv_r = k,
      };
      const auto hit = propagate_to_cylinder(line_trk, kTofRadiusCm);
      CHECK(hit.has_value());
      const float expected_s = std::sqrt(kTofRadiusCm * kTofRadiusCm - eps * eps);
      CHECK(std::fabs(hit->arc_xy_cm - expected_s) < 1e-3f);
      CHECK(std::fabs(std::hypot(hit->xyz[0], hit->xyz[1]) - kTofRadiusCm) < 1e-3f);
      const auto arc_pt = propagate_arc(line_trk, hit->arc_xy_cm);
      CHECK(std::fabs(std::hypot(arc_pt.xyz[0], arc_pt.xyz[1]) - kTofRadiusCm) < 1e-3f);
    }
  }

  // 5. Tangent and unreachable cylinder cases
  {
    // Target smaller than |eps|
    const PerigeeTrack trk_pos_eps{.eps = 10.0f, .phi0 = 0.2f, .inv_r = 0.002f};
    const PerigeeTrack trk_neg_eps{.eps = -10.0f, .phi0 = 0.2f, .inv_r = 0.002f};
    CHECK(!propagate_to_cylinder(trk_pos_eps, 9.9f).has_value());
    CHECK(!propagate_to_cylinder(trk_neg_eps, 9.9f).has_value());

    // Tangent at perigee (R == |eps|, 1 + k*eps > 0)
    const auto at_perigee = propagate_to_cylinder(trk_pos_eps, 10.0f);
    CHECK(at_perigee.has_value());
    CHECK(std::fabs(at_perigee->arc_xy_cm) < 1e-6f);
    CHECK(std::fabs(std::hypot(at_perigee->xyz[0], at_perigee->xyz[1]) - 10.0f) < 1e-5f);

    // Exact outer turning point (apogee) with binary-exact curvature k = +/- 1/64
    const PerigeeTrack tan_pos{.eps = 1.0f, .z0 = 0.0f, .theta = 1.5f, .phi0 = 0.3f, .inv_r = 0.015625f};
    const auto at_tan_pos = propagate_to_cylinder(tan_pos, 129.0f);
    CHECK(at_tan_pos.has_value());
    CHECK(std::fabs(at_tan_pos->arc_xy_cm - 64.0f * kPi) < 1e-3f);
    CHECK(std::fabs(std::hypot(at_tan_pos->xyz[0], at_tan_pos->xyz[1]) - 129.0f) < 1e-3f);
    const auto tan_pos_arc = propagate_arc(tan_pos, at_tan_pos->arc_xy_cm);
    CHECK(std::fabs(std::hypot(tan_pos_arc.xyz[0], tan_pos_arc.xyz[1]) - 129.0f) < 1e-3f);
    CHECK(!propagate_to_cylinder(tan_pos, 129.5f).has_value());
    CHECK(!propagate_to_cylinder(tan_pos, kTofRadiusCm).has_value());

    const PerigeeTrack tan_neg{.eps = 1.0f, .z0 = 0.0f, .theta = 1.5f, .phi0 = 0.3f, .inv_r = -0.015625f};
    const auto at_tan_neg = propagate_to_cylinder(tan_neg, 127.0f);
    CHECK(at_tan_neg.has_value());
    CHECK(std::fabs(at_tan_neg->arc_xy_cm - 64.0f * kPi) < 1e-3f);
    CHECK(std::fabs(std::hypot(at_tan_neg->xyz[0], at_tan_neg->xyz[1]) - 127.0f) < 1e-3f);
    const auto tan_neg_arc = propagate_arc(tan_neg, at_tan_neg->arc_xy_cm);
    CHECK(std::fabs(std::hypot(tan_neg_arc.xyz[0], tan_neg_arc.xyz[1]) - 127.0f) < 1e-3f);
    CHECK(!propagate_to_cylinder(tan_neg, 127.5f).has_value());

    // Inward-curving (1 + k*eps < 0) and origin-centered (1 + k*eps == 0) unreachable outer cylinders
    const PerigeeTrack inward{.eps = -60.0f, .phi0 = 0.0f, .inv_r = 0.02f};
    CHECK(!propagate_to_cylinder(inward, 70.0f).has_value());
    const PerigeeTrack origin_circle{.eps = 50.0f, .phi0 = 0.0f, .inv_r = -0.02f};
    CHECK(!propagate_to_cylinder(origin_circle, 60.0f).has_value());
  }

  // 6. Endcap plane propagation (z = 450 cm)
  const auto at_hof = propagate_to_z(trk, 450.0f);
  CHECK(at_hof.has_value());
  CHECK(std::fabs(at_hof->xyz[2] - 450.0f) < 1e-3f);

  std::cout << "test_field_helix: PASS\n";
  return 0;
}
