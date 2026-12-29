// Copyright (C) 2015-2022 Severin Strobl <git@severin-strobl.de>
//
// SPDX-License-Identifier: MIT
//
// Exact calculation of the overlap volume of spheres and mesh elements.
// http://dx.doi.org/10.1016/j.jcp.2016.02.003

#ifdef OVERLAP_HAVE_FEENABLEEXCEPT
// Vectorized Eigen (>= 5.0) evaluates unused lanes of partial packets, which
// can raise floating-point exceptions unrelated to the computed values.
#define EIGEN_DONT_VECTORIZE
#include <cfenv>
#endif

#include "common.hpp"

TEST_SUITE("SphereElementOverlapArea") {
  TEST_CASE("EdgeCases") {
#ifdef OVERLAP_HAVE_FEENABLEEXCEPT
    feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW | FE_UNDERFLOW);
#endif
    using namespace overlap;

    const auto epsilon = std::sqrt(std::numeric_limits<Scalar>::epsilon());
    const auto spheres = std::vector<Sphere>{
        {{0, 0, 0}, 0.5},
        {{-1, 3, 9}, 10},
        {{0.5, 0.5, 0.5}, 0.50001 * std::sqrt(2)},

        {{-1.534427712524021, -0.6526040637766801, 3.823443102163421},
         5.459817873898927},

        {{-2.291983426015874, -3.495618444307236, 2.067917670011271},
         4.797942866073771},

        {{-0.2174878528692581, -3.076535346840716, 0.53771818665538},
         2.856370661961459},

        {{-0.4599350500370143, 4.782461234807632, -2.6269327661783},
         5.2681424105015},

        {{-0.7611917089641156, -0.8319982272779169, -0.004847761469840783},
         2.103084880441632},

        {{2.992123379449451, -0.4987719594414469, 1.44196971013958},
         4.706537474211725},

        {{7.730555059112917, -4.2876080903382061, 7.2439905871817235},
         10.98560543306116},

        // vertices on or close to the surface of the sphere
        {{0, -1, 0}, 1.4142135623730951},
        {{0, -1, -1}, 2.2360680020965376},
        {{-1, -1, 0}, 2.236067979735858},
        {{-1, -1, 0}, 2.2360680020965376}};

    for (const Sphere& sphere : spheres) {
      INFO("sphere.center: ", sphere.center.transpose());
      validate_overlap_area(sphere, unit_hexahedron(), epsilon * sphere.volume);
    }
  }

  TEST_CASE("VertexOnSurface") {
    using namespace overlap;

    const auto hex = unit_hexahedron();
    const auto sphere = Sphere{{0, 0, -1}, 1.4142135623731094};
    const auto half_disk =
        Scalar{0.5} * detail::pi * (sphere.radius * sphere.radius - Scalar{1});

    const auto areas = overlap_area(sphere, hex);
    CHECK(areas[1] == Approx(hex.faces[0].area).epsilon(1e-12));
    for (auto face_idx = 1U; face_idx < 5U; ++face_idx) {
      CHECK(areas[face_idx + 1] == Approx(half_disk).epsilon(1e-12));
    }
    CHECK(areas[6] == Approx(0).scale(hex.faces[5].area).epsilon(1e-12));
    CHECK(areas.back() ==
          Approx(hex.faces[0].area + 4 * half_disk).epsilon(1e-12));
  }

  // the plane of a face with a snapped edge is just outside of the sphere
  TEST_CASE("VertexOnSurfaceFaceOutside") {
    using namespace overlap;

    const auto sphere = Sphere{};
    const auto tet = Tetrahedron{{{
        {-1e-8, 1.000000000000002, 0},
        {1e-8, 1.000000000000002, 0},
        {0, 1.000000000000002, 1},
        {0, 0, 0},
    }}};

#ifdef OVERLAP_HAVE_FEENABLEEXCEPT
    std::feclearexcept(FE_ALL_EXCEPT);
#endif
    const auto areas = overlap_area(sphere, tet);
#ifdef OVERLAP_HAVE_FEENABLEEXCEPT
    CHECK(std::fetestexcept(FE_INVALID) == 0);
#endif

    CHECK(areas[1] == Approx(0).scale(sphere.surface_area()).epsilon(1e-12));
    CHECK(areas[3] == Approx(detail::pi / 8).epsilon(1e-7));
    CHECK(areas[4] == Approx(detail::pi / 8).epsilon(1e-7));
  }
}
