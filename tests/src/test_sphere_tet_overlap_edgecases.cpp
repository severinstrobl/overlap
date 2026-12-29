// Copyright (C) 2015-2022 Severin Strobl <git@severin-strobl.de>
//
// SPDX-License-Identifier: MIT
//
// Exact calculation of the overlap volume of spheres and mesh elements.
// http://dx.doi.org/10.1016/j.jcp.2016.02.003

#include "common.hpp"

namespace {

using namespace overlap;

// face i of the tetrahedron is face 0 (i = 0) or 1 (i > 0) of sub-tetrahedron i
void validate_tet_decomposition(const Sphere& sphere, const Tetrahedron& tet,
                                const Scalar epsilon) {
  auto tets4 = std::array<Tetrahedron, 4>{};
  decompose(tet, tets4);

  auto volume = Scalar{0};
  auto area = Scalar{0};
  auto face_areas = std::array<Scalar, 4>{};
  REQUIRE_NOTHROW({
    for (auto idx = 0U; idx < tets4.size(); ++idx) {
      const auto sub_areas = overlap_area(sphere, tets4[idx]);
      volume += overlap_volume(sphere, tets4[idx]);
      area += sub_areas[0];
      face_areas[idx] = sub_areas[idx == 0 ? 1 : 2];
    }
  });

  CHECK(overlap_volume(sphere, tet) ==
        Approx(volume).epsilon(epsilon).scale(sphere.volume));

  const auto areas = overlap_area(sphere, tet);
  CHECK(areas[0] == Approx(area).epsilon(epsilon).scale(sphere.surface_area()));
  for (auto idx = 0U; idx < face_areas.size(); ++idx) {
    CHECK(
        areas[idx + 1] ==
        Approx(face_areas[idx]).epsilon(epsilon).scale(sphere.surface_area()));
  }
}

const auto regular_tet = Tetrahedron{{{
    {-0.28867513459481287, -0.5, 0},
    {0.57735026918962573, 0, 0},
    {-0.28867513459481287, 0.5, 0},
    {0, 0, 0.81649658092772592},
}}};

}  // namespace

TEST_SUITE("SphereTetOverlap") {
  using namespace overlap;

  TEST_CASE("EdgeCases") {
    // clang-format off
		const auto spheres = std::vector<Sphere>{
			{Vector::Zero(), 1.0},
			{{-0.01725, 0, 0}, 1.0},
			{Vector::Zero(), 1.0}
		};

		const auto tetrahedra = std::vector<Tetrahedron>{
			{{{
				{0.0357829, 0, 1.01271},
				{0, 0, 1.01271},
				{0.0356948, 0.0386086, 0.962075},
				{0, 0, 0.962075}
			}}},
			{{{
				{0.9667906976744187, 0, 3.098296812907414e-16},
				{1.002654107311333, 0.0384643285369352, -2.82302142880589e-16},
				{1.002573643410853, 0, 4.131062417209885e-16},
				{1.002573643410853, 0, -0.05063534883720874}
			}}},
			{{{
				{0.28, -0.9599999999999999, -0.02102000000000028},
				{0.2400000000000001, -0.9599999999999999, 0.01898000000000015},
				{0.28, -0.9999999999999999, 0.01898000000000015},
				{0.28, -0.9599999999999999, 0.01898000000000015}
			}}}
		};
    // clang-format on

    REQUIRE(spheres.size() == tetrahedra.size());

    const auto epsilon = std::sqrt(std::numeric_limits<Scalar>::epsilon());
    for (std::size_t idx = 0; idx < spheres.size(); ++idx) {
      std::array<Tetrahedron, 4> tets4;
      decompose(tetrahedra[idx], tets4);

      const auto overlapCalcTet = overlap_volume(spheres[idx], tetrahedra[idx]);
      auto overlapCalcTets4 = Scalar{0};
      for (const auto& tet : tets4) {
        overlapCalcTets4 += overlap_volume(spheres[idx], tet);
      }

      CHECK(overlapCalcTet ==
            Approx(overlapCalcTets4).epsilon(epsilon * spheres[idx].volume));
    }
  }

  TEST_CASE("#96") {
    const auto center = Vector{1.7553357e-06, 4.2232066e-06, 5.8329073e-07};
    const auto sphere = Sphere{center, 20e-9};

    const auto vertices = std::array<Vector, 4>{
        {{1.7503302395906002e-06, 4.2330364312997e-06, 5.961778422123901e-07},
         {1.7438173901207002e-06, 4.222375361573301e-06, 5.9263766042144e-07},
         {1.7394539738699001e-06, 4.2382759184772e-06, 6.009593818316999e-07},
         {1.7544257028301e-06, 4.2350646020068004e-06, 5.840237397166e-07}}};

    const auto tet = Tetrahedron{vertices};

    CHECK(overlap_volume(sphere, tet) >= 0.0);
  }

  TEST_CASE("#104-inside") {
    const auto center = Vector{5.009999999999999e-07, 5.2e-07, 5e-7};
    const auto sphere = Sphere{center, 20e-9};

    const auto vertices = std::array<Vector, 4>{{{5e-7, 1e-6, 5e-7},
                                                 {1e-6, 5e-7, 5e-7},
                                                 {0, 5e-7, 5e-7},
                                                 {5e-7, 5e-7, 0}}};

    const auto tet = Tetrahedron{vertices};

    CHECK(overlap_volume(sphere, tet) == Approx(0.5 * sphere.volume));
  }

  TEST_CASE("#104-outside") {
    const auto center = Vector{5.009999999999999e-07, 5.2e-07, 5e-7};
    const auto sphere = Sphere{center, 20e-9};

    const auto vertices = std::array<Vector, 4>{{{0, 5e-7, 5e-7},
                                                 {5e-7, 0, 5e-7},
                                                 {1e-6, 5e-7, 5e-7},
                                                 {5e-7, 5e-7, 1e-6}}};

    const auto tet = Tetrahedron{vertices};

    CHECK(overlap_volume(sphere, tet) == Approx(0.5 * sphere.volume));
  }

  TEST_CASE("#307") {
    const auto tet = Tetrahedron{{{
        {4.9999999999998473e-07, 5.0000000000001501e-07,
         5.0000000000000061e-07},
        {3.762352229587078e-07, 4.6575272708335989e-07, 4.9274945811760672e-07},
        {3.5617405039877789e-07, 5.8076981750473423e-07,
         5.7295111995695589e-07},
        {4.3154771546067199e-07, 5.4586604990398164e-07,
         4.3899316417282503e-07},
    }}};

    // vertex 0 is on the surface of the sphere with the center at index 1
    const auto spheres = std::array<Sphere, 3>{{
        {{4.7999999999999985e-07, 5e-07, 5e-07}, 20e-9},
        {{4.7999999999999996e-07, 5e-07, 5e-07}, 20e-9},
        {{4.8000000000000006e-07, 5e-07, 5e-07}, 20e-9},
    }};

    for (const auto& sphere : spheres) {
      INFO("sphere.center: ", sphere.center.transpose());
      validate_tet_decomposition(sphere, tet, 1e-12);

      CHECK(overlap_volume(sphere, tet) ==
            Approx(overlap_volume(spheres[1], tet))
                .epsilon(1e-12)
                .scale(sphere.volume));
      CHECK(overlap_area(sphere, tet)[0] ==
            Approx(overlap_area(spheres[1], tet)[0])
                .epsilon(1e-12)
                .scale(sphere.surface_area()));
    }
  }

  TEST_CASE("VertexOnSurfaceCenterOnVertex") {
    const auto sphere = Sphere{regular_tet.vertices[0], 0.99999999999999989};

    CHECK(overlap_volume(sphere, regular_tet) ==
          Approx(regular_tet.volume).epsilon(1e-12));

    const auto areas = overlap_area(sphere, regular_tet);
    CHECK(areas[0] == Approx(0).scale(sphere.surface_area()).epsilon(1e-12));
    for (auto face_idx = 0U; face_idx < regular_tet.faces.size(); ++face_idx) {
      CHECK(areas[face_idx + 1] ==
            Approx(regular_tet.faces[face_idx].area).epsilon(1e-12));
    }
  }

  TEST_CASE("VertexOnSurfaceCenterOnFace") {
    const auto sphere = Sphere{
        {0.096225044864937617, -0.16666666666666666, 0.27216552697590862},
        0.57735026918962573};

    validate_tet_decomposition(sphere, regular_tet, 1e-12);
    CHECK(overlap_area(sphere, regular_tet)[2] ==
          Approx(regular_tet.faces[1].area).epsilon(1e-12));
  }

  TEST_CASE("VertexOnSurfaceSmallSphere") {
    const auto tet = Tetrahedron{{{
        {-0.36607801822621955, 0.93004689481496494, 0.68673646091298002},
        {-0.21253981829385815, -0.95092688892903021, -0.38340073813789011},
        {-0.27363402213752608, -0.6787453352226761, 0.78296677951591076},
        {-0.42963155551510734, -0.64522582217900259, -0.43370548414351551},
    }}};

    const auto sphere = Sphere{
        {-0.32108568690448275, -0.79807635555401646, -0.40855311114070281},
        0.18915108514923462};

    validate_tet_decomposition(sphere, tet, 1e-12);
  }

  TEST_CASE("VertexOnSurfaceCenterOnEdge") {
    const auto tet = Tetrahedron{{{
        {0.26487616542771519, 0.14805803908080795, -0.64374502025066194},
        {0.93096197902468747, -0.45810117120799976, -0.85125406803096737},
        {0.77717411634461975, -0.10810445837424698, -0.79487307797958118},
        {-0.67483556538466805, 0.82037247010307923, -0.08969847513357021},
    }}};

    const auto spheres = std::array<Sphere, 2>{{
        {{0.85406804768465361, -0.28310281479112337, -0.82306357300527422},
         0.19321440276368521},
        {{0.52102514088616747, 0.019976790353280482, -0.7193090491151215},
         0.29618748515466758},
    }};

    for (const auto& sphere : spheres) {
      INFO("sphere.center: ", sphere.center.transpose());
      validate_tet_decomposition(sphere, tet, 1e-12);
    }
  }

  TEST_CASE("VertexCloseToSurface") {
    const auto tet = Tetrahedron{{{
        {-0.89351384537914735, 0.94573906959777787, 0.88517678034711866},
        {0.17365843930896108, 0.75388373111161444, 0.11841756395446268},
        {0.080957066198473537, -0.77207389725948994, -0.19169150445026117},
        {0.66929619353350001, 0.84686037450635543, -0.7323147910130714},
    }}};

    const auto sphere = Sphere{
        {-0.40627838959033691, 0.086832586169143966, 0.34674263794842874},
        0.91291636796433429};

    validate_tet_decomposition(sphere, tet, 1e-12);

    // reference values computed with 50 significant digits
    const auto face_areas = std::array<Scalar, 4>{
        0.97416195763372789733,
        0.14796401867936885791,
        0.25243407064822891834,
        1.2640472493908322434,
    };

    const auto areas = overlap_area(sphere, tet);
    for (auto idx = 0U; idx < face_areas.size(); ++idx) {
      CHECK(areas[idx + 1] == Approx(face_areas[idx]).epsilon(1e-12));
    }
  }

  // one vertex is inside of the sphere by slightly more than the tolerance
  TEST_CASE("VertexJustInsideSurface") {
    const auto cases = std::array<std::pair<Sphere, Tetrahedron>, 3>{{
        {{{-0.19156166178240075, -0.1734212023649242, 0.090621023967379852},
          0.84730014788180807},
         {{{
             {-0.21379035309395023, 0.10725295237489507, 0.66289833163553213},
             {0.49580381182924049, 0.043149625299023109, 0.53620302864449143},
             {-0.85669844408249252, -0.67066618476869078, -0.92723828837788402},
             {0.90191071698603276, 0.27230505949925843, 0.97595872185799903},
         }}}},
        {{{0.46634856255219342, 0.30387465531361979, 0.49907458471330607},
          0.83054645367002744},
         {{{
             {0.77828968060325243, 0.0697173506152311, 0.89374726010675554},
             {0.89122402593811967, 0.91849407231129754, 0.057954970474449086},
             {-0.27046801888479188, -0.076587456985669267, 0.54552152355871364},
             {-0.92983316731360399, -0.18173215915459995, 0.61202862239627231},
         }}}},
        {{{-0.77731785793448838, -0.9498261176579601, 0.046102157378344888},
          1.6721953834367811},
         {{{
             {-0.060399040517938651, 0.42931958406905046, 0.66272355096531665},
             {-0.051936577560133257, 0.77986635738560195, 0.82074409528151282},
             {0.53534682550388268, -0.33660149099075021, 0.38039637437973517},
             {-0.67678341159410849, 0.6052254685579419, 0.16060315753465715},
         }}}},
    }};

    for (const auto& test_case : cases) {
      INFO("sphere.center: ", test_case.first.center.transpose());
      validate_tet_decomposition(test_case.first, test_case.second, 1e-12);
    }
  }

  TEST_CASE("VertexOnSurfaceShifted") {
    const auto tet = Tetrahedron{{{
        {100.51031106590908, 100.27806278770939, 100.50429040149605},
        {99.27254536726487, 100.80653793285676, 99.18813662352568},
        {100.14914060821653, 99.74577539891237, 99.54774820347434},
        {99.78054176282859, 99.02476554226403, 100.04741117794867},
    }}};

    const auto sphere =
        Sphere{{100.3297258370628, 100.01191909331088, 100.0260193024852},
               0.5763564306005452};

    validate_tet_decomposition(sphere, tet, 1e-10);
  }

  // the overlap is an octant of the sphere centered on the first vertex
  TEST_CASE("LongEdgeCenterOnVertex") {
    const auto sphere = Sphere{};
    const auto tets = std::array<Tetrahedron, 4>{{
        {{{{0, 0, 0}, {134217728, 0, 0}, {0, 2, 0}, {0, 0, 2}}}},
        {{{{134217728, 0, 0}, {0, 0, 0}, {0, 0, 2}, {0, 2, 0}}}},
        {{{{0, 0, 0},
           {32929.277996907105, -76834.98199278324, 54882.12999484518},
           {1.8382900600361158, 0.7878385971583354, 0.0},
           {-0.4323826030420022, 1.0088927404313386, 1.6718793984290754}}}},
        {{{{32929.277996907105, -76834.98199278324, 54882.12999484518},
           {0, 0, 0},
           {-0.4323826030420022, 1.0088927404313386, 1.6718793984290754},
           {1.8382900600361158, 0.7878385971583354, 0.0}}}},
    }};

    for (const auto& tet : tets) {
      INFO("tet.vertices[0]: ", tet.vertices[0].transpose());
      INFO("tet.vertices[1]: ", tet.vertices[1].transpose());

      auto volume = Scalar{0};
      auto areas = std::array<Scalar, 6>{};
      REQUIRE_NOTHROW(volume = overlap_volume(sphere, tet));
      REQUIRE_NOTHROW(areas = overlap_area(sphere, tet));

      CHECK(volume == Approx(sphere.volume / 8).epsilon(1e-6));
      CHECK(areas[0] == Approx(sphere.surface_area() / 8).epsilon(1e-6));
      CHECK(areas.back() == Approx(0.75 * detail::pi).epsilon(1e-6));
    }
  }
}
