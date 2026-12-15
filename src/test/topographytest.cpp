#include"test_pch.hpp"
#include"../RasterAlgos.hpp"

#include<array>
#include<cmath>
#include<numbers>
#include<optional>

namespace lapis {
    namespace {
        constexpr double pi = std::numbers::pi_v<double>;
        constexpr double tol = 1e-9;

        // Sample a known continuous surface, using x=east and y=north.
        // The origin is at the central cell, including on rectangular grids.
        template<class F>
        Raster<coord_t> surface(F z, double dx = 1., double dy = 1.,
            rowcol_t rows = 3, rowcol_t cols = 3) {
            Raster<coord_t> r{ Alignment(Extent(0, cols * dx, 0, rows * dy), rows, cols) };
            for (rowcol_t row = 0; row < rows; ++row) {
                for (rowcol_t col = 0; col < cols; ++col) {
                    auto v = r.atRCUnsafe(row, col);
                    v.value() = z((col - (cols - 1) / 2.) * dx,
                        ((rows - 1) / 2. - row) * dy);
                    v.has_value() = true;
                }
            }
            return r;
        }

        void expectValue(std::optional<double> actual, double expected, double tolerance = tol) {
            ASSERT_TRUE(actual.has_value());
            EXPECT_NEAR(actual.value(), expected, tolerance);
        }

        using TerrainFunc = ViewFunc<double, coord_t>;
        struct NamedMetric {
            const char* name;
            TerrainFunc function;
            bool cardinalOnly = false;
        };

        const std::array<NamedMetric, 9> threeByThreeMetrics{{
            { "slope radians", viewSlopeRadians<double, coord_t>(LinearUnitConverter{}) },
            { "slope degrees", viewSlopeDegrees<double, coord_t>(LinearUnitConverter{}) },
            { "aspect radians", viewAspectRadians<double, coord_t> },
            { "aspect degrees", viewAspectDegrees<double, coord_t> },
            { "curvature", viewCurvature<double, coord_t>(LinearUnitConverter{}), true },
            { "profile curvature", viewProfileCurvature<double, coord_t>(LinearUnitConverter{}) },
            { "plan curvature", viewPlanCurvature<double, coord_t>(LinearUnitConverter{}) },
            { "TRI", viewTRI<double, coord_t> },
            { "SRI", viewSRI<double, coord_t>(LinearUnitConverter{}) }
        }};
    }

    TEST(TopographyTest, flatTerrain) {
        auto r = surface([](double, double) { return 37.; });
        const CropView<coord_t> v{ &r, r, SnapType::near };
        expectValue(viewSlopeRadians<double, coord_t>(LinearUnitConverter{})(v), 0.);
        expectValue(viewSlopeDegrees<double, coord_t>(LinearUnitConverter{})(v), 0.);
        EXPECT_FALSE(viewAspectRadians<double>(v).has_value());
        EXPECT_FALSE(viewAspectDegrees<double>(v).has_value());
        expectValue(viewCurvature<double, coord_t>(LinearUnitConverter{})(v), 0.);
        EXPECT_FALSE((viewProfileCurvature<double, coord_t>(LinearUnitConverter{})(v).has_value()));
        EXPECT_FALSE((viewPlanCurvature<double, coord_t>(LinearUnitConverter{})(v).has_value()));
        expectValue(viewTRI<double>(v), 0.);
    }

    TEST(TopographyTest, slopeAndAspectDirections) {
        // Each plane rises away from the named compass direction. A slope
        // rising one vertical unit per horizontal unit has a 45 degree tilt.
        struct Direction { double east; double north; double aspect; };
        const std::array<Direction, 8> directions{{
            { 0, -1, 0 }, { -1, -1, 45 }, { -1, 0, 90 }, { -1, 1, 135 },
            { 0, 1, 180 }, { 1, 1, 225 }, { 1, 0, 270 }, { 1, -1, 315 }
        }};
        for (const auto& d : directions) {
            SCOPED_TRACE(d.aspect);
            // Unit-length horizontal gradient, even in diagonal directions.
            const double length = std::hypot(d.east, d.north);
            for (double dx : { 1., 2. }) {
                SCOPED_TRACE(dx);
                auto r = surface([&](double x, double y) {
                    return 100. + (d.east * x + d.north * y) / length;
                }, dx, 3.);
                const CropView<coord_t> v{ &r, r, SnapType::near };
                expectValue(viewSlopeRadians<double, coord_t>(LinearUnitConverter{})(v), pi / 4.);
                expectValue(viewSlopeDegrees<double, coord_t>(LinearUnitConverter{})(v), 45.);
                expectValue(viewAspectRadians<double>(v), d.aspect * pi / 180.);
                expectValue(viewAspectDegrees<double>(v), d.aspect);
            }
        }
    }

    TEST(TopographyTest, slopeComponentsAndMagnitude) {
        // A 3-4-5 gradient: elevation increases east and decreases north.
        auto r = surface([](double x, double y) { return 3. * x - 4. * y; }, 2., 3.);
        const CropView<coord_t> v{ &r, r, SnapType::near };
        auto comp = getSlopeComponents<double>(v, LinearUnitConverter{});
        expectValue(comp.ewSlope, -3.);
        expectValue(comp.nsSlope, 4.);
        expectValue(viewSlopeRadians<double, coord_t>(LinearUnitConverter{})(v), std::atan(5.));
    }

    TEST(TopographyTest, curvatureOfTiltedPlane) {
        auto r = surface([](double x, double y) { return 200. + 2. * x + 3. * y; }, 2., 3.);
        const CropView<coord_t> v{ &r, r, SnapType::near };
        expectValue(viewCurvature<double, coord_t>(LinearUnitConverter{})(v), 0.);
        expectValue(viewProfileCurvature<double, coord_t>(LinearUnitConverter{})(v), 0.);
        expectValue(viewPlanCurvature<double, coord_t>(LinearUnitConverter{})(v), 0.);
    }

    TEST(TopographyTest, curvatureOfBowlAndHill) {
        // z = +/- (x^2 + y^2). The Laplacian is +/-4, and the legacy
        // GIS convention is -100 times that value. The center is stationary.
        for (double sign : { -1., 1. }) {
            SCOPED_TRACE(sign);
            auto r = surface([&](double x, double y) { return 50. + sign * (x*x + y*y); }, 2., 3.);
            const CropView<coord_t> v{ &r, r, SnapType::near };
            expectValue(viewCurvature<double, coord_t>(LinearUnitConverter{})(v), -400. * sign);
            EXPECT_FALSE((viewProfileCurvature<double, coord_t>(LinearUnitConverter{})(v).has_value()));
            EXPECT_FALSE((viewPlanCurvature<double, coord_t>(LinearUnitConverter{})(v).has_value()));
        }
    }

    TEST(TopographyTest, directionalCurvature) {
        // The surface bends only along x. Adding an x tilt makes the
        // direction of steepest slope parallel to the bending; adding a y
        // tilt instead makes the contour direction parallel to the bending.
        auto along = surface([](double x, double) { return x*x + 3.*x; }, 2., 3.);
        auto across = surface([](double x, double y) { return x*x + 3.*y; }, 2., 3.);
        const CropView<coord_t> a{ &along, along, SnapType::near };
        const CropView<coord_t> b{ &across, across, SnapType::near };
        expectValue(viewCurvature<double, coord_t>(LinearUnitConverter{})(a), -200.);
        expectValue(viewProfileCurvature<double, coord_t>(LinearUnitConverter{})(a), -200.);
        expectValue(viewPlanCurvature<double, coord_t>(LinearUnitConverter{})(a), 0.);
        expectValue(viewCurvature<double, coord_t>(LinearUnitConverter{})(b), -200.);
        expectValue(viewProfileCurvature<double, coord_t>(LinearUnitConverter{})(b), 0.);
        expectValue(viewPlanCurvature<double, coord_t>(LinearUnitConverter{})(b), 200.);
    }

    TEST(TopographyTest, mixedCurvature) {
        // z = xy + x + y. Along the NE-SW diagonal the second derivative
        // is +1; along the perpendicular diagonal it is -1. The two cancel
        // in the Laplacian. This exercises the cross derivative/sign.
        auto r = surface([](double x, double y) { return x*y + x + y; }, 2., 3.);
        const CropView<coord_t> v{ &r, r, SnapType::near };
        expectValue(viewCurvature<double, coord_t>(LinearUnitConverter{})(v), 0.);
        expectValue(viewProfileCurvature<double, coord_t>(LinearUnitConverter{})(v), -100.);
        expectValue(viewPlanCurvature<double, coord_t>(LinearUnitConverter{})(v), -100.);
    }

    TEST(TopographyTest, terrainRuggedness) {
        // A central spike (or pit) differing by 3 from each of 8 neighbors.
        // Then a single neighbor differing by 3, with all others level.
        auto r = surface([](double, double) { return 20.; });
        const CropView<coord_t> v{ &r, r, SnapType::near };
        r[4].value() = 23.;
        expectValue(viewTRI<double>(v), 3. * std::sqrt(8.));
        r[4].value() = 17.;
        expectValue(viewTRI<double>(v), 3. * std::sqrt(8.));
        r[4].value() = 20.;
        r[0].value() = 17.;
        expectValue(viewTRI<double>(v), 3.);
    }

    TEST(TopographyTest, missingInput) {
        auto r = surface([](double x, double y) { return x*x + 3.*x + y; });
        // Give SRI a real CRS, even though this test only exercises nodata.
        r.defineCRS(CoordRef("EPSG:3857"));
        const CropView<coord_t> v{ &r, r, SnapType::near };
        for (cell_t missing = 0; missing < r.ncell(); ++missing) {
            SCOPED_TRACE(missing);
            r[missing].has_value() = false;
            for (const auto& metric : threeByThreeMetrics) {
                SCOPED_TRACE(metric.name);
                // The ordinary curvature needs only the center and four
                // cardinal neighbors. Preserve this aspect of xtl semantics.
                if (metric.cardinalOnly &&
                    (missing == 0 || missing == 2 || missing == 6 || missing == 8)) {
                    expectValue(metric.function(v), -200.);
                } else {
                    EXPECT_FALSE(metric.function(v).has_value());
                }
            }
            r[missing].has_value() = true;
        }
    }

    TEST(TopographyTest, incorrectWindowSize) {
        // A rectangular window with nine cells must be rejected as well.
        for (const auto& shape : std::array<std::array<rowcol_t, 2>, 4>{{
            { 2, 3 }, { 3, 2 }, { 1, 9 }, { 5, 5 }
        }}) {
            auto r = surface([](double x, double y) { return x + y; }, 1., 1., shape[0], shape[1]);
            r.defineCRS(CoordRef("EPSG:3857"));
            const CropView<coord_t> v{ &r, r, SnapType::near };
            for (const auto& metric : threeByThreeMetrics) {
                SCOPED_TRACE(metric.name);
                EXPECT_FALSE(metric.function(v).has_value());
            }
        }
    }

    TEST(TopographyTest, focalSlopeAndNoData) {
        // Exercise the public focal wrapper as well as the view function.
        auto r = surface([](double x, double) { return x / 0.3048; }, 1., 1., 7, 7);
        r.atRCUnsafe(3, 3).has_value() = false;
        auto f = viewSlopeDegrees<double, coord_t>(
            LinearUnitConverter{linearUnitPresets::internationalFoot, linearUnitPresets::meter});
        auto out = focal(r, 3, f);
        EXPECT_TRUE(out.isSameAlignment(r));
        for (rowcol_t row = 0; row < out.nrow(); ++row) {
            for (rowcol_t col = 0; col < out.ncol(); ++col) {
                SCOPED_TRACE(::testing::Message() << row << ',' << col);
                auto v = out.atRCUnsafe(row, col);
                if (row == 0 || col == 0 || row == 6 || col == 6 ||
                    (row >= 2 && row <= 4 && col >= 2 && col <= 4)) {
                    EXPECT_FALSE(v.has_value());
                } else {
                    ASSERT_TRUE(v.has_value());
                    EXPECT_NEAR(v.value(), 45., tol);
                }
            }
        }
    }

    TEST(TopographyTest, solarRadiationIndex) {
        // EPSG:3857 northing of latitude 45 degrees, to within a millimeter.
        // At the equinox the noon sun is due south, 45 degrees above horizon.
        // A south-facing 45-degree slope faces it directly (index 2), a
        // north-facing slope is perpendicular to it (index 1).
        constexpr double northing = 5621521.486192066;
        Raster<coord_t> r{ Alignment(Extent(-1.5, 1.5, northing - 1.5,
            northing + 1.5, CoordRef("EPSG:3857")), 3, 3) };
        const CropView<coord_t> v{ &r, r, SnapType::near };
        for (double sign : { 1., -1. }) {
            for (rowcol_t row = 0; row < 3; ++row) {
                for (rowcol_t col = 0; col < 3; ++col) {
                    auto cell = r.atRCUnsafe(row, col);
                    cell.value() = sign * (1. - row);
                    cell.has_value() = true;
                }
            }
            expectValue(viewSRI<double, coord_t>(LinearUnitConverter{})(v), sign > 0 ? 2. : 1., 1e-6);
        }
        // Current policy: aspect is undefined on a flat surface, so SRI is too.
        for (cell_t i = 0; i < r.ncell(); ++i) r[i].value() = 0.;
        EXPECT_FALSE((viewSRI<double, coord_t>(LinearUnitConverter{})(v).has_value()));
    }

    TEST(TopographyTest, rumpleOfPlane) {
        // True surface area / projected area is 1 on a flat surface, and
        // sqrt(2) on a 45-degree plane, independent of square-cell resolution.
        // Exercise the corrected area ratio at several resolutions.
        for (double res : { 1., 2., 0.5 }) {
            SCOPED_TRACE(res);
            auto flat = surface([](double, double) { return 40.; }, res, res);
            auto tilted = surface([](double x, double) { return 40. + x; }, res, res);
            const CropView<coord_t> a{ &flat, flat, SnapType::near };
            const CropView<coord_t> b{ &tilted, tilted, SnapType::near };
            expectValue(viewRumple<double, coord_t>(LinearUnitConverter{})(a), 1.);
            expectValue(viewRumple<double, coord_t>(LinearUnitConverter{})(b), std::sqrt(2.));
        }
    }

    TEST(TopographyTest, rumpleMissingInput) {
        auto r = surface([](double, double) { return 5.; }, 1., 1., 2, 2);
        const CropView<coord_t> v{ &r, r, SnapType::near };
        for (cell_t i = 0; i < r.ncell(); ++i) r[i].has_value() = false;
        EXPECT_FALSE((viewRumple<double, coord_t>(LinearUnitConverter{})(v).has_value()));
        r[0].has_value() = true;
        r[3].has_value() = true; // diagonally adjacent: no triangle base
        EXPECT_FALSE((viewRumple<double, coord_t>(LinearUnitConverter{})(v).has_value()));
        r[1].has_value() = true; // at least one valid adjacent pair
        EXPECT_TRUE((viewRumple<double, coord_t>(LinearUnitConverter{})(v).has_value()));
    }

    TEST(TopographyTest, topographicPositionRing) {
        auto r = surface([](double, double) { return 10.; }, 1., 1., 5, 5);
        const Extent center(2, 3, 2, 3);
        // radius 2: the ring contains 12 cells, excludes immediate neighbors
        // and the far corners. A single ring cell is 12 units above the rest.
        r.atRCUnsafe(0, 2).value() = 22.;
        r.atRCUnsafe(0, 0).value() = 1000.; // outside ring
        r.atRCUnsafe(2, 1).value() = 1000.; // inside ring
        auto out = topoPosIndex(r, 2., center);
        ASSERT_EQ(out.ncell(), 1);
        EXPECT_TRUE(out.isSameAlignment(Alignment(center, 1, 1)));
        ASSERT_TRUE(out[0].has_value());
        EXPECT_NEAR(out[0].value(), -1., 1e-6);
        r.atRCUnsafe(2, 2).value() = 16.;
        out = topoPosIndex(r, 2., center);
        ASSERT_TRUE(out[0].has_value());
        EXPECT_NEAR(out[0].value(), 5., 1e-6);
        r.atRCUnsafe(0, 2).has_value() = false;
        out = topoPosIndex(r, 2., center);
        ASSERT_TRUE(out[0].has_value());
        EXPECT_NEAR(out[0].value(), 6., 1e-6);
        for (cell_t i = 0; i < r.ncell(); ++i) r[i].has_value() = false;
        r[12].has_value() = true;
        out = topoPosIndex(r, 2., center);
        EXPECT_FALSE(out[0].has_value());
        r[12].has_value() = false;
        r[2].has_value() = true;
        out = topoPosIndex(r, 2., center);
        EXPECT_FALSE(out[0].has_value());
    }

    TEST(TopographyTest, hillshadeLighting) {
        auto flat = surface([](double, double) { return 10.; });
        auto shade = hillshadeVisualization(flat, 270., 30., LinearUnitConverter{});
        ASSERT_TRUE(shade[4].has_value());
        EXPECT_NEAR(shade[4].value(), 127.5, 1e-4);
        // A 45-degree west-facing plane: direct illumination from the west,
        // grazing from the east, negative illumination clamped to zero.
        auto r = surface([](double x, double) { return x; }, 2., 3.);
        shade = hillshadeVisualization(r, 270., 45., LinearUnitConverter{});
        ASSERT_TRUE(shade[4].has_value());
        EXPECT_NEAR(shade[4].value(), 255., 1e-4);
        shade = hillshadeVisualization(r, 90., 45., LinearUnitConverter{});
        ASSERT_TRUE(shade[4].has_value());
        EXPECT_NEAR(shade[4].value(), 0., 1e-4);
        shade = hillshadeVisualization(r, 90., 30., LinearUnitConverter{});
        ASSERT_TRUE(shade[4].has_value());
        EXPECT_NEAR(shade[4].value(), 0., 1e-4);
        // North/south orientation, independently of the east/west case.
        auto north = surface([](double, double y) { return -y; }, 2., 3.);
        shade = hillshadeVisualization(north, 0., 45., LinearUnitConverter{});
        ASSERT_TRUE(shade[4].has_value());
        EXPECT_NEAR(shade[4].value(), 255., 1e-4);
    }

    TEST(TopographyTest, hillshadeMissingInputAndBorders) {
        auto r = surface([](double x, double y) { return x + y; });
        auto shade = hillshadeVisualization(r, 270., 45., LinearUnitConverter{});
        EXPECT_TRUE(shade.isSameAlignment(r));
        for (cell_t i = 0; i < shade.ncell(); ++i) {
            EXPECT_EQ(bool(shade[i].has_value()), i == 4);
        }
        for (cell_t i = 0; i < r.ncell(); ++i) {
            SCOPED_TRACE(i);
            r[i].has_value() = false;
            shade = hillshadeVisualization(r, 270., 45., LinearUnitConverter{});
            // The four diagonals are not part of its central-difference stencil.
            EXPECT_EQ(bool(shade[4].has_value()), i == 0 || i == 2 || i == 6 || i == 8);
            r[i].has_value() = true;
        }
    }

    TEST(TopographyTest, slopeAndRumpleMixedUnits) {
        using namespace linearUnitPresets;
        struct Units {
            LinearUnit xy, z;
            double xyMeters, zMeters;
        };
        // Include both conversion directions and the two distinct foot units.
        const std::array<Units, 4> cases{{
            {meter, internationalFoot, 1., 0.3048},
            {internationalFoot, meter, 0.3048, 1.},
            {usSurveyFoot, meter, 1200./3937., 1.},
            {meter, centimeter, 1., 0.01}
        }};
        for (const auto& c : cases) {
            SCOPED_TRACE(c.xy.name() + " / " + c.z.name());
            const LinearUnitConverter zToXY(c.z, c.xy);
            // A physical plane with gradient (3,-4), represented in the
            // chosen coordinate and value units. Rectangular physical cells.
            auto r = surface([&](double x, double y) {
                return (100. + (3.*x - 4.*y)*c.xyMeters) / c.zMeters;
            }, 2./c.xyMeters, 3./c.xyMeters);
            const CropView<coord_t> v{&r, r, SnapType::near};
            const auto comp = getSlopeComponents<double>(v, zToXY);
            expectValue(comp.ewSlope, -3.);
            expectValue(comp.nsSlope, 4.);
            expectValue(viewSlopeRadians<double, coord_t>(zToXY)(v), std::atan(5.));
            expectValue(viewSlopeDegrees<double, coord_t>(zToXY)(v), std::atan(5.)*180./pi);
            expectValue(viewAspectDegrees<double>(v), 360. - std::atan(3./4.)*180./pi);
            expectValue(viewRumple<double, coord_t>(zToXY)(v), std::sqrt(26.));
            // Explicit identity on a nonmatching representation is deliberately
            // different: the converter, not CRS metadata, controls the result.
            expectValue(viewSlopeRadians<double, coord_t>(LinearUnitConverter{})(v),
                std::atan(5.*c.xyMeters/c.zMeters));
        }
    }

    TEST(TopographyTest, curvatureMixedUnits) {
        using namespace linearUnitPresets;
        for (bool xyFeet : {false, true}) {
            const double xyMeters = xyFeet ? 0.3048 : 1.;
            const double zMeters = xyFeet ? 1. : 0.3048;
            const LinearUnitConverter zToXY(xyFeet ? meter : internationalFoot,
                xyFeet ? internationalFoot : meter);
            SCOPED_TRACE(xyFeet);
            // A physical surface z = x^2 + 3y in metres. The cross-slope
            // derivative is 2 per metre; per foot it is 2 * 0.3048.
            auto r = surface([&](double x, double y) {
                x *= xyMeters; y *= xyMeters;
                return (x*x + 3.*y) / zMeters;
            }, 2./xyMeters, 3./xyMeters);
            const CropView<coord_t> v{&r, r, SnapType::near};
            expectValue(viewCurvature<double, coord_t>(zToXY)(v), -200.*xyMeters);
            expectValue(viewProfileCurvature<double, coord_t>(zToXY)(v), 0.);
            expectValue(viewPlanCurvature<double, coord_t>(zToXY)(v), 200.*xyMeters);
            // Tilted saddle exercises the mixed derivative after conversion.
            auto saddle = surface([&](double x, double y) {
                x *= xyMeters; y *= xyMeters;
                return (x*y + x + y) / zMeters;
            }, 2./xyMeters, 3./xyMeters);
            const CropView<coord_t> w{&saddle, saddle, SnapType::near};
            expectValue(viewCurvature<double, coord_t>(zToXY)(w), 0.);
            expectValue(viewProfileCurvature<double, coord_t>(zToXY)(w), -100.*xyMeters);
            expectValue(viewPlanCurvature<double, coord_t>(zToXY)(w), -100.*xyMeters);
            saddle[0].has_value() = false;
            expectValue(viewCurvature<double, coord_t>(zToXY)(w), 0.);
            EXPECT_FALSE((viewProfileCurvature<double, coord_t>(zToXY)(w).has_value()));
            EXPECT_FALSE((viewPlanCurvature<double, coord_t>(zToXY)(w).has_value()));
        }
    }

    TEST(TopographyTest, factoryLifetimeAndExplicitUnits) {
        using namespace linearUnitPresets;
        // The converter is a local object destroyed before the returned
        // callable is used. Its factor must be captured by value.
        auto slope = [] {
            LinearUnitConverter zToXY(internationalFoot, meter);
            return viewSlopeDegrees<double, coord_t>(zToXY);
        }();
        auto r = surface([](double x, double) { return x / 0.3048; });
        // EPSG:3857 is in metres and does not describe the value units.
        r.defineCRS(CoordRef("EPSG:3857"));
        const CropView<coord_t> v{&r, r, SnapType::near};
        expectValue(slope(v), 45.);
        auto rumple = viewRumple<double, coord_t>(LinearUnitConverter{internationalFoot, meter});
        expectValue(rumple(v), std::sqrt(2.));
        r[0].has_value() = false;
        EXPECT_FALSE(slope(v).has_value());
    }

    TEST(TopographyTest, sriAndHillshadeMixedUnits) {
        using namespace linearUnitPresets;
        const LinearUnitConverter zToXY(internationalFoot, meter);
        constexpr double northing = 5621521.486192066;
        Raster<coord_t> r{Alignment(Extent(-1.5, 1.5, northing-1.5,
            northing+1.5, CoordRef("EPSG:3857")), 3, 3)};
        const CropView<coord_t> v{&r, r, SnapType::near};
        for (double sign : {1., -1.}) {
            for (rowcol_t row = 0; row < 3; ++row) {
                for (rowcol_t col = 0; col < 3; ++col) {
                    auto cell = r.atRCUnsafe(row, col);
                    cell.value() = sign * (1.-row) / 0.3048;
                    cell.has_value() = true;
                }
            }
            expectValue(viewSRI<double, coord_t>(zToXY)(v), sign > 0 ? 2. : 1., 1e-6);
            auto shade = hillshadeVisualization(r, sign > 0 ? 180. : 0., 45., zToXY);
            ASSERT_TRUE(shade[4].has_value());
            EXPECT_NEAR(shade[4].value(), 255., 1e-4);
        }
        r[4].has_value() = false;
        EXPECT_FALSE((viewSRI<double, coord_t>(zToXY)(v).has_value()));
        auto shade = hillshadeVisualization(r, 0., 45., zToXY);
        EXPECT_FALSE(shade[4].has_value());
    }

    TEST(TopographyTest, rumpleNonplanarSurface) {
        using namespace linearUnitPresets;
        // A 2x2 saddle, z=xy, with x,y = +/-1. The interpolated centre
        // is zero. Each triangular facet has a unit gradient parallel
        // to its base and zero perpendicular gradient, so ratio sqrt(2).
        auto r = surface([](double x, double y) { return x*y / 0.3048; }, 2., 2., 2, 2);
        const CropView<coord_t> v{&r, r, SnapType::near};
        auto rumple = viewRumple<double, coord_t>(LinearUnitConverter{internationalFoot, meter});
        expectValue(rumple(v), std::sqrt(2.));
        // The opposite diagonal orientation must give the same result.
        for (cell_t cell = 0; cell < r.ncell(); ++cell) r[cell].value() *= -1.;
        expectValue(rumple(v), std::sqrt(2.));
    }
}
