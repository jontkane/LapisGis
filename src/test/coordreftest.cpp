#include"test_pch.hpp"
#include"..\CoordRef.hpp"

namespace lapis {
	TEST(CoordRefTest, constructor) {
		std::string testfilefolder = std::string(LAPISGISTESTFILES);
		std::vector<std::string> sources = {
		""
		, "EPSG:2927"
		, "2927"
		, "+proj=utm +zone=11 +datum=NAD83 +units=m +no_defs +type=crs" //EPSG 26911
		, "+proj=utm +zone=11 +datum=NAD83 +units=m +no_defs" // EPSG 26911
		, testfilefolder + "testlaz10.laz" // EPSG 2927+Unknown
		, testfilefolder + "testlaz14.laz" // EPSG 6340+5703
		, testfilefolder + "testraster.img" // EPSG 26911
		, testfilefolder + "testvect.shp" // EPSG 6340
		, testfilefolder + "testvect.prj" // EPSG 6340
		};

		std::vector<std::string> expected = {
		"Unknown"
		, "2927"
		, "2927"
		, "26911"
		, "26911"
		, "Unknown+Unknown"
		, "6340+5703"
		, "26911"
		, "6340"
		, "6340"
		};

		for (int i = 0; i < sources.size(); ++i) {
			CoordRef crs{ sources[i] };
			EXPECT_EQ(crs.getEPSG(), expected[i]);
		}
	}

	TEST(CoordRefTest, xyUnits) {
		std::vector<CoordRef> source = {
			""
			, "2927"
			, "6340"
			, "2927+5703"
			, "4269"
		};
		std::vector<std::optional<LinearUnit>> expected = {
			linearUnitPresets::unknownLinear,
			linearUnitPresets::usSurveyFoot,
			linearUnitPresets::meter,
			linearUnitPresets::usSurveyFoot,
			std::optional<LinearUnit>()
		};

		for (int i = 0; i < source.size(); ++i) {
			CoordRef crs{ source[i] };
			std::optional<LinearUnit> xy = crs.getXYLinearUnits();
			EXPECT_EQ(expected[i].has_value(), xy.has_value());
			if (expected[i].has_value() && xy.has_value()) {
				EXPECT_TRUE(expected[i].value().isConsistent(xy.value()));
			}
		}
	}

	TEST(CoordRefTest, horizConsistent) {
		CoordRef against{ "6340+5703" };
		std::vector<CoordRef> source = {
			""
			, "6340"
			, "2927+5703"
			, "4269"
			, "6340+5702"
		};
		std::vector<bool> expected = {
			true
			, true
			, false
			, false
			, true
		};

		for (int i = 0; i < source.size(); ++i) {
			EXPECT_TRUE(against.isConsistentHoriz(source[i]) == expected[i]) << "Failed on test " + std::to_string(i);
			EXPECT_TRUE(source[i].isConsistentHoriz(against) == expected[i]) << "Failed on test " + std::to_string(i);
		}
	}

	TEST(CoordRefTest, isProjected) {
		CoordRef crs = "2927";
		EXPECT_TRUE(crs.isProjected());

		crs = "2927+5703";
		EXPECT_TRUE(crs.isProjected());

		crs = "4326";
		EXPECT_FALSE(crs.isProjected());

		crs = "4326+5703";
		EXPECT_FALSE(crs.isProjected());
	}

	TEST(CoordRefTest, wktRoundTrip) {
		using WktGetter = const std::string(CoordRef::*)() const;

		const std::vector<std::pair<std::string, WktGetter>> formats = {
			{ "Pretty", &CoordRef::getPrettyWKT },
			{ "Complete", &CoordRef::getCompleteWKT },
			{ "SingleLine", &CoordRef::getSingleLineWKT }
		};

		const std::vector<std::string> sources = {
			"2927",       // HARN, survey feet
			"32149",      // NAD83, meters
			"2927+6360"   // HARN, survey feet, NAVD88
		};

		for (const auto& source : sources) {
			CoordRef original{ source };
			ASSERT_FALSE(original.isEmpty());

			for (const auto& [name, getter] : formats) {
				CoordRef current = original;

				for (int i = 0; i < 5; ++i) {
					SCOPED_TRACE(
						source + " / " + name +
						" / iteration " + std::to_string(i)
					);

					std::string wkt = (current.*getter)();
					ASSERT_FALSE(wkt.empty());

					CoordRef next{ wkt };
					ASSERT_FALSE(next.isEmpty());

					EXPECT_TRUE(original.isSame(next))
						<< "Original:\n"
						<< original.getCompleteWKT()
						<< "\nSerialized:\n"
						<< wkt
						<< "\nReconstructed:\n"
						<< next.getCompleteWKT();

					current = next;
				}
			}
		}
	}

	TEST(CoordRefTest, outputCrsIniRoundTrip) {
		CoordRef original{ "2927" };
		CoordRef current = original;

		ASSERT_FALSE(original.isEmpty());

		for (int run = 0; run < 5; ++run) {
			SCOPED_TRACE("Run " + std::to_string(run));

			// AlignmentParameter::prepareForRun()
			CoordRef withZUnits = current;
			withZUnits.setZUnits(linearUnitPresets::meter);

			EXPECT_TRUE(current.isSame(withZUnits))
				<< "CRS changed during setZUnits()";

			// CRSInput::setCrs()
			std::string buffer = withZUnits.getPrettyWKT();

			// CRSInput::printToIni()
			CoordRef fromBuffer{ buffer };

			EXPECT_TRUE(original.isSame(fromBuffer))
				<< "CRS changed during GUI buffer round trip:\n"
				<< fromBuffer.getCompleteWKT();

			std::string iniWkt = fromBuffer.getSingleLineWKT();

			// Simulate loading the generated INI for another run
			CoordRef fromIni{ iniWkt };

			EXPECT_TRUE(original.isSame(fromIni))
				<< "CRS changed during INI round trip:\n"
				<< iniWkt;

			current = fromIni;
		}
	}

	TEST(CoordRefTest, nonstandardFalseEasting) {
		CoordRef standard{ "2927" };

		std::string wkt = standard.getCompleteWKT();

		// Modify the false easting without changing the CRS name.
		const std::string originalParameter =
			"PARAMETER[\"Easting at false origin\",1640416.667";

		const std::string modifiedParameter =
			"PARAMETER[\"Easting at false origin\",5381933.681649";

		size_t pos = wkt.find(originalParameter);
		ASSERT_NE(pos, std::string::npos) << wkt;

		wkt.replace(
			pos,
			originalParameter.size(),
			modifiedParameter
		);

		CoordRef modified{ wkt };

		ASSERT_FALSE(modified.isEmpty());

		ASSERT_FALSE(standard.isSame(modified))
			<< "Modified CRS incorrectly considered equivalent";

		CoordRef fromPretty{ modified.getPrettyWKT() };
		CoordRef fromComplete{ modified.getCompleteWKT() };
		CoordRef fromSingle{ modified.getSingleLineWKT() };

		EXPECT_TRUE(modified.isSame(fromPretty))
			<< fromPretty.getCompleteWKT();

		EXPECT_TRUE(modified.isSame(fromComplete))
			<< fromComplete.getCompleteWKT();

		EXPECT_TRUE(modified.isSame(fromSingle))
			<< fromSingle.getCompleteWKT();

		// Check whether EPSG identification silently changes
		// the actual projection.
		CoordRef cleaned = modified.getCleanEPSG();

		EXPECT_TRUE(modified.isSame(cleaned))
			<< "getCleanEPSG() changed the projection.\n"
			<< "Identified EPSG: " << modified.getEPSG()
			<< "\nBefore:\n" << modified.getCompleteWKT()
			<< "\nAfter:\n" << cleaned.getCompleteWKT();
	}
}