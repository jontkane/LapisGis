#pragma once
#ifndef lp_lasreader_h
#define lp_lasreader_h


#include"lasfilter.hpp"
#include"LasExtent.hpp"
#include"CoordVector.hpp"
#include"Raster.hpp"


namespace lapis {

	class LasFilter;

	//This is a struct designed for storing the important parts of a lidar point
	//to avoid storing stuff like GPS time for every single point once it ceases to be useful
    struct LasPoint {
        coord_t x = 0;
        coord_t y = 0;
        coord_t z = 0;

        uint16_t intensity = 0;
        int16_t rawScanAngle = 0;

        uint8_t returnNumber = 0;
        uint8_t numberOfReturns = 0;
        uint8_t classification = 0;
        uint8_t flags = 0;

        enum Flag : uint8_t {
            syntheticBit = 0b00000001,
            keypointBit = 0b00000010,
            withheldBit = 0b00000100,
            overlapBit = 0b00001000,
            scanDirectionBit = 0b00010000,
            edgeOfFlightlineBit = 0b00100000,
            extendedScanAngleBit = 0b01000000,
            reservedBit = 0b10000000
        };

        LasPoint() = default;

        LasPoint(
            coord_t x,
            coord_t y,
            coord_t z,
            uint16_t intensity,
            uint8_t returnNumber,
            uint8_t numberOfReturns = 0,
            uint8_t classification = 0,
            int16_t rawScanAngle = 0,
            uint8_t flags = 0
        )
            : x(x),
            y(y),
            z(z),
            intensity(intensity),
            rawScanAngle(rawScanAngle),
            returnNumber(returnNumber),
            numberOfReturns(numberOfReturns),
            classification(classification),
            flags(flags)
        {}

        bool synthetic() const noexcept {
            return flags & syntheticBit;
        }

        bool keypoint() const noexcept {
            return flags & keypointBit;
        }

        bool withheld() const noexcept {
            return flags & withheldBit;
        }

        bool overlap() const noexcept {
            return flags & overlapBit;
        }

        bool scanDirectionFlag() const noexcept {
            return flags & scanDirectionBit;
        }

        bool edgeOfFlightline() const noexcept {
            return flags & edgeOfFlightlineBit;
        }

        bool usesExtendedScanAngle() const noexcept {
            return flags & extendedScanAngleBit;
        }

        // Returns the scan angle in degrees, regardless
        // of the original LAS point format.
        double scanAngle() const noexcept {
            return usesExtendedScanAngle()
                ? static_cast<double>(rawScanAngle) * 0.006
                : static_cast<double>(rawScanAngle);
        }

        void setFlag(Flag flag, bool value) noexcept {
            if (value) {
                flags |= flag;
            }
            else {
                flags &= static_cast<uint8_t>(~flag);
            }
        }
    };

    static_assert(sizeof(LasPoint) <= 32);
    static_assert(std::is_trivially_copyable_v<LasPoint>);
    static_assert(std::is_standard_layout_v<LasPoint>);

	using LidarPointVector = CoordVector3D<LasPoint>;

	class LasReader : public CurrentLasPoint {
	public:
		LasReader(const std::string& file);
		LasReader() = default;
		LasReader(const LasReader&) = delete;
		LasReader(LasReader&&) = default;
		LasReader& operator=(const LasReader&) = delete;
		LasReader& operator=(LasReader&&) = default;
		LasReader(const Extent& e);
		const std::string& filename();
		virtual ~LasReader() = default;

		//Adds a filter which will be applied to every requested point. Points that fail the filter will be skipped.
		//Filters will be sorted by their priority member, hopefully resulting in checks which are fast to check and fail more often being checked first
		void addFilter(const std::shared_ptr<LasFilter>& filter);

		//Returns up to n points that pass all filters.
		//Continues reading until n accepted points have been accumulated or the file is exhausted.
		//May consume more than n points from the underlying file.
		LidarPointVector getPoints(size_t n);

		void reset();

	private:
		std::vector<std::shared_ptr<LasFilter>> _filters;
		std::string _filename;
	};
}

#endif