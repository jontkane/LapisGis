#pragma once
#ifndef LP_DTM_HPP
#define LP_DTM_HPP

#include"gis_pch.hpp"
#include"GisExceptions.hpp"
#include"LapisGisTypeDefs.hpp"

namespace lapis {
    struct DtmHeader {
        double x = 0, y = 0, dx = 0, dy = 0, rotation = 0;
        std::int32_t cols = 0, rows = 0;
        std::int16_t xyUnits = 0, zUnits = 0, dataType = 0;
        std::int16_t system = 0, zone = 0, horizontalDatum = 0, verticalDatum = 0;
        float version = 0;
        static constexpr std::uint64_t headerSize = 200;

        static DtmHeader read(const std::string& filename);
        std::size_t bytesPerSample() const;
    };

    bool isDtmFile(const std::string& s);
}

#endif