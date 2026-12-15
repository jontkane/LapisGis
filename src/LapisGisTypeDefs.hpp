#pragma once
#ifndef lp_lapisgistypedefs_h
#define lp_lapisgistypedefs_h

namespace lapis {

	using coord_t = double;
	using cell_t = std::int64_t;
	using rowcol_t = std::int32_t;
	constexpr coord_t LAPIS_EPSILON = 0.0001;
	using intensity_t = std::uint32_t;
	using metric_t = float;
	using band_t = int;
}

#endif