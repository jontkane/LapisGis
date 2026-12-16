#pragma once
#ifndef lp_rasteralgos_h
#define lp_rasteralgos_h

#include"cropview.hpp"
#include"vector.hpp"
#include"Unit.hpp"

namespace lapis {

#ifdef near
#undef near
#endif
	namespace {
		//a helper function for optional arithmetic
		//you pass in a function and arguments that support .value() and .has_value()
		//if all of the arguments have values, the function is called on the values
		//otherwise, it returns std::nullopt
		template<class F, class... ARGS>
		auto ifValid(F&& func, const ARGS&... args)
			-> std::optional<std::remove_cvref_t<
			decltype(func(args.value()...))>>
		{
			if ((args.has_value() && ...)) {
				return func(args.value()...);
			}

			return std::nullopt;
		}
	}

	//more optimized versions of aggregate for the calls which get made the most
	template<class T>
	inline Raster<T> aggregateSum(const Raster<T>& r, const Alignment& a) {
		Raster<T> out{ a };
		for (cell_t bigCell : CellIterator(a, r, SnapType::out)) {
			Extent e = a.extentFromCell(bigCell);
			auto outv = out[bigCell];

			for (cell_t smallCell : CellIterator(r, e, SnapType::near)) {
				if (r[smallCell].has_value()) {
					outv.value() += r[smallCell].value();
					outv.has_value() = true;
				}
			}
		}
		return out;
	}

	template<class T>
	inline Raster<T> aggregateCount(const Raster<T>& r, const Alignment& a) {
		Raster<T> out{ a };
		for (cell_t bigCell : CellIterator(a, r, SnapType::out)) {
			Extent e = a.extentFromCell(bigCell);
			for (cell_t smallCell : CellIterator(r, e, SnapType::near)) {
				if (r[smallCell].has_value()) {
					out[bigCell].value()++;
				}
			}
		}

		for (cell_t cell : CellIterator(a)) {
			if (out[cell].value() != 0) {
				out[cell].has_value() = true;
			}
		}
		return out;
	}

	template<class T>
	inline Raster<T> aggregateMean(const Raster<T>& r, const Alignment& a) {
		Raster<T> out{ a };
		for (cell_t bigCell : CellIterator(a, r, SnapType::out)) {
			Extent e = a.extentFromCell(bigCell);
			T numerator = 0;
			T denominator = 0;
			for (cell_t smallCell : CellIterator(r, e, SnapType::near)) {
				if (r[smallCell].has_value()) {
					denominator++;
					numerator += r[smallCell].value();
				}
			}
			if (denominator != 0) {
				out[bigCell].has_value() = true;
				out[bigCell].value() = numerator / denominator;
			}
		}
		return out;
	}

	template<class OUTPUT, class INPUT>
	using ViewFunc = std::function<const std::optional<OUTPUT>(const CropView<INPUT>&)>;

	template<class OUTPUT, class INPUT>
	inline Raster<OUTPUT> aggregate(const Raster<INPUT>& r, const Alignment& a, ViewFunc<OUTPUT, INPUT> f) {
		Raster<OUTPUT> out{ a };
		for (cell_t cell : CellIterator(a, r, SnapType::out)) {
			Extent e = a.extentFromCell(cell);

			try {
				Raster<INPUT>* po = const_cast<Raster<INPUT>*>(&r); //I promise I'm not actually going to modify it; forgive this const_cast
				const CropView<INPUT> cv{ po, e, SnapType::near }; //see, I even made the view const

				std::optional<OUTPUT> v = f(cv);
				out[cell] = v;
			}
			catch (OutsideExtentException e) {
				continue; //This can happen due to floating point inaccuracies
			}
		}
		return out;
	}

	template<class OUTPUT, class INPUT>
	inline Raster<OUTPUT> focal(const Raster<INPUT>& r, int windowSize, ViewFunc<OUTPUT, INPUT> f) {
		if (windowSize < 0 || windowSize % 2 != 1) {
			throw std::invalid_argument("Invalid window size in focal");
		}

		Raster<OUTPUT> out{ (Alignment)r };
		int lookDist = (windowSize - 1) / 2;

		for (cell_t cell = 0; cell < r.ncell(); ++cell) {
			Extent e = r.extentFromCell(cell);
			e = Extent(e.xmin() - lookDist * r.xres(), e.xmax() + lookDist * r.xres(), e.ymin() - lookDist * r.yres(), e.ymax() + lookDist * r.yres());
			Raster<INPUT>* po = const_cast<Raster<INPUT>*>(&r);
			const CropView<INPUT> cv{ po,e,SnapType::near };

			std::optional<OUTPUT> v = f(cv);
			out[cell] = v;
		}
		return out;
	}

	template<class OUTPUT, class INPUT>
	std::optional<OUTPUT> viewMax(const CropView<INPUT>& in) {
		bool hasvalue = false;
		OUTPUT value = std::numeric_limits<OUTPUT>::lowest();

		for (cell_t cell = 0; cell < in.ncell(); ++cell) {
			hasvalue = hasvalue || in[cell].has_value();
			if (in[cell].has_value()) {
				value = std::max(value, (OUTPUT)in[cell].value());
			}
		}
		return hasvalue ? std::optional<OUTPUT>(value) : std::nullopt;
	}

	template<class OUTPUT, class INPUT>
	std::optional<OUTPUT> viewMean(const CropView<INPUT>& in) {
		OUTPUT numerator = 0;
		OUTPUT denominator = 0;
		for (cell_t cell = 0; cell < in.ncell(); ++cell) {
			if (in[cell].has_value()) {
				denominator++;
				numerator += (OUTPUT)in[cell].value();
			}
		}
		if (denominator) {
			return std::optional<OUTPUT>(numerator / denominator);
		}
		return std::nullopt;
	}

	template<class OUTPUT, class INPUT>
	std::optional<OUTPUT> viewStdDev(const CropView<INPUT>& in) {
		//not calculating the mean twice is a potential optimization if it matters
		std::optional<OUTPUT> mean = viewMean<OUTPUT, INPUT>(in);
		OUTPUT denominator = 0;
		OUTPUT numerator = 0;
		if (!mean.has_value()) {
			return std::nullopt;
		}
		for (cell_t cell = 0; cell < in.ncell(); ++cell) {
			if (in[cell].has_value()) {
				denominator++;
				OUTPUT temp = (OUTPUT)in[cell].value() - mean.value();
				numerator += temp * temp;
			}
		}
		return std::optional<OUTPUT>(std::sqrt(numerator / denominator));
	}

	//This function is a *factory*
	//calling it with a LinearUnitConverter will return a function suitable for focal
	//the unit converter is for whent he raster's value units do not match its horizontal crs
	template<class OUTPUT, class INPUT>
	ViewFunc<OUTPUT, INPUT> viewRumple(const LinearUnitConverter& zToXY) {
		return [zFactor = zToXY(1.)](const CropView<INPUT>& in) -> std::optional<OUTPUT> {
			const double xFactor = zFactor / in.xres();
			const double yFactor = zFactor / in.yres();
			double sum = 0.;
			size_t nTriangle = 0;
			for (rowcol_t row = 1; row < in.nrow(); ++row) {
				for (rowcol_t col = 1; col < in.ncol(); ++col) {
					auto lr = in.atRCUnsafe(row, col);
					auto ll = in.atRCUnsafe(row, col - 1);
					auto ur = in.atRCUnsafe(row - 1, col);
					auto ul = in.atRCUnsafe(row - 1, col - 1);
					double numerator = 0.;
					int denominator = 0;
					auto runningSum = [&](const auto& v) {
						if (v.has_value()) {
							numerator += static_cast<double>(v.value());
							++denominator;
						}
						};
					runningSum(lr);
					runningSum(ll);
					runningSum(ur);
					runningSum(ul);
					if (denominator < 2) continue;
					const double mid = numerator / denominator;

					auto triangleAreaRatio = [&](const auto& a, const auto& b,
						double alongFactor, double acrossFactor) {
							if (!a.has_value() || !b.has_value()) return;
							const double za = static_cast<double>(a.value());
							const double zb = static_cast<double>(b.value());
							const double p = (zb - za) * alongFactor;
							const double q = ((mid - za) + (mid - zb)) * acrossFactor;
							sum += std::sqrt(1. + p * p + q * q);
							++nTriangle;
						};
					triangleAreaRatio(ll, ul, yFactor, xFactor);
					triangleAreaRatio(ll, lr, xFactor, yFactor);
					triangleAreaRatio(ul, ur, xFactor, yFactor);
					triangleAreaRatio(ur, lr, yFactor, xFactor);
				}
			}
			if (nTriangle == 0) return std::nullopt;
			return static_cast<OUTPUT>(sum / nTriangle);
			};
	}

	template<class OUTPUT, class INPUT>
	std::optional<OUTPUT> viewSum(const CropView<INPUT>& in) {
		OUTPUT value = 0;
		for (cell_t cell = 0; cell < in.ncell(); ++cell) {
			if (in[cell].has_value()) {
				value += (OUTPUT)in[cell].value();
			}
		}
		return std::optional<OUTPUT>(value);
	}

	template<class OUTPUT, class INPUT>
	std::optional<OUTPUT> viewCount(const CropView<INPUT>& in) {
		OUTPUT count = 0;
		for (cell_t cell = 0; cell < in.ncell(); ++cell) {
			if (in[cell].has_value()) {
				count++;
			}
		}
		return std::optional<OUTPUT>(count);
	}

	//this function will not have the expected behavior unless the CropView is 3x3
	template<class OUTPUT>
	struct slopeComponents {
		std::optional<OUTPUT> nsSlope, ewSlope;
	};
	// Downhill gradient components, with elevations converted to XY units.
	template<class OUTPUT, class INPUT>
	inline slopeComponents<OUTPUT> getSlopeComponents(const CropView<INPUT>& in,
		const LinearUnitConverter& zToXY) {
		slopeComponents<OUTPUT> out;
		if (in.nrow() != 3 || in.ncol() != 3) return out;
		for (cell_t cell = 0; cell < in.ncell(); ++cell) {
			if (!in[cell].has_value()) return out;
		}
		auto z = [&](cell_t cell) { return static_cast<double>(in[cell].value()); };
		// Form differences in double before weighting (including for unsigned INPUT).
		out.nsSlope = static_cast<OUTPUT>(zToXY((z(6) - z(0)) + 2. * (z(7) - z(1)) + (z(8) - z(2))) / (8. * in.yres()));
		out.ewSlope = static_cast<OUTPUT>(zToXY((z(0) - z(2)) + 2. * (z(3) - z(5)) + (z(6) - z(8))) / (8. * in.xres()));
		return out;
	}

	template<class OUTPUT, class INPUT>
	inline ViewFunc<OUTPUT, INPUT> viewSlopeRadians(const LinearUnitConverter& zToXY) {
		return [zToXY](const CropView<INPUT>& in) -> std::optional<OUTPUT> {
			const auto comp = getSlopeComponents<double>(in, zToXY);
			if (!comp.nsSlope || !comp.ewSlope) return std::nullopt;
			return static_cast<OUTPUT>(std::atan(std::hypot(*comp.nsSlope, *comp.ewSlope)));
			};
	}
	template<class OUTPUT, class INPUT>
	inline std::optional<OUTPUT> viewAspectRadians(const CropView<INPUT>& in) {
		auto comp = getSlopeComponents<double>(in, LinearUnitConverter{});
		if (!comp.nsSlope.has_value()) {
			return std::nullopt;
		}
		double ns = comp.nsSlope.value();
		double ew = comp.ewSlope.value();
		if (ns > 0) {
			if (ew > 0) {
				return (OUTPUT)std::atan(ew / ns);
			}
			else if (ew < 0) {
				return (OUTPUT)(2.f * M_PI + std::atan(ew / ns));
			}
			else {
				return (OUTPUT)0;
			}
		}
		else if (ns < 0) {
			return (OUTPUT)(M_PI + std::atan(ew / ns));
		}
		else {
			if (ew > 0) {
				return (OUTPUT)(M_PI / 2.f);
			}
			else if (ew < 0) {
				return (OUTPUT)(3.f * M_PI / 2.f);
			}
			else {
				return std::nullopt;
			}
		}
	}

	template<class OUTPUT, class INPUT>
	inline ViewFunc<OUTPUT, INPUT> viewSlopeDegrees(const LinearUnitConverter& zToXY) {
		return [radians = viewSlopeRadians<double, INPUT>(zToXY)](const CropView<INPUT>& in) -> std::optional<OUTPUT> {
			auto v = radians(in);
			if (!v) return std::nullopt;
			return static_cast<OUTPUT>(*v * (180. / M_PI));
			};
	}
	template<class OUTPUT, class INPUT>
	inline std::optional<OUTPUT> viewAspectDegrees(const CropView<INPUT>& in) {
		auto v = viewAspectRadians<double, INPUT>(in);
		if (!v) return std::nullopt;
		return static_cast<OUTPUT>(*v * (180. / M_PI));
	}

	/*

	The curvature formulas are taken from:
	https://www.onestopgis.com/GIS-Theory-and-Techniques/Terrain-Mapping-and-Analysis/Terrain-Analysis-Surface-Curvature/2-Equation-for-Computing-Curvature.html
	Variable names match that page

	*/

	template<class T>
	struct CurvatureTempVariables {
		std::optional<T> D, E, F, G, H;
	};

	// Legacy Zevenbergen-Thorne derivatives; curvature remains in inverse XY
	// map units (with the existing factor of 100), not necessarily inverse metres.
	template<class OUTPUT, class INPUT>
	CurvatureTempVariables<OUTPUT> calcCurveTempVars(const CropView<INPUT>& in,
		const LinearUnitConverter& zToXY) {
		CurvatureTempVariables<OUTPUT> vars;
		if (in.nrow() != 3 || in.ncol() != 3) return vars;
		const double dx = in.xres(), dy = in.yres();
		auto z = [&](cell_t i) { return static_cast<double>(in[i].value()); };
		auto valid = [&](auto... i) { return (in[i].has_value() && ...); };
		if (valid(3, 4, 5))
			vars.D = static_cast<OUTPUT>(zToXY(((z(3) - z(4)) + (z(5) - z(4))) / 2.) / (dx * dx));
		if (valid(1, 4, 7))
			vars.E = static_cast<OUTPUT>(zToXY(((z(1) - z(4)) + (z(7) - z(4))) / 2.) / (dy * dy));
		if (valid(0, 2, 6, 8))
			vars.F = static_cast<OUTPUT>(zToXY((z(2) - z(0)) - (z(8) - z(6))) / (4. * dx * dy));
		if (valid(3, 5))
			vars.G = static_cast<OUTPUT>(zToXY(z(5) - z(3)) / (2. * dx));
		if (valid(1, 7))
			vars.H = static_cast<OUTPUT>(zToXY(z(1) - z(7)) / (2. * dy));
		return vars;
	}

	template<class OUTPUT, class INPUT>
	inline ViewFunc<OUTPUT, INPUT> viewCurvature(const LinearUnitConverter& zToXY) {
		return [zToXY](const CropView<INPUT>& in) -> std::optional<OUTPUT> {
			const auto v = calcCurveTempVars<double>(in, zToXY);
			if (!v.D || !v.E) return std::nullopt;
			return static_cast<OUTPUT>(-200. * (*v.D + *v.E));
			};
	}

	template<class OUTPUT, class INPUT>
	inline ViewFunc<OUTPUT, INPUT> viewProfileCurvature(const LinearUnitConverter& zToXY) {
		return [zToXY](const CropView<INPUT>& in) -> std::optional<OUTPUT> {
			const auto v = calcCurveTempVars<double>(in, zToXY);
			if (!v.D || !v.E || !v.F || !v.G || !v.H) return std::nullopt;
			const double g = *v.G, h = *v.H;
			if (g == 0. && h == 0.) return std::nullopt;
			const double norm = std::hypot(g, h);
			const double p = g / norm, q = h / norm;
			return static_cast<OUTPUT>(-200. * (*v.D * p * p + *v.E * q * q + *v.F * p * q));
			};
	}

	template<class OUTPUT, class INPUT>
	inline ViewFunc<OUTPUT, INPUT> viewPlanCurvature(const LinearUnitConverter& zToXY) {
		return [zToXY](const CropView<INPUT>& in) -> std::optional<OUTPUT> {
			const auto v = calcCurveTempVars<double>(in, zToXY);
			if (!v.D || !v.E || !v.F || !v.G || !v.H) return std::nullopt;
			const double g = *v.G, h = *v.H;
			if (g == 0. && h == 0.) return std::nullopt;
			const double norm = std::hypot(g, h);
			const double p = g / norm, q = h / norm;
			return static_cast<OUTPUT>(200. * (*v.D * q * q + *v.E * p * p - *v.F * p * q));
			};
	}

	template<class OUTPUT, class INPUT>
	inline ViewFunc<OUTPUT, INPUT> viewSRI(const LinearUnitConverter& zToXY) {
		return [slopeFunc = viewSlopeRadians<double, INPUT>(zToXY)](const CropView<INPUT>& in) -> std::optional<OUTPUT> {
			if (in.nrow() != 3 || in.ncol() != 3) return std::nullopt;
			auto slope = slopeFunc(in);
			auto aspect = viewAspectRadians<double>(in);
			if (!slope || !aspect) return std::nullopt;
			try {
				const CoordTransform& toLonLat = CoordTransformFactory::getTransform(in.crs(), "EPSG:4326");
				const double latitude = toLonLat.transformSingleXY(in.xFromCell(4), in.yFromCell(4)).y * M_PI / 180.;
				return static_cast<OUTPUT>(1 + std::cos(latitude) * std::cos(*slope)
					+ std::sin(latitude) * std::sin(*slope) * std::cos(M_PI - *aspect));
			}
			catch (...) {
				return std::nullopt;
			}
			};
	}

	template<class OUTPUT, class INPUT>
	inline std::optional<OUTPUT> viewTRI(const CropView<INPUT>& in) {
		if (in.nrow() != 3 || in.ncol() != 3) {
			return std::nullopt;
		}
		std::optional<OUTPUT> tri = (OUTPUT)0;
#pragma warning(push)
#pragma warning(disable : 4244)
        auto triLambda = [&](auto incell, auto infour) {
            return ((incell - infour) * (incell - infour));
            };
		for (cell_t cell : CellIterator(in)) {
            std::optional<OUTPUT> temp = ifValid(triLambda, in[cell], in[4]);
            if (temp.has_value()) {
                tri.value() += temp.value();
			}
			else {
				return std::nullopt;
			}
		}
#pragma warning(pop)

		//if the code reaches here, tri still has a value
		tri.value() = (OUTPUT)std::sqrt(tri.value());
		return tri;
	}

	struct RowColOffset {
		rowcol_t rowOffset, colOffset;
	};
	inline std::vector<RowColOffset> cellOffsetsFromRadius(const Alignment& a, coord_t radius) {
		//This algorithm is pretty inefficient but it was really easy to write and should be fast enough for the actual use case

		std::vector<RowColOffset> out;

		coord_t tolerance = (a.xres() + a.yres()) / 4;
		coord_t outerRadius = radius + tolerance;
		coord_t innerRadius = std::max(radius - tolerance, 0.);

		rowcol_t xRadius = (rowcol_t)(outerRadius / a.xres());
		rowcol_t yRadius = (rowcol_t)(outerRadius / a.yres());

		coord_t maxdistSq = outerRadius * outerRadius;
		coord_t mindistSq = innerRadius * innerRadius;

		for (rowcol_t row = -yRadius; row <= yRadius; ++row) {
			for (rowcol_t col = -xRadius; col <= xRadius; ++col) {
				coord_t xdistSq = col * a.xres();
				xdistSq *= xdistSq;
				coord_t ydistSq = row * a.yres();
				ydistSq *= ydistSq;
				coord_t distSq = ydistSq + xdistSq;
				if (distSq >= mindistSq && distSq <= maxdistSq) {
					out.push_back(RowColOffset{ row,col });
				}
			}
		}
		return out;
	}

	inline Raster<metric_t> topoPosIndex(const Raster<coord_t>& bufferedElev, coord_t radius, const Extent& unbuffered) {
		Raster<metric_t> tpi{ (Alignment)bufferedElev };
		std::vector<RowColOffset> circle = cellOffsetsFromRadius(bufferedElev, radius);
		
		for (rowcol_t row = 0; row < tpi.nrow(); ++row) {
			for (rowcol_t col = 0; col < tpi.ncol(); ++col) {
				cell_t cell = bufferedElev.cellFromRowColUnsafe(row, col);
				if (!bufferedElev[cell].has_value()) {
					continue;
				}
				coord_t center = bufferedElev[cell].value();

				coord_t numerator = 0;
				coord_t denominator = 0;

				for (RowColOffset offset : circle) {
					rowcol_t otherrow = row + offset.rowOffset;
					rowcol_t othercol = col + offset.colOffset;
					if (otherrow < 0 || othercol < 0 || otherrow >= bufferedElev.nrow() || othercol >= bufferedElev.ncol()) {
						continue;
					}
					auto v = bufferedElev.atRCUnsafe(otherrow, othercol);
					if (!v.has_value()) {
						continue;
					}
					denominator++;
					numerator += v.value();
				}

				if (denominator == 0) {
					continue;
				}
				tpi[cell].has_value() = true;
				tpi[cell].value() = (metric_t)(center - (numerator / denominator));
			}
		}

		tpi = cropRaster(tpi, unbuffered, SnapType::near);
		return tpi;
	}

	//returns a polygonization of the input raster. All cells with the same value will be part of the same MultiPolygon
	//cells connected orthgonally (i.e., not diagonally) will be part of the same Polygon
	//if attributes is nullptr, then the output will have an attribute table with a single column:
	//ID, which contains the value associated with that MultiPolygon
	//it will be either a Real or an Int64, depending on the type of T
	// 
	//if attributes is specified, then it must contain "ID" as a numeric column.
	//all values which exist both in the input raster and in the ID column will be present in the output,
	//with the other columns preserved
	template<class T>
	inline VectorDataset<MultiPolygon> rasterToMultiPolygonForTaos(const Raster<T>& r,
		const AttributeTable* attributes = nullptr) {

		//this algorithm is based on https://www.tandfonline.com/doi/epdf/10.1080/10824000809480639?needAccess=true
		//though with a decent number of modifications because the paper is very unclear in multiple parts
		//it's likely that the algorithm they had in mind is more efficient than the modified version I'm using here
		struct Vertex {
			//these coordinates always refer to the cell intersection in the upper left of the named cell
			rowcol_t row;
			rowcol_t col;
			Vertex(rowcol_t row, rowcol_t col) : row(row), col(col) {}
			bool operator==(const Vertex&) const = default;
		};
		enum class Handedness {
			rightHand,
			leftHand
		};
		struct Arc {
			std::list<Vertex> vertices;
			std::weak_ptr<Arc> nextArc;
			Handedness handedness;
			Arc(Vertex firstVertex, Handedness handedness) : handedness(handedness) {
				vertices.push_back(firstVertex);
			}
		};

		struct FullPolygonId {
			T multiPolygonId; //the value in the raster; i.e, which multipolygon this will eventually belong to
			cell_t polygonId; //the specific polygon the cell belongs to. Only needs to be unique within a multiPolygonId, not globally unique
			bool operator==(const FullPolygonId&) const = default;
		};
		struct PolygonIdHasher {
			size_t operator()(const FullPolygonId& id) const {
				return std::hash<T>()(id.multiPolygonId) ^ (std::hash<cell_t>()(id.polygonId) << 1);
			}
		};
		struct TwoArms {
			bool horizontalIsSolid = false; //i.e., does the cell above this one belong to the same polygon
			bool verticalIsSolid = false; //i.e., does the cell to the left of this one belong to the same polygon

			std::shared_ptr<Arc> horizontalArcOuter;
			std::shared_ptr<Arc> horizontalArcInner;
			std::shared_ptr<Arc> verticalArcOuter;
			std::shared_ptr<Arc> verticalArcInner;

			std::optional<FullPolygonId> thisPoly;
			std::optional<FullPolygonId> leftPoly;
			std::optional<FullPolygonId> abovePoly;
		};

		struct InProgressPolygon {
			std::shared_ptr<Arc> firstArc; //important because the first arc encountered will always be part of the outer ring
			std::unordered_set<std::shared_ptr<Arc>> allArcs;
		};
		std::unordered_map<T, std::unordered_map<cell_t, InProgressPolygon>> allPolygons;
		auto addArcToPoly = [&allPolygons](std::shared_ptr<Arc> arc, FullPolygonId id) {
			//the behavior of operator[] to default-construct the value if necessary is desirable here
			InProgressPolygon& thisPoly = allPolygons[id.multiPolygonId][id.polygonId];
			if (thisPoly.firstArc == nullptr) {
				thisPoly.firstArc = arc;
			}
			thisPoly.allArcs.insert(arc);
		};

		using small_cell_t = uint32_t; //memory is a big issue in this function, and in practice, the rasters I'm feeding to it never need the additional space a full int64 provides
		Raster<small_cell_t> polygonIdRaster{ (Alignment)r }; //combined with the input raster, this is enough to construct a FullPolygonId from a cell
		std::vector<std::vector<T>> valueByFinalRow; //for each row, which multipolygons no longer need to be tracked once you've finished that row?

		//first pass gets all the cells to have the correct polygon id, using union find

		Raster<small_cell_t>& parents = polygonIdRaster; //a simple re-label to make it easier to follow the way the usage of this object changes as the algorithm progresses
		auto findAncestor = [&](cell_t current)->small_cell_t {
			std::vector<cell_t> toChange{};
			small_cell_t parent = (small_cell_t)parents.atCellUnsafe(current).value();
			small_cell_t grandparent = (small_cell_t)parents.atCellUnsafe(parent).value();

			while (parent != grandparent) {
				toChange.push_back(current);
				current = parent;
				parent = grandparent;
				grandparent = parents.atCellUnsafe(grandparent).value();
			}
			for (cell_t id : toChange) {
				parents.atCellUnsafe(id).value() = grandparent;
			}
			return grandparent;
		};
		for (rowcol_t row = 0; row < r.nrow(); ++row) {
			for (rowcol_t col = 0; col < r.ncol(); ++col) {
				auto v = r.atRCUnsafe(row, col);
				if (!v.has_value()) {
					continue;
				}
				auto thisParent = parents.atRCUnsafe(row, col);
				thisParent.has_value() = true;
				bool leftMatch = false;
				bool aboveMatch = false;
				if (col > 0) {
					auto vLeft = r.atRCUnsafe(row, col - 1);
					leftMatch = vLeft.has_value() && v.value() == vLeft.value();
				}
				if (row > 0) {
					auto vAbove = r.atRCUnsafe(row - 1, col);
					aboveMatch = vAbove.has_value() && v.value() == vAbove.value();
				}

				if (!leftMatch && !aboveMatch) {
					parents.atRCUnsafe(row, col).value() = (small_cell_t)parents.cellFromRowColUnsafe(row, col);
				}
				else if (leftMatch) {
					if (aboveMatch) { //both match
						small_cell_t leftParent = findAncestor(parents.cellFromRowColUnsafe(row, col - 1));
						small_cell_t aboveParent = findAncestor(parents.cellFromRowColUnsafe(row - 1, col));
						thisParent.value() = leftParent;
						parents.atCellUnsafe(aboveParent).value() = leftParent;
					}
					else {
						small_cell_t leftParent = findAncestor(parents.cellFromRowColUnsafe(row, col - 1));
						thisParent.value() = leftParent;
					}

				}
				else { //only above matches
					small_cell_t aboveParent = findAncestor(parents.cellFromRowColUnsafe(row - 1, col));
					thisParent.value() = aboveParent;
				}
			}
		}

		//re-label everything based on aliases to ensure there's a single id per polygon, and populate valueByFinalRow
		//it should be fine to reuse the same raster used for holding parents for the final labels
		std::unordered_map<T, rowcol_t> finalRowByValue;
		for (cell_t cell : CellIterator(parents)) {
			auto v = r.atCellUnsafe(cell);
			if (!v.has_value()) {
				continue;
			}
			auto polygonId = polygonIdRaster.atCellUnsafe(cell);
			polygonId.has_value() = true;
			polygonId.value() = findAncestor(cell);
			finalRowByValue[v.value()] = polygonIdRaster.rowFromCellUnsafe(cell);
		}
		valueByFinalRow.resize(polygonIdRaster.nrow());
		for (const auto& keyValue : finalRowByValue) {
			valueByFinalRow[keyValue.second].push_back(keyValue.first);
		}

		auto formRing = [](std::shared_ptr<Arc> startArc,
			InProgressPolygon& inProgressPoly, const Alignment& a)->std::vector<CoordXY> {

				std::shared_ptr<Arc> currentArc = startArc;
				std::list<Vertex> ringRowCol;
				do {
					assert(!currentArc->nextArc.expired());
					if (currentArc->handedness != Handedness::leftHand) {
						currentArc->vertices.reverse();
					}
					currentArc->vertices.pop_front();
					inProgressPoly.allArcs.erase(currentArc);
					ringRowCol.splice(ringRowCol.end(), currentArc->vertices);
					currentArc = currentArc->nextArc.lock();
				} while (currentArc != startArc);

				std::vector<CoordXY> ringXY;
				ringXY.reserve(ringRowCol.size());
				coord_t xAdj = a.xres() / 2.;
				coord_t yAdj = a.yres() / 2.;
				for (const Vertex& v : ringRowCol) {
					//it's important to keep these calls as the unsafe version;
					//we need the property that they produce a sensible answer even outside the bounds of the alignment
					coord_t x = a.xFromColUnsafe(v.col) - xAdj;
					coord_t y = a.yFromRowUnsafe(v.row) + yAdj;
					ringXY.push_back(CoordXY(x, y));
				}
				return ringXY;
			};
		auto formMultiPoly = [&](T id)->MultiPolygon {
			MultiPolygon thisMultiPoly{};
			for (auto& polyKeyValue : allPolygons.at(id)) {
				Polygon thisPoly{};
				InProgressPolygon& inProgressPoly = polyKeyValue.second;
				while (inProgressPoly.allArcs.size()) {
					if (inProgressPoly.firstArc) {
						std::vector<CoordXY> outerRing = formRing(inProgressPoly.firstArc, inProgressPoly, r);
						inProgressPoly.firstArc = nullptr;
						thisPoly = Polygon(outerRing);
					}
					else {
						std::vector<CoordXY> innerRing = formRing(*inProgressPoly.allArcs.begin(), inProgressPoly, r);
						thisPoly.addInnerRing(innerRing);
					}
				}
				thisMultiPoly.addPolygon(thisPoly);
			}
			return thisMultiPoly;
			};
		VectorDataset<MultiPolygon> outShp{ r.crs() };
		std::unordered_map<T, size_t> attributeRows;
		if (!attributes) {
			outShp.addNumericField<T>("ID");
		}
		else {
			const std::vector<std::string>& allFieldNames = attributes->getAllFieldNames();
			for (const std::string& name : allFieldNames) {
				switch (attributes->getFieldType(name)) {
				case FieldType::String:
					outShp.addStringField(name, attributes->getStringFieldWidth(name));
					break;
				case FieldType::Real:
					outShp.addRealField(name);
					break;
				case FieldType::Integer:
					outShp.addIntegerField(name);
					break;
				}
			}
			for (size_t i = 0; i < attributes->nFeature(); ++i) {
				attributeRows.emplace(attributes->getNumericField<T>(i, "ID"), i);
			}
		}

		//finally, do some edge tracing
		//with this algorithm, edges are identified to the left and above the current cell, so we need to go to the "virtual" cells below and to the right of the real data
		std::vector<TwoArms> prevRow = std::vector<TwoArms>(polygonIdRaster.ncol() + 1);
		for (rowcol_t row = 0; row < polygonIdRaster.nrow() + 1; ++row) {
			std::vector<TwoArms> thisRow = std::vector<TwoArms>(polygonIdRaster.ncol() + 1);

			for (rowcol_t col = 0; col < thisRow.size(); ++col) {
				TwoArms& thisArms = thisRow[col];
				if (col < polygonIdRaster.ncol() && row < polygonIdRaster.nrow()) {
					if (polygonIdRaster.atRCUnsafe(row, col).has_value()) {
						thisArms.thisPoly = FullPolygonId{
							r.atRCUnsafe(row,col).value(),
							polygonIdRaster.atRCUnsafe(row, col).value()
						};
					}
				}

				bool leftHorizontalSolid = false;
				bool aboveVerticalSolid = false;
				TwoArms* leftArms = nullptr;
				TwoArms* aboveArms = nullptr;
				if (col == 0) {
					thisArms.verticalIsSolid = true;
				}
				else {
					leftArms = &thisRow[col - 1];
					thisArms.leftPoly = leftArms->thisPoly;
					leftHorizontalSolid = leftArms->horizontalIsSolid;
					if (col == thisRow.size() - 1) {
						thisArms.verticalIsSolid = true;
					}
					else {
						thisArms.verticalIsSolid = (thisArms.leftPoly != thisArms.thisPoly);
					}
				}


				if (row == 0) {
					thisArms.horizontalIsSolid = true;
				}
				else {
					aboveArms = &prevRow[col];
					thisArms.abovePoly = aboveArms->thisPoly;
					aboveVerticalSolid = aboveArms->verticalIsSolid;
					if (row == polygonIdRaster.nrow()) {
						thisArms.horizontalIsSolid = true;
					}
					else {
						thisArms.horizontalIsSolid = (thisArms.abovePoly != thisArms.thisPoly);
					}
				}


				constexpr uint8_t THIS_VERT_SOLID = 1 << 0;
				constexpr uint8_t THIS_HORIZ_SOLID = 1 << 1;
				constexpr uint8_t UPPER_VERT_SOLID = 1 << 2;
				constexpr uint8_t LEFT_HORIZ_SOLID = 1 << 3;
				uint8_t thisCase =
					(uint8_t)(thisArms.verticalIsSolid) << 0
					| (uint8_t)(thisArms.horizontalIsSolid) << 1
					| (uint8_t)(aboveVerticalSolid) << 2
					| (uint8_t)(leftHorizontalSolid) << 3;

				Vertex currentVertex = Vertex(row, col);

				//these are helper functions for common tasks in the below cases
				auto connectArcsLeftFirst = [](std::shared_ptr<Arc> one, std::shared_ptr<Arc> two) {
					assert(one->handedness != two->handedness);
					std::shared_ptr<Arc> left = one->handedness == Handedness::leftHand ? one : two;
					std::shared_ptr<Arc> right = one->handedness == Handedness::rightHand ? one : two;
					assert(left->nextArc.expired());
					left->nextArc = right;
					};
				auto connectArcsRightFirst = [](std::shared_ptr<Arc> one, std::shared_ptr<Arc> two) {
					assert(one->handedness != two->handedness);
					std::shared_ptr<Arc> left = one->handedness == Handedness::leftHand ? one : two;
					std::shared_ptr<Arc> right = one->handedness == Handedness::rightHand ? one : two;
					assert(right->nextArc.expired());
					right->nextArc = left;
					};
				auto closeUpperLeftPolyInner = [&]() {
					aboveArms->verticalArcOuter->vertices.push_back(currentVertex);
					leftArms->horizontalArcOuter->vertices.push_back(currentVertex);
					connectArcsLeftFirst(aboveArms->verticalArcOuter, leftArms->horizontalArcOuter);
					};
				auto upperVertContinueCornerInner = [&]() {
					aboveArms->verticalArcInner->vertices.push_back(currentVertex);
					thisArms.horizontalArcOuter = aboveArms->verticalArcInner;
					};
				auto leftHorizContinueCornerInner = [&]() {
					leftArms->horizontalArcInner->vertices.push_back(currentVertex);
					thisArms.verticalArcOuter = leftArms->horizontalArcInner;
					};
				auto makeNewArcsForInnerPoly = [&]() {
					thisArms.verticalArcInner = std::make_shared<Arc>(currentVertex, Handedness::rightHand);
					thisArms.horizontalArcInner = std::make_shared<Arc>(currentVertex, Handedness::leftHand);
					connectArcsRightFirst(thisArms.verticalArcInner, thisArms.horizontalArcInner);
					if (thisArms.thisPoly) {
						addArcToPoly(thisArms.verticalArcInner, *thisArms.thisPoly);
						addArcToPoly(thisArms.horizontalArcInner, *thisArms.thisPoly);
					}
					};
				auto continueOuterHoriz = [&]() {
					thisArms.horizontalArcOuter = leftArms->horizontalArcOuter;
					};
				auto continueOuterVert = [&]() {
					thisArms.verticalArcOuter = aboveArms->verticalArcOuter;
					};
				auto makeNewArcsForOuterPoly = [&]() {
					thisArms.verticalArcOuter = std::make_shared<Arc>(currentVertex, Handedness::leftHand);
					thisArms.horizontalArcOuter = std::make_shared<Arc>(currentVertex, Handedness::rightHand);
					connectArcsRightFirst(thisArms.verticalArcOuter, thisArms.horizontalArcOuter);
					if (thisArms.leftPoly) {
						addArcToPoly(thisArms.verticalArcOuter, *thisArms.leftPoly);
					}
					if (thisArms.abovePoly) {
						addArcToPoly(thisArms.horizontalArcOuter, *thisArms.abovePoly);
					}
					};
				auto continueInnerVert = [&]() {
					thisArms.verticalArcInner = aboveArms->verticalArcInner;
					};
				auto leftHorizContinueCornerOuter = [&]() {
					leftArms->horizontalArcOuter->vertices.push_back(currentVertex);
					thisArms.verticalArcInner = leftArms->horizontalArcOuter;
					};
				auto continueInnerHoriz = [&]() {
					thisArms.horizontalArcInner = leftArms->horizontalArcInner;
					};
				auto upperVertContinueCornerOuter = [&]() {
					aboveArms->verticalArcOuter->vertices.push_back(currentVertex);
					thisArms.horizontalArcInner = aboveArms->verticalArcOuter;
					};
				auto closeUpperLeftPolyOuter = [&]() {
					aboveArms->verticalArcInner->vertices.push_back(currentVertex);
					leftArms->horizontalArcInner->vertices.push_back(currentVertex);
					connectArcsLeftFirst(aboveArms->verticalArcInner, leftArms->horizontalArcInner);
					};

				//these cases are pulled from the paper cited above
				//when the upper vertical is solid, aboveArms should never be nullptr
				//when the left horizontal is solid, leftArms should never be nullptr
				switch (thisCase) {
				case (THIS_VERT_SOLID | THIS_HORIZ_SOLID | UPPER_VERT_SOLID | LEFT_HORIZ_SOLID): //case a
					closeUpperLeftPolyInner();
					upperVertContinueCornerInner();
					leftHorizContinueCornerInner();
					makeNewArcsForInnerPoly();
					break;
				case (THIS_VERT_SOLID | THIS_HORIZ_SOLID | LEFT_HORIZ_SOLID): //case b
					continueOuterHoriz();
					leftHorizContinueCornerInner();
					makeNewArcsForInnerPoly();
					break;
				case (THIS_VERT_SOLID | THIS_HORIZ_SOLID | UPPER_VERT_SOLID): //case c
					continueOuterVert();
					upperVertContinueCornerInner();
					makeNewArcsForInnerPoly();
					break;
				case (THIS_VERT_SOLID | THIS_HORIZ_SOLID): //case d
					makeNewArcsForInnerPoly();
					makeNewArcsForOuterPoly();
					break;
				case (THIS_VERT_SOLID | UPPER_VERT_SOLID | LEFT_HORIZ_SOLID): //case e
					closeUpperLeftPolyInner();
					leftHorizContinueCornerInner();
					continueInnerVert();
					break;
				case (THIS_VERT_SOLID | LEFT_HORIZ_SOLID): //case f
					leftHorizContinueCornerInner();
					leftHorizContinueCornerOuter();
					break;
				case (THIS_VERT_SOLID | UPPER_VERT_SOLID): //case g
					continueOuterVert();
					continueInnerVert();
					break;
				case (THIS_VERT_SOLID): //case h
					assert(false);
					throw std::runtime_error("impossible case in polygonization");
					break;
				case (THIS_HORIZ_SOLID | UPPER_VERT_SOLID | LEFT_HORIZ_SOLID): //case i
					closeUpperLeftPolyInner();
					continueInnerHoriz();
					upperVertContinueCornerInner();
					break;
				case (THIS_HORIZ_SOLID | LEFT_HORIZ_SOLID): //case j
					continueInnerHoriz();
					continueOuterHoriz();
					break;
				case (THIS_HORIZ_SOLID | UPPER_VERT_SOLID): //case k
					upperVertContinueCornerInner();
					upperVertContinueCornerOuter();
					break;
				case (THIS_HORIZ_SOLID): //case l
					assert(false);
					throw std::runtime_error("impossible case in polygonization");
					break;
				case (UPPER_VERT_SOLID | LEFT_HORIZ_SOLID): //case m
					closeUpperLeftPolyInner();
					closeUpperLeftPolyOuter();
					break;
				case (LEFT_HORIZ_SOLID): //case n
					assert(false);
					throw std::runtime_error("impossible case in polygonization");
					break;
				case (UPPER_VERT_SOLID): //case o
					assert(false);
					throw std::runtime_error("impossible case in polygonization");
					break;
				case (0): //case p
					//no action necessary
					break;
				}
			}
			prevRow = std::move(thisRow);
			if (row == 0) {
				continue;
			}
			for (T value : valueByFinalRow[row - 1]) {
				if (!attributes || attributeRows.contains(value)) {
					MultiPolygon thisMultiPoly = formMultiPoly(value);
					outShp.addGeometry(thisMultiPoly);
					if (!attributes) {
						outShp.back().setNumericField<T>("ID", value);
					}
					else {
						size_t attributeRow = attributeRows.at(value);
						for (const std::string& name : attributes->getAllFieldNames()) {
							switch (outShp.getFieldType(name)) {
							case FieldType::String:
								outShp.back().setStringField(name, attributes->getStringField(attributeRow, name));
								break;
							case FieldType::Real:
								outShp.back().setRealField(name, attributes->getRealField(attributeRow, name));
								break;
							case FieldType::Integer:
								outShp.back().setIntegerField(name, attributes->getIntegerField(attributeRow, name));
								break;
							}
						}
					}
				}
				allPolygons.erase(value);
			}
		}

		return outShp;
	}

	//as mosaic below, but no safety checks are performed to ensure consistent alignment
	template<class T, class VALUECOMBINER>
	inline Raster<T> mosaicUnsafe(const std::vector<Raster<T>*>& rasters, VALUECOMBINER combiner) {
		if (rasters.size() == 0) {
            throw std::invalid_argument("No rasters provided to mosaicUnsafe function");
		}
		if (!rasters[0]) {
			throw std::invalid_argument("Null raster provided to mosaicUnsafe function");
        }
        Alignment outAlign = *rasters[0];
		for (size_t i = 1; i < rasters.size(); ++i) {
			if (!rasters[i]) {
				continue;
            }
			outAlign = extendAlignment(outAlign, *rasters[i], SnapType::near);
        }
        Raster<T> outRaster{ outAlign };
		for (Raster<T>* r : rasters) {
			if (!r) {
				continue;
            }
			for (cell_t cell : CellIterator(outRaster, *r, SnapType::near)) {
                coord_t x = outRaster.xFromCellUnsafe(cell);
                coord_t y = outRaster.yFromCellUnsafe(cell);
                cell_t rCell = r->cellFromXYUnsafe(x, y);
                auto outV = outRaster.atCellUnsafe(cell);
				auto rV = r->atCellUnsafe(rCell);
				if (!rV.has_value()) {
					continue;
				}
				if (!outV.has_value()) {
					outV.has_value() = true;
					outV.value() = rV.value();
				}
				else {
					outV = combiner(outV, rV);
				}
			}
		}
		return outRaster;
	}

	//returns a raster whose extent is the union of the extents of the input rasters
    //for cells in the overlap between multiple rasters, the value is determined by the VALUECOMBINER function
    //VALUECOMBINER should be a callable with the signature std::optional<T> func(std::optional<T>, std::optional<T>)
    //when VALUECOMBINER is called, the first argument is the current value in the output raster, and the second argument is the value from one of the input rasters
    //thus, only combiners that make sense over streaming data will work correctly here
    //however, it is guaranteed that the values will be fed in in the same order as the rasters you provide, with NoData values skipped
	//throws an error unless the rasters have consistent alignments (same origin, resolution, and CRS, within floating point rounding error)
    //also throws an error if the input vector is empty
	template<class T, class VALUECOMBINER>
	inline Raster<T> mosaic(const std::vector<Raster<T>*>& rasters, VALUECOMBINER combiner) {
		if (rasters.empty() || !rasters[0]) {
			throw std::invalid_argument("No initial raster provided to mosaic function");
		}

		for (size_t i = 1; i < rasters.size(); ++i) {
			if (!rasters[i]) {
				continue;
			}

			if (!rasters[0]->consistentAlignment(*rasters[i])) {
				throw AlignmentMismatchException("Alignment mismatch in mosaic function");
			}
		}

		return mosaicUnsafe(rasters, combiner);
	}

    //as mosaicinside below, but no safety checks are performed to ensure consistent alignment
    template<class T>
	inline Raster<T> mosaicInsideUnsafe(const std::vector<Raster<T>*>& rasters) {
		if (rasters.size() == 0) {
			throw std::invalid_argument("No rasters provided to mosaicUnsafe function");
		}
		if (!rasters[0]) {
			throw std::invalid_argument("Null raster provided to mosaicUnsafe function");
		}
		Alignment outAlign = *rasters[0];
		for (size_t i = 1; i < rasters.size(); ++i) {
			if (!rasters[i]) {
				continue;
			}
			outAlign = extendAlignment(outAlign, *rasters[i], SnapType::near);
		}
		Raster<T> outRaster{ outAlign };
		Raster<int> bestDist{ outAlign };
		for (cell_t cell : CellIterator(bestDist)) {
            auto distv = bestDist.atCellUnsafe(cell);
			distv.has_value() = true;
            distv.value() = std::numeric_limits<int>::lowest();
		}

		for (Raster<T>* r : rasters) {
			if (!r) continue;
			for (cell_t cell : CellIterator(outRaster, *r, SnapType::near)) {
				coord_t x = outRaster.xFromCellUnsafe(cell);
				coord_t y = outRaster.yFromCellUnsafe(cell);
				cell_t rCell = r->cellFromXYUnsafe(x, y);
				auto v = r->atCellUnsafe(rCell);
				if (!v.has_value()) continue;

				rowcol_t rRow = r->rowFromCellUnsafe(rCell);
				rowcol_t rCol = r->colFromCellUnsafe(rCell);
				int distToEdge = std::min({ rRow, r->nrow() - 1 - rRow, rCol, r->ncol() - 1 - rCol });

				auto bestDistV = bestDist.atCellUnsafe(cell);
				auto outV = outRaster.atCellUnsafe(cell);
				if (distToEdge > bestDistV.value() || !outV.has_value()) {
					bestDistV.value() = distToEdge;
					outV.has_value() = true;
					outV.value() = v.value();
				}
			}
		}
		return outRaster;
	}

	//mosaics the input rasters
	//as mosaic, above, but in vells of overlap, the value is pulled from the raster for which the cell is furthest from the edge of that raster
	template<class T>
	inline Raster<T> mosaicInside(const std::vector<Raster<T>*>& rasters) {
		if (rasters.empty() || !rasters[0]) {
			throw std::invalid_argument("No initial raster provided to mosaicInside function");
		}

		for (size_t i = 1; i < rasters.size(); ++i) {
			if (!rasters[i]) {
				continue;
			}

			if (!rasters[0]->consistentAlignment(*rasters[i])) {
				throw AlignmentMismatchException("Alignment mismatch in mosaicInside function");
			}
		}

		return mosaicInsideUnsafe(rasters);
	}

    template<class T>
	inline std::optional<T> firstCombiner(std::optional<T> a, std::optional<T> b) {
		if (a.has_value()) {
			return a;
		}
		return b;
		}

	template<class T>
	inline std::optional<T> maxCombiner(std::optional<T> a, std::optional<T> b) {
		if (!a.has_value()) {
			return b;
		}
		if (!b.has_value()) {
			return a;
		}
		return std::max(a.value(), b.value());
	}

	namespace detail {
		//helper function for euclidean distance transform
		//returns a 'half' EDT, meaning it only considers true pixels which are on the same row or above the current pixel
		//the values of the raster are in squared pixel units
		template<class T, class PRED>
		inline Raster<coord_t> halfEDT(const Raster<T>& in, const PRED& predicate) {
			//This algorithm is lifted from https://www.researchgate.net/profile/Heinz_Breu/publication/3192421_Linear_Time_Euclidean_Distance_Transform_Algorithms/links/54eca0fe0cf27fbfd771295e.pdf
			//My comments will refer to the notation in that article for brevity
			//This function performs the half-EDT laid out in full in that article

			Raster<CoordXY> candidates{ (Alignment)in }; //the candidate pixels for the voronoi cells of each row. Each row of the xtensor refers to Candidates_r for that row.
			//A missing value means that Candidates_r has no candidate corresponding to that column, and will be skipped over in the actual implementation

			for (rowcol_t row = 0; row < candidates.nrow(); ++row) {
				for (rowcol_t col = 0; col < candidates.ncol(); ++col) { //Initializing candidates
					auto v = in.atRCUnsafe(row, col);
					auto vcandidate = candidates.atRCUnsafe(row, col);
					bool feature = v.has_value() && predicate(v.value());
					if (feature) { //canopy on the row in question is always a candidate
						vcandidate.has_value() = true;
						vcandidate.value() = CoordXY{ (coord_t)col, (coord_t)row };
					}
					else {
						if (row == 0) { //candidates_0 is special cased
							vcandidate.has_value() = false;
						}
						else {
							vcandidate.has_value() = candidates.atRCUnsafe(row - 1, col).has_value();
							vcandidate.value() = candidates.atRCUnsafe(row - 1, col).value();
						}
					}
				}
			}

			std::vector<std::deque<CoordXY>> L{}; //L from the paper. Each element of the vector corresponds to L_r for a given row.
			//The stacks represent the actual voronoi cells intersection row r, once the initialization is complete

			auto remove = [](CoordXY u, CoordXY v, CoordXY w, rowcol_t r) { //remove function from the linked paper. Returns true if candidates u and w force v out of the final list
				auto lhs = (w.x - v.x) * (v.x * v.x - u.x * u.x - 2 * r * (v.y - u.y) + v.y * v.y - u.y * u.y);
				auto rhs = (v.x - u.x) * (w.x * w.x - v.x * v.x - 2 * r * (w.y - v.y) + w.y * w.y - v.y * v.y);
				return lhs >= rhs;
				};

			for (rowcol_t row = 0; row < candidates.nrow(); ++row) {
				L.push_back(std::deque<CoordXY>{});
				std::vector<CoordXY> this_cand{}; //switching to a candidates without all the empty slots which were just used to make populating candidates easier
				for (rowcol_t col = 0; col < in.ncol(); ++col) {
                    auto vcandidate = candidates.atRCUnsafe(row, col);
					if (vcandidate.has_value()) {
						this_cand.push_back(vcandidate.value());
					}
				}
				if (this_cand.size() <= 2) { //no need to remove any points, just copy this_cand to L and move on
					for (rowcol_t i = 0; i < this_cand.size(); ++i) {
						L[row].push_front(this_cand[i]);
					}
					continue;
				}
				L[row].push_front(this_cand[0]);
				L[row].push_front(this_cand[1]);
				//This weird loop is copied directly from the linked article
				for (rowcol_t l = 2; l < this_cand.size(); ++l) {
					CoordXY w = this_cand[l];
					CoordXY l_k = L[row][0];
					CoordXY l_k_1 = L[row][1];
					while (L[row].size() >= 2) {
						CoordXY l_k = L[row][0];
						CoordXY l_k_1 = L[row][1];
						if (remove(l_k_1, l_k, w, row)) {
							L[row].pop_front();
						}
						else {
							break;
						}
					}
					L[row].push_front(w);
				}
			}

			Raster<coord_t> distsq{ (Alignment)in }; //holds the squared distance to the nearest neighbor
			for (rowcol_t row = 0; row < in.nrow(); ++row) {
				//because the stack was filled left-to-right, it will be emptied right-to-left, so columns needs to be looped over from the right
				if (L[row].size() == 0) { //according to this half-EDT, no canopy exists, so set the distance to nearest canopy to be the max possible. The other half-EDT might find canopy though
					for (rowcol_t col = 0; col < in.ncol(); ++col) {
						if (in.atRCUnsafe(row, col).has_value()) {
							distsq.atRCUnsafe(row, col).has_value() = true;
							distsq.atRCUnsafe(row, col).value() = std::numeric_limits<coord_t>::max();
						}
					}
					continue;
				}
				rowcol_t col = in.ncol() - 1;
				CoordXY currentcell = L[row][0];
				L[row].pop_front();
				while (L[row].size() > 0) { //once you're on the last cell, all remaining pixels will belong to that cell
					CoordXY nextcell = L[row][0];
					double midx = (currentcell.x + nextcell.x) / 2;
					double boundary = 0;
					if (currentcell.y == nextcell.y) { //points are horizontal, so the perpindicular line is vertical
						boundary = midx;
					}
					else {
						double midy = (currentcell.y + nextcell.y) / 2;
						double slope = -1 * (currentcell.x - nextcell.x) / (currentcell.y - nextcell.y);
						//point-slope line equation is y-midy = slope*(x-midx)
						//plug in y = row and solve for x
						//x = (row-midy) / slope + midx
						boundary = (row - midy) / slope + midx;
					}
					while (col >= boundary && col >= 0) { // move leftwards until you cross the boundary, at which point you're in the next voronoi cell
						if (in.atRCUnsafe(row,col).has_value()) {
							distsq.atRCUnsafe(row,col).has_value() = true;
							double xdist = currentcell.x - col;
							double ydist = currentcell.y - row;
							distsq.atRCUnsafe(row,col).value() = xdist * xdist + ydist * ydist;
						}
						--col;
					}
					currentcell = nextcell;
					L[row].pop_front();
				}
				//We're now in the final voronoi cell and can just assign distance to all remaining pixels
				while (col >= 0) {
					if (in.atRCUnsafe(row, col).has_value()) {
						distsq.atRCUnsafe(row, col).has_value() = true;
						double xdist = currentcell.x - col;
						double ydist = currentcell.y - row;
						distsq.atRCUnsafe(row, col).value() = xdist * xdist + ydist * ydist;
					}
					--col;
				}
			}

			return distsq;
		}

		template<class T>
		inline Raster<T> flipRasterVertically(const Raster<T>& in) {
			Raster<T> out{ (Alignment)in };
			for (rowcol_t row = 0; row < in.nrow(); ++row) {
				rowcol_t outRow = in.nrow() - 1 - row;
				for (rowcol_t col = 0; col < in.ncol(); ++col) {
					auto outv = out.atRCUnsafe(outRow, col);
                    auto inv = in.atRCUnsafe(row, col);
					outv.has_value() = inv.has_value();
					if (inv.has_value()) {
						outv.value() = inv.value();
					}
				}
			}
			return out;

		}
	}

	//PRED should be a callable with the signature bool func(const T&)
	//The output of this function is a raster with the same dimensions as the input raster
    //The values of the output raster are the Euclidean distance from each cell to the nearest cell in the input raster for which pred returns true
    //NoData and the edge of the raster are always considered 'false'
	//This function will break somewhat if the input raster has different xres and yres
	template<class T, class PRED>
	inline Raster<coord_t> euclideanDistanceTransform(const Raster<T>& in, const PRED& predicate, std::optional<LinearUnit> desiredUnits = std::nullopt) {
		//EDT only considering canopy to the north of the pixels
		Raster<coord_t> upperdist = detail::halfEDT(in, predicate);
		//EDT only considering canopy to the south of the pixels
        Raster<coord_t> lowerdist = detail::flipRasterVertically(detail::halfEDT(detail::flipRasterVertically(in), predicate));

        Raster<coord_t> out{ (Alignment)in };

        //from pixel units to desired units
		coord_t convFactor = (in.xres() + in.yres()) / 2;
        convFactor = LinearUnitConverter(in.crs().getXYLinearUnits(), desiredUnits).convertOne(convFactor);

		for (rowcol_t row = 0; row < in.nrow(); ++row) {
			for (rowcol_t col = 0; col < in.ncol(); ++col) {
				if (in.atRCUnsafe(row, col).has_value()) {
                    auto upperv = upperdist.atRCUnsafe(row, col);
                    auto lowerv = lowerdist.atRCUnsafe(row, col);
                    auto outv = out.atRCUnsafe(row, col);
					if (upperv.has_value() && !lowerv.has_value()) {
						outv.has_value() = true;
                        outv.value() = sqrt(upperv.value()) * convFactor;
					}
					if (lowerv.has_value() && !upperv.has_value()) {
						outv.has_value() = true;
						outv.value() = sqrt(lowerv.value()) * convFactor;
                    }
					if (upperv.has_value() && lowerv.has_value()) {
						outv.has_value() = true;
						outv.value() = sqrt(std::min(upperv.value(), lowerv.value())) * convFactor;
					}
				}
			}
		}
		return out;
	}

	//returns a raster with the same dimensions as the input
	//each cell is labeled with a patch number
    //connected cells with the same value in the input raster are given the same patch number in the output raster
	template<class T>
	inline Raster<cell_t> connectedComponents(const Raster<T>& in, bool eightDirections) {
		//using union-find
		Raster<cell_t> parents{ (Alignment)in };
        Raster<cell_t> clumpSizes{ (Alignment)in };
		auto findAncestor = [&](cell_t startCell)->cell_t {
			std::vector<cell_t> toChange;
			cell_t current = startCell;
			while (true) {
				auto parentV = parents.atCellUnsafe(current);
				if (parentV.value() == current) {
					break;
				}
				toChange.push_back(current);
				current = parentV.value();
			}
			for (cell_t c : toChange) {
				parents.atCellUnsafe(c).value() = current;
			}
			return current;
			};
		auto doUnion = [&](cell_t cellA, cell_t cellB) {
			cell_t parentA = findAncestor(cellA);
			cell_t parentB = findAncestor(cellB);
			if (parentA == parentB) {
				return;
			}
			//union by size
			auto sizeA = clumpSizes.atCellUnsafe(parentA);
			auto sizeB = clumpSizes.atCellUnsafe(parentB);
			if (sizeA.value() >= sizeB.value()) {
				parents.atCellUnsafe(parentB).value() = parentA;
				sizeA.value() += sizeB.value();
			}
			else {
				parents.atCellUnsafe(parentA).value() = parentB;
				sizeB.value() += sizeA.value();
			}
            };

		for (cell_t cell : CellIterator(in)) {
			auto inv = in.atCellUnsafe(cell);
			auto parentv = parents.atCellUnsafe(cell);
			auto clumpv = clumpSizes.atCellUnsafe(cell);
			if (inv.has_value()) {
				parentv.has_value() = true;
				parentv.value() = cell;
				clumpv.has_value() = true;
				clumpv.value() = 1;
			}
		}

		for (rowcol_t row = 0; row < in.nrow(); ++row) {
			for (rowcol_t col = 0; col < in.ncol(); ++col) {
				cell_t thisCell = in.cellFromRowColUnsafe(row, col);
				auto thisV = in.atCellUnsafe(thisCell);
				if (!thisV.has_value()) {
					continue;
				}
				//check left
				if (col > 0) {
					cell_t leftCell = in.cellFromRowColUnsafe(row, col - 1);
					auto leftV = in.atCellUnsafe(leftCell);
					if (leftV.has_value() && leftV.value() == thisV.value()) {
						doUnion(thisCell, leftCell);
					}
				}
				//check above
				if (row > 0) {
					cell_t aboveCell = in.cellFromRowColUnsafe(row - 1, col);
					auto aboveV = in.atCellUnsafe(aboveCell);
					if (aboveV.has_value() && aboveV.value() == thisV.value()) {
						doUnion(thisCell, aboveCell);
					}
				}
				if (eightDirections) {
					//check above-left
					if (row > 0 && col > 0) {
						cell_t aboveLeftCell = in.cellFromRowColUnsafe(row - 1, col - 1);
						auto aboveLeftV = in.atCellUnsafe(aboveLeftCell);
						if (aboveLeftV.has_value() && aboveLeftV.value() == thisV.value()) {
							doUnion(thisCell, aboveLeftCell);
						}
					}
					//check above-right
					if (row > 0 && col < in.ncol() - 1) {
						cell_t aboveRightCell = in.cellFromRowColUnsafe(row - 1, col + 1);
						auto aboveRightV = in.atCellUnsafe(aboveRightCell);
						if (aboveRightV.has_value() && aboveRightV.value() == thisV.value()) {
							doUnion(thisCell, aboveRightCell);
						}
					}
				}
			}
        }

		for (cell_t cell : CellIterator(parents)) {
			if (parents[cell].has_value()) {
				parents[cell].value() = findAncestor(cell);
			}
		}

        return parents;
	}

	//replaces all non-NA cells in r which are NA in mask, with whatever value is closest in r
	//lookdist is the maximum distance to look for a value, in cells. The window searched is square, not circular
    //if no value is found within lookdist, the cell remains NA
	template<class S, class T>
	inline Raster<T> nibble(const Raster<T>& r, const Raster<S>& mask) {
		if (!r.isSameAlignment(mask)) {
			throw AlignmentMismatchException("Alignment mismatch in nibble function");
		}

		Raster<T> out{ (Alignment)r };
		std::queue<std::tuple<rowcol_t, rowcol_t>> q;

		for (rowcol_t row = 0; row < r.nrow(); ++row) {
			for (rowcol_t col = 0; col < r.ncol(); ++col) {
				auto rv = r.atRCUnsafe(row, col);
				auto maskv = mask.atRCUnsafe(row, col);
				auto outv = out.atRCUnsafe(row, col);

				if (!rv.has_value()) {
					// Supposed to be NA
					outv.has_value() = false;
				}
				else if (maskv.has_value()) {
					// Don't need correction
					outv.has_value() = true;
					outv.value() = rv.value();
					q.emplace(row, col); // Seed BFS from these cells
				}
				else {
					// Excised, needs refill
					outv.has_value() = false;
				}
			}
		}

		while (!q.empty()) {
			auto [row, col] = q.front();
			q.pop();
			auto outv = out.atRCUnsafe(row, col);

			constexpr size_t budgedirections = 4;
			const static rowcol_t rowBudge[budgedirections] = { -1, 1, 0, 0 };
			const static rowcol_t colBudge[budgedirections] = { 0, 0, -1, 1 };
			for (int d = 0; d < budgedirections; ++d) {
				rowcol_t thisrow = row + rowBudge[d];
				rowcol_t thiscol = col + colBudge[d];
				if (thisrow < 0 || thisrow >= r.nrow() || thiscol < 0 || thiscol >= r.ncol()) continue;
				auto noutv = out.atRCUnsafe(thisrow, thiscol);
				auto nrv = r.atRCUnsafe(thisrow, thiscol);
				auto nmaskv = mask.atRCUnsafe(thisrow, thiscol);

				// Only fill excised cells (NA in mask, non-NA in r)
				if (nrv.has_value() && !nmaskv.has_value() && !noutv.has_value()) {
					noutv.has_value() = true;
					noutv.value() = outv.value();
					q.emplace(thisrow, thiscol);
				}
			}
		}

		return out;
	}

	template<class T, class Z>
	inline std::unordered_map<Z, T> zonalSum(const Raster<T>& values, const Raster<Z>& zones) {
		if (!values.isSameAlignment(zones)) {
			throw AlignmentMismatchException("Alignment mismatch in zonalSum function");
		}
		std::unordered_map<Z, T> outSums{};
		for (cell_t cell : CellIterator(values)) {
			auto valueV = values.atCellUnsafe(cell);
			auto zoneV = zones.atCellUnsafe(cell);
			if (valueV.has_value() && zoneV.has_value()) {
				outSums[zoneV.value()] += valueV.value();
			}
		}
		return outSums;
	}

	template<class T, class Z>
	inline std::unordered_map<Z, size_t> zonalCount(const Raster<T>& values, const Raster<Z>& zones) {
		if (!values.isSameAlignment(zones)) {
			throw AlignmentMismatchException("Alignment mismatch in zonalCount function");
		}
		std::unordered_map<Z, size_t> outCounts{};
		for (cell_t cell : CellIterator(values)) {
			auto valueV = values.atCellUnsafe(cell);
			auto zoneV = zones.atCellUnsafe(cell);
			if (valueV.has_value() && zoneV.has_value()) {
				outCounts[zoneV.value()] += 1;
			}
		}
		return outCounts;
	}

	template<class T, class Z>
	inline std::unordered_map<Z, T> zonalMean(const Raster<T>& values, const Raster<Z>& zones) {
		if (!values.isSameAlignment(zones)) {
			throw AlignmentMismatchException("Alignment mismatch in zonalMean function");
		}
		std::unordered_map<Z, T> outSums{};
		std::unordered_map<Z, size_t> outCounts{};
		for (cell_t cell : CellIterator(values)) {
			auto valueV = values.atCellUnsafe(cell);
			auto zoneV = zones.atCellUnsafe(cell);
			if (valueV.has_value() && zoneV.has_value()) {
				outSums[zoneV.value()] += valueV.value();
				outCounts[zoneV.value()] += 1;
			}
		}
		std::unordered_map<Z, T> outMeans{};
		for (const auto& [zone, sum] : outSums) {
			outMeans[zone] = sum / static_cast<T>(outCounts[zone]);
		}
		return outMeans;
    }

	//azimuth and elevation should both be in degrees
	template<class T>
	inline Raster<metric_t> hillshadeVisualization(const Raster<T>& r, double azimuth, double elevation,
		const LinearUnitConverter& zToXY) {
		azimuth = (360 - azimuth + 90) * M_PI / 180.0;
		elevation = (90 - elevation) * M_PI / 180.0;

		Raster<metric_t> hillshade((Alignment)r);
		for (rowcol_t col = 1; col < r.ncol() - 1; ++col) {
			rowcol_t colleft = col - 1;
			rowcol_t colright = col + 1;
			for (rowcol_t row = 1; row < r.nrow() - 1; ++row) {
				if (!r.atRCUnsafe(row, col).has_value()) {
					continue;
				}
				rowcol_t rowabove = std::max(row - 1, 0);
				rowcol_t rowbelow = std::min(row + 1, r.nrow() - 1);
				if (!r.atRCUnsafe(rowabove, col).has_value() ||
					!r.atRCUnsafe(rowbelow, col).has_value() ||
					!r.atRCUnsafe(row, colleft).has_value() ||
					!r.atRCUnsafe(row, colright).has_value()
					) {
					continue;
				}

				double slopeX = zToXY(static_cast<double>(r.atRCUnsafe(row, colright).value()) - static_cast<double>(r.atRCUnsafe(row, colleft).value())) / (2.0 * r.xres());
				double slopeY = zToXY(static_cast<double>(r.atRCUnsafe(rowbelow, col).value()) - static_cast<double>(r.atRCUnsafe(rowabove, col).value())) / (2.0 * r.yres());

				double aspect = std::atan2(slopeY, -slopeX);
				double slopeMagnitude = std::atan(std::sqrt(slopeX * slopeX + slopeY * slopeY));
				double hillshadeValue = 255.0 * (std::cos(elevation) * std::cos(slopeMagnitude) + std::sin(elevation) * std::sin(slopeMagnitude) * std::cos(azimuth - aspect));
				hillshadeValue = std::max(hillshadeValue, 0.0);
				hillshade.atRCUnsafe(row, col).value() = static_cast<metric_t>(hillshadeValue);
				hillshade.atRCUnsafe(row, col).has_value() = true;
			}
		}
		return hillshade;
	}
}

#endif