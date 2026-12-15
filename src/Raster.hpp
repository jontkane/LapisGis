#pragma once
#ifndef lapis_raster_h
#define lapis_raster_h

#include"gis_pch.hpp"
#include"Alignment.hpp"
#include"Vector.hpp"
#include"dtm.hpp"
#include"RasterData.hpp"

namespace lapis {

	enum class ExtractMethod {
		near, bilinear
	};

	template<class T>
	class MultiBandRaster;

	template<class T>
	class Raster : public Alignment {
	public:

		friend class MultiBandRaster<T>;

		Raster() : Alignment(), _data() {}
		virtual ~Raster() noexcept = default;

		//creates a raster from the given alignment, and fills it with missing values
		explicit Raster(const Alignment& a) : Alignment(a) {
            _data = RasterData<T>(ncell());
		}

		//Constructs a raster from a GDAL-readable file.
		Raster(const std::string& filename, const int band = 1);

		//Constructs a raster from a GDAL-readable file, while only reading data that falls within the specified extent
		Raster(const std::string& filename, const Extent& e, SnapType snap, const int band = 1);

		//Constructs a raster from a GDAL-readable file. The CRS of the file is ignored, and the resulting object has the provided CRS.
		Raster(const std::string& filename, const CoordRef& crs, const int band = 1);

        //Constructs a raster from a GDAL-readable file, while only reading data that falls within the specified extent.
		//The CRS of the file is ignored, and the resulting object has the provided CRS.
		//The extent must have the same crs as the provided crs.
        Raster(const std::string& filename, const CoordRef& crs, const Extent& e, SnapType snap, const int band = 1);

		//disallow copy and move constructors from rasters with different templates. This will call the Raster(const Alignment& a) signature, which is very confusing
		//by deleting them, that just won't even compile--do an explicit cast to Alignment if you want that behavior
		template<class S>
		Raster(const Raster<S>& r) = delete;
		template<class S>
		Raster(Raster<S>&& r) = delete;
		template<class S>
		Raster<T>& operator=(const Raster<S>& r) = delete;
		template<class S>
		Raster<T>& operator=(Raster<S>&& r) = delete;

		Raster(const Raster<T>& r) = default;
		Raster(Raster<T>&& r) noexcept {
			*this = std::move(r);
		}
		Raster<T>& operator=(const Raster<T>& r) = default;
		Raster<T>& operator=(Raster<T>&& r) noexcept {
            if (this == &r) {
                return *this;
            }
			_data = std::move(r._data);
			_crs = std::move(r._crs);
			_xmin = r._xmin; r._xmin = 0;
			_xmax = r._xmax; r._xmax = 0;
			_ymin = r._ymin; r._ymin = 0;
			_ymax = r._ymax; r._ymax = 0;
			_xres = r._xres; r._xres = 1;
			_yres = r._yres; r._yres = 1;
			_ncol = r._ncol; r._ncol = 0;
			_nrow = r._nrow; r._nrow = 0;
			return *this;
		}

		//Methods to access values. As usual, operator[] does no bounds checking. The other three do check.
		auto atCell(const cell_t cell) {
			_checkCell(cell);
			return (*this)[cell];
		}
		auto atRC(const rowcol_t row, const rowcol_t col) {
			return (*this)[cellFromRowCol(row, col)];
		}
		auto atXY(const coord_t x, const coord_t y) {
			return (*this)[cellFromXY(x, y)];
		}

		const auto atCell(const cell_t cell) const {
			_checkCell(cell);
			return (*this)[cell];
		}
		const auto atRC(const rowcol_t row, const rowcol_t col) const {
			return (*this)[cellFromRowCol(row, col)];
		}
		const auto atXY(const coord_t x, const coord_t y) const {
			return (*this)[cellFromXY(x, y)];
		}


		//Versions of atRC, and atXY that don't bother with bounds checking, and thus have minimal overhead
		//only use if you're completely confident that you don't need bounds checking
		auto atRCUnsafe(const rowcol_t row, const rowcol_t col) {
			return (*this)[cellFromRowColUnsafe(row, col)];
		}
		const auto atRCUnsafe(const rowcol_t row, const rowcol_t col) const {
			return (*this)[cellFromRowColUnsafe(row, col)];
		}
		auto atXYUnsafe(const coord_t x, const coord_t y) {
			return (*this)[cellFromRowColUnsafe(rowFromYUnsafe(y), colFromXUnsafe(x))];
		}
		const auto atXYUnsafe(const coord_t x, const coord_t y) const {
			return (*this)[cellFromRowColUnsafe(rowFromYUnsafe(y), colFromXUnsafe(x))];
		}
		const auto operator[](const cell_t cell) const {
			return _data[cell];
		}
		auto operator[](const cell_t cell) {
			return _data[cell];
		}
		auto atCellUnsafe(const cell_t cell) {
			return _data[cell];
		}
		const auto atCellUnsafe(const cell_t cell) const {
			return _data[cell];
		}

		//This function is similar to atXY, but returns nodata if the point is outside of the extent
		//In addition, you can specify an extraction method:
		//near uses nearest neighbor, and bilinear does a bilinear interpolation of the four nearest points
		//bilinear extraction will do its best as long as one of the four points has data, but will return nodata if the point is entirely outside of the extent
		//The interpolation is done using the math of the T type, so bilinear interpolations of integral types may produce unintuitive results
		std::optional<T> extract(const coord_t x, const coord_t y, const ExtractMethod method) const {
			if (ncell() == 0 || !contains(x, y)) {
				return std::nullopt;
			}
			if (method == ExtractMethod::near) {
				//we just checked the bounds a few lines up so unsafe is okay
				return atXYUnsafe(x, y);
                }
			if (method == ExtractMethod::bilinear) {
				rowcol_t colToLeft = (rowcol_t)std::floor((x - xmin() - xres() / 2) / xres());
				rowcol_t rowAbove = (rowcol_t)std::floor((ymax() - y - yres() / 2) / yres());

				//in this case, we explicitly want the behavior where we do the math even if the value is out of bounds
				coord_t xToLeft = xFromColUnsafe(colToLeft);
				coord_t xToRight = xToLeft + _xres;
				coord_t yAbove = yFromRowUnsafe(rowAbove);
				coord_t yBelow = yAbove - _yres;

				auto ll = extract(xToLeft, yBelow, ExtractMethod::near);
				auto lr = extract(xToRight, yBelow, ExtractMethod::near);
				auto ul = extract(xToLeft, yAbove, ExtractMethod::near);
				auto ur = extract(xToRight, yAbove, ExtractMethod::near);

				auto linearInterp = [](const coord_t lowcoord, const coord_t highcoord, const coord_t thiscoord,
					const std::optional<T> lowvalue, const std::optional<T> highvalue)
					->std::optional<T> {

					coord_t interp;
					if (lowvalue.has_value() && highvalue.has_value()) {
						interp = (highcoord - thiscoord) / (highcoord - lowcoord) * lowvalue.value() + (thiscoord - lowcoord) / (highcoord - lowcoord) * highvalue.value();
					}
					else if (lowvalue.has_value() && !highvalue.has_value()) {
						interp = (coord_t)lowvalue.value();
					}
					else if (!lowvalue.has_value() && highvalue.has_value()) {
						interp = (coord_t)highvalue.value();
					}
					else {
						return std::nullopt;
					}
					return std::optional<T>(static_cast<T>(interp));
				};

				//linear interp between 
				std::optional<T> directBelow = linearInterp(xToLeft, xToRight, x, ll, lr);
				std::optional<T> directAbove = linearInterp(xToLeft, xToRight, x, ul, ur);
				return linearInterp(yBelow, yAbove, y, directBelow, directAbove);
			}
			return std::nullopt; //shouldn't ever happen but makes the compiler happy
		}

		//Writes the Raster object to the harddrive. Missing values will be replaced by naValue. It's up to the user to make sure the driver and the file extension correspond.
		//You can specify the datatype of the file, or leave it as GDT_Unknown to choose the one that corresponds to the template of the raster object.
		void writeRaster(const std::string& file, const std::string driver = "GTiff", std::optional<T> navalue = std::nullopt, GDALDataType gdt = GDT_Unknown) const;

		//This function takes another raster whose alignment is consistent with this one (same cellsize, origin, crs)
		//For any overlapping cells where this is nodata, and the other raster isn't, replaces the value with the new value
		//VALUECOMBINER is a functor that can take two Ts and return a T. In cases where both rasters have a value, the functor will be used to set the value
		//the value in this is first, and the value in other is second, so you can distinguish them if needed
		template<typename VALUECOMBINER>
		void overlay(const Raster<T>& other, const VALUECOMBINER& combiner);

		//this is similar to overlay, but instead of using a functor to decide the new value, the value is taken from whichever raster the cell is further from the edge of
		//this is useful for combining two rasters that should be equal normally, but have edge effects
		void overlayInside(const Raster<T>& other);

		//returns true if has_value is true for any cell; false otherwise
		bool hasAnyValue() const;

		template<class S>
		void mask(const Raster<S>& m);

		//basic element-wise artihmetic
		template<class S>
		Raster<T>& operator+=(const Raster<S>& rhs);
		template<class S>
		Raster<T>& operator+=(const S rhs);
		template<class S>
		Raster<T>& operator-=(const Raster<S>& rhs);
		template<class S>
		Raster<T>& operator-=(const S rhs);
		template<class S>
		Raster<T>& operator*=(const Raster<S>& rhs);
		template<class S>
		Raster<T>& operator*=(const S rhs);
		template<class S>
		Raster<T>& operator/=(const Raster<S>& rhs);
		template<class S>
		Raster<T>& operator/=(const S rhs);

		auto begin() { return _data.begin(); }
		auto end() { return _data.end(); }
		auto begin() const { return _data.begin(); }
		auto end() const { return _data.end(); }

        RasterData<T>& data() { return _data; }
        const RasterData<T>& data() const { return _data; }

		void maskByVector(const VectorDataset<Polygon>& vect) {
			_maskByVector<Polygon>(vect);
		}
		void maskByVector(const VectorDataset<MultiPolygon>& vect) {
			_maskByVector<MultiPolygon>(vect);
		}

		void maskByPolygon(const Polygon& polygon) {
			if (!polygon.crs().isConsistentHoriz(crs())) {
				throw CRSMismatchException("CRS mismatch in maskByPolygon");
			}
            Extent polyExt = polygon.boundingBox();
			for (cell_t cell : CellIterator(*this)) {
				coord_t x = xFromCellUnsafe(cell);
                coord_t y = yFromCellUnsafe(cell);
                auto v = atCellUnsafe(cell);
				if (!polyExt.contains(x, y)) {
					v.has_value() = false;
				}
				else if (!polygon.containsPoint(x, y)) {
					v.has_value() = false;
                }
			}
		}
		void maskByMultiPolygon(const MultiPolygon& multipolygon) {
            if (!multipolygon.crs().isConsistentHoriz(crs())) {
				throw CRSMismatchException("CRS mismatch in maskByMultiPolygon");
			}
			Extent multiPolyExt = multipolygon.boundingBox();
			for (cell_t cell : CellIterator(*this)) {
				coord_t x = xFromCellUnsafe(cell);
				coord_t y = yFromCellUnsafe(cell);
				auto v = atCellUnsafe(cell);
				if (!multiPolyExt.contains(x, y)) {
					v.has_value() = false;
				}
				else if (!multipolygon.containsPoint(x, y)) {
					v.has_value() = false;
				}
            }
		}

		bool dataOverlapsPolygon(const Polygon& polygon) const {
			Polygon copy;
			const Polygon* use = &polygon;
			if (!polygon.crs().isConsistentHoriz(crs())) {
                copy = polygon;
				copy.projectInPlace(crs());
                use = &copy;
			}
            Extent polyExt = use->boundingBox();
			for (cell_t cell : CellIterator(*this, polyExt, SnapType::out)) {
                auto v = atCellUnsafe(cell);
				if (!v.has_value()) {
					continue;
				}
				coord_t x = xFromCellUnsafe(cell);
                coord_t y = yFromCellUnsafe(cell);
                if (!polyExt.contains(x, y)) {
					continue;
				}
				if (use->containsPoint(x, y)) {
					return true;
				}
			}
			return false;
		}
		bool dataOverlapsMultiPolygon(const MultiPolygon& multipolygon) const {
			MultiPolygon copy;
			const MultiPolygon* use = &multipolygon;
			if (!multipolygon.crs().isConsistentHoriz(crs())) {
                copy = multipolygon;
				copy.projectInPlace(crs());
                use = &copy;
			}
            Extent multiPolyExt = use->boundingBox();
			for (cell_t cell : CellIterator(*this, multiPolyExt, SnapType::out)) {
				auto v = atCellUnsafe(cell);
				if (!v.has_value()) {
					continue;
				}
				coord_t x = xFromCellUnsafe(cell);
				coord_t y = yFromCellUnsafe(cell);
				if (!multiPolyExt.contains(x, y)) {
					continue;
				}
				if (use->containsPoint(x, y)) {
					return true;
				}
			}
			return false;
        }

	private:
		mutable RasterData<T> _data;

		static GDALDataType GDT() {
			if (std::is_same<T, double>::value) {
				return GDT_Float64;
			}
			if (std::is_same<T, float>::value) {
				return GDT_Float32;
			}
			if (std::is_same<T, std::int16_t>::value) {
				return GDT_Int16;
			}
			if (std::is_same<T, std::int32_t>::value) {
				return GDT_Int32;
			}
			if (std::is_same<T, std::int64_t>::value) {
				return GDT_Int64;
			}
			if (std::is_same<T, std::uint16_t>::value) {
				return GDT_UInt16;
			}
			if (std::is_same<T, std::uint32_t>::value) {
				return GDT_UInt32;
			}
			if (std::is_same<T, std::uint64_t>::value) {
				return GDT_UInt64;
			}
			if constexpr (std::is_same_v<T, std::uint8_t>) {
				return GDT_Byte;
			}
			if constexpr (std::is_same_v<T, std::int8_t>) {
				return GDT_Int8;
			}
			if constexpr (std::is_same_v<T, char>) {
				return std::is_signed_v<char>
					? GDT_Int8
					: GDT_Byte;
			}
			return GDT_Unknown;
		}

		template<class GEOMETRY>
		void _maskByVector(const VectorDataset<GEOMETRY>& vect);

		void _readDtmData(const std::string& file, const DtmHeader& dtm, rowcol_t startRow, rowcol_t startCol);

		void _readGdalBand(
			GDALRasterBand* band,
			rowcol_t startRow,
			rowcol_t startCol
		) {
			if (!band) {
				throw InvalidRasterFileException(
					"Unable to access raster band"
				);
			}

			if (GDT() == GDT_Unknown) {
				throw InvalidRasterFileException(
					"Unsupported raster storage type"
				);
			}

			if (ncell() == 0) {
				return;
			}

			CPLErr err = band->RasterIO(
				GF_Read,
				startCol, startRow,
				ncol(), nrow(),
				_data.value().data(),
				ncol(), nrow(),
				GDT(), 0, 0
			);

			if (err > CE_Warning) {
				throw InvalidRasterFileException(
					"Error reading raster data"
				);
			}

			bool allValid = (band->GetMaskFlags() & GMF_ALL_VALID) != 0;

			if (allValid) {
				for (cell_t cell = 0; cell < ncell(); ++cell) {
					bool valid = true;

					if constexpr (std::is_floating_point_v<T>) {
						valid = !std::isnan(_data.value()[cell]);
					}

					_data[cell].has_value() = valid;
				}

				return;
			}

			GDALRasterBand* mask = band->GetMaskBand();

			if (!mask) {
				throw InvalidRasterFileException(
					"Unable to access raster validity mask"
				);
			}

			std::vector<std::uint8_t> maskRow(ncol());

			for (rowcol_t row = 0; row < nrow(); ++row) {
				err = mask->RasterIO(
					GF_Read,
					startCol, startRow + row,
					ncol(), 1,
					maskRow.data(),
					ncol(), 1,
					GDT_Byte, 0, 0
				);

				if (err > CE_Warning) {
					throw InvalidRasterFileException(
						"Error reading raster validity mask"
					);
				}

				cell_t firstCell = cellFromRowColUnsafe(row, 0);

				for (rowcol_t col = 0; col < ncol(); ++col) {
					cell_t cell = firstCell + col;

					bool valid = maskRow[col] != 0;

					if constexpr (std::is_floating_point_v<T>) {
						valid = valid && !std::isnan(_data.value()[cell]);
					}

					_data[cell].has_value() = valid;
				}
			}
		}
	};

	template<class T>
	inline bool operator==(const Raster<T>& lhs, const Raster<T>& rhs) {
		bool equal = true;
		equal = equal && ((Alignment)lhs == (Alignment)rhs);
		if (!equal) {
			return false;
		}
		for (cell_t cell = 0; cell < lhs.ncell(); ++cell) {
			equal = equal && (lhs[cell].has_value() == rhs[cell].has_value());
			if (lhs[cell].has_value() && rhs[cell].has_value()) {
				equal = equal && (lhs[cell].value() == rhs[cell].value());
			}
			if (!equal) {
				return false;
			}
		}
		return true;
	}
	template<class T>
	inline bool operator!=(const Raster<T>& lhs, const Raster<T>& rhs) {
		return !(lhs == rhs);
	}

	//Like the crop and extend functions for Alignment, but also copies in the data from the given raster to the corresponding x/y locations in the new raster
	template<class T>
	inline Raster<T> cropRaster(
		const Raster<T>& r,
		const Extent& e,
		const SnapType snap
	) {
		Alignment a = cropAlignment(r, e, snap);

		if (a.isSameAlignment(r)) {
			return r;
		}

		Raster<T> out{ a };

		cell_t outCell = 0;

		for (cell_t inCell : CellIterator(r, a, SnapType::near)) {

			auto src = r.atCellUnsafe(inCell);
			auto dst = out.atCellUnsafe(outCell);

			dst.value() = src.value();
			dst.has_value() = src.has_value();

			++outCell;
		}

		return out;
	}

	template<class T>
	inline Raster<T> extendRaster(
		const Raster<T>& r,
		const Extent& e,
		const SnapType snap
	) {

		Alignment a = extendAlignment(r, e, snap);

		if (a.isSameAlignment(r)) {
			return r;
		}

		Raster<T> out{ a };

		cell_t inCell = 0;

		for (cell_t outCell : CellIterator(out, r, SnapType::near)) {

			auto src = r.atCellUnsafe(inCell);
			auto dst = out.atCellUnsafe(outCell);

			dst.value() = src.value();
			dst.has_value() = src.has_value();

			++inCell;
		}

		assert(inCell == r.ncell());

		return out;
	}

    //equivalent to cropping by the minimum bounding rectangle of all cells that have data
    //if none of the cells have data, returns an empty raster with 0 rows and columns
	template<class T>
	inline Raster<T> trimRaster(const Raster<T>& r) {
		rowcol_t minrow = r.nrow(), maxrow = -1, mincol = r.ncol(), maxcol = -1;
		for (rowcol_t row = 0; row < r.nrow(); ++row) {
			for (rowcol_t col = 0; col < r.ncol(); ++col) {
				if (r.atRCUnsafe(row, col).has_value()) {
                    minrow = std::min(minrow, row);
                    maxrow = std::max(maxrow, row);
                    mincol = std::min(mincol, col);
                    maxcol = std::max(maxcol, col);
				}
			}
		}
		if (maxrow == -1 || maxcol == -1) {
			//no data at all
			return Raster<T>(Alignment());
		}

		Extent e(
			r.xFromColUnsafe(mincol),
			r.xFromColUnsafe(maxcol),
			r.yFromRowUnsafe(maxrow),
			r.yFromRowUnsafe(minrow),
			r.crs()
        );
        return cropRaster(r, e, SnapType::out);
	}

	//This function produces a new raster, with alignment a, where the values are what you get by extracting at the cell centers of this
	template<class T>
	Raster<T> resampleRaster(const Raster<T>& in, const Alignment& a, ExtractMethod method) {
		Raster<T> out{ a };
		const CoordTransform& transform = CoordTransformFactory::getTransform(a.crs(), in.crs());
		for (cell_t cell = 0; cell < out.ncell(); ++cell) {
			CoordXY xy = transform.transformSingleXY(out.xFromCellUnsafe(cell), out.yFromCellUnsafe(cell));
            out[cell] = in.extract(xy.x, xy.y, method);
		}
		return out;
	}
	//This is resample, but the alignment is the result of transformAlignment
	template<class T>
	Raster<T> transformRaster(const Raster<T>& in, const CoordRef& crs, ExtractMethod method) {
		if (crs.isConsistentHoriz(in.crs())) {
            Raster<T> copy{ in };
			copy.defineCRS(crs);
			return copy;
		}
		return resampleRaster(in, transformAlignment(in, crs), method);
	}

	template<class T, class S>
	inline Raster<T> operator+(Raster<T> lhs, const S rhs) {
		lhs += rhs;
		return lhs;
	}
	template<class T, class S>
	inline Raster<T> operator+(const S lhs, Raster<T> rhs) {
		for (cell_t cell = 0; cell < rhs.ncell(); ++cell) {
			rhs[cell].value() = lhs + rhs[cell].value();
		}
		return rhs;
	}
	template<class T, class S>
	inline auto operator+(const Raster<T>& lhs, const Raster<S>& rhs)->Raster<decltype(T() + S())> {
		if (!lhs.isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator+");
		}
		using outtype = decltype(T() + S());
		Raster<outtype> out{ (Alignment)lhs };
		for (cell_t cell = 0; cell < out.ncell(); ++cell) {
			out[cell].has_value() = lhs[cell].has_value() && rhs[cell].has_value();
			out[cell].value() = lhs[cell].value() + rhs[cell].value();
		}
		return out;
	}

	template<class T, class S> inline Raster<T> operator-(Raster<T> lhs, const S rhs) {
		lhs -= rhs;
		return lhs;
	}
	template<class T, class S>
	inline Raster<T> operator-(const S lhs, Raster<T> rhs) {
		for (cell_t cell = 0; cell < rhs.ncell(); ++cell) {
			rhs[cell].value() = lhs - rhs[cell].value();
		}
		return rhs;
	}
	template<class T, class S>
	inline auto operator-(const Raster<T>& lhs, const Raster<S>& rhs)->Raster<decltype(T() - S())>
	{
		if (!lhs.isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator-");
		}
		using outtype = decltype(T() - S());
		Raster<outtype> out{ (Alignment)lhs };
		for (cell_t cell = 0; cell < out.ncell(); ++cell) {
			out[cell].has_value() = lhs[cell].has_value() && rhs[cell].has_value();
			out[cell].value() = lhs[cell].value() - rhs[cell].value();
		}
		return out;
	}

	template<class T, class S>
	inline Raster<T> operator*(Raster<T> lhs, const S rhs) {
		lhs *= rhs; return lhs;
	}
	template<class T, class S>
	inline Raster<T> operator*(const S lhs, Raster<T> rhs) {
		for (cell_t cell = 0; cell < rhs.ncell(); ++cell) {
			rhs[cell].value() = lhs * rhs[cell].value();
		}
		return rhs;
	}
	template<class T, class S>
	inline auto operator*(const Raster<T>& lhs, const Raster<S>& rhs)->Raster<decltype(T()* S())> {
		if (!lhs.isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator*");
		}
		using outtype = decltype(T()* S());
		Raster<outtype> out{ (Alignment)lhs };
		for (cell_t cell = 0; cell < out.ncell(); ++cell) {
			out[cell].has_value() = lhs[cell].has_value() && rhs[cell].has_value();
			out[cell].value() = lhs[cell].value() * rhs[cell].value();
		}
		return out;
	}

	template<class T, class S>
	inline Raster<T> operator/(Raster<T> lhs, const S rhs) {
		lhs /= rhs;
		return lhs;
	}
	template<class T, class S>
	inline Raster<T> operator/(const S lhs, Raster<T> rhs) {
		for (cell_t cell = 0; cell < rhs.ncell(); ++cell) {
			if (rhs[cell].value() == 0) {
				rhs[cell].has_value() = false;
			}
			else {
				rhs[cell].value() = lhs / rhs[cell].value();
			}
		}
		return rhs;
	}
	template<class T, class S>
	inline auto operator/(const Raster<T>& lhs, const Raster<S>& rhs)->Raster<decltype(T() / S())> {
		if (!lhs.isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator/");
		}
		using outtype = decltype(T() / S());
		Raster<outtype> out{ (Alignment)lhs };
		for (cell_t cell = 0; cell < out.ncell(); ++cell) {
			if (rhs[cell].value() == 0) {
				out[cell].has_value() = false;
			}
			else {
				out[cell].has_value() = lhs[cell].has_value() && rhs[cell].has_value();
				out[cell].value() = lhs[cell].value() / rhs[cell].value();
			}
		}
		return out;
	}

	template<class T>
	inline std::ostream& operator<<(std::ostream& os, const Raster<T>& r) {
		os << "RASTER: " << typeid(T).name();
		os << (Alignment)r;
		return os;
	}

	template<class T>
	inline Raster<char> operator<(const Raster<T>& lhs, const T& rhs) {
		Raster<char> out{ (Alignment)lhs };
		for (cell_t cell : CellIterator(lhs)) {
			out[cell].has_value() = lhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs[cell].value() < rhs);
			}
		}
		return out;
    }
	template<class T>
	inline Raster<char> operator>(const Raster<T>& lhs, const T& rhs) {
		Raster<char> out{ (Alignment)lhs };
		for (cell_t cell : CellIterator(lhs)) {
			out[cell].has_value() = lhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs[cell].value() > rhs);
			}
		}
		return out;
    }
	template<class T>
	inline Raster<char> operator>=(const Raster<T>& lhs, const T& rhs) {
		Raster<char> out{ (Alignment)lhs };
		for (cell_t cell : CellIterator(lhs)) {
			out[cell].has_value() = lhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs[cell].value() >= rhs);
			}
		}
		return out;
    }
	template<class T>
	inline Raster<char> operator<=(const Raster<T>& lhs, const T& rhs) {
		Raster<char> out{ (Alignment)lhs };
		for (cell_t cell : CellIterator(lhs)) {
			out[cell].has_value() = lhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs[cell].value() <= rhs);
			}
		}
		return out;
    }

	template<class T>
	inline Raster<char> operator<(const T& lhs, const Raster<T>& rhs) {
		Raster<char> out{ (Alignment)rhs };
		for (cell_t cell : CellIterator(rhs)) {
			out[cell].has_value() = rhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs < rhs[cell].value());
			}
		}
		return out;
    }
	template<class T>
	inline Raster<char> operator>(const T& lhs, const Raster<T>& rhs) {
		Raster<char> out{ (Alignment)rhs };
		for (cell_t cell : CellIterator(rhs)) {
			out[cell].has_value() = rhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs > rhs[cell].value());
			}
		}
		return out;
    }
	template<class T>
	inline Raster<char> operator>=(const T& lhs, const Raster<T>& rhs) {
		Raster<char> out{ (Alignment)rhs };
		for (cell_t cell : CellIterator(rhs)) {
			out[cell].has_value() = rhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs >= rhs[cell].value());
			}
		}
		return out;
    }
	template<class T>
	inline Raster<char> operator<=(const T& lhs, const Raster<T>& rhs) {
		Raster<char> out{ (Alignment)rhs };
		for (cell_t cell : CellIterator(rhs)) {
			out[cell].has_value() = rhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs <= rhs[cell].value());
			}
		}
		return out;
    }

	template<class T>
	inline Raster<char> operator>(const Raster<T>& lhs, const Raster<T>& rhs) {
		if (!lhs.isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator>");
		}
		Raster<char> out{ (Alignment)lhs };
		for (cell_t cell = 0; cell < out.ncell(); ++cell) {
			out[cell].has_value() = lhs[cell].has_value() && rhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs[cell].value() > rhs[cell].value());
			}
		}
		return out;
    }
	template<class T>
	inline Raster<char> operator<(const Raster<T>& lhs, const Raster<T>& rhs) {
		if (!lhs.isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator<");
		}
		Raster<char> out{ (Alignment)lhs };
		for (cell_t cell = 0; cell < out.ncell(); ++cell) {
			out[cell].has_value() = lhs[cell].has_value() && rhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs[cell].value() < rhs[cell].value());
			}
		}
		return out;
    }
	template<class T>
	inline Raster<char> operator>=(const Raster<T>& lhs, const Raster<T>& rhs) {
		if (!lhs.isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator>=");
		}
		Raster<char> out{ (Alignment)lhs };
		for (cell_t cell = 0; cell < out.ncell(); ++cell) {
			out[cell].has_value() = lhs[cell].has_value() && rhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs[cell].value() >= rhs[cell].value());
			}
		}
		return out;
    }
	template<class T>
	inline Raster<char> operator<=(const Raster<T>& lhs, const Raster<T>& rhs) {
		if (!lhs.isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator<=");
		}
		Raster<char> out{ (Alignment)lhs };
		for (cell_t cell = 0; cell < out.ncell(); ++cell) {
			out[cell].has_value() = lhs[cell].has_value() && rhs[cell].has_value();
			if (out[cell].has_value()) {
				out[cell].value() = (char)(lhs[cell].value() <= rhs[cell].value());
			}
		}
		return out;
    }

	template<class T>
	Raster<T>::Raster(const std::string& filename, const int band) {
        namespace fs = std::filesystem;
		if (!isDtmFile(filename)) { //GDAL path
			UniqueGdalDataset wgd = rasterGDALWrapper(filename);
			if (!wgd) {
				throw InvalidRasterFileException("Unable to open " + filename + " as a raster");
			}
			alignmentInitFromGDALRaster(wgd, getGeoTrans(wgd, filename));
			checkValidAlignment();

			_data = RasterData<T>(ncell());

			_readGdalBand(wgd->GetRasterBand(band), 0, 0);
		}
        else { //DTM path
			if (band != 1)
				throw InvalidRasterFileException(
					"DTM files contain only one raster band");

            DtmHeader dtm = DtmHeader::read(filename);
			_alignmentInitFromDtmHeader(dtm);
            _data = RasterData<T>(ncell());
            _readDtmData(filename, dtm, 0, 0);
		}
	}

	template<class T>
	Raster<T>::Raster(
		const std::string& filename,
		const Extent& e,
		SnapType snap,
		const int band)
	{
		Alignment a(filename);

		auto rc = a.rowColExtent(e, snap);

		if (rc.empty()) {
			throw OutsideExtentException(
				"No cells in requested raster extent"
			);
		}

		_nrow = rc.maxrow - rc.minrow + 1;
		_ncol = rc.maxcol - rc.mincol + 1;

		_xres = a.xres();
		_yres = a.yres();
		_crs = a.crs();

		_xmin = a.xmin() + rc.mincol * _xres;
		_ymax = a.ymax() - rc.minrow * _yres;

		_xmax = _xmin + _ncol * _xres;
		_ymin = _ymax - _nrow * _yres;

		checkValidAlignment();

		_data = RasterData<T>(ncell());

		if (isDtmFile(filename)) { //DTM path
			if (band != 1)
				throw InvalidRasterFileException(
					"DTM files contain only one raster band");

			DtmHeader dtm = DtmHeader::read(filename);

			_readDtmData(
				filename,
				dtm,
				rc.minrow,
				rc.mincol
			);
		}
		else { //GDAL path
			UniqueGdalDataset wgd = rasterGDALWrapper(filename);
			if (!wgd) {
				throw InvalidRasterFileException(
					"Unable to open " + filename + " as a raster");
			}

			_readGdalBand(
				wgd->GetRasterBand(band),
				rc.minrow,
				rc.mincol
			);
		}
	}

	template<class T>
	Raster<T>::Raster(
		const std::string& filename,
		const CoordRef& crs,
		const int band
	)
		: Raster(filename, band)
	{
		defineCRS(crs);
	}

	template<class T>
	Raster<T>::Raster(
        const std::string& filename,
		const CoordRef& crs,
        const Extent& e,
        SnapType snap,
        const int band
    )
    {
        if (!crs.isConsistentHoriz(e.crs())) {
            throw CRSMismatchException("CRS mismatch in Raster constructor");
        }
		//this is a bit of a hack. Creating a new Extent with no CRS information means it can be compared against any raster
        Extent noCrs = Extent(e.xmin(), e.xmax(), e.ymin(), e.ymax());
		*this = Raster<T>(filename, noCrs, snap, band);
        defineCRS(crs);
    }

	template<class T>
	void Raster<T>::writeRaster(const std::string& file, const std::string driver, std::optional<T> navalue, GDALDataType dataType) const {
		if (dataType == GDT_Unknown) {
			dataType = GDT();
		}
		if (dataType == GDT_Unknown) {
			throw InvalidRasterFileException("Unable to determine GDALDataType for type " + std::string(typeid(T).name()) + ". Please specify the data type explicitly.");
        }
        if (dataType == GDT_Int64 || dataType == GDT_UInt64) {
			throw InvalidRasterFileException("Writing 64-bit integer rasters is not supported.");
		}

		if (!navalue.has_value()) {
			if constexpr (std::is_floating_point<T>::value) {
				navalue = std::numeric_limits<T>::quiet_NaN();
			}
			else if constexpr (std::is_unsigned_v<T>) {
				navalue = std::numeric_limits<T>::max();
			}
			else {
				navalue = std::numeric_limits<T>::min();
			}
		}

		UniqueGdalDataset wgd = gdalCreateWrapperRaster(driver, file, ncol(), nrow(), dataType);
		if (!wgd) {
			throw InvalidRasterFileException("Unable to open " + file + " as a raster");
		}
		std::array<double, 6> gt = { _xmin, _xres,0,_ymax,0,-(_yres) };

		if (wgd->SetGeoTransform(gt.data()) != CE_None) {
			throw InvalidRasterFileException(
				"Unable to set raster geotransform"
			);
		}
		if (wgd->SetProjection(_crs.getCompleteWKT().c_str()) != CE_None) {
			throw InvalidRasterFileException(
				"Unable to set raster projection"
			);
		}

		auto band = wgd->GetRasterBand(1);
		if (!band) {
			throw InvalidRasterFileException(
				"Unable to access output raster band"
			);
		}
		if (band->SetNoDataValue(static_cast<double>(*navalue)) != CE_None) {
			throw InvalidRasterFileException(
				"Unable to set raster NoData value"
			);
		}

		for (cell_t cell = 0; cell < ncell(); ++cell) {
			if (!_data[cell].has_value()) {
				_data[cell].value() = *navalue;
			}
		}

		CPLErr err = band->RasterIO(GF_Write, 0, 0, _ncol, _nrow, _data.value().data(), _ncol, _nrow, GDT(), 0, 0);
		if (err > CE_Warning) {
			throw InvalidRasterFileException("Error writing raster data to " + file);
        }
	}

	template<class T>
	template<typename VALUECOMBINER>
	void Raster<T>::overlay(
		const Raster<T>& other,
		const VALUECOMBINER& combiner
	) {
		if (!consistentAlignment(other)) {
			throw AlignmentMismatchException{
				"Alignment mismatch in overlay"
			};
		}

		const auto rowOffset = static_cast<rowcol_t>(std::round((other.ymax() - ymax()) / yres()));

		const auto colOffset = static_cast<rowcol_t>(std::round((xmin() - other.xmin()) / xres()));

		for (cell_t cell : CellIterator(*this, other, SnapType::near)) {

			rowcol_t otherRow = rowFromCellUnsafe(cell) + rowOffset;
			rowcol_t otherCol =	colFromCellUnsafe(cell) + colOffset;
            auto otherValue = other.atRCUnsafe(otherRow, otherCol);

			if (!otherValue.has_value()) {
				continue;
			}

			auto thisValue = atCellUnsafe(cell);

			if (!thisValue.has_value()) {
				thisValue.value() = otherValue.value();
				thisValue.has_value() = true;
			}
			else {
				thisValue.value() = combiner(
					thisValue.value(),
					otherValue.value()
				);
			}
		}
	}

	template<class T>
	void Raster<T>::overlayInside(
		const Raster<T>& other
	) {
		if (!consistentAlignment(other)) {
			throw AlignmentMismatchException(
				"Alignment mismatch in overlayInside"
			);
		}

		auto distFromEdge = [](
			const Alignment& a,
			rowcol_t row,
			rowcol_t col
			) {
				return std::min({
					row,
					col,
					a.nrow() - 1 - row,
					a.ncol() - 1 - col
					});
			};

		const auto rowOffset = static_cast<rowcol_t>(std::round((other.ymax() - ymax()) / yres()));
		const auto colOffset = static_cast<rowcol_t>(std::round((xmin() - other.xmin()) / xres()));

		for (cell_t cell :	CellIterator(*this, other, SnapType::near)) {

			rowcol_t otherRow = rowFromCellUnsafe(cell) + rowOffset;
			rowcol_t otherCol = colFromCellUnsafe(cell) + colOffset;
			auto otherValue = other.atRCUnsafe(otherRow, otherCol);

			if (!otherValue.has_value()) {
				continue;
			}

			auto thisValue = atCellUnsafe(cell);

			if (!thisValue.has_value()) {
				thisValue.value() = otherValue.value();
				thisValue.has_value() = true;
				continue;
			}

			rowcol_t thisDist = distFromEdge(
				*this,
				rowFromCellUnsafe(cell),
				colFromCellUnsafe(cell)
			);

			rowcol_t otherDist = distFromEdge(
				other, otherRow, otherCol
			);

			if (thisDist <= otherDist) {
				thisValue.value() = otherValue.value();
			}
		}
	}

	template<class T>
	bool Raster<T>::hasAnyValue() const {
		for (cell_t cell = 0; cell < ncell(); ++cell) {
			if (_data[cell].has_value()) {
				return true;
			}
		}
		return false;
	}

	template<class T>
	template<class S>
	void Raster<T>::mask(const Raster<S>& m) {
		if (!isSameAlignment(m)) {
			throw AlignmentMismatchException("Alignment mismatch in mask");
		}
		for (cell_t cell = 0; cell < ncell(); ++cell) {
			if (!m[cell].has_value()) {
				atCellUnsafe(cell).has_value() = false;
			}
		}
	}


	template<class T> template<class S>
	Raster<T>& Raster<T>::operator+=(const Raster<S>& rhs) {
		if (!isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator+=");
		}
		for (cell_t cell = 0; cell < ncell(); ++cell) {
			_data[cell].has_value() = _data[cell].has_value() && rhs[cell].has_value();
			_data[cell].value() += rhs[cell].value();
		} return *this;
	}
	template<class T> template<class S>
	Raster<T>& Raster<T>::operator+=(const S rhs) {
		for (cell_t cell = 0; cell < ncell(); ++cell) {
			_data[cell].value() += rhs;
		}
		return *this;
	}

	template<class T> template<class S>
	Raster<T>& Raster<T>::operator-=(const Raster<S>& rhs) {
		if (!isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator-=");
		}
		for (cell_t cell = 0; cell < ncell(); ++cell) {
			_data[cell].has_value() = _data[cell].has_value() && rhs[cell].has_value();
			_data[cell].value() -= rhs[cell].value();
		}
		return *this;
	}
	template<class T> template<class S>
	Raster<T>& Raster<T>::operator-=(const S rhs) {
		for (cell_t cell = 0; cell < ncell(); ++cell) {
			_data[cell].value() -= rhs;
		} return *this;
	}

	template<class T> template<class S>
	Raster<T>& Raster<T>::operator*=(const Raster<S>& rhs) {
		if (!isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator*=");
		}
		for (cell_t cell = 0; cell < ncell(); ++cell) {
			_data[cell].has_value() = _data[cell].has_value() && rhs[cell].has_value();
			_data[cell].value() *= rhs[cell].value();
		} return *this;
	}
	template<class T> template<class S>
	Raster<T>& Raster<T>::operator*=(const S rhs) {
		for (cell_t cell = 0; cell < ncell(); ++cell) {
			_data[cell].value() *= rhs;
		}
		return *this;
	}

	template<class T> template<class S>
	Raster<T>& Raster<T>::operator/=(const Raster<S>& rhs) {
		if (!isSameAlignment(rhs)) {
			throw AlignmentMismatchException("Alignment mismatch in operator/=");
		}
		for (cell_t cell = 0; cell < ncell(); ++cell) {
			if (rhs[cell].value() == 0) {
				_data[cell].has_value() = false;
			}
			else {
				_data[cell].has_value() = _data[cell].has_value() && rhs[cell].has_value();
				_data[cell].value() /= rhs[cell].value();
			}
		}
		return *this;
	}
	template<class T> template<class S>
	Raster<T>& Raster<T>::operator/=(const S rhs) {
		for (cell_t cell = 0; cell < ncell(); ++cell) {
			if (rhs == 0) {
				_data[cell].has_value() = false;
			}
			else {
				_data[cell].value() /= rhs;
			}
		}
		return *this;
	}

	template<class T>
	template<class GEOMETRY>
	void Raster<T>::_maskByVector(const VectorDataset<GEOMETRY>& vect) {
		if (!vect.crs().isConsistentHoriz(crs())) {
			throw CRSMismatchException("CRS mismatch in maskByVector");
		}

		if (ncell() == 0) {
			return;
		}

		//step one is to find all cells which the edges of the polygons pass through
		std::unordered_set<cell_t> cellsOnEdge;

		auto insertCellFromRowCol = [&](rowcol_t row, rowcol_t col) {
			if (row < 0 || col < 0 || row >= nrow() || col >= ncol()) {
				return;
			}
			cellsOnEdge.insert(cellFromRowColUnsafe(row, col));
			};
		auto doOneLineSegment = [&](const CoordXY& begin, const CoordXY& end) {
			coord_t x1 = begin.x, y1 = begin.y;
			coord_t x2 = end.x, y2 = end.y;

			//first we check if the segment is outside the extent in such a way that it cannot pass through the extent in the middle
			if (x1 < xmin() && x2 < xmin()) return;
			if (x1 > xmax() && x2 > xmax()) return;
			if (y1 < ymin() && y2 < ymin()) return;
			if (y1 > ymax() && y2 > ymax()) return;

			//first, if either end of the line segment is outside the extent, we need the find the coordinates of the point where it enters/leaves
			//this will replace the x1/y1 or x2/y2 values
			//this helper function will update one of the two line segment ends to the point where it intersects the edge of the extent
			auto updateEndOfSegment = [this](coord_t& thisX, coord_t& thisY, coord_t otherX, coord_t otherY)->bool {

                coord_t dx = otherX - thisX;
                coord_t dy = otherY - thisY;
				if (thisX < xmin() || thisX > xmax() || thisY < ymin() || thisY > ymax()) {
					coord_t tForX = 0, tForY = 0;
					if (thisX < xmin()) {
						//solve for t in x1 + t * dx = xmin
						tForX = (xmin() - thisX) / dx;
					}
					else if (thisX > xmax()) {
						//solve for t in x1 + t * dx = xmax
						tForX = (xmax() - thisX) / dx;
					}
					else {
						tForX = -1; //a marker that x isn't the problem
					}
					if (thisY < ymin()) {
						//solve for t in y1 + t * dy = ymin
						tForY = (ymin() - thisY) / dy;
					}
					else if (thisY > ymax()) {
						//solve for t in y1 + t * dy = ymax
						tForY = (ymax() - thisY) / dy;
					}
					else {
						tForY = -1; //a marker that y isn't the problem
					}

					coord_t t = 0;
					if (tForX == -1) {
						t = tForY;
					}
					else if (tForY == -1) {
						t = tForX;
					}
					else {
						t = std::max(tForX, tForY);
					}
					if (t < 0 || t > 1 || !std::isfinite(t)) {
						return false; // the segment never intersects the extent
					}
                    thisX = thisX + t * dx;
                    thisY = thisY + t * dy;

					if (thisX < xmin() - LAPIS_EPSILON || thisX > xmax() + LAPIS_EPSILON ||
						thisY < ymin() - LAPIS_EPSILON || thisY > ymax() + LAPIS_EPSILON) {
						return false;
					}

					//Correct minor floating point errors from calculating the intersection.
					thisX = std::clamp(thisX, xmin(), xmax());
					thisY = std::clamp(thisY, ymin(), ymax());
				}
				return true;
				};
            if (!updateEndOfSegment(x1, y1, x2, y2)) return;
            if (!updateEndOfSegment(x2, y2, x1, y1)) return;
			//x = x1 + t * dx
			//y = y1 + t * dy
			coord_t dx = x2 - x1;
			coord_t dy = y2 - y1;
			coord_t xDirection = dx < 0 ? -1 : (dx > 0 ? 1 : 0);
			coord_t yDirection = dy < 0 ? -1 : (dy > 0 ? 1 : 0);

			//the idea is to find which values of t correspond to the segment entering a new row or new column
			//the lower value is earlier and is prefered
			//if the two values are exactly equal, it passes through a corner

			coord_t currentT = 0;
            coord_t currentX = x1, currentY = y1;

			//there is some risk of an edge case I'm missing making the 'unsafe' functions wonky
			//however, the result is that a few extra cells will be added to cellsOnEdge,
			//which has a much lower performace impact than using the safe functions
			rowcol_t currentCol = colFromXUnsafe(currentX);
            rowcol_t currentRow = rowFromYUnsafe(currentY);
			insertCellFromRowCol(currentRow, currentCol);

			bool xExactlyOnEdge = std::abs(currentX - (xFromColUnsafe(currentCol) - xres() / 2)) < LAPIS_EPSILON;
            bool yExactlyOnEdge = std::abs(currentY - (yFromRowUnsafe(currentRow) + yres() / 2)) < LAPIS_EPSILON;
			if (xExactlyOnEdge) {
				insertCellFromRowCol(currentRow, currentCol - 1);
			}
			if (yExactlyOnEdge) {
				insertCellFromRowCol(currentRow - 1, currentCol);
            }
			if (xExactlyOnEdge && yExactlyOnEdge) {
				insertCellFromRowCol(currentRow - 1, currentCol - 1);
			}

			while (currentT < 1) {
				coord_t targetX, targetY;
				//we need to account for which direction we're going to know where the next cell intersection might be
				if (xDirection > 0) {
					targetX = xFromColUnsafe(currentCol + 1) - xres() / 2;
				}
				else if (xDirection < 0) {
					targetX = xFromColUnsafe(currentCol - 1) + xres() / 2;
				}
				//if xDirection==0, then it's a vertical line and there is no targetX; this is handled below

				if (yDirection > 0) {
					//remembering my old nemesis, that an increasing Y value is a decreasing row
					targetY = yFromRowUnsafe(currentRow - 1) - yres() / 2;
				}
				else if (yDirection < 0) {
					targetY = yFromRowUnsafe(currentRow + 1) + yres() / 2;
				}

				coord_t tForX, tForY;
				if (xDirection == 0) {
					tForX = std::numeric_limits<coord_t>::max();
				}
				else {
					tForX = (targetX - x1) / dx;
				}
				if (yDirection == 0) {
					tForY = std::numeric_limits<coord_t>::max();
				}
				else {
					tForY = (targetY - y1) / dy;
				}

				if (std::min(tForX, tForY) > 1) {
					return; //the next intersection is past the edge of the line segment
				}

				if (tForX < tForY) {
					currentT = tForX;
					currentX = x1 + currentT * dx;
					currentY = y1 + currentT * dy;
					//currentRow doesn't change
					currentCol += xDirection; //increases if dx is positive, decreases if dx is negative
					if (currentCol < 0 || currentCol >= ncol()) {
						return; //the line segment has exited the extent, and we're done
					}
					insertCellFromRowCol(currentRow, currentCol);
				}
				else if (tForY < tForX) {
					currentT = tForY;
					currentX = x1 + currentT * dx;
					currentY = y1 + currentT * dy;
					currentRow -= yDirection; //again, rows go in the opposite direction from Y
					//currentCol doesn't change
					if (currentRow < 0 || currentRow >= nrow()) {
						return;
					}
					insertCellFromRowCol(currentRow, currentCol);
				}
				else {
					//we hit the exact corner where four cells meet
					currentT = tForX;
					currentX = x1 + currentT * dx;
					currentY = y1 + currentT * dy;

					//we need to add three cells
					insertCellFromRowCol(currentRow, currentCol + xDirection);
					insertCellFromRowCol(currentRow - yDirection, currentCol);

					currentRow -= yDirection;
					currentCol += xDirection;
					insertCellFromRowCol(currentRow, currentCol);
				}

				if (yExactlyOnEdge && yDirection == 0) { //horizontal line exactly following the cell boundary
					insertCellFromRowCol(currentRow - 1, currentCol);
				}
				if (xExactlyOnEdge && xDirection == 0) { //vertical line exactly following the cell boundary
					insertCellFromRowCol(currentRow, currentCol - 1);
                }
			}

			};
			auto doOneRing = [&](const std::vector<CoordXY>& ring) {
				for (size_t i = 1; i < ring.size(); ++i) {
					doOneLineSegment(ring[i - 1], ring[i]);
				}
				};
		auto doOnePolygon = [&](const Polygon& poly) {
			doOneRing(poly.getOuterRing());
			for (int i = 0; i < poly.nInnerRings(); ++i) {
				doOneRing(poly.getInnerRingUnsafe(i));
			}
			};

		if constexpr (std::is_same<GEOMETRY, Polygon>()) {
			for (const auto& feature : vect) {
				const GEOMETRY& geom = feature.getGeometry();
				doOnePolygon(geom);
			}
		}
		else if constexpr (std::is_same<GEOMETRY, MultiPolygon>()) {
			for (const auto& feature : vect) {
                const GEOMETRY& geom = feature.getGeometry();
				for (const Polygon& poly : geom) {
                    doOnePolygon(poly);
				}
			}
		}
		else {
			[] <bool flag = false>()
			{
				static_assert(flag, "Unsupported geometry type in maskByVector");
			}();
		}


		//test code for visualizing the cells marked as edge
		/*for (cell_t cell : CellIterator(*this)) {
            atCellUnsafe(cell).has_value() = cellsOnEdge.contains(cell);
		}*/

		Raster<bool> inPolygon{ (Alignment)*this };
		
		auto isCellInVect = [&](cell_t cell)->bool {
            coord_t x = xFromCellUnsafe(cell);
            coord_t y = yFromCellUnsafe(cell);
			for (const auto& feature : vect) {
				const GEOMETRY& geom = feature.getGeometry();
				if (geom.containsPoint(x, y)) {
					return true;
				}
			}
			return false;
			};
		auto handleCell = [&](cell_t cell, bool within) {
			auto vThis = atCellUnsafe(cell);
            auto vInPoly = inPolygon.atCellUnsafe(cell);
			vInPoly.value() = within;
			if (!within) {
				vThis.has_value() = false;
			}
			};

		//the core idea is to do a full check on any cell in cellsOnEdge
		//any cell not in cellsOnEdge, we copy whether it's inside or outside from the cells to the left and above, unless they're on the edge
		//if both are on the edge (so we're in a corner), we have to do another manual check
        //the theory here is that a region cannot flip from inside to outside or vice versa without crossing the edge of the vector

		//special-casing the upperleft cell
		handleCell(0, isCellInVect(0));
		
		//special-casing the rest of the first row
		for (rowcol_t col = 1; col < ncol(); ++col) {
			cell_t cell = cellFromRowColUnsafe(0, col);
            cell_t leftCell = cellFromRowColUnsafe(0, col - 1);
			if (cellsOnEdge.contains(cell)) {
				handleCell(cell, isCellInVect(cell));
			}
			else if (cellsOnEdge.contains(leftCell)) { //you can't copy a value from an edge cell
				handleCell(cell, isCellInVect(cell));
			}
			else {
				handleCell(cell, inPolygon.atCellUnsafe(leftCell).value());
            }
		}

		for (rowcol_t row = 1; row < nrow(); ++row) {
			{
				//special-casing the first cell in each row
				cell_t cell = cellFromRowColUnsafe(row, 0);
				cell_t aboveCell = cellFromRowColUnsafe(row - 1, 0);
				if (cellsOnEdge.contains(cell)) {
					handleCell(cell, isCellInVect(cell));
				}
				else if (cellsOnEdge.contains(aboveCell)) {
					handleCell(cell, isCellInVect(cell));
				}
				else {
					handleCell(cell, inPolygon.atCellUnsafe(aboveCell).value());
				}
			}
			
			//finally, the non-special cases
			for (rowcol_t col = 1; col < ncol(); ++col)  {
                cell_t cell = cellFromRowColUnsafe(row, col);
                cell_t aboveCell = cellFromRowColUnsafe(row - 1, col);
                cell_t leftCell = cellFromRowColUnsafe(row, col - 1);
				if (cellsOnEdge.contains(cell)) {
                    handleCell(cell, isCellInVect(cell));
				}
				else if (!cellsOnEdge.contains(aboveCell)) {
                    handleCell(cell, inPolygon.atCellUnsafe(aboveCell).value());
				}
				else if (!cellsOnEdge.contains(leftCell)) {
                    handleCell(cell, inPolygon.atCellUnsafe(leftCell).value());
				}
				else { //we're in a corner, so we have to do a manual check
                    handleCell(cell, isCellInVect(cell));
				}
			}
		}

	}


	template<class T>
	void Raster<T>::_readDtmData(const std::string& file, const DtmHeader& dtm, rowcol_t startRow, rowcol_t startCol) {
        std::ifstream in(file, std::ios::binary);
		if (!in)
			throw InvalidRasterFileException("Unable to open DTM file");

		int16_t dataType = dtm.dataType;
        //0 = int16_t, 1 = int32_t, 2 = float32_t, 3 = float64_t
		size_t valueSize;
		switch (dtm.dataType) {
		case 0: valueSize = sizeof(int16_t); break;
		case 1: valueSize = sizeof(int32_t); break;
		case 2: valueSize = sizeof(float);   break;
		case 3: valueSize = sizeof(double);  break;
		default:
			throw InvalidRasterFileException("Unsupported data type in DTM file");
		}
		const size_t columnSize = static_cast<size_t>(dtm.rows) * valueSize;

		if (startRow < 0 || startCol < 0 ||
			startRow > dtm.rows || startCol > dtm.cols ||
			nrow() > dtm.rows - startRow ||
			ncol() > dtm.cols - startCol)
		{
			throw std::runtime_error("DTM window outside raster bounds");
		}
	
		auto convertToT = [&](const char* dataPtr) -> std::optional<T> {
			auto convert = [&](auto value) -> std::optional<T> {
				if (!std::isfinite(value) || value < 0) {
					return std::nullopt;
				}

				if constexpr (std::is_integral_v<T>) {
					if (static_cast<long double>(value) >= std::ldexp(1.0L, std::numeric_limits<T>::digits)) {
						throw InvalidRasterFileException("DTM sample exceeds destination type range");
					}
				}
				else if constexpr (std::is_floating_point_v<T>) {
					if (value > std::numeric_limits<T>::max()) {
						throw InvalidRasterFileException("DTM sample exceeds destination type range");
					}
				}

				return std::optional<T>(static_cast<T>(value));
				};

			switch (dtm.dataType) {
			case 0: {
				int16_t value;
				std::memcpy(&value, dataPtr, sizeof(value));
				return convert(value);
			}
			case 1: {
				int32_t value;
				std::memcpy(&value, dataPtr, sizeof(value));
				return convert(value);
			}
			case 2: {
				float value;
				std::memcpy(&value, dataPtr, sizeof(value));
				return convert(value);
			}
			case 3: {
				double value;
				std::memcpy(&value, dataPtr, sizeof(value));
				return convert(value);
			}
			default:
				throw InvalidRasterFileException("Unsupported data type in DTM file");
			}
			};

		std::streamsize count = static_cast<std::streamsize>(nrow()) * valueSize;
		std::vector<char> buffer(count);

		for (rowcol_t col = startCol; col < startCol + ncol(); ++col) {
			std::streampos start = DtmHeader::headerSize;
			start += col * columnSize;

			rowcol_t flippedRowStart = dtm.rows - startRow - nrow();
			start += flippedRowStart * valueSize;

			if (!in.seekg(start) || !in.read(buffer.data(), count)) {
				throw InvalidRasterFileException("Unable to read DTM raster data: " + file);
			}

			for (rowcol_t row = 0; row < nrow(); ++row) {
				const char* dataPtr = buffer.data() + (nrow() - 1 - row) * valueSize;
				std::optional<T> value = convertToT(dataPtr);
				cell_t cell = cellFromRowColUnsafe(row, col - startCol);
				_data[cell] = value;
			}
		}
	}
	
}

#endif