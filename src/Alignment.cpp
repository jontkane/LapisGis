#include"gis_pch.hpp"
#include"Alignment.hpp"


namespace lapis {

	namespace {
		constexpr coord_t GRID_INDEX_EPSILON = 1e-8;

		coord_t correctGridIndex(coord_t index) {
			coord_t nearest = std::round(index);

			if (std::abs(index - nearest)
				<= GRID_INDEX_EPSILON) {
				return nearest;
			}

			return index;
		}
	}

	Alignment::Alignment(
		const Extent& e,
		const coord_t xorigin,
		const coord_t yorigin,
		const coord_t xres,
		const coord_t yres
	) : _xres(xres), _yres(yres) {

		if (!std::isfinite(xres) ||
			!std::isfinite(yres) ||
			!std::isfinite(xorigin) ||
			!std::isfinite(yorigin) ||
			xres <= 0 || yres <= 0) {
			throw InvalidAlignmentException(
				"Invalid origin or resolution"
			);
		}

		_crs = e.crs();

		auto initDimension = [](
			coord_t emin,
			coord_t emax,
			coord_t origin,
			coord_t res,
			coord_t& outmin,
			coord_t& outmax,
			rowcol_t& count
			) {
				coord_t first = std::floor(
					correctGridIndex((emin - origin) / res)
				);

				coord_t last = std::ceil(
					correctGridIndex((emax - origin) / res)
				);

				coord_t n = last - first;

				if (!std::isfinite(n) ||
					n < 0 ||
					n > std::numeric_limits<rowcol_t>::max()) {
					throw InvalidAlignmentException(
						"Invalid grid dimension"
					);
				}

				count = static_cast<rowcol_t>(n);

				outmin = origin + first * res;
				outmax = outmin + count * res;
			};

		initDimension(
			e.xmin(), e.xmax(), xorigin, xres,
			_xmin, _xmax, _ncol
		);

		initDimension(
			e.ymin(), e.ymax(), yorigin, yres,
			_ymin, _ymax, _nrow
		);

		checkValidAlignment();
	}

	Alignment::Alignment(const std::string& filename) {
		namespace fs = std::filesystem;
        if (isDtmFile(filename)) {
            DtmHeader dtm = DtmHeader::read(filename);
            _alignmentInitFromDtmHeader(dtm);
            return;
		}
		else {
			UniqueGdalDataset wgd = rasterGDALWrapper(filename);
			if (!wgd) {
				throw InvalidRasterFileException("Error reading " + filename + " as an alignment");
			}
			alignmentInitFromGDALRaster(wgd, getGeoTrans(wgd, filename));
			checkValidAlignment();
		}
	}

	Alignment::Alignment(const UniqueGdalDataset& ugd) {
		if (!ugd) {
			throw InvalidRasterFileException("Null dataset pointer in Alignment constructor");
		}
		alignmentInitFromGDALRaster(ugd, getGeoTrans(ugd, "could not read geotransform from GDALDataset"));
		checkValidAlignment();
    }

	Alignment::Alignment(const DtmHeader& dtm)
	{
		_alignmentInitFromDtmHeader(dtm);
	}

	Extent Alignment::alignExtent(const Extent& e, const SnapType snap) const {
		if (!_crs.isConsistentHoriz(e.crs())) {
			throw CRSMismatchException("CRS mismatch in alignExtent");
		}

		using snapFuncType = coord_t(*)(coord_t);

		auto snapAndClamp = [&](coord_t val, coord_t res, coord_t origin, coord_t min, coord_t max, snapFuncType snapFunc)->coord_t {

			val = snapFunc(
				correctGridIndex((val - origin) / res)
			) * res + origin;

			return val;
			};

		coord_t xori = this->xmin();
		coord_t yori = this->ymin();

		auto snapAndClampX = [&](coord_t val, snapFuncType snapFunc)->coord_t {
			return snapAndClamp(val, xres(), xori, xmin(), xmax(), snapFunc);
			};
		auto snapAndClampY = [&](coord_t val, snapFuncType snapFunc)->coord_t {
			return snapAndClamp(val, yres(), yori, ymin(), ymax(), snapFunc);
			};

		coord_t xmin = 0, xmax = 0, ymin = 0, ymax = 0;
		switch (snap) {
		case SnapType::near:
			xmin = snapAndClampX(e.xmin(), round);
			xmax = snapAndClampX(e.xmax(), round);
			ymin = snapAndClampY(e.ymin(), round);
			ymax = snapAndClampY(e.ymax(), round);
			break;
		case SnapType::out:
			xmin = snapAndClampX(e.xmin(), floor);
			xmax = snapAndClampX(e.xmax(), ceil);
			ymin = snapAndClampY(e.ymin(), floor);
			ymax = snapAndClampY(e.ymax(), ceil);
			break;
		case SnapType::in:
			xmin = snapAndClampX(e.xmin(), ceil);
			xmax = snapAndClampX(e.xmax(), floor);
			ymin = snapAndClampY(e.ymin(), ceil);
			ymax = snapAndClampY(e.ymax(), floor);
			break;
		case SnapType::ll:
			xmin = snapAndClampX(e.xmin(), floor);
			xmax = snapAndClampX(e.xmax(), floor);
			ymin = snapAndClampY(e.ymin(), floor);
			ymax = snapAndClampY(e.ymax(), floor);
			break;
		}
		if (xmax < xmin) {
			xmax = xmin;
		}
		if (ymax < ymin) {
			ymax = ymin;
		}
		return Extent(xmin, xmax, ymin, ymax, _crs);
	}

	Alignment::RowColExtent Alignment::rowColExtent(
		const Extent& e, SnapType snap
	) const {
		// alignExtent checks CRS consistency.
		Extent snapE = alignExtent(e, snap);

		if (!snapE.overlapsUnsafe(*this)) {
			return {};
		}

		snapE = cropExtent(snapE, *this);

		// Move half a cell inward to avoid ambiguity
		// when indexing coordinates on cell boundaries.
		return RowColExtent{
			rowFromY(snapE.ymax() - yres() / 2),
			rowFromY(snapE.ymin() + yres() / 2),
			colFromX(snapE.xmin() + xres() / 2),
			colFromX(snapE.xmax() - xres() / 2)
		};
	}

	void Alignment::checkValidAlignment() {
		checkValidExtent();

		if (_nrow < 0 || _ncol < 0 ||
			!std::isfinite(_xres) ||
			!std::isfinite(_yres) ||
			_xres <= 0 || _yres <= 0) {
			throw InvalidAlignmentException(
				"Invalid dimensions or resolution"
			);
		}

		if (std::abs(xspan() - _ncol * _xres)
		> LAPIS_EPSILON) {
			throw InvalidAlignmentException(
				"Extent, ncol, and xres not consistent"
			);
		}

		if (std::abs(yspan() - _nrow * _yres)
		> LAPIS_EPSILON) {
			throw InvalidAlignmentException(
				"Extent, nrow, and yres not consistent"
			);
		}
	}

	void Alignment::alignmentInitFromGDALRaster(const UniqueGdalDataset& wgd, const std::array<double, 6>& geotrans) {
		//xmin, xres, xshear, ymax, yshear, yres
		extentInitFromGDALRaster(wgd, geotrans);
		_ncol = wgd->GetRasterXSize();
		_nrow = wgd->GetRasterYSize();
		_xres = std::abs(geotrans[1]);
		_yres = std::abs(geotrans[5]);
	}

	Alignment cropAlignment(const Alignment& a, const Extent& e, SnapType snap) {
		if (!a.crs().isConsistentHoriz(e.crs())) {
			throw CRSMismatchException("CRS mismatch in cropAlignment");
		}
		if (!a.overlapsUnsafe(e)) {
			throw OutsideExtentException("Outside extent in cropAlignment");
		}
		Extent cropE = a.alignExtent(e, snap);
		cropE = cropExtent(cropE, a);
		rowcol_t nrow = (rowcol_t)std::round((cropE.ymax() - cropE.ymin()) / a.yres());
		rowcol_t ncol = (rowcol_t)std::round((cropE.xmax() - cropE.xmin()) / a.xres());
		return Alignment(cropE.xmin(), cropE.ymin(), nrow, ncol, a.xres(), a.yres(), a.crs());
	}

	Alignment extendAlignment(const Alignment& a, const Extent& e, SnapType snap) {
		if (!a.crs().isConsistentHoriz(e.crs())) {
			throw CRSMismatchException();
		}
		if (e.xmin() >= a.xmin() && e.xmax() <= a.xmax() && e.ymin() >= a.ymin() && e.ymax() <= a.ymax()) {
			return a;
		}
		Extent extE = extendExtent(e, a);
		extE = a.alignExtent(extE, snap);
		rowcol_t precols = 0, postcols = 0, prerows = 0, postrows = 0;
		if (extE.xmin() < a.xmin()) {
			precols = (rowcol_t)round((a.xmin() - extE.xmin()) / a.xres());
		}
		if (extE.xmax() > a.xmax()) {
			postcols = (rowcol_t)round((extE.xmax() - a.xmax()) / a.xres());
		}
		if (extE.ymin() < a.ymin()) {
			postrows = (rowcol_t)round((a.ymin() - extE.ymin()) / a.yres());
		}
		if (extE.ymax() > a.ymax()) {
			prerows = (rowcol_t)round((extE.ymax() - a.ymax()) / a.yres());
		}
		return Alignment(extE.xmin(),extE.ymin(), a.nrow() + postrows + prerows, a.ncol() + postcols + precols,a.xres(),a.yres(),a.crs());
	}

	bool operator==(const Alignment& lhs, const Alignment& rhs) {
		bool equal = true;
		equal = equal && ((Extent)lhs == (Extent)rhs);
		equal = equal && (lhs.nrow() == rhs.nrow());
		equal = equal && (lhs.ncol() == rhs.ncol());
		//xres and yres being deducable from the extent, nrow, and ncol is one of the core guarantees of Alignment, so no need to check it here
		return equal;
	}

	bool operator!=(const Alignment& lhs, const Alignment& rhs) {
		return !(lhs == rhs);
	}

	Alignment transformAlignment(
		const Alignment& a,
		const CoordRef& crs
	) {
		if (a.crs().isConsistentHoriz(crs)) {
			Alignment out = a;
			out.defineCRS(crs);
			return out;
		}

		Extent e = projectExtentOuter(a, crs);

		coord_t newxres = a.ncol()
			? e.xspan() / a.ncol()
			: 1;

		coord_t newyres = a.nrow()
			? e.yspan() / a.nrow()
			: 1;

		if (a.xres() == a.yres() &&
			std::abs(newxres - newyres) <
			1e-5 * std::max(newxres, newyres)) {

			newxres = newyres =
				std::max(newxres, newyres);
		}

		return Alignment(
			e.xmin(), e.ymin(),
			a.nrow(), a.ncol(),
			newxres, newyres, crs
		);
	}

	bool Alignment::consistentAlignment(
		const Alignment& a
	) const {
		if (!crs().isConsistentHoriz(a.crs())) {
			return false;
		}

		auto sameResolution = [](coord_t r1, coord_t r2) {
			return std::abs(r1 - r2) <=
				1e-10 * std::max(r1, r2);
			};

		if (!sameResolution(xres(), a.xres()) ||
			!sameResolution(yres(), a.yres())) {
			return false;
		}

		auto sameGrid = [](
			coord_t min1, coord_t min2,
			coord_t res
			) {
				coord_t index = (min1 - min2) / res;

				return std::abs(index - std::round(index))
					<= GRID_INDEX_EPSILON;
			};

		return
			sameGrid(xmin(), a.xmin(), xres()) &&
			sameGrid(ymin(), a.ymin(), yres());
	}

    void Alignment::_alignmentInitFromDtmHeader(const DtmHeader& dtm) {
		_extentInitFromDtmHeader(dtm);
        _nrow = dtm.rows;
        _ncol = dtm.cols;
        _xres = dtm.dx;
        _yres = dtm.dy;
		checkValidAlignment();
    }

    bool Alignment::isSameAlignment(const Alignment& a) const {
        return *this == a;
    }
}
