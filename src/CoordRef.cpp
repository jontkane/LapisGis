#include"gis_pch.hpp"
#include"CoordRef.hpp"
#include"GisExceptions.hpp"


//these functions aren't in the GDAL headers but are in gdal_i.lib and are linkable
extern "C" {
	char* GTIFGetOGISDefn(GTIF*, GTIFDefn*);
	void VSIFree(void* data);
}

namespace lapis {


	namespace {
		struct PairPJHasher {
			size_t operator()(const std::pair<std::uint64_t, std::uint64_t>& p) const {
				size_t h1 = std::hash<std::uint64_t>()(p.first);
				size_t h2 = std::hash<std::uint64_t>()(p.second);
				return h1 ^ (h2 << 1);
			}
		};

		std::optional<std::string> threadSafeGetWkt(
			const ThreadSafeSharedPJ& p,
			PJ_WKT_TYPE type,
			const char* const* options = nullptr
		) {

			//Something about multithreading WKT generation isn't thread safe
			//Idk exactly why, but this should be called rarely enough to not matter (hopefully)

			static std::mutex mutex;
			std::scoped_lock lock{ mutex };

			const char* wkt = proj_as_wkt(
				ProjContextByThread::get(),
				p.get(),
				type,
				options
			);

			if (!wkt) {
				return std::nullopt;
			}

			return std::string(wkt);
		}
	}

	CoordRef::CoordRef(const std::string& s) {
		_crsFromString(s);
		_p = _internPJ(_p);
		_zUnits = _inferZUnits();
	}

	CoordRef::CoordRef(const std::string& s, LinearUnit zUnits) {
		_crsFromString(s);
		_p = _internPJ(_p);
		setZUnits(zUnits);
	}

	CoordRef::CoordRef(const char* s)
        : CoordRef(s ? std::string(s) : std::string())
	{
	}

	CoordRef::CoordRef(const char* s, LinearUnit zUnits)
        : CoordRef(s ? std::string(s) : std::string(), zUnits)
	{
	}

	CoordRef::CoordRef(const ThreadSafeSharedPJ& pj)
	{
		_p = _internPJ(pj);
		_zUnits = _inferZUnits();
	}

	CoordRef::CoordRef(const LasIO& las)
	{
		_crsFromLasIO(las);
        _p = _internPJ(_p);
		_zUnits = _inferZUnits();
	}

	CoordRef::CoordRef(const OGRSpatialReference* osr)
	{
		if (osr != nullptr) {
			_crsFromString(osr->exportToWkt());
			_p = _internPJ(_p);
			_zUnits = _inferZUnits();
		}
	}

	CoordRef::CoordRef(const DtmHeader& dtm)
	{
		OGRSpatialReference horizontal;
		bool haveHorizontal = false;

		auto fail = [](const std::string& message) {
			throw UnableToDeduceCRSException(message);
			};

		// Construct horizontal CRS only when all required
		// information is present.
		if (dtm.system != 0 &&
			dtm.zone != 0 &&
			dtm.horizontalDatum != 0)
		{
			if (dtm.horizontalDatum != 1 &&
				dtm.horizontalDatum != 2)
			{
				fail("Invalid DTM horizontal datum");
			}

			const bool nad83 = dtm.horizontalDatum == 2;

			if (dtm.system == 1) { // UTM
				if (dtm.zone < 1 || dtm.zone > 60)
					fail("Invalid DTM UTM zone");

				if (horizontal.SetWellKnownGeogCS(
					nad83 ? "NAD83" : "NAD27"
				) != OGRERR_NONE ||
					horizontal.SetUTM(dtm.zone, TRUE) != OGRERR_NONE)
				{
					fail("Failed to construct DTM UTM CRS");
				}
			}
			else if (dtm.system == 2) { // State Plane
				if (horizontal.SetStatePlane(
					dtm.zone, nad83
				) != OGRERR_NONE)
				{
					fail("Invalid DTM State Plane zone");
				}
			}
			else {
				fail("Invalid DTM coordinate system");
			}

			haveHorizontal = true;
		}

		if (haveHorizontal) {
			OGRSpatialReference result(horizontal);

			int verticalEPSG = 0;

			if (dtm.verticalDatum == 1) { // NGVD29
				verticalEPSG = 5702;
			}
			else if (dtm.verticalDatum == 2) { // NAVD88
				verticalEPSG = 5703;
			}
			else if (dtm.verticalDatum != 0 &&
				dtm.verticalDatum != 3)
			{
				fail("Invalid DTM vertical datum");
			}

			if (verticalEPSG != 0) {
				OGRSpatialReference vertical;

				if (vertical.importFromEPSG(verticalEPSG) != OGRERR_NONE)
					fail("Failed to construct DTM vertical CRS");

				OGRSpatialReference compound;

				const std::string name =
					std::string(horizontal.GetName()) +
					" + " + vertical.GetName();

				if (compound.SetCompoundCS(
					name.c_str(),
					&horizontal,
					&vertical
				) != OGRERR_NONE)
				{
					fail("Failed to construct compound DTM CRS");
				}

				result = compound;
			}

			// GRS80 (code 3) cannot be compounded as simply and cleanly as the other vertical datums, and is ignored
			*this = CoordRef(&result);
		}

		if (dtm.zUnits == 1) {
			_zUnits = linearUnitPresets::meter;
		}
		else if (dtm.zUnits == 0) {
			_zUnits = linearUnitPresets::usSurveyFoot;
		}
		else {
			fail("Invalid DTM Z units");
		}
	}

	std::string CoordRef::getPrettyWKT() const {
		if (isEmpty()) {
			return std::string("");
		}
		auto simplifiedOpt = threadSafeGetWkt(_p, PJ_WKT2_2019_SIMPLIFIED, nullptr);
		if (!simplifiedOpt.has_value()) {
			return getCompleteWKT();
		}
		std::string simplified{ simplifiedOpt.value() };


		if (!simplified.empty()) {
			CoordRef reconstructed{ simplified };

			if (isSame(reconstructed)) {
				return simplified;
			}
		}

        //fallback to displaying the complete WKT if the simplified version is not equivalent
		return getCompleteWKT();
	}

	std::string CoordRef::getCompleteWKT() const
	{
		if (isEmpty()) {
			return std::string("");
		}

		auto wktOpt = threadSafeGetWkt(_p, PJ_WKT2_2019, nullptr);
		if (!wktOpt.has_value()) {
            throw UnableToDeduceCRSException("Failed to get WKT from PROJ");
		}
		std::string out{ wktOpt.value() };
		return out;
	}

	std::string CoordRef::getSingleLineWKT() const
	{
		if (isEmpty()) {
			return std::string("");
		}
        const char* const options[] = { "MULTILINE=NO", nullptr };
		auto wktOpt = threadSafeGetWkt(_p, PJ_WKT2_2019, options);
        if (!wktOpt.has_value()) {
            throw UnableToDeduceCRSException("Failed to get WKT from PROJ");
        }
		std::string out{ wktOpt.value() };
		return out;
	}

	std::string CoordRef::getShortName() const
	{
		if (isEmpty()) {
			return "Unknown";
		}
        const char* name = proj_get_name(_p.get());
		if (!name) {
            throw UnableToDeduceCRSException("Failed to get name from PROJ");
		}
		return std::string{name};
	}

	bool CoordRef::isEmpty() const {
		return _p.empty();
	}

	bool CoordRef::isSame(const CoordRef& other) const {
		if (_p.empty() && other._p.empty()) {
			return true;
		}
		if (_p.id() == other._p.id()) {
			return true;
		}
		return proj_is_equivalent_to_with_ctx(ProjContextByThread::get(), _p.get(), other._p.get(), PJ_COMP_EQUIVALENT);
	}

	bool CoordRef::isConsistentHoriz(const CoordRef& other) const {
		if (isEmpty() || other.isEmpty()) {
			return true;
		}

		uint64_t thisId = _p.id();
		uint64_t otherId = other._p.id();

		if (thisId == otherId) {
			return true;
		}

		static std::mutex cacheMutex;
		static std::unordered_map<
			std::pair<std::uint64_t, std::uint64_t>,
			bool,
			PairPJHasher
		> cache;

		static constexpr size_t MAX_CACHE_SIZE = 1000;

		auto key = std::make_pair(
			std::min(thisId, otherId),
			std::max(thisId, otherId)
		);

		{
			std::scoped_lock lock{ cacheMutex };
			auto it = cache.find(key);
			if (it != cache.end()) {
				return it->second;
			}
		}

		bool result = false;
		if (isSame(other)) {
			result = true;
		}
		
		if (!result) {
			ThreadSafeSharedPJ thishoriz = getHorizontalCrs(_p);
			ThreadSafeSharedPJ otherhoriz = getHorizontalCrs(other._p);
			result = proj_is_equivalent_to_with_ctx(
				ProjContextByThread::get(),
				thishoriz.get(),
				otherhoriz.get(),
				PJ_COMP_EQUIVALENT
			);
		}

		{
			std::scoped_lock lock{ cacheMutex };
			if (cache.size() >= MAX_CACHE_SIZE) {
				cache.clear();
			}
			cache[key] = result;
		}

		return result;
	}

	bool CoordRef::isConsistentZUnits(const CoordRef& other) const {
		return _zUnits.isConsistent(other.getZUnits());
	}

	bool CoordRef::isConsistent(const CoordRef& other) const {
		return isConsistentHoriz(other) && isConsistentZUnits(other);
	}

	bool CoordRef::isProjected() const {
		if (isEmpty()) {
			return true;
		}
        ThreadSafeSharedPJ horiz = getHorizontalCrs(_p);
		if (horiz && proj_get_type(horiz.get()) == PJ_TYPE_PROJECTED_CRS) {
			return true;
        }
		return false;
	}

	std::optional<LinearUnit> CoordRef::getXYLinearUnits() const {
		if (isEmpty()) {
			return linearUnitPresets::unknownLinear;
		}
		if (!isProjected()) {
			return std::optional<LinearUnit>();
		}

		ThreadSafeSharedPJ horiz = getHorizontalCrs(_p);
		if (!horiz) {
			return linearUnitPresets::unknownLinear;
        }

		ThreadSafeSharedPJ cs(proj_crs_get_coordinate_system(ProjContextByThread::get(), horiz.get()));
		if (!cs) {
			return std::optional<LinearUnit>();
		}

		double convFactor = 0;
		const char* unitName = nullptr; //I'm pretty sure the string that's being put here will be cleaned up when cs is destroyed

		proj_cs_get_axis_info(ProjContextByThread::get(), cs.get(), 0,
			nullptr, nullptr, nullptr,
			&convFactor, &unitName,
			nullptr, nullptr);
		if (unitName == nullptr) {
			return linearUnitPresets::unknownLinear;
		}
		return LinearUnit(std::string(unitName), convFactor);
	}

	//returns the Z units of the CRS
	//If there's no vertical datum, it returns a Unit object which is unknown, but has the same convfactor as the horizontal units
	const LinearUnit& CoordRef::getZUnits() const {
		return _zUnits;
	}

	void CoordRef::setZUnits(const LinearUnit& zUnits) {
		_zUnits = zUnits;
	}

	bool CoordRef::hasVertDatum() const {
		return proj_get_type(_p.get()) == PJ_TYPE_COMPOUND_CRS;
	}

	std::string CoordRef::getEPSG() const {
		if (isEmpty()) {
			return "Unknown";
		}
		PJ_TYPE t = proj_get_type(_p.get());

		auto epsgFromCRS = [&](const ThreadSafeSharedPJ& pj)->std::string {
			PJIdentifyWrapper matches{ pj };
			if (!proj_list_get_count(matches.getObjList())) {
				return "Unknown";
			}
			ThreadSafeSharedPJ epsgcrs = ThreadSafeSharedPJ(
				proj_list_get(
					ProjContextByThread::get(),
					matches.getObjList(),
					0
				)
			);

			const char* code = proj_get_id_code(epsgcrs.get(), 0);
			if (code == nullptr) {
				return "Unknown";
			}

			if (!proj_is_equivalent_to(
				pj.get(),
				epsgcrs.get(),
				PJ_COMP_EQUIVALENT)) {
				return "Unknown";
			}

			std::string out{ code };
			return out;
		};

		if (t != PJ_TYPE_COMPOUND_CRS) {
			return epsgFromCRS(_p);
		}
		else {
			ThreadSafeSharedPJ horiz = getSubCrs(_p, 0);
			std::string out = epsgFromCRS(horiz);
			ThreadSafeSharedPJ vert = getSubCrs(_p, 1);
			out = out + '+' + epsgFromCRS(vert);
			return out;
		}

	}

	CoordRef CoordRef::getCleanEPSG() const
	{
		std::string epsg = getEPSG();

		if (epsg.find("Unknown") != std::string::npos) {
			return *this;
		}

		CoordRef candidate{ epsg };
		if (!isSame(candidate)) {
			return *this;
		}
		candidate.setZUnits(getZUnits());

		return candidate;
	}

	PJ* CoordRef::getPtr() const
	{
		return _p.get();
	}

	const ThreadSafeSharedPJ& CoordRef::getSharedPtr() const {
		return _p;
	}

	OGRSpatialReference* CoordRef::gdalSpatialRef() const
	{
		if (!_p) {
			return nullptr;
		}

		std::call_once(_gdalCache->initFlag, [this]() {
			_gdalCache->spatialRef =
				ogrSpatialRefFromWkt(getCompleteWKT());
			});

		return _gdalCache->spatialRef.get();
	}

	size_t CoordRef::hash() const
	{
		size_t h1 = std::hash<std::uint64_t>{}(_p.id());
		size_t h2 = std::hash<std::string>{}(_zUnits.name());

		return (h1 << 1) ^ h2;
	}

	bool CoordRef::equalForHash(const CoordRef& other) const
	{
		return _p.id() == other._p.id()
			&& _zUnits == other._zUnits;
	}

	void CoordRef::_crsFromString(const std::string& s) {
		if (!s.size()) {
			_p = ThreadSafeSharedPJ();
			return;
		}
		std::ifstream ifs;
		ifs.open(s);
		if (!ifs) { //if it isn't an openable file, then we check in with proj
			if (s[0] == '+') { //only a proj-string should start with +
				_p = projCreateWrapper(s + " +type=crs"); //not all methods of producing a proj-string will have this, and it's important to make PROJ realize I'm trying to define a CRS
			}
			else if (std::isdigit(static_cast<unsigned char>(s[0]))) { //likely an ill-formatted EPSG code
				_p = projCreateWrapper("EPSG:" + s);
			}
			else {
				_p = projCreateWrapper(s);
			}
		}
		ifs.close();
        if (!isEmpty()) {
            return;
        }

		if (s.size() < 4) { //not enough characters to be a filename with an extension
			throw UnableToDeduceCRSException("No extension in " + s);
		}
		std::string ext = s.substr(s.size() - 4, 4);
		std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c){ return std::tolower(c); });

		if (ext == ".prj") {
			_crsFromPrj(s);
			return;
		}
		if (ext == ".las" || ext == ".laz") {
			LasIO l{ s };
			_crsFromLasIO(l);
			return;
		}

		_crsFromRaster(s);
		if (isEmpty()) {
			_crsFromVector(s);
		}

		if (isEmpty()) {
			throw UnableToDeduceCRSException("Unable to get a CRS from " + s);
		}
	}

	void CoordRef::_crsFromLasIO(const LasIO& las)
	{
		const LasVLRs& vlrs = las.vlrs;

		if (las.header.isWKT()) {
			_p = projCreateWrapper(vlrs.wkt);
			return;
		}

		if (!vlrs.gtifKeys.size()) {
			return; //las file doesn't have a defined CRS
		}
		size_t nKeys = vlrs.gtifKeys[0].header.numberOfKeys;
		if (nKeys > vlrs.gtifKeys.size() - 1) {
			throw InvalidLasFileException("Truncated GeoTIFF key directory");
		}
		if (vlrs.gtifDoubleParams.size() % sizeof(double) != 0) {
			throw InvalidLasFileException("Invalid GeoTIFF double parameter length");
		}

		tiffWrapper t{};
		TIFFMethod method;
		GTIFSetSimpleTagsMethods(&method);

		if (!ST_SetKey(t.ptr, gtifKeysCode, ((int)vlrs.gtifKeys.size() * sizeof(gtifKey)) / sizeof(std::uint16_t), STT_SHORT, (void*)vlrs.gtifKeys.data())) {
			throw InvalidLasFileException("Failed to set GeoTIFF keys");
		}
		if (vlrs.gtifDoubleParams.size()) {
			if (!ST_SetKey(t.ptr, gtifDoublesCode, (int)vlrs.gtifDoubleParams.size() / sizeof(double), STT_DOUBLE, (void*)vlrs.gtifDoubleParams.data())) {
				throw InvalidLasFileException("Failed to set GeoTIFF double parameters");
			}
		}
		if (vlrs.gtifAsciiParams.size()) {
			if (!ST_SetKey(t.ptr, gtifAsciiCode, (int)vlrs.gtifAsciiParams.size(), STT_ASCII, (void*)vlrs.gtifAsciiParams.data())) {
				throw InvalidLasFileException("Failed to set GeoTIFF ASCII parameters");
			}
		}

		gtifWrapper g{ t,&method };

		if (g.ptr == nullptr) {
			return; //we did our best
		}

		GTIFDefn defn;
		if (GTIFGetDefn(g.ptr, &defn)) {
			char* wkt = GTIFGetOGISDefn(g.ptr, &defn);
			if (wkt) {
				_p = projCreateWrapper(wkt);
				VSIFree(wkt);
			}
		}
	}

	void CoordRef::_crsFromPrj(const std::string& s)
	{
		UniqueCslString wgp = cslLoadWrapper(s);
		OGRSpatialReference osr{};
		osr.importFromESRI(wgp.get());
		if (osr.IsEmpty()) {
			throw UnableToDeduceCRSException("Failed to read CRS from " + s);
		}
		_p = sharedPJFromOSR(osr);
	}

	void CoordRef::_crsFromRaster(const std::string& s)
	{
		auto rast = rasterGDALWrapper(s);
		if (rast) {
			const char* r_crs = rast->GetProjectionRef();

			if (r_crs == nullptr) {
				_p = ThreadSafeSharedPJ();
				return;
			}
			_p = projCreateWrapper(std::string(r_crs));
		}
	}

	void CoordRef::_crsFromVector(const std::string& s)
	{
		auto vect = vectorGDALWrapper(s);
		if (vect) {
			OGRLayer* layer = vect->GetLayer(0);
			if (!layer) {
				_p = ThreadSafeSharedPJ();
				return;
			}
			OGRSpatialReference* osr = layer->GetSpatialRef();
			if (!osr) {
				_p = ThreadSafeSharedPJ();
				return;
			}
			_p = sharedPJFromOSR(*osr);
		}
	}

	LinearUnit CoordRef::_inferZUnits() {
		if (isEmpty()) {
			return linearUnitPresets::unknownLinear;
		}
		PJ_TYPE t = proj_get_type(_p.get());
		if (t != PJ_TYPE_COMPOUND_CRS) {
			std::optional<LinearUnit> u = getXYLinearUnits();
			return u.value_or(linearUnitPresets::unknownLinear);
		}
		ThreadSafeSharedPJ vert = getSubCrs(_p, 1);
		ThreadSafeSharedPJ cs(
			proj_crs_get_coordinate_system(ProjContextByThread::get(), vert.get())
		);
		double convFactor = 0;
		const char* unitName = nullptr; //I'm pretty sure the string that's being put here will be cleaned up when cs is destroyed
		proj_cs_get_axis_info(ProjContextByThread::get(), cs.get(), 0,
			nullptr, nullptr, nullptr,
			&convFactor, &unitName,
			nullptr, nullptr);
		std::string strName;
		if (!unitName) {
			strName = "unknown";
		}
		else {
            strName = std::string(unitName);
		}
		return LinearUnit(strName, convFactor);
	}

	ThreadSafeSharedPJ CoordRef::_internPJ(const ThreadSafeSharedPJ& p) {
		if (!p) {
			return p;
		}

		static std::unordered_map<
			std::string, ThreadSafeSharedPJ
		> cache;

		static std::mutex mutex;

		// Serialize outside the lock.
		auto wktOpt = threadSafeGetWkt(p, PJ_WKT2_2019, nullptr);
		if (!wktOpt.has_value()) {
			return p;
		}
		std::string key{ wktOpt.value() };

		std::scoped_lock lock{ mutex };

		auto [it, inserted] =
			cache.try_emplace(std::move(key), p);

		return it->second;
	}

	bool CoordRefComparator::operator()(const CoordRef& a, const CoordRef& b) const
	{
        return a.equalForHash(b);
	}

	size_t CoordRefHasher::operator()(const CoordRef& a) const
	{
        return a.hash();
	}

}