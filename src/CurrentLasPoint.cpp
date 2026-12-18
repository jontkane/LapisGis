#include"gis_pch.hpp"
#include"CurrentLasPoint.hpp"
#include"GisExceptions.hpp"

namespace lapis {
	CurrentLasPoint::CurrentLasPoint(const std::string& file) {

		_las = LasIO(file);

		_buffer.resize((size_t)_las.header.PointLength);

		try {
			_setFromLasIO(_las);
		}
		catch (const std::exception& e) {
            //unifying errors; failure to open a las file should always be an InvalidLasFileException
			throw InvalidLasFileException("Failed to set from LasIO: " + std::string(e.what()));
		}
		_nPoints = _las.header.NumberOfPoints();

		_ispoint14 = _las.header.PointFormat() >= 6;

		_versionMinor = _las.header.VersionMinor;

		_currentPoint = 0;
		_updateXYZ();
	}

	size_t CurrentLasPoint::nPoints() const
	{
		return _nPoints;
	}

	size_t CurrentLasPoint::nPointsRemaining() const
	{
		return _nPoints - _currentPoint;
	}
	bool CurrentLasPoint::hasMorePoints() const
	{
		return nPointsRemaining() > 0;
	}

}