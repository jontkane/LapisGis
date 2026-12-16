#include "LapisGis.hpp"

namespace lapis {

	static std::string executableFilePath() {
		int length = wai_getExecutablePath(nullptr, 0, nullptr);
		if (length <= 0) {
			throw LapisGisException("Unable to determine executable path");
		}

		std::string path(static_cast<size_t>(length), '\0');
		if (wai_getExecutablePath(path.data(), length, nullptr) != length) {
			throw LapisGisException("Unable to retrieve executable path");
		}

		return std::filesystem::path(path).parent_path().string();
	}

    bool lapisGisInit(const std::string& projDbPath)
    {
        static bool initialized = false;
        static std::mutex initMutex;
        std::scoped_lock lock{ initMutex };
		if (initialized) {
			return true;
        }
		if (!setProjDefaultDirectory(
			projDbPath.empty() ? executableFilePath() : projDbPath)) {
			return false;
		}

		if (!projDbExists()) {
			return false;
		}
		
#ifdef WIN32
        _putenv_s("PROJ_NETWORK", "OFF");
        _putenv_s("GDAL_DRIVER_PATH", "");
        _putenv_s("GDAL_SKIP", "");
#endif
		initialized = true;
		return true;
    }
}
