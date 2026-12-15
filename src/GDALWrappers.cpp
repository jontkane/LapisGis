#include"gis_pch.hpp"
#include"GDALWrappers.hpp"
#include"CoordRef.hpp"


namespace lapis {

	void gdalAllRegisterThreadSafe()
	{
		static std::once_flag flag;
		std::call_once(flag, []() {
			GDALAllRegister();
			});
	}
	UniqueGdalDataset makeUniqueGdalDataset(GDALDataset* p)
	{
		return UniqueGdalDataset(p,
			[](GDALDataset* x) {
				if (x) {
					GDALClose(x);
				}
			}
		);
	}
	UniqueGdalDataset gdalCreateWrapperRaster(const std::string& driver, const std::string& file, int ncol, int nrow, GDALDataType gdt)
	{
		gdalAllRegisterThreadSafe();
		GDALDriver* d = GetGDALDriverManager()->GetDriverByName(driver.c_str());
        if (!d) {
            return makeUniqueGdalDataset(nullptr);
        }
		return makeUniqueGdalDataset(d->Create(file.c_str(), ncol, nrow, 1, gdt, nullptr));
	}
	UniqueGdalDataset gdalCreateWrapperVector(const std::string& file)
	{
		gdalAllRegisterThreadSafe();
		GDALDriver* d = GetGDALDriverManager()->GetDriverByName("ESRI Shapefile");
		if (!d) {
            return makeUniqueGdalDataset(nullptr);
		}
        return makeUniqueGdalDataset(d->Create(file.c_str(), 0, 0, 0, GDT_Unknown, nullptr));
	}
	UniqueGdalDataset rasterGDALWrapper(const std::string& filename, bool update)
	{
		gdalAllRegisterThreadSafe();
		return makeUniqueGdalDataset((GDALDataset*)GDALOpenEx(filename.c_str(), GDAL_OF_RASTER | (update ? GDAL_OF_UPDATE : GDAL_OF_READONLY),
			nullptr, nullptr, nullptr));
	}
	UniqueGdalDataset vectorGDALWrapper(const std::string& filename)
	{
		gdalAllRegisterThreadSafe();
		return makeUniqueGdalDataset((GDALDataset*)GDALOpenEx(filename.c_str(), GDAL_OF_VECTOR,
			nullptr, nullptr, nullptr));
	}
	UniqueCslString cslLoadWrapper(const std::string& filename)
	{
		return UniqueCslString(CSLLoad(filename.c_str()),
			[](char** x) {
				CSLDestroy(x);
			}
		);
	}
	UniqueGdalString exportToWktWrapper(const OGRSpatialReference& osr)
	{
		char* out = nullptr;
		if (osr.exportToWkt(&out) != OGRERR_NONE) {
            return UniqueGdalString(nullptr,
                [](char* x) {
                    if (x) {
                        CPLFree(x);
                    }
                }
            );
		}
		return UniqueGdalString(out,
			[](char* x) {
				if (x) {
					CPLFree(x);
				}
			}
		);
	}
	SharedOGRSpatialRef ogrSpatialRefFromWkt(const std::string& wkt)
	{
		SharedOGRSpatialRef osr(
			new OGRSpatialReference(),
			[](OGRSpatialReference* x) {
				if (x) {
					x->Release();
				}
			}
        );
		if (osr->importFromWkt(wkt.c_str()) != OGRERR_NONE) {
			return {};
		}

		return osr;
	}
	UniqueOGRFeature createFeatureWrapper(OGRLayer* layer)
	{
		return UniqueOGRFeature(
			OGRFeature::CreateFeature(layer->GetLayerDefn()),
			[](OGRFeature* x) {
				if (x) {
					OGRFeature::DestroyFeature(x);
				}
			}
		);
	}
}