#pragma once
#ifndef LAPIS_DISKBACKEDRASTER_H
#define LAPIS_DISKBACKEDRASTER_H
#include"Alignment.hpp"

namespace lapis {

    template<class T>
    class DiskBackedRaster : public Alignment {
    public:
        DiskBackedRaster() = delete;
        DiskBackedRaster(const Alignment& a, const std::string& filename,
            const std::string driver = "GTiff", T noDataValue = -9999);  // Create new file
        DiskBackedRaster(const std::string& filename, int band = 1);  // Open existing file

        DiskBackedRaster(const DiskBackedRaster&) = delete;
        DiskBackedRaster(DiskBackedRaster&&) = default;
        ~DiskBackedRaster() = default;
        DiskBackedRaster& operator=(DiskBackedRaster&&) = default;
        DiskBackedRaster& operator=(const DiskBackedRaster&) = delete;

        std::optional<T> atCell(cell_t cell) const;
        std::optional<T> atRC(const rowcol_t row, const rowcol_t col) const;
        std::optional<T> atXY(const coord_t x, const coord_t y) const;

        std::optional<T> operator[](cell_t cell) const;
        std::optional<T> atCellUnsafe(cell_t cell) const;
        std::optional<T> atRCUnsafe(const rowcol_t row, const rowcol_t col) const;
        std::optional<T> atXYUnsafe(const coord_t x, const coord_t y) const;

        void setCell(cell_t cell, T value);
        void setCell(cell_t cell, std::optional<T> value);
        void setCellUnsafe(cell_t cell, T value);
        void setCellUnsafe(cell_t cell, std::optional<T> value);
        void setRC(const rowcol_t row, const rowcol_t col, T value);
        void setRC(const rowcol_t row, const rowcol_t col, std::optional<T> value);
        void setRCUnsafe(const rowcol_t row, const rowcol_t col, T value);
        void setRCUnsafe(const rowcol_t row, const rowcol_t col, std::optional<T> value);
        void setXY(const coord_t x, const coord_t y, T value);
        void setXY(const coord_t x, const coord_t y, std::optional<T> value);
        void setXYUnsafe(const coord_t x, const coord_t y, T value);
        void setXYUnsafe(const coord_t x, const coord_t y, std::optional<T> value);

        void flush();

        std::filesystem::path filename() const;

    private:
        UniqueGdalDataset _dataset;
        T _noDataValue;
        GDALRasterBand* _band;

        mutable std::unique_ptr<std::mutex> _mut;

        static GDALDataType GDT();

    };
    template<class T>
    inline GDALDataType DiskBackedRaster<T>::GDT()
    {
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
        return GDT_Unknown;
    }

    template<class T>
    inline DiskBackedRaster<T>::DiskBackedRaster(const Alignment& a, const std::string& filename, const std::string driver, T noDataValue)
        : Alignment(a), _mut(std::make_unique<std::mutex>()),
        _dataset(makeUniqueGdalDataset(nullptr)) //initializing with nullptr because it doens't have a default constructor
    {
        if (GDT() == GDT_Unknown) {
            throw std::runtime_error("Invalid value type for DiskBackedRaster");
        }
        if (GDT() == GDT_Int64 || GDT() == GDT_UInt64) {
            throw std::runtime_error("DiskBackedRaster does not support 64-bit integer types");
        }
        gdalAllRegisterThreadSafe();

        _dataset = gdalCreateWrapperRaster(driver, filename, ncol(), nrow(), GDT());
        if (!_dataset) {
            throw std::runtime_error("Failed to create raster file: " + filename);
        }
        std::array<double, 6> gt = { _xmin, _xres, 0, _ymax, 0, -(_yres) };
        _dataset->SetGeoTransform(gt.data());
        _dataset->SetProjection(_crs.getCompleteWKT().c_str());

        _band = _dataset->GetRasterBand(1);
        if (!_band) {
            throw std::runtime_error("Failed to get raster band: 1");
        }
        _noDataValue = noDataValue;
        _band->SetNoDataValue(static_cast<double>(_noDataValue));
    }
    template<class T>
    inline DiskBackedRaster<T>::DiskBackedRaster(const std::string& filename, int band)
        : Alignment(filename), _mut(std::make_unique<std::mutex>())
    {
        if (GDT() == GDT_Unknown) {
            throw std::runtime_error("Invalid value type for DiskBackedRaster");
        }
        _dataset = rasterGDALWrapper(filename, true);
        if (!_dataset) {
            throw std::runtime_error("Failed to open raster file: " + filename);
        }
        _band = _dataset->GetRasterBand(band);
        if (!_band) {
            throw std::runtime_error("Failed to get raster band: " + std::to_string(band));
        }
        _noDataValue = static_cast<T>(_band->GetNoDataValue());
    }
    template<class T>
    inline std::optional<T> DiskBackedRaster<T>::atCell(cell_t cell) const
    {
        _checkCell(cell);
        return atCellUnsafe(cell);
    }
    template<class T>
    inline std::optional<T> DiskBackedRaster<T>::atRC(const rowcol_t row, const rowcol_t col) const
    {
        _checkRow(row);
        _checkCol(col);
        return atRCUnsafe(row, col);
    }
    template<class T>
    inline std::optional<T> DiskBackedRaster<T>::atXY(const coord_t x, const coord_t y) const
    {
        _checkX(x);
        _checkY(y);
        return atXYUnsafe(x, y);
    }
    template<class T>
    inline std::optional<T> DiskBackedRaster<T>::operator[](cell_t cell) const
    {
        return atCellUnsafe(cell);
    }
    template<class T>
    inline std::optional<T> DiskBackedRaster<T>::atCellUnsafe(cell_t cell) const
    {
        return atRCUnsafe(rowFromCellUnsafe(cell), colFromCellUnsafe(cell));
    }
    template<class T>
    inline std::optional<T> DiskBackedRaster<T>::atRCUnsafe(const rowcol_t row, const rowcol_t col) const
    {
        std::scoped_lock lock(*_mut);
        T value;
        CPLErr err = _band->RasterIO(GF_Read, col, row, 1, 1, &value, 1, 1, GDT(), 0, 0);
        if (err != CE_None) {
            throw std::runtime_error("RasterIO failed");
        }
        if (value == _noDataValue) {
            return std::nullopt;
        }
        return value;
    }
    template<class T>
    inline std::optional<T> DiskBackedRaster<T>::atXYUnsafe(const coord_t x, const coord_t y) const
    {
        return atRCUnsafe(rowFromYUnsafe(y), colFromXUnsafe(x));
    }
    template<class T>
    inline void DiskBackedRaster<T>::setCell(cell_t cell, T value)
    {
        _checkCell(cell);
        setCellUnsafe(cell, value);
    }
    template<class T>
    inline void DiskBackedRaster<T>::setCell(cell_t cell, std::optional<T> value)
    {
        _checkCell(cell);
        setCellUnsafe(cell, value);
    }
    template<class T>
    inline void DiskBackedRaster<T>::setCellUnsafe(cell_t cell, T value)
    {
        setRCUnsafe(rowFromCellUnsafe(cell), colFromCellUnsafe(cell), value);
    }
    template<class T>
    inline void DiskBackedRaster<T>::setCellUnsafe(cell_t cell, std::optional<T> value)
    {
        setRCUnsafe(rowFromCellUnsafe(cell), colFromCellUnsafe(cell), value);
    }
    template<class T>
    inline void DiskBackedRaster<T>::setRC(const rowcol_t row, const rowcol_t col, T value)
    {
        _checkRow(row);
        _checkCol(col);
        setRCUnsafe(row, col, value);
    }
    template<class T>
    inline void DiskBackedRaster<T>::setRC(const rowcol_t row, const rowcol_t col, std::optional<T> value)
    {
        _checkRow(row);
        _checkCol(col);
        setRCUnsafe(row, col, value);
    }
    template<class T>
    inline void DiskBackedRaster<T>::setRCUnsafe(const rowcol_t row, const rowcol_t col, T value)
    {
        std::scoped_lock lock(*_mut);
        CPLErr err = _band->RasterIO(GF_Write, col, row, 1, 1, &value, 1, 1, GDT(), 0, 0);
        if (err != CE_None) {
            throw std::runtime_error("RasterIO failed");
        }
    }
    template<class T>
    inline void DiskBackedRaster<T>::setRCUnsafe(const rowcol_t row, const rowcol_t col, std::optional<T> value)
    {
        if (!value.has_value()) {
            setRCUnsafe(row, col, _noDataValue);
        }
        else {
            setRCUnsafe(row, col, value.value());
        }
    }
    template<class T>
    inline void DiskBackedRaster<T>::setXY(const coord_t x, const coord_t y, T value)
    {
        _checkX(x);
        _checkY(y);
        setXYUnsafe(x, y, value);
    }
    template<class T>
    inline void DiskBackedRaster<T>::setXY(const coord_t x, const coord_t y, std::optional<T> value)
    {
        _checkX(x);
        _checkY(y);
        setXYUnsafe(x, y, value);
    }
    template<class T>
    inline void DiskBackedRaster<T>::setXYUnsafe(const coord_t x, const coord_t y, T value)
    {
        setRCUnsafe(rowFromYUnsafe(y), colFromXUnsafe(x), value);
    }
    template<class T>
    inline void DiskBackedRaster<T>::setXYUnsafe(const coord_t x, const coord_t y, std::optional<T> value)
    {
        setRCUnsafe(rowFromYUnsafe(y), colFromXUnsafe(x), value);
    }
    template<class T>
    inline void DiskBackedRaster<T>::flush() {
        if (_dataset) {
            std::scoped_lock lock(*_mut);
            _dataset->FlushCache();
        }
    }
    template<class T>
    inline std::filesystem::path DiskBackedRaster<T>::filename() const
    {
        return std::filesystem::path(_dataset->GetDescription());
    }
}

#endif