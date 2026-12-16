#include"dtm.hpp"

namespace lapis {
    DtmHeader DtmHeader::read(const std::string& filename) {

        std::ifstream f(filename, std::ios::binary);

        if (!f) throw InvalidRasterFileException("Cannot open DTM: " + filename);

        std::array<unsigned char, 200> b{};

        if (!f.read(reinterpret_cast<char*>(b.data()), b.size()))
            throw InvalidRasterFileException("Truncated DTM header: " + filename);

        if (std::memcmp(b.data(), "PLANS-PC BINARY .DTM", 20) != 0)
            throw InvalidRasterFileException("Invalid DTM signature: " + filename);

        auto get = [&b](std::size_t off, auto tag) {
            using V = decltype(tag);
            static_assert(std::is_trivially_copyable_v<V>);
            V v{};
            std::memcpy(&v, b.data() + off, sizeof(V));
            return v;
            };

        DtmHeader h;
        h.version = get(82, float{});

        h.x = get(86, double{});
        h.y = get(94, double{});

        h.rotation = get(118, double{});
        h.dx = get(126, double{});
        h.dy= get(134, double{});

        h.cols = get(142, std::int32_t{});
        h.rows = get(146, std::int32_t{});

        h.xyUnits = get(150, std::int16_t{});
        h.zUnits = get(152, std::int16_t{});

        h.dataType = get(154, std::int16_t{});

        h.system = get(156, std::int16_t{});

        h.zone = get(158, std::int16_t{});
        h.horizontalDatum = get(160, std::int16_t{});
        h.verticalDatum = get(162, std::int16_t{});

        if (h.rows <= 0 || h.cols <= 0 || !std::isfinite(h.dx) || !std::isfinite(h.dy) ||
            h.dx <= 0 || h.dy <= 0 || !std::isfinite(h.x) || !std::isfinite(h.y) ||
            h.rotation != 0 || h.dataType < 0 || h.dataType > 3)
            throw std::runtime_error("Invalid or unsupported DTM header: " + filename);

        f.seekg(0, std::ios::end);
        auto end = f.tellg();

        if (end < 0 || static_cast<uint64_t>(end) < headerSize) {
            throw InvalidRasterFileException("Truncated DTM raster: " + filename);
        }

        uint64_t available = static_cast<uint64_t>(end) - headerSize;
        uint64_t cells = static_cast<uint64_t>(h.rows) * h.cols;

        if (cells > available / h.bytesPerSample()) {
            throw InvalidRasterFileException("Truncated DTM raster: " + filename);
        }

        return h;
    }
    std::size_t DtmHeader::bytesPerSample() const {
        switch (dataType) {
        case 0: return 2;
        case 1: return 4;
        case 2: return 4;
        case 3: return 8;
        }
        throw std::runtime_error("Invalid DTM datatype");
    }
    bool isDtmFile(const std::string& s) {
        namespace fs = std::filesystem;
        if (!fs::exists(s) || !fs::is_regular_file(s)) return false;
        std::string extlower = fs::path(s).extension().string();
        std::transform(extlower.begin(), extlower.end(), extlower.begin(), [](unsigned char c) { return std::tolower(c); });
        if (extlower != ".dtm") return false;
        return true;
    }
}