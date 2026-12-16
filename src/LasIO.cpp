#include"gis_pch.hpp"
#include"GisExceptions.hpp"
#include"LasIO.hpp"

namespace lapis {
	LasIO::LasIO(const std::string& filename) : _ifs(std::make_unique<std::ifstream>(filename, std::ios::binary)) {
		
		std::ifstream& ifs = *_ifs;
		if (!ifs) {
			throw lapis::InvalidLasFileException("Unable to open file " + filename);
		}

		ifs.seekg(0, std::ios::end);
		auto end = ifs.tellg();

		if (end < 0) {
			throw InvalidLasFileException("Unable to determine LAS/LAZ file size");
		}

		_fileSize = static_cast<uint64_t>(end);

		ifs.seekg(0, std::ios::beg);
		if (!ifs) {
			throw InvalidLasFileException("Unable to seek in LAS/LAZ file");
		}

		_readHeader();
        if (header.PointFormat() == 4 || header.PointFormat() == 5 || header.PointFormat() == 9 || header.PointFormat() == 10) {
            throw InvalidLasFileException("Point formats 4, 5, 9, and 10 (full wave form) are not supported");
        }

		ifs.seekg(header.HeaderSize, std::ios_base::beg);

		_readVLRs<std::uint16_t>(header.NumberOfVLRs, header.OffsetToPointData);


		if (header.NumberOfEVLRs != 0) {
			_checkFileRange(header.StartOfEVLRs, 0);
			ifs.seekg(header.StartOfEVLRs, std::ios::beg);
			_readVLRs<std::uint64_t>(header.NumberOfEVLRs, _fileSize);
		}

		if (header.isCompressed()) {
			if (!_foundCompressionInfo) {
				throw InvalidLasFileException("Compressed LAS file has no LASzip VLR");
			}
			_initChunks();
		}

		std::streampos offset = header.isCompressed() ? header.OffsetToPointData + sizeof(uint64_t) : header.OffsetToPointData;
		_ifs->seekg(offset, std::ios_base::beg);

		_pointInChunk = 0;
	}

	void LasIO::_readHeader() {
		std::ifstream& ifs = *_ifs;
		std::array<char, 4> filesignature{};
		_readBuffer(filesignature.data(), 4); //File Signature ("LASF")
		std::string filesig_str{ filesignature.data(), 4 };
		if (filesig_str != "LASF") {
			throw lapis::InvalidLasFileException("Not a LAS/LAZ file");
		}

		const std::streamsize skipToGlobalEncoding = 2ll; //File Source ID
		ifs.seekg(skipToGlobalEncoding, std::ios_base::cur);
		_readBytes(&header.GlobalEncoding);

		constexpr std::streamsize skipToVersion = 4ll //Project ID - GUID data 1
			+ 2ll //Project ID - GUID data 2
			+ 2ll //Project ID - GUID data 3
			+ 8ll //Project IS - GUID data 4
			;
		ifs.seekg(skipToVersion, std::ios_base::cur);
		_readBytes(&header.VersionMajor); //Version Major
		_readBytes(&header.VersionMinor); //Version Minor

		if (header.VersionMajor != 1 || header.VersionMinor > 4) { //neither 2.0 nor 1.5 exist yet, better to fail gracefully if they come out than trip on our faces
			throw lapis::InvalidLasFileException("Unsupported LAS format");
		}

		constexpr std::streamsize skipToYear = 32ll //System identifier
			+ 32ll //Generating software
			+ 2ll; //File creation day of year
		
		ifs.seekg(skipToYear, std::ios_base::cur);
		_readBytes(&header.FileCreationYear); //File creation year

		_readBytes(&header.HeaderSize); //Header Size
		_readBytes(&header.OffsetToPointData); //Offset to point data

		uint16_t minimumHeaderSize = 227;
		if (header.VersionMinor == 3) {
			minimumHeaderSize = 235;
		}
		else if (header.VersionMinor == 4) {
			minimumHeaderSize = 375;
		}

		if (header.HeaderSize < minimumHeaderSize || header.OffsetToPointData < header.HeaderSize) {
			throw InvalidLasFileException("Invalid LAS header size or point data offset");
		}

		_checkFileRange(header.OffsetToPointData, 0);

		_readBytes(&header.NumberOfVLRs); //Number of Variable Length Records
		_readBytes(&header.ModifiedPointFormat); //point data record format
		_readBytes(&header.PointLength); //point data record length
		_readBytes(&header.LegacyNumberOfPoints); //Legacy Number of point records

		constexpr std::streamsize skipToXScale = 20ll; //Legacy number of points by return
		ifs.seekg(skipToXScale, std::ios::cur);
		_readBytes(&header.ScaleFactor.x); //X scale factor
		_readBytes(&header.ScaleFactor.y); //Y scale factor
		_readBytes(&header.ScaleFactor.z); //Z scale factor
		_readBytes(&header.Offset.x); //X offset
		_readBytes(&header.Offset.y); //Y offset
		_readBytes(&header.Offset.z); //Z offset
		_readBytes(&header.xmax); //Max X
		_readBytes(&header.xmin); //Min X
		_readBytes(&header.ymax); //Max Y
		_readBytes(&header.ymin); //Min y
		_readBytes(&header.zmax); //Max Z
		_readBytes(&header.zmin); //Min Z

		if (header.VersionMinor >= 4) { //technically 1.3 has the start of waveform entry but who cares
			const std::streamsize skipToEVLRStart = 8ll; //Start of waveform data packet record

			ifs.seekg(skipToEVLRStart, std::ios_base::cur);
			_readBytes(&header.StartOfEVLRs); //Start of first Extended Variable Length Record
			_readBytes(&header.NumberOfEVLRs); //Number of Extended Variable Length Records
			_readBytes(&header.NewNumberOfPoints); //Number of point records
		}

		uint8_t format = header.PointFormat();

		if (format >= LasHeader::defaultPointSizes.size()) {
			throw InvalidLasFileException("Unknown LAS point format");
		}

		if (header.PointLength < LasHeader::defaultPointSizes[format]) {
			throw InvalidLasFileException("LAS point record is shorter than required by its point format");
		}
	}

	void LasIO::_initChunks() {

		//this function is copied with minimal edits from PDAL's LazPerfVlrCompression.cpp file

		std::ifstream& ifs = *_ifs;

		uint64_t firstChunkPos = static_cast<uint64_t>(header.OffsetToPointData) + sizeof(uint64_t);

		_checkFileRange(header.OffsetToPointData, sizeof(uint64_t));
		ifs.seekg(header.OffsetToPointData, std::ios::beg);
		uint64_t chunkTablePos;
		_readBytes(&chunkTablePos);
		if (chunkTablePos < firstChunkPos) {
			throw InvalidLasFileException("Invalid LAZ chunk table position");
		}

		_checkFileRange(chunkTablePos, 8);

		ifs.seekg(chunkTablePos, std::ios_base::beg);
		uint32_t version;
		uint32_t numChunks;
		_readBytes(&version);
		_readBytes(&numChunks);

		uint64_t totalPoints = header.NumberOfPoints();
		uint32_t chunkSize = vlrs.compressionInfo.chunk_size;
		bool variable = chunkSize == lazperf::VariableChunkSize;
		if (chunkSize == 0) {
			throw InvalidLasFileException("Invalid LAZ chunk size");
		}
		if (numChunks > totalPoints || numChunks > chunkTablePos - firstChunkPos) {
			throw InvalidLasFileException("Invalid number of LAZ chunks");
		}
		if (!variable) {
			uint64_t expectedChunks = totalPoints / chunkSize + (totalPoints % chunkSize != 0);

			if (numChunks != expectedChunks) {
				throw InvalidLasFileException("LAZ chunk count does not match point count");
			}
		}
		if (version != 0) {
			throw InvalidLasFileException("Unsupported laz chunk type. This is usually due to a corrupted file. Try re-downloading or re-copying it if possible.");
		}

		if (numChunks) {
			auto* stream = _ifs.get();

			lazperf::InputCb cb = [stream](unsigned char* buf, size_t n) {
				if (n && !stream->read(
					reinterpret_cast<char*>(buf),
					static_cast<std::streamsize>(n)
				)) {
					throw InvalidLasFileException(
						"Unexpected end of LAS/LAZ file or read error"
					);
				}
				};
			_chunks = lazperf::decompress_chunk_table(cb, numChunks, variable);
		}

		if (!variable)
		{
			uint64_t remaining = header.NumberOfPoints();
			for (lazperf::chunk& chunk : _chunks)
			{
				chunk.count = (std::min)((uint64_t)vlrs.compressionInfo.chunk_size, remaining);
				remaining -= chunk.count;
			}
		}
		uint64_t remainingPoints = header.NumberOfPoints();
		uint64_t remainingBytes = chunkTablePos - firstChunkPos;

		for (const auto& chunk : _chunks) {
			if (chunk.count == 0 || chunk.count > remainingPoints) {
				throw InvalidLasFileException("Invalid LAZ chunk point count");
			}

			if (chunk.offset == 0 || chunk.offset > remainingBytes) {
				throw InvalidLasFileException("Invalid LAZ compressed chunk length");
			}

			remainingPoints -= chunk.count;
			remainingBytes -= chunk.offset;
		}

		if (remainingPoints != 0 || remainingBytes != 0) {
			throw InvalidLasFileException("LAZ chunk table does not match point data");
		}
	}

	template<class T>
	void LasIO::_readVLRs(std::uint32_t nVLR, std::uint64_t endOffset)
	{
		std::ifstream& ifs = *_ifs;
		for (std::uint32_t i = 0; i < nVLR; ++i) {
			auto pos = ifs.tellg();
			if (pos < 0) {
				throw InvalidLasFileException("Invalid VLR stream position");
			}
			uint64_t recordStart = static_cast<uint64_t>(pos);
			constexpr uint64_t vlrHeaderSize = 52 + sizeof(T);
			if (recordStart >= endOffset) {
				break;
			}
			if (vlrHeaderSize > endOffset - recordStart) {
				throw InvalidLasFileException("Truncated LAS VLR header");
			}

			const std::streamsize skipToUserID = 2ll; //Reserved
			ifs.seekg(skipToUserID, std::ios_base::cur);
			std::array<char, 17> userID{};
			_readBuffer(userID.data(), 16); //User ID

			uint16_t recordID;
			T recordLength = 0;
			_readBytes(&recordID);
			_readBytes(&recordLength);

			const std::streamsize skipToVLR = 32ll; //Description
			ifs.seekg(skipToVLR, std::ios_base::cur);

			uint64_t payloadStart = recordStart + vlrHeaderSize;
			if (recordLength > endOffset - payloadStart) {
				throw InvalidLasFileException("LAS VLR payload extends beyond its permitted region");
			}
			_checkFileRange(payloadStart, recordLength);

			const std::string projectionUserID = "LASF_Projection";
			if (!std::strcmp(projectionUserID.data(), userID.data())) {
				if (header.isWKT()) {
					if (recordID == 2111 || recordID == 2112) { //VLR is WKT format

						constexpr uint64_t maxMetadataSize = 64ull * 1024 * 1024;
						if (recordLength > maxMetadataSize) {
							throw InvalidLasFileException("Unreasonably large LAS metadata record");
						}

						std::vector<char> vlr = std::vector<char>(recordLength);
						_readBuffer(vlr.data(), recordLength);
						vlrs.wkt = std::string(vlr.data(), recordLength);
						continue;
					}
				}
				else {
					if (recordID == gtifKeysCode) {
						if (recordLength % sizeof(gtifKey) != 0) {
							throw InvalidLasFileException("Issue with GeoTiff CRS in LAS header");
						}
						vlrs.gtifKeys.resize(recordLength / sizeof(gtifKey));
						_readBuffer((char*)vlrs.gtifKeys.data(), recordLength);

						//if (vlrs.gtifKeys[0].header.numberOfKeys * sizeof(gtifKey) + sizeof(gtifKey) != recordLength) {
						//	throw InvalidLasFileException("Issue with GeoTiff CRS in LAS header");
						//}
						continue;
					}
					if (recordID == gtifDoublesCode) {
						vlrs.gtifDoubleParams.resize(recordLength);
						_readBuffer(vlrs.gtifDoubleParams.data(), recordLength);
						continue;
					}
					if (recordID == gtifAsciiCode) {
						vlrs.gtifAsciiParams.resize(recordLength);
						_readBuffer(vlrs.gtifAsciiParams.data(), recordLength);
						continue;
					}
				}
			}

			if (!std::strcmp("laszip encoded", userID.data()) && recordID == 22204) {
				if (recordLength < 34 || recordLength > 64ull * 1024 * 1024) {
					throw InvalidLasFileException("Invalid LASzip VLR length");
				}

				std::string data(static_cast<size_t>(recordLength), '\0');
				_readBuffer(data.data(), data.size());

				uint16_t numItems;
				std::memcpy(&numItems, data.data() + 32, sizeof(numItems));

				if (34ull + 6ull * numItems > data.size()) {
					throw InvalidLasFileException("Truncated LASzip item list");
				}

				std::istringstream stream(data, std::ios::in | std::ios::binary);
				vlrs.compressionInfo.read(stream);

				if (!stream) {
					throw InvalidLasFileException("Unable to parse LASzip VLR");
				}

				if ((header.PointFormat() <= 5 && vlrs.compressionInfo.compressor != 2) ||
					(header.PointFormat() > 5 && vlrs.compressionInfo.compressor != 3)) {
					throw InvalidLasFileException("Unsupported compression format");
				}

				_foundCompressionInfo = true;
				continue;
			}

			ifs.seekg(recordLength, std::ios_base::cur);
		}
	}

	template void LasIO::_readVLRs<std::uint16_t>(std::uint32_t nVLR, std::uint64_t endOffset);
	template void LasIO::_readVLRs<std::uint64_t>(std::uint32_t nVLR, std::uint64_t endOffset);

	void LasIO::readPoint(char* buffer)
	{

		if (!_ifs || _pointsRead >= header.NumberOfPoints()) {
			throw InvalidLasFileException("Attempt to read beyond LAS point data");
		}

		if (!header.isCompressed()) {
			_ifs->read(buffer, header.PointLength);
			if (_ifs->gcount() != header.PointLength) {
				throw InvalidLasFileException("Error reading file");
			}
			if (!_ifs->good() && !_ifs->eof()) {
                throw InvalidLasFileException("Error reading file");
			}
			_pointsRead++;
			return;
		}

		auto* stream = _ifs.get();

		lazperf::InputCb cb = [stream](unsigned char* buf, size_t n) {
			if (n && !stream->read(
				reinterpret_cast<char*>(buf),
				static_cast<std::streamsize>(n)
			)) {
				throw InvalidLasFileException(
					"Unexpected end of LAS/LAZ file or read error"
				);
			}
		};
		
		if (_decompressor && _pointInChunk == _chunks[_currentChunkIndex].count) {
			_decompressor.reset();
			++_currentChunkIndex;
			_pointInChunk = 0;
			_chunkBytesRemaining = _chunks[_currentChunkIndex].offset;
		}

		if (_currentChunkIndex >= _chunks.size()) {
			throw InvalidLasFileException("Attempt to read beyond LAZ chunk table");
		}

		if (!_decompressor) {
			_decompressor = lazperf::build_las_decompressor(cb, header.PointFormat(), header.extraBytes());

			if (!_decompressor) {
				throw InvalidLasFileException("Unsupported LAZ point format");
			}
		}

		_decompressor->decompress(buffer);
		++_pointInChunk;
		++_pointsRead;
	}
}