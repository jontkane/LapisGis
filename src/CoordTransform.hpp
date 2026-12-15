#pragma once
#ifndef lp_coordtransform_h
#define lp_coordtransform_h

#include"Coordinate.hpp"
#include"coordref.hpp"


namespace lapis {

	class CoordTransform {
	public:
		friend class CoordTransformFactory;

		const ThreadSafeSharedPJ& getSharedPtr() const;
		PJ* getPtr() const;

		//T should be a class with member doubles x and y for transformXY, and member doubles x, y, and z for transformXYZ
		template<class T>
		void transformXY(std::vector<T>& points, size_t startIdx = 0) const;

		//This will reproject x/y and do unit conversion on z. It will never do unit conversion if either units are unknown
		template<class T>
		void transformXYZ(std::vector<T>& points, size_t startIdx = 0) const;

		template<class T>
        void transformXYGeneric(size_t count, T* x, size_t xSpan, T* y, size_t ySpan) const;
		template<class T>
        void transformXYZGeneric(size_t count, T* x, size_t xSpan, T* y, size_t ySpan, T* z, size_t zSpan) const;

		CoordXY transformSingleXY(coord_t x, coord_t y) const;

		const CoordRef& src() const;
		const CoordRef& dst() const;

	private:
		mutable ThreadSafeSharedPJ _tr; //mutable because proj_trans_generic needs a non-const PJ* for some reason
		LinearUnitConverter _conv;
		bool _needZConv;
		bool _needXYConv;
		CoordRef _src;
		CoordRef _dst;

		CoordTransform() : _tr(nullptr), _conv(), _needZConv(false), _needXYConv(false), _src(), _dst() {}
		CoordTransform(const CoordRef& src, const CoordRef& dst);
	};

	class CoordTransformFactory {
	public:
        static const CoordTransform& getTransform(const CoordRef& src, const CoordRef& dst);
	private:
        using CoordRefPair = std::pair<CoordRef, CoordRef>;
		class CoordRefPairHasher {
		public:
			size_t operator()(const CoordRefPair& p) const;
		};
        class CoordRefPairEqual {
		public:
			bool operator()(const CoordRefPair& a, const CoordRefPair& b) const;
        };
        static std::unordered_map<CoordRefPair, std::unique_ptr<CoordTransform>, CoordRefPairHasher, CoordRefPairEqual> _cache;
        static std::shared_mutex _mut;
	};

	template<class T>
	inline void CoordTransform::transformXY(std::vector<T>& points, size_t startIdx) const {
		if (!_tr) {
			return;
		}
		if (startIdx >= points.size()) {
			return;
		}
		if (_needXYConv) {
			size_t transformed = proj_trans_generic(_tr.get(), PJ_FWD,
				&(points[startIdx].x), sizeof(T), points.size() - startIdx,
				&(points[startIdx].y), sizeof(T), points.size() - startIdx,
				nullptr, 0, 0,
				nullptr, 0, 0);
            if (transformed != points.size() - startIdx) {
                throw CRSTransformationException(
                    "Coordinate transformation failed"
                );
            }
		}
	}

	template<class T>
	inline void CoordTransform::transformXYZ(std::vector<T>& points, size_t startIdx) const {
		if (!points.size()) {
			return;
		}
		if (startIdx >= points.size()) {
			return;
		}
		//the caching here kind of sucks; potentially a place to optimize if necessary
		if (_needXYConv) {
			transformXY(points, startIdx);
		}
		if (_needZConv) {
			_conv.convertManyInPlace(&points[startIdx].z, points.size() - startIdx, sizeof(T));
		}
	}
	template<class T>
	inline void CoordTransform::transformXYGeneric(size_t count, T* x, size_t xSpan, T* y, size_t ySpan) const
	{
		if (!count) {
			return;
        }
		if (!_tr) {
			return;
		}
		if (_needXYConv) {
			size_t transformed = proj_trans_generic(_tr.get(), PJ_FWD,
				x, xSpan, count,
				y, ySpan, count,
				nullptr, 0, 0,
                nullptr, 0, 0);
            if (transformed != count) {
                throw CRSTransformationException(
                    "Coordinate transformation failed"
                );
            }
		}
	}
	template<class T>
	inline void CoordTransform::transformXYZGeneric(size_t count, T* x, size_t xSpan, T* y, size_t ySpan, T* z, size_t zSpan) const
	{
		if (!count) {
			return;
		}
		if (_needXYConv) {
			transformXYGeneric(count, x, xSpan, y, ySpan);
		}
		if (_needZConv) {
			_conv.convertManyInPlace(z, count, zSpan);
		}
    }
}

#endif