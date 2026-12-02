#pragma once
#ifndef lapis_projwrappers_h
#define lapis_projwrappers_h

#include"gis_pch.hpp"
#include"LapisGisTypeDefs.hpp"


namespace lapis {

	using SharedPJ = std::shared_ptr<PJ>;
	SharedPJ makeSharedPJ(PJ* pj);

	using SharedPJCtx = std::shared_ptr<PJ_CONTEXT>;
	SharedPJCtx getNewPJContext();

	class ProjContextByThread {
	private:
		inline static std::unordered_map<std::thread::id, SharedPJCtx> _ctxs;
	public:
		static PJ_CONTEXT* get();
	};

	class ThreadSafeSharedPJ {
	public:
		ThreadSafeSharedPJ();

		//This takes ownership of the PJ*
		//It should be called in the same thread that created the PJ--ideally on the very next line
		//Otherwise, the contexts may be different
		ThreadSafeSharedPJ(PJ* master);

		PJ* get();
		const PJ* get() const;
		bool equals(const ThreadSafeSharedPJ& other) const;
		size_t hash() const;

		PJ* operator->();
		const PJ* operator->() const;
		PJ& operator*();
		const PJ& operator*() const;
		explicit operator bool() const;

		std::uint64_t id() const noexcept;
		bool empty() const noexcept;

	private:
		SharedPJ _master;
		mutable std::shared_ptr<std::shared_mutex> _mapMutex;
		mutable std::shared_ptr<std::unordered_map<std::thread::id, SharedPJ>> _threadMap;

		mutable std::shared_ptr<std::mutex> _cacheMutex;
		struct WktHash {
			mutable std::string wkt;
			mutable size_t hash = 0;
			mutable bool valid = false;
		};
		std::shared_ptr<WktHash> _wktCache = std::make_shared<WktHash>();

		void _makeValidCache() const;

		inline static std::atomic<std::uint64_t> _nextId{ 1 };
		std::uint64_t _id = _nextId.fetch_add(1, std::memory_order_relaxed);
	};

	ThreadSafeSharedPJ projCreateWrapper(const std::string& s);
	ThreadSafeSharedPJ projCrsToCrsWrapper(ThreadSafeSharedPJ from, ThreadSafeSharedPJ to);
	ThreadSafeSharedPJ getSubCrs(const ThreadSafeSharedPJ base, int index);

	ThreadSafeSharedPJ sharedPJFromOSR(const OGRSpatialReference& osr);

    ThreadSafeSharedPJ getHorizontalCrs(const ThreadSafeSharedPJ& crs);

	class PJIdentifyWrapper {
	public:
		PJIdentifyWrapper(const ThreadSafeSharedPJ& p, const std::string& auth = "EPSG");
		~PJIdentifyWrapper();

		const int* getConfidence() const;
		const PJ_OBJ_LIST* getObjList() const;
	private:
		int* _confidence;
		PJ_OBJ_LIST* _obj;
	};

	bool setProjDefaultDirectory(const std::string& path);
	bool setProjDirectory(const std::string& path, PJ_CONTEXT* context);

	bool isProjDirectorySet();
	std::string getProjDirectory();
	bool projDbExists();
}

#endif