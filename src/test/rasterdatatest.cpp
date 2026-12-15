#include"test_pch.hpp"
#include"../RasterData.hpp"

namespace lapis {
	namespace {
		using Data = RasterData<int>;
		using MutableRef = decltype(std::declval<Data&>()[0]);
		using ConstRef = std::remove_cvref_t<decltype(std::declval<const Data&>()[0])>;

		template<class R> concept CanWriteValue = requires(R r) { r.value() = 5; };
		template<class R> concept CanWriteFlag = requires(R r) { r.has_value() = true; };
		template<class C> concept CanResize = requires(C& c) { c.resize(1); };

		static_assert(CanWriteValue<MutableRef> && CanWriteFlag<MutableRef>);
		static_assert(!CanWriteValue<ConstRef> && !CanWriteFlag<ConstRef>);
		static_assert(std::is_same_v<decltype(std::declval<ConstRef&>().value()), const int&>);
		static_assert(std::is_same_v<decltype(std::declval<RasterData<bool>&>()[0].value()), bool&>);
		static_assert(!std::is_assignable_v<ConstRef&, MutableRef>);
		static_assert(!std::is_assignable_v<ConstRef&, ConstRef>);
		static_assert(!std::is_assignable_v<ConstRef&, std::optional<int>>);
		static_assert(!std::is_assignable_v<MutableRef, int>);
		static_assert(!std::is_assignable_v<MutableRef&, int&>);
		static_assert(!std::is_assignable_v<MutableRef, const int&>);
		static_assert(!std::is_assignable_v<MutableRef, double>);
		static_assert(!std::is_assignable_v<MutableRef, bool>);
		static_assert(!std::is_convertible_v<MutableRef, int>);
		static_assert(std::is_assignable_v<MutableRef, MutableRef>);
		static_assert(std::is_assignable_v<MutableRef, ConstRef>);
		static_assert(std::is_assignable_v<MutableRef, std::optional<int>>);
		static_assert(!CanResize<Data>);
		static_assert(!std::is_copy_assignable_v<Data> && !std::is_move_assignable_v<Data>);

		struct SelfAssignmentSensitive {
			int number = 0;
			SelfAssignmentSensitive& operator=(const SelfAssignmentSensitive& other) {
				if (this == &other) {
					throw std::logic_error("unexpected self assignment");
				}
				number = other.number;
				return *this;
			}
		};
	}

	TEST(RasterDataTest, constructorAndBounds) {
		for (size_t n : { 0u, 1u, 63u, 64u, 65u, 127u, 128u, 129u }) {
			SCOPED_TRACE(n);
			RasterData<int> d(n);
			ASSERT_EQ(d.size(), n);
			size_t seen = 0;
			for (auto v : d) {
				EXPECT_FALSE(v.has_value());
				EXPECT_EQ(v.value(), 0);
				++seen;
			}
			EXPECT_EQ(seen, n);
			for (size_t i = 0; i < n; ++i) {
				d.at(i).value() = static_cast<int>(i + 1);
				d.at(i).has_value() = (i % 3 == 0);
			}
			const auto& cd = d;
			for (size_t i = 0; i < n; ++i) {
				EXPECT_EQ(cd.at(i).value(), static_cast<int>(i + 1));
				EXPECT_EQ(bool(cd[i].has_value()), i % 3 == 0);
			}
			EXPECT_THROW(d.at(n), std::out_of_range);
			EXPECT_THROW(cd.at(n), std::out_of_range);
			EXPECT_THROW(d.at(std::numeric_limits<size_t>::max()), std::out_of_range);
		}
	}

	TEST(RasterDataTest, valueAndValidity) {
		RasterData<int> d(2);
		auto v = d[0];
		v.value() = 41;
		EXPECT_FALSE(v.has_value());
		v.has_value() = true;
		EXPECT_TRUE(d[0].has_value());
		EXPECT_EQ(d[0].value(), 41);
		v.has_value() = false;
		EXPECT_EQ(d[0].value(), 41);
		v.value() += 1;
		EXPECT_FALSE(d[0].has_value());
		EXPECT_EQ(d[0].value(), 42);
		EXPECT_FALSE(d[1].has_value());
	}

	TEST(RasterDataTest, cellReference) {
		RasterData<int> d(3);
		d[0].value() = 11;
		d[0].has_value() = true;
		d[1].value() = 22;
		auto a = d[0];
		auto alias = a;
		auto b = d[1];
		alias.value() = 33;
		EXPECT_EQ(a.value(), 33);
		b = a;
		EXPECT_EQ(d[1].value(), 33);
		EXPECT_TRUE(d[1].has_value());
		b.value() = 44;
		EXPECT_EQ(d[0].value(), 33);
		EXPECT_EQ(d[1].value(), 44);

		// Assigning a nodata cell must still copy its underlying value.
		d[0].has_value() = false;
		d[1] = d[0];
		EXPECT_EQ(d[1].value(), 33);
		EXPECT_FALSE(d[1].has_value());

		const auto& cd = d;
		auto read = cd[0];
		d[2] = read;
		EXPECT_EQ(d[2].value(), 33);
		EXPECT_FALSE(d[2].has_value());
		d[0].has_value() = true;
		d[2] = cd[0];
		EXPECT_TRUE(d[2].has_value());
		EXPECT_EQ(d[2].value(), 33);
	}

	TEST(RasterDataTest, bitReference) {
		RasterData<int> d(65);
		auto a = d[0].has_value();
		auto alias = a;
		auto b = d[1].has_value();
		alias = true;
		EXPECT_TRUE(a);
		EXPECT_TRUE(d[0].has_value());
		b = a;
		EXPECT_TRUE(d[1].has_value());
		b = false;
		EXPECT_TRUE(d[0].has_value());
		EXPECT_FALSE(d[1].has_value());
		d[63].has_value() = d[0].has_value();
		d[64].has_value() = d[63].has_value();
		EXPECT_TRUE(d[63].has_value());
		EXPECT_TRUE(d[64].has_value());
		const auto& cd = d;
		d[64].has_value() = cd[1].has_value();
		EXPECT_FALSE(d[64].has_value());
		EXPECT_TRUE(d[63].has_value());
		EXPECT_EQ(d[63].value(), 0);
	}

	TEST(RasterDataTest, optionalAssignment) {
		RasterData<int> d(1);
		const std::optional<int> v(8);
		d[0] = v;
		EXPECT_EQ(d[0].value(), 8);
		EXPECT_TRUE(d[0].has_value());
		d[0] = std::optional<int>(9);
		EXPECT_EQ(d[0].value(), 9);
		EXPECT_TRUE(d[0].has_value());
		// No raw T assignment; an empty optional has no payload to copy.
		d[0] = std::optional<int>{};
		EXPECT_EQ(d[0].value(), 9);
		EXPECT_FALSE(d[0].has_value());
	}

	TEST(RasterDataTest, iteration) {
		RasterData<int> d(129);
		int i = 0;
		for (auto v : d) {
			v.value() = ++i;
			v.has_value() = (i % 2 == 0);
		}
		EXPECT_EQ(i, 129);
		const auto& cd = d;
		i = 0;
		for (auto v : cd) {
			EXPECT_EQ(v.value(), ++i);
			EXPECT_EQ(bool(v.has_value()), i % 2 == 0);
		}
		EXPECT_EQ(i, 129);
		const auto it = d.begin();
		(*it).value() = 200;
		EXPECT_EQ(d[0].value(), 200);
		auto cit = cd.begin();
		++cit;
		EXPECT_EQ((*cit).value(), 2);
		EXPECT_TRUE((*cit).has_value());
	}

	TEST(RasterDataTest, boolValues) {
		RasterData<bool> d(2);
		bool& v = d[0].value();
		v = true;
		EXPECT_TRUE(d[0].value());
		EXPECT_FALSE(d[0].has_value());
		d[1].has_value() = true;
		EXPECT_FALSE(d[1].value());
		EXPECT_TRUE(d[1].has_value());
		d[1] = d[0];
		EXPECT_TRUE(d[1].value());
		EXPECT_FALSE(d[1].has_value());
	}

	TEST(RasterDataTest, nontrivialValues) {
		RasterData<std::string> d(2);
		d[0].value() = std::string(100, 'x');
		d[1] = d[0];
		EXPECT_FALSE(d[1].has_value());
		EXPECT_EQ(d[1].value(), d[0].value());
		d[1].value()[0] = 'y';
		EXPECT_EQ(d[0].value()[0], 'x');
		d[0].has_value() = true;
		d[0] = d[0];
		EXPECT_EQ(d[0].value(), std::string(100, 'x'));
		EXPECT_TRUE(d[0].has_value());
	}

	TEST(RasterDataTest, selfAssignment) {
		RasterData<SelfAssignmentSensitive> d(1);
		d[0].value().number = 9;
		d[0].has_value() = true;
		auto a = d[0];
		auto b = d[0];
		EXPECT_NO_THROW(a = b);
		const auto& cd = d;
		EXPECT_NO_THROW(d[0] = cd[0]);
		EXPECT_EQ(d[0].value().number, 9);
		EXPECT_TRUE(d[0].has_value());
	}

	TEST(RasterDataTest, concurrentValidity) {
		constexpr int nthread = 8;
		constexpr int rounds = 1000;
		RasterData<int> d(64);
		std::barrier sync(nthread);
		std::atomic<bool> success{ true };
		std::vector<std::jthread> threads;
		for (int t = 0; t < nthread; ++t) {
			threads.emplace_back([&, t] {
				// All threads share one mask word, but never a cell.
				for (int round = 0; round < rounds; ++round) {
					for (int i = t; i < 64; i += nthread) {
						d[i].value() = round * 64 + i;
						d[i].has_value() = (round % 2 == 0);
					}
					sync.arrive_and_wait();
					for (int i = t; i < 64; i += nthread) {
						if (d[i].value() != round * 64 + i ||
							bool(d[i].has_value()) != (round % 2 == 0)) {
							success.store(false, std::memory_order_relaxed);
						}
					}
					sync.arrive_and_wait();
				}
			});
		}
		for (auto& t : threads) {
			t.join();
		}
		EXPECT_TRUE(success.load());
	}
}
