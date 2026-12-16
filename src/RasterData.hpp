
#pragma once
#ifndef LAPIS_RASTER_DATA_HPP
#define LAPIS_RASTER_DATA_HPP

#include"gis_pch.hpp"

namespace lapis {

    template<class T>
    class Raster;

    using bit_pack_type = uint64_t;
    constexpr size_t BIT_PACK_BIT_COUNT = sizeof(bit_pack_type) * 8;
    using atomic_bit_pack_type = std::atomic<bit_pack_type>;
    static_assert(std::atomic<bit_pack_type>::is_always_lock_free, "Atomic bit pack type must be lock free");
    static_assert(sizeof(atomic_bit_pack_type) == sizeof(bit_pack_type), "Atomic bit pack type must be same size as bit pack type");

    template<bool IsConst>
    class RasterBitReference {
    public:
        using bit_pack_pointer = std::conditional_t<IsConst, const atomic_bit_pack_type*, atomic_bit_pack_type*>;

        RasterBitReference(bit_pack_pointer bits,
            size_t thisBitIndex)
            : _bits(bits)
        {
#ifndef NDEBUG
            if (thisBitIndex >= BIT_PACK_BIT_COUNT) {
                throw std::out_of_range("Bit index out of range");
            }
#endif
            _thisBit = bit_pack_type{ 1 } << thisBitIndex;
        }

        operator bool() const {
            return _bits->load(std::memory_order_relaxed) & _thisBit;
        }
        RasterBitReference& operator=(bool v) requires (!IsConst) {
            if (v) {
                _bits->fetch_or(_thisBit, std::memory_order_relaxed);
            }
            else {
                _bits->fetch_and(~_thisBit, std::memory_order_relaxed);
            }
            return *this;
        }
        template<bool OtherIsConst>
        RasterBitReference& operator=(const RasterBitReference<OtherIsConst>& other) requires (!IsConst) {
            return *this = static_cast<bool>(other);
        }
        RasterBitReference& operator=(const RasterBitReference& other) requires (!IsConst) {
            return operator=<IsConst>(other);
        }
        RasterBitReference(const RasterBitReference& other) = default;
    private:
        bit_pack_pointer _bits;

        //this value should have a single bit set, indicating which bit of *_bits is being referenced
        bit_pack_type _thisBit;
    };
    using MutableRasterBitReference = RasterBitReference<false>;
    using ConstRasterBitReference = RasterBitReference<true>;

    //a container with a few unusual aspects:
    //it has a validity mask like std::optional, stored as a bit-packed array
    //validity does not prevent a value from being accessed or modified; it is only a flag
    //the values are always valid objects
    //the container cannot be resized after construction
    //simultaneous writes to different elements are safe, despite the bit-packing
    //simultaneous writes to the *same* element is not safe, and the it's the user's responsibility to prevent this
    template<class T>
    class RasterData {
    public:

        using size_type = size_t;

        //necessary to allow Raster to be move- and copy-constructable
        friend class Raster<T>;

        explicit RasterData(size_t n)
            : _values(std::make_unique<T[]>(n)),
            _flags(std::make_unique<atomic_bit_pack_type[]>(bitArraySize(n))),
            _size(n)
        {}

        RasterData() :
            RasterData(0)
        {}

        template<bool IsConst>
        class RasterDataReference {
            using value_pointer = std::conditional_t<IsConst, const T*, T*>;
        public:

            RasterDataReference(value_pointer value, RasterBitReference<IsConst> has_value)
                : _value(value), _has_value(has_value) {}

            template<class U>
            RasterDataReference& operator=(const std::optional<U>& v)
                requires (!IsConst && std::is_same_v<T, U>)
            {
                if (!v.has_value()) {
                    _has_value = false;
                }
                else {
                    *_value = *v;
                    _has_value = true;
                }
                return *this;
            }

            template<class U>
            RasterDataReference& operator=(std::optional<U>&& v)
                requires (!IsConst && std::is_same_v<T, U>)
            {
                if (!v.has_value()) {
                    _has_value = false;
                }
                else {
                    *_value = std::move(*v);
                    _has_value = true;
                }
                return *this;
            }

            RasterDataReference& operator=(const T&) = delete;
            template<bool OtherIsConst>
            RasterDataReference& operator=(const RasterDataReference<OtherIsConst>& other) requires (!IsConst) {

                if (std::addressof(other.value()) == _value) {
                    return *this;
                }

                *_value = other.value();
                _has_value = other.has_value();

                return *this;
            }
            RasterDataReference& operator=(const RasterDataReference& other) requires (!IsConst) {
                return operator=<IsConst>(other);
            }

            operator std::optional<T>() const {
                return _has_value ? std::optional<T>(*_value) : std::nullopt;
            }

            MutableRasterBitReference has_value() requires (!IsConst)
            {
                return _has_value;
            }
            bool has_value() const {
                return static_cast<bool>(_has_value);
            }
            T& value() requires (!IsConst) {
                return *_value;
            }
            const T& value() const {
                return *_value;
            }

            template<bool OtherIsConst>
            bool operator==(const RasterDataReference<OtherIsConst>& other) const {
                if (!_has_value && !other.has_value()) {
                    return true;
                }
                return _has_value == other.has_value() && value() == other.value();
            }
            bool operator==(const std::optional<T>& other) const {
                if (!_has_value && !other.has_value()) {
                    return true;
                }
                return _has_value == other.has_value() && value() == *other;
            }
        private:
            value_pointer _value;
            RasterBitReference<IsConst> _has_value;
        };

        using MutableRasterDataReference = RasterDataReference<false>;
        using ConstRasterDataReference = RasterDataReference<true>;
        using reference = MutableRasterDataReference;
        using const_reference = ConstRasterDataReference;

        template<bool IsConst>
        class Iterator {
        public:
            using parent_type = std::conditional_t<IsConst, const RasterData, RasterData>;
            using reference_type = std::conditional_t<IsConst, ConstRasterDataReference, MutableRasterDataReference>;

            Iterator(parent_type* parent, size_t index)
                : _parent(parent), _index(index) {}
            reference_type operator*()
                requires (!IsConst)
            {
                return (*_parent)[_index];
            }
            reference_type operator*() const
            {
                return (*_parent)[_index];
            }
            Iterator& operator++() {
                ++_index;
                return *this;
            }
            bool operator!=(const Iterator& other) const {
                return _index != other._index || _parent != other._parent;
            }
        private:
            parent_type* _parent;
            size_t _index;
        };

        using iterator = Iterator<false>;
        using const_iterator = Iterator<true>;

        MutableRasterDataReference operator[](size_t i) {
#ifndef NDEBUG
            if (i >= _size) {
                throw std::out_of_range("RasterData index out of range");
            }
#endif
            return MutableRasterDataReference(std::addressof(_values[i]), MutableRasterBitReference(&_flags[i / BIT_PACK_BIT_COUNT], i % BIT_PACK_BIT_COUNT));
        }

        ConstRasterDataReference operator[](size_t i) const {
#ifndef NDEBUG
            if (i >= _size) {
                throw std::out_of_range("RasterData index out of range");
            }
#endif
            return ConstRasterDataReference(std::addressof(_values[i]), ConstRasterBitReference(&_flags[i / BIT_PACK_BIT_COUNT], i % BIT_PACK_BIT_COUNT));
        }

        MutableRasterDataReference at(size_t i) {
            if (i >= _size) {
                throw std::out_of_range("RasterData index out of range");
            }
            return operator[](i);
        }
        ConstRasterDataReference at(size_t i) const {
            if (i >= _size) {
                throw std::out_of_range("RasterData index out of range");
            }
            return operator[](i);
        }

        size_t size() const {
            return _size;
        }

        bool empty() const noexcept {
            return _size == 0;
        }

        iterator begin() {
            return iterator(this, 0);
        }
        iterator end() {
            return iterator(this, _size);
        }
        const_iterator cbegin() const {
            return begin();
        }
        const_iterator cend() const {
            return end();
        }

        const_iterator begin() const {
            return const_iterator(this, 0);
        }
        const_iterator end() const {
            return const_iterator(this, _size);
        }

        std::span<T> value() noexcept {
            return { _values.get(), _size };
        }
        std::span<const T> value() const noexcept {
            return { _values.get(), _size };
        }

    private:

        std::unique_ptr<T[]> _values;
        std::unique_ptr<atomic_bit_pack_type[]> _flags;
        size_t _size;

        static size_t bitArraySize(size_t n) {
            return n / BIT_PACK_BIT_COUNT
                + (n % BIT_PACK_BIT_COUNT != 0);
        }

        //making these public would violating no resizing after construction
        //however, deleting them would make the corresponding operations impossible for Raster
        //so private functions and a friend declaration makes sense
        RasterData& operator=(RasterData&& other) noexcept {
            if (this != &other) {
                _values = std::move(other._values);
                _flags = std::move(other._flags);
                _size = other._size;
                other._size = 0;
            }
            return *this;
        }
        RasterData(RasterData&& other) noexcept
        {
            *this = std::move(other);
        }
        RasterData(const RasterData& other)
            : RasterData(other._size)
        {
            std::copy_n(
                other._values.get(),
                _size,
                _values.get()
            );

            for (size_t i = 0; i < bitArraySize(_size); ++i) {
                _flags[i].store(
                    other._flags[i].load(
                        std::memory_order_relaxed),
                    std::memory_order_relaxed
                );
            }
        }

        RasterData& operator=(const RasterData& other) {
            if (this != &other) {
                RasterData temp(other);
                *this = std::move(temp);
            }

            return *this;
        }
    };
}

#endif