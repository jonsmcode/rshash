#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <vector>
#include <gtl/phmap.hpp>
#include <cereal/cereal.hpp>
#include <cereal/types/vector.hpp>
#include "kxsort.h"
#include "compact_vector.hpp"
#include "position_list.hpp"
#include "position_entry.hpp"


// (key, value) pair of a structure built by sorting instead of hashing every pair
struct KeyValue {
    uint64_t key;
    uint64_t value;
};

struct RadixTraitsKeyValue {
    static const int nBytes = 16;
    int kth_byte(const KeyValue &x, int k) {
        if (k >= 8) return x.key >> ((k - 8) * 8) & 0xFF;
        return x.value >> (k * 8) & 0xFF;
    }
    bool compare(const KeyValue &x, const KeyValue &y) {
        return x.key < y.key || (x.key == y.key && x.value < y.value);
    }
};

// sorts the pairs by key and value and removes duplicates (overlapping super-k-mers can add a pair twice)
inline void sort_unique(std::vector<KeyValue> &pairs) {
    kx::radix_sort(pairs.begin(), pairs.end(), RadixTraitsKeyValue());
    pairs.erase(std::unique(pairs.begin(), pairs.end(),
        [](const KeyValue &x, const KeyValue &y) { return x.key == y.key && x.value == y.value; }), pairs.end());
}


// the values are entries (sequence, position in the sequence, orientation; see position_entry.hpp) in a compact vector;
// compiled with FLATMAP_STD_VECTOR, they are stored as 64-bit integers in a std::vector (for comparison)
struct FlatMap {
    using Key = uint64_t;
    using Value = uint64_t;
#ifdef FLATMAP_STD_VECTOR
    using Values = std::vector<Value>;
    using Span = std::span<const Value>;
#else
    using Values = bits::compact_vector;

    // the values of one key: values[offset, offset + size), each read with random access() (one unaligned load,
    // no loop-carried state), which is faster than the sequential enumerator of the compact vector
    struct Span {
        struct iterator {
            bits::compact_vector::reader values_;
            uint64_t i_;

            uint64_t operator*() const { return values_(i_); }
            iterator& operator++() { ++i_; return *this; }
            bool operator==(iterator const& other) const { return i_ == other.i_; }
            bool operator!=(iterator const& other) const { return i_ != other.i_; }
        };

        bits::compact_vector const* values_ = nullptr;
        uint64_t start_ = 0;
        size_t len_ = 0;

        bool empty() const { return len_ == 0; }
        size_t size() const { return len_; }
        iterator begin() const { return {values_->get_reader(), start_}; }
        iterator end() const { return {values_->get_reader(), start_ + len_}; }
        void iterate() const { if(len_ > 0) iterate_entries(*values_, start_, start_ + len_); } // see iterate_entries
        void prefetch() const { if(len_ > 0) values_->prefetch(start_); }
    };
#endif

    Span find(Key key) const {
        auto it = index.find(key);
        if (it == index.end()) {
#ifdef FLATMAP_STD_VECTOR
            return {};
#else
            return {};
#endif
        }

        const auto& e = it->second;
#ifdef FLATMAP_STD_VECTOR
        return {values.data() + e.offset, e.size};
#else
        return {&values, e.offset, e.size};
#endif
    }

    // the values of the key are values[begin, end)
    bool find(Key key, uint64_t &begin, uint64_t &end) const {
        const auto it = index.find(key);
        if (it == index.end())
            return false;
        begin = it->second.offset;
        end = begin + it->second.size;
        return true;
    }
    void prefetch_value(const uint64_t i) const {
#ifdef FLATMAP_STD_VECTOR
        __builtin_prefetch(values.data() + i);
#else
        values.prefetch(i);
#endif
    }
    Value value(const uint64_t i) const {
#ifdef FLATMAP_STD_VECTOR
        return values[i];
#else
        return values.access(i);
#endif
    }
    void iterate(const uint64_t begin, const uint64_t end) const {
#ifdef FLATMAP_STD_VECTOR
        for (uint64_t i = begin; i < end; i++) do_not_optimize(values[i]);
#else
        iterate_entries(values, begin, end);
#endif
    }

    void prefetch(Key key) const {
        index.prefetch(key);
    }

    bool contains(Key key) const {
        return index.contains(key);
    }

    Span operator[](Key key) const {
        return find(key);
    }

    size_t size() const {
        return index.size();
    }

    template <typename F>
    void for_each_key(F &&f) const {
        for (const auto &entry : index)
            f(entry.first);
    }

    // from pairs sorted by sort_unique: every key is hashed once, the values are copied in order
    // encode(pair) returns the entry of the pair, it has width bits
    template <typename Encode>
    static FlatMap from_sorted(const std::vector<KeyValue> &pairs, const unsigned width, Encode &&encode) {
        if (pairs.size() > UINT32_MAX)
            throw std::runtime_error("more than 2^32 positions in a hash table of the last level");
        FlatMap result;
        size_t no_keys = 0;
        for (size_t i = 0; i < pairs.size(); i++)
            no_keys += (i == 0 || pairs[i].key != pairs[i-1].key);

        result.index.reserve(no_keys);
#ifdef FLATMAP_STD_VECTOR
        result.values.reserve(pairs.size());
#else
        bits::compact_vector::builder builder(pairs.size(), width);
#endif
        for (size_t i = 0; i < pairs.size();) {
            const Key key = pairs[i].key;
            const uint32_t offset = static_cast<uint32_t>(i);
            for (; i < pairs.size() && pairs[i].key == key; i++) {
#ifdef FLATMAP_STD_VECTOR
                result.values.push_back(encode(pairs[i]));
#else
                builder.push_back(encode(pairs[i]));
#endif
            }
            result.index.emplace(key, Entry{.offset = offset, .size = static_cast<uint32_t>(i - offset)});
        }
#ifndef FLATMAP_STD_VECTOR
        builder.build(result.values);
#endif

        return result;
    }

    size_t memory_bits() const {
        size_t total = 0;

        total += sizeof(index);
        total += index.capacity() * (sizeof(decltype(index)::value_type) + 1); // and a control byte per slot

#ifdef FLATMAP_STD_VECTOR
        total += sizeof(values);
        total += values.capacity() * sizeof(Value);
#else
        total += values.bytes();
#endif

        return total * 8;
    }

private:
    struct Entry {
        uint32_t offset;
        uint32_t size;
    };

    gtl::flat_hash_map<Key, Entry> index;
    Values values;

    template <class Archive>
    friend void save(Archive&, const FlatMap&);

    template <class Archive>
    friend void load(Archive&, FlatMap&);
};

