#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <vector>
#include <sux/bits/SimpleSelect.hpp>
#include "EliasFano.hpp"
#include "compact_vector.hpp"
#include "flat_map.hpp"


// keys with lists of values like FlatMap, but with an Elias-Fano bitvector of the keys and a select bitvector of the
// starts of their lists instead of a hash table: slower to query, but without empty slots
struct BitvectorMap {
    static constexpr uint64_t max_key = ~uint64_t{0};

    // EliasFano cannot store max_key (e.g. poly-T for weight 32), it is the last key if has_max_key is set
    sux::bits::EliasFano<sux::util::AllocType::MALLOC> r{std::vector<uint64_t>{}, 1};
    bool has_max_key = false;
    uint64_t no_keys = 0;
    std::vector<uint64_t> s;
    sux::bits::SimpleSelect<sux::util::AllocType::MALLOC> s_select;
    bits::compact_vector values;

    // s_select points into s
    BitvectorMap() = default;
    BitvectorMap(const BitvectorMap&) = delete;
    BitvectorMap& operator=(const BitvectorMap&) = delete;
    BitvectorMap(BitvectorMap&&) = default;
    BitvectorMap& operator=(BitvectorMap&&) = default;

    // from pairs sorted by sort_unique, encode(pair) returns the entry (position_entry.hpp) of the pair with width bits
    template <typename Encode>
    static BitvectorMap from_sorted(std::vector<KeyValue> pairs, const unsigned width, Encode &&encode) {
        BitvectorMap result;
        for (size_t i = 0; i < pairs.size(); i++)
            result.no_keys += (i == 0 || pairs[i].key != pairs[i-1].key);

        std::vector<uint64_t> keys;
        keys.reserve(result.no_keys);
        result.s.assign(pairs.size() / 64 + 1, 0);
        bits::compact_vector::builder builder(pairs.size(), width);
        for (size_t i = 0; i < pairs.size(); i++) {
            if (i == 0 || pairs[i].key != pairs[i-1].key) {
                result.s[i / 64] |= uint64_t{1} << (i % 64);
                keys.push_back(pairs[i].key);
            }
            builder.push_back(encode(pairs[i]));
        }
        // the end of the last list
        result.s[pairs.size() / 64] |= uint64_t{1} << (pairs.size() % 64);
        builder.build(result.values);
        std::vector<KeyValue>().swap(pairs);
        result.initialise_select();

        if (!keys.empty() && keys.back() == max_key) {
            result.has_max_key = true;
            keys.pop_back();
        }
        const uint64_t universe = keys.empty() ? 1 : keys.back() + 1;
        result.r = sux::bits::EliasFano<sux::util::AllocType::MALLOC>(std::move(keys), universe);

        return result;
    }

    // the values of the key are values[begin, end)
    bool find(const uint64_t key, uint64_t &begin, uint64_t &end) {
        uint64_t rank = no_keys - 1;
        if (key == max_key ? !has_max_key : !r.contains(key, rank))
            return false;
        begin = s_select.select(rank);
        end = next_one(s.data(), begin + 1);
        return true;
    }

    // two hints that find(key) is asked soon, the second one once the first has had time to load
    void prefetch(const uint64_t key) const { r.prefetch(key); }
    void prefetch_bucket(const uint64_t key) const { r.prefetch_bucket(key); }

    bool contains(const uint64_t key) {
        return key == max_key ? has_max_key : r.contains(key);
    }

    size_t size() const { return no_keys; }

    size_t memory_bits() {
        return r.bitCount() + s.size() * 64 + s_select.bitCount() + values.bytes() * 8;
    }

    template <class Archive>
    void save(Archive &ar) const {
        ar(no_keys, has_max_key, r, s, values);
    }

    template <class Archive>
    void load(Archive &ar) {
        ar(no_keys, has_max_key, r, s, values);
        initialise_select();
    }

private:
    void initialise_select() {
        s_select = sux::bits::SimpleSelect<sux::util::AllocType::MALLOC>(s.data(), values.size() + 1, 3);
    }
};
