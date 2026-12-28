#pragma once

#include <bit>
#include <cstdint>
#include <vector>
#include <cereal/types/vector.hpp>


// approximate set (Bloom filter in single words: 3 bits of one 64-bit word per key, one cache miss per query).
// an empty filter (not built, older indexes) may contain everything
struct KeyFilter {
    std::vector<uint64_t> words;

    // bits_per_key: at least this many, the number of words is a power of two
    void initialise(const size_t no_keys, const size_t bits_per_key) {
        words.assign(std::bit_ceil(no_keys * bits_per_key / 64 + 1), 0);
    }

    static uint64_t hash(uint64_t x) {
        x ^= x >> 33;
        x *= 0xff51afd7ed558ccd;
        x ^= x >> 33;
        x *= 0xc4ceb9fe1a85ec53;
        return x ^ (x >> 33);
    }
    static uint64_t bits(const uint64_t h) {
        return uint64_t{1} << (h >> 58) | uint64_t{1} << ((h >> 52) & 63) | uint64_t{1} << ((h >> 46) & 63);
    }

    void insert(const uint64_t key) {
        const uint64_t h = hash(key);
        words[h & (words.size() - 1)] |= bits(h);
    }

    bool may_contain(const uint64_t key) const {
        if(words.empty())
            return true;
        const uint64_t h = hash(key);
        const uint64_t b = bits(h);
        return (words[h & (words.size() - 1)] & b) == b;
    }

    void prefetch(const uint64_t key) const {
        if(!words.empty())
            __builtin_prefetch(&words[hash(key) & (words.size() - 1)]);
    }

    size_t memory_bits() const { return words.size() * 64; }

    template <class Archive>
    void serialize(Archive &ar) { ar(words); }
};
