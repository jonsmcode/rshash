#pragma once

#include <cstdint>
#include <vector>
#include "EliasFano.hpp"


// a bijection of the values of a given number of bits. the keys (k-mers, shape values, cores) of repeats share their high
// bits, so in an Elias-Fano bitvector they crowd into few long buckets of the large universe, which have to be bisected.
// the scrambled keys are spread evenly: the buckets are short, and the size stays the same (it only depends on the number
// of keys and the universe). minimisers are the smallest of the hash values in a window, so they crowd at the low end of the
// universe. not for 64 bits, where a key could become 2^64 - 1, which EliasFano cannot store
struct Scramble {
    unsigned shift = 0;   // 0: the identity
    uint64_t mask = 0;

    static constexpr uint64_t factor = 0x9e3779b97f4a7c15ULL;
    // of the factor modulo 2^64 (Newton's method, every step doubles the number of correct bits)
    static constexpr uint64_t inverse = []() {
        uint64_t x = factor;
        for(int i = 0; i < 6; i++)
            x *= 2 - factor * x;
        return x;
    }();
    static_assert(factor * inverse == 1);

    Scramble() = default;
    explicit Scramble(const unsigned width) {
        if(width >= 2 && width < 64) {
            shift = (width + 1) / 2;   // at least half of the bits: x ^= x >> shift is its own inverse
            mask = (uint64_t{1} << width) - 1;
        }
    }

    inline uint64_t operator()(uint64_t x) const {
        if(shift == 0)
            return x;
        x ^= x >> shift;
        x = (x * factor) & mask;
        return x ^ (x >> shift);
    }

    inline uint64_t undo(uint64_t x) const {
        if(shift == 0)
            return x;
        x ^= x >> shift;
        x = (x * inverse) & mask;
        return x ^ (x >> shift);
    }
};


// an Elias-Fano bitvector of scrambled keys, asked with the keys themselves. the scramble is not stored with it
struct ScrambledSet : sux::bits::EliasFano<sux::util::AllocType::MALLOC> {
    using Base = sux::bits::EliasFano<sux::util::AllocType::MALLOC>;
    Scramble f;

    // keys: scrambled and sorted
    ScrambledSet(const std::vector<uint64_t> &keys, const uint64_t universe, const Scramble f = {}) : Base(keys, universe), f(f) {}

    void prefetch(const uint64_t key) const { Base::prefetch(f(key)); }
    void prefetch_bucket(const uint64_t key) const { Base::prefetch_bucket(f(key)); }
    bool contains(const uint64_t key, uint64_t &rank) { return Base::contains(f(key), rank); }
    bool contains(const uint64_t key) { return Base::contains(f(key)); }
    // the two halves of contains and the hint in between, see EliasFano
    uint64_t bucket(const uint64_t key) { return Base::bucket(f(key)); }
    void prefetch_from(const uint64_t key, const uint64_t end) const { Base::prefetch_from(f(key), end); }
    bool contains_from(const uint64_t key, const uint64_t end, uint64_t &rank) { return Base::contains_from(f(key), end, rank); }
    // the key with the given rank (in the order of the scrambled keys)
    uint64_t key(const uint64_t rank) { return f.undo(Base::select(rank)); }
};
