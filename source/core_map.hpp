#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <gtl/phmap.hpp>
#include "compact_vector.hpp"

// needs shape.hpp, which has no include guard (included by rshash.hpp)


static inline uint64_t pext128(const mask128_t &x, const mask128_t &mask)
{
    const unsigned lo_bits = std::popcount(mask.lo);
    return _pext_u64(x.lo, mask.lo) | (lo_bits < 64 ? _pext_u64(x.hi, mask.hi) << lo_bits : 0);
}

// the mask (2 bits per base) of the same bases in the reverse complement of a window of length bases
static inline mask128_t mirror_mask(const mask128_t &mask, const unsigned length)
{
    mask128_t mirrored{0, 0};
    for(unsigned i = 0; i < length; i++) {
        const uint64_t base = (i < 32 ? mask.lo >> (2*i) : mask.hi >> (2*(i - 32))) & 3;
        const unsigned j = length - 1 - i;
        (j < 32 ? mirrored.lo : mirrored.hi) |= base << (2*(j % 32));
    }
    return mirrored;
}


// last level of a locate index with shapes: the text positions of every core (the kernel all shapes share, canonical)
// with frequent minimisers on all levels. along with each position the bases around the core that the shapes use (its
// flanks) are stored, so a query is compared with the list of its core without accessing the text. every position is
// stored once for all shapes and both strands.
// the list of a core is scanned by every query with this core, so the cores with long lists (and the palindromic
// cores, which have no orientation) are only marked here (size 0), their shapes are stored in hash tables
struct CoreMap {
    struct Entry {
        uint32_t offset;
        uint32_t size;
    };
    enum class Result { absent, found, in_tables };

    // the flanks are stored in the orientation in which the core is canonical, and the query window is turned to the
    // orientation in which its core is canonical. which bases a shape compares depends on the orientation o of the
    // query (0: its core is canonical, 1: the reverse complement of its core is): tests[o].
    // a test is for text windows with the orientation of the query (forward placement of the shape), for the others
    // (reverse placement), or for both if they compare the same bases (the longest run of the shape is the core)
    struct Test {
        uint64_t left, right;   // the compared bits of the flanks, including the bit of the test (see below)
        int shape;
        bool forward, reverse;
    };
    static constexpr int max_tests = 8;
    Test tests[2][max_tests];
    int no_tests[2] = {0, 0};
    mask128_t core_mask{0, 0}, left_mask{0, 0}, right_mask{0, 0};
    unsigned left_width = 0, right_width = 0;

    gtl::flat_hash_map<uint64_t, Entry> index;
    // left: left flank and above it one bit per test of tests[0], right: right flank and the bits of tests[1]. the bit
    // is set if the shape is stored at this position (it lies within one sequence and is below the threshold)
    bits::compact_vector left, right, positions;

    // sets the members derived from the shapes (not stored); false if the flanks are too long for compact_vector::access
    bool initialise(const Shapes64 &shapes)
    {
        if(shapes.length >= 64 || shapes.shapes.size() * 2 > max_tests)
            return false;

        mask128_t used{0, 0};
        mask128_t masks[2][max_tests];
        no_tests[0] = no_tests[1] = 0;
        for(int o = 0; o < 2; o++) {
            for(size_t i = 0; i < shapes.shapes.size(); i++) {
                const Shape64 &shape = shapes.shapes[i];
                const mask128_t fwd = o ? mirror_mask(shape.w_mask, shapes.length) : shape.w_mask;
                const mask128_t rev = o ? shape.w_mask_rev : mirror_mask(shape.w_mask_rev, shapes.length);
                const bool same = fwd.lo == rev.lo && fwd.hi == rev.hi;
                masks[o][no_tests[o]] = fwd;
                tests[o][no_tests[o]++] = Test{0, 0, (int) i, true, same};
                if(!same) {
                    masks[o][no_tests[o]] = rev;
                    tests[o][no_tests[o]++] = Test{0, 0, (int) i, false, true};
                }
                used.lo |= fwd.lo | rev.lo;
                used.hi |= fwd.hi | rev.hi;
            }
        }

        core_mask = shapes.kernel_mask;
        const mask128_t before_core = compute_mask128(2 * shapes.overlap);
        left_mask = {used.lo & before_core.lo, used.hi & before_core.hi};
        right_mask = {used.lo & ~before_core.lo & ~core_mask.lo, used.hi & ~before_core.hi & ~core_mask.hi};
        left_width = std::popcount(left_mask.lo) + std::popcount(left_mask.hi);
        right_width = std::popcount(right_mask.lo) + std::popcount(right_mask.hi);
        if(left_width + no_tests[0] > 57 || right_width + no_tests[1] > 57)
            return false;

        for(int o = 0; o < 2; o++) {
            for(int t = 0; t < no_tests[o]; t++) {
                tests[o][t].left = pext128(masks[o][t], left_mask);
                tests[o][t].right = pext128(masks[o][t], right_mask);
                (o ? tests[o][t].right : tests[o][t].left) |= test_bit(o, t);
            }
        }
        return true;
    }

    uint64_t test_bit(const int o, const int t) const { return uint64_t{1} << ((o ? right_width : left_width) + t); }

    // looks up the query window (and its reverse complement), active: the placements within the query. every matching
    // (position, shape) is added to no_positions; with first, the search stops at the first one
    template<bool first>
    Result query(const mask128_t &window, const mask128_t &window_rc, const uint64_t active, uint64_t &no_positions) const
    {
        const uint64_t core = pext128(window, core_mask), core_rc = pext128(window_rc, core_mask);
        const auto it = index.find(std::min(core, core_rc));
        if(it == index.end())
            return Result::absent;
        if(it->second.size == 0)
            return Result::in_tables;

        const int o = core > core_rc;
        const mask128_t &canonical = o ? window_rc : window;
        // all test bits are set in the query
        const uint64_t query_left = pext128(canonical, left_mask) | (~uint64_t{0} << left_width);
        const uint64_t query_right = pext128(canonical, right_mask) | (~uint64_t{0} << right_width);
        uint64_t mask_left[max_tests], mask_right[max_tests], value_left[max_tests], value_right[max_tests];
        int n = 0;
        for(int t = 0; t < no_tests[o]; t++) {
            const Test &test = tests[o][t];
            // a test for both placements: they are the same bases of the query
            if(!((active >> (2*test.shape + !test.forward)) & 1))
                continue;
            mask_left[n] = test.left;
            mask_right[n] = test.right;
            value_left[n] = query_left & test.left;
            value_right[n] = query_right & test.right;
            n++;
        }

        uint64_t matches = 0;
        const uint64_t end = uint64_t(it->second.offset) + it->second.size;
        for(uint64_t j = it->second.offset; j < end; j++) {
            const uint64_t l = left.access(j), r = right.access(j);
            uint64_t m = 0;
            for(int t = 0; t < n; t++)
                m += (((l & mask_left[t]) ^ value_left[t]) | ((r & mask_right[t]) ^ value_right[t])) == 0;
            if(m) {
                if constexpr (first)
                    return Result::found;
                do_not_optimize(positions.access(j)); // position of the core, positions.push_back(...)
                matches += m;
            }
        }
        no_positions += matches;

        return matches ? Result::found : Result::absent;
    }

    size_t memory_bits() const {
        return 8 * (index.capacity() * (sizeof(decltype(index)::value_type) + 1) + left.bytes() + right.bytes() + positions.bytes());
    }
};
