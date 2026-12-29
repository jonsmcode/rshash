#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <immintrin.h>
#include <gtl/phmap.hpp>
#include <sux/bits/SimpleSelect.hpp>
#include "EliasFano.hpp"
#include "position_list.hpp"
#include "scramble.hpp"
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
// cores, which have no orientation) are only marked here (size 0), their shapes are stored in tables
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

    // core -> its list: a hash table (index, older indexes), or (bitvector_index) an Elias-Fano bitvector of the cores
    // with lists (list_cores) with a select bitvector of the starts of their lists (list_starts), and a hash set of the
    // cores whose shapes are in the tables (table_cores)
    gtl::flat_hash_map<uint64_t, Entry> index;
    bool bitvector_index = false;
    mutable ScrambledSet list_cores{std::vector<uint64_t>{}, 1};
    std::vector<uint64_t> list_starts;
    mutable sux::bits::SimpleSelect<sux::util::AllocType::MALLOC> list_starts_select;
    gtl::flat_hash_set<uint64_t> table_cores;

    // list_starts_select points into list_starts
    CoreMap() = default;
    CoreMap(const CoreMap&) = delete;
    CoreMap& operator=(const CoreMap&) = delete;
    CoreMap(CoreMap&&) = default;
    CoreMap& operator=(CoreMap&&) = default;

    // the bitvector index from the cores with lists (scrambled with f, sorted) and the starts of their lists (and the end of the last)
    void build_bitvector_index(std::vector<uint64_t> cores, const std::vector<uint64_t> &starts, const Scramble f)
    {
        bitvector_index = true;
        list_starts.assign(starts.back() / 64 + 1, 0);
        for(const uint64_t start : starts)
            list_starts[start / 64] |= uint64_t{1} << (start % 64);
        initialise_select();
        const uint64_t universe = cores.empty() ? 1 : cores.back() + 1;
        list_cores = ScrambledSet(cores, universe, f);
    }

    size_t no_cores() const
    {
        if(!bitvector_index)
            return index.size();
        size_t starts = 0;
        for(const uint64_t word : list_starts)
            starts += std::popcount(word);
        return starts - 1 + table_cores.size();
    }

    // all cores, those with a list and those in the tables
    template <typename F>
    void for_each_core(F &&f)
    {
        if(!bitvector_index) {
            for(const auto &entry : index)
                f(entry.first);
            return;
        }
        for(uint64_t i = 0, lists = no_cores() - table_cores.size(); i < lists; i++)
            f(list_cores.key(i));
        for(const uint64_t core : table_cores)
            f(core);
    }

    void initialise_select()
    {
        list_starts_select = sux::bits::SimpleSelect<sux::util::AllocType::MALLOC>(list_starts.data(), list_starts.size() * 64, 3);
    }

    // the list of a core: [offset, end); in_tables / absent
    Result find(const uint64_t core, uint64_t &offset, uint64_t &end) const
    {
        if(bitvector_index) {
            uint64_t rank;
            if(list_cores.contains(core, rank)) {
                offset = list_starts_select.select(rank);
                end = next_one(list_starts.data(), offset + 1);
                return Result::found;
            }
            return table_cores.contains(core) ? Result::in_tables : Result::absent;
        }
        const auto it = index.find(core);
        if(it == index.end())
            return Result::absent;
        if(it->second.size == 0)
            return Result::in_tables;
        offset = it->second.offset;
        end = offset + it->second.size;
        return Result::found;
    }

    // the list of a core that was looked up before its query, see prefetch
    struct Found { Result result; uint64_t offset, end; };

    // the core of a window
    uint64_t core_of(const mask128_t &window, const mask128_t &window_rc) const
    {
        return std::min(pext128(window, core_mask), pext128(window_rc, core_mask));
    }
    // two hints that look_up(core) is asked soon, the second one once the first has had time to load
    void prefetch(const uint64_t core) const
    {
        if(bitvector_index)
            list_cores.prefetch(core);
        else
            index.prefetch(core);
    }
    void prefetch_bucket(const uint64_t core) const
    {
        if(bitvector_index)
            list_cores.prefetch_bucket(core);
    }
    // finds the list of a core and prefetches its begin
    Found look_up(const uint64_t core) const
    {
        Found list{Result::absent, 0, 0};
        list.result = find(core, list.offset, list.end);
        if(list.result == Result::found) {
            left.prefetch(list.offset);
            right.prefetch(list.offset);
            positions.prefetch(list.offset);
        }
        return list;
    }

    // left: left flank and above it one bit per test of tests[0], right: right flank and the bits of tests[1]. the bit
    // is set if the shape is stored at this position (it lies within one sequence and is below the threshold)
    // positions: the entries (position_entry.hpp) of the cores, forward: the core is canonical in the text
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
    Result query(const mask128_t &window, const mask128_t &window_rc, const uint64_t active, uint64_t &no_positions,
        const uint64_t max_hits = ~uint64_t{0}, uint64_t *const first_entry = nullptr, const Found *const list = nullptr) const
    {
        const uint64_t core = pext128(window, core_mask), core_rc = pext128(window_rc, core_mask);
        uint64_t offset, end;
        if(list) {
            if(list->result != Result::found)
                return list->result;
            offset = list->offset;
            end = list->end;
        }
        else {
            if(const Result result = find(std::min(core, core_rc), offset, end); result != Result::found)
                return result;
            left.prefetch(offset);
            right.prefetch(offset);
        }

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
#ifdef CORE_MAP_AVX512
        const Unpack8 unpack_left(left, offset), unpack_right(right, offset);
        // the entries of eight positions are unpacked together as well, then the matching ones are iterated over
        const Unpack8 unpack_positions = first ? unpack_left : Unpack8(positions, offset);
        alignas(64) uint64_t entries[8];
        for(uint64_t j = offset; j < end; j += 8) {
            const uint64_t size = std::min<uint64_t>(8, end - j);
            const __mmask8 valid = 0xFF >> (8 - size);
            const __m512i l = unpack_left.load(j, size), r = unpack_right.load(j, size);
            unsigned any = 0;
            for(int t = 0; t < n; t++) {
                const __m512i x = _mm512_xor_si512(_mm512_and_si512(l, _mm512_set1_epi64(mask_left[t])), _mm512_set1_epi64(value_left[t]));
                const __m512i y = _mm512_xor_si512(_mm512_and_si512(r, _mm512_set1_epi64(mask_right[t])), _mm512_set1_epi64(value_right[t]));
                const __m512i difference = _mm512_or_si512(x, y);
                const unsigned m = _mm512_mask_testn_epi64_mask(valid, difference, difference);
                any |= m;
                matches += std::popcount(m);
            }
            if constexpr (first) {
                if(any)
                    return Result::found;
            }
            if(any) {
                _mm512_store_si512(entries, unpack_positions.load(j, size));
                if(first_entry && *first_entry == ~uint64_t{0})
                    *first_entry = entries[std::countr_zero(any)];
                for(; any; any &= any - 1)
                    do_not_optimize(entries[std::countr_zero(any)]); // entry of the core, positions.push_back(...)
                // the hits are not kept, the rest of the list is not read
                if(matches > max_hits) [[unlikely]]
                    break;
            }
        }
#else
        for(uint64_t j = offset; j < end; j++) {
            const uint64_t l = left.access(j), r = right.access(j);
            uint64_t m = 0;
            for(int t = 0; t < n; t++)
                m += (((l & mask_left[t]) ^ value_left[t]) | ((r & mask_right[t]) ^ value_right[t])) == 0;
            if(m) {
                if constexpr (first)
                    return Result::found;
                if(first_entry && *first_entry == ~uint64_t{0})
                    *first_entry = positions.access(j);
                do_not_optimize(positions.access(j)); // entry of the core, positions.push_back(...)
                matches += m;
                if(matches > max_hits) [[unlikely]]
                    break;
            }
        }
#endif
        no_positions += matches;

        return matches ? Result::found : Result::absent;
    }

    size_t memory_bits() const {
        const size_t index_bits = bitvector_index
            ? list_cores.bitCount() + list_starts.size() * 64 + list_starts_select.bitCount() + table_cores.capacity() * (sizeof(uint64_t) + 1) * 8
            : index.capacity() * (sizeof(decltype(index)::value_type) + 1) * 8;
        return index_bits + 8 * (left.bytes() + right.bytes() + positions.bytes());
    }
};
