#pragma once

#include <cstdint>
#include <immintrin.h>
#include "compact_vector.hpp"
#include "util.hpp"


#if defined(__AVX512F__) && defined(__AVX512BW__) && defined(__AVX512DQ__) && defined(__AVX512VBMI__)
#define CORE_MAP_AVX512

// reads 8 consecutive entries of a compact vector (width <= 57) at once. every 8th entry has the same bit offset within
// its byte, so the shuffle is computed once for the entries first, first + 8, ...
struct Unpack8 {
    const char *data, *data_end;
    uint64_t width;
    __m512i bytes, shifts, mask;

    Unpack8(const bits::compact_vector &vector, const uint64_t first)
        : data(reinterpret_cast<const char*>(vector.bits().data())), data_end(data + 8 * vector.bits().size()), width(vector.width())
    {
        const __m512i bits = _mm512_add_epi64(_mm512_set1_epi64((first * width) & 7),
            _mm512_mullo_epi64(_mm512_set_epi64(7, 6, 5, 4, 3, 2, 1, 0), _mm512_set1_epi64(width)));
        // the 8 bytes from the first byte of each entry
        bytes = _mm512_add_epi64(_mm512_mullo_epi64(_mm512_srli_epi64(bits, 3), _mm512_set1_epi64(0x0101010101010101)),
            _mm512_set1_epi64(0x0706050403020100));
        shifts = _mm512_and_si512(bits, _mm512_set1_epi64(7));
        mask = _mm512_set1_epi64((uint64_t{1} << width) - 1);
    }

    // the entries [j, j + n), 1 <= n <= 8 (the others are undefined). a masked load costs as much as the comparison of
    // eight entries, so it is only used at the end of the vector
    __m512i load(const uint64_t j, const uint64_t n) const
    {
        const uint64_t bit = j * width;
        if(data + (bit >> 3) + 64 <= data_end) [[likely]]
            return _mm512_and_si512(_mm512_srlv_epi64(_mm512_permutexvar_epi8(bytes, _mm512_loadu_si512(data + (bit >> 3))), shifts), mask);
        const unsigned no_bytes = ((bit & 7) + (n - 1) * width) / 8 + 8;
        const __m512i x = _mm512_maskz_loadu_epi8(_bzhi_u64(~uint64_t{0}, no_bytes), data + (bit >> 3));
        return _mm512_and_si512(_mm512_srlv_epi64(_mm512_permutexvar_epi8(bytes, x), shifts), mask);
    }
};
#endif


// computes every entry [begin, end) of a list, one by one: for timing the iteration over located positions without
// reporting them. a function of its own, within the large locate functions the address and mask of the vector would be
// spilled and loaded again for every entry (see do_not_optimize).
// one by one is what the reference hash table (test/hashtable.cpp) and the Rust version do, too. with
// RSHASH_VECTOR_LISTS eight entries are unpacked at once: faster, but the times of long lists (cod) are then not
// comparable with theirs
// shifted: shift is added to every entry (positions of shapes: of their kernels)
template<bool shifted = false>
[[gnu::noinline]] static void iterate_entries(const bits::compact_vector &values, uint64_t begin, const uint64_t end, const uint64_t shift = 0)
{
#if defined(CORE_MAP_AVX512) && defined(RSHASH_VECTOR_LISTS)
    if(!shifted && end - begin >= 16 && values.width() <= 57) {
        // all constants in registers: the members of unpack would be loaded again after every do_not_optimize
        const Unpack8 unpack(values, begin);
        const __m512i bytes = unpack.bytes, shifts = unpack.shifts, mask = unpack.mask;
        const uint64_t width = values.width();
        const char *next = unpack.data + (begin * width >> 3);
        for(; begin + 8 <= end && next + 64 <= unpack.data_end; begin += 8, next += width) {
            const __m512i entries = _mm512_and_si512(_mm512_srlv_epi64(_mm512_permutexvar_epi8(bytes, _mm512_loadu_si512(next)), shifts), mask);
            const __m256i low = _mm512_castsi512_si256(entries), high = _mm512_extracti64x4_epi64(entries, 1);
            for(const __m256i half : {low, high}) {
                const __m128i x = _mm256_castsi256_si128(half), y = _mm256_extracti128_si256(half, 1);
                do_not_optimize(_mm_cvtsi128_si64(x));
                do_not_optimize(_mm_extract_epi64(x, 1));
                do_not_optimize(_mm_cvtsi128_si64(y));
                do_not_optimize(_mm_extract_epi64(y, 1));
            }
        }
    }
#endif
    // scalars: gcc keeps a struct (compact_vector::reader) on the stack and loads it again after every do_not_optimize
    const auto [first_byte, entry_width, entry_mask] = values.get_reader();
    const char *data = first_byte;
    const uint64_t width = entry_width, mask = entry_mask;
    uint64_t bit = begin * width;
    auto next = [&]() {
        uint64_t word;
        __builtin_memcpy(&word, data + (bit >> 3), sizeof(word));
        if constexpr (shifted)
            do_not_optimize(((word >> (bit & 7)) & mask) + shift);
        else
            do_not_optimize((word >> (bit & 7)) & mask);
        bit += width;
    };
    // still one by one, but unrolled: 0.40 instead of 0.60 ns per entry (Zen 4)
    for(; begin + 4 <= end; begin += 4) {
        next();
        next();
        next();
        next();
    }
    for(; begin < end; begin++)
        next();
}
