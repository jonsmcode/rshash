/*
 * Sux: Succinct data structures
 *
 * Copyright (C) 2007-2020 Sebastiano Vigna
 *
 *  This library is free software; you can redistribute it and/or modify it
 *  under the terms of the GNU Lesser General Public License as published by the Free
 *  Software Foundation; either version 3 of the License, or (at your option)
 *  any later version.
 *
 * This library is free software; you can redistribute it and/or modify it under
 * the terms of the GNU General Public License as published by the Free Software
 * Foundation; either version 3, or (at your option) any later version.
 *
 * This library is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
 * PARTICULAR PURPOSE.  See the GNU General Public License for more details.
 *
 * Under Section 7 of GPL version 3, you are granted additional permissions
 * described in the GCC Runtime Library Exception, version 3.1, as published by
 * the Free Software Foundation.
 *
 * You should have received a copy of the GNU General Public License and a copy of
 * the GCC Runtime Library Exception along with this program; see the files
 * COPYING3 and COPYING.RUNTIME respectively.  If not, see
 * <http://www.gnu.org/licenses/>.
 */

#pragma once

#include <sux/bits/Rank.hpp>
#include <sux/bits/SimpleSelectHalf.hpp>
#include "SimpleSelectZeroHalf.hpp"
#include <cstdint>
#include <vector>
#include <cereal/types/vector.hpp>


namespace sux::bits {

using namespace std;
using namespace sux;

/** An implementation of selection and ranking based on the Elias-Fano representation
 * of monotone sequences.
 *
 * Instances of this class can be built using a bit vector or an explicit list of
 * positions for the ones in a vector. In every case, the bit vector or the list
 * are not necessary after construction.
 *
 * @tparam AT a type of memory allocation out of sux::util::AllocType.
 */

template <util::AllocType AT = util::AllocType::MALLOC> class EliasFano : public Rank, public Select {
  private:
	util::Vector<uint64_t, AT> lower_bits, upper_bits;
	SimpleSelectHalf<AT> select_upper;
	SimpleSelectZeroHalf<AT> selectz_upper;
	uint64_t num_bits, num_ones;
	int l;
	int block_size;
	int block_length;
	uint64_t block_size_mask;
	uint64_t lower_l_bits_mask;
	uint64_t ones_step_l;
	uint64_t msbs_step_l;
	uint64_t compressor;

	__inline static void set(util::Vector<uint64_t, AT> &bits, const uint64_t pos) { bits[pos / 64] |= 1ULL << pos % 64; }

	__inline static uint64_t get_bits(util::Vector<uint64_t, AT> &bits, const uint64_t start, const int width) {
		const int start_word = start / 64;
		const int start_bit = start % 64;
		const int total_offset = start_bit + width;
		const uint64_t result = bits[start_word] >> start_bit;
		return (total_offset <= 64 ? result : result | bits[start_word + 1] << (64 - start_bit)) & ((1ULL << width) - 1);
	}

	__inline static void set_bits(util::Vector<uint64_t, AT> &bits, const uint64_t start, const int width, const uint64_t value) {
		const uint64_t start_word = start / 64;
		const uint64_t end_word = (start + width - 1) / 64;
		const uint64_t start_bit = start % 64;

		if (start_word == end_word) {
			bits[start_word] &= ~(((1ULL << width) - 1) << start_bit);
			bits[start_word] |= value << start_bit;
		} else {
			// Here start_bit > 0.
			bits[start_word] &= (1ULL << start_bit) - 1;
			bits[start_word] |= value << start_bit;
			bits[end_word] &= -(1ULL << (width - 64 + start_bit));
			bits[end_word] |= value >> (64 - start_bit);
		}
	}

	void prefetch_lower(const uint64_t rank) const {
		_mm_prefetch(reinterpret_cast<const char *>(&lower_bits + rank * l / 64), _MM_HINT_T0);
	}

  public:
	/** Creates a new instance using a given bit vector.
	 *
	 * Note that the bit vector is read only at construction time.
	 *
	 * @param bits a bit vector of 64-bit words.
	 * @param num_bits the length (in bits) of the bit vector.
	 */
	EliasFano(const uint64_t *const bits, const uint64_t num_bits) {
		const uint64_t num_words = (num_bits + 63) / 64;
		uint64_t m = 0;
		for (uint64_t i = num_words; i-- != 0;) m += __builtin_popcountll(bits[i]);
		num_ones = m;
		this->num_bits = num_bits;
		l = num_ones == 0 ? 0 : max(0, lambda_safe(num_bits / num_ones));

#ifdef DEBUG
		printf("Number of ones: %lld l: %d\n", num_ones, l);
		printf("Upper bits: %lld\n", num_ones + (num_bits >> l) + 1);
		printf("Lower bits: %lld\n", num_ones * l);
#endif

		const uint64_t lower_bits_mask = (1ULL << l) - 1;

		lower_bits.size((num_ones * l + 63) / 64 + 2 * (l == 0));
		upper_bits.size(((num_ones + (num_bits >> l) + 1) + 63) / 64);

		uint64_t pos = 0;
		for (uint64_t i = 0; i < num_bits; i++) {
			if (bits[i / 64] & (1ULL << i % 64)) {
				if (l != 0) set_bits(lower_bits, pos * l, l, i & lower_bits_mask);
				set(upper_bits, (i >> l) + pos);
				pos++;
			}
		}

#ifdef DEBUG
		// printf("First lower: %016llx %016llx %016llx %016llx\n", lower_bits[0], lower_bits[1],
		//       lower_bits[2], lower_bits[3]);
		// printf("First upper: %016llx %016llx %016llx %016llx\n", upper_bits[0], upper_bits[1],
		//       upper_bits[2], upper_bits[3]);
#endif

		select_upper = SimpleSelectHalf(&upper_bits, num_ones + (num_bits >> l) + 1);
		selectz_upper = SimpleSelectZeroHalf(&upper_bits, num_ones + (num_bits >> l) + 1);

		block_size = 0;
		do ++block_size;
		while (block_size * l + block_size <= 64 && block_size <= l);
		block_size--;

#ifdef DEBUG
		printf("Block size: %d\n", block_size);
#endif

		block_size_mask = (1ULL << block_size) - 1;
		block_length = block_size * l;

#ifdef PARSEARCH
		ones_step_l = 0;
		for (int i = 0; i < block_size; i++) ones_step_l |= 1ULL << i * l;
		msbs_step_l = ones_step_l << (l - 1);

		compressor = 0;
		for (int i = 0; i < block_size; i++) compressor |= 1ULL << ((l - 1) * i + block_size);
#endif

		lower_l_bits_mask = (1ULL << l) - 1;
	}

	/** Creates a new instance using an
	 *  explicit list of positions for the ones in a bit vector.
	 *
	 *  Note that the list is read only at construction time.
	 *
	 *  In practice this constructor builds an Elias-Fano
	 *  representation of the given list. select(const uint64_t rank) will retrieve
	 *  an element of the list, and rank(const size_t pos) will return how many
	 *  element of the list are smaller than the argument.
	 *
	 * @param ones a list of positions of the ones in a bit vector.
	 * @param num_bits the length (in bits) of the bit vector.
	 */
	EliasFano(const std::vector<uint64_t> ones, const uint64_t num_bits) {
		num_ones = ones.size();
		this->num_bits = num_bits;
		l = num_ones == 0 ? 0 : max(0, lambda_safe(num_bits / num_ones));

#ifdef DEBUG
		printf("Number of ones: %lld l: %d\n", num_ones, l);
		printf("Upper bits: %lld\n", num_ones + (num_bits >> l) + 1);
		printf("Lower bits: %lld\n", num_ones * l);
#endif

		const uint64_t lower_bits_mask = (1ULL << l) - 1;

		lower_bits.size((num_ones * l + 63) / 64 + 2 * (l == 0));
		upper_bits.size(((num_ones + (num_bits >> l) + 1) + 63) / 64);

		for (uint64_t i = 0; i < num_ones; i++) {
			if (l != 0) set_bits(lower_bits, i * l, l, ones[i] & lower_bits_mask);
			set(upper_bits, (ones[i] >> l) + i);
		}

#ifdef DEBUG
		printf("First lower: %016llx %016llx %016llx %016llx\n", lower_bits[0], lower_bits[1], lower_bits[2], lower_bits[3]);
		printf("First upper: %016llx %016llx %016llx %016llx\n", upper_bits[0], upper_bits[1], upper_bits[2], upper_bits[3]);
#endif

		select_upper = SimpleSelectHalf(&upper_bits, num_ones + (num_bits >> l) + 1);
		selectz_upper = SimpleSelectZeroHalf(&upper_bits, num_ones + (num_bits >> l) + 1);

		block_size = 0;
		do ++block_size;
		while (block_size * l + block_size <= 64 && block_size <= l);
		block_size--;

#ifdef DEBUG
		printf("Block size: %d\n", block_size);
#endif
		block_size_mask = (1ULL << block_size) - 1;
		block_length = block_size * l;

#ifdef PARSEARCH
		ones_step_l = 0;
		for (int i = 0; i < block_size; i++) ones_step_l |= 1ULL << i * l;
		msbs_step_l = ones_step_l << (l - 1);

		compressor = 0;
		for (int i = 0; i < block_size; i++) compressor |= 1ULL << ((l - 1) * i + block_size);
#endif

		lower_l_bits_mask = (1ULL << l) - 1;
	}

	uint64_t rank(const size_t k) {
		if (num_ones == 0) return 0;
		if (k >= num_bits) return num_ones;
#ifdef DEBUG
		printf("Ranking %lld...\n", k);
#endif
		const uint64_t k_shiftr_l = k >> l;

#ifndef PARSEARCH
		int64_t pos = selectz_upper.selectZero(k_shiftr_l);
		uint64_t rank = pos - (k_shiftr_l);

#ifdef DEBUG
		printf("Position: %lld rank: %lld\n", pos, rank);
#endif
		uint64_t rank_times_l = rank * l;
		const uint64_t k_lower_bits = k & lower_l_bits_mask;

		do {
			rank--;
			rank_times_l -= l;
			pos--;
		} while (pos >= 0 && (upper_bits[pos / 64] & 1ULL << pos % 64) && get_bits(lower_bits, rank_times_l, l) >= k_lower_bits);

		return ++rank;
#else

		const uint64_t k_lower_bits = k & lower_l_bits_mask;

#ifdef DEBUG
		printf("k: %llx lower %d : %llx\n", k, l, k_lower_bits);
#endif

		const uint64_t k_lower_bits_step_l = k_lower_bits * ones_step_l;

		uint64_t pos = selectz_upper.selectZero(k_shiftr_l);
		uint64_t rank = pos - (k_shiftr_l);
		uint64_t rank_times_l = rank * l;

#ifdef DEBUG
		printf("pos: %lld rank: %lld\n", pos, rank);
#endif

		uint64_t block_upper_bits, block_lower_bits;

		while (rank > block_size) {
			rank -= block_size;
			rank_times_l -= block_length;
			pos -= block_size;
			block_upper_bits = get_bits(upper_bits, pos, block_size);
			block_lower_bits = get_bits(lower_bits, rank_times_l, block_length);

			// printf( "block upper bits: %llx block lower bits: %llx\n", block_upper_bits, block_lower_bits
			// );

			const uint64_t cmp =
				((((block_lower_bits | msbs_step_l) - (k_lower_bits_step_l & ~msbs_step_l)) | (k_lower_bits_step_l ^ block_lower_bits)) ^ (k_lower_bits_step_l & ~block_lower_bits)) & msbs_step_l;

			// printf( "Compare: %016llx compressed: %016llx shifted: %016llx\n", cmp, cmp * compressor, cmp
			// * compressor >> block_size * l );

			const uint64_t cmp_compr = ~(cmp * compressor >> block_length & block_upper_bits) & block_size_mask;

			// printf( "Combined compare: %llx\n", ~t );

			if (cmp_compr) return rank + 1 + lambda_safe(cmp_compr);
		}

		block_upper_bits = get_bits(upper_bits, pos - rank, rank);
		block_lower_bits = get_bits(lower_bits, 0, rank_times_l);

		// printf( "\nTail (%lld bits)...\n", rank );

		// printf( "block upper bits: %llx block lower bits: %llx\n", block_upper_bits, block_lower_bits
		// );

		const uint64_t cmp =
			((((block_lower_bits | msbs_step_l) - (k_lower_bits_step_l & ~msbs_step_l)) | (k_lower_bits_step_l ^ block_lower_bits)) ^ (k_lower_bits_step_l & ~block_lower_bits)) & msbs_step_l;

		// printf( "Compressor: %llx\n", compressor );
		// printf( "Compare: %016llx compressed: %016llx shifted: %016llx\n", cmp, cmp * compressor, cmp *
		// compressor >> block_size * l );

		const uint64_t cmp_compr = ~(cmp * compressor >> block_length & block_upper_bits) & (1ULL << rank) - 1;

		// printf( "Combined compare: %llx\n", ~t );

		return 1 + lambda_safe(cmp_compr);

#endif
	}

	/** No bucket: contains_from() finds nothing. */
	static constexpr uint64_t no_bucket = ~uint64_t{0};

	/** First of two hints that contains(x) is asked soon: the select inventory. */
	void prefetch(const uint64_t x) const {
		if (num_ones != 0 && x < num_bits) selectz_upper.prefetch(x >> l);
	}

	/** Second hint, once the first has had time to load: the upper and the lower bits. */
	void prefetch_bucket(const uint64_t x) const {
		if (num_ones == 0 || x >= num_bits) return;
		const uint64_t x_upper = x >> l;
		const uint64_t start = selectz_upper.prefetch_bits(x_upper);
		prefetch_lower(start > x_upper ? start - x_upper : 0);
	}

	/** First half of contains(x, rank): the end of the bucket of x in the upper bits. */
	uint64_t bucket(const uint64_t x) {
		if (num_ones == 0 || x >= num_bits) return no_bucket;
		return selectz_upper.selectZero(x >> l);
	}

	/** Hint that contains_from(x, end_pos, rank) is asked soon. */
	void prefetch_from(const uint64_t x, const uint64_t end_pos) const {
		if (end_pos == no_bucket) return;
		const uint64_t rank = end_pos - (x >> l);
		prefetch_lower(rank > 0 ? rank - 1 : 0);
	}

	/** Second half of contains(x, rank_out), end_pos is bucket(x). A bucket is scanned from its end; long ones (keys of
	 * repeats share their upper bits) are bisected. rank_out is only set if x is found. */
	bool contains_from(const uint64_t x, const uint64_t end_pos, uint64_t &rank_out) {
		if (end_pos == no_bucket) return false;
		const uint64_t x_upper = x >> l;
		const uint64_t x_lower = x & lower_l_bits_mask;

		constexpr uint64_t LINEAR_THRESHOLD = 8;
		uint64_t rank = end_pos - x_upper;
		uint64_t rank_times_l = rank * l;
		uint64_t pos = end_pos;

		for (uint64_t scanned = 0; scanned < LINEAR_THRESHOLD; ++scanned) {
			if (rank == 0) return false;
			--rank;
			rank_times_l -= l;
			--pos;
			if (!(upper_bits[pos >> 6] & (1ULL << (pos & 63)))) return false;

			const uint64_t lower = get_bits(lower_bits, rank_times_l, l);
			if (lower == x_lower) {
				rank_out = rank;
				return true;
			}
			if (lower < x_lower) return false;
		}

		uint64_t lo = x_upper == 0 ? 0 : selectz_upper.selectZero(x_upper - 1) - (x_upper - 1);
		uint64_t hi = rank;
		while (lo < hi) {
			// three steps at a time: the seven values they can read are asked for together
			const uint64_t n = hi - lo;
			if (n > 64)
				for (uint64_t i = 1; i < 8; i++) prefetch_lower(lo + n * i / 8);
			for (int step = 0; step < 3 && lo < hi; step++) {
				const uint64_t mid = lo + ((hi - lo) >> 1);
				if (get_bits(lower_bits, mid * l, l) < x_lower)
					lo = mid + 1;
				else
					hi = mid;
			}
		}
		if (lo == rank || get_bits(lower_bits, lo * l, l) != x_lower) return false;
		rank_out = lo;
		return true;
	}

	bool contains(const uint64_t x, uint64_t &rank_out) { return contains_from(x, bucket(x), rank_out); }

	bool contains(const uint64_t x) {
		uint64_t rank;
		return contains(x, rank);
	}

	size_t select(const uint64_t rank) {
#ifdef DEBUG
		printf("Selecting %lld...\n", rank);
#endif
#ifdef DEBUG
		printf("Returning %lld = %llx << %d | %llx\n", (select_upper.select(rank) - rank) << l | get_bits(lower_bits, rank * l, l), select_upper.select(rank) - rank, l,
			   get_bits(lower_bits, rank * l, l));
#endif
		return (select_upper.select(rank) - rank) << l | get_bits(lower_bits, rank * l, l);
	}

	uint64_t select(const uint64_t rank, uint64_t *const next) {
		uint64_t s, t;
		s = select_upper.select(rank, &t) - rank;
		t -= rank + 1;

		const uint64_t position = rank * l;
		*next = t << l | get_bits(lower_bits, position + l, l);
		return s << l | get_bits(lower_bits, position, l);
	}

	/** Returns the size in bits of the underlying bit vector. */
	size_t size() const { return num_bits; }

	/** Returns an estimate of the size in bits of this structure. */
	uint64_t bitCount() {
		return upper_bits.bitCount() - sizeof(upper_bits) * 8 + lower_bits.bitCount() - sizeof(lower_bits) * 8 + select_upper.bitCount() - sizeof(select_upper) * 8 + selectz_upper.bitCount() -
			   sizeof(selectz_upper) * 8 + sizeof(*this) * 8;
	}


	template <class Archive>
    void save(Archive &ar) const {
    	std::vector<uint64_t> lower_vec(lower_bits.size());
    	std::vector<uint64_t> upper_vec(upper_bits.size());

    	for (size_t i = 0; i < lower_bits.size(); ++i) lower_vec[i] = lower_bits[i];
    	for (size_t i = 0; i < upper_bits.size(); ++i) upper_vec[i] = upper_bits[i];

    	ar(num_bits, num_ones, l, block_size, block_length, block_size_mask, lower_l_bits_mask, lower_vec, upper_vec);
	}

	template <class Archive>
	void load(Archive &ar) {
    	std::vector<uint64_t> lower_vec, upper_vec;
    	ar(num_bits, num_ones, l, block_size, block_length, block_size_mask, lower_l_bits_mask, lower_vec, upper_vec);

    	lower_bits.resize(lower_vec.size());
    	upper_bits.resize(upper_vec.size());

    	for (size_t i = 0; i < lower_vec.size(); ++i) lower_bits[i] = lower_vec[i];
    	for (size_t i = 0; i < upper_vec.size(); ++i) upper_bits[i] = upper_vec[i];

    	// Reconstruct selects
    	select_upper = SimpleSelectHalf<AT>(&upper_bits, num_ones + (num_bits >> l) + 1);
    	selectz_upper = SimpleSelectZeroHalf<AT>(&upper_bits, num_ones + (num_bits >> l) + 1);

		#ifdef PARSEARCH
    		ones_step_l = 0;
    		for (int i = 0; i < block_size; i++) ones_step_l |= 1ULL << i * l;
    		msbs_step_l = ones_step_l << (l - 1);

    		compressor = 0;
    		for (int i = 0; i < block_size; i++) compressor |= 1ULL << ((l - 1) * i + block_size);
		#endif
	}


};

} // namespace sux::bits
