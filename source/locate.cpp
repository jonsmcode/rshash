#include <array>
#include <filesystem>
#include <seqan3/io/sequence_file/all.hpp>
#include <cereal/archives/binary.hpp>
#include "rshash.hpp"



template <int no_shapes, bool use_ht>
void RSHash::initialise_locatefn_impl()
{
    // on a large first level the minimisers of a query are worked out ahead and prefetched
    const bool ahead = r1.bitCount() > prefetch_min_bits;
    switch (level) {
    case 1:
        streaming_locate_fn = ahead ? &RSHash::streaming_locate_levels<1, no_shapes, use_ht, true> : &RSHash::streaming_locate_levels<1, no_shapes, use_ht, false>;
        locate_fn           = &RSHash::locate_kmers<1, no_shapes, use_ht>;
        break;

    case 2:
        streaming_locate_fn = ahead ? &RSHash::streaming_locate_levels<2, no_shapes, use_ht, true> : &RSHash::streaming_locate_levels<2, no_shapes, use_ht, false>;
        locate_fn           = &RSHash::locate_kmers<2, no_shapes, use_ht>;
        break;

    case 3:
        streaming_locate_fn = ahead ? &RSHash::streaming_locate_levels<3, no_shapes, use_ht, true> : &RSHash::streaming_locate_levels<3, no_shapes, use_ht, false>;
        locate_fn           = &RSHash::locate_kmers<3, no_shapes, use_ht>;
        break;

    default:
        streaming_locate_fn = nullptr;
        locate_fn = nullptr;
    }
}

template<int no_shapes>
void RSHash::initialise_locatefn_dispatch()
{
    if (use_ht)
        initialise_locatefn_impl<no_shapes, true>();
    else
        initialise_locatefn_impl<no_shapes, false>();
}

void RSHash::initialise_locatefn()
{
    common_mask = common_mask_rev = windowmask;
    for(int i = 0; i < number_shapes; i++) {
        const Shape64 &shape = shapes.shapes[i];
        common_mask = {common_mask.lo & shape.w_mask.lo, common_mask.hi & shape.w_mask.hi};
        common_mask_rev = {common_mask_rev.lo & shape.w_mask_rev.lo, common_mask_rev.hi & shape.w_mask_rev.hi};
    }

    switch (number_shapes) {
    case 0:
        initialise_locatefn_dispatch<0>();
        break;
    case 1:
        initialise_locatefn_dispatch<1>();
        break;
    case 2:
        initialise_locatefn_dispatch<2>();
        break;
    case 3:
        initialise_locatefn_dispatch<3>();
        break;
    case 4:
        initialise_locatefn_dispatch<4>();
        break;
    default:
        throw std::runtime_error("Unsupported number of shapes");
    }
}

// returns whether at least one k-mer/shape of the query was found, adds the number of found k-mers/shapes to
// found_kmers and the number of their positions to no_positions
bool RSHash::streaming_locate(const seqan3::bitpacked_sequence<seqan3::dna4> &query,
    std::vector<uint64_t> &positions, uint64_t &found_kmers, uint64_t &no_positions) {
    return (this->*streaming_locate_fn)(query, positions, found_kmers, no_positions);
}

uint64_t RSHash::locate(const std::vector<mask128_t> &kmers, std::vector<uint64_t> &positions, uint64_t &no_positions) {
    return (this->*locate_fn)(kmers, positions, no_positions);
}


template<int no_shapes, bool use_ht>
inline bool RSHash::locate_last_level(const uint64_t kmer, const uint64_t kmer_hi, const uint64_t kmer_rc, const uint64_t kmer_rc_hi,
    std::vector<uint64_t> &positions, uint64_t &no_positions, const uint64_t active)
{
    // without a last level: only the core lists (if any), the cores in the tables are not stored
    if(!store_last_level && !core_lists)
        return false;

    if constexpr (use_ht && no_shapes > 0) {
        if(core_lists) {
            const CoreMap::Result result = core_map.query<false>({kmer, kmer_hi}, {kmer_rc, kmer_rc_hi}, active, no_positions);
            if(result != CoreMap::Result::in_tables || !store_last_level)
                return result == CoreMap::Result::found;
        }
    }

    // the canonical structures (k-mers, symmetric shapes) and the forward and reverse structures of the other shapes
    // (see number_symmetric); all occurrences of all structures are counted (windows found by several shapes are
    // counted several times)
    bool found = false;

    // the lookups of a window: the value in canonical structure j or in structure j. the positions are counted times
    // times. a structure stores the starts of the shape windows, the (aligned) window starts dist bases earlier.
    // without hash tables the only canonical structure is the one of the k-mers, ri[0]
    struct Probe { bool canonical; uint32_t j; uint64_t key, dist, times; };
    std::array<Probe, 2 * std::max(no_shapes, 1)> few_probes;
    std::vector<Probe> many_probes;   // more hash table shapes than shapes (--ht-shape)
    Probe *probes = few_probes.data();
    size_t no_probes = 0;

    // the last level shapes (none: k-mers) and their placements within the query
    const int no_ll_shapes = ll_shapes.size();
    if(no_ll_shapes > 0) {
        const uint64_t ll_active = last_level_active(active);
        if(2 * static_cast<size_t>(no_ll_shapes) > few_probes.size()) [[unlikely]] {
            many_probes.resize(2 * no_ll_shapes);
            probes = many_probes.data();
        }
        int i = 0;
        // symmetric shapes: the reverse value is the reverse complement of the forward value (the reverse placement
        // covers the same bases), so only the canonical value of the forward placement is looked up. its structure
        // has the positions of both, i.e. the hits of the forward and of the reverse placement, except for a
        // palindromic value (both placements hit the same positions), which counts twice as with a forward and a
        // reverse structure
        for(; i < number_symmetric; ++i) {
            const Shape64 &shape = ll_shapes[i];
            const uint64_t shape_fwd = _pext_u64(kmer, shape.w_mask.lo) | (_pext_u64(kmer_hi, shape.w_mask.hi) << shape.w_lo_weight);
            const uint64_t shape_rev = _pext_u64(kmer_rc, shape.w_mask_rev.lo) | (_pext_u64(kmer_rc_hi, shape.w_mask_rev.hi) << shape.w_rev_lo_weight);
            if((ll_active >> (2*i)) & 1)
                probes[no_probes++] = {true, static_cast<uint32_t>(i), std::min(shape_fwd, shape_rev), shape.w_dist_right, uint64_t{1} + (shape_fwd == shape_rev)};
        }
        for(; i < no_ll_shapes; ++i) {
            const Shape64 &shape = ll_shapes[i];
            // the shape values are only extracted when the last level is reached
            const uint64_t shape_fwd = _pext_u64(kmer, shape.w_mask.lo) | (_pext_u64(kmer_hi, shape.w_mask.hi) << shape.w_lo_weight);
            const uint64_t shape_rev = _pext_u64(kmer_rc, shape.w_mask_rev.lo) | (_pext_u64(kmer_rc_hi, shape.w_mask_rev.hi) << shape.w_rev_lo_weight);
            const uint32_t j = 2 * (i - number_symmetric);
            // only the placements within the query (bit 2i forward, 2i+1 reverse of active)
            if((ll_active >> (2*i)) & 1)
                probes[no_probes++] = {false, j, shape_fwd, shape.w_dist_right, 1};
            if((ll_active >> (2*i + 1)) & 1)
                probes[no_probes++] = {false, j + 1, shape_rev, shape.w_rev_dist_right, 1};
        }
    }
    else
        probes[no_probes++] = {true, 0, std::min<uint64_t>(kmer, kmer_rc), 0, 1};

    // the entries (sequence, position, orientation) of the values [begin, end) are iterated over, but not decoded and
    // reported
    // (iterate_entries)

    // several structures: from a key to its entries is a chain of cache misses. every step is taken for all keys before
    // the next one, so that the chains overlap
    if constexpr (use_ht && no_shapes > 0) {
        if(bitvector_tables) {
            auto map = [&](const Probe &probe) -> BitvectorMap& { return (probe.canonical ? canonical_bitvectors : bitvectors)[probe.j]; };
            if(no_probes > 1) {
                for(size_t i = 0; i < no_probes; i++) map(probes[i]).prefetch(probes[i].key);
                for(size_t i = 0; i < no_probes; i++) map(probes[i]).prefetch_bucket(probes[i].key);
            }
            size_t no_found = 0;
            std::array<std::pair<uint64_t, uint64_t>, 2 * no_shapes> lists;   // no custom shapes with bitvectors
            for(size_t i = 0; i < no_probes; i++) {
                uint64_t begin, end;
                if(map(probes[i]).find(probes[i].key, begin, end)) {
                    map(probes[i]).values.prefetch(begin);
                    lists[no_found] = {begin, end};
                    probes[no_found++] = probes[i];
                }
            }
            // the lists of a window with too many hits are not read (set_max_hits)
            uint64_t hits = 0;
            for(size_t i = 0; i < no_found; i++)
                hits += probes[i].times * (lists[i].second - lists[i].first);
            no_positions += hits;
            if(hits > max_hits) [[unlikely]]
                return true;
            for(size_t i = 0; i < no_found; i++) {
                const auto [begin, end] = lists[i];
                iterate_entries(map(probes[i]).values, begin, end); // positions.push_back(...)
            }
            return no_found > 0;
        }
    }
    if constexpr (use_ht) {
        auto map = [&](const Probe &probe) -> const FlatMap& { return (probe.canonical ? canonical_maps : hashmaps)[probe.j]; };
        if(no_probes > 1)
            for(size_t i = 0; i < no_probes; i++) map(probes[i]).prefetch(probes[i].key);
        for(size_t i = 0; i < no_probes; i++) {
            const auto values = map(probes[i]).find(probes[i].key);
            if(values.empty())
                continue;
            if(probes[i].times * values.size() <= max_hits)
                values.iterate(); // positions.push_back(...)
            no_positions += probes[i].times * values.size();
            found = true;
        }
    }
    else {
        if(no_probes > 1) {
            for(size_t i = 0; i < no_probes; i++) ri[probes[i].j].prefetch(probes[i].key);
            for(size_t i = 0; i < no_probes; i++) ri[probes[i].j].prefetch_bucket(probes[i].key);
        }
        for(size_t i = 0; i < no_probes; i++) {
            const Probe &probe = probes[i];
            uint64_t rank;
            if(!ri[probe.j].contains(probe.key, rank))
                continue;
            const size_t p = si_select[probe.j].select(rank);
            const size_t q = next_one(si[probe.j].data(), p + 1);
            const auto read = offsetsi[probe.j].get_reader();
            const uint64_t shift = shapes.overlap - probe.dist;
            // the positions (of the kernel) are iterated over, but not reported
            if(probe.times * (q - p) <= max_hits)
                for(size_t o = p; o < q; o++) do_not_optimize(read(o) + shift); // positions.push_back(...)
            no_positions += probe.times * (q - p);
            found = true;
        }
    }

    return found;
}


// k-mers given one by one (k <= 32 or shape windows), cascading through the levels like the streaming locate
template<int max_level, int no_shapes, bool use_ht>
uint64_t RSHash::locate_kmers(const std::vector<mask128_t> &kmers, std::vector<uint64_t> &positions, uint64_t &no_positions)
{
    uint64_t* offsets = new uint64_t[std::max({m_thres1, m_thres2, m_thres3})];
    uint64_t minimiser, minimiser_rank;
    uint64_t kernel, kernel_rev;
    size_t left_minimiser_position, right_minimiser_position;
    QueryWindow query;
    uint64_t found_kmers = 0;

    // looks the k-mer up in the given level; false if its minimiser is not stored there
    auto locate_level = [&]<int level>() -> bool {
        minimiser = find_minimiser<level>(kernel, kernel_rev, left_minimiser_position, right_minimiser_position);
        if(!level_r<level>().contains(minimiser, minimiser_rank))
            return false;
        uint64_t p, no_minimiser;
        minimiser_range<level>(minimiser_rank, p, no_minimiser);
        found_kmers += locate_offsets<level, no_shapes>(offsets, p, no_minimiser, query, ~uint64_t{0},
            left_minimiser_position, right_minimiser_position, positions, no_positions);
        return true;
    };

    for(const mask128_t &kmer : kmers) {
        const mask128_t kmer_rc = crc128(kmer, window_size);
        query = {kmer.lo, kmer.hi, kmer_rc.lo, kmer_rc.hi};
        kernel_of<no_shapes>(query, kernel, kernel_rev);

        const uint64_t found_before = found_kmers;
        bool on_level = locate_level.template operator()<1>();
        if constexpr (max_level >= 2)
            on_level = on_level || locate_level.template operator()<2>();
        if constexpr (max_level >= 3)
            on_level = on_level || locate_level.template operator()<3>();
        // the last level: for the windows whose minimisers are not stored on the levels, and with ll_always for all
        // (its text windows are not on the levels, so their positions are added, but a window counts once)
        // (after the levels, minimiser is the one of the deepest level)
        if(ll_always || (!on_level && last_minimisers.may_contain(minimiser)))
            if(locate_last_level<no_shapes, use_ht>(kmer.lo, kmer.hi, kmer_rc.lo, kmer_rc.hi, positions, no_positions) && found_kmers == found_before)
                found_kmers++;
    }

    delete[] offsets;

    return found_kmers;
}

// checks one text window (lo, hi) at window_pos: forward against the query window, reverse complement against its
// reverse complement; in_sequence(pos, length) is only asked after the masks matched.
// returns the number of shape occurrences in the window: every matching (shape, orientation) counts, like one
// structure each on the last level; a k-mer window counts at most once, like the canonical k-mers on the last level.
// active: the placements within the query (bit 2i forward, 2i+1 reverse of shape i)
template<int no_shapes, typename InSequence>
inline uint64_t RSHash::match_window(const uint64_t window_lo, const uint64_t window_hi, const uint64_t window_pos,
    const bool fwd, const bool rc, const QueryWindow &query, const uint64_t active, InSequence &&in_sequence)
{
    if constexpr (no_shapes > 0) {
        uint64_t matches = 0;
        // most windows differ in the bases all shapes compare (at least the kernel).
        // the shape (not the whole window) has to lie within one sequence
        if(fwd) {
            const uint64_t lo = window_lo ^ query.value, hi = window_hi ^ query.value_hi;
            if(((lo & common_mask.lo) | (hi & common_mask.hi)) == 0)
                for(int j = 0; j < no_shapes; ++j) {
                    const Shape64 &shape = shapes.shapes[j];
                    matches += ((lo & shape.w_mask.lo) | (hi & shape.w_mask.hi)) == 0 && ((active >> (2*j)) & 1) &&
                               in_sequence(window_pos + shape.w_dist_right, shape.length);
                }
        }
        if(rc) {
            const uint64_t lo = window_lo ^ query.value_rev, hi = window_hi ^ query.value_rev_hi;
            if(((lo & common_mask_rev.lo) | (hi & common_mask_rev.hi)) == 0)
                for(int j = 0; j < no_shapes; ++j) {
                    const Shape64 &shape = shapes.shapes[j];
                    matches += ((lo & shape.w_mask_rev.lo) | (hi & shape.w_mask_rev.hi)) == 0 && ((active >> (2*j + 1)) & 1) &&
                               in_sequence(window_pos + shape.w_rev_dist_right, shape.length);
                }
        }
        return matches;
    }
    else
        // k-mers (k <= 32) lie in the low word
        return ((fwd && query.value == window_lo) || (rc && query.value_rev == window_lo)) && in_sequence(window_pos, window_size);
}


// counts the shape occurrences (k-mers) matching the query among the candidate windows of all minimiser offsets;
// window_at(i, pos) gives the (lo, hi) words of the window at position pos of offset i,
// in_sequence(pos, length) whether pos .. pos+length-1 lies within one sequence
template<int level, int no_shapes, typename WindowAt, typename InSequence>
inline bool RSHash::locate_windows(const uint64_t *offsets, const size_t no_minimiser,
    const QueryWindow &query, const uint64_t active,
    const size_t left_minimiser_pos, const size_t right_minimiser_pos,
    std::vector<uint64_t> &positions, uint64_t &no_positions, WindowAt &&window_at, InSequence &&in_sequence)
{
    size_t span;
    if constexpr (level == 1)
        span = span1;
    if constexpr (level == 2)
        span = span2;
    if constexpr (level == 3)
        span = span3;

    // windows of a super-k-mer that can hold the query: forward at span-1-left / right,
    // reverse complement at left / span-1-right; the same window is only checked once
    struct Candidate { size_t pos; bool fwd, rc, fwd_right, rc_right; };
    Candidate candidates[4];
    size_t no_candidates = 0;
    auto add_candidate = [&](const size_t pos, const bool fwd, const bool right) {
        for(size_t c = 0; c < no_candidates; c++) {
            if(candidates[c].pos == pos) {
                (fwd ? candidates[c].fwd_right : candidates[c].rc_right) = right && !(fwd ? candidates[c].fwd : candidates[c].rc);
                (fwd ? candidates[c].fwd : candidates[c].rc) = true;
                return;
            }
        }
        candidates[no_candidates++] = Candidate{pos, fwd, !fwd, fwd && right, !fwd && right};
    };
    add_candidate(span-1-left_minimiser_pos, true, false);
    add_candidate(left_minimiser_pos, false, false);

    // if the minimiser occurs more than once in the query, a window has to be searched from its leftmost and its
    // rightmost minimiser occurrence; a window found from the rightmost one is only counted if its leftmost
    // occurrence (d bases to the left, forward, or to the right, reverse complement) is not an offset itself
    const size_t d = (span-1-right_minimiser_pos) - left_minimiser_pos;
    if(d > 0) {
        add_candidate(right_minimiser_pos, true, true);
        add_candidate(span-1-right_minimiser_pos, false, true);
    }
    auto is_offset = [&](const uint64_t offset) {
        return std::binary_search(offsets, offsets + no_minimiser, offset); // offsets are sorted
    };

    // todo: SIMD buffer check
    bool found = false;
    for(size_t i = 0; i < no_minimiser; i++) {
        uint64_t window_start = offsets[i];
        if constexpr (no_shapes > 0)
            window_start -= shapes.overlap;

        for(size_t c = 0; c < no_candidates; c++) {
            const Candidate &candidate = candidates[c];
            const mask128_t window = window_at(i, candidate.pos);
            const uint64_t window_pos = window_start + candidate.pos;
            auto matches = [&](const bool fwd, const bool rc) {
                return match_window<no_shapes>(window.lo, window.hi, window_pos, fwd, rc, query, active, in_sequence);
            };

            // a match from a left minimiser occurrence always counts, a match from a right one only if
            // the window's left occurrence is not an offset (only looked up after the window matched);
            // shapes count per orientation, a k-mer window only once
            const bool fwd_left = candidate.fwd && !candidate.fwd_right;
            const bool rc_left = candidate.rc && !candidate.rc_right;
            uint64_t match = (fwd_left || rc_left) ? matches(fwd_left, rc_left) : 0;
            if((no_shapes > 0 || !match) && candidate.fwd_right) {
                const uint64_t m = matches(true, false);
                if(m && !is_offset(offsets[i] - d))
                    match += m;
            }
            if((no_shapes > 0 || !match) && candidate.rc_right) {
                const uint64_t m = matches(false, true);
                if(m && !is_offset(offsets[i] + d))
                    match += m;
            }

            if(match) {
                do_not_optimize(window_pos + shapes.overlap); // position of the kernel, positions.push_back(...)
                no_positions += match;
                found = true;
            }
        }
    }

    return found;
}


// single k-mers: only the candidate windows are read from the text, the sequence is only looked up for matches
template<int level, int no_shapes>
inline bool RSHash::locate_offsets(uint64_t *offsets, const size_t p, const size_t no_minimiser,
    const QueryWindow &query, const uint64_t active,
    const size_t left_minimiser_pos, const size_t right_minimiser_pos,
    std::vector<uint64_t> &positions, uint64_t &no_positions)
{
    read_offsets<level>(offsets, p, no_minimiser);

    return locate_windows<level, no_shapes>(offsets, no_minimiser, query, active,
        left_minimiser_pos, right_minimiser_pos, positions, no_positions,
        [&](const size_t i, const size_t pos) {
            uint64_t window_start = offsets[i] + pos;
            if constexpr (no_shapes > 0)
                window_start -= shapes.overlap;
            return access(window_start);
        },
        [&](const uint64_t pos, const uint64_t length) { return within_sequence(pos, length); });
}


// the kernel of a window and of its reverse complement, for the minimisers
template<int no_shapes>
inline void RSHash::kernel_of(const QueryWindow &window, uint64_t &kernel, uint64_t &kernel_rev)
{
    if constexpr (no_shapes > 0) {
        kernel = (window.value & shapes.kernel_mask.lo) >> 2*shapes.overlap | ((window.value_hi & shapes.kernel_mask.hi) << shapes.kernel_length_lo);
        kernel_rev = (window.value_rev & shapes.kernel_mask.lo) >> 2*shapes.overlap | ((window.value_rev_hi & shapes.kernel_mask.hi) << shapes.kernel_length_lo);
    }
    else {
        kernel = window.value;
        kernel_rev = window.value_rev;
    }
}


// looks up a query window on the levels l..max_level: on the first one that stores its minimiser. false if none does,
// the minimiser of the deepest level is then levels[max_level - 1].minimiser.
// ahead: the minimiser of level 1 is given in levels[0] and bucket is its bucket in r1
template<int l, int max_level, int no_shapes, bool ahead>
inline bool RSHash::locate_on_levels(LocateLevel *levels, const uint64_t kernel, const uint64_t kernel_rev,
    const QueryWindow &query, const uint64_t active, const uint64_t bucket,
    std::vector<uint64_t> &positions, uint64_t &no_positions, uint64_t &found_kmers)
{
    LocateLevel &c = levels[l - 1];
    if constexpr (l > 1 || !ahead) {
        if(c.rolling)
            update_minimiser<l>(kernel, kernel_rev, c.minimiser, c.left_position, c.right_position);
        else {
            c.minimiser = find_minimiser<l>(kernel, kernel_rev, c.left_position, c.right_position);
            c.rolling = true;
        }
    }

    bool on_level = c.minimiser == c.current_pos;
    if(!on_level && c.minimiser != c.current_neg) {
        uint64_t rank;
        if constexpr (l == 1 && ahead)
            on_level = r1.contains_from(c.minimiser, bucket, rank);
        else
            on_level = level_r<l>().contains(c.minimiser, rank);
        if(on_level) {
            // the windows of all offsets are read into the buffer
            uint64_t p, n;
            minimiser_range<l>(rank, p, n);
            if constexpr (no_shapes > 0)
                fill_buffer128<l>(c.offsets, c.buffer, p, n);
            else
                fill_buffer<l>(c.offsets, c.buffer, p, n);
            c.no_minimiser = n;
            c.current_pos = c.minimiser;
        }
        else
            c.current_neg = c.minimiser;
    }
    if(on_level) {
        for(int i = l; i < max_level; i++)
            levels[i].rolling = false;
        const uint64_t *buffer = c.buffer;
        const size_t span = this->span<l>();
        found_kmers += locate_windows<l, no_shapes>(c.offsets, c.no_minimiser, query, active,
            c.left_position, c.right_position, positions, no_positions,
            [&](const size_t i, const size_t pos) {
                if constexpr (no_shapes > 0)
                    return mask128_t{buffer[2*(i*span + pos)], buffer[2*(i*span + pos) + 1]};
                else
                    return mask128_t{buffer[i*span + pos], 0};
            },
            [&](const uint64_t pos, const uint64_t length) { return within_sequence(pos, length); });
        return true;
    }
    if constexpr (l < max_level)
        return locate_on_levels<l + 1, max_level, no_shapes, ahead>(levels, kernel, kernel_rev, query, active, bucket, positions, no_positions, found_kmers);
    else
        return false;
}


// ahead: for a first level that does not fit into the cache, where every new minimiser is a chain of cache misses. the
// windows and minimisers of blocks of the query are worked out before they are searched, and the lookups of the
// minimisers are prefetched in two steps, all first steps before all second ones. for a small first level this costs
// more than it saves, the windows are then worked out one by one
template<int max_level, int no_shapes, bool use_ht, bool ahead>
bool RSHash::streaming_locate_levels(const seqan3::bitpacked_sequence<seqan3::dna4> &query,
    std::vector<uint64_t> &positions, uint64_t &found_kmers, uint64_t &no_positions)
{
    const int64_t query_length = query.size();
    // shapes: the padded query, so that the shapes at the query ends are found as well
    const int64_t pad_left = no_shapes > 0 ? borders.pad_left : 0, pad_right = no_shapes > 0 ? borders.pad_right : 0;
    const int64_t size = window_size;
    const int64_t no_windows = pad_left + query_length + pad_right - size + 1;
    if(no_windows <= 0)
        return false;

    const uint64_t found_kmers_before = found_kmers;
    LocateLevel levels[max_level];
    // the memory of the levels is reused by the following queries of the thread
    constexpr uint64_t words = no_shapes > 0 ? 2 : 1;
    const uint64_t thresholds[] = {m_thres1, m_thres2, m_thres3}, spans[] = {span1, span2, span3};
    size_t no_words = 0;
    for(int i = 0; i < max_level; i++)
        no_words += thresholds[i] * (1 + words * spans[i]);
    static thread_local std::vector<uint64_t> memory;
    if(memory.size() < no_words)
        memory.resize(no_words);
    for(uint64_t *next = memory.data(); int i : {0, 1, 2}) {
        if(i >= max_level)
            break;
        levels[i].offsets = next;
        levels[i].buffer = next + thresholds[i];
        next += thresholds[i] * (1 + words * spans[i]);
    }

    // the windows of the (padded) query, one base after the other
    const uint64_t *bases = query.raw_data().data();
    const uint64_t shift = windowshift;
    const mask128_t mask = windowmask;
    QueryWindow rolling{0, 0, 0, 0};
    int64_t next_base = -pad_left;
    auto add_base = [&]() {
        const uint64_t base = (next_base >= 0 && next_base < query_length) ? (bases[next_base >> 5] >> (2 * (next_base & 31))) & 3 : 0;
        next_base++;
        if(no_shapes == 0 || size <= 32) {
            rolling.value = (rolling.value >> 2) | (base << shift);
            rolling.value_rev = ((rolling.value_rev << 2) | (base ^ 3)) & mask.lo;
        }
        else {
            rolling.value = (rolling.value >> 2) | (rolling.value_hi << 62);
            rolling.value_hi = (rolling.value_hi >> 2) | (base << shift);
            rolling.value_rev_hi = ((rolling.value_rev_hi << 2) | (rolling.value_rev >> 62)) & mask.hi;
            rolling.value_rev = (rolling.value_rev << 2) | (base ^ 3);
        }
    };
    for(int64_t i = 0; i < size - 1; i++)
        add_base();

    uint64_t absent_minimiser = ~uint64_t{0};   // the last minimiser that is not on the last level
    auto search = [&](const int64_t w, const QueryWindow &window, const uint64_t kernel, const uint64_t kernel_rev, const uint64_t active, const uint64_t bucket) {
        const uint64_t found_before = found_kmers;
        // at the end of the window: none of its hits are kept if they are too many (set_max_hits)
        struct Limit {
            uint64_t &no_positions, &skipped;
            const uint64_t before, max;
            ~Limit() {
                if(no_positions - before > max) [[unlikely]] {
                    no_positions = before;
                    skipped++;
                }
            }
        } limit{no_positions, skipped_windows, no_positions, max_hits};
        const bool on_level = locate_on_levels<1, max_level, no_shapes, ahead>(levels, kernel, kernel_rev, window, active, bucket, positions, no_positions, found_kmers);
        if(!on_level && !ll_always) {
            // most kernels that are not in the text are recognised by their minimiser
            const uint64_t minimiser = levels[max_level - 1].minimiser;
            if(minimiser == absent_minimiser)
                return;
            if(!last_minimisers.may_contain(minimiser)) {
                absent_minimiser = minimiser;
                return;
            }
        }
        // with ll_always the last level for the other windows as well: its text windows are not on the levels, so their
        // positions are added, but a window counts once
        if((!on_level || ll_always) &&
           locate_last_level<no_shapes, use_ht>(window.value, window.value_hi, window.value_rev, window.value_rev_hi, positions, no_positions, active) &&
           found_kmers == found_before)
            found_kmers++;
    };
    auto active_placements = [&](const int64_t w) {
        if constexpr (no_shapes > 0) {
            const uint64_t active = borders.active(w, query_length);
            if(!active)
                // no placement within the query: the window is skipped
                for(auto &c : levels)
                    c.rolling = false;
            return active;
        }
        else
            return ~uint64_t{0};
    };

    if constexpr (!ahead) {
        for(int64_t w = 0; w < no_windows; w++) {
            add_base();
            const uint64_t active = active_placements(w);
            if(!active)
                continue;
            uint64_t kernel, kernel_rev;
            kernel_of<no_shapes>(rolling, kernel, kernel_rev);
            const QueryWindow window = rolling;
            search(w, window, kernel, kernel_rev, active, 0);
        }
    }
    else {
        constexpr int64_t block_size = 128;
        struct Prepared { QueryWindow window; uint64_t kernel, kernel_rev, minimiser, bucket; uint32_t left_position, right_position; };
        Prepared block[block_size];
        uint64_t minimiser = 0;
        size_t left_position = 0, right_position = 0;   // the first update finds the minimiser

        for(int64_t begin = 0; begin < no_windows; begin += block_size) {
            const int64_t n = std::min(block_size, no_windows - begin);
            for(int64_t i = 0; i < n; i++) {
                add_base();
                Prepared &p = block[i];
                p.window = rolling;
                kernel_of<no_shapes>(rolling, p.kernel, p.kernel_rev);
                update_minimiser<1>(p.kernel, p.kernel_rev, minimiser, left_position, right_position);
                p.minimiser = minimiser;
                p.left_position = left_position;
                p.right_position = right_position;
            }
            auto is_new = [&](const int64_t i) { return i == 0 || block[i].minimiser != block[i-1].minimiser; };
            for(int64_t i = 0; i < n; i++)
                if(is_new(i)) r1.prefetch(block[i].minimiser);
            for(int64_t i = 0; i < n; i++)
                if(is_new(i)) r1.prefetch_bucket(block[i].minimiser);
            for(int64_t i = 0; i < n; i++) {
                if(is_new(i)) {
                    block[i].bucket = r1.bucket(block[i].minimiser);
                    r1.prefetch_from(block[i].minimiser, block[i].bucket);
                }
                else
                    block[i].bucket = block[i-1].bucket;
            }
            for(int64_t i = 0; i < n; i++) {
                const uint64_t active = active_placements(begin + i);
                if(!active)
                    continue;
                const Prepared &p = block[i];
                levels[0].minimiser = p.minimiser;
                levels[0].left_position = p.left_position;
                levels[0].right_position = p.right_position;
                search(begin + i, p.window, p.kernel, p.kernel_rev, active, p.bucket);
            }
        }
    }

    return found_kmers > found_kmers_before;
}
