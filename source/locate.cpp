#include <mutex>
#include <functional>
#include <array>
#include <atomic>
#include <thread>
#include <filesystem>
#include <seqan3/io/sequence_file/all.hpp>
#include <cereal/archives/binary.hpp>
#include "rshash.hpp"



template <int no_shapes, bool use_ht>
void RSHash::initialise_locatefn_impl()
{
    // on a large first level the minimisers of a query are worked out ahead and prefetched
    const bool ahead = r1.bitCount() > prefetch_min_bits;
    // on a large second level those of level 2 as well
    const bool ahead2 = ahead && r2.bitCount() > prefetch_min_bits2;
    switch (level) {
    case 1:
        streaming_locate_fn = ahead ? &RSHash::streaming_locate_levels<1, no_shapes, use_ht, true> : &RSHash::streaming_locate_levels<1, no_shapes, use_ht, false>;
        shift_locate_fn     = ahead ? &RSHash::streaming_locate_levels<1, no_shapes, use_ht, true, LocateMode::shift> : &RSHash::streaming_locate_levels<1, no_shapes, use_ht, false, LocateMode::shift>;
        unique_locate_fn    = &RSHash::streaming_locate_levels<1, no_shapes, use_ht, false, LocateMode::unique>;
        locate_fn           = &RSHash::locate_kmers<1, no_shapes, use_ht>;
        break;

    case 2:
        streaming_locate_fn = ahead2 ? &RSHash::streaming_locate_levels<2, no_shapes, use_ht, 2> :
                              ahead ? &RSHash::streaming_locate_levels<2, no_shapes, use_ht, 1> : &RSHash::streaming_locate_levels<2, no_shapes, use_ht, false>;
        shift_locate_fn     = ahead2 ? &RSHash::streaming_locate_levels<2, no_shapes, use_ht, 2, LocateMode::shift> :
                              ahead ? &RSHash::streaming_locate_levels<2, no_shapes, use_ht, 1, LocateMode::shift> : &RSHash::streaming_locate_levels<2, no_shapes, use_ht, false, LocateMode::shift>;
        unique_locate_fn    = &RSHash::streaming_locate_levels<2, no_shapes, use_ht, false, LocateMode::unique>;
        locate_fn           = &RSHash::locate_kmers<2, no_shapes, use_ht>;
        break;

    case 3:
        streaming_locate_fn = ahead2 ? &RSHash::streaming_locate_levels<3, no_shapes, use_ht, 2> :
                              ahead ? &RSHash::streaming_locate_levels<3, no_shapes, use_ht, 1> : &RSHash::streaming_locate_levels<3, no_shapes, use_ht, false>;
        shift_locate_fn     = ahead2 ? &RSHash::streaming_locate_levels<3, no_shapes, use_ht, 2, LocateMode::shift> :
                              ahead ? &RSHash::streaming_locate_levels<3, no_shapes, use_ht, 1, LocateMode::shift> : &RSHash::streaming_locate_levels<3, no_shapes, use_ht, false, LocateMode::shift>;
        unique_locate_fn    = &RSHash::streaming_locate_levels<3, no_shapes, use_ht, false, LocateMode::unique>;
        locate_fn           = &RSHash::locate_kmers<3, no_shapes, use_ht>;
        break;

    default:
        streaming_locate_fn = shift_locate_fn = unique_locate_fn = nullptr;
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


// adds the number of hits of every window to hits: all occurrences of all structures are counted (windows found by several
// shapes are counted several times). from a key to its entries is a chain of cache misses. every step is taken for all
// lookups before the next one, so that the chains overlap. the entries (sequence, position, orientation) are iterated over,
// but not decoded and reported (iterate_entries), those of a window with too many hits (set_max_hits) are not read
template<int no_shapes, bool use_ht>
inline void RSHash::locate_probes(Probe *const probes, size_t no_probes, uint64_t *const hits, FirstHit *const first)
{
    // keeps the lookups that find accepts
    auto keep = [&](auto &&find) {
        size_t no_found = 0;
        for(size_t i = 0; i < no_probes; i++)
            if(find(probes[i]))
                probes[no_found++] = probes[i];
        no_probes = no_found;
    };
    const auto end = [&]() { return probes + no_probes; };
    auto count_hits = [&]() {
        for(const Probe *p = probes; p < end(); p++)
            hits[p->window] += p->times * (p->end - p->begin);
    };
    const bool several = no_probes > 1;

    if constexpr (use_ht && no_shapes > 0) {
        if(bitvector_tables) {
            auto map = [&](const Probe &p) -> BitvectorMap& { return (p.canonical ? canonical_bitvectors : bitvectors)[p.j]; };
            if(several) {
                for(const Probe *p = probes; p < end(); p++) map(*p).prefetch(p->key);
                for(const Probe *p = probes; p < end(); p++) map(*p).prefetch_bucket(p->key);
            }
            keep([&](Probe &p) { return map(p).find(p.key, p.rank); });
            for(Probe *p = probes; p < end(); p++) {
                map(*p).range(p->rank, p->begin, p->end);
                map(*p).values.prefetch(p->begin);
            }
            count_hits();
            if(first && no_probes > 0)
                first->set(true, map(probes[0]).values.access(probes[0].begin), (int64_t) shapes.overlap - (int64_t) probes[0].dist);
            for(const Probe *p = probes; p < end(); p++)
                if(hits[p->window] <= max_hits)
                    iterate_entries(map(*p).values, p->begin, p->end); // positions.push_back(...)
            return;
        }
    }
    if constexpr (use_ht) {
        auto map = [&](const Probe &p) -> const FlatMap& { return (p.canonical ? canonical_maps : hashmaps)[p.j]; };
        if(several)
            for(const Probe *p = probes; p < end(); p++) map(*p).prefetch(p->key);
        keep([&](Probe &p) {
            if(!map(p).find(p.key, p.begin, p.end))
                return false;
            map(p).prefetch_value(p.begin);
            return true;
        });
        count_hits();
        if(first && no_probes > 0)
            first->set(true, map(probes[0]).value(probes[0].begin), (int64_t) shapes.overlap - (int64_t) probes[0].dist);
        for(const Probe *p = probes; p < end(); p++)
            if(hits[p->window] <= max_hits)
                map(*p).iterate(p->begin, p->end); // positions.push_back(...)
    }
    else {
        if(several) {
            for(const Probe *p = probes; p < end(); p++) ri[p->j].prefetch(p->key);
            for(const Probe *p = probes; p < end(); p++) ri[p->j].prefetch_bucket(p->key);
        }
        keep([&](Probe &p) { return ri[p.j].contains(p.key, p.rank); });
        for(Probe *p = probes; p < end(); p++) {
            p->begin = si_select[p->j].select(p->rank);
            p->end = next_one(si[p->j].data(), p->begin + 1);
            offsetsi[p->j].prefetch(p->begin);
        }
        count_hits();
        if(first && no_probes > 0)
            first->set(false, offsetsi[probes[0].j].access(probes[0].begin), shapes.overlap - probes[0].dist);
        // the positions (of the kernel) are iterated over, but not reported
        for(const Probe *p = probes; p < end(); p++)
            if(hits[p->window] <= max_hits)
                iterate_entries<true>(offsetsi[p->j], p->begin, p->end, shapes.overlap - p->dist); // positions.push_back(...)
    }
}


template<int no_shapes, bool use_ht>
inline bool RSHash::locate_last_level(const uint64_t kmer, const uint64_t kmer_hi, const uint64_t kmer_rc, const uint64_t kmer_rc_hi,
    std::vector<uint64_t> &positions, uint64_t &no_positions, const uint64_t active, FirstHit *const first)
{
    // without a last level: only the core lists (if any), the cores in the tables are not stored
    if(!store_last_level && !core_lists)
        return false;

    if constexpr (use_ht && no_shapes > 0) {
        if(core_lists) {
            uint64_t first_entry = ~uint64_t{0};
            const CoreMap::Result result = core_map.query<false>({kmer, kmer_hi}, {kmer_rc, kmer_rc_hi}, active, no_positions, max_hits, first ? &first_entry : nullptr);
            if(first && first_entry != ~uint64_t{0})
                first->set(true, first_entry, 0);
            if(result != CoreMap::Result::in_tables || !store_last_level)
                return result == CoreMap::Result::found;
        }
    }

    std::array<Probe, 2 * std::max(no_shapes, 1)> few_probes;
    std::vector<Probe> many_probes;   // more hash table shapes than shapes (--ht-shape)
    Probe *probes = few_probes.data();
    if(2 * ll_shapes.size() > few_probes.size()) [[unlikely]] {
        many_probes.resize(2 * ll_shapes.size());
        probes = many_probes.data();
    }
    const size_t no_probes = last_level_probes<no_shapes>({kmer, kmer_hi, kmer_rc, kmer_rc_hi}, active, 0, probes);
    uint64_t hits = 0;
    locate_probes<no_shapes, use_ht>(probes, no_probes, &hits, first);
    no_positions += hits;

    return hits > 0;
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
        if(!on_level || ll_always)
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
        // most windows differ in the bases all shapes compare (at least the kernel). every matching shape has to lie
        // within one sequence: checked once for the whole window, and for the single shapes only if it does not
        auto check = [&](const uint64_t lo, const uint64_t hi, const mask128_t &common, const int o) {
            if(((lo & common.lo) | (hi & common.hi)) != 0)
                return;
            uint64_t m = 0;
            for(int j = 0; j < no_shapes; ++j) {
                const mask128_t &mask = o ? shapes.shapes[j].w_mask_rev : shapes.shapes[j].w_mask;
                m |= uint64_t{((lo & mask.lo) | (hi & mask.hi)) == 0} << j;
            }
            m &= _pext_u64(active >> o, 0x5555555555555555);
            if(!m)
                return;
            if(in_sequence(window_pos, window_size)) [[likely]] {
                matches += std::popcount(m);
                return;
            }
            for(; m; m &= m - 1) {
                const Shape64 &shape = shapes.shapes[std::countr_zero(m)];
                matches += in_sequence(window_pos + (o ? shape.w_rev_dist_right : shape.w_dist_right), shape.length);
            }
        };
        if(fwd)
            check(window_lo ^ query.value, window_hi ^ query.value_hi, common_mask, 0);
        if(rc)
            check(window_lo ^ query.value_rev, window_hi ^ query.value_rev_hi, common_mask_rev, 1);
        return matches;
    }
    else
        // k-mers (k <= 32) lie in the low word
        return ((fwd && query.value == window_lo) || (rc && query.value_rev == window_lo)) && in_sequence(window_pos, window_size);
}


// counts the shape occurrences (k-mers) matching the query among the candidate windows of all minimiser offsets;
// window_at(i, pos) gives the (lo, hi) words of the window at position pos of offset i,
// in_sequence(pos, length) whether pos .. pos+length-1 lies within one sequence.
// texts: the text of the offsets, if it was read (read_texts): most offsets do not match, they are skipped eight at a time
template<int level, int no_shapes, typename WindowAt, typename InSequence>
[[gnu::always_inline]] inline bool RSHash::locate_windows(const uint64_t *offsets, const size_t no_minimiser,
    const QueryWindow &query, const uint64_t active,
    const size_t left_minimiser_pos, const size_t right_minimiser_pos,
    std::vector<uint64_t> &positions, uint64_t &no_positions, WindowAt &&window_at, InSequence &&in_sequence, FirstHit *const first, const Texts *const texts)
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

    bool found = false;
    // agrees: see for_matching_offsets. not inlined: most offsets do not get here, and inlined it made 31-mers up to 25% slower
    auto check_offset = [&](const size_t i, const auto agrees) __attribute__((noinline)) {
        uint64_t window_start = offsets[i];
        if constexpr (no_shapes > 0)
            window_start -= shapes.overlap;

        for(size_t c = 0; c < no_candidates; c++) {
            const Candidate &candidate = candidates[c];
            if(!(candidate.fwd && agrees(c, true)) && !(candidate.rc && agrees(c, false)))
                continue;
            const mask128_t window = no_shapes == 0 ? mask128_t{0, 0} : window_at(i, candidate.pos);
            const uint64_t window_pos = window_start + candidate.pos;
            auto matches = [&](const bool fwd, const bool rc) -> uint64_t {
                // k-mers agree in all bases
                if constexpr (no_shapes == 0)
                    return ((fwd && agrees(c, true)) || (rc && agrees(c, false))) && in_sequence(window_pos, window_size);
                else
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
                if(first)
                    first->set(false, window_pos + shapes.overlap, 0);
                do_not_optimize(window_pos + shapes.overlap); // position of the kernel, positions.push_back(...)
                no_positions += match;
                found = true;
            }
        }
    };

    // (a single offset is checked directly)
    if(texts && no_minimiser > 1)
        for_matching_offsets<no_shapes>(*texts, no_minimiser, candidates, no_candidates, query, [&](const size_t i, const auto agrees) { check_offset(i, agrees); return false; });
    else
        for(size_t i = 0; i < no_minimiser; i++)
            check_offset(i, [&](const size_t c, const bool forward) {
                const mask128_t window = window_at(i, candidates[c].pos);
                return no_shapes > 0 || window.lo == (forward ? query.value : query.value_rev);
            });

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


// looks up a query window on the levels l..max_level: on the first one that stores its minimiser. false if none does,
// the minimiser of the deepest level is then levels[max_level - 1].minimiser.
// ahead: the minimiser of level 1 is given in levels[0], ahead_range are its offsets in offsets1 (none: it is not stored).
// 2: that of level 2 and its offsets are in levels[1].given
template<int l, int max_level, int no_shapes, int ahead>
[[gnu::always_inline]] inline bool RSHash::locate_on_levels(LocateLevel *levels, const uint64_t kernel, const uint64_t kernel_rev,
    const QueryWindow &query, const uint64_t active, const OffsetRange ahead_range,
    std::vector<uint64_t> &positions, uint64_t &no_positions, uint64_t &found_kmers, FirstHit *const first)
{
    LocateLevel &c = levels[l - 1];
    constexpr bool given = l == 2 && ahead == 2;
    if constexpr (given) {
        c.minimiser = c.given->minimiser;
        c.left_position = c.given->left_position;
        c.right_position = c.given->right_position;
        c.rolling = true;
    }
    else if constexpr (l > 1 || !ahead) {
        if(c.rolling)
            update_minimiser<l>(kernel, kernel_rev, c.minimiser, c.left_position, c.right_position);
        else {
            c.minimiser = find_minimiser<l>(kernel, kernel_rev, c.left_position, c.right_position);
            c.rolling = true;
        }
    }

    bool on_level = c.minimiser == c.current_pos;
    if(!on_level && c.minimiser != c.current_neg) {
        uint64_t p, n;
        if constexpr (l == 1 && ahead) {
            p = ahead_range.begin;
            n = ahead_range.size;
            on_level = n > 0;
        }
        else if constexpr (given) {
            p = c.given->begin;
            n = c.given->size;
            on_level = n > 0;
        }
        else {
            uint64_t rank;
            on_level = level_r<l>().contains(c.minimiser, rank);
            if(on_level)
                minimiser_range<l>(rank, p, n);
        }
        if(on_level) {
            // the text of all offsets is read into the buffer
            read_texts<l>(c.offsets, {c.buffer, c.stride}, p, n);
            c.no_minimiser = n;
            c.current_pos = c.minimiser;
        }
        else
        {
            c.current_neg = c.minimiser;
            if constexpr (l == max_level)
                c.on_last_level = !filter_last_level || last_minimisers.contains(c.minimiser);
        }
    }
    if(on_level) {
        for(int i = l; i < max_level; i++)
            levels[i].rolling = false;
        const Texts texts{c.buffer, c.stride};
        found_kmers += locate_windows<l, no_shapes>(c.offsets, c.no_minimiser, query, active,
            c.left_position, c.right_position, positions, no_positions,
            [&](const size_t i, const size_t pos) {
                const mask128_t window = texts.window(i, pos);
                return mask128_t{window.lo & windowmask.lo, window.hi & windowmask.hi};
            },
            [&](const uint64_t pos, const uint64_t length) { return within_sequence(pos, length); }, first, &texts);
        return true;
    }
    if constexpr (l < max_level)
        return locate_on_levels<l + 1, max_level, no_shapes, ahead>(levels, kernel, kernel_rev, query, active, ahead_range, positions, no_positions, found_kmers, first);
    else
        return false;
}


// ahead: for a first level that does not fit into the cache, where every new minimiser is a chain of cache misses. the
// windows and minimisers of blocks of the query are worked out before they are searched, and the lookups of the
// minimisers are prefetched in two steps, all first steps before all second ones. for a small first level this costs
// more than it saves, the windows are then worked out one by one
//
// mode shift: a window that continues the match of the previous one in a unique run of the text is not searched, it has
// this one hit (see unique_runs). mode unique: the query is a sequence of the text or its reverse complement, positions
// gets the (padded) query windows that find nothing but themselves
template<int max_level, int no_shapes, bool use_ht, int ahead, RSHash::LocateMode mode>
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
    size_t no_words = 0;
    for(int i = 0; i < max_level; i++) {
        levels[i].stride = (std::array{m_thres1, m_thres2, m_thres3}[i] + 7) / 8 * 8;
        no_words += 4 * levels[i].stride;
    }
    static thread_local std::vector<uint64_t> memory;
    if(memory.size() < no_words)
        memory.resize(no_words);
    for(uint64_t *next = memory.data(); auto &c : levels) {
        c.offsets = next;
        c.buffer = next + c.stride;
        next += 4 * c.stride;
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

    FirstHit first_hit;
    uint64_t window_hits = 0;   // of the window last searched
    // the windows that reach the last level wait here: they are looked up together, every step for all of them before the
    // next one (see locate_probes)
    struct Pending { QueryWindow window; uint64_t active; };
    constexpr size_t batch_size = mode == LocateMode::all ? 32 : 1, max_probes = 2 * std::max(no_shapes, 1);
    std::array<Pending, batch_size> pending;
    std::array<Probe, batch_size * max_probes> pending_probes;
    size_t no_pending = 0;
    const bool batched = mode == LocateMode::all && !ll_always && (store_last_level || core_lists) && 2 * ll_shapes.size() <= max_probes;
    auto search_pending = [&]() {
        uint64_t hits[batch_size] = {};
        size_t no_probes = 0;
        auto add_probes = [&](const size_t i) {
            no_probes += last_level_probes<no_shapes>(pending[i].window, pending[i].active, i, pending_probes.data() + no_probes);
        };
        bool lists = false;
        if constexpr (use_ht && no_shapes > 0) {
            lists = core_lists;
            if(lists) {
                std::array<uint64_t, batch_size> cores;
                std::array<CoreMap::Found, batch_size> found;
                auto window = [&](const size_t i) { return mask128_t{pending[i].window.value, pending[i].window.value_hi}; };
                auto window_rc = [&](const size_t i) { return mask128_t{pending[i].window.value_rev, pending[i].window.value_rev_hi}; };
                for(size_t i = 0; i < no_pending; i++) {
                    cores[i] = core_map.core_of(window(i), window_rc(i));
                    core_map.prefetch(cores[i]);
                }
                for(size_t i = 0; i < no_pending; i++) core_map.prefetch_bucket(cores[i]);
                for(size_t i = 0; i < no_pending; i++) found[i] = core_map.look_up(cores[i]);
                for(size_t i = 0; i < no_pending; i++)
                    if(core_map.query<false>(window(i), window_rc(i), pending[i].active, hits[i], max_hits, nullptr, &found[i]) == CoreMap::Result::in_tables && store_last_level)
                        add_probes(i);
            }
        }
        if(!lists)
            for(size_t i = 0; i < no_pending; i++) add_probes(i);
        locate_probes<no_shapes, use_ht>(pending_probes.data(), no_probes, hits);
        for(size_t i = 0; i < no_pending; i++) {
            found_kmers += hits[i] > 0;
            if(hits[i] > max_hits) [[unlikely]]
                skipped_windows++;
            else
                no_positions += hits[i];
        }
        no_pending = 0;
    };

    // given: as ahead of locate_on_levels. always inlined as what it calls: left to the compiler some of the variants were up to
    // 20% slower
    auto search = [&]<int given>(const int64_t w, const QueryWindow &window, const uint64_t kernel, const uint64_t kernel_rev, const uint64_t active, const OffsetRange range) __attribute__((always_inline)) {
        const uint64_t found_before = found_kmers, positions_before = no_positions;
        FirstHit *const first = mode == LocateMode::shift ? &first_hit : nullptr;
        first_hit.found = false;
        const bool on_level = locate_on_levels<1, max_level, no_shapes, given>(levels, kernel, kernel_rev, window, active, range, positions, no_positions, found_kmers, first);
        if constexpr (mode == LocateMode::all) {
            if(batched) {
                if(!on_level && levels[max_level - 1].on_last_level) {
                    pending[no_pending++] = {window, active};
                    if(no_pending == pending.size())
                        search_pending();
                }
                else if(no_positions - positions_before > max_hits) [[unlikely]] {
                    no_positions = positions_before;
                    skipped_windows++;
                }
                return;
            }
        }
        // with ll_always the last level for the other windows as well: its text windows are not on the levels, so their
        // positions are added, but a window counts once
        if((ll_always || (!on_level && levels[max_level - 1].on_last_level)) &&
           locate_last_level<no_shapes, use_ht>(window.value, window.value_hi, window.value_rev, window.value_rev_hi, positions, no_positions, active, first) &&
           found_kmers == found_before)
            found_kmers++;
        window_hits = no_positions - positions_before;
        if constexpr (mode == LocateMode::unique) {
            // every shape finds the window itself
            if(window_hits == std::max(no_shapes, 1) && (no_shapes == 0 || active == borders.all))
                positions.push_back(w);
        }
        else if(window_hits > max_hits) [[unlikely]] {
            // none of the hits are kept (set_max_hits)
            no_positions = positions_before;
            skipped_windows++;
        }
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

    // ahead: the next n windows, the lookups of their first level minimisers are prefetched
    constexpr int64_t block_size = 128;
    struct Prepared { QueryWindow window; uint64_t kernel, kernel_rev, minimiser, bucket; OffsetRange range; uint32_t left_position, right_position; };
    std::array<Prepared, ahead ? block_size : 1> block;
    std::array<PreparedSecond, ahead == 2 ? block_size : 1> second;
    uint64_t block_minimiser = 0;
    size_t block_left = 0, block_right = 0;   // the first update finds the minimiser
    auto prepare = [&](const int64_t n) {
        for(int64_t i = 0; i < n; i++) {
            add_base();
            Prepared &p = block[i];
            p.window = rolling;
            kernel_of<no_shapes>(rolling, p.kernel, p.kernel_rev);
            update_minimiser<1>(p.kernel, p.kernel_rev, block_minimiser, block_left, block_right);
            p.minimiser = block_minimiser;
            p.left_position = block_left;
            p.right_position = block_right;
        }
        // the lookups of the new minimisers, every step for all of them before the next one
        std::array<uint8_t, block_size> news;
        int64_t no_new = 0;
        for(int64_t i = 0; i < n; i++) {
            if(i == 0 || block[i].minimiser != block[i-1].minimiser) {
                news[no_new++] = i;
                r1.prefetch(block[i].minimiser);
            }
        }
        for(int64_t j = 0; j < no_new; j++)
            r1.prefetch_bucket(block[news[j]].minimiser);
        for(int64_t j = 0; j < no_new; j++) {
            Prepared &p = block[news[j]];
            p.bucket = r1.bucket(p.minimiser);
            r1.prefetch_from(p.minimiser, p.bucket);
        }
        for(int64_t j = 0; j < no_new; j++) {
            Prepared &p = block[news[j]];
            uint64_t rank;
            p.range = {0, 0};
            if(r1.contains_from(p.minimiser, p.bucket, rank)) {
                minimiser_range<1>(rank, p.range.begin, p.range.size);
                offsets1.prefetch(p.range.begin);
            }
            for(int64_t i = news[j] + 1; i < (j + 1 < no_new ? news[j + 1] : n); i++)
                block[i].range = p.range;
        }
        if constexpr (ahead == 2)
            prepare_second_level(block.data(), second.data(), n);
    };
    auto search_prepared = [&](const int64_t w, const Prepared &p, const uint64_t active) {
        levels[0].minimiser = p.minimiser;
        levels[0].left_position = p.left_position;
        levels[0].right_position = p.right_position;
        if constexpr (ahead == 2)
            levels[1].given = &second[&p - block.data()];
        search.template operator()<ahead>(w, p.window, p.kernel, p.kernel_rev, active, p.range);
    };

    if constexpr (mode == LocateMode::shift) {
        // the text window of the last match moves along with the query: its start, its orientation, and the number of
        // windows since the query last matched it (then the text at the position continues in another way)
        int64_t anchor = 0;
        bool has_anchor = false, forward = true;
        int64_t misses = 0;
        // the run of unique_runs last looked up
        uint64_t run_begin = 0, run_end = 0;
        bool run_unique = false;
        // the cover of the last set of placements that was not all of them (at the query ends)
        uint64_t part_active = 0;
        mask128_t part[2] = {};
        const int64_t overlap = shapes.overlap, text_end = 32 * (int64_t) text.size() - 96;

        // ahead: while windows are searched they are prepared in blocks, first of 8, then of 32 and 128 windows: after a
        // match the windows will most likely be shifted, and what was prepared is not needed
        int64_t shift_block_size = 8;
        int64_t next_run = 0;   // the next window for which the following bases are compared at once
        int64_t block_begin = 0, block_end = 0;
        bool shifted = false;

        // window w has the unique hit at the anchor: the following windows that agree with the text in all bases and lie in the
        // same run have one as well. returns their number. not inlined: it is rarely called from the loop below
        auto extend_run = [&](const int64_t w, const uint64_t position, const uint64_t hits) __attribute__((noinline)) -> int64_t {
            const int64_t q = w - pad_left;
            if(q < 0)
                return 0;
            const int64_t max = std::min({(no_shapes == 0 ? no_windows - 1 : std::min(no_windows - 1, borders.last_all_minus_L + query_length)) - w, query_length - q - size,
                (int64_t) std::min<uint64_t>(forward ? run_end - 1 - position : position - run_begin, 1 << 30), forward ? text_end - anchor : anchor});
            if(max <= 0)
                return 0;
            const int64_t same = matching_bases(query, q, forward ? anchor : anchor + size - 1, forward, size + max);
            next_run = w + same + 1;
            const int64_t n = same - size;
            if(n <= 0)
                return 0;
            found_kmers += n;
            shifted_windows += n;
            if(hits <= max_hits) [[likely]]
                no_positions += n * hits;
            else
                skipped_windows += n;
            for(int64_t i = 1; i <= n; i++)
                do_not_optimize(forward ? position + i : position - i); // positions.push_back(...)
            anchor += forward ? n : -n;
            if(q + n + size > next_base) {
                rolling = window_of(query, q + n);
                next_base = q + n + size;
            }
            return n;
        };

        for(int64_t w = 0; w < no_windows; w++) {
            if constexpr (ahead) {
                if(w >= block_end && !shifted) {
                    block_begin = w;
                    block_end = std::min(w + shift_block_size, no_windows);
                    block_left = block_right = 0;
                    prepare(block_end - block_begin);
                    shift_block_size = std::min(4 * shift_block_size, block_size);
                }
            }
            const bool prepared = ahead && w < block_end;
            if(!prepared)
                add_base();
            const QueryWindow window = prepared ? block[w - block_begin].window : rolling;
            shifted = false;
            const uint64_t active = active_placements(w);
            if(!active) {
                has_anchor = false;
                continue;
            }
            bool at_anchor = false;
            if(has_anchor) {
                anchor += forward ? 1 : -1;
                if(anchor < 0 || anchor > text_end)
                    has_anchor = false;
            }
            if(has_anchor) {
                // the query has to agree with the text on the care bases of all its placements, also of those of the
                // other orientation: then it has the values of the text window, and its hits
                const mask128_t *cover = shift_cover;
                if(no_shapes > 0 && active != borders.all) {
                    if(active != part_active) {
                        part_active = active;
                        for(const int f : {0, 1}) {
                            part[f] = {0, 0};
                            for(int s = 0; s < 2*no_shapes; s++)
                                if((active >> s) & 1)
                                    part[f] = {part[f].lo | placement_cover[s][f].lo, part[f].hi | placement_cover[s][f].hi};
                        }
                    }
                    cover = part;
                }
                const uint64_t lo = get_word64(anchor) ^ (forward ? window.value : window.value_rev);
                const uint64_t hi = size <= 32 ? 0 : get_word64(anchor + 32) ^ (forward ? window.value_hi : window.value_rev_hi);
                at_anchor = ((lo & cover[forward].lo) | (hi & cover[forward].hi)) == 0;
                if(at_anchor) {
                    const uint64_t position = anchor + overlap;
                    if(position < run_begin || position >= run_end) {
                        const uint64_t i = unique_runs.rank(position + 1);
                        run_unique = i & 1;
                        run_begin = i > 0 ? unique_runs.select(i - 1) : 0;
                        run_end = i < no_unique_ends ? unique_runs.select(i) : ~uint64_t{0};
                    }
                    // one hit for every placement of this orientation
                    const uint64_t hits = no_shapes == 0 ? 1 : std::popcount(active & (forward ? 0x5555555555555555 : 0xAAAAAAAAAAAAAAAA));
                    if(run_unique && hits > 0) {
                        misses = 0;
                        shifted = true;
                        shift_block_size = 8;
                        found_kmers++;
                        shifted_windows++;
                        do_not_optimize(position); // positions.push_back(...)
                        if(hits <= max_hits) [[likely]]
                            no_positions += hits;
                        else
                            skipped_windows++;
                        for(auto &c : levels)
                            c.rolling = false;
                        if(w >= next_run && (no_shapes == 0 || active == borders.all))
                            w += extend_run(w, position, hits);
                        continue;
                    }
                }
            }

            uint64_t kernel, kernel_rev;
            kernel_of<no_shapes>(window, kernel, kernel_rev);
            if(prepared) {
                if constexpr (ahead)
                    search_prepared(w, block[w - block_begin], active);
                levels[0].rolling = true;   // for the next window, if it is not prepared
            }
            else
                search.template operator()<0>(w, window, kernel, kernel_rev, active, OffsetRange{0, 0});

            if(at_anchor)
                misses = 0;
            else if(has_anchor && ++misses > size)
                has_anchor = false;
            // a match at (probably) one position, or the first one if there is no other candidate. a wrong anchor costs
            // time only: the text there is always compared with the query
            if(first_hit.found && (!has_anchor || (!at_anchor && window_hits <= std::max(no_shapes, 1)))) {
                uint64_t position = first_hit.value;
                if(first_hit.entry && position_bits > 0) {
                    const PositionEntry entry = decode_entry(position, position_bits);
                    position = endpoints.select(entry.sequence + 1) + entry.position;
                }
                position += first_hit.shift;
                anchor = (int64_t) position - overlap;
                has_anchor = anchor >= 0 && anchor <= text_end;
                if(has_anchor) {
                    const QueryWindow text_window{get_word64(anchor) & mask.lo, size <= 32 ? 0 : get_word64(anchor + 32) & mask.hi, 0, 0};
                    uint64_t text_kernel, unused;
                    kernel_of<no_shapes>(text_window, text_kernel, unused);
                    forward = text_kernel == kernel;
                    misses = 0;
                }
            }
        }
    }
    else if constexpr (!ahead) {
        for(int64_t w = 0; w < no_windows; w++) {
            add_base();
            const uint64_t active = active_placements(w);
            if(!active)
                continue;
            uint64_t kernel, kernel_rev;
            kernel_of<no_shapes>(rolling, kernel, kernel_rev);
            const QueryWindow window = rolling;
            search.template operator()<0>(w, window, kernel, kernel_rev, active, OffsetRange{0, 0});
        }
    }
    else {
        for(int64_t begin = 0; begin < no_windows; begin += block_size) {
            const int64_t n = std::min(block_size, no_windows - begin);
            prepare(n);
            for(int64_t i = 0; i < n; i++) {
                const uint64_t active = active_placements(begin + i);
                if(active)
                    search_prepared(begin + i, block[i], active);
            }
        }
    }

    if(no_pending > 0)
        search_pending();

    return found_kmers > found_kmers_before;
}


bool RSHash::locate_shift(const seqan3::bitpacked_sequence<seqan3::dna4> &query,
    std::vector<uint64_t> &positions, uint64_t &found_kmers, uint64_t &no_positions)
{
    if(!has_runs || ll_always)
        throw std::runtime_error("locate_shift needs an index with unique runs and does not support ll_always");
    return (this->*shift_locate_fn)(query, positions, found_kmers, no_positions);
}


void RSHash::initialise_shift()
{
    // the mask in the window of the other orientation
    auto flip = [&](const mask128_t &m) {
        const mask128_t c = crc128(m, window_size);
        return mask128_t{(c.lo ^ windowmask.lo) & windowmask.lo, (c.hi ^ windowmask.hi) & windowmask.hi};
    };
    if(number_shapes == 0) {
        shift_cover[0] = shift_cover[1] = windowmask;
        return;
    }
    shift_cover[0] = shift_cover[1] = {0, 0};
    for(int i = 0; i < number_shapes; i++) {
        const mask128_t fwd = shapes.shapes[i].w_mask, rev = shapes.shapes[i].w_mask_rev;
        placement_cover[2*i][0] = flip(fwd);
        placement_cover[2*i][1] = fwd;
        placement_cover[2*i + 1][0] = rev;
        placement_cover[2*i + 1][1] = flip(rev);
        for(int s = 2*i; s < 2*i + 2; s++)
            for(const int f : {0, 1})
                shift_cover[f] = {shift_cover[f].lo | placement_cover[s][f].lo, shift_cover[f].hi | placement_cover[s][f].hi};
    }
}


template<int l>
void RSHash::find_last_minimisers(const size_t no_parts, const KernelParts &kernels)
{
    auto sort_unique = [](std::vector<uint64_t> &v) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    };
    std::vector<uint64_t> minimisers;
    std::mutex mutex;
    std::atomic<size_t> next{0};
    auto work = [&]() {
        std::vector<uint64_t> found;
        size_t limit = size_t{1} << 20;
        const std::function<void(uint64_t)> add = [&](const uint64_t kernel) {
            size_t left, right;
            found.push_back(find_minimiser<l>(kernel, crc(kernel, k), left, right));
            // kernels in repeats share few minimisers
            if(found.size() >= limit) {
                sort_unique(found);
                limit = std::max(limit, 2 * found.size());
            }
        };
        for(size_t part; (part = next.fetch_add(1)) < no_parts;)
            kernels(part, add);
        sort_unique(found);
        const std::lock_guard lock(mutex);
        minimisers.insert(minimisers.end(), found.begin(), found.end());
        sort_unique(minimisers);
    };
    {
        std::vector<std::jthread> workers;
        const size_t no_threads = parallel_last_level ? std::clamp<size_t>(std::thread::hardware_concurrency(), 1, 16) : 1;
        for(size_t t = 1; t < std::min(no_threads, no_parts); t++)
            workers.emplace_back(work);
        work();
    }

    const uint64_t m = l == 1 ? m1 : l == 2 ? m2 : m3;
    const Scramble scramble = level_scramble(l);
    for(auto &minimiser : minimisers)
        minimiser = scramble(minimiser);
    std::sort(minimisers.begin(), minimisers.end());
    // an empty set gets a universe of size 1, it would be stored as a bitmap of the universe
    last_minimisers = ScrambledSet(minimisers, minimisers.empty() ? 1 : uint64_t{1} << (2*m), scramble);
}


// the minimisers of the last of the levels of all kernels of the last level: the last level is only asked for them
void RSHash::build_last_level_filter(const size_t no_parts, const KernelParts &kernels)
{
    filter_last_level = true;
    if(level == 1)
        find_last_minimisers<1>(no_parts, kernels);
    else if(level == 2)
        find_last_minimisers<2>(no_parts, kernels);
    else
        find_last_minimisers<3>(no_parts, kernels);
}


// for older indexes, which do not store the filter
void RSHash::initialise_last_level_filter()
{
    // all kernels of the last level have to be known: the k-mers of the hash table or the cores
    filter_last_level = use_ht && !custom_ll_shapes && (number_shapes == 0 ? !canonical_maps.empty() : core_lists);
    if(!filter_last_level)
        return;
    build_last_level_filter(1, [&](size_t, const std::function<void(uint64_t)> &add) {
        if(number_shapes == 0)
            canonical_maps[0].for_each_key(add);
        else
            core_map.for_each_core(add);
    });
}


void RSHash::build_unique_runs(const unsigned threads)
{
    if(!loc || threshold > 0 || !store_last_level || custom_ll_shapes)
        throw std::runtime_error("the unique runs need an index with --loc, without -t, --no-last-level and --ht-shape");

    // the sequences, long ones in pieces. they overlap, so that every window lies in one of them with all its placements
    constexpr uint64_t piece = uint64_t{1} << 20;
    const uint64_t pad = 2 * window_size + 8;
    std::vector<std::pair<uint64_t, uint64_t>> pieces;
    const uint64_t no_sequences = endpoints.rank(endpoints.size()) - 2;   // endpoints: 0, the starts, the end of the last
    for(uint64_t i = 0; i < no_sequences; i++) {
        uint64_t begin = endpoints.select(i + 1);
        const uint64_t end = endpoints.select(i + 2);
        for(; begin + piece + pad < end; begin += piece)
            pieces.push_back({begin, begin + piece + pad});
        pieces.push_back({begin, end});
    }

    // bit p: the window with its kernel at p is unique, also its reverse complement
    std::vector<uint64_t> unique[2];
    for(auto &bits : unique)
        bits.assign(text.size() / 2 + 2, 0);
    // a window with more hits is not unique, its lists are not read
    const uint64_t saved_max_hits = max_hits;
    max_hits = std::max(number_shapes, 1);
    const int64_t pad_left = number_shapes > 0 ? borders.pad_left : 0;
    std::atomic<size_t> next{0};
    auto work = [&]() {
        std::vector<uint64_t> windows;
        for(size_t first; (first = next.fetch_add(16)) < pieces.size();) {
            for(size_t j = first; j < std::min(first + 16, pieces.size()); j++) {
                const auto [begin, end] = pieces[j];
                const uint64_t length = end - begin;
                for(const bool reverse : {false, true}) {
                    seqan3::bitpacked_sequence<seqan3::dna4> query;
                    query.resize(length);
                    for(uint64_t i = 0; i < length; i++) {
                        const uint64_t p = reverse ? end - 1 - i : begin + i;
                        const uint8_t base = (text[p >> 5] >> (2 * (p & 31))) & 3;
                        query[i] = seqan3::dna4{}.assign_rank(reverse ? base ^ 3 : base);
                    }
                    windows.clear();
                    uint64_t found = 0, no_positions = 0;
                    (this->*unique_locate_fn)(query, windows, found, no_positions);
                    for(const uint64_t w : windows) {
                        const int64_t start = (int64_t) w - pad_left;   // within the query
                        const uint64_t p = (reverse ? (int64_t) end - start - (int64_t) window_size : (int64_t) begin + start) + shapes.overlap;
                        std::atomic_ref(unique[reverse][p >> 6]).fetch_or(uint64_t{1} << (p & 63), std::memory_order_relaxed);
                    }
                }
            }
        }
    };
    {
        std::vector<std::jthread> workers;
        for(unsigned t = 1; t < threads; t++)
            workers.emplace_back(work);
        work();
    }
    max_hits = saved_max_hits;

    std::vector<uint64_t> ends;
    uint64_t previous = 0, no_unique = 0;
    for(size_t i = 0; i < unique[0].size(); i++) {
        const uint64_t both = unique[0][i] & unique[1][i];
        no_unique += std::popcount(both);
        for(uint64_t changes = both ^ ((both << 1) | previous); changes; changes &= changes - 1)
            ends.push_back(64 * i + std::countr_zero(changes));
        previous = both >> 63;
    }
    if(previous)
        ends.push_back(64 * unique[0].size());
    no_unique_ends = ends.size();
    unique_runs = sux::bits::EliasFano<sux::util::AllocType::MALLOC>(std::move(ends), 64 * unique[0].size() + 1);
    has_runs = true;
    std::cout << "unique windows: " << no_unique << " in " << no_unique_ends / 2 << " runs, "
              << (double) unique_runs.bitCount() / (32 * text.size()) << " bits/base\n";
}
