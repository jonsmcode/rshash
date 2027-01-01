#include "rshash.hpp"
#include "minimiser_views.hpp"
#include "kxsort.h"
#include <optional>
#include <atomic>
#include <thread>


inline uint64_t mark_sequences(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> &input, const size_t k,
    sux::bits::EliasFano<sux::util::AllocType::MALLOC> &endpoints)
{
    size_t length = 0;
    uint64_t kmers = 0;
    uint64_t no_sequences = 0;
    for(auto & record : input) {
        length += record.size();
        kmers += record.size() >= k ? record.size() - k + 1 : 0;
        no_sequences++;
    }

    std::cout << "text length: " << length << "\n";
    std::cout << "text kmers: " << kmers <<  '\n';
    std::cout << "no sequences: " << no_sequences << "\n";

    std::cout << "mark endpoints BV...\n";
    bit_vector sequences = bit_vector(length+33, 0);
    sequences[0] = 1;
    sequences[32] = 1;
    uint64_t j = 32;
    for(uint64_t i=0; i < no_sequences; i++) {
        j += input[i].size();
        sequences[j] = 1;
    }
    endpoints = sux::bits::EliasFano(reinterpret_cast<uint64_t*>(sequences.data()), length+33);
    sequences = bit_vector();

    return kmers;
}

template<int level, typename MinimizerT>
inline void RSHash::filter_freq_minimizers(std::vector<MinimizerT> &minimizers,
    std::vector<uint16_t> &counts, size_t &no_minimizers, size_t &no_skmers)
{
    uint64_t max_occurences;
    if constexpr (level == 1)
        max_occurences = m_thres1;
    if constexpr (level == 2)
        max_occurences = m_thres2;
    if constexpr (level == 3)
        max_occurences = m_thres3;

    // k-mer/shape frequency threshold: a k-mer/shape stored on this level must occur less than threshold times, so the
    // minimisers occurring threshold times or more are passed on to the next level; the k-mers/shapes that reach the
    // last level are counted exactly (see last_level). the build view emits all positions of a minimiser in a window
    // (ties), so every occurrence of a k-mer/shape value is found from its own position of the minimiser: the leftmost
    // one on its strand (forward), the mirrored one (reverse complement). a forward and a reverse complement occurrence
    // could only share this position if it held an m-mer equal to its reverse complement, which is impossible for odd
    // m (required with a threshold, see build): frequency <= minimiser occurrences
    size_t no_threshold_minimizers = 0;
    auto exceeds_threshold = [&](const size_t occurences) {
        return threshold > 0 && occurences >= threshold;
    };

    size_t write_pos_idx = 0, write_min_idx = 0;

    // keeps the distinct positions of a minimiser if there are at most threshold of them; the radix sort does not
    // order positions within small buckets, and at levels > 1 two super-k-mers can report the same position
    auto keep_minimizer = [&](const size_t start, const size_t end) {
        const uint64_t minimizer = minimizers[start].first;
        std::sort(minimizers.begin() + start, minimizers.begin() + end, [](auto const &a, auto const &b) { return a.second < b.second; });
        size_t occurences = 0;
        for (size_t j = start; j < end; j++)
            occurences += (j == start || minimizers[j].second != minimizers[j-1].second);
        if(occurences > max_occurences)
            return;
        if(exceeds_threshold(occurences)) {
            no_threshold_minimizers++;
            return;
        }

        minimizers[write_min_idx++].first = minimizer;
        uint64_t previous = 0;
        for (size_t j = start; j < end; j++) {
            const uint64_t position = minimizers[j].second;
            if (j == start || position != previous)
                minimizers[write_pos_idx++].second = position;
            previous = position;
        }
        counts.push_back(static_cast<uint16_t>(occurences));
    };

    // no super-k-mer reached this level
    if(minimizers.empty()) {
        no_minimizers = no_skmers = 0;
        return;
    }

    size_t start = 0;
    for(size_t i = 1; i < minimizers.size(); i++) {
        if(minimizers[i].first != minimizers[start].first) {
            keep_minimizer(start, i);
            start = i;
        }
    }
    keep_minimizer(start, minimizers.size());

    if(no_threshold_minimizers > 0)
        std::cout << no_threshold_minimizers << " minimizers passed on because of the k-mer threshold " << threshold << "\n";

    no_minimizers = write_min_idx;
    no_skmers = write_pos_idx;
}


template<int level, typename MinimizerT>
inline uint64_t RSHash::get_minimizers(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> &sequences,
    const std::vector<SkmerInfo> &skmers,
    std::vector<uint64_t> &unfreq_minimizers, std::vector<uint16_t> &counts)
{
    auto view = [&]() {
        if constexpr (level == 1)
            return rshash::views::xor_minimiser_and_positions({.minimiser_size = m1, .window_size = k, .seed=seed1});
        if constexpr (level == 2)
            return rshash::views::xor_minimiser_and_positions({.minimiser_size = m2, .window_size = k, .seed=seed2});
        if constexpr (level == 3)
            return rshash::views::xor_minimiser_and_positions({.minimiser_size = m3, .window_size = k, .seed=seed3});
    }();

    std::cout << "computing minimizers and positions...\n";
    // in the order of the bitvector
    const Scramble scramble = level_scramble(level);
    std::vector<MinimizerT> minimizers;
    {
        // space for the expected number (random minimisers: 2 of w + 1 positions) and a bit more: growing the vector
        // would need up to three times the space for a moment. memory that is not used is not touched
        const uint64_t m = level == 1 ? m1 : level == 2 ? m2 : m3;
        uint64_t bases = 0;
        if constexpr (level == 1)
            for(const auto &sequence : sequences) bases += sequence.size();
        else
            for(const auto &skmer : skmers) bases += skmer.end - skmer.start;
        minimizers.reserve(bases * 2 / (k - m + 2) * 21 / 20 + 1024);
    }
    if constexpr (level == 1) {
        uint64_t length = 32;
        for(auto & sequence : sequences) {
            // (the view emits a minimiser for sequences without a k-mer)
            if(sequence.size() >= k)
                for(auto && minimizer : sequence | view)
                    minimizers.emplace_back(MinimizerT{scramble(minimizer.minimiser_value), length + minimizer.range_position});
            length += sequence.size();
        }
    }
    else {
        for (auto skmerinfo : skmers) {
            auto skmer = sequences[skmerinfo.seq_id] | std::views::drop(skmerinfo.start) | std::views::take(skmerinfo.end - skmerinfo.start);
            size_t sequence_position = endpoints.select(skmerinfo.seq_id+1);    
            for (auto && minimizer : skmer | view)
                minimizers.emplace_back(MinimizerT{scramble(minimizer.minimiser_value), sequence_position + skmerinfo.start + minimizer.range_position});
        }
    }

    std::cout << "sorting minimizers...\n";
    // std::sort(minimizers.begin(), minimizers.end(), [](auto const& a, auto const& b) { return a.minimizer_value < b.minimizer_value; });
    // if(MinimizerT().second <= UINT32_MAX)
    //     kx::radix_sort(minimizers.begin(), minimizers.end(), RadixTraitsMinimizer32());
    // else
        kx::radix_sort(minimizers.begin(), minimizers.end(), RadixTraitsMinimizer64());

    std::cout << "filtering frequent minimizers...\n";
    size_t no_minimizers, no_skmers;
    filter_freq_minimizers<level, MinimizerT>(minimizers, counts, no_minimizers, no_skmers);

    std::cout << "filling minimiser offsets...\n";
    bits::compact_vector::builder builder;
    builder.resize(no_skmers, std::bit_width(endpoints.size()));
    for(size_t i = 0; i < no_skmers; i++)
        builder.push_back(minimizers[i].second);
    
    uint64_t* data_ptr = reinterpret_cast<uint64_t*>(minimizers.data());
    for(size_t i = 0; i < no_minimizers; i++)
        data_ptr[i] = minimizers[i].first;
    auto* raw = reinterpret_cast<uint64_t*>(minimizers.data());
    std::vector<uint64_t> tmp(raw, raw + no_minimizers);
    unfreq_minimizers.swap(tmp);

    std::vector<MinimizerT>().swap(minimizers);

    if constexpr (level == 1)
        builder.build(offsets1);
    if constexpr (level == 2)  
        builder.build(offsets2);
    if constexpr (level == 3)
        builder.build(offsets3);

    return no_skmers;
}


inline std::vector<uint64_t> pack_dna4_to_uint64(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> &input)
{
    std::vector<uint64_t> packed;
    packed.push_back(UINT64_MAX); // padding

    uint64_t word = 0;
    size_t shift = 0;

    for (uint8_t r : input | std::views::join | seqan3::views::to_rank) {
        word |= uint64_t(r) << shift; // pack 2 bits per base
        shift += 2;

        if (shift == 64) {
            packed.push_back(word);
            word = 0;
            shift = 0;
        }
    }

    if (shift != 0)
        packed.push_back(word);

    // padding, access() of a window at the text end reads up to two words behind the text
    packed.push_back(UINT64_MAX);
    packed.push_back(UINT64_MAX);

    return packed;
}

template <typename Count>
static void mark_occurences(const size_t total_occs, const std::vector<Count> &occurences,
    bit_vector &s, sux::bits::SimpleSelect<sux::util::AllocType::MALLOC> &s_select)
{
    s = bit_vector(total_occs+1, 0);
    s[0] = 1;
    uint64_t j = 0;
    for(size_t i = 0; i < occurences.size(); i++) {
        j += occurences[i];
        s[j] = 1;
    }

    s_select = sux::bits::SimpleSelect(reinterpret_cast<uint64_t*>(s.data()), total_occs+1, 3);
}

template<int level>
void RSHash::mark_occurences(const size_t total_occs, const std::vector<uint16_t> &occurences)
{
    if constexpr (level == 1)
        ::mark_occurences(total_occs, occurences, s1, s1_select);
    if constexpr (level == 2)
        ::mark_occurences(total_occs, occurences, s2, s2_select);
    if constexpr (level == 3)
        ::mark_occurences(total_occs, occurences, s3, s3_select);
}


template<int level>
size_t RSHash::get_frequent_skmers(
    const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> &sequences,
    const std::vector<SkmerInfo> &skmers, std::vector<SkmerInfo> &skmers_out)
{
    auto skmerview = [&]() {
        if constexpr (level == 1)
            return rshash::views::xor_minimiser_and_skmer_positions({.minimiser_size = m1, .window_size = k, .seed = seed1});
        if constexpr (level == 2)
            return rshash::views::xor_minimiser_and_skmer_positions({.minimiser_size = m2, .window_size = k, .seed = seed2});
        if constexpr (level == 3)
            return rshash::views::xor_minimiser_and_skmer_positions({.minimiser_size = m3, .window_size = k, .seed = seed3});
    }();

    auto & r = [&]() -> auto& {
    if constexpr (level == 1) return r1;
    if constexpr (level == 2) return r2;
    if constexpr (level == 3) return r3;
    }();
    
    size_t freq_kmers = 0;
    if constexpr (level == 1)
    {
        for(size_t sequence_id = 0; sequence_id < sequences.size(); ++sequence_id) {
            auto const & sequence = sequences[sequence_id];
            if(sequence.size() < k)
                continue;
            size_t start_position = 0;
            bool cur_freq = true, freq = true;
            uint64_t minimiser_rank;

            for(auto && minimiser : sequence | skmerview) {
                freq = r1.contains(minimiser.minimiser_value, minimiser_rank);
                break;
            }
            for(auto && minimiser : sequence | skmerview) {
                cur_freq = r1.contains(minimiser.minimiser_value, minimiser_rank);
                if(freq && !cur_freq)
                    start_position = minimiser.range_position;
                if(!freq && cur_freq) {
                    skmers_out.emplace_back(SkmerInfo{sequence_id, start_position, minimiser.range_position-1+k});
                    freq_kmers += minimiser.range_position - start_position;
                }
                freq = cur_freq;
            }
            if(!cur_freq) {
                skmers_out.emplace_back(SkmerInfo{sequence_id, start_position, sequence.size()});
                freq_kmers += sequence.size() - start_position - k + 1;
            }
        }
    }
    else
    {
        for(auto skmer : skmers) {
            auto skmer_view = sequences[skmer.seq_id] | std::views::drop(skmer.start) | std::views::take(skmer.end - skmer.start);
            bool cur_freq = true, freq = true;
            size_t start = 0;
            uint64_t minimiser_rank;

            for(auto && minimiser : skmer_view | skmerview) {
                freq = r.contains(minimiser.minimiser_value, minimiser_rank);
                break;
            }
            for(auto && minimiser : skmer_view | skmerview) {
                cur_freq = r.contains(minimiser.minimiser_value, minimiser_rank);
                if(freq && !cur_freq)
                    start = minimiser.range_position;
                if(!freq && cur_freq) {
                    skmers_out.emplace_back(SkmerInfo{skmer.seq_id, skmer.start + start, skmer.start + minimiser.range_position-1+k});
                    freq_kmers += minimiser.range_position - start;
                }
                freq = cur_freq;
            }
            if(!cur_freq) {
                skmers_out.emplace_back(SkmerInfo{skmer.seq_id, skmer.start + start, skmer.end});
                freq_kmers += skmer.end - skmer.start - start - k + 1;
            }
        }
    }

    return freq_kmers;
}


// calls f(window, text position) for the shape windows (of shape.length bases) of one placement around the cores of the
// frequent super-k-mers: the window of the core at position c starts at c - shapes.overlap + dist, with dist =
// shape.w_dist_right for the forward and shape.w_rev_dist_right for the reverse placement (see stored_placement).
// only these windows are needed: a shape value contains the core of its placement, so the queries with the values of
// other windows have a core with an infrequent minimiser and are answered on the levels
template <typename F>
void RSHash::for_each_shape_window(F&& f, const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>& input,
    const std::vector<SkmerInfo> &freq_skmers, const Shape64 &shape, const unsigned dist)
{
    const int64_t shift = static_cast<int64_t>(dist) - static_cast<int64_t>(shapes.overlap);
    for (const auto& skmer_info : freq_skmers) {
        // the first window and the end of the last one within the sequence
        const int64_t length = input[skmer_info.seq_id].size();
        const int64_t s = std::max<int64_t>(static_cast<int64_t>(skmer_info.start) + shift, 0);
        const int64_t e = std::min<int64_t>(static_cast<int64_t>(skmer_info.end) - k + shift + shape.length, length);
        if(s + static_cast<int64_t>(shape.length) > e)
            continue;
        uint64_t pos = endpoints.select(skmer_info.seq_id + 1) + s;
        auto skmer = input[skmer_info.seq_id] | std::views::drop(s) | std::views::take(e - s);

        for (auto&& kmer : skmer | rshash::views::kmer_view({.window_size = shape.length}))
            f(kmer, pos++);
    }
}


// the forward and reverse values of a shape around the frequent cores with their text positions. the placement of an
// add function of type Skip is not processed
template <typename AddForward, typename AddReverse, typename Keep>
void RSHash::process_freq_kmers(AddForward&& addfwd, AddReverse&& addrev, Keep&& keep,
    const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>& input,
    const std::vector<SkmerInfo> &freq_skmers, const Shape64 &shape)
{
    // the k-mer/shape threshold is applied to the shape values of both strands: the forward structure stores the shape
    // of the window, the reverse structure (reversed shape) the shape of its reverse complement, which is found by
    // the queries with this shape value
    constexpr bool filter = !std::is_same_v<std::decay_t<Keep>, KeepAll>;
    if constexpr (!std::is_same_v<std::decay_t<AddForward>, Skip>)
        for_each_shape_window([&](const auto &kmer, const uint64_t pos) {
            const uint64_t shape_fwd = _pext_u64(kmer.value, shape.mask.lo) | (_pext_u64(kmer.value_hi, shape.mask.hi) << shape.lo_weight);
            if constexpr (filter) {
                if(!keep(shape_fwd))
                    return;
            }
            addfwd(shape_fwd, pos);
        }, input, freq_skmers, shape, shape.w_dist_right);
    if constexpr (!std::is_same_v<std::decay_t<AddReverse>, Skip>)
        for_each_shape_window([&](const auto &kmer, const uint64_t pos) {
            const uint64_t shape_rev = _pext_u64(kmer.value, shape.mask_rev.lo) | (_pext_u64(kmer.value_hi, shape.mask_rev.hi) << shape.rev_lo_weight);
            if constexpr (filter) {
                const uint64_t shape_of_rc = _pext_u64(kmer.value_rev, shape.mask.lo) | (_pext_u64(kmer.value_rev_hi, shape.mask.hi) << shape.lo_weight);
                if(!keep(shape_of_rc))
                    return;
            }
            addrev(shape_rev, pos);
        }, input, freq_skmers, shape, shape.w_rev_dist_right);
}


// symmetric shapes (see symmetric_placement): canonical values (minimum of the shape on the window and on its reverse
// complement) with their text positions. the two placements differ if the core is not in the middle of the shape (a
// shape with several longest runs), a window can then be added twice
template <typename Add, typename Keep>
void RSHash::process_canonical_shapes(Add&& add, Keep&& keep,
    const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>& input,
    const std::vector<SkmerInfo> &freq_skmers, const Shape64 &shape)
{
    constexpr bool filter = !std::is_same_v<std::decay_t<Keep>, KeepAll>;
    for(const bool reverse : {false, true}) {
        if(reverse && shape.w_rev_dist_right == shape.w_dist_right)
            break;
        for_each_shape_window([&](const auto &kmer, const uint64_t pos) {
            const uint64_t shape_fwd = _pext_u64(kmer.value, shape.mask.lo) | (_pext_u64(kmer.value_hi, shape.mask.hi) << shape.lo_weight);
            const uint64_t shape_of_rc = _pext_u64(kmer.value_rev, shape.mask.lo) | (_pext_u64(kmer.value_rev_hi, shape.mask.hi) << shape.lo_weight);
            if constexpr (filter) {
                if(!keep(reverse ? shape_of_rc : shape_fwd))
                    return;
            }
            add(std::min(shape_fwd, shape_of_rc), pos);
        }, input, freq_skmers, shape, reverse ? shape.w_rev_dist_right : shape.w_dist_right);
    }
}


// canonical k-mers (minimum of the k-mer and its reverse complement) with their text positions, k <= 32
template <typename Add, typename Keep>
void RSHash::process_canonical_kmers(Add&& add, Keep&& keep,
    const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>& input,
    const std::vector<SkmerInfo> &freq_skmers)
{
    constexpr bool filter = !std::is_same_v<std::decay_t<Keep>, KeepAll>;
    for (const auto& skmer_info : freq_skmers) {
        uint64_t pos = endpoints.select(skmer_info.seq_id + 1) + skmer_info.start;
        auto skmer = input[skmer_info.seq_id] | std::views::drop(skmer_info.start) | std::views::take(skmer_info.end - skmer_info.start);

        for (auto&& kmer : skmer | rshash::views::kmer_view({.window_size = window_size})) {
            const uint64_t canonical_kmer = std::min<uint64_t>(kmer.value, kmer.value_rev);
            if constexpr (filter) {
                if(!keep(canonical_kmer)) {
                    ++pos;
                    continue;
                }
            }
            add(canonical_kmer, pos);
            ++pos;
        }
    }
}


// keys have to be sorted
static inline ScrambledSet build_ef(const std::vector<uint64_t> &keys, const Scramble f = {})
{
    // shape values can use all 64 bits, so the universe is bounded by the largest key
    // todo: a key of UINT64_MAX (e.g. poly-T for weight 32) cannot be represented
    const uint64_t universe = keys.empty() ? 1 : std::max(keys.back(), keys.back() + 1);
    return ScrambledSet(keys, universe, f);
}


// fills the select bitvector and offsets of structure idx from pairs with keys scrambled by f and sorted by sort_unique and returns its rank structure
ScrambledSet RSHash::build_level(const size_t idx, const std::vector<KeyValue>& pairs, const Scramble f)
{
    std::vector<uint64_t> keys;
    std::vector<uint64_t> occurrences; // k-mers in repeats can occur more than 2^16 times
    bits::compact_vector::builder builder;
    builder.resize(pairs.size(), std::bit_width(endpoints.size()));

    for (size_t i = 0; i < pairs.size(); i++) {
        if (i == 0 || pairs[i].key != pairs[i-1].key) {
            keys.push_back(pairs[i].key);
            occurrences.push_back(0);
        }
        occurrences.back()++;
        builder.push_back(pairs[i].value);
    }

    ::mark_occurences(pairs.size(), occurrences, si[idx], si_select[idx]);
    builder.build(offsetsi[idx]);

    return build_ef(keys, f);
}


// runs f(begin, end) for parts of [0, n), in parallel
template <typename F>
static void for_each_chunk(const size_t n, const bool parallel, F &&f)
{
    const size_t no_threads = parallel ? std::clamp<size_t>(std::thread::hardware_concurrency(), 1, 16) : 1;
    std::vector<std::jthread> workers;
    for(size_t t = 1; t < no_threads; t++)
        workers.emplace_back([&f, n, t, no_threads]() { f(n * t / no_threads, n * (t + 1) / no_threads); });
    f(0, n / no_threads);
}


// the forward or reverse placement of shape i at the core at text position core_pos: its start and the text from there.
// returns whether it is stored, i.e. lies within one sequence and is below the k-mer/shape threshold
bool RSHash::stored_placement(const uint64_t core_pos, const int i, const bool reverse, const Counts &counts,
    uint64_t &start, mask128_t &bases)
{
    const Shape64 &shape = ll_shapes[i];
    uint64_t sequence_begin, sequence_end;
    check_overlap(core_pos, sequence_begin, sequence_end, 1);
    start = core_pos - shapes.overlap + (reverse ? shape.w_rev_dist_right : shape.w_dist_right);
    if(start < sequence_begin || start + shape.length > sequence_end)
        return false;
    bases = access(start);
    if(threshold == 0)
        return true;

    // the value of the shape in the queries that are found here, see process_freq_kmers
    const uint64_t value = pext128(reverse ? crc128(bases, shape.length) : bases, shape.mask);
    const auto it = counts[i].find(value);
    return it == counts[i].end() || it->second < threshold;
}


// fills core_map with the cores of the frequent super-k-mers, returns the positions of the cores that are only marked
// there and whose shapes have to be stored in the tables (see CoreMap). lookup_only (index without locate): a list holds
// the distinct flanks of the stored positions of its core with the union of their test bits and no entries, and a core
// is in the tables if it has more than core_limit distinct flanks
std::vector<uint64_t> RSHash::build_core_map(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>& input,
    const std::vector<SkmerInfo> &freq_skmers, const Counts &counts, const EntryEncoder &encoder, const bool lookup_only)
{
    std::vector<KeyValue> cores;
    size_t no_core_positions = 0;
    for(const auto &skmer_info : freq_skmers)
        no_core_positions += skmer_info.end - skmer_info.start - k + 1;
    cores.reserve(no_core_positions);
    for(const auto &skmer_info : freq_skmers) {
        uint64_t pos = endpoints.select(skmer_info.seq_id + 1) + skmer_info.start;
        auto skmer = input[skmer_info.seq_id] | std::views::drop(skmer_info.start) | std::views::take(skmer_info.end - skmer_info.start);
        for(auto &&core : skmer | rshash::views::kmer_view({.window_size = k}))
            cores.push_back({std::min<uint64_t>(core.value, core.value_rev), pos++});
    }
    // in the order of the bitvector
    const Scramble scramble = core_bitvector_index ? core_scramble() : Scramble();
    for(auto &core : cores)
        core.key = scramble(core.key);
    sort_unique(cores);

    // the flanks and the bits of the tests of every position, and its entry
    struct Flanks { uint64_t left, right, entry; };
    std::vector<Flanks> flanks(cores.size());
    for_each_chunk(cores.size(), parallel_last_level, [&](const size_t begin, const size_t end) {
        for(size_t j = begin; j < end; j++) {
            const uint64_t pos = cores[j].value;
            mask128_t window = access(pos - shapes.overlap);
            const int orientation = pext128(window, core_map.core_mask) != scramble.undo(cores[j].key);
            if(orientation)
                window = crc128(window, window_size);

            bool stored[2 * CoreMap::max_tests];
            uint64_t start;
            mask128_t bases;
            for(int i = 0; i < number_shapes; i++)
                for(const bool reverse : {false, true})
                    stored[2*i + reverse] = stored_placement(pos, i, reverse, counts, start, bases);

            Flanks f{pext128(window, core_map.left_mask), pext128(window, core_map.right_mask), encoder(pos, orientation == 0)};
            for(int o = 0; o < 2; o++) {
                for(int t = 0; t < core_map.no_tests[o]; t++) {
                    const CoreMap::Test &test = core_map.tests[o][t];
                    // queries with the orientation of the text window find the forward placement, the others the reverse
                    const bool reverse = orientation != o;
                    if((reverse ? test.reverse : test.forward) && stored[2*test.shape + reverse])
                        (o ? f.right : f.left) |= core_map.test_bit(o, t);
                }
            }
            flanks[j] = f;
        }
    });
    auto is_stored = [&](const size_t j) {
        return (flanks[j].left >> core_map.left_width) != 0 || (flanks[j].right >> core_map.right_width) != 0;
    };

    // calls f(core, begin, end, number of stored positions, in the tables) for every core with stored positions
    auto for_each_core = [&](auto &&f) {
        for(size_t begin = 0, end = 0; begin < cores.size(); begin = end) {
            const uint64_t core = scramble.undo(cores[begin].key);
            size_t stored = 0;
            for(end = begin; end < cores.size() && cores[end].key == cores[begin].key; end++)
                stored += is_stored(end);
            if(stored > 0)
                f(core, begin, end, stored, stored > core_limit || core == crc(core, k));
        }
    };
    if(lookup_only) {
        // a query only asks whether a placement matches: the positions with the same flank bases are merged (the
        // test bits are or-ed: a test of the merged entry holds if it holds at one of the positions)
        const uint64_t left_bases = (uint64_t{1} << core_map.left_width) - 1, right_bases = (uint64_t{1} << core_map.right_width) - 1;
        auto bases = [&](const std::pair<uint64_t, uint64_t> &f) { return std::pair{f.first & left_bases, f.second & right_bases}; };
        std::vector<std::pair<uint64_t, uint64_t>> list, merged;
        std::vector<uint64_t> list_cores, list_starts;
        std::vector<uint64_t> table_positions;
        size_t no_cores = 0, no_table_cores = 0, no_list_positions = 0;
        for(size_t begin = 0, end = 0; begin < cores.size(); begin = end) {
            const uint64_t core = scramble.undo(cores[begin].key);
            list.clear();
            for(end = begin; end < cores.size() && cores[end].key == cores[begin].key; end++)
                if(is_stored(end))
                    list.emplace_back(flanks[end].left, flanks[end].right);
            if(list.empty())
                continue;
            std::ranges::sort(list, [&](const auto &a, const auto &b) { return bases(a) < bases(b); });
            const size_t start = merged.size();
            for(const auto &f : list) {
                if(merged.size() > start && bases(merged.back()) == bases(f)) {
                    merged.back().first |= f.first;
                    merged.back().second |= f.second;
                }
                else
                    merged.push_back(f);
            }
            no_cores++;
            if(merged.size() - start > core_limit || core == crc(core, k)) {
                merged.resize(start);
                no_table_cores++;
                for(size_t j = begin; j < end; j++)
                    if(is_stored(j))
                        table_positions.push_back(cores[j].value);
                if(core_bitvector_index)
                    core_map.table_cores.insert(core);
                else
                    core_map.index.emplace(core, CoreMap::Entry{.offset = static_cast<uint32_t>(start), .size = 0});
                continue;
            }
            no_list_positions += list.size();
            if(core_bitvector_index) {
                list_cores.push_back(scramble(core));
                list_starts.push_back(start);
            }
            else
                core_map.index.emplace(core, CoreMap::Entry{.offset = static_cast<uint32_t>(start), .size = static_cast<uint32_t>(merged.size() - start)});
        }
        bits::compact_vector::builder left(merged.size(), core_map.left_width + core_map.no_tests[0]);
        bits::compact_vector::builder right(merged.size(), core_map.right_width + core_map.no_tests[1]);
        for(const auto &[l, r] : merged) {
            left.push_back(l);
            right.push_back(r);
        }
        if(core_bitvector_index) {
            list_starts.push_back(merged.size());
            core_map.build_bitvector_index(std::move(list_cores), list_starts, scramble);
        }
        left.build(core_map.left);
        right.build(core_map.right);
        bits::compact_vector::builder positions(0, 1);
        positions.build(core_map.positions);
        std::cout << "cores: " << no_cores << ", " << merged.size() << " distinct flanks of " << no_list_positions << " positions in lists, "
                  << no_table_cores << " cores with " << table_positions.size() << " positions in tables (lookup only)\n";
        return table_positions;
    }
    size_t no_cores = 0, no_positions = 0, no_table_cores = 0;
    for_each_core([&](uint64_t, size_t, size_t, const size_t stored, const bool in_tables) {
        no_cores++;
        no_table_cores += in_tables;
        no_positions += in_tables ? 0 : stored;
    });

    std::vector<uint64_t> table_positions;
    // the bitvector index: the cores with lists and the starts of their lists
    std::vector<uint64_t> list_cores, list_starts;
    if(!core_bitvector_index) {
        if(no_positions > UINT32_MAX)
            throw std::runtime_error("more than 2^32 positions in the core lists need the bitvector index (no --core-hash-index)");
        core_map.index.reserve(no_cores);
    }
    bits::compact_vector::builder left(no_positions, core_map.left_width + core_map.no_tests[0]);
    bits::compact_vector::builder right(no_positions, core_map.right_width + core_map.no_tests[1]);
    bits::compact_vector::builder positions(no_positions, encoder.width);
    uint64_t offset = 0;
    for_each_core([&](const uint64_t core, const size_t begin, const size_t end, const size_t stored, const bool in_tables) {
        if(!core_bitvector_index)
            core_map.index.emplace(core, CoreMap::Entry{.offset = static_cast<uint32_t>(offset), .size = in_tables ? 0 : static_cast<uint32_t>(stored)});
        else if(in_tables)
            core_map.table_cores.insert(core);
        else {
            list_cores.push_back(scramble(core));
            list_starts.push_back(offset);
        }
        for(size_t j = begin; j < end; j++) {
            if(!is_stored(j))
                continue;
            if(in_tables) {
                table_positions.push_back(cores[j].value);
                continue;
            }
            left.push_back(flanks[j].left);
            right.push_back(flanks[j].right);
            positions.push_back(flanks[j].entry);
            offset++;
        }
    });
    if(core_bitvector_index) {
        list_starts.push_back(offset);
        core_map.build_bitvector_index(std::move(list_cores), list_starts, scramble);
    }
    left.build(core_map.left);
    right.build(core_map.right);
    positions.build(core_map.positions);
    std::cout << "cores: " << no_cores << ", " << no_positions << " positions in lists, " << no_table_cores << " cores with "
              << table_positions.size() << " positions in tables\n";

    return table_positions;
}


// the sorted (value, position) pairs of a hash table of shape i for the cores at the given positions: the forward or
// reverse values, or the canonical values of a symmetric shape (see process_freq_kmers and process_canonical_shapes)
std::vector<KeyValue> RSHash::core_shapes(const std::vector<uint64_t> &core_positions, const int i, const bool reverse,
    const bool canonical, const Counts &counts, const Scramble f)
{
    const Shape64 &shape = ll_shapes[i];
    std::vector<KeyValue> pairs;
    // (at most; memory that is not used is not touched)
    pairs.reserve(core_positions.size() * (canonical && shape.w_rev_dist_right != shape.w_dist_right ? 2 : 1));
    uint64_t start;
    mask128_t bases;
    for(const uint64_t pos : core_positions) {
        if(!canonical) {
            if(stored_placement(pos, i, reverse, counts, start, bases))
                pairs.push_back({pext128(bases, reverse ? shape.mask_rev : shape.mask), start});
            continue;
        }
        // the placements differ if the core is not in the middle of the shape (a shape with several longest runs)
        for(const bool rev : {false, true})
            if(stored_placement(pos, i, rev, counts, start, bases))
                pairs.push_back({std::min(pext128(bases, shape.mask), pext128(crc128(bases, shape.length), shape.mask)), start});
    }
    for(auto &p : pairs)
        p.key = f(p.key);
    sort_unique(pairs);

    return pairs;
}


void RSHash::last_level(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>& input,
    const std::vector<SkmerInfo> &freq_skmers)
{
    // without a last level (--no-last-level) only the core lists are kept if there are any (locate with shapes and hash
    // tables, see core_lists): the shapes of the cores in the tables are dropped
    const bool lists_only = !store_last_level;
    if(lists_only && !(use_ht && core_limit > 0 && number_shapes > 0 && !custom_ll_shapes))
        return;

    // shapes: a forward and a reverse structure per shape (with hash tables one canonical structure per symmetric
    // shape, see number_symmetric), k-mers: one structure of the canonical k-mers
    // the last level shapes (ll_shapes: the shapes or the hash table shapes, none for k-mers)
    const int no_ll_shapes = ll_shapes.size();
    const int no_shapes = std::max(no_ll_shapes, 1);

    // calls add/add_rc for the (forward/reverse) values of shape i (the canonical k-mers) that keep accepts
    auto process_filtered = [&](const int i, auto &&add, auto &&add_rc, auto &&keep) {
        if(no_ll_shapes > 0)
            process_freq_kmers(add, add_rc, keep, input, freq_skmers, ll_shapes[i]);
        else
            process_canonical_kmers(add, keep, input, freq_skmers);
    };

    // k-mer/shape threshold: the frequencies (number of text positions of the canonical k-mer, of the shape value on
    // both strands) of the k-mers/shapes on the last level, counted up to threshold. all occurrences of a k-mer/shape
    // with frequent minimisers on all levels are on the last level, so these are their exact frequencies
    Counts counts(threshold > 0 ? no_shapes : 0);
    if(threshold > 0) {
        std::cout << "count last level k-mers/shapes...\n";
        auto skip = [](uint64_t, uint64_t) {};
        auto count_shape = [&](const int i) {
            auto &count = counts[i];
            process_filtered(i, skip, skip, [&](const uint64_t value) {
                uint16_t &c = count[value];
                c += (c < threshold);
                return false;
            });
        };
        if(parallel_last_level) {
            std::vector<std::jthread> workers;
            for(int i = 1; i < no_shapes; i++)
                workers.emplace_back([&count_shape, i]() { count_shape(i); });
            count_shape(0);
        }
        else
            for(int i = 0; i < no_shapes; i++)
                count_shape(i);

        for(int i = 0; i < no_shapes; i++) {
            size_t frequent = 0;
            for(const auto &[value, c] : counts[i])
                frequent += (c >= threshold);
            std::cout << (no_ll_shapes > 0 ? "shape " + std::to_string(shape_order[i]) + ": " : "") << frequent << " of " << counts[i].size()
                      << " distinct last level k-mers/shapes with frequency >= " << threshold << " are not stored\n";
        }
    }

    // calls f(keep) with the keep predicate of shape i (the k-mers)
    auto with_keep = [&](const int i, auto &&f) {
        if(threshold > 0) {
            const auto &count = counts[i];
            f([&count, t = threshold](const uint64_t value) {
                const auto it = count.find(value);
                return it == count.end() || it->second < t;
            });
        }
        else
            f(KeepAll{});
    };
    auto process = [&](const int i, auto &&add, auto &&add_rc) {
        with_keep(i, [&](auto &&keep) { process_filtered(i, add, add_rc, keep); });
    };

    // the shape (0 for k-mers) of structure j and which of its values the structure holds: first the canonical
    // structures (the k-mers or the symmetric shapes), then the forward and reverse structure of each other shape
    enum class Kind { forward, reverse, canonical };
    std::vector<std::pair<int, Kind>> structures;
    if(no_ll_shapes == 0)
        structures.emplace_back(0, Kind::canonical);
    for(int i = 0; i < number_symmetric; i++)
        structures.emplace_back(i, Kind::canonical);
    for(int i = number_symmetric; i < no_ll_shapes; i++) {
        structures.emplace_back(i, Kind::forward);
        structures.emplace_back(i, Kind::reverse);
    }
    const size_t no_structures = structures.size();
    const size_t no_canonical = (no_ll_shapes == 0) ? 1 : number_symmetric;

    // calls add(key, position) for the values of structure j: the forward or reverse values of a shape,
    // the canonical values of a symmetric shape or the canonical k-mers
    auto process_structure = [&](const size_t j, auto &&add) {
        const int i = structures[j].first;
        const Kind kind = structures[j].second;
        const Skip skip;
        if(kind == Kind::forward)
            process(i, add, skip);
        else if(kind == Kind::reverse)
            process(i, skip, add);
        else if(no_ll_shapes == 0)
            process(i, add, skip);
        else
            with_keep(i, [&](auto &&keep) { process_canonical_shapes(add, keep, input, freq_skmers, ll_shapes[i]); });
    };

    // with locate: the (key, position) pairs of structure j are collected and sorted instead of hashed one by one
    // (bitvectors: with scrambled keys)
    auto collect_sorted = [&](const size_t j, const Scramble f = {}) {
        std::vector<KeyValue> pairs;
        if(no_ll_shapes == 0) {
            size_t n = 0;
            for(const auto &skmer : freq_skmers)
                n += skmer.end - skmer.start - window_size + 1;
            pairs.reserve(n);
        }
        process_structure(j, [&](uint64_t key, uint64_t pos) { pairs.push_back({f(key), pos}); });
        sort_unique(pairs);
        return pairs;
    };

    // runs task(j) for all structures, a few at a time if parallel_last_level
    auto for_each_structure = [&](auto &&task) {
        if(!parallel_last_level) {
            for(size_t j = 0; j < no_structures; j++)
                task(j);
            return;
        }
        // not all at once: each one sorts 16 bytes per position, for all of them this was the peak memory of the build
        constexpr size_t max_workers = 3;
        const size_t no_workers = std::min(no_structures, max_workers);
        std::atomic<size_t> next = 0;
        auto work = [&]() { for(size_t j; (j = next++) < no_structures;) task(j); };
        std::vector<std::jthread> workers;
        for(size_t t = 1; t < no_workers; t++)
            workers.emplace_back(work);
        work();
    };

    if(use_ht) {
        if(loc) {
            std::vector<FlatMap> maps(no_structures);
            std::vector<uint64_t> starts{32}; // after the padding
            for(const auto &record : input)
                starts.push_back(starts.back() + record.size());
            const EntryEncoder encoder(std::move(starts));
            position_bits = encoder.position_bits;
            std::cout << "last level entries: " << encoder.width << " bits\n";

            // the entries of structure j. canonical values: the orientation is whether the value is the one in the text
            auto encode = [&](const size_t j, const Scramble f = {}) {
                return [&, f, i = structures[j].first, kind = structures[j].second](const KeyValue &p) {
                    bool forward = kind == Kind::forward;
                    if(kind == Kind::canonical)
                        forward = pext128(access(p.value), no_ll_shapes > 0 ? ll_shapes[i].mask : compute_mask128(2 * window_size)) == f.undo(p.key);
                    return encoder(p.value, forward);
                };
            };

            core_lists = core_limit > 0 && number_shapes > 0 && !custom_ll_shapes && core_map.initialise(shapes);
            if(lists_only && !core_lists)
                return;
            if(lists_only) {
                build_core_map(input, freq_skmers, counts, encoder);
                bitvector_tables = false;
                return;
            }
            if(core_lists) {
                const std::vector<uint64_t> core_positions = build_core_map(input, freq_skmers, counts, encoder);
                bitvector_tables = core_bitvectors;
                if(!core_bitvectors)
                    for_each_structure([&](const size_t j) {
                        const auto [i, kind] = structures[j];
                        maps[j] = FlatMap::from_sorted(core_shapes(core_positions, i, kind == Kind::reverse, kind == Kind::canonical, counts),
                            encoder.width, encode(j));
                    });
                canonical_bitvectors.resize(bitvector_tables ? no_canonical : 0);
                bitvectors.resize(bitvector_tables ? no_structures - no_canonical : 0);
                for_each_structure([&](const size_t j) {
                    if(!bitvector_tables)
                        return;
                    const auto [i, kind] = structures[j];
                    const Scramble f = shape_scramble(i);
                    (j < no_canonical ? canonical_bitvectors[j] : bitvectors[j - no_canonical]) =
                        BitvectorMap::from_sorted(core_shapes(core_positions, i, kind == Kind::reverse, kind == Kind::canonical, counts, f),
                            encoder.width, encode(j, f), f);
                });
            }
            else
                for_each_structure([&](const size_t j) { maps[j] = FlatMap::from_sorted(collect_sorted(j), encoder.width, encode(j)); });
            for(size_t j = 0; j < no_structures && !bitvector_tables; j++)
                (j < no_canonical ? canonical_maps : hashmaps).push_back(std::move(maps[j]));
        }
        else {
            std::vector<gtl::flat_hash_set<uint64_t>> sets(no_structures);
            // lookup only: the cores in lists without entries (see build_core_map), the shapes of the other cores in the sets
            core_lists = core_limit > 0 && number_shapes > 0 && !custom_ll_shapes && core_map.initialise(shapes);
            if(lists_only && !core_lists)
                return;
            if(core_lists) {
                std::vector<uint64_t> starts{32}; // after the padding
                for(const auto &record : input)
                    starts.push_back(starts.back() + record.size());
                const std::vector<uint64_t> core_positions = build_core_map(input, freq_skmers, counts, EntryEncoder(std::move(starts)), true);
                if(lists_only)
                    return;
                for_each_structure([&](const size_t j) {
                    const auto [i, kind] = structures[j];
                    for(const KeyValue &p : core_shapes(core_positions, i, kind == Kind::reverse, kind == Kind::canonical, counts))
                        sets[j].insert(p.key);
                });
            }
            else
                for_each_structure([&](const size_t j) {
                    process_structure(j, [&set = sets[j]](uint64_t key, uint64_t) { set.insert(key); });
                });
            for(size_t j = 0; j < no_structures; j++)
                (j < no_canonical ? canonical_sets : hashsets).push_back(std::move(sets[j]));
        }
    }
    else {
        ri.reserve(no_structures);
        if(loc) {
            // sized up front, the select structures point into si; each structure fills its own index
            si.resize(no_structures);
            si_select.resize(no_structures);
            offsetsi.resize(no_structures);

            std::vector<std::optional<ScrambledSet>> efs(no_structures);
            for_each_structure([&](const size_t j) { 
                const Scramble f = shape_scramble(structures[j].first);
                efs[j] = build_level(j, collect_sorted(j, f), f);
            });
            for(auto &ef : efs)
                ri.push_back(std::move(*ef));
        }
        else {
            for(int i = 0; i < no_shapes; i++) {
                gtl::flat_hash_set<uint64_t> set, set_rc;
                process(i, [&](uint64_t key, uint64_t) {set.insert(key);},
                           [&](uint64_t key, uint64_t) {set_rc.insert(key);});

                for(auto *s : {&set, &set_rc}) {
                    if(s == &set_rc && no_ll_shapes == 0)
                        break;
                    std::vector<uint64_t> keys(s->begin(), s->end());
                    s->clear();
                    const Scramble f = shape_scramble(i);
                    for(auto &key : keys)
                        key = f(key);
                    std::ranges::sort(keys);
                    ri.push_back(build_ef(keys, f));
                }
            }
        }
    }
}


void print_freq_skmers(
    const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> & input,
    const std::vector<SkmerInfo> & freq_skmers)
{
    std::cout << "frequent skmers: " << freq_skmers.size() << "\n\n";
    seqan3::sequence_file_output fout{"../frequent_skmers.fasta"};
    for (size_t i = 0; i < freq_skmers.size(); ++i) {
        auto const & skmer_info = freq_skmers[i];
        // std::cout << ">skmer_" << i << " seq=" << skmer_info.seq_id << " start=" << skmer_info.start << " end=" << skmer_info.end << '\n';
        auto skmer = input[skmer_info.seq_id] | std::views::drop(skmer_info.start) | std::views::take(skmer_info.end - skmer_info.start);
        // for (char c : skmer | seqan3::views::to_char)
        //     std::cout << c;
        // std::cout << '\n';
        std::string id = "seq=" + std::to_string(skmer_info.seq_id) + " start=" + std::to_string(skmer_info.start) + " end=" + std::to_string(skmer_info.end);
        fout.emplace_back(skmer, id);
    }
}


void RSHash::build(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>& input)
{
    // with a threshold, the minimiser occurrences bound the k-mer/shape frequencies only for odd minimiser lengths
    // (see filter_freq_minimizers)
    if(threshold > 0) {
        const uint64_t ms[] = {m1, m2, m3};
        for(uint64_t i = 0; i < level; i++)
            if(ms[i] % 2 == 0)
                throw std::invalid_argument("the k-mer/shape threshold needs minimisers of odd length (m" + std::to_string(i + 1) + " = " + std::to_string(ms[i]) + ")");
    }
    no_text_kmers = mark_sequences(input, k, endpoints);
    const size_t text_length = endpoints.size();
    const size_t log_text_length = std::bit_width(text_length);

    std::vector<uint64_t> minimizers1;
    std::vector<uint16_t> minimizers1_occurences;
    std::vector<SkmerInfo> freq_skmers;
    uint64_t no_skmers1;
    if(log_text_length <= 32)
        no_skmers1 = get_minimizers<1, MinimizerInfo32>(input, freq_skmers, minimizers1, minimizers1_occurences);
    else
        no_skmers1 = get_minimizers<1, MinimizerInfo64>(input, freq_skmers, minimizers1, minimizers1_occurences);

    std::cout << "build R_1...\n";
    const uint64_t M1 = 1ULL << (m1+m1);
    // no minimiser on this level (e.g. a threshold <= the minimiser occurrences): an empty structure as for an unused
    // level, the upper bits of an empty Elias-Fano would take M1 bits
    r1 = ScrambledSet(minimizers1, minimizers1.empty() ? 1 : M1, level_scramble(1));
    std::vector<uint64_t>().swap(minimizers1);

    std::cout << "mark skmers1...\n";
    mark_occurences<1>(no_skmers1, minimizers1_occurences);
    std::vector<uint16_t>().swap(minimizers1_occurences);

    std::cout << "get frequent skmers...\n";
    size_t freq_kmers;
    freq_kmers = get_frequent_skmers<1>(input, freq_skmers, freq_skmers);

    if(level > 1)
    {
        std::cout << "count minimizers2...\n";
        std::vector<uint64_t> minimizers2;
        std::vector<uint16_t> minimizers2_occurences;
        uint64_t no_skmers2;
        if(log_text_length <= 32)
            no_skmers2 = get_minimizers<2, MinimizerInfo32>(input, freq_skmers, minimizers2, minimizers2_occurences);
        else
            no_skmers2 = get_minimizers<2, MinimizerInfo64>(input, freq_skmers, minimizers2, minimizers2_occurences);

        std::cout << "build R_2...\n";
        const uint64_t M2 = 1ULL << (m2+m2);
        r2 = ScrambledSet(minimizers2, minimizers2.empty() ? 1 : M2, level_scramble(2));
        std::vector<uint64_t>().swap(minimizers2);

        std::cout << "mark skmers2...\n";
        mark_occurences<2>(no_skmers2, minimizers2_occurences);
        std::vector<uint16_t>().swap(minimizers2_occurences);

        std::cout << "get frequent skmers...\n";
        std::vector<SkmerInfo> freq_skmers2;
        freq_kmers = get_frequent_skmers<2>(input, freq_skmers, freq_skmers2);
        freq_skmers = std::move(freq_skmers2);
    }

    if(level > 2)
    {
        std::cout << "count minimizers3...\n";
        std::vector<uint64_t> minimizers3;
        std::vector<uint16_t> minimizers3_occurences;
        uint64_t no_skmers3;
        if(log_text_length <= 32)
            no_skmers3 = get_minimizers<3, MinimizerInfo32>(input, freq_skmers, minimizers3, minimizers3_occurences);
        else
            no_skmers3 = get_minimizers<3, MinimizerInfo64>(input, freq_skmers, minimizers3, minimizers3_occurences);

        std::cout << "build R_3...\n";
        const uint64_t M3 = 1ULL << (m3+m3);
        r3 = ScrambledSet(minimizers3, minimizers3.empty() ? 1 : M3, level_scramble(3));
        std::vector<uint64_t>().swap(minimizers3);

        std::cout << "mark skmers3...\n";
        mark_occurences<3>(no_skmers3, minimizers3_occurences);
        std::vector<uint16_t>().swap(minimizers3_occurences);

        std::cout << "get frequent skmers...\n";
        std::vector<SkmerInfo> freq_skmers3;
        freq_kmers = get_frequent_skmers<3>(input, freq_skmers, freq_skmers3);
        freq_skmers = std::move(freq_skmers3);
    }

    // print_freq_skmers(input, freq_skmers);

    // the last level reads the bases around the cores from the text (build_core_map)
    std::cout << "copy text...\n";
    text = pack_dna4_to_uint64(input);

    std::cout << (store_last_level ? "build last level...\n" : "no last level, dropped...\n") << freq_kmers << " frequent kmers\n";
    last_level(input, freq_skmers);

    if(loc || store_last_level) {
        // the minimisers of all kernels of the last level (with -t also of those without a stored k-mer/shape)
        constexpr size_t part_size = 1 << 12;
        build_last_level_filter(freq_skmers.size() / part_size + 1, [&](const size_t part, const std::function<void(uint64_t)> &add) {
            for(size_t i = part * part_size; i < std::min((part + 1) * part_size, freq_skmers.size()); i++) {
                const auto &skmer = freq_skmers[i];
                for(auto &&kernel : input[skmer.seq_id] | std::views::drop(skmer.start) | std::views::take(skmer.end - skmer.start)
                                    | rshash::views::kmer_view({.window_size = k}))
                    add(kernel.value);
            }
        });
    }

    print_info();
}
