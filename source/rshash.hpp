#include <functional>
#include <numeric>
#include <seqan3/alphabet/nucleotide/dna4.hpp>
#include <seqan3/alphabet/container/bitpacked_sequence.hpp>
#include <seqan3/io/sequence_file/all.hpp>
#include <sux/bits/SimpleSelect.hpp>
#include <gtl/phmap.hpp>
#include "compact_vector.hpp"
#include "EliasFano.hpp"
#include "minimiser_views.hpp"
#include "kmer_view.hpp"
#include "shape.hpp"
#include "flat_map.hpp"
#include "core_map.hpp"
#include "scramble.hpp"
#include "bitvector_map.hpp"

using namespace seqan3::literals;
using namespace seqan3::contrib::sdsl;


const uint64_t seed1 = 1;
const uint64_t seed2 = 0x29'6D'BD'33'32'56'8C'64;
const uint64_t seed3 = 0xE5'9A'38'5F'03'76'C9'F6;


struct SkmerInfo {
    size_t seq_id;
    size_t start;
    size_t end;
};

struct Range {
    uint32_t offset;
    uint32_t length;
};

// 12 bytes, a std::pair would be padded to 16
#pragma pack(push, 4)
struct MinimizerInfo32 {
    uint64_t first;
    uint32_t second;
    MinimizerInfo32() = default;
    MinimizerInfo32(const uint64_t minimizer, const uint64_t position) : first(minimizer), second(static_cast<uint32_t>(position)) {}
};
#pragma pack(pop)
static_assert(sizeof(MinimizerInfo32) == 12);
typedef std::pair<uint64_t, uint64_t> MinimizerInfo64;

struct RadixTraitsMinimizer32 {
    static const int nBytes = 12;
    int kth_byte(const MinimizerInfo32 &x, int k) {
    	if (k >= 8) return x.first >> ((k - 8) * 8) & 0xFF;
    	return x.second >> (k * 8) & 0xFF;
    }
    bool compare(const MinimizerInfo32 &x, const MinimizerInfo32 &y) {
    	return x.first < y.first;
    }
};

struct RadixTraitsMinimizer64 {
    static const int nBytes = 16;
    template <typename MinimizerT>
    int kth_byte(const MinimizerT &x, int k) {
    	if (k >= 8) return x.first >> ((k - 8) * 8) & 0xFF;
    	return x.second >> (k * 8) & 0xFF;
    }
    template <typename MinimizerT>
    bool compare(const MinimizerT &x, const MinimizerT &y) {
    	return x.first < y.first;
    }
};



#ifndef RSHASH_HPP
#define RSHASH_HPP


// a symmetric shape (value == reverse_shape(value)) whose forward and reverse placement cover the same bases of the
// aligned window (i.e. its longest run is the kernel): the forward placement starts w_dist_right bases from the window
// start, the reverse one ends w_rev_dist_right bases before the window end. its reverse value is then the reverse
// complement of its forward value, and its forward and reverse structure would hold the same keys, so one structure of
// the canonical values (minimum of both) is enough, which only the forward placement is looked up in
static inline bool symmetric_placement(const Shapes64 &shapes, const Shape64 &shape)
{
    return shape.value == reverse_shape(shape.value)
        && shape.w_dist_right + shape.length + shape.w_rev_dist_right == shapes.length;
}


class RSHash
{
private:
    Shapes64 shapes;
    int number_shapes;
    // query padding and the placements per window used at the query ends (shapes only, set in initialise_lookupfn)
    ShapeBorders borders;
    size_t overlap;
    uint64_t k, window_size;
    uint64_t level, m1, m_thres1, m2, m_thres2, m3, m_thres3;
    // k-mer/shape frequency threshold: only k-mers/shapes occurring less often in the text are stored (0: all)
    uint64_t threshold = 0;
    uint64_t span1, span2, span3;
    mask128_t windowmask;
    uint64_t windowshift;
    uint64_t mmermask1, mmermask2, mmermask3;
    bool loc, use_ht;
    // false: the k-mers/shapes with frequent minimisers on all levels are dropped (no last level, not exact)
    bool store_last_level = true;
    // build option of the last level (not stored in the index)
    bool parallel_last_level = true;
    mixer_64 m_hasher1, m_hasher2, m_hasher3;
    uint64_t no_text_kmers;
    ScrambledSet r1, r2, r3;
    bit_vector s1, s2, s3;
    sux::bits::SimpleSelect<sux::util::AllocType::MALLOC> s1_select, s2_select, s3_select;
    bits::compact_vector offsets1, offsets2, offsets3;
    std::vector<gtl::flat_hash_set<uint64_t>> hashsets;
    std::vector<FlatMap> hashmaps;
    // the shapes of the last level: the shapes at their placements (empty for k-mers), or with custom_ll_shapes the
    // hash table shapes (--ht-shape, set_ht_shapes), each centred in the aligned window (centre_shape). a window whose
    // kernel is frequent on all levels is looked up with them; they are stored for the text windows centred on the
    // kernels of the frequent super-k-mers
    std::vector<Shape64> ll_shapes;
    bool custom_ll_shapes = false;
    // query option (not stored): also look up the last level for the windows that are not found on the levels, not
    // only for those whose kernel is frequent on all levels (set_ll_always)
    bool ll_always = false;
    // last level with hash tables: the last level shapes are sorted, ll_shapes [0, number_symmetric) are symmetric
    // (symmetric_placement) and have one table of canonical values each (canonical_sets/canonical_maps[i]), the
    // other shapes i a forward and a reverse table (hashsets/hashmaps[2(i - number_symmetric)] and the next one).
    // k-mers: one canonical table (canonical_sets/canonical_maps[0]). without hash tables number_symmetric = 0
    int number_symmetric = 0;
    // shape i is shape shape_order[i] of the shapes given to the constructor, ll_shapes[i] is hash table shape
    // ht_shape_order[i] of set_ht_shapes
    std::vector<uint32_t> shape_order, ht_shape_order;
    std::vector<gtl::flat_hash_set<uint64_t>> canonical_sets;
    std::vector<FlatMap> canonical_maps;
    // locate with shapes and hash tables: the cores (kernels) of the last level are stored with their positions and
    // flanks in core_map, only the shapes of the cores occurring more than core_limit times are stored in tables
    // (core_lists). these are bitvectors (bitvector_tables): canonical_bitvectors and bitvectors, ordered like
    // canonical_maps and hashmaps, which are only used by older indexes with core_lists.
    // core_limit 0: all shapes are stored in hash tables. build option, not stored
    uint64_t core_limit = 3000;
    // build options, not stored: the shapes of the cores without lists in bitvectors (true) or in hash tables (FlatMap,
    // canonical_maps/hashmaps; bitvector_tables is then false), and the index of core_map a bitvector (true) or a hash table
    bool core_bitvectors = false;
    bool core_bitvector_index = true;
    // the keys of the bitvectors on the last level (core_map, canonical_bitvectors, bitvectors, ri) are scrambled, see
    // Scramble. false: older index, or built with set_scramble_keys(false)
    bool scrambled = true;
    // the same for the minimisers of the levels (r1, r2, r3)
    bool scrambled_levels = true;
    Scramble level_scramble(const int l) const { return scrambled_levels ? Scramble(2 * (l == 1 ? m1 : l == 2 ? m2 : m3)) : Scramble(); }
    // the scramble of the keys of last level structures: the cores, the values of the last level shape i (the k-mers)
    Scramble core_scramble() const { return scrambled ? Scramble(2 * k) : Scramble(); }
    Scramble shape_scramble(const size_t i) const {
        return scrambled ? Scramble(2 * (ll_shapes.empty() ? window_size : ll_shapes[i].weight)) : Scramble();
    }
    void initialise_scramble();
    bool core_lists = false;
    bool bitvector_tables = false;
    CoreMap core_map;
    std::vector<BitvectorMap> canonical_bitvectors, bitvectors;
    // last level with hash tables (also core_map and the bitvectors): the positions are stored as entries of sequence,
    // position in the sequence and orientation (decode_entry). 0: older index, positions in the concatenated text
    uint32_t position_bits = 0;
    // last level without hash tables: two rank structures per shape (forward, reverse),
    // the select bitvectors and offsets are only built for locate
    std::vector<ScrambledSet> ri;
    std::vector<bit_vector> si;
    std::vector<sux::bits::SimpleSelect<sux::util::AllocType::MALLOC>> si_select;
    std::vector<bits::compact_vector> offsetsi;
    sux::bits::EliasFano<sux::util::AllocType::MALLOC> endpoints;
    std::vector<uint64_t> text;
    // for locate_shift, only set by indexes built with set_shift or after build_unique_runs(). even entries: the first
    // position (of the kernel) of a run of text windows that are unique, odd entries: the first one after it.
    // a text window is unique if the locate of it, and of its reverse complement, finds nothing but the window itself
    sux::bits::EliasFano<sux::util::AllocType::MALLOC> unique_runs{std::vector<uint64_t>{}, 1};
    uint64_t no_unique_ends = 0;   // entries of unique_runs
    bool has_runs = false;
    // the first hit of a window (only recorded for the shift): the position of its kernel in the text is value + shift,
    // where value is a text position or an entry of the last level (sequence, position)
    struct FirstHit {
        bool found = false, entry = false;
        uint64_t value = 0;
        int64_t shift = 0;

        inline void set(const bool is_entry, const uint64_t v, const int64_t s) {
            if(!found)
                *this = {true, is_entry, v, s};
        }
    };
    // what a streaming locate does: count all positions, the same with skipped searches (locate_shift), or mark the
    // unique windows of a text sequence (build_unique_runs)
    enum class LocateMode { all, shift, unique };
    // the care bases of all placements, of both orientations: in the text window that matches the reverse complement of
    // the query ([0]) or the query ([1]); and the same for every placement (2i: shape i forward, 2i+1: reverse)
    mask128_t shift_cover[2] = {}, placement_cover[8][2] = {};
    // see set_max_hits
    uint64_t max_hits = ~uint64_t{0}, skipped_windows = 0;
    uint64_t shifted_windows = 0;   // windows locate_shift did not search
    // not stored: bit b is set if a sequence starts or ends at a text position in [64b, 64b + 64)
    std::vector<uint64_t> boundary_blocks;
    // not stored: the bases all shapes compare (forward and reverse placements)
    mask128_t common_mask{0, 0}, common_mask_rev{0, 0};
    // size in bits of r1 from which the locate (lookup: twice this size) works out the minimisers of a query ahead and
    // prefetches their lookups and offsets
    uint64_t prefetch_min_bits = uint64_t{1} << 26;
    // locate: size in bits of r2 from which the same is done for level 2, for the windows that are not on level 1
    uint64_t prefetch_min_bits2 = uint64_t{1} << 28;
    void initialise_shift();
    // locate: the minimisers (of the deepest level) of the kernels on the last level, worked out when loading. a kernel
    // with another minimiser is not in the text, its lookup in the tables is skipped
    ScrambledSet last_minimisers{std::vector<uint64_t>{}, 1};
    bool filter_last_level = false;
    // calls add(kernel) for a part of the kernels of the last level
    using KernelParts = std::function<void(size_t part, const std::function<void(uint64_t)> &add)>;
    void build_last_level_filter(const size_t no_parts, const KernelParts &);
    void initialise_last_level_filter();
    template<int l>
    void find_last_minimisers(const size_t no_parts, const KernelParts &);
    using StreamingLookupFn = bool (RSHash::*)(const seqan3::bitpacked_sequence<seqan3::dna4>&, uint64_t&, uint64_t&);
    using LookupFn = uint64_t (RSHash::*)(const std::vector<mask128_t> &);
    StreamingLookupFn streaming_lookup_fn = nullptr;
    StreamingLookupFn first_hit_lookup_fn = nullptr;
    LookupFn lookup_fn = nullptr;
    using StreamingLocateFn = bool (RSHash::*)(const seqan3::bitpacked_sequence<seqan3::dna4>&, std::vector<uint64_t> &, uint64_t &, uint64_t &);
    using LocateFn = uint64_t (RSHash::*)(const std::vector<mask128_t> &, std::vector<uint64_t>&, uint64_t &);
    StreamingLocateFn streaming_locate_fn = nullptr, shift_locate_fn = nullptr, unique_locate_fn = nullptr;
    LocateFn locate_fn = nullptr;
    template<int level, typename MinimizerT>
    inline void filter_freq_minimizers(std::vector<MinimizerT> &minimizers,
    std::vector<uint16_t> &counts, size_t &no_minimizers, size_t &no_skmers);
    template<int level, typename MinimizerT>
    inline uint64_t get_minimizers(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> &, const std::vector<SkmerInfo> &, std::vector<uint64_t> &, std::vector<uint16_t> &);
    template<int level>
    void mark_occurences(const size_t, const std::vector<uint16_t> &);
    template<int level>
    void fill_minimizer_offsets(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> &, std::vector<size_t> &, std::vector<uint8_t> &, const size_t, const size_t);
    template<int level>
    size_t get_frequent_skmers(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> &, const std::vector<SkmerInfo> &, std::vector<SkmerInfo> &);
    // keep predicate of process_canonical_kmers/process_freq_kmers that accepts all k-mers/shapes (no threshold)
    struct KeepAll { bool operator()(uint64_t) const { return true; } };
    // add function of process_freq_kmers for the values that are not needed
    struct Skip { void operator()(uint64_t, uint64_t) const {} };
    template <typename Add, typename Keep>
    void process_canonical_kmers(Add&&, Keep&&, const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>&, const std::vector<SkmerInfo> &);
    template <typename F>
    void for_each_shape_window(F&&, const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>&, const std::vector<SkmerInfo> &, const Shape64 &, unsigned);
    template <typename AddForward, typename AddReverse, typename Keep>
    void process_freq_kmers(AddForward&&, AddReverse&&, Keep&&, const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>&, const std::vector<SkmerInfo> &, const Shape64 &);
    template <typename Add, typename Keep>
    void process_canonical_shapes(Add&&, Keep&&, const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>&, const std::vector<SkmerInfo> &, const Shape64 &);
    using EF = sux::bits::EliasFano<sux::util::AllocType::MALLOC>;
    // see save. version 1 (a9987c3): only the last level is scrambled, 2 (ca53a29): also the levels, 3: also the filter
    static constexpr uint64_t format_version = 3;
    static constexpr uint64_t format_marker(const uint64_t version) { return ~uint64_t{0} - version; }
    ScrambledSet build_level(size_t, const std::vector<KeyValue>&, const Scramble);
    void last_level(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>&, const std::vector<SkmerInfo> &);
    using Counts = std::vector<gtl::flat_hash_map<uint64_t, uint16_t>>;
    bool stored_placement(uint64_t, int, bool, const Counts &, uint64_t &, mask128_t &);
    std::vector<uint64_t> build_core_map(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>&, const std::vector<SkmerInfo> &, const Counts &, const EntryEncoder &, bool lookup_only = false);
    std::vector<KeyValue> core_shapes(const std::vector<uint64_t> &, int, bool, bool, const Counts &, const Scramble = {});
    template<int level>
    inline uint64_t find_minimiser(const uint64_t, const uint64_t, size_t &, size_t &);
    template<int level>
    inline void update_minimiser(const uint64_t, const uint64_t, uint64_t&, size_t &, size_t &);
    template<int level, int no_shapes>
    inline bool check(const uint64_t*, const uint64_t*, uint64_t*, const size_t, const size_t, const size_t, const size_t);
    inline bool check_overlap(uint64_t, uint64_t &, uint64_t &, uint64_t);
    template<int no_shapes, bool use_ht, bool locate>
    inline bool lookup_last_level(const uint64_t, const uint64_t, const uint64_t, const uint64_t, const uint64_t active = ~uint64_t{0});
    // a window of the query (lo, hi word) and its reverse complement
    struct QueryWindow { uint64_t value, value_hi, value_rev, value_rev_hi; };
    // a lookup of the last level: a value in canonical structure j or in structure j. a structure stores the starts of the
    // shape windows, the (aligned) window starts dist bases earlier. its positions [begin, end) count times times
    struct Probe {
        bool canonical;
        uint32_t j, window;
        uint64_t key, dist, times;
        uint64_t rank, begin, end;
    };
    // a window of the streaming lookup that waits for the last level
    struct PendingWindow { QueryWindow window; uint64_t active; };
    static constexpr size_t lookup_batch = 32;
    template<int no_shapes, bool use_ht, bool locate>
    inline uint64_t lookup_windows(const PendingWindow *, const size_t);
    template<int no_shapes>
    inline size_t last_level_probes(const QueryWindow &, const uint64_t, const uint32_t, Probe *);
    template<int no_shapes, bool use_ht>
    inline void locate_probes(Probe *, size_t, uint64_t *, FirstHit * = nullptr);
    template<int no_shapes, bool use_ht>
    inline bool locate_last_level(const uint64_t, const uint64_t, const uint64_t, const uint64_t, std::vector<uint64_t>&, uint64_t&, const uint64_t active = ~uint64_t{0}, FirstHit * = nullptr);
    template<int no_shapes>
    inline bool extend_in_text(uint64_t&, uint64_t, uint64_t, bool, const uint64_t, const uint64_t, uint64_t*, uint64_t*, uint64_t&, uint64_t&);
    const inline uint64_t get_word64(uint64_t pos);
    const inline uint64_t get_base(uint64_t pos);
    const inline void get_2words64(uint64_t pos, uint64_t &lo, uint64_t &hi);
    // the state of one level of the streaming locate: the rolling minimiser, the last minimisers that are stored
    // (with their offsets and text windows) and not stored on this level
    // the level 2 minimiser of a window and its offsets [begin, begin + size) (size 0: not on level 2), worked out ahead
    struct PreparedSecond { uint64_t minimiser = 0, bucket = 0, begin = 0, size = 0; uint32_t left_position = 0, right_position = 0; };
    struct LocateLevel {
        const PreparedSecond *given = nullptr;   // level 2, locate with ahead = 2: this window
        uint64_t minimiser = 0;
        size_t left_position = 0, right_position = 0;
        bool rolling = false;
        uint64_t current_pos = ~uint64_t{0}, current_neg = ~uint64_t{0};
        bool on_last_level = true;   // last level of the cascade: current_neg is in last_minimisers
        size_t no_minimiser = 0;
        uint64_t *offsets = nullptr, *buffer = nullptr;
        size_t stride = 0;   // see Texts
    };
    // the text of the windows of each offset i, 96 bases: words[i], words[stride + i], words[2*stride + i]
    struct Texts {
        uint64_t *words;
        size_t stride;
        // the window that starts at base pos < 32, with the following bases
        mask128_t window(const size_t i, const size_t pos) const {
            const uint64_t w0 = words[i], w1 = words[stride + i], w2 = words[2*stride + i];
            return {w0 >> 2*pos | w1 << 1 << (63 - 2*pos), w1 >> 2*pos | w2 << 1 << (63 - 2*pos)};
        }
    };
    template<int level>
    inline void read_texts(uint64_t *, const Texts, size_t, size_t);
    // a window of an occurrence of the minimiser that can hold the query, forward and/or as reverse complement
    struct TextCandidate { size_t pos; bool fwd, rc; };
    template<int no_shapes, typename Candidate, typename F>
    inline bool for_matching_offsets(const Texts &, const size_t, const Candidate *, const size_t, const QueryWindow &, F &&);
    inline int64_t matching_bases(const seqan3::bitpacked_sequence<seqan3::dna4> &, const int64_t, const uint64_t, const bool, const int64_t);
    inline QueryWindow window_of(const seqan3::bitpacked_sequence<seqan3::dna4> &, const int64_t);
    void initialise_common_masks();
    template<typename Prepared>
    inline void prepare_second_level(const Prepared *, PreparedSecond *, const int64_t);
    // the streaming lookup: the query window with its shapes, and the text window of the last match, which is extended
    // along the query
    template<int no_shapes>
    struct LookupWindow { QueryWindow window; uint64_t kernel, kernel_rev; uint64_t shapes_fwd[2*std::max(no_shapes, 1)], shapes_rev[2*std::max(no_shapes, 1)]; };
    struct TextMatch { uint64_t position, sequence_begin, sequence_end, window_lo, window_hi; bool forward; };
    template<int level, int no_shapes>
    inline bool lookup_texts(const LocateLevel &, const LookupWindow<no_shapes> &, TextMatch &);
    template<int l, int max_level, int no_shapes>
    inline bool lookup_on_levels(LocateLevel *, LookupWindow<no_shapes> &, TextMatch &, bool &, const int64_t prepared_p = -2, const uint64_t prepared_n = 0);
    template<int max_level, int no_shapes, bool use_ht, bool locate, bool ahead, bool first_hit>
    bool streaming_lookup_levels(const seqan3::bitpacked_sequence<seqan3::dna4>&, uint64_t&, uint64_t&);
    template<int max_level, int no_shapes, bool use_ht, bool locate>
    void initialise_streaming_lookup();
    struct OffsetRange { uint64_t begin, size; };
    template<int l, int max_level, int no_shapes, int ahead>
    inline bool locate_on_levels(LocateLevel *, const uint64_t, const uint64_t, const QueryWindow &, const uint64_t, const OffsetRange, std::vector<uint64_t> &, uint64_t &, uint64_t &, FirstHit * = nullptr);
    template<int max_level, int no_shapes, bool use_ht, int ahead, LocateMode mode = LocateMode::all>
    bool streaming_locate_levels(const seqan3::bitpacked_sequence<seqan3::dna4>&, std::vector<uint64_t>&, uint64_t &, uint64_t &);
    template<int no_shapes, bool use_ht, bool locate>
    uint64_t lookup1(const std::vector<mask128_t> &);
    template<int no_shapes, bool use_ht, bool locate>
    uint64_t lookup2(const std::vector<mask128_t> &);
    template<int no_shapes, bool use_ht, bool locate>
    uint64_t lookup3(const std::vector<mask128_t> &);
    template<int no_shapes, typename InSequence>
    inline uint64_t match_window(const uint64_t, const uint64_t, const uint64_t, const bool, const bool, const QueryWindow &, const uint64_t, InSequence &&);
    template<int level, int no_shapes, typename WindowAt, typename InSequence>
    inline bool locate_windows(const uint64_t *, const size_t, const QueryWindow &, const uint64_t, const size_t, const size_t, std::vector<uint64_t> &, uint64_t &, WindowAt &&, InSequence &&, FirstHit * = nullptr, const Texts * = nullptr);
    template<int level, int no_shapes>
    inline bool locate_offsets(uint64_t *, const size_t, const size_t, const QueryWindow &, const uint64_t, const size_t, const size_t, std::vector<uint64_t> &, uint64_t &);
    template<int max_level, int no_shapes, bool use_ht>
    uint64_t locate_kmers(const std::vector<mask128_t> &, std::vector<uint64_t> &, uint64_t &);
    template<int no_shapes>
    inline void kernel_of(const QueryWindow &, uint64_t &, uint64_t &);

    template<int level>
    inline uint64_t span() const { return level == 1 ? span1 : level == 2 ? span2 : span3; }
    template<int level>
    inline const bits::compact_vector &level_offsets() const {
        if constexpr (level == 1) return offsets1;
        else if constexpr (level == 2) return offsets2;
        else return offsets3;
    }
    template<int level>
    inline auto &level_r() {
        if constexpr (level == 1) return r1;
        else if constexpr (level == 2) return r2;
        else return r3;
    }
    // the offsets [p, p + n) of the minimiser with this rank
    template<int level>
    inline void minimiser_range(const uint64_t rank, uint64_t &p, uint64_t &n) {
        if constexpr (level == 1) { p = s1_select.select(rank); n = next_one(s1.data(), p + 1) - p; }
        else if constexpr (level == 2) { p = s2_select.select(rank); n = next_one(s2.data(), p + 1) - p; }
        else { p = s3_select.select(rank); n = next_one(s3.data(), p + 1) - p; }
    }
    template<int level>
    inline void read_offsets(uint64_t *, size_t, size_t);
    void initialise_boundary_blocks();
    inline bool within_sequence(uint64_t, uint64_t);

    // the placements of the last level shapes within the query (bit 2i forward, 2i+1 reverse of ll_shapes[i]) from
    // the placements of a window (borders.active): hash table shape i is placement 2 * number_shapes + i, its
    // forward and reverse placement are the same bases
    inline uint64_t last_level_active(const uint64_t active) const {
        if(!custom_ll_shapes)
            return active;
        const uint64_t bits = _pdep_u64(active >> (2 * number_shapes), 0x5555555555555555ULL);
        return bits | (bits << 1);
    }
    // the query words of the placements that are not active (bit s of active) are set to a value that cannot
    // match: (x & mask.hi) has no bit outside mask.hi, and mask.hi is not all ones as windows have < 64 bases
    template<int no_shapes>
    inline void disable_placements(const uint64_t active, uint64_t *shapes_fwd, uint64_t *shapes_rev) {
        for(int i = 0; i < no_shapes; i++) {
            if(!((active >> (2*i)) & 1))
                shapes_fwd[2*i + 1] = ~shapes.shapes[i].w_mask.hi;
            if(!((active >> (2*i + 1)) & 1))
                shapes_rev[2*i + 1] = ~shapes.shapes[i].w_mask_rev.hi;
        }
    }
    template <int no_shapes, bool use_ht, bool locate>
    void initialise_lookupfn_impl();
    template<int no_shapes>
    void initialise_lookupfn_dispatch();
    template <int no_shapes, bool use_ht>
    void initialise_locatefn_impl();
    template<int no_shapes>
    void initialise_locatefn_dispatch();

public:
    RSHash() : endpoints(std::vector<uint64_t>{}, 1),
        r1(std::vector<uint64_t>{}, 1),
        r2(std::vector<uint64_t>{}, 1),
        r3(std::vector<uint64_t>{}, 1),
        m_hasher1(seed1), m_hasher2(seed2), m_hasher3(seed3)
    {}
    RSHash(uint8_t const k, uint8_t const level, uint8_t const m1, uint8_t const m2, uint8_t const m3,
            uint16_t const m_thres1, uint16_t const m_thres2, uint16_t const m_thres3, uint16_t const threshold, bool const loc, bool const ht)
        : 
        shapes(shape64_create(std::vector<uint64_t>{std::numeric_limits<uint64_t>::max()})),
        number_shapes(0), k(k),
        level(level), m1(m1), m2(m2), m3(m3), m_thres1(m_thres1), m_thres2(m_thres2), m_thres3(m_thres3), threshold(threshold),
        loc(loc), use_ht(ht),
        span1(k-m1+1), span2(k-m2+1), span3(k-m3+1),
        window_size(k), windowmask(compute_mask128(2u * k)), windowshift(2 * (k-1)),
        mmermask1(compute_mask(2u * m1)), mmermask2(compute_mask(2u * m2)), mmermask3(compute_mask(2u * m3)),
        endpoints(std::vector<uint64_t>{}, 1),
        r1(std::vector<uint64_t>{}, 1),
        r2(std::vector<uint64_t>{}, 1),
        r3(std::vector<uint64_t>{}, 1),
        m_hasher1(seed1), m_hasher2(seed2), m_hasher3(seed3)
    {}
    RSHash(Shapes64 const &shapes, uint8_t const level, uint8_t const m1, uint8_t const m2, uint8_t const m3,
            uint16_t const m_thres1, uint16_t const m_thres2, uint16_t const m_thres3, uint16_t const threshold, bool const loc, bool const ht)
        :
        shapes(shapes), number_shapes(shapes.shapes.size()),
        k(this->shapes.kernel_length),
        level(level), m1(m1), m2(m2), m3(m3), m_thres1(m_thres1), m_thres2(m_thres2), m_thres3(m_thres3), threshold(threshold),
        loc(loc), use_ht(ht),
        span1(this->k-m1+1), span2(this->k-m2+1), span3(this->k-m3+1),
        window_size(this->shapes.length), windowmask(compute_mask128(2u * window_size)),
        windowshift(last_base_shift(window_size)),
        mmermask1(compute_mask(2u * m1)), mmermask2(compute_mask(2u * m2)), mmermask3(compute_mask(2u * m3)),
        endpoints(std::vector<uint64_t>{}, 1),
        r1(std::vector<uint64_t>{}, 1),
        r2(std::vector<uint64_t>{}, 1),
        r3(std::vector<uint64_t>{}, 1),
        m_hasher1(seed1), m_hasher2(seed2), m_hasher3(seed3)
    {
        if(number_shapes > 4)
            throw std::runtime_error("Unsupported number of shapes");
        // with hash tables the symmetric shapes come first (stable, so the order of the others is kept)
        shape_order.resize(number_shapes);
        std::iota(shape_order.begin(), shape_order.end(), 0);
        if(use_ht) {
            std::ranges::stable_partition(shape_order, [&](const uint32_t i) { return symmetric_placement(this->shapes, shapes.shapes[i]); });
            std::vector<Shape64> sorted;
            for(const uint32_t i : shape_order)
                sorted.push_back(shapes.shapes[i]);
            this->shapes.shapes = std::move(sorted);
            number_symmetric = std::ranges::count_if(this->shapes.shapes, [&](const Shape64 &shape) { return symmetric_placement(this->shapes, shape); });
        }
        ll_shapes = this->shapes.shapes;
    }
    // the shift of the last base of a window within its word: the low word for windows of at most 32 bases, else the high
    static constexpr uint64_t last_base_shift(const uint64_t window) { return 2 * (window <= 32 ? window - 1 : window - 33); }
    uint8_t getk() { return window_size; }
    Shapes64 getshapes() { return shapes; }
    // number of k-mers/shape windows the streaming lookup and locate check in a query of length L
    uint64_t query_windows(const uint64_t L) {
        if(number_shapes == 0)
            return L >= window_size ? L - window_size + 1 : 0;
        return borders.no_windows(L);
    }
    bool has_locate() { return loc; }
    // calls f(name, bits of the universe, keys) for the key sets of the Elias-Fano bitvectors: the minimisers of the levels
    // and the keys of the last level, not scrambled and in no order (for test/key_sets.cpp)
    template<typename F>
    void for_each_key_set(F &&f) {
        auto collect = [](const uint64_t n, auto &&key) {
            std::vector<uint64_t> keys(n);
            for(uint64_t i = 0; i < n; i++)
                keys[i] = key(i);
            return keys;
        };
        ScrambledSet *levels[] = {&r1, &r2, &r3};
        const int ms[] = {m1, m2, m3};
        for(int i = 0; i < level; i++)
            f("minimisers" + std::to_string(i + 1), 2 * ms[i], collect(levels[i]->rank(levels[i]->size()), [&](const uint64_t j) { return levels[i]->key(j); }));
        if(core_lists) {
            std::vector<uint64_t> cores;
            core_map.for_each_core([&](const uint64_t core) { cores.push_back(core); });
            f("cores", 2 * k, std::move(cores));
        }
        for(auto *maps : {&canonical_bitvectors, &bitvectors})
            for(size_t j = 0; j < maps->size(); j++) {
                BitvectorMap &map = (*maps)[j];
                const size_t i = maps == &bitvectors ? number_symmetric + j / 2 : j;
                f("frequent_core_shape" + std::to_string(i) + (maps == &canonical_bitvectors ? "" : j % 2 ? "rev" : "fwd"), 2 * ll_shapes[i].weight,
                    collect(map.no_keys - map.has_max_key, [&](const uint64_t r) { return map.f.undo(map.r.select(r)); }));
            }
        for(size_t j = 0; j < ri.size(); j++)
            f(ll_shapes.empty() ? std::string("kmers") : "shape" + std::to_string(j / 2) + (j % 2 ? "rev" : "fwd"), 2 * (ll_shapes.empty() ? window_size : ll_shapes[j / 2].weight),
                collect(ri[j].rank(ri[j].size()), [&](const uint64_t r) { return ri[j].key(r); }));
    }
    // an index with a k-mer/shape frequency threshold only supports locate: the lookup extends hits in the text and
    // would also report the k-mers/shapes that are not stored
    bool has_lookup() { return threshold == 0; }
    uint64_t get_threshold() { return threshold; }
    // build the last level structures (one per shape and orientation) in parallel
    void set_parallel_last_level(bool parallel) { parallel_last_level = parallel; }
    void set_store_last_level(bool store) { store_last_level = store; }
    // see core_limit (before build)
    void set_core_limit(uint64_t limit) { core_limit = limit; }
    // see core_bitvectors (before build)
    void set_core_bitvectors(bool use_bitvectors) { core_bitvectors = use_bitvectors; }
    // see scrambled (before build)
    void set_scramble_keys(bool scramble) { scrambled = scrambled_levels = scramble; }
    // query option (after load): also look up the last level for minimisers that are not on it
    void disable_last_level_filter() { filter_last_level = false; }
    void set_core_bitvector_index(bool use_bitvector) { core_bitvector_index = use_bitvector; }
    // queries: also look up the last level (hash table shapes at the text windows with a frequent kernel) for every
    // window that is not found on the levels, e.g. a window whose kernel has a mismatch. a window is then found if a
    // shape matches at a text window whose kernel is infrequent on some level or a hash table shape matches at a text
    // window whose kernel is frequent on all levels (these text windows are disjoint, so locate counts both)
    // also prefetch for smaller first levels (before load, for tests)
    void set_prefetch_min_bits(uint64_t bits) { prefetch_min_bits = prefetch_min_bits2 = bits; }
    void set_ll_always(bool always) { ll_always = always; }
    // the streaming locate reports no positions for windows with more than max hits (they still count as found), their
    // lists on the last level are not read
    void set_max_hits(uint64_t max) { max_hits = max; }
    uint64_t no_shifted_windows() const { return shifted_windows; }
    uint64_t no_skipped_windows() const { return skipped_windows; }
    // other shapes for the last level hash tables than the shapes (before build): each is centred in the aligned
    // window of the shapes (k-mers: the k-mer), see centre_shape
    void set_ht_shapes(const std::vector<uint64_t> &values) {
        if(values.empty())
            return;
        if(!use_ht)
            throw std::invalid_argument("hash table shapes need the hash tables on the last level");
        if(threshold > 0)
            throw std::invalid_argument("hash table shapes are not supported with a k-mer/shape threshold");
        if(2 * number_shapes + values.size() > 64)
            throw std::invalid_argument("too many hash table shapes");
        std::vector<Shape64> centred;
        for(const uint64_t v : values) {
            centred.push_back(shape64_create(v));
            centre_shape(centred.back(), window_size, k);
        }
        // the symmetric ones first (all of them are centred, so their forward and reverse placement are the same bases)
        ht_shape_order.resize(values.size());
        std::iota(ht_shape_order.begin(), ht_shape_order.end(), 0);
        std::ranges::stable_partition(ht_shape_order, [&](const uint32_t i) { return centred[i].value == reverse_shape(centred[i].value); });
        ll_shapes.clear();
        for(const uint32_t i : ht_shape_order)
            ll_shapes.push_back(centred[i]);
        number_symmetric = std::ranges::count_if(ll_shapes, [](const Shape64 &shape) { return shape.value == reverse_shape(shape.value); });
        custom_ll_shapes = true;
    }
    uint64_t number_unitigs() { return endpoints.rank(endpoints.size()); }
    size_t unitig_size(uint64_t unitig_id) { return endpoints.select(unitig_id+1) - endpoints.select(unitig_id) - k + 1; }
    // const inline uint64_t access(const size_t);
    const inline mask128_t access(const size_t);
    void initialise_lookupfn();
    void initialise_locatefn();
    uint64_t lookup(const std::vector<mask128_t>&);
    uint64_t locate(const std::vector<mask128_t>&, std::vector<uint64_t>&, uint64_t &);
    void build(const std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>&);
    bool streaming_lookup(const seqan3::bitpacked_sequence<seqan3::dna4>&, uint64_t&, uint64_t&);
    bool first_hit_lookup(const seqan3::bitpacked_sequence<seqan3::dna4>&, uint64_t&, uint64_t&);
    // finds the unique runs of the text (see unique_runs), for locate_shift. they are saved with the index
    void build_unique_runs(unsigned threads);
    bool has_unique_runs() const { return has_runs; }
    uint64_t no_unique_runs() const { return no_unique_ends / 2; }
    // streaming_locate without searching the windows that continue the match of the previous window in a unique run
    bool locate_shift(const seqan3::bitpacked_sequence<seqan3::dna4>&, std::vector<uint64_t>&, uint64_t&, uint64_t&);
    bool streaming_locate(const seqan3::bitpacked_sequence<seqan3::dna4>&, std::vector<uint64_t>&, uint64_t&, uint64_t&);
    int save(const std::filesystem::path&);
    int load(const std::filesystem::path&);
    void print_info() {
        const size_t N = text.size()*32;
        const size_t offset_width = std::bit_width(N);
        const uint64_t M1 = 1ULL << (m1+m1);
        const uint64_t M2 = 1ULL << (m2+m2);
        const uint64_t M3 = 1ULL << (m3+m3);
        const uint64_t no_minimizers1 = r1.rank(M1);
        const uint64_t no_skmers1 = s1.size();
        const uint64_t no_minimizers2 = r2.rank(M2);
        const uint64_t no_skmers2 = s2.size();
        const uint64_t no_minimizers3 = r3.rank(M3);
        const uint64_t no_skmers3 = s3.size();
        uint64_t no_kmers4 = 0;
        size_t freq_space = 0;
        size_t freq_kmers = 0;
        if(!store_last_level && !core_lists) {}
        else if(use_ht) {
            if(loc) {
                if(core_lists) {
                    freq_space += core_map.memory_bits();
                    freq_kmers += core_map.no_cores();
                }
                for(const auto *maps : {&canonical_maps, &hashmaps})
                    for(const auto &map : *maps) {
                        freq_space += map.memory_bits();
                        freq_kmers += map.size();
                    }
                for(auto *maps : {&canonical_bitvectors, &bitvectors})
                    for(auto &map : *maps) {
                        freq_space += map.memory_bits();
                        freq_kmers += map.size();
                    }
            }
            else {
                if(core_lists) {
                    freq_space += core_map.memory_bits();
                    freq_kmers += core_map.no_cores();
                }
                for(const auto *sets : {&canonical_sets, &hashsets})
                    for(const auto &set : *sets) {
                        freq_space += set.capacity()*(sizeof(uint64_t) + 1)*8;
                        freq_kmers += set.size();
                    }
            }
        }
        else {
            for(size_t i = 0; i < ri.size(); i++) {
                freq_space += ri[i].bitCount();
                freq_kmers += ri[i].rank(ri[i].size());
                if(loc) {
                    no_kmers4 += offsetsi[i].size();
                    freq_space += offsetsi[i].size()*offset_width + si[i].size() + si_select[i].bitCount();
                }
            }
        }

        // the minimisers of the last level
        const uint64_t filter_space = filter_last_level ? last_minimisers.bitCount() : 0;

        std::cout << "====== report ======\n";
        std::cout << "text length: " << N << "\n";
        std::cout << "textkmers: " << no_text_kmers <<  '\n';
    
        std::cout << "no minimiser1: " << no_minimizers1 << "\n";
        std::cout << "no distinct minimiser1: " << no_skmers1 << "\n";
        std::cout << "avg superkmers1: " << (double) no_skmers1/no_minimizers1 <<  '\n';
        std::cout << "no minimiser2: " << no_minimizers2 << "\n";
        std::cout << "no distinct minimiser2: " << no_skmers2 << "\n";
        std::cout << "avg superkmers2: " << (double) no_skmers2/no_minimizers2 <<  '\n';
        std::cout << "no minimiser3: " << no_minimizers3 << "\n";
        std::cout << "no distinct minimiser3: " << no_skmers3 << "\n";
        std::cout << "avg superkmers3: " << (double) no_skmers3/no_minimizers3 <<  '\n';
        std::cout << "no freq kmers: " << freq_kmers << " " << (double) freq_kmers/no_text_kmers*100 << "%\n";

        std::cout << "density r1: " << (double) no_minimizers1/M1*100 << "%\n";
        std::cout << "density r2: " << (double) no_minimizers2/M2*100 << "%\n";
        std::cout << "density r3: " << (double) no_minimizers3/M3*100 << "%\n";
        std::cout << "density s1: " << (double) no_minimizers1/(no_skmers1+1)*100 <<  "%\n";
        std::cout << "density s2: " << (double) no_minimizers2/(no_skmers2+1)*100 <<  "%\n";
        std::cout << "density s3: " << (double) no_minimizers3/(no_skmers3+1)*100 <<  "%\n";
        std::cout << "\nspace per kmer in bit:\n";
        std::cout << "text: " << (double) 2*N/no_text_kmers << "\n";
        std::cout << "endpoints: " << (double) endpoints.bitCount()/no_text_kmers << "\n";
        std::cout << "offsets1: " << (double) no_skmers1*offset_width/no_text_kmers << "\n";
        std::cout << "offsets2: " << (double) no_skmers2*offset_width/no_text_kmers << "\n";
        std::cout << "offsets3: " << (double) no_skmers3*offset_width/no_text_kmers << "\n";
        std::cout << "offsets4: " << (double) no_kmers4*offset_width/no_text_kmers << "\n";
        std::cout << "Last_level: " << (double) freq_space/no_text_kmers << "\n";
        std::cout << "last level filter: " << (double) filter_space/no_text_kmers << "\n";
        std::cout << "R_1: " << (double) r1.bitCount()/no_text_kmers << "\n";
        std::cout << "R_2: " << (double) r2.bitCount()/no_text_kmers << "\n";
        std::cout << "R_3: " << (double) r3.bitCount()/no_text_kmers << "\n";
        std::cout << "S_1: " << (double) (no_skmers1+1)/no_text_kmers << "\n";
        std::cout << "S_2: " << (double) (no_skmers2+1)/no_text_kmers << "\n";
        std::cout << "S_3: " << (double) (no_skmers3+1)/no_text_kmers << "\n";
    
        std::cout << "total: " << (double) (no_skmers1*offset_width+no_skmers2*offset_width+no_skmers3*offset_width+2*N+r1.bitCount()+r2.bitCount()+r3.bitCount()+no_skmers1+1+s1_select.bitCount()+no_skmers2+1+s2_select.bitCount()+no_skmers3+1+s3_select.bitCount()+endpoints.bitCount()+freq_space+filter_space+(endpoints.size() >> 6))/no_text_kmers << "\n";
    }
    std::vector<mask128_t> rand_text_kmers(const uint64_t n) {
        std::uniform_int_distribution<uint32_t> distr;
        std::mt19937 m_rand(1);
        std::vector<mask128_t> kmers;
        kmers.reserve(n);
        const size_t l = endpoints.size() - 1; // last endpoint marks the end of the text

        for (uint64_t i = 0; i < n; i++) {
            const size_t offset = distr(m_rand) % l;

            const uint64_t r = endpoints.rank(offset+1);
            const uint64_t next_endpoint = endpoints.select(r);

            if(offset + 64 >= next_endpoint)
                continue;

            const mask128_t kmer = access(offset);

            // if ((i & 1) == 0)
            //     kmers.push_back(crc128(kmer, window_size));
            // else
                kmers.push_back(kmer);
        }

        return kmers;
    }
};

const inline uint64_t RSHash::get_word64(uint64_t pos) {
    uint64_t block = pos >> 5;
    uint64_t shift = (pos & 31) << 1;
    const uint64_t lo = text[block];
    
    if (shift == 0)
        return lo;

    const uint64_t hi = text[block + 1];
    return (lo >> shift) | (hi << (64 - shift));
}

const inline uint64_t RSHash::get_base(uint64_t pos) {
    return (text[pos >> 5] >> ((pos & 31) << 1)) & 3ULL;
}


// const inline uint64_t RSHash::access(const size_t offset) {
//     return get_word64(offset) & windowmask.lo;
// }

const inline mask128_t RSHash::access(const size_t offset) {
    return mask128_t{get_word64(offset) & windowmask.lo, get_word64(offset + 32) & windowmask.hi};
}


// the first possible kernel starts of the minimiser occurrences [p, p + N). the text of all of them is prefetched: in a
// large text every occurrence is a cache miss, they overlap instead of following one another
template<int level>
inline void RSHash::read_offsets(uint64_t *offsets, size_t p, size_t N)
{
    const uint64_t span = this->span<level>();
    const auto read = level_offsets<level>().get_reader();
    const uint64_t *words = text.data();
    const uint64_t overlap = shapes.overlap, reach = window_size + span;
    for(size_t i = 0; i < N; i++) {
        const uint64_t offset = read(p + i) + 1 - span;
        offsets[i] = offset;
        __builtin_prefetch(words + ((offset - overlap) >> 5));
        __builtin_prefetch(words + ((offset - overlap + reach) >> 5));
    }
}

// calls f(i, agrees) for the occurrences i < no_minimiser of a minimiser that agree with the query in the bases that all shapes
// compare (k-mers: in all), in at least one of the candidate windows, until f returns true. returns whether it did.
// agrees(c, forward): whether candidate c does in this orientation (only for the orientations of the candidate)
// always inlined: as a function of its own it made the locate of 31-mers up to 20% slower
template<int no_shapes, typename Candidate, typename F>
[[gnu::always_inline]]
inline bool RSHash::for_matching_offsets(const Texts &texts, const size_t no_minimiser, const Candidate *candidates, const size_t no_candidates,
    const QueryWindow &query, F &&f)
{
#if defined(__AVX512F__) && defined(__AVX512VBMI2__)
    // most occurrences do not match, they are skipped eight at a time
    if(no_minimiser > 1) {
        const __m512i value = _mm512_set1_epi64(query.value), value_rev = _mm512_set1_epi64(query.value_rev);
        const __m512i value_hi = _mm512_set1_epi64(query.value_hi), value_rev_hi = _mm512_set1_epi64(query.value_rev_hi);
        const __m512i mask = _mm512_set1_epi64(common_mask.lo), mask_rev = _mm512_set1_epi64(common_mask_rev.lo);
        const __m512i mask_hi = _mm512_set1_epi64(common_mask.hi), mask_rev_hi = _mm512_set1_epi64(common_mask_rev.hi);
        const bool wide = no_shapes > 0 && window_size > 32;
        __m512i shifts[4];
        for(size_t c = 0; c < no_candidates; c++)
            shifts[c] = _mm512_set1_epi64(2 * candidates[c].pos);
        for(size_t i = 0; i < no_minimiser; i += 8) {
            const __mmask8 valid = no_minimiser - i >= 8 ? 0xFF : 0xFF >> (8 - (no_minimiser - i));
            const __m512i w0 = _mm512_loadu_si512(texts.words + i), w1 = _mm512_loadu_si512(texts.words + texts.stride + i);
            const __m512i w2 = _mm512_loadu_si512(texts.words + 2 * texts.stride + i);
            unsigned any = 0;
            unsigned agree[4][2];
            for(size_t c = 0; c < no_candidates; c++) {
                const __m512i lo = _mm512_shrdv_epi64(w0, w1, shifts[c]);
                // (x ^ value) & mask
                __m512i fwd = _mm512_ternarylogic_epi64(lo, value, mask, 0x28), rc = _mm512_ternarylogic_epi64(lo, value_rev, mask_rev, 0x28);
                if(wide) {
                    const __m512i hi = _mm512_shrdv_epi64(w1, w2, shifts[c]);
                    fwd = _mm512_or_si512(fwd, _mm512_ternarylogic_epi64(hi, value_hi, mask_hi, 0x28));
                    rc = _mm512_or_si512(rc, _mm512_ternarylogic_epi64(hi, value_rev_hi, mask_rev_hi, 0x28));
                }
                agree[c][1] = candidates[c].fwd ? _mm512_testn_epi64_mask(fwd, fwd) : 0;
                agree[c][0] = candidates[c].rc ? _mm512_testn_epi64_mask(rc, rc) : 0;
                any |= agree[c][0] | agree[c][1];
            }
            for(any &= valid; any; any &= any - 1) {
                const unsigned j = std::countr_zero(any);
                if(f(i + j, [&](const size_t c, const bool forward) -> bool { return (agree[c][forward] >> j) & 1; }))
                    return true;
            }
        }
        return false;
    }
#endif
    for(size_t i = 0; i < no_minimiser; i++) {
        auto agrees = [&](const size_t c, const bool forward) {
            const mask128_t window = texts.window(i, candidates[c].pos);
            const mask128_t &mask = forward ? common_mask : common_mask_rev;
            return (((window.lo ^ (forward ? query.value : query.value_rev)) & mask.lo) |
                    (no_shapes > 0 ? (window.hi ^ (forward ? query.value_hi : query.value_rev_hi)) & mask.hi : 0)) == 0;
        };
        if(f(i, agrees))
            return true;
    }
    return false;
}

// the window of the query that starts at base q (it lies within the query) and its reverse complement
inline RSHash::QueryWindow RSHash::window_of(const seqan3::bitpacked_sequence<seqan3::dna4> &query, const int64_t q)
{
    const uint64_t *bases = query.raw_data().data();
    const uint64_t i = q >> 5, shift = (q & 31) << 1, last = (query.size() - 1) >> 5;
    const uint64_t w0 = bases[i], w1 = i + 1 <= last ? bases[i + 1] : 0, w2 = i + 2 <= last ? bases[i + 2] : 0;
    const mask128_t window{(w0 >> shift | w1 << 1 << (63 - shift)) & windowmask.lo, (w1 >> shift | w2 << 1 << (63 - shift)) & windowmask.hi};
    const mask128_t window_rc = crc128(window, window_size);
    return {window.lo, window.hi, window_rc.lo, window_rc.hi};
}

// how many bases of the query from base q on agree with the text from position pos on, or with the reverse complement of the
// text from pos downwards, at most max (the query and the text have as many): 32 bases at a time
inline int64_t RSHash::matching_bases(const seqan3::bitpacked_sequence<seqan3::dna4> &query, const int64_t q, const uint64_t pos, const bool forward, const int64_t max)
{
    const uint64_t *bases = query.raw_data().data();
    const int64_t last = (query.size() - 1) >> 5;
    const uint64_t shift = (q & 31) << 1;
    int64_t n = 0;
    for(int64_t i = q >> 5; n < max; i++, n += 32) {
        const uint64_t word = bases[i] >> shift | (i < last ? bases[i + 1] : 0) << 1 << (63 - shift);
        const uint64_t difference = word ^ (forward ? get_word64(pos + n) : rc64(get_word64(pos - n - 31)));
        if(difference)
            return std::min<int64_t>(max, n + (std::countr_zero(difference) >> 1));
    }
    return max;
}

// the level 2 minimisers of the n <= 128 windows of a block that are not on level 1, their lookups and offsets are prefetched as
// those of level 1: every step for all of them before the next one
template<typename Prepared>
inline void RSHash::prepare_second_level(const Prepared *block, PreparedSecond *second, const int64_t n)
{
    std::array<uint8_t, 128> news;
    int64_t no_new = 0;
    uint64_t minimiser = 0;
    size_t left = 0, right = 0;
    int64_t last = -2;   // the last window with a level 2 minimiser
    for(int64_t i = 0; i < n; i++) {
        if(block[i].range.size > 0)
            continue;
        const uint64_t before = minimiser;
        if(last == i - 1)
            update_minimiser<2>(block[i].kernel, block[i].kernel_rev, minimiser, left, right);
        else
            minimiser = find_minimiser<2>(block[i].kernel, block[i].kernel_rev, left, right);
        second[i].minimiser = minimiser;
        second[i].left_position = left;
        second[i].right_position = right;
        if(last < 0 || minimiser != before) {
            news[no_new++] = i;
            r2.prefetch(minimiser);
        }
        last = i;
    }
    for(int64_t j = 0; j < no_new; j++)
        r2.prefetch_bucket(second[news[j]].minimiser);
    for(int64_t j = 0; j < no_new; j++) {
        PreparedSecond &b = second[news[j]];
        b.bucket = r2.bucket(b.minimiser);
        r2.prefetch_from(b.minimiser, b.bucket);
    }
    for(int64_t j = 0; j < no_new; j++) {
        PreparedSecond &b = second[news[j]];
        uint64_t rank;
        b.size = 0;
        if(r2.contains_from(b.minimiser, b.bucket, rank)) {
            minimiser_range<2>(rank, b.begin, b.size);
            offsets2.prefetch(b.begin);
        }
        for(int64_t i = news[j] + 1; i < (j + 1 < no_new ? news[j + 1] : n); i++) {
            second[i].begin = b.begin;
            second[i].size = b.size;
        }
    }
}

// the offsets and their text (see Texts)
template<int level>
inline void RSHash::read_texts(uint64_t *offsets, const Texts texts, size_t p, size_t N)
{
    read_offsets<level>(offsets, p, N);
    const uint64_t *bases = text.data();
    const uint64_t overlap = shapes.overlap, no_words = text.size();
    for(size_t i = 0; i < N; i++) {
        const uint64_t start = offsets[i] - overlap, first = start >> 5, shift = (start & 31) << 1;
        uint64_t last_words[4];
        const uint64_t *w = bases + first;
        if(first + 4 > no_words) [[unlikely]] {
            for(uint64_t j = 0; j < 4; j++)
                last_words[j] = first + j < no_words ? bases[first + j] : 0;
            w = last_words;
        }
        for(int j = 0; j < 3; j++)
            texts.words[j * texts.stride + i] = w[j] >> shift | w[j + 1] << 1 << (63 - shift);
    }
}

// whether the text positions [pos, pos + length) lie within one sequence
inline bool RSHash::within_sequence(const uint64_t pos, const uint64_t length)
{
    // a sequence boundary x with pos < x < pos + length
    const uint64_t first = (pos + 1) >> 6, last = (pos + length - 1) >> 6;
    bool boundary = false;
    for(uint64_t b = first; b <= last; b++)
        boundary |= (boundary_blocks[b >> 6] >> (b & 63)) & 1;
    if(!boundary)
        return true;
    uint64_t start_pos, end_pos;
    return check_overlap(pos, start_pos, end_pos, length);
}

inline bool RSHash::check_overlap(uint64_t text_pos, uint64_t &start_pos, uint64_t &end_pos, uint64_t length) {
    start_pos = endpoints.select(endpoints.rank(text_pos+1)-1, &end_pos);
    return text_pos + length - 1 < end_pos;
}


template<int level>
inline uint64_t RSHash::find_minimiser(const uint64_t kmer, const uint64_t kmer_rc,
    size_t &left_minimiser_position, size_t &right_minimiser_position)
{
    uint64_t m, mmermask;
    mixer_64 m_hasher;
    if constexpr (level == 1) {
        m = m1;
        mmermask = mmermask1;
        m_hasher = m_hasher1;
    }
    if constexpr (level == 2) {
        m = m2;
        mmermask = mmermask2;
        m_hasher = m_hasher2;
    }
    if constexpr (level == 3) {
        m = m3;
        mmermask = mmermask3;
        m_hasher = m_hasher3;
    }

    uint64_t mmer = kmer >> 2*(k - m);
    uint64_t mmer_rc = kmer_rc & mmermask;
    uint64_t minimiser = std::min<uint64_t>(m_hasher.hash(mmer) & mmermask, m_hasher.hash(mmer_rc) & mmermask);
    left_minimiser_position = k-m;
    right_minimiser_position = 0;

    for (size_t i = 1; i <= k-m; ++i) {
        mmer = (kmer >> 2*(k-m-i)) & mmermask;
        mmer_rc = (kmer_rc >> 2*i) & mmermask;
        const uint64_t mmerhash = std::min<uint64_t>(m_hasher.hash(mmer) & mmermask, m_hasher.hash(mmer_rc) & mmermask);
        if(mmerhash < minimiser) {
            minimiser = mmerhash;
            left_minimiser_position = k-m-i;
            right_minimiser_position = i;
        }
        else if(mmerhash == minimiser)
            left_minimiser_position = k-m-i;
    }

    return minimiser;
}

template<int level>
inline void RSHash::update_minimiser(const uint64_t kmer, const uint64_t kmer_rc,
    uint64_t &minimiser, size_t &left_minimiser_position, size_t &right_minimiser_position)
{
    uint64_t m, mmermask;
    mixer_64 m_hasher;
    if constexpr (level == 1) {
        m = m1;
        mmermask = mmermask1;
        m_hasher = m_hasher1;
    }
    if constexpr (level == 2) {
        m = m2;
        mmermask = mmermask2;
        m_hasher = m_hasher2;
    }
    if constexpr (level == 3) {
        m = m3;
        mmermask = mmermask3;
        m_hasher = m_hasher3;
    }

    if(left_minimiser_position-- == 0) {
        minimiser = find_minimiser<level>(kmer, kmer_rc, left_minimiser_position, right_minimiser_position);
        return;
    }

    const uint64_t mmer = kmer >> 2*(k - m);
    const uint64_t mmer_rc = kmer_rc & mmermask;
    const uint64_t mmerhash = std::min<uint64_t>(m_hasher.hash(mmer) & mmermask, m_hasher.hash(mmer_rc) & mmermask);

    if(mmerhash < minimiser) {
        minimiser = mmerhash;
        left_minimiser_position = k - m;
        right_minimiser_position = 0;
        return;
    }
    if(mmerhash == minimiser) {
        right_minimiser_position = 0;
        return;
    }

    right_minimiser_position++;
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


// the lookups of a window (number w) in the canonical structures (k-mers, symmetric shapes) and the forward and reverse
// structures of the other shapes (see number_symmetric), returns their number. without hash tables the only canonical
// structure is the one of the k-mers, ri[0]
template<int no_shapes>
inline size_t RSHash::last_level_probes(const QueryWindow &window, const uint64_t active, const uint32_t w, Probe *probes)
{
    const auto [kmer, kmer_hi, kmer_rc, kmer_rc_hi] = window;
    size_t no_probes = 0;

    // the last level shapes (none: k-mers) and their placements within the query
    const int no_ll_shapes = ll_shapes.size();
    if(no_ll_shapes > 0) {
        const uint64_t ll_active = last_level_active(active);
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
                probes[no_probes++] = {true, static_cast<uint32_t>(i), w, std::min(shape_fwd, shape_rev), shape.w_dist_right, uint64_t{1} + (shape_fwd == shape_rev), 0, 0, 0};
        }
        for(; i < no_ll_shapes; ++i) {
            const Shape64 &shape = ll_shapes[i];
            // the shape values are only extracted when the last level is reached
            const uint64_t shape_fwd = _pext_u64(kmer, shape.w_mask.lo) | (_pext_u64(kmer_hi, shape.w_mask.hi) << shape.w_lo_weight);
            const uint64_t shape_rev = _pext_u64(kmer_rc, shape.w_mask_rev.lo) | (_pext_u64(kmer_rc_hi, shape.w_mask_rev.hi) << shape.w_rev_lo_weight);
            const uint32_t j = 2 * (i - number_symmetric);
            // only the placements within the query (bit 2i forward, 2i+1 reverse of active)
            if((ll_active >> (2*i)) & 1)
                probes[no_probes++] = {false, j, w, shape_fwd, shape.w_dist_right, 1, 0, 0, 0};
            if((ll_active >> (2*i + 1)) & 1)
                probes[no_probes++] = {false, j + 1, w, shape_rev, shape.w_rev_dist_right, 1, 0, 0, 0};
        }
    }
    else
        probes[no_probes++] = {true, 0, w, std::min<uint64_t>(kmer, kmer_rc), 0, 1, 0, 0, 0};

    return no_probes;
}


#endif