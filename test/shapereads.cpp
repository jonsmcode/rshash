// read sensitivity of shape sets that rshash cannot index (aligned shape window > 64 bases, e.g. shapes without a long
// common run): a read counts as found if any shape occurrence of the read (forward: the shape on the read, reverse:
// the mirrored shape on its reverse complement) is a shape occurrence of the text. this is the found-read semantics of
// rshash lookup --first and of test/hashtable (every placement within the read is used), but the shapes are looked
// up one at a time without the common window, so any shape of length <= 64 and weight <= 32 works.
//
// the structures (forward and reverse values of every shape) are built and queried one after the other, so only one
// hash set is in memory at a time. output per query file in the format of rshash lookup (num_reads, num_found_queries).

#include <sharg/all.hpp>
#include <seqan3/io/sequence_file/all.hpp>
#include <seqan3/alphabet/container/bitpacked_sequence.hpp>
#include "../source/kmer_view.hpp"
#include "../source/shape.hpp"
#include <gtl/phmap.hpp>
#include <chrono>

struct cmd_arguments {
    std::filesystem::path i{};
    std::vector<std::filesystem::path> q{};
    std::vector<uint64_t> shapes{};
};

struct my_traits : seqan3::sequence_file_input_default_traits_dna {
    using sequence_alphabet = seqan3::dna4;
};

using sequences_t = std::vector<seqan3::bitpacked_sequence<seqan3::dna4>>;

static void load_file(const std::filesystem::path &filepath, sequences_t &output)
{
    auto stream = seqan3::sequence_file_input<my_traits>{filepath};
    for (auto &record : stream) {
        seqan3::bitpacked_sequence<seqan3::dna4> seq;
        seq.assign(record.sequence().begin(), record.sequence().end());
        output.push_back(std::move(seq));
    }
}

// the forward (rev = false) or reverse (mirrored shape) value of a window of shape.length
static inline uint64_t key(const rshash::kmerview_result &window, const Shape64 &shape, const bool rev, const bool rc)
{
    const uint64_t lo = rc ? window.value_rev : window.value, hi = rc ? window.value_rev_hi : window.value_hi;
    return rev ? _pext_u64(lo, shape.mask_rev.lo) | (_pext_u64(hi, shape.mask_rev.hi) << shape.rev_lo_weight)
               : _pext_u64(lo, shape.mask.lo) | (_pext_u64(hi, shape.mask.hi) << shape.lo_weight);
}

int main(int argc, char **argv)
{
    sharg::parser parser{"shapereads", argc, argv};
    cmd_arguments args{};
    parser.add_option(args.i, sharg::config{.short_id = 'i', .long_id = "input", .description = "text (genome) file", .required = true});
    parser.add_option(args.q, sharg::config{.short_id = 'q', .long_id = "query", .description = "query file(s)", .required = true});
    parser.add_option(args.shapes, sharg::config{.long_id = "shapes", .description = "shape values", .required = true});
    try {
        parser.parse();
    }
    catch (sharg::parser_error const &ext) {
        std::cerr << "[Error] " << ext.what() << '\n';
        return -1;
    }

    std::vector<Shape64> shapes;
    for (const uint64_t value : args.shapes) {
        if (std::bit_width(value) > 64 || std::popcount(value) > 32) {
            std::cerr << "shape " << value << ": length <= 64 and weight <= 32 required\n";
            return -1;
        }
        shapes.push_back(shape64_create(value));
    }

    const auto t_start = std::chrono::steady_clock::now();
    std::cout << "loading text...\n";
    sequences_t text;
    load_file(args.i, text);
    uint64_t text_length = 0;
    for (auto &s : text)
        text_length += s.size();

    std::cout << "loading queries...\n";
    std::vector<sequences_t> queries(args.q.size());
    std::vector<std::vector<uint8_t>> found(args.q.size());
    for (size_t f = 0; f < args.q.size(); f++) {
        load_file(args.q[f], queries[f]);
        found[f].assign(queries[f].size(), 0);
    }

    for (const Shape64 &shape : shapes) {
        for (const bool rev : {false, true}) {
            std::cout << "shape " << shape.value << (rev ? " reverse" : " forward") << "..." << std::endl;
            gtl::flat_hash_set<uint64_t> ht;
            ht.reserve(text_length);
            for (auto &sequence : text)
                for (auto &&window : sequence | rshash::views::kmer_view({.window_size = shape.length}))
                    ht.insert(key(window, shape, rev, false));
            for (size_t f = 0; f < args.q.size(); f++) {
                for (size_t r = 0; r < queries[f].size(); r++) {
                    if (found[f][r])
                        continue;
                    for (auto &&window : queries[f][r] | rshash::views::kmer_view({.window_size = shape.length})) {
                        // forward: the shape on the read, reverse: the mirrored shape on its reverse complement
                        if (ht.contains(key(window, shape, rev, rev))) {
                            found[f][r] = 1;
                            break;
                        }
                    }
                }
            }
        }
    }

    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    for (size_t f = 0; f < args.q.size(); f++) {
        const uint64_t n = std::accumulate(found[f].begin(), found[f].end(), uint64_t{0});
        std::cout << "==== query report: " << args.q[f].string() << '\n';
        std::cout << "num_reads = " << queries[f].size() << '\n';
        std::cout << "num_found_queries = " << n << " (" << (double) n / queries[f].size() * 100 << "%)\n";
        std::cout << "==== end query report\n";
    }
    std::cout << "total_time = " << seconds << '\n';
    return 0;
}
