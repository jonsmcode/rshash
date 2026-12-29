#include <sharg/all.hpp>
#include "rshash.hpp"


std::vector<mask128_t> rand_kmers(const uint64_t n, const uint64_t k)
{
    const mask128_t mask = compute_mask128(2*k);

    std::uniform_int_distribution<uint64_t> distr;
    std::mt19937_64 m_rand(1);
    std::vector<mask128_t> kmers;
    kmers.reserve(n);

    for (uint64_t i = 0; i < n; ++i) {
        const uint64_t kmer_lo = distr(m_rand) & mask.lo;
        const uint64_t kmer_hi = distr(m_rand) & mask.hi;
        kmers.push_back(mask128_t{kmer_lo, kmer_hi});
    }

    return kmers;
}


struct cmd_arguments {
    std::string cmd{};
    std::filesystem::path i{};
    std::filesystem::path q{};
    std::filesystem::path d{};
    uint8_t k{31};
    uint8_t level{2};
    uint8_t m1{18};
    uint8_t m2{21};
    uint8_t m3{23};
    uint16_t t1{64};
    uint16_t t2{64};
    uint16_t t3{64};
    uint16_t t{0};
    bool loc{false};
    bool ht{false};
    bool no_last_level{false};
    bool first{false};
    bool ll_always{false};
    uint64_t max_hits{0};
    bool shift{false};
    unsigned shift_threads{1};
    bool threads{true};
    uint64_t core_limit{3000};
    bool core_bitvectors{false};
    bool core_hash_index{false};
    bool sorted_keys{false};
    bool no_filter{false};
    std::vector<uint64_t> shape{std::numeric_limits<uint64_t>::max()};
    std::vector<uint64_t> ht_shape{};
};

void initialise_argument_parser(sharg::parser &parser, cmd_arguments &args)
{
    parser.add_positional_option(args.cmd, sharg::config{.description = "command options: build, lookup, locate, bench, unique (adds the unique runs for locate --shift to an index)"});
    parser.add_option(args.i, sharg::config{.short_id = 'i', .long_id = "input", .description = "provide input file"});
    parser.add_option(args.q, sharg::config{.short_id = 'q', .long_id = "query", .description = "provide query file"});
    parser.add_option(args.d, sharg::config{.short_id = 'd', .long_id = "dict", .description = "provide dict file"});
    parser.add_option(args.k, sharg::config{.short_id = 'k', .long_id = "k-mer", .description = "k-mer length"});
    parser.add_option(args.level, sharg::config{.long_id = "level", .description = "no level"});
    parser.add_option(args.m1, sharg::config{.long_id = "m1", .description = "minimiser1 length"});
    parser.add_option(args.m2, sharg::config{.long_id = "m2", .description = "minimiser2 length"});
    parser.add_option(args.m3, sharg::config{.long_id = "m3", .description = "minimiser3 length"});
    parser.add_option(args.t1, sharg::config{.long_id = "t1", .description = "threshold1"});
    parser.add_option(args.t2, sharg::config{.long_id = "t2", .description = "threshold2"});
    parser.add_option(args.t3, sharg::config{.long_id = "t3", .description = "threshold3"});
    parser.add_option(args.t, sharg::config{.short_id = 't', .long_id = "threshold", .description = "locate only (needs --loc, the index does not support lookup): only store and locate the k-mers/shapes that occur less than t times in the text (on both strands); 0: all. the minimiser lengths m1..m<level> have to be odd; minimisers occurring >= t times are passed on to the next level, so t > t_i keeps level i unchanged"});
    parser.add_flag(args.loc, sharg::config{.long_id = "loc", .description = "enable locate"});
    parser.add_flag(args.ht, sharg::config{.long_id = "ht", .description = "do not use hashtable on last level"});
    parser.add_flag(args.no_last_level, sharg::config{.long_id = "no-last-level", .description = "do not store the k-mers/shapes with frequent minimisers on all levels (no last level, not exact). locate with shapes and core lists (--core-limit > 0): only the core lists are kept, the shapes of the cores in the tables are dropped"});
    parser.add_flag(args.ll_always, sharg::config{.long_id = "ll-always", .description = "lookup/locate/bench: also look up the last level (hash table shapes) for the windows that are not found on the levels, not only for those whose kernel is frequent on all levels. a window is found if a shape matches at a text window with an infrequent kernel or a hash table shape at a text window with a frequent kernel"});
    parser.add_option(args.max_hits, sharg::config{.long_id = "max-hits", .description = "locate: report no positions of a k-mer/shape window with more than this many, their position lists are not read (skipped windows still count as found); 0: no limit"});
    parser.add_flag(args.shift, sharg::config{.long_id = "shift", .description = "build: also find the unique runs of the text. locate (index with unique runs): do not search the windows that continue the match of the previous window in a unique run"});
    parser.add_option(args.shift_threads, sharg::config{.long_id = "shift-threads", .description = "build --shift, unique: threads to find the unique runs"});
    parser.add_flag(args.first, sharg::config{.long_id = "first", .description = "lookup: stop the search in a query at its first found k-mer/shape"});
    parser.add_option(args.threads, sharg::config{.long_id = "threads", .description = "build the last level with one thread per structure (2 per shape)"});
    parser.add_option(args.core_limit, sharg::config{.long_id = "core-limit", .description = "build with shapes: the cores (the part all shapes share) with frequent minimisers on all levels are stored with lists of their positions (without --loc: of their distinct flanks) if the list has at most this many entries, the shapes of the other cores in hash tables, or with --core-bitvectors in bitvectors (larger, but no list has to be scanned). 0: all shapes in hash tables"});
    parser.add_flag(args.core_bitvectors, sharg::config{.long_id = "core-bitvectors", .description = "build with --loc and shapes: the shapes of the cores without lists (see --core-limit) in bitvectors instead of hash tables (smaller, slower; as in dadafb0)"});
    parser.add_flag(args.core_hash_index, sharg::config{.long_id = "core-hash-index", .description = "build with --loc and shapes: find the lists of the cores with a hash table instead of a bitvector (as in dadafb0)"});
    parser.add_flag(args.sorted_keys, sharg::config{.long_id = "sorted-keys", .description = "build: store the keys of the bitvectors (minimisers of the levels, last level) as they are, not scrambled (slower for repeats, for comparisons)"});
    parser.add_flag(args.no_filter, sharg::config{.long_id = "no-filter", .description = "locate: also look up the last level for minimisers that are not on it (slower, for comparisons)"});
    parser.add_option(args.shape, sharg::config{.long_id = "shape", .description = "shape value. multiple values can be given."});
    parser.add_option(args.ht_shape, sharg::config{.long_id = "ht-shape", .description = "build: shape value for the hash tables of the last level instead of the shapes (k-mers) of the levels, multiple values can be given. a window whose kernel is frequent on all levels is looked up with these shapes, each centred in the window: a length between the kernel length and the window length (k for k-mers) that differs from the window length by an even number. symmetric shapes have one hash table, the others two. not with --ht or -t"});
}

int check_arguments(sharg::parser &parser, cmd_arguments &args) {
    if(!parser.is_option_set('d'))
        throw sharg::user_input_error("provide index file.");
    if(args.cmd == "build") {
        if(!parser.is_option_set('i'))
            throw sharg::user_input_error("provide input file.");
        if(!parser.is_option_set("shape") && args.k > 32)
            throw sharg::user_input_error("k-mers (without shapes) are limited to k <= 32.");
        // no k-mer equals its reverse complement for odd k (a palindromic k-mer would be located twice at its position)
        if(!parser.is_option_set("shape") && args.k % 2 == 0)
            throw sharg::user_input_error("k-mers (without shapes) need an odd k.");
        if(args.t > 0 && !args.loc)
            throw sharg::user_input_error("the k-mer/shape threshold -t is only supported for locate (--loc).");
        // with -t, the minimiser occurrences bound the k-mer/shape frequencies only for odd minimiser lengths
        const uint8_t ms[] = {args.m1, args.m2, args.m3};
        for(int i = 0; args.t > 0 && i < args.level && i < 3; i++)
            if(ms[i] % 2 == 0)
                throw sharg::user_input_error("the k-mer/shape threshold -t needs minimisers of odd length (m" + std::to_string(i + 1) + " = " + std::to_string(ms[i]) + ").");
    }
    else if(args.cmd == "lookup") {
        if(!parser.is_option_set('q'))
            throw sharg::user_input_error("provide query file.");
    }
    else if(args.cmd == "locate") {
        if(!parser.is_option_set('q'))
            throw sharg::user_input_error("provide query file.");
    }
    else if(args.cmd != "bench" && args.cmd != "unique")
        throw sharg::user_input_error("illegal command");
    return 0;
}

struct my_traits:seqan3::sequence_file_input_default_traits_dna {
    using sequence_alphabet = seqan3::dna4;
};


size_t load_file(const std::filesystem::path &filepath,
               std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> &output)
{
    auto stream = seqan3::sequence_file_input<my_traits>{filepath};
    size_t max_length = 0;
    for (auto & record : stream) {
        seqan3::bitpacked_sequence<seqan3::dna4> seq;
        seq.assign(record.sequence().begin(), record.sequence().end());
        output.push_back(std::move(seq));
        max_length = std::max(max_length, record.sequence().size());
    }
    return max_length;
}

// finds the unique runs of the text of an index and stores them with it
int add_unique_runs(const cmd_arguments &args)
{
    std::cout << "finding unique runs...\n";
    RSHash index = RSHash();
    index.load(args.d);
    try {
        index.build_unique_runs(args.shift_threads);
    }
    catch(std::runtime_error const &e) {
        std::cerr << "[ERROR] " << e.what() << '\n';
        return -1;
    }
    // the old index is only replaced by a complete new one
    std::filesystem::path temporary = args.d;
    temporary += ".tmp";
    index.save(temporary);
    std::filesystem::rename(temporary, args.d);
    return 0;
}

int main(int argc, char** argv)
{
    sharg::parser parser{"rsindex", argc, argv};
    cmd_arguments args{};
    initialise_argument_parser(parser, args);
    try {
        parser.parse();
        check_arguments(parser, args);
    }
    catch (sharg::parser_error const &ext) {
        std::cerr << "[PARSER ERROR] " << ext.what() << '\n';
        return -1;
    }

    if(args.cmd == "build")
    {
        std::cout << "loading text...\n";
        std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> text;
        load_file(args.i, text);

        std::cout << "building dict...\n";
        RSHash index;
        if(args.shape[0] == std::numeric_limits<uint64_t>::max())
            index = RSHash(args.k, args.level, args.m1, args.m2, args.m3, args.t1, args.t2, args.t3, args.t, args.loc, !args.ht);
        else {
            const Shapes64 shapes = shape64_create(args.shape);
            index = RSHash(shapes, args.level, args.m1, args.m2, args.m3, args.t1, args.t2, args.t3, args.t, args.loc, !args.ht);
        }
        try {
            index.set_ht_shapes(args.ht_shape);
        }
        catch (std::invalid_argument const &e) {
            std::cerr << "[ERROR] " << e.what() << '\n';
            return -1;
        }
        index.set_parallel_last_level(args.threads);
        index.set_store_last_level(!args.no_last_level);
        index.set_core_limit(args.core_limit);
        index.set_core_bitvectors(args.core_bitvectors);
        index.set_core_bitvector_index(!args.core_hash_index);
        index.set_scramble_keys(!args.sorted_keys);
        index.build(text);
        index.save(args.d);
        if(args.shift)
            return add_unique_runs(args);
    }
    else if(args.cmd == "unique")
        return add_unique_runs(args);
    else if(args.cmd == "lookup")
    {
        std::cout << "loading queries...\n";
        std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> queries;
        load_file(args.q, queries);

        uint64_t kmers = 0;
        uint64_t found = 0;
        uint64_t found_queries = 0;
        uint64_t extensions = 0;
        std::chrono::nanoseconds elapsed;
        RSHash index = RSHash();
        index.load(args.d);
        index.set_ll_always(args.ll_always);
        if(!index.has_lookup()) {
            std::cerr << "index built with the k-mer/shape threshold -t " << index.get_threshold() << " only supports locate\n";
            return -1;
        }
        print_shapes(index.getshapes());
        std::cout << "querying...\n";

        std::chrono::high_resolution_clock::time_point t_start = std::chrono::high_resolution_clock::now();
        if(args.first) {
            for (const auto &query : queries) {
                found_queries += index.first_hit_lookup(query, found, extensions);
                kmers += index.query_windows(query.size());
            }
        }
        else {
            for (const auto &query : queries) {
                found_queries += index.streaming_lookup(query, found, extensions);
                kmers += index.query_windows(query.size());
            }
        }
        std::chrono::high_resolution_clock::time_point t_stop = std::chrono::high_resolution_clock::now();
        elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(t_stop - t_start);
        
        double ns_per_kmer = (double) elapsed.count() / kmers;
        
        std::cout << "==== query report:\n";
        std::cout << "num_kmers = " << kmers << '\n';
        std::cout << "num_reads = " << queries.size() << '\n';
        std::cout << "num_positive_kmers = " << found << " (" << (double) found/kmers*100 << "%)\n";
        std::cout << "time_per_kmer = " << ns_per_kmer << '\n';
        std::cout << "extensions = " << extensions << '\n';
        std::cout << "num_found_queries = " << found_queries << " (" << (double) found_queries/queries.size()*100 << "%)\n";
        std::cout << "time_per_read = " << (double) elapsed.count() / queries.size() << '\n';
        std::cout << "first_hit = " << args.first << '\n';
    }
    else if(args.cmd == "locate")
    {
        std::cout << "loading queries...\n";
        std::vector<seqan3::bitpacked_sequence<seqan3::dna4>> queries;
        const size_t max_query_length = load_file(args.q, queries);

        std::chrono::nanoseconds elapsed;
        size_t kmers = 0;

        std::cout << "loading dict...\n";
        RSHash index = RSHash();
        index.load(args.d);
        index.set_ll_always(args.ll_always);

        if(!index.has_locate()) {
            std::cerr << "index does not support locate\n";
            return -1;
        }

        if(args.no_filter)
            index.disable_last_level_filter();
        if(args.max_hits > 0)
            index.set_max_hits(args.max_hits);

        if(args.shift && (!index.has_unique_runs() || args.ll_always)) {
            std::cerr << "--shift needs an index with unique runs (build --shift, unique) and cannot be combined with --ll-always\n";
            return -1;
        }

        std::cout << "locating...\n";
        uint64_t found_positions = 0;
        uint64_t found_kmers = 0;
        uint64_t found_queries = 0;
        // const size_t max_kmer_freq = 1000000;
        std::vector<uint64_t> positions;
        // positions.reserve(max_query_length*max_kmer_freq);
        std::chrono::high_resolution_clock::time_point t_start = std::chrono::high_resolution_clock::now();
        for (const auto &query : queries) {
            found_queries += args.shift ? index.locate_shift(query, positions, found_kmers, found_positions)
                                        : index.streaming_locate(query, positions, found_kmers, found_positions);
            kmers += index.query_windows(query.size());
            // positions.clear();
        }
        std::chrono::high_resolution_clock::time_point t_stop = std::chrono::high_resolution_clock::now();
        elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(t_stop - t_start);
        
        double ns_per_kmer = (double) elapsed.count() / kmers;
        
        std::cout << "==== query report:\n";
        std::cout << "num_kmers = " << kmers << '\n';
        std::cout << "num_reads = " << queries.size() << '\n';
        std::cout << "num_positive_kmers = " << found_kmers << " (" << (double) found_kmers/kmers*100 << "%)\n";
        std::cout << "num_positions = " << found_positions << '\n';
        if(args.shift)
            std::cout << "num_shifted_kmers = " << index.no_shifted_windows() << '\n';
        if(args.max_hits > 0)
            std::cout << "num_skipped_kmers = " << index.no_skipped_windows() << '\n';
        std::cout << "time_per_kmer = " << ns_per_kmer << '\n';
        std::cout << "num_found_queries = " << found_queries << " (" << (double) found_queries/queries.size()*100 << "%)\n";
    }
    else if(args.cmd == "bench")
    {
        std::cout << "loading dict...\n";
        uint64_t found = 0;
        double ns_per_kmer;
        const int rounds = 5;
        std::vector<mask128_t> kmers;

        RSHash index = RSHash();
        index.load(args.d);
        index.set_ll_always(args.ll_always);

        double error = 0.0;
        std::vector<double> times;
        double lookup_time_sum = 0.0;
        int round = 0;
        std::chrono::high_resolution_clock::time_point t_start, t_stop;
        std::chrono::nanoseconds elapsed;

        // an index with a k-mer/shape threshold only supports locate
        if(index.has_lookup()) {
            std::cout << "bench pos lookup...\n";

            while((round < 10 || error/round > 0.05 * (lookup_time_sum/round)) && round <= 50) {
                kmers = index.rand_text_kmers(1000000);
                t_start = std::chrono::high_resolution_clock::now();
                found = index.lookup(kmers);
                t_stop = std::chrono::high_resolution_clock::now();
                elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(t_stop - t_start);
                ns_per_kmer = (double) elapsed.count() / kmers.size();
                lookup_time_sum += ns_per_kmer;
                round++;
                error += std::abs((lookup_time_sum/round) - ns_per_kmer);
                times.push_back(ns_per_kmer);
                std::cout << "round " << round << " found " << found << " time per kmer: " << ns_per_kmer << ", avg: " << (lookup_time_sum/round) << ", error: " << error/round << '\n';
            }

            std::cout << "==== positive lookup:\n";
            std::cout << "num_kmers = " << kmers.size() << '\n';
            std::cout << "num_positive_kmers = " << found << " (" << (double) found/kmers.size()*100 << "%)\n";
            // std::cout << "pos_time_per_kmer = " << lookup_time_sum/round << '\n';
            std::cout << "pos_time_per_kmer = " << std::accumulate(times.begin(), times.end(), 0.0) / times.size() << '\n';
            std::cout << "pos_time_per_kmer_variance = " << std::sqrt(std::accumulate(times.begin(), times.end(), 0.0, [&](double acc, double x) { return acc + (x - (lookup_time_sum/round)) * (x - (lookup_time_sum/round)); }) / times.size()) << '\n';

            std::cout << "bench neg lookup...\n";
            round = 0;
            error = 0.0;
            lookup_time_sum = 0.0;
            times.clear();

            while((round < 10 || error/round > 0.05 * (lookup_time_sum/round)) && round <= 50) {
                kmers = rand_kmers(1000000, index.getk());
                t_start = std::chrono::high_resolution_clock::now();
                found = index.lookup(kmers);
                t_stop = std::chrono::high_resolution_clock::now();
                elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(t_stop - t_start);
                ns_per_kmer = (double) elapsed.count() / kmers.size();
                lookup_time_sum += ns_per_kmer;
                round++;
                error += std::abs((lookup_time_sum/round) - ns_per_kmer);
                times.push_back(ns_per_kmer);
                std::cout << "round " << round << " time per kmer: " << ns_per_kmer << ", avg: " << (lookup_time_sum/round) << ", error: " << error/round << '\n';
            }

            std::cout << "==== negative lookup:\n";
            std::cout << "num_kmers = " << kmers.size() << '\n';
            std::cout << "num_negative_kmers = " << found << " (" << (double) found/kmers.size()*100 << "%)\n";
            // std::cout << "neg_time_per_kmer = " << ns_per_kmer << '\n';
            std::cout << "neg_time_per_kmer = " << std::accumulate(times.begin(), times.end(), 0.0) / times.size() << '\n';
            std::cout << "neg_time_per_kmer_variance = " << std::sqrt(std::accumulate(times.begin(), times.end(), 0.0, [&](double acc, double x) { return acc + (x - (lookup_time_sum/round)) * (x - (lookup_time_sum/round)) ; }) / times.size()) << '\n';
        }

        if(index.has_locate()) {
            std::vector<uint64_t> positions;
            uint64_t no_positions = 0;

            for(const bool positive : {true, false}) {
                std::cout << "bench " << (positive ? "pos" : "neg") << " locate...\n";
                round = 0;
                error = 0.0;
                lookup_time_sum = 0.0;
                times.clear();

                while((round < 10 || error/round > 0.05 * (lookup_time_sum/round)) && round <= 50) {
                    kmers = positive ? index.rand_text_kmers(1000000) : rand_kmers(1000000, index.getk());
                    no_positions = 0;
                    t_start = std::chrono::high_resolution_clock::now();
                    found = index.locate(kmers, positions, no_positions);
                    t_stop = std::chrono::high_resolution_clock::now();
                    elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(t_stop - t_start);
                    ns_per_kmer = (double) elapsed.count() / kmers.size();
                    lookup_time_sum += ns_per_kmer;
                    round++;
                    error += std::abs((lookup_time_sum/round) - ns_per_kmer);
                    times.push_back(ns_per_kmer);
                    std::cout << "round " << round << " found " << found << " positions " << no_positions << " time per kmer: " << ns_per_kmer << ", avg: " << (lookup_time_sum/round) << ", error: " << error/round << '\n';
                }

                const std::string prefix = positive ? "pos" : "neg";
                std::cout << "==== " << (positive ? "positive" : "negative") << " locate:\n";
                std::cout << "num_kmers = " << kmers.size() << '\n';
                std::cout << "num_" << (positive ? "positive" : "negative") << "_kmers = " << found << " (" << (double) found/kmers.size()*100 << "%)\n";
                std::cout << "num_positions = " << no_positions << '\n';
                std::cout << prefix << "_locate_time_per_kmer = " << std::accumulate(times.begin(), times.end(), 0.0) / times.size() << '\n';
                std::cout << prefix << "_locate_time_per_kmer_variance = " << std::sqrt(std::accumulate(times.begin(), times.end(), 0.0, [&](double acc, double x) { return acc + (x - (lookup_time_sum/round)) * (x - (lookup_time_sum/round)); }) / times.size()) << '\n';
            }
        }
    }
 
    return 0;
}

