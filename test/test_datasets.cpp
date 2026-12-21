// artificial sensitivity datasets: n random reads of length l are written into the text (alternating forward and
// reverse complement, evenly spaced), then copies of the reads with e substitution errors each are written as query
// files, one per error count. a second set of n random reads that is not inserted serves as negative control.
//
// output (prefix -o, default the input file):
//   <prefix>.test.fasta          text with the inserted reads
//   <prefix>.e<e>.reads.fasta    inserted reads with e errors per read, for every -e
//   <prefix>.control.fasta       random reads that are not in the text
//   <prefix>.positions.tsv       where each read was inserted: read index (as in the read files), sequence index,
//                                position in the sequence, strand (+ the read, - its reverse complement)

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <random>
#include <sharg/all.hpp>
#include <seqan3/alphabet/container/bitpacked_sequence.hpp>
#include <seqan3/alphabet/all.hpp>
#include <seqan3/io/sequence_file/all.hpp>
#include <seqan3/io/sequence_file/output.hpp>

using namespace seqan3::literals;


struct cmd_arguments {
    std::filesystem::path i{};
    std::filesystem::path o{};
    uint64_t l{100};
    std::vector<uint64_t> e{};
    uint64_t n{1000000};
    uint64_t seed{42};
};

void initialise_argument_parser(sharg::parser &parser, cmd_arguments &args) {
    parser.add_option(args.i, sharg::config{.short_id = 'i', .long_id = "input", .description = "provide input file"});
    parser.add_option(args.o, sharg::config{.short_id = 'o', .long_id = "output", .description = "output prefix (default: input file)"});
    parser.add_option(args.l, sharg::config{.short_id = 'l', .long_id = "length", .description = "read length"});
    parser.add_option(args.n, sharg::config{.short_id = 'n', .long_id = "number", .description = "number of reads"});
    parser.add_option(args.e, sharg::config{.short_id = 'e', .long_id = "errors", .description = "substitution errors per read, multiple values can be given (default 0..10)"});
    parser.add_option(args.seed, sharg::config{.short_id = 's', .long_id = "seed", .description = "random seed"});
}

int check_arguments(sharg::parser &parser, cmd_arguments &args) {
    if(!parser.is_option_set('i'))
        throw sharg::user_input_error("provide input file.");
    if(args.o.empty())
        args.o = args.i;
    if(args.e.empty())
        for(uint64_t e = 0; e <= 10; e++)
            args.e.push_back(e);
    for(uint64_t e : args.e)
        if(e > args.l)
            throw sharg::user_input_error("more errors than read length.");
    return 0;
}

struct my_traits:seqan3::sequence_file_input_default_traits_dna {
    using sequence_alphabet = seqan3::dna4;
};

using sequence_t = seqan3::bitpacked_sequence<seqan3::dna4>;


size_t load_file(const std::filesystem::path &filepath, std::vector<sequence_t> &output)
{
    size_t length = 0;
    auto stream = seqan3::sequence_file_input<my_traits>{filepath};
    for (auto & record : stream) {
        sequence_t seq;
        seq.assign(record.sequence().begin(), record.sequence().end());
        output.push_back(std::move(seq));
        length += record.sequence().size();
    }
    return length;
}

void print_file(const std::vector<sequence_t> &sequences, const std::filesystem::path &filepath)
{
    seqan3::sequence_file_output fout{filepath};
    size_t i = 0;
    for (auto & record : sequences) {
        std::string id = "seq=" + std::to_string(i++);
        fout.emplace_back(record, id);
    }
}

std::vector<sequence_t> random_dnas(const size_t n, const uint64_t length, std::mt19937_64 &gen)
{
    std::vector<sequence_t> sequences;
    sequences.reserve(n);
    for(size_t j = 0; j < n; j++) {
        sequence_t seq;
        for(uint64_t i = 0; i < length; i++)
            seq.push_back(seqan3::dna4{}.assign_rank(gen() % 4));
        sequences.push_back(std::move(seq));
    }
    return sequences;
}

// the read itself (fwd) or its reverse complement at position of text
void insert_sequence(sequence_t &text, const sequence_t &seq, const uint64_t position, const bool fwd)
{
    const size_t len = seq.size();
    for(size_t i = 0; i < len; i++) {
        if(fwd)
            text[position + i] = seq[i];
        else
            text[position + i] = seqan3::dna4{}.assign_rank(seq[len - 1 - i].to_rank() ^ 0b11);
    }
}

struct Insertion {
    size_t sequence;
    uint64_t position;
    bool fwd;
};

// spreads the reads evenly over the text, skipping sequences that are too short for a read. reads that do not fit
// are dropped, so that only inserted reads are written as queries. returns where each read was inserted.
std::vector<Insertion> insert_reads(std::vector<sequence_t> &text, const size_t text_length, const size_t read_length,
    std::vector<sequence_t> &reads)
{
    std::vector<Insertion> insertions;
    const uint64_t distance = std::max<uint64_t>(text_length / reads.size(), read_length);
    size_t seq_no = 0;
    uint64_t position = 0;
    size_t inserted = 0;
    for(; inserted < reads.size(); inserted++) {
        while(seq_no < text.size() && position + read_length > text[seq_no].size()) {
            seq_no++;
            position = 0;
        }
        if(seq_no == text.size())
            break;
        insert_sequence(text[seq_no], reads[inserted], position, inserted % 2 == 0);
        insertions.push_back({seq_no, position, inserted % 2 == 0});
        position += distance;
    }
    if(inserted < reads.size()) {
        std::cout << "only " << inserted << " of " << reads.size() << " reads fit into the text\n";
        reads.resize(inserted);
    }
    std::cout << "inserted reads: " << inserted << " (forward: " << (inserted + 1) / 2 << ", reverse complement: " << inserted / 2 << ")\n";
    return insertions;
}

void print_insertions(const std::vector<Insertion> &insertions, const std::filesystem::path &filepath)
{
    std::ofstream out(filepath);
    out << "read\tsequence\tposition\tstrand\n";
    for(size_t i = 0; i < insertions.size(); i++)
        out << i << '\t' << insertions[i].sequence << '\t' << insertions[i].position << '\t' << (insertions[i].fwd ? '+' : '-') << '\n';
}

// exactly `errors` substitutions per read at distinct positions, each to one of the three other bases
std::vector<sequence_t> with_errors(std::vector<sequence_t> sequences, const uint64_t errors, std::mt19937_64 &gen)
{
    for (auto &seq : sequences) {
        std::vector<size_t> positions(seq.size());
        for (size_t i = 0; i < positions.size(); i++)
            positions[i] = i;
        // partial Fisher-Yates: the first `errors` positions are a uniform sample
        for (size_t i = 0; i < errors; i++)
            std::swap(positions[i], positions[i + gen() % (positions.size() - i)]);
        for (size_t i = 0; i < errors; i++) {
            const size_t pos = positions[i];
            seq[pos] = seqan3::dna4{}.assign_rank((seq[pos].to_rank() + 1 + gen() % 3) % 4);
        }
    }
    return sequences;
}

int main(int argc, char** argv)
{
    sharg::parser parser{"datasets", argc, argv};
    cmd_arguments args{};
    initialise_argument_parser(parser, args);
    try {
        parser.parse();
        check_arguments(parser, args);
    }
    catch (sharg::parser_error const &ext) {
        std::cerr << "[error] " << ext.what() << '\n';
        return -1;
    }

    std::mt19937_64 gen(args.seed);

    std::cout << "building random sequences...\n";
    std::vector<sequence_t> reads = random_dnas(args.n, args.l, gen);
    const std::vector<sequence_t> control = random_dnas(args.n, args.l, gen);

    std::cout << "loading text...\n";
    std::vector<sequence_t> text;
    const size_t text_length = load_file(args.i, text);

    std::cout << "inserting random sequences into text...\n";
    const std::vector<Insertion> insertions = insert_reads(text, text_length, args.l, reads);
    print_file(text, args.o.string() + ".test.fasta");
    print_insertions(insertions, args.o.string() + ".positions.tsv");
    print_file(control, args.o.string() + ".control.fasta");

    for (uint64_t e : args.e) {
        std::cout << "writing reads with " << e << " errors...\n";
        print_file(with_errors(reads, e, gen), args.o.string() + ".e" + std::to_string(e) + ".reads.fasta");
    }

    return 0;
}
