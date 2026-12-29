// Elias-Fano bitvectors against hash tables for the key sets of an index and for artificial ones
//   key_sets dump <index> <prefix>                 writes every key set to <prefix>.<name>.<bits>.keys (sorted 64-bit integers)
//   key_sets bench <label> <file.keys> <bits>      a stored key set
//   key_sets uniform <label> <n> <bits>            n distinct random keys
//   key_sets minimum <label> <n> <bits> <w>        n distinct keys, each the smallest of w random ones (like minimisers)
// csv: label, structure, keys, bits of the universe, bits per key, ns per lookup (one by one: present, absent and similar
// to a key, absent and random; the same in batches of 32), and for the bitvectors the low bits per key, the mean size of
// the bucket of a key, the fraction of keys in buckets of more than 8 keys, the largest bucket, the fraction of empty ones
#include "rshash.hpp"
#include <fstream>
#include <random>

using Clock = std::chrono::steady_clock;

struct Bitvector {
    ScrambledSet set;
    Bitvector(const std::vector<uint64_t> &keys, const uint64_t universe, const Scramble f) : set(keys, universe, f) {}
    void prefetch(const uint64_t x) const { set.prefetch(x); }
    void prefetch2(const uint64_t x) const { set.prefetch_bucket(x); }
    uint64_t find(const uint64_t x) { uint64_t rank; return set.contains(x, rank) ? rank + 1 : 0; }
    double bits() { return set.bitCount(); }
};

struct HashTable {
    gtl::flat_hash_map<uint64_t, uint32_t> map;
    HashTable(const std::vector<uint64_t> &keys) {
        map.reserve(keys.size());
        for(size_t i = 0; i < keys.size(); i++) map.emplace(keys[i], i);
    }
    void prefetch(const uint64_t x) const { map.prefetch(x); }
    void prefetch2(const uint64_t) const {}
    uint64_t find(const uint64_t x) { const auto it = map.find(x); return it == map.end() ? 0 : it->second + 1; }
    double bits() { return 8.0 * map.capacity() * (sizeof(std::pair<uint64_t, uint32_t>) + 1); }
};

template<bool batched, typename S>
double time_lookups(S &s, const std::vector<uint64_t> &queries, uint64_t &found)
{
    std::vector<double> times;
    for(int round = 0; round < 5; round++) {
        uint64_t sum = 0;
        found = 0;
        const auto start = Clock::now();
        if constexpr (batched) {
            for(size_t i = 0; i + 32 <= queries.size(); i += 32) {
                for(size_t j = i; j < i + 32; j++) s.prefetch(queries[j]);
                for(size_t j = i; j < i + 32; j++) s.prefetch2(queries[j]);
                for(size_t j = i; j < i + 32; j++) { const uint64_t r = s.find(queries[j]); found += r != 0; sum += r; }
            }
        }
        else
            for(const uint64_t q : queries) { const uint64_t r = s.find(q); found += r != 0; sum += r; }
        do_not_optimize(sum);
        times.push_back(std::chrono::duration<double, std::nano>(Clock::now() - start).count() / queries.size());
    }
    std::sort(times.begin(), times.end());
    return times[times.size() / 2];
}

void report(const std::string &label, const std::vector<uint64_t> &keys, const unsigned bits, const bool level)
{
    if(keys.empty()) return;
    constexpr size_t no_queries = size_t{1} << 21;
    std::mt19937_64 random(1);
    const uint64_t mask = bits >= 64 ? ~uint64_t{0} : (uint64_t{1} << bits) - 1;
    auto stored = [&](const uint64_t x) { return std::binary_search(keys.begin(), keys.end(), x); };
    std::vector<uint64_t> queries[3];
    for(size_t i = 0; i < no_queries; i++) {
        queries[0].push_back(keys[random() % keys.size()]);
        uint64_t x;
        int tries = 0;
        do x = keys[random() % keys.size()] ^ ((random() % 3 + 1) << (2 * (random() % (bits / 2)))); while(stored(x) && ++tries < 100);
        queries[1].push_back(x);
        tries = 0;
        do x = random() & mask; while(stored(x) && ++tries < 100);
        queries[2].push_back(x);
    }
    auto run = [&](const std::string &name, auto &s, const std::string &buckets) {
        std::cout << label << ',' << name << ',' << keys.size() << ',' << bits << ',' << s.bits() / keys.size();
        for(const bool batched : {false, true})
            for(int q = 0; q < 3; q++) {
                uint64_t found;
                std::cout << ',' << (batched ? time_lookups<true>(s, queries[q], found) : time_lookups<false>(s, queries[q], found));
                if(q == 0 && found != no_queries) { std::cerr << "KEYS MISSING " << label << ' ' << name << '\n'; std::exit(1); }
            }
        std::cout << ',' << buckets << std::endl;
    };
    for(const bool scrambled : {false, true}) {
        const Scramble f = scrambled ? Scramble(bits) : Scramble();
        std::vector<uint64_t> stored_keys(keys);
        if(scrambled) {
            for(auto &key : stored_keys) key = f(key);
            std::sort(stored_keys.begin(), stored_keys.end());
        }
        const uint64_t universe = level ? mask + 1 : stored_keys.back() + 1;
        // the buckets: keys with the same high bits (as EliasFano)
        const unsigned low = universe / keys.size() == 0 ? 0 : std::bit_width(universe / keys.size()) - 1;
        double squares = 0, in_long = 0; uint64_t largest = 0, used = 0;
        for(size_t i = 0, j; i < stored_keys.size(); i = j) {
            for(j = i; j < stored_keys.size() && stored_keys[j] >> low == stored_keys[i] >> low; j++);
            const double n = j - i;
            squares += n * n; in_long += n > 8 ? n : 0; largest = std::max<uint64_t>(largest, j - i); used++;
        }
        std::ostringstream buckets;
        buckets << low << ',' << squares / keys.size() << ',' << in_long / keys.size() << ',' << largest << ',' << 1 - (double) used / ((universe >> low) + 1);
        Bitvector s(stored_keys, universe, f);
        run(scrambled ? "ef-scrambled" : "ef", s, buckets.str());
    }
    HashTable s(keys);
    run("hash", s, ",,,,");
}

int main(int argc, char **argv)
{
    const std::vector<std::string> a(argv + 1, argv + argc);
    if(a.size() == 3 && a[0] == "dump") {
        RSHash index;
        index.load(a[1]);
        index.for_each_key_set([&](const std::string &name, const unsigned bits, std::vector<uint64_t> keys) {
            std::sort(keys.begin(), keys.end());
            std::ofstream out(a[2] + "." + name + "." + std::to_string(bits) + ".keys", std::ios::binary);
            out.write(reinterpret_cast<const char*>(keys.data()), 8 * keys.size());
            std::cout << name << ' ' << bits << ' ' << keys.size() << '\n';
        });
        return 0;
    }
    if(a.size() == 4 && a[0] == "bench") {
        std::ifstream in(a[2], std::ios::binary | std::ios::ate);
        std::vector<uint64_t> keys(in.tellg() / 8);
        in.seekg(0);
        in.read(reinterpret_cast<char*>(keys.data()), 8 * keys.size());
        report(a[1], keys, std::stoul(a[3]), a[2].find("minimisers") != std::string::npos);
        return 0;
    }
    if(a.size() >= 4 && (a[0] == "uniform" || a[0] == "minimum")) {
        const size_t n = std::stoull(a[2]);
        const unsigned bits = std::stoul(a[3]);
        const int w = a[0] == "minimum" ? std::stoi(a[4]) : 1;
        const uint64_t mask = bits >= 64 ? ~uint64_t{0} : (uint64_t{1} << bits) - 1;
        std::mt19937_64 random(7);
        std::vector<uint64_t> keys;
        while(keys.size() < n) {
            while(keys.size() < n + n / 50 + 16) {
                uint64_t x = random() & mask;
                for(int i = 1; i < w; i++) x = std::min(x, random() & mask);
                keys.push_back(x);
            }
            std::sort(keys.begin(), keys.end());
            keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
        }
        // n of them, evenly spaced
        std::vector<uint64_t> chosen;
        for(size_t i = 0; i < n; i++) chosen.push_back(keys[(unsigned __int128) i * keys.size() / n]);
        report(a[1], chosen, bits, a[0] == "minimum");
        return 0;
    }
    std::cerr << "see the top of test/key_sets.cpp\n";
    return 1;
}
