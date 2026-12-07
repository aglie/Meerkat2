// Batch gzip/gunzip for detector frames, with the compression knobs exposed.
//
// Frame directories are routinely kept archived one file at a time as .cbf.gz, and meerkat2 now
// reads that form directly. This tool produces it. It exists rather than a shell loop over gzip(1)
// for three reasons: it compresses many files in parallel, it verifies every archive by inflating
// it and comparing against the original before anything is deleted, and it exposes zlib's level
// and strategy so the speed/size tradeoff can be chosen deliberately -- `--benchmark` measures that
// tradeoff on a sample of the actual data instead of guessing.
//
// The default level is 1, chosen for warm data -- frames still being indexed, integrated and
// reconstructed. On detector frames level 1 runs at a few hundred MB/s and already gives most of
// the size gzip can, so compressing a working directory costs little more than the I/O. Level 6 is
// the one to pass when a dataset is being put away for good: it is around five percentage points
// smaller for roughly ten times the compression time, which is a poor trade while the data is in
// use and a good one once it is written once and read rarely. `--benchmark` reports the tradeoff
// on the actual frames rather than leaving it to be guessed.
//
// Frames are gzipped whole and byte for byte, so decompressing an archive reproduces the original
// file exactly; nothing here re-encodes the CBF itself.
//
// usage: meerkat2-gzip [options] <file|directory> ...
//        meerkat2-gzip [options] --template "frames/img_?????.cbf" --first 1 --last 3600

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include <zlib.h>

#include "misc.h"

using namespace std;
namespace fs = std::filesystem;

namespace {

const size_t CHUNK = 1 << 18;
const string GZ_SUFFIX = ".gz";

bool has_gz_suffix(const string& name) {
    return name.size() > GZ_SUFFIX.size() &&
           name.compare(name.size() - GZ_SUFFIX.size(), GZ_SUFFIX.size(), GZ_SUFFIX) == 0;
}

struct Options {
    // 1 rather than zlib's own default of 6: the common case is warm data, where the time costs
    // more than the last few percent of size. See the note at the top of the file.
    int level = 1;
    int strategy = Z_DEFAULT_STRATEGY;
    size_t threads = 0;                  // 0 means "decide from the hardware"
    bool decompress = false;
    bool remove_input = false;
    bool force = false;
    bool verify = true;
    bool benchmark = false;
    bool dry_run = false;
    bool quiet = false;
    bool all_files = false;
};

// ---------------------------------------------------------------------------------------------
// zlib wrappers
// ---------------------------------------------------------------------------------------------

// 15 window bits selects the maximum window; +16 asks deflate for a gzip wrapper (so the output is
// what gzip(1) writes), and +32 on the inflate side auto-detects gzip or zlib framing.
const int GZIP_WINDOW_BITS = 15 + 16;
const int AUTODETECT_WINDOW_BITS = 15 + 32;

void check_fits_in_uint(size_t size, const string& what) {
    // avail_in/avail_out are 32 bit, and feeding a larger buffer in one go would silently
    // truncate. No detector frame comes close, but a mistyped argument might.
    if (size > size_t(numeric_limits<uInt>::max()))
        throw runtime_error(what + " is larger than 4 GB, which this tool does not handle");
}

vector<uint8_t> gzip_compress(const vector<uint8_t>& in, int level, int strategy) {
    check_fits_in_uint(in.size(), "input");

    z_stream zs{};
    if (deflateInit2(&zs, level, Z_DEFLATED, GZIP_WINDOW_BITS, 8, strategy) != Z_OK)
        throw runtime_error("could not initialise the deflate stream");

    vector<uint8_t> out(size_t(deflateBound(&zs, uLong(in.size()))) + 64);
    check_fits_in_uint(out.size(), "output");

    zs.next_in = const_cast<Bytef*>(in.data());
    zs.avail_in = uInt(in.size());
    zs.next_out = out.data();
    zs.avail_out = uInt(out.size());

    const int rc = deflate(&zs, Z_FINISH);
    const size_t produced = size_t(zs.total_out);
    deflateEnd(&zs);

    if (rc != Z_STREAM_END)
        throw runtime_error("deflate failed");

    out.resize(produced);
    return out;
}

vector<uint8_t> gzip_decompress(const vector<uint8_t>& in) {
    check_fits_in_uint(in.size(), "input");

    z_stream zs{};
    if (inflateInit2(&zs, AUTODETECT_WINDOW_BITS) != Z_OK)
        throw runtime_error("could not initialise the inflate stream");

    zs.next_in = const_cast<Bytef*>(in.data());
    zs.avail_in = uInt(in.size());

    vector<uint8_t> out;
    vector<uint8_t> chunk(CHUNK);
    int rc = Z_OK;
    do {
        zs.next_out = chunk.data();
        zs.avail_out = uInt(chunk.size());

        rc = inflate(&zs, Z_NO_FLUSH);
        // Z_BUF_ERROR here means the input ran out mid-stream, i.e. a truncated archive.
        if (rc != Z_OK && rc != Z_STREAM_END) {
            const string msg = zs.msg != nullptr ? zs.msg : "corrupt or truncated stream";
            inflateEnd(&zs);
            throw runtime_error("inflate failed: " + msg);
        }

        out.insert(out.end(), chunk.begin(), chunk.begin() + (chunk.size() - zs.avail_out));
    } while (rc != Z_STREAM_END);

    inflateEnd(&zs);
    return out;
}

// ---------------------------------------------------------------------------------------------
// file helpers
// ---------------------------------------------------------------------------------------------

vector<uint8_t> read_whole_file(const string& filename) {
    ifstream in(filename, ios::binary);
    if (!in)
        throw FileNotFound(filename);

    vector<uint8_t> bytes((istreambuf_iterator<char>(in)), istreambuf_iterator<char>());
    if (in.bad())
        throw runtime_error("could not read " + filename);

    return bytes;
}

// Written to a neighbouring temporary and renamed into place, so that an interrupted run can never
// leave a half-written archive sitting next to a deleted original.
void write_whole_file_atomically(const string& filename, const vector<uint8_t>& bytes) {
    const string temporary = filename + ".part";
    {
        ofstream out(temporary, ios::binary | ios::trunc);
        if (!out)
            throw runtime_error("could not open " + temporary + " for writing");

        out.write(reinterpret_cast<const char*>(bytes.data()), streamsize(bytes.size()));
        out.close();
        if (!out) {
            error_code ignored;
            fs::remove(temporary, ignored);
            throw runtime_error("could not write " + temporary + " (disk full?)");
        }
    }
    error_code ec;
    fs::rename(temporary, filename, ec);
    if (ec) {
        error_code ignored;
        fs::remove(temporary, ignored);
        throw runtime_error("could not rename " + temporary + " to " + filename + ": " + ec.message());
    }
}

string output_name_for(const string& input, const Options& opt) {
    if (opt.decompress) {
        if (!has_gz_suffix(input))
            throw runtime_error(input + " does not end in .gz");
        return input.substr(0, input.size() - GZ_SUFFIX.size());
    }
    return input + GZ_SUFFIX;
}

// ---------------------------------------------------------------------------------------------
// collecting the work
// ---------------------------------------------------------------------------------------------

bool is_candidate(const fs::path& path, const Options& opt) {
    const string name = path.filename().string();
    // Skip our own interrupted leftovers, and anything already in the state being asked for.
    if (name.size() > 5 && name.compare(name.size() - 5, 5, ".part") == 0)
        return false;

    if (opt.decompress ? !has_gz_suffix(name) : has_gz_suffix(name))
        return false;

    // Frame directories often sit next to the processing files -- XDS.INP, the .LP logs, an
    // XPARM. Sweeping those up along with the frames is not what anyone pointing this at a
    // directory means, so a directory scan takes CBF frames only unless told otherwise. A file
    // named on the command line is always taken as given.
    if (opt.all_files)
        return true;

    const string frame = opt.decompress ? name.substr(0, name.size() - GZ_SUFFIX.size()) : name;
    return frame.size() > 4 && frame.compare(frame.size() - 4, 4, ".cbf") == 0;
}

void collect_from_path(const string& argument, const Options& opt, vector<string>& files) {
    fs::path path(argument);
    error_code ec;

    if (fs::is_directory(path, ec)) {
        vector<string> found;
        for (const auto& entry : fs::recursive_directory_iterator(path, ec))
            if (entry.is_regular_file(ec) && is_candidate(entry.path(), opt))
                found.push_back(entry.path().string());

        // Directory iteration order is unspecified; sorting makes the log readable and makes the
        // benchmark sample the same files every time.
        sort(found.begin(), found.end());
        files.insert(files.end(), found.begin(), found.end());
        return;
    }

    if (!fs::exists(path, ec))
        throw FileNotFound(argument);

    files.push_back(argument);
}

void collect_from_template(const string& tmpl, int first, int last, int increment,
                           const Options& opt, vector<string>& files) {
    for (int i = first; i <= last; i += increment) {
        // resolve_data_filename is the same lookup the reconstruction uses, so a template naming
        // plain .cbf frames still finds them once they have been archived, and the other way round.
        const string resolved = resolve_data_filename(format_template(tmpl, size_t(i)));
        if (resolved.empty())
            throw FileNotFound(format_template(tmpl, size_t(i)));

        // The name came from the template the user wrote, so it is not filtered further; it only
        // has to be in the state this run converts from.
        if (opt.decompress == has_gz_suffix(resolved))
            files.push_back(resolved);
    }
}

// ---------------------------------------------------------------------------------------------
// the work itself
// ---------------------------------------------------------------------------------------------

struct Totals {
    atomic<size_t> files_done{0};
    atomic<size_t> files_skipped{0};
    atomic<size_t> files_failed{0};
    atomic<uint64_t> bytes_in{0};
    atomic<uint64_t> bytes_out{0};
};

mutex output_mutex;

void say(const string& line) {
    lock_guard<mutex> lock(output_mutex);
    cout << line << endl;
}

void process_one(const string& input, const Options& opt, Totals& totals) {
    const string output = output_name_for(input, opt);

    if (fs::exists(fs::path(output)) && !opt.force) {
        totals.files_skipped++;
        if (!opt.quiet)
            say("skipping " + input + ": " + output + " already exists (use --force to overwrite)");
        return;
    }

    const vector<uint8_t> in = read_whole_file(input);
    const vector<uint8_t> out = opt.decompress ? gzip_decompress(in)
                                               : gzip_compress(in, opt.level, opt.strategy);

    // Verifying before any original can be removed is the whole reason to prefer this over a shell
    // loop: a silently corrupt archive of data that took days of beamtime is not recoverable.
    //
    // Only the compressing direction needs the comparison. Unpacking is already checked, because
    // inflate validates the CRC32 and the length that gzip stores in the trailer, and would have
    // thrown above had either disagreed.
    if (opt.verify && !opt.decompress && gzip_decompress(out) != in)
        throw runtime_error("verification failed: decompressing the archive did not reproduce the "
                            "original bytes");

    totals.bytes_in += in.size();
    totals.bytes_out += out.size();

    if (opt.dry_run) {
        totals.files_done++;
        if (!opt.quiet)
            say("would write " + output + " (" + to_string(in.size()) + " -> " + to_string(out.size()) + " bytes)");
        return;
    }

    write_whole_file_atomically(output, out);

    if (opt.remove_input) {
        error_code ec;
        fs::remove(fs::path(input), ec);
        if (ec)
            say("warning: wrote " + output + " but could not remove " + input + ": " + ec.message());
    }

    totals.files_done++;
    if (!opt.quiet) {
        ostringstream line;
        line << output << "  ";
        if (opt.decompress)
            line << "restored " << out.size() << " bytes";
        else
            line << fixed << setprecision(1)
                 << (in.empty() ? 0.0 : 100.0 * double(out.size()) / double(in.size())) << "% of original";
        say(line.str());
    }
}

// Runs `job` over every index of `files` on `threads` workers. Frames are independent, and the
// work is CPU bound in deflate, so a plain index handed out atomically keeps every core busy
// regardless of how much the individual files differ in size.
void run_in_parallel(size_t count, size_t threads, const function<void(size_t)>& job) {
    threads = max<size_t>(1, min(threads, count));
    atomic<size_t> next{0};

    vector<thread> workers;
    workers.reserve(threads);
    for (size_t t = 0; t < threads; ++t)
        workers.emplace_back([&next, count, &job]() {
            for (size_t i = next++; i < count; i = next++)
                job(i);
        });

    for (auto& worker : workers)
        worker.join();
}

// ---------------------------------------------------------------------------------------------
// benchmark
// ---------------------------------------------------------------------------------------------

void run_benchmark(const vector<string>& files, const Options& opt, size_t threads) {
    const size_t sample_size = min<size_t>(files.size(), 16);
    if (!opt.quiet)
        cout << "Benchmarking " << sample_size << " file(s) on " << threads << " thread(s)." << endl
             << "Each level compresses the whole sample; times are wall clock for the sample." << endl << endl;

    vector<vector<uint8_t>> sample(sample_size);
    uint64_t raw_bytes = 0;
    for (size_t i = 0; i < sample_size; ++i) {
        sample[i] = read_whole_file(files[i]);
        raw_bytes += sample[i].size();
    }

    cout << setw(6) << "level" << setw(14) << "size" << setw(12) << "of original"
         << setw(12) << "seconds" << setw(14) << "MB/s in" << endl;
    cout << string(58, '-') << endl;

    for (int level = 0; level <= 9; ++level) {
        atomic<uint64_t> total_out{0};
        const auto started = chrono::steady_clock::now();

        run_in_parallel(sample.size(), threads, [&](size_t i) {
            total_out += gzip_compress(sample[i], level, opt.strategy).size();
        });

        const double seconds = chrono::duration<double>(chrono::steady_clock::now() - started).count();
        const double percent = raw_bytes == 0 ? 0.0 : 100.0 * double(total_out) / double(raw_bytes);
        const double mb_per_second = seconds > 0 ? double(raw_bytes) / seconds / (1024 * 1024) : 0.0;

        cout << setw(6) << level
             << setw(14) << uint64_t(total_out)
             << setw(11) << fixed << setprecision(1) << percent << "%"
             << setw(12) << fixed << setprecision(2) << seconds
             << setw(14) << fixed << setprecision(1) << mb_per_second << endl;
    }

    cout << endl
         << "Level 0 stores without compressing, and is the cost of the I/O alone." << endl
         << "The gains fall off quickly because CBF data is byte-offset compressed already: level 1" << endl
         << "(the default) is the one to use for data still being worked on, and level 6 is worth" << endl
         << "its extra time only for data being archived and read rarely." << endl;
}

// ---------------------------------------------------------------------------------------------
// arguments
// ---------------------------------------------------------------------------------------------

void print_usage() {
    cout <<
        "usage: meerkat2-gzip [options] <file|directory> ...\n"
        "       meerkat2-gzip [options] --template \"frames/img_?????.cbf\" --first 1 --last 3600\n"
        "\n"
        "Compresses frames to .cbf.gz, which meerkat2 reads directly. Directories are searched\n"
        "recursively. Originals are kept unless --remove-input is given.\n"
        "\n"
        "Compression:\n"
        "  -l, --level N        0-9; 0 stores, 1 is fastest, 9 is smallest (default 1)\n"
        "                       1 suits warm data still being worked on; 6 suits data being\n"
        "                       archived, at roughly ten times the time for ~5% more shrink\n"
        "      --strategy NAME  default, filtered, huffman, rle (default: default)\n"
        "      --benchmark      report size and speed for every level on a sample, and write nothing\n"
        "\n"
        "Selecting files:\n"
        "      --template T     a name with ????? standing for the frame number\n"
        "      --first N        first frame number for --template\n"
        "      --last N         last frame number for --template\n"
        "      --increment N    frame number step for --template (default 1)\n"
        "\n"
        "Other:\n"
        "  -d, --decompress     unpack .gz files instead of packing\n"
        "  -j, --threads N      files to work on at once (default: one per core)\n"
        "      --remove-input   delete each original once its archive is written and verified\n"
        "  -f, --force          overwrite existing output files\n"
        "      --no-verify      skip the round-trip check (faster, and not recommended)\n"
        "      --all-files      with a directory, take every file, not just .cbf frames\n"
        "  -n, --dry-run        report what would happen, write nothing\n"
        "  -q, --quiet          only report the summary and errors\n"
        "  -h, --help           this message\n";
}

int strategy_from_name(const string& name) {
    if (name == "default")  return Z_DEFAULT_STRATEGY;
    if (name == "filtered") return Z_FILTERED;
    if (name == "huffman")  return Z_HUFFMAN_ONLY;
    if (name == "rle")      return Z_RLE;
    throw runtime_error("unknown strategy \"" + name + "\"; expected default, filtered, huffman or rle");
}

int require_number(const string& flag, int argc, char* argv[], int& i) {
    if (++i >= argc)
        throw runtime_error(flag + " needs a value");
    try {
        return stoi(argv[i]);
    } catch (const exception&) {
        throw runtime_error(flag + " needs a number, got \"" + string(argv[i]) + "\"");
    }
}

string require_string(const string& flag, int argc, char* argv[], int& i) {
    if (++i >= argc)
        throw runtime_error(flag + " needs a value");
    return argv[i];
}

} // namespace

int main(int argc, char* argv[]) {
    Options opt;
    vector<string> paths;
    string tmpl;
    int first = 0, last = -1, increment = 1;
    bool have_template = false;

    try {
        for (int i = 1; i < argc; ++i) {
            const string arg = argv[i];

            if (arg == "-h" || arg == "--help")            { print_usage(); return 0; }
            else if (arg == "-l" || arg == "--level")      { opt.level = require_number(arg, argc, argv, i); }
            else if (arg == "--strategy")                  { opt.strategy = strategy_from_name(require_string(arg, argc, argv, i)); }
            else if (arg == "-j" || arg == "--threads")    { opt.threads = size_t(max(1, require_number(arg, argc, argv, i))); }
            else if (arg == "-d" || arg == "--decompress") { opt.decompress = true; }
            else if (arg == "--remove-input")              { opt.remove_input = true; }
            else if (arg == "-f" || arg == "--force")      { opt.force = true; }
            else if (arg == "--no-verify")                 { opt.verify = false; }
            else if (arg == "--benchmark")                 { opt.benchmark = true; }
            else if (arg == "--all-files")                 { opt.all_files = true; }
            else if (arg == "-n" || arg == "--dry-run")    { opt.dry_run = true; }
            else if (arg == "-q" || arg == "--quiet")      { opt.quiet = true; }
            else if (arg == "--template")                  { tmpl = require_string(arg, argc, argv, i); have_template = true; }
            else if (arg == "--first")                     { first = require_number(arg, argc, argv, i); }
            else if (arg == "--last")                      { last = require_number(arg, argc, argv, i); }
            else if (arg == "--increment")                 { increment = require_number(arg, argc, argv, i); }
            else if (!arg.empty() && arg[0] == '-')        { throw runtime_error("unknown option \"" + arg + "\""); }
            else                                           { paths.push_back(arg); }
        }

        if (!have_template && paths.empty()) {
            print_usage();
            return 1;
        }
        if (opt.level < 0 || opt.level > 9)
            throw runtime_error("--level must be between 0 and 9");
        if (increment < 1)
            throw runtime_error("--increment must be at least 1");
        if (have_template && last < first)
            throw runtime_error("--template needs --first and --last, with --last not below --first");

        vector<string> files;
        if (have_template)
            collect_from_template(tmpl, first, last, increment, opt, files);
        for (const string& path : paths)
            collect_from_path(path, opt, files);

        if (files.empty()) {
            cout << "Nothing to do: no matching "
                 << (opt.decompress ? "compressed" : "uncompressed") << " files were found." << endl;
            return 0;
        }

        const size_t threads = opt.threads != 0 ? opt.threads
                                                : max<size_t>(1, thread::hardware_concurrency());

        if (opt.benchmark) {
            run_benchmark(files, opt, threads);
            return 0;
        }

        if (!opt.quiet)
            cout << (opt.decompress ? "Decompressing " : "Compressing ") << files.size()
                 << " file(s) on " << threads << " thread(s)"
                 << (opt.decompress ? "" : ", level " + to_string(opt.level))
                 << (opt.dry_run ? ", dry run" : "") << endl;

        Totals totals;
        const auto started = chrono::steady_clock::now();

        run_in_parallel(files.size(), threads, [&](size_t i) {
            try {
                process_one(files[i], opt, totals);
            } catch (const FileNotFound& e) {
                totals.files_failed++;
                say("error: file \"" + e.filename + "\" does not exist");
            } catch (const exception& e) {
                // One bad frame must not abandon the other few thousand; it is counted and the run
                // ends with a non-zero status.
                totals.files_failed++;
                say("error: " + files[i] + ": " + e.what());
            }
        });

        const double seconds = chrono::duration<double>(chrono::steady_clock::now() - started).count();
        const uint64_t in_bytes = totals.bytes_in;
        const uint64_t out_bytes = totals.bytes_out;

        cout << endl
             << (opt.dry_run ? "Would have processed " : "Processed ") << totals.files_done << " file(s) in "
             << fixed << setprecision(1) << seconds << " s";
        if (in_bytes > 0) {
            cout << ", " << in_bytes / (1024 * 1024) << " MB -> " << out_bytes / (1024 * 1024) << " MB";
            // The ratio is only meaningful the way round that shrinks the data; quoting "382% of
            // original" for an unpack reads as if something had gone wrong.
            if (!opt.decompress)
                cout << " (" << fixed << setprecision(1)
                     << 100.0 * double(out_bytes) / double(in_bytes) << "% of original)";
        }
        cout << endl;

        if (totals.files_skipped > 0)
            cout << "Skipped " << totals.files_skipped << " file(s) whose output already existed." << endl;
        if (totals.files_failed > 0) {
            cout << "Failed on " << totals.files_failed << " file(s); nothing was removed for those." << endl;
            return 1;
        }
    } catch (const FileNotFound& e) {
        cout << "Error: file \"" << e.filename << "\" does not exist." << endl;
        return 1;
    } catch (const exception& e) {
        cout << "Error: " << e.what() << endl;
        return 1;
    }

    return 0;
}
