// Independent, read-only C++ AGC range reader for the private witness audit.
// g++ -std=c++17 -O2 -I$HOME/agc/src/lib-cxx assembly_range_pipe.cpp $HOME/agc/bin/libagc.a -lzstd -pthread -o assembly-range-pipe
// argv contains only the public archive filename. Request/response data use private pipes.
#include "agc-api.h"
#include <iostream>
#include <sstream>
#include <string>

int main(int argc, char** argv) {
    CAGCFile agc;
    if (argc != 2 || !agc.Open(argv[1], false)) return 2;
    std::string line;
    while (std::getline(std::cin, line)) {
        std::istringstream row(line);
        std::string path, extra, sequence;
        int length, lo, hi;
        if (!(row >> path >> length >> lo >> hi) || (row >> extra) || lo < 0 ||
            hi <= lo || hi > length || hi - lo > 16384) return 3;
        if (agc.GetCtgLen("", path) != length) return 4;
        // Our coordinates are 0-based half-open; CAGCFile uses an inclusive upper bound.
        if (agc.GetCtgSeq("", path, lo, hi - 1, sequence) != 0 ||
            sequence.size() != static_cast<size_t>(hi - lo)) return 5;
        std::cout << sequence << '\n';
    }
    return std::cin.eof() && std::cout.flush() && agc.Close() ? 0 : 6;
}
