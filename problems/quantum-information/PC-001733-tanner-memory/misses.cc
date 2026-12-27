// Count a subset of rejected triple faults by XOR of projected detectors.
// Small integers only. Inputs are prepared and bounded by triples.py.
#include <cstdint>
#include <iostream>
#include <vector>
int main() {
    constexpr unsigned size = 1u << 24;
    unsigned n;
    if (!(std::cin >> n) || n > 2000) return 1;
    std::vector<unsigned> code(n), w(n);
    unsigned mass = 0;
    for (unsigned i=0; i<n; ++i) {
        if (!(std::cin >> code[i] >> w[i]) || code[i] >= size || w[i] > 200000) return 1;
        mass += w[i];
    }
    if (mass > 200000) return 1;
    std::vector<unsigned char> possible(size);
    possible[0] = 1;
    for (unsigned i=0; i<n; ++i) {
        possible[code[i]] = 1;
        for (unsigned j=0; j<i; ++j)
            possible[code[i]^code[j]] = 1;
    }
    // mass^3 <= 8e15, even with repetitions.
    std::uint64_t miss = 0;
    for (unsigned i=0; i<n; ++i) for (unsigned j=0; j<i; ++j) {
        unsigned offset = code[i]^code[j];
        std::uint64_t rejected = 0;
        for (unsigned k=0; k<j; ++k)
            if (!possible[offset^code[k]]) rejected += w[k];
        miss += std::uint64_t(w[i])*w[j]*rejected;
    }
    std::cout << miss << '\n';
}
