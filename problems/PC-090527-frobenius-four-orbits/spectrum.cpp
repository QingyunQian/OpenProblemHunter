// Independent exact stabilizer weight enumerator and Shor-Laflamme / MacWilliams
// normalizer verifier for the pure [[252, 224, 6]]_2 code (PC-90527 Part 2).
//
// Reads ONLY rows.txt (28 lines of 504 bits: X_0..X_251 followed by Z_0..Z_251),
// independently verifies pairwise commutation, checks the explicit weight-6 logical
// witness X_0 X_1 X_2 Y_75 Z_84 Z_95, enumerates all 2^28 = 268,435,456 stabilizers
// in Gray order, and computes exact 128-bit MacWilliams normalizer counts B_0..B_6.
//
// Compiles cleanly with or without OpenMP:
//   g++ -O3 -std=c++17 -Wall -Wextra -Werror spectrum.cpp -o /tmp/pc90527-spectrum
//   g++ -O3 -fopenmp -std=c++17 -Wall -Wextra -Werror spectrum.cpp -o /tmp/pc90527-spectrum

#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

constexpr int N = 252;
constexpr int R = 28;
constexpr int HI_BITS = 6;
constexpr int LO_BITS = R - HI_BITS;
constexpr uint32_t HI_CNT = 1U << HI_BITS;
constexpr uint32_t LO_CNT = 1U << LO_BITS;
using Word = std::bitset<N>;

void check(bool ok, const char* msg) {
    if (!ok) {
        throw std::runtime_error(std::string("spectrum check failed: ") + msg);
    }
}

std::string to_string_i128(__int128 v) {
    if (v == 0) return "0";
    bool neg = v < 0;
    unsigned __int128 u = neg ? static_cast<unsigned __int128>(-v) : static_cast<unsigned __int128>(v);
    std::string s;
    while (u > 0) {
        s.push_back(static_cast<char>('0' + (u % 10)));
        u /= 10;
    }
    if (neg) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}

}  // namespace

int main() {
    std::ifstream f("rows.txt");
    check(static_cast<bool>(f), "cannot open rows.txt");

    std::array<Word, R> gx{}, gz{};
    std::string row;
    for (int i = 0; i < R; i++) {
        check(static_cast<bool>(f >> row) && row.size() == 2 * N &&
                  row.find_first_not_of("01") == std::string::npos,
              "malformed row in rows.txt");
        for (int j = 0; j < N; j++) {
            gx[i][j] = (row[j] == '1');
            gz[i][j] = (row[j + N] == '1');
        }
    }
    check(!(f >> row), "extra trailing data in rows.txt");

    // Verify full 28x28 binary symplectic Gram matrix vanishes
    for (int i = 0; i < R; i++) {
        for (int j = 0; j < R; j++) {
            check((((gx[i] & gz[j]) ^ (gz[i] & gx[j])).count() & 1) == 0,
                  "generator pair anticommutes");
        }
    }

    // Verify explicit weight-6 logical witness: X_0 X_1 X_2 Y_75 Z_84 Z_95
    Word wx, wz;
    wx.set(0); wx.set(1); wx.set(2); wx.set(75);
    wz.set(75); wz.set(84); wz.set(95);
    check((wx | wz).count() == 6, "witness weight");
    for (int i = 0; i < R; i++) {
        check((((wx & gz[i]) ^ (wz & gx[i])).count() & 1) == 0,
              "witness anticommutes with a generator");
    }

    // Exact enumeration of all 2^28 stabilizers in Gray order across top 6 bits
    std::array<uint64_t, N + 1> A{};
    uint64_t witness_in_S = 0;

#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        std::array<uint64_t, N + 1> localA{};
        uint64_t local_hit = 0;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (uint32_t hi = 0; hi < HI_CNT; hi++) {
            Word bx, bz;
            for (int bit = 0; bit < HI_BITS; bit++) {
                if ((hi >> bit) & 1U) {
                    bx ^= gx[LO_BITS + bit];
                    bz ^= gz[LO_BITS + bit];
                }
            }
            Word ax = bx, az = bz;
            for (uint32_t i = 0; i < LO_CNT; i++) {
                if (i != 0U) {
                    int j = __builtin_ctz(i);
                    ax ^= gx[j];
                    az ^= gz[j];
                }
                localA[(ax | az).count()]++;
                if (ax == wx && az == wz) {
                    local_hit++;
                }
            }
        }
#ifdef _OPENMP
#pragma omp critical
#endif
        {
            for (int w = 0; w <= N; w++) A[w] += localA[w];
            witness_in_S += local_hit;
        }
    }

    const uint64_t total_expected = 1ULL << R;
    uint64_t total = 0;
    for (int w = 0; w <= N; w++) total += A[w];
    check(total == total_expected, "total stabilizer count");
    check(A[0] == 1, "linear independence (A[0] == 1)");
    check(witness_in_S == 0, "witness must not belong to S");

    // Verify all stabilizer weights are even (Hermitian self-orthogonal => Rains shadow S_i == B_i)
    for (int w = 1; w <= N; w += 2) {
        check(A[w] == 0, "odd-weight stabilizer found");
    }

    int first = 1;
    while (first <= N && A[first] == 0) first++;
    check(first > 6 && first <= N, "purity through weight 6");
    std::cout << "Enumerated 2^" << R << " = " << total << " stabilizers (A[0]=1, all odd A[w]=0)\n";
    std::cout << "Stabilizer minimum nonzero weight: A[" << first << "] = " << A[first] << "\n";
    std::cout << "Stabilizer maximum weight: A[" << N << "] = " << A[N] << "\n";

    // Exact 128-bit integer Shor-Laflamme / MacWilliams character transform for B_0..B_6:
    //   2^28 * B_k = sum_{w=0}^{252} A_w * [z^k] (1 + 3z)^{252 - w} (1 - z)^w
    // Bound before division: 2^28 * 3^6 * C(252, 6) < 6.8e19 << 2^127 (~1.7e38).
    std::array<__int128, 7> T{};
    for (int w = 0; w <= N; w++) {
        if (A[w] == 0) continue;
        std::array<__int128, 7> h{};
        h[0] = 1;
        for (int j = 0; j < N; j++) {
            const int coeff = (j < w) ? -1 : 3;
            for (int k = 6; k >= 1; k--) {
                h[k] += coeff * h[k - 1];
            }
        }
        for (int k = 0; k <= 6; k++) {
            T[k] += static_cast<__int128>(A[w]) * h[k];
        }
    }

    const __int128 D = static_cast<__int128>(1) << R;
    std::cout << "Normalizer counts B_0..B_6:";
    for (int k = 0; k <= 6; k++) {
        check(T[k] % D == 0, "exact divisibility by 2^28");
        const __int128 bk = T[k] / D;
        std::cout << " " << to_string_i128(bk);
        if (k == 0) {
            check(bk == 1, "B_0 == 1");
        } else if (k < 6) {
            check(bk == 0, "B_k == 0 for 1 <= k <= 5");
        } else {
            check(bk > 0, "B_6 > 0");
        }
    }
    std::cout << "\nWeight-6 logical witness X_0 X_1 X_2 Y_75 Z_84 Z_95 verified outside S\n";
    std::cout << "PASS\n";
    return 0;
}
