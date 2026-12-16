# Checks on the H41 search implementation

Run `python3 positive.py` next to `search.cpp`, `columns.txt` and `positive.cpp`. The [saved results](positive.txt) include the SHA-256 of the source. The driver removes the command-line entry point in a temporary copy and runs the following checks twice.

1. For all 28 choices of free blocks $f<g$, the engine generates every possible nonfree singleton. The driver checks all 246 byte labels per pair in increasing column order, the reciprocal expansion and all 41 cyclic shifts of columns and signatures. It checks the orientation fallback on three zero-residue signatures.
2. The three 24-element supports in [positive.cpp](positive.cpp) are numerical fixtures. Direct parity on all 123 rows checks each support without using the determinant or the free-block solver. One fixture uses an eight-byte query and four-byte insertion. Two use seven bytes on each side. The driver enumerates the actual factor lists and selects the desired item in each before invoking the production Cartesian product and packing routines. This tests selected products.
3. For each fixture, the query and the inserted node must carry the same complete 32-bit hash, greater than 255. A second test puts the target at the bottom of a chain under 16 other entries with the same slot. Seven cycles of 41 relative shifts exercise the 128-entry queue and its final flush. Each fixture must yield 288 consistent hits, counting the initial product.
4. In the first pass the original reporter is active. In the second pass the temporary reporter prints through weight 24 and returns after each hit. The driver requires exactly 288 printed supports per fixture, each equal to the expected cyclic shift. The two passes must independently satisfy all count checks. The repetitions test the same three words.

## Regression for hash truncation

An early implementation retained only the low eight hash bits in a query while comparing against a full node hash. This can miss matches. The corrected version retains the entire hash in both. For a negative control the following commands deliberately reintroduce the truncation in a disposable copy. The program should abort at the `qbuf[0].code==code` assertion on the first fixture, as observed during testing.

```bash
d=$(mktemp -d)
cp columns.txt positive.cpp "$d/"
sed -e '/^int main/,$ d' -e 's/{s,w,key,code}/{s,w,key,code\&255}/' search.cpp > "$d/search.cpp"
(cd "$d" && ulimit -c 0 && g++ -std=c++20 -O1 positive.cpp -o negative && ./negative)
```

The controls check specific implementation paths. Schedule coverage and completion of the exhaustive run require separate checks.
