"""Re-quantize a left-canonical UMPS file from scale_bits b_old to b_new (< b_old).

Uses pure Python stdlib so it works everywhere. Rounds each int32 entry to nearest integer
at scale 2^b_new (ties to even), updates header scale_bits, and preserves block structure.
"""
import argparse
import struct
import sys


def requant(src, dst, new_bits):
    with open(src, "rb") as f:
        raw = f.read()
    assert raw[:4] == b"UMPS", "bad magic"
    hdr = list(struct.unpack_from("<9i", raw, 4))
    old_bits = hdr[7]
    L = hdr[8]
    assert 0 <= new_bits < old_bits, f"need 0 <= {new_bits} < {old_bits}"
    shift = old_bits - new_bits
    half = 1 << (shift - 1)
    mask = (1 << shift) - 1

    out = bytearray()
    out.extend(b"UMPS")
    hdr[7] = new_bits
    out.extend(struct.pack("<9i", *hdr))
    off = 4 + 36
    perm_bytes = raw[off:off + 4 * L]
    out.extend(perm_bytes)
    off += 4 * L

    import array
    for _ in range(L):
        (nb,) = struct.unpack_from("<i", raw, off)
        out.extend(raw[off:off + 4])
        off += 4
        for _ in range(nb):
            out.extend(raw[off:off + 28])
            qLu, qLd, phys, qRu, qRd, dL, dR = struct.unpack_from("<7i", raw, off)
            off += 28
            cnt = dL * dR
            arr = array.array("i")
            arr.frombytes(raw[off:off + 4 * cnt])
            if sys.byteorder != "little":
                arr.byteswap()
            off += 4 * cnt
            qarr = array.array("i", [0]) * cnt
            for i, v in enumerate(arr):
                neg = v < 0
                a = -v if neg else v
                q = a >> shift
                r = a & mask
                if r > half or (r == half and (q & 1)):
                    q += 1
                qarr[i] = -q if neg else q
            if sys.byteorder != "little":
                qarr.byteswap()
            out.extend(qarr.tobytes())
    assert off == len(raw), "trailing bytes"
    with open(dst, "wb") as f:
        f.write(out)
    print(f"Re-quantized {src} ({old_bits} -> {new_bits} bits) to {dst} ({len(out)/1e6:.2f} MB)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("src")
    ap.add_argument("dst")
    ap.add_argument("--bits", type=int, default=20)
    a = ap.parse_args()
    requant(a.src, a.dst, a.bits)


if __name__ == "__main__":
    main()
