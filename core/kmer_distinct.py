"""Exact canonical k-mer counting shared by build_kmer_occupancy.py and the
optional sample check (core/sample_check.py).

Two jobs:

* distinct_counts(files, ks): the number of distinct canonical k-mers in a set
  of FASTA files, for each k. On the GPU (CuPy) k-mers are split into hash
  partitions and de-duplicated per partition with sort/unique; without a GPU a
  numpy version handles small file sets (a few hundred Mb).
* wanted_counts_per_file(files, k, kmers): for a small set of query k-mers
  (probe k-mers), how often each occurs in each file, counted canonically like
  `jellyfish count -C`. CPU only (numpy); used on the few genomes a user lists.

Canonical form: the 2-bit code (A=0, C=1, G=2, T=3) of a k-mer or of its
reverse complement, whichever is smaller. Windows containing a non-ACGT base
are skipped, and no k-mer spans two records or two files.
"""

import math
import time

import numpy as np

_LUT = np.full(256, 4, dtype=np.uint8)
for _ch, _v in zip(b"ACGTacgt", [0, 1, 2, 3, 0, 1, 2, 3]):
    _LUT[_ch] = _v

KMER_KERNEL_SRC = r'''
extern "C" __global__
void canonical_kmers(const unsigned char* codes, const long long n_codes,
                     const int k, unsigned long long* out, const long long n_out) {
    long long i = (long long)blockDim.x * blockIdx.x + threadIdx.x;
    if (i >= n_out) return;
    unsigned long long fwd = 0, rev = 0;
    for (int j = 0; j < k; ++j) {
        unsigned char c = codes[i + j];
        if (c > 3) { out[i] = 0xFFFFFFFFFFFFFFFFULL; return; }
        fwd = (fwd << 2) | (unsigned long long)c;
        rev |= ((unsigned long long)(3 - c)) << (2 * j);
    }
    out[i] = fwd < rev ? fwd : rev;
}
'''

# numpy fallback for distinct counts: above this many bases, require the GPU.
CPU_DISTINCT_MAX_BASES = 400_000_000


def possible_canonical(k):
    """Number of distinct canonical k-mers that can exist."""
    return (4 ** k + (4 ** (k // 2) if k % 2 == 0 else 0)) // 2


class PackedBatch:
    """A run of concatenated records, 2-bit packed, with non-ACGT positions."""

    __slots__ = ('packed', 'n', 'bad')

    def __init__(self, codes):
        self.n = int(codes.size)
        self.bad = np.flatnonzero(codes == 4).astype(np.int64)
        c = codes.copy()
        c[self.bad] = 0
        pad = (-self.n) % 4
        if pad:
            c = np.concatenate([c, np.zeros(pad, dtype=np.uint8)])
        c = c.reshape(-1, 4)
        self.packed = (c[:, 0] << 6) | (c[:, 1] << 4) | (c[:, 2] << 2) | c[:, 3]


def file_codes(path):
    """One file's sequence as codes (0-3, 4 = non-ACGT), with a separator
    before every record and at the end, so no k-mer spans two records."""
    pieces = []
    with open(path, 'rb') as fh:
        for line in fh:
            if line.startswith(b'>'):
                pieces.append(b'N')
            else:
                pieces.append(line.rstrip(b'\r\n'))
    pieces.append(b'N')
    return _LUT[np.frombuffer(b''.join(pieces), dtype=np.uint8)]


def load_packed(files, batch_bases):
    """Read files into PackedBatch objects of about `batch_bases` bases.

    A non-ACGT separator is placed between records so no k-mer spans two
    records or two files, matching the pipeline's per-record scan. Batches
    are only cut at record boundaries, so no k-mer is lost at a cut."""
    batches, pieces, size = [], [], 0

    def flush():
        nonlocal pieces, size
        if pieces:
            codes = _LUT[np.frombuffer(b''.join(pieces), dtype=np.uint8)]
            batches.append(PackedBatch(codes))
        pieces, size = [], 0

    for path in files:
        with open(path, 'rb') as fh:
            for line in fh:
                if line.startswith(b'>'):
                    if size >= batch_bases:
                        flush()
                    pieces.append(b'N')
                    size += 1
                else:
                    seq = line.rstrip(b'\r\n')
                    pieces.append(seq)
                    size += len(seq)
        pieces.append(b'N')
        size += 1
    flush()
    return batches


def count_distinct(cp, kernel, batches, k, part_bytes, ram_bytes, log, pause=0.0):
    """Exact distinct canonical k-mer count and total valid k-mers (GPU)."""
    total_windows_upper = sum(max(0, b.n - k + 1) for b in batches)
    n_parts = max(1, math.ceil(total_windows_upper * 8 / part_bytes))
    parts_per_pass = max(1, min(n_parts, int(ram_bytes // part_bytes)))
    mix = cp.uint64(0x9E3779B97F4A7C15)
    sentinel = cp.uint64(0xFFFFFFFFFFFFFFFF)
    distinct = 0
    total = 0
    threads = 256

    for first in range(0, n_parts, parts_per_pass):
        group = list(range(first, min(n_parts, first + parts_per_pass)))
        chunks = {p: [] for p in group}
        for b in batches:
            n_out = b.n - k + 1
            if n_out <= 0:
                continue
            packed = cp.asarray(b.packed)
            codes = cp.empty(packed.size * 4, dtype=cp.uint8)
            codes[0::4] = (packed >> 6) & 3
            codes[1::4] = (packed >> 4) & 3
            codes[2::4] = (packed >> 2) & 3
            codes[3::4] = packed & 3
            codes = codes[:b.n]
            if b.bad.size:
                codes[cp.asarray(b.bad)] = 4
            keys = cp.empty(n_out, dtype=cp.uint64)
            blocks = (n_out + threads - 1) // threads
            kernel((blocks,), (threads,), (codes, np.int64(b.n), np.int32(k), keys, np.int64(n_out)))
            keys = keys[keys != sentinel]
            if first == 0:
                total += int(keys.size)
            part = (keys * mix) >> cp.uint64(40)
            part = part % cp.uint64(n_parts)
            for p in group:
                sel = keys[part == cp.uint64(p)]
                if sel.size:
                    chunks[p].append(cp.unique(sel).get())
            del packed, codes, keys, part
            cp.get_default_memory_pool().free_all_blocks()
        for p in group:
            if chunks[p]:
                merged = cp.asarray(np.concatenate(chunks[p]))
                chunks[p] = None
                merged.sort()
                distinct += int(1 + cp.count_nonzero(merged[1:] != merged[:-1])) if merged.size else 0
                del merged
                cp.get_default_memory_pool().free_all_blocks()
        log(f"    k={k}: partitions {group[0] + 1}-{group[-1] + 1}/{n_parts} done")
        if pause > 0:
            time.sleep(pause)  # let the GPU cool between passes (--pause-seconds)
    return distinct, total


def canonical_keys(codes, k, block=8_000_000):
    """Yield arrays of canonical k-mer keys (uint64) for every valid window of
    `codes`, in blocks of about `block` windows (numpy)."""
    n = int(codes.size)
    n_win = n - k + 1
    if n_win <= 0:
        return
    for start in range(0, n_win, block):
        stop = min(n_win, start + block)
        seg = codes[start:stop + k - 1]
        m = stop - start
        bad = seg > 3
        cs = np.concatenate(([0], np.cumsum(bad, dtype=np.int64)))
        valid = (cs[k:k + m] - cs[:m]) == 0
        c = np.where(bad, 0, seg).astype(np.uint64)
        fwd = np.zeros(m, dtype=np.uint64)
        rev = np.zeros(m, dtype=np.uint64)
        for j in range(k):
            col = c[j:j + m]
            fwd = (fwd << np.uint64(2)) | col
            rev |= (np.uint64(3) - col) << np.uint64(2 * j)
        yield np.minimum(fwd, rev)[valid]


def kmer_key(kmer):
    """Canonical key of one k-mer string, or None if it has a non-ACGT base."""
    fwd = rev = 0
    for j, ch in enumerate(kmer.upper()):
        c = 'ACGT'.find(ch)
        if c < 0:
            return None
        fwd = (fwd << 2) | c
        rev |= (3 - c) << (2 * j)
    return min(fwd, rev)


def wanted_counts_per_file(files, k, kmers):
    """{file: {kmer: count}} for the given k-mers (canonical counts, as
    `jellyfish count -C` then `query`). k-mers absent from a file are left
    out of its dict; k-mers with a non-ACGT base are never counted."""
    keys = {}
    for km in set(kmers):
        key = kmer_key(km)
        if key is not None:
            keys.setdefault(key, []).append(km)
    if not keys:
        return {f: {} for f in files}
    wanted = np.array(sorted(keys), dtype=np.uint64)
    out = {}
    for path in files:
        counts = np.zeros(wanted.size, dtype=np.int64)
        for canon in canonical_keys(file_codes(path), k):
            idx = np.searchsorted(wanted, canon)
            idx[idx == wanted.size] = 0
            hit = wanted[idx] == canon
            if hit.any():
                counts += np.bincount(idx[hit], minlength=wanted.size)
        found = {}
        for i in np.flatnonzero(counts):
            for km in keys[int(wanted[i])]:
                found[km] = int(counts[i])
        out[path] = found
    return out


def _gpu():
    try:
        import cupy as cp
        if cp.cuda.runtime.getDeviceCount() < 1:
            return None
        return cp
    except Exception:
        return None


def distinct_counts(files, ks, device=0, stop=None):
    """Distinct canonical k-mers over `files` for each k in `ks` (ascending).

    `stop(k, distinct)` may return True to end early (e.g. once the target
    pass rate is reached). Uses the GPU when CuPy and a device are available;
    otherwise numpy, limited to CPU_DISTINCT_MAX_BASES bases.
    Returns ({k: distinct}, bases, backend)."""
    ks = sorted(ks)
    counts = {}
    cp = _gpu()
    if cp is not None:
        cp.cuda.Device(device).use()
        kernel = cp.RawKernel(KMER_KERNEL_SRC, 'canonical_kmers')
        batches = load_packed(files, 64_000_000)
        bases = sum(b.n for b in batches)
        for k in ks:
            distinct, _total = count_distinct(cp, kernel, batches, k, part_bytes=1e9,
                                              ram_bytes=4e9, log=lambda _m: None)
            counts[k] = distinct
            if stop and stop(k, distinct):
                break
        return counts, bases, 'GPU'

    codes = [file_codes(f) for f in files]
    bases = sum(int(c.size) for c in codes)
    if bases > CPU_DISTINCT_MAX_BASES:
        raise RuntimeError(f"{bases:,} bases is too many to count without a GPU "
                           f"(limit {CPU_DISTINCT_MAX_BASES:,})")
    for k in ks:
        parts = [np.unique(keys) for c in codes for keys in canonical_keys(c, k)]
        distinct = int(np.unique(np.concatenate(parts)).size) if parts else 0
        counts[k] = distinct
        if stop and stop(k, distinct):
            break
    return counts, bases, 'CPU'
