"""K-mer occupancy tables and the default-k rule.

Each reference (host transcriptome or microbiome catalogue) has a
`kmer_occupancy.json` next to its FASTA files, written by
build_kmer_occupancy.py. Occupancy at k is the fraction of all possible
canonical k-mers that occur in that reference.

A probe of length L has L - k + 1 k-mers. If each one is absent from the
reference with probability (1 - occupancy), a random probe passes the k-mer
screen with probability

    pass_rate(k, L) = (1 - occupancy_k) ** (L - k + 1)

The default k for a reference is the smallest k <= L whose pass rate reaches
TARGET_PASS_RATE. The same rule is implemented in the frontend
(UploadForm.svelte, `defaultK`) so the pre-filled value and the value the
pipeline reports always agree.
"""

import glob
import hashlib
import json
import os

OCCUPANCY_FILENAME = 'kmer_occupancy.json'
TARGET_PASS_RATE = 0.90
MIN_K = 14
MAX_K = 32  # GPU k-mer counter limit (gpu_kmer.MAX_GPU_K)
# Used when a reference has no usable occupancy table (missing, out of date,
# or no tabulated k fits the probe length). Each is the largest measured
# default of its kind at L = 36: k = 21 for the human and mouse gut
# catalogues, k = 18 for the host transcriptomes. A permissive k is the safer
# failure mode; a small k rejects almost every probe by chance against a large
# catalogue. Capped at the shortest probe length by the callers.
FALLBACK_K_MICROBE = 21
FALLBACK_K_HOST = 18

# Table status values returned by load_checked().
STATUS_OK = 'ok'
STATUS_MISSING = 'missing'
STATUS_STALE = 'stale'


def fallback_k(is_host):
    """Fallback k for a host transcriptome (True) or microbial catalogue (False)."""
    return FALLBACK_K_HOST if is_host else FALLBACK_K_MICROBE


def reference_files(directory):
    """FASTA files the pipeline scans for a reference (top level only)."""
    files = glob.glob(os.path.join(directory, '*.fa')) + glob.glob(os.path.join(directory, '*.fna'))
    return sorted(files)


def fingerprint(files):
    """Cheap identity of a file set: names and sizes (not contents)."""
    h = hashlib.sha1()
    for f in files:
        h.update(os.path.basename(f).encode())
        h.update(str(os.path.getsize(f)).encode())
    return h.hexdigest()


def load_checked(directory):
    """Load a reference's table and check it against the current files.

    Returns (table, record, status): table is {k: occupancy}, record the full
    JSON, status STATUS_OK, STATUS_MISSING (no readable table) or STATUS_STALE
    (the stored fingerprint does not match the files now in `directory`, so
    the table describes a different file set). For MISSING and STALE the table
    is {} so callers treat both the same way: fall back, pass rate unknown."""
    record = load_info(directory)
    if not record or not record.get('k'):
        return {}, None, STATUS_MISSING
    try:
        current = fingerprint(reference_files(directory))
    except OSError:
        current = None
    if record.get('fingerprint') != current:
        return {}, record, STATUS_STALE
    table = {int(k): float(v['occupancy']) for k, v in record['k'].items()}
    return table, record, STATUS_OK


def load_table(directory):
    """Return {k: occupancy} for a reference directory, or {} if the table is
    missing or out of date (see load_checked)."""
    return load_checked(directory)[0]


def load_info(directory):
    """Full occupancy record (files, bases, fingerprint, built_at, k), or None."""
    if not directory:
        return None
    path = os.path.join(directory, OCCUPANCY_FILENAME)
    try:
        with open(path, encoding='utf-8') as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def pass_rate(table, k, probe_length):
    """Chance a random probe of `probe_length` passes the screen at k.

    Returns None if k is not in the table or exceeds the probe length."""
    occ = table.get(int(k))
    n = int(probe_length) - int(k) + 1
    if occ is None or n < 1:
        return None
    return (1.0 - occ) ** n


def default_k(table, probe_length, target=TARGET_PASS_RATE):
    """Smallest k <= probe_length with pass_rate >= target.

    Returns (k, rate, met). If no tabulated k reaches the target, returns the
    tabulated k with the highest pass rate and met=False. Returns
    (None, None, False) if the table is empty or no tabulated k fits."""
    best = None
    for k in sorted(table):
        if k < MIN_K or k > min(int(probe_length), MAX_K):
            continue
        rate = pass_rate(table, k, probe_length)
        if rate is None:
            continue
        if rate >= target:
            return k, rate, True
        if best is None or rate > best[1]:
            best = (k, rate)
    if best is None:
        return None, None, False
    return best[0], best[1], False
