#!/usr/bin/env python
"""Measure canonical k-mer occupancy for every reference in config/organisms.yml.

For each host transcriptome and microbiome catalogue, counts the exact number
of distinct canonical k-mers in the FASTA files the pipeline scans, for each k
in --kmers, and writes `kmer_occupancy.json` next to those files:

    {
      "reference_id": "gut-microbe",
      "files": 4744, "bases": 11433000000,
      "fingerprint": "<sha1 of file names + sizes>",
      "built_at": "...",
      "k": {"14": {"distinct": ..., "total": ..., "possible": ..., "occupancy": ...}, ...}
    }

occupancy = distinct canonical k-mers / possible canonical k-mers, where
possible = (4^k + 4^(k/2)) / 2 for even k and 4^k / 2 for odd k. The pipeline
uses it to pick a default k for a probe length L (see core/kmer_occupancy.py).

Counting is exact: k-mers are computed on the GPU, split into hash partitions,
de-duplicated per partition with sort/unique, and summed. Genomes are kept in
host RAM 2-bit packed (~0.25 byte/base), so each pass over a catalogue needs no
disk reads. Needs a CUDA GPU with CuPy.

Usage (inside the worker container, from /app):
    python build_kmer_occupancy.py                       # all references, k 14-25
    python build_kmer_occupancy.py --refs human gut-microbe
    python build_kmer_occupancy.py --kmers 14 15 16 --part-gb 1.0 --ram-gb 6
"""

import argparse
import datetime
import json
import os
import sys
import time

ROOT = os.environ.get('PROBESET_ROOT') or os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, 'core'))

# Same file listing and fingerprint the pipeline uses to check a table is current.
from kmer_occupancy import OCCUPANCY_FILENAME, fingerprint, reference_files  # noqa: E402

DEFAULT_KMERS = list(range(14, 26))

# Counting code is shared with the sample check (core/kmer_distinct.py).
from kmer_distinct import (KMER_KERNEL_SRC as _KMER_KERNEL_SRC,  # noqa: E402,F401
                           PackedBatch, count_distinct, load_packed, possible_canonical)


def list_references(registry):
    """[(reference_id, directory)] for every host transcriptome and catalogue."""
    refs = []
    for host in registry.hosts:
        if host.has_genome and host.transcript_chunks_dir:
            refs.append((host.id, host.transcript_chunks_dir))
        for mb in host.microbiomes:
            refs.append((mb.id, mb.data_dir))
    return refs


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--refs', nargs='+', default=None,
                        help='reference ids (host or microbiome ids); default: all')
    parser.add_argument('--kmers', type=int, nargs='+', default=DEFAULT_KMERS,
                        help='k values to measure (default: 14-25)')
    parser.add_argument('--part-gb', type=float, default=1.0,
                        help='max GB of keys per hash partition (GPU sort size)')
    parser.add_argument('--ram-gb', type=float, default=6.0,
                        help='host RAM for partition buffers per pass')
    parser.add_argument('--batch-mb', type=int, default=64,
                        help='bases per GPU batch, in millions')
    parser.add_argument('--device', type=int, default=0)
    parser.add_argument('--pause-seconds', type=float, default=0.0,
                        help='idle time after each partition pass, to avoid hours of '
                             'sustained full GPU load (e.g. 20)')
    args = parser.parse_args()

    if any(k < 1 or k > 32 for k in args.kmers):
        parser.error('k must be between 1 and 32')

    import cupy as cp
    from organism_registry import load_registry

    cp.cuda.Device(args.device).use()
    kernel = cp.RawKernel(_KMER_KERNEL_SRC, 'canonical_kmers')
    registry = load_registry()
    refs = list_references(registry)
    if args.refs:
        wanted = set(args.refs)
        unknown = wanted - {r for r, _ in refs}
        if unknown:
            parser.error(f"unknown reference id(s): {', '.join(sorted(unknown))}")
        by_id = dict(refs)
        refs = [(r, by_id[r]) for r in dict.fromkeys(args.refs)]  # keep the given order

    def log(msg):
        print(msg, flush=True)

    for ref_id, directory in refs:
        directory = directory if os.path.isabs(directory) else os.path.join(ROOT, directory)
        files = reference_files(directory)
        if not files:
            log(f"[{ref_id}] no FASTA files in {directory}; skipped")
            continue
        out_path = os.path.join(directory, OCCUPANCY_FILENAME)
        existing = {}
        fp = fingerprint(files)
        if os.path.exists(out_path):
            with open(out_path, encoding='utf-8') as fh:
                old = json.load(fh)
            if old.get('fingerprint') == fp:
                existing = old.get('k', {})
        todo = [k for k in args.kmers if str(k) not in existing]
        if not todo:
            log(f"[{ref_id}] up to date for k={args.kmers}")
            continue

        t0 = time.time()
        log(f"[{ref_id}] loading {len(files)} files from {directory}")
        batches = load_packed(files, args.batch_mb * 1_000_000)
        bases = sum(b.n for b in batches)
        log(f"[{ref_id}] {bases:,} bases in {len(batches)} batches ({time.time() - t0:.0f}s)")

        result = {
            'reference_id': ref_id,
            'files': len(files),
            'bases': bases,
            'fingerprint': fp,
            'k': dict(existing),
        }
        for k in todo:
            tk = time.time()
            distinct, total = count_distinct(
                cp, kernel, batches, k,
                part_bytes=args.part_gb * 1e9, ram_bytes=args.ram_gb * 1e9, log=log,
                pause=args.pause_seconds)
            possible = possible_canonical(k)
            result['k'][str(k)] = {
                'distinct': distinct,
                'total': total,
                'possible': possible,
                'occupancy': distinct / possible,
            }
            result['built_at'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
            result['k'] = dict(sorted(result['k'].items(), key=lambda kv: int(kv[0])))
            tmp = out_path + '.tmp'
            with open(tmp, 'w', encoding='utf-8') as fh:
                json.dump(result, fh, indent=2)
            os.replace(tmp, out_path)  # write after each k so progress survives an interruption
            log(f"[{ref_id}] k={k}: distinct={distinct:,} total={total:,} "
                f"occupancy={distinct / possible:.6g} ({time.time() - tk:.0f}s)")
        del batches
    log("done")


if __name__ == '__main__':
    main()
