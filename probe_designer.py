"""
This script handles two input scenarios:
1. Gene sequence (pasted) -> generate probes from gene -> align to species genome
2. Probe sequence (pasted) -> skip generation -> align to species genome

Usage:
  # Scenario 1: Gene sequence (pasted)
  python probe_designer.py --gene-sequence ">gene1\nATCG..." --species human --probe-length 36 --max-mismatches 2
  
  # Scenario 2: Probe sequence (pasted)
  python probe_designer.py --probe-sequence ">probe1\nATCG..." --species human --max-mismatches 2

Notes:
- Only ONE input type allowed per run (mutually exclusive)
- Gene/probe sequences must be in proper FASTA format
- Probe length auto-detected when probes provided; otherwise uses --probe-length
"""

import argparse
import json
import os
import subprocess
import time
import re
import shlex
from multiprocessing import cpu_count
import sys
from datetime import datetime
import tempfile
import traceback
from pathlib import Path
import shutil
from Bio import SeqIO
from Bio.Seq import Seq
sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'core'))
from probe_metrics_report import write_probe_metrics_report
from probe_metrics import ProbeMetricsCalculator
from probe_classifier import (classify_probes_from_sam, infer_source_transcripts,
                              resolve_source_from_header, assess_inferred_source,
                              check_target_absent, exact_matches_by_genome)
from catalogue_index import CatalogueIndex
from host_internal_filter import filter_probes_by_self_alignment
from backend.sam_parser import compute_alignment_diffs
import genome_stage


def get_local_release_number(filename_pattern, local_dir):
    """Extract highest release number from local files."""
    os.makedirs(local_dir, exist_ok=True)
    pattern_gz = re.compile(filename_pattern)
    pattern_no_gz = re.compile(filename_pattern.replace(r'\.gz', ''))
    max_release = None
    for filename in os.listdir(local_dir):
        file_path = os.path.join(local_dir, filename)
        if filename.endswith('.fai'):
            os.remove(file_path)
            continue
        if match := pattern_gz.match(filename):
            release = int(match.group(1))
            max_release = release if max_release is None else max(max_release, release)
        elif match := pattern_no_gz.match(filename):
            release = int(match.group(1))
            max_release = release if max_release is None else max(max_release, release)
    return max_release


def validate_local_gencode(species, base_dir=None):
    """Locate and validate pre-existing local host data (genome + chunks).

    All host-specific paths and genome file patterns are read from
    config/organisms.yml via the organism registry — no per-host
    hard-coded paths or regex live here.
    """
    from organism_registry import get_host
    host = get_host(species)
    if host is None:
        print(f"Error: Unknown host '{species}'. Add an entry to config/organisms.yml.")
        return False
    if base_dir is None:
        base_dir = os.path.dirname(os.path.abspath(__file__))
    species_data_dir = (host.genome_dir if os.path.isabs(host.genome_dir)
                        else os.path.join(base_dir, host.genome_dir))
    chunk_dir = (host.transcript_chunks_dir if os.path.isabs(host.transcript_chunks_dir)
                 else os.path.join(base_dir, host.transcript_chunks_dir))
    local_release = get_local_release_number(host.genome_file_regex, species_data_dir)
    if not local_release:
        print(f"Error: No genome file matching '{host.genome_file_regex}' in {species_data_dir}")
        return False
    pat = re.compile(host.genome_file_regex)
    genome_file = None
    if os.path.isdir(species_data_dir):
        for fn in os.listdir(species_data_dir):
            m = pat.match(fn)
            if m and int(m.group(1)) == local_release:
                genome_file = os.path.join(species_data_dir, fn)
                break
    if not genome_file or not os.path.exists(genome_file):
        print(f"Error: Genome file for release {local_release} not found in {species_data_dir}")
        return False
    if not os.path.exists(chunk_dir):
        print(f"Error: Transcript chunks directory not found: {chunk_dir}")
        return False
    existing_chunks = [f for f in os.listdir(chunk_dir) if f.endswith('.fa')]
    if not existing_chunks:
        print(f"Error: No chunk .fa files in {chunk_dir}")
        return False
    print(f"Using local {species} data (release_{local_release}): {len(existing_chunks)} chunk files")
    return True

DEFAULT_DIRS = {
    'gene': 'gene_sequences',
    'probe': 'probe_sequences'
}
class samannotator:
    """SAM annotator """
    
    def __init__(self, gtf_dir='data/gencode_data'):
        self.gtf_dir = Path(gtf_dir)
        self.mappings = {}
        
    def _find_gtf_file(self, species):
        """Find GTF file for species and extract release number.

        The GTF directory is taken from the organism registry
        (config/organisms.yml → host.genome_dir). Falls back to the
        legacy `data/gencode_data/<species>/` layout if the host
        isn't in the registry (keeps microbiome catalogs working).
        """
        try:
            from organism_registry import get_host
            host = get_host(species)
            species_dir = Path(host.genome_dir) if host else (self.gtf_dir / species)
        except Exception:
            species_dir = self.gtf_dir / species
        if not species_dir.exists():
            return None, None

        
        for pattern in ('*.gtf', '*.gff3', '*.gff'):
            for file in species_dir.glob(pattern):
                match = re.search(r'release_(\d+)', file.name)
                release = int(match.group(1)) if match else None
                return file, release
        return None, None
    
    def _get_cache_file(self, species):
        """Get cache file path for species - stored in species directory."""
        species_cache_dir = self.gtf_dir / species / 'annotation_data'
        species_cache_dir.mkdir(parents=True, exist_ok=True)
        return species_cache_dir / f'{species}_transcript_gene_mappings.txt'
    
    def _get_cache_release(self, cache_file):
        """Get release number from cache file."""
        if not cache_file.exists():
            return None
        
        try:
            with open(cache_file, 'r', encoding='utf-8') as f:
                first_line = f.readline().strip()
                if first_line.startswith('#') and 'release_' in first_line:
                    match = re.search(r'release_(\d+)', first_line)
                    return int(match.group(1)) if match else None
        except Exception:
            pass
        return None
    
    def _load_cache(self, cache_file):
        """Load mappings from cache file (lightning fast)."""
        if not cache_file.exists():
            return False
        
        start = time.time()
        with open(cache_file, 'r', encoding='utf-8') as f:
            next(f)  
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) == 2:
                    self.mappings[parts[0]] = parts[1]
        
        print(f"Loaded {len(self.mappings):,} transcript→gene mappings ({time.time()-start:.3f}s)")
        return True
    
    def _extract_from_gtf(self, gtf_file, release, cache_file):
        """Extract transcript→gene mappings from GTF or GFF3.

        GTF format (Ensembl vertebrates):
            ... transcript_id "X"; gene_name "Y"; ...
        GFF3 format (Ensembl Plants, some non-vertebrate genomes):
            ... ID=transcript:X;Parent=gene:Y;Name=Z;...
        Both are handled here so a single attribute file (whatever Ensembl
        ships for the organism) is enough.
        """
        is_gff3 = str(gtf_file).lower().endswith(('.gff3', '.gff'))
        fmt = 'GFF3' if is_gff3 else 'GTF'
        print(f"Extracting transcript→gene mappings from {fmt} (release_{release})...")
        start = time.time()

        if not is_gff3:
            transcript_pattern = re.compile(r'transcript_id "([^"]+)"')
            gene_pattern = re.compile(r'gene_name "([^"]+)"')
            with open(gtf_file, 'r', encoding='utf-8') as f:
                for line in f:
                    if line.startswith('#'):
                        continue
                    if 'transcript_id' in line and 'gene_name' in line:
                        t_match = transcript_pattern.search(line)
                        g_match = gene_pattern.search(line)
                        if t_match and g_match:
                            self.mappings[t_match.group(1)] = g_match.group(1)
        else:
    
            t_id_re = re.compile(r'(?:^|;)ID=(?:transcript:)?([^;]+)')
            t_parent_re = re.compile(r'(?:^|;)Parent=(?:gene:)?([^;]+)')
            t_name_re = re.compile(r'(?:^|;)Name=([^;]+)')
            transcript_types = {
                'mRNA', 'transcript', 'ncRNA', 'rRNA', 'tRNA', 'snRNA',
                'snoRNA', 'miRNA', 'lnc_RNA', 'pseudogenic_transcript',
            }
            gene_names = {}
            with open(gtf_file, 'r', encoding='utf-8') as f:
                for line in f:
                    if line.startswith('#') or not line.strip():
                        continue
                    parts = line.split('\t')
                    if len(parts) < 9 or parts[2] != 'gene':
                        continue
                    attrs = parts[8]
                    g_match = re.search(r'(?:^|;)ID=(?:gene:)?([^;]+)', attrs)
                    n_match = t_name_re.search(attrs)
                    if g_match:
                        gid = g_match.group(1)
                        gene_names[gid] = n_match.group(1) if n_match else gid
            with open(gtf_file, 'r', encoding='utf-8') as f:
                for line in f:
                    if line.startswith('#') or not line.strip():
                        continue
                    parts = line.split('\t')
                    if len(parts) < 9 or parts[2] not in transcript_types:
                        continue
                    attrs = parts[8]
                    t_match = t_id_re.search(attrs)
                    p_match = t_parent_re.search(attrs)
                    if t_match and p_match:
                        tid = t_match.group(1)
                        gid = p_match.group(1)
                        self.mappings[tid] = gene_names.get(gid, gid)
        
        elapsed = time.time() - start
        print(f"Extracted {len(self.mappings):,} mappings in {elapsed:.2f}s")
        
        with open(cache_file, 'w', encoding='utf-8') as f:
            f.write(f"# Transcript to gene mappings from release_{release}\n")
            for tid, gname in self.mappings.items():
                f.write(f"{tid}\t{gname}\n")
        print(f"Cached mappings to {cache_file}")
    
    def _ensure_mappings_loaded(self, species):
        """Smart loading: use cache if valid, otherwise extract from GTF."""
        gtf_file, gtf_release = self._find_gtf_file(species)
        
        if not gtf_file:
            print(f"No GTF file found for {species} - annotation will be skipped")
            return False
        
        cache_file = self._get_cache_file(species)
        cache_release = self._get_cache_release(cache_file)
    
        if cache_release == gtf_release and self._load_cache(cache_file):
            print(f"Using cached mappings (release_{cache_release})")
            return True
    
        if cache_release and cache_release != gtf_release:
            print(f"GTF updated: release_{cache_release} → release_{gtf_release}")
        
        self._extract_from_gtf(gtf_file, gtf_release, cache_file)
        return True
    
    def annotate_sam(self, input_sam, output_sam, species):
        """Annotate SAM file with gene names."""
        print(f"\n{'='*80}")
        print("ANNOTATING SAM WITH GENE NAMES")
        print(f"{'='*80}")
    
        if not self.mappings:
            if not self._ensure_mappings_loaded(species):
                print("Skipping annotation - using original SAM")
                return input_sam
        
        print(f"Annotating: {os.path.basename(input_sam)} → {os.path.basename(output_sam)}")
        start = time.time()
        
        processed = 0
        annotated = 0
        headers = 0
        
        with open(input_sam, 'r', encoding='utf-8') as infile, open(output_sam, 'w', encoding='utf-8') as outfile:
            for line in infile:
                processed += 1
                
                if line.startswith('@'):
                    outfile.write(line)
                    headers += 1
                else:
                    fields = line.rstrip('\n').split('\t')
                    if len(fields) >= 3:
                        transcript_id = fields[2]
                        gene_name = self.mappings.get(transcript_id, transcript_id)
                        fields.insert(3, gene_name)
                        annotated += 1
                    
                    outfile.write('\t'.join(fields) + '\n')
        
        elapsed = time.time() - start
        print("Annotation complete!")
        print(f"Lines processed: {processed:,}")
        print(f"Headers: {headers:,}")
        print(f"Alignments annotated: {annotated:,}")
        print(f"Time: {elapsed:.3f}s ({processed/elapsed:,.0f} lines/sec)")
        print(f"Output: {output_sam}")
        
        return output_sam


def count_and_filter_gc(fasta_file, min_gc=40, max_gc=80):
    """Count probes and filter by GC content."""
    count = 0
    passing = []
    
    for record in SeqIO.parse(fasta_file, "fasta"):
        seq = str(record.seq).upper()
        if 'N' in seq:
            count += 1
            continue
        gc = (seq.count('G') + seq.count('C')) / len(seq) * 100
        if min_gc <= gc <= max_gc:
            passing.append(record)
        count += 1
    
    return count, passing

def validate_fasta_format(filepath):
    """Validate FASTA format and DNA alphabet. Returns (valid, error_message, sequences)"""
    sequences = []
    try:
        with open(filepath, 'r', encoding='utf-8') as f:
            current_header = None
            current_seq = []
            line_num = 0
            
            for line in f:
                line_num += 1
                line = line.strip()
                if not line:
                    continue
                    
                if line.startswith('>'):
                    if current_header is not None:
                        seq_str = ''.join(current_seq)
                        if not seq_str:
                            return False, f"Empty sequence for header: {current_header}", []
                        sequences.append((current_header, seq_str))
                    current_header = line[1:].strip()
                    if not current_header:
                        return False, f"Empty header at line {line_num}", []
                    current_seq = []
                else:
                    if not re.match(r'^[ATCGNatcgn]+$', line):
                        return False, f"Invalid DNA characters at line {line_num}. Only ATCGN allowed.", []
                    current_seq.append(line.upper())
            
            if current_header is not None:
                seq_str = ''.join(current_seq)
                if not seq_str:
                    return False, f"Empty sequence for header: {current_header}", []
                sequences.append((current_header, seq_str))
            
            if not sequences:
                return False, "No sequences found in FASTA file", []
                
            return True, None, sequences
            
    except (FileNotFoundError, PermissionError, UnicodeDecodeError, OSError) as e:
        return False, f"File error: {e}", []


def run(cmd, description, check_output_file=None):
    """Run a command with logging and timing."""
    print(f"\n{description}")
    print("-" * 60)
    print(f"Command: {' '.join(cmd) if isinstance(cmd, list) else cmd}")
    start = time.time()
    result = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if result.stdout:
        print(result.stdout.strip())
    if result.returncode != 0:
        print(f"{description} failed (exit {result.returncode})")
        if result.stderr:
            print(result.stderr)
        return False
    if check_output_file and not os.path.exists(check_output_file):
        print(f"Warning: expected output file not found: {check_output_file}")
        return False
    dur = time.time() - start
    print(f"{description} completed in {dur:.1f}s")
    return True

def _selected_microbiome_ids(args):
    """Microbiome IDs the run targets: the --microbiomes list, or [--species] as fallback."""
    if getattr(args, 'microbiomes', ''):
        return [m for m in (m.strip() for m in args.microbiomes.split(',')) if m]
    return [args.species]


_CATALOGUE_INDEX = {}


def _catalogue_index(args, registry):
    """CatalogueIndex (genome files, contig -> genome, species) of the selected
    catalogues; built once per run."""
    ids = tuple(_selected_microbiome_ids(args))
    if ids not in _CATALOGUE_INDEX:
        cats = []
        for mb_id in ids:
            found = registry.get_microbiome(mb_id)
            if found:
                cats.append((mb_id, found[1].display_name or mb_id, found[1].data_dir))
        index = CatalogueIndex(cats)
        for genome, skipped in index.duplicates:
            print(f"Warning: genome {genome} is in more than one selected catalogue; "
                  f"using the copy in {index.catalogue[genome]}, not {skipped}")
        _CATALOGUE_INDEX[ids] = index
    return _CATALOGUE_INDEX[ids]


def _resolve_target_genome(args, registry, scenario):
    """Check --target-genome before the run starts.

    Returns None (not set or not applicable: infer as before), 'none' (target
    not in the catalogue) or (genome_id, fasta_path). Returns False on an
    invalid genome id, which stops the run."""
    value = (args.target_genome or '').strip()
    if not value:
        return None
    if scenario != 'gene_sequence' or not args.align_microbiome:
        print(f"Note: --target-genome {value} ignored (it applies to gene input screened "
              f"against a microbiome catalogue)")
        return None
    if value.lower() == 'none':
        return 'none'
    genomes = _catalogue_index(args, registry).files
    if value not in genomes:
        print(f"Error: target genome '{value}' is not in the selected catalogue(s) "
              f"({', '.join(_selected_microbiome_ids(args))}).")
        return False
    return value, genomes[value]


def annotate_microbiome_sam(sam_file, microbiome_ids, _, align_host=False):
    """Add species annotations to SAM file for microbiome data."""
    metadata_files = [os.path.join('data', mb_id, 'genomes-all_metadata.tsv') for mb_id in microbiome_ids]
    metadata_files = [f for f in metadata_files if os.path.exists(f)]

    if not metadata_files:
        print(f"Warning: No metadata files found for: {', '.join(microbiome_ids)}")
        return False

    print(f"\nAnnotating SAM file with species information from {', '.join(metadata_files)}...")

    genome_to_species = {}
    try:
        for metadata_file in metadata_files:
            with open(metadata_file, 'r', encoding='utf-8') as f:
                for i, line in enumerate(f):
                    if i == 0:
                        continue
                    parts = line.strip().split('\t')
                    if len(parts) >= 15:
                        genome = parts[0]
                        lineage = parts[14]
                        match = re.search(r's__([^;]+)', lineage)
                        if match:
                            species_name = match.group(1)
                            genome_to_species[genome] = species_name
    except Exception as e:
        print(f"Error reading metadata: {e}")
        return False

    print(f"Loaded {len(genome_to_species)} genome-to-species mappings")
    
    annotated_sam = sam_file.replace('.sam', '_annotated.sam')
    
    try:
        transcript_to_gene = {}
        if align_host:
            from organism_registry import host_for_microbiome
            host_obj = host_for_microbiome(microbiome_ids[0])
            host_species = host_obj.id if host_obj else None
            if host_species:
                ann = samannotator()
                ann._ensure_mappings_loaded(host_species)
                transcript_to_gene = ann.mappings

        with open(sam_file, 'r', encoding='utf-8') as inf, \
            open(annotated_sam, 'w', encoding='utf-8') as outf:
            
            for line in inf:
                if line.startswith('@'):
                    outf.write(line)
                else:
                    parts = line.strip().split('\t')
                    if len(parts) >= 11:
                        rname = parts[2]
                        
                        if rname.startswith('MGYG'):
                            genome = rname.split('_')[0] if '_' in rname else rname
                            species_name = genome_to_species.get(genome, 'Unknown')
                        elif rname.startswith('ENST') or rname.startswith('ENSMUST'):
                            transcript_base = rname.split('.')[0]
                            species_name = transcript_to_gene.get(transcript_base, transcript_to_gene.get(rname, 'Unknown'))
                        else:
                            species_name = 'Unknown'
                        
                        outf.write(line.strip() + f'\tSP:Z:{species_name}\n')
                    else:
                        outf.write(line)
        
        print(f"Created annotated SAM: {annotated_sam}")
        return True
        
    except Exception as e:
        print(f"Error annotating SAM file: {e}")
        return False
def generate_14mers(sequence, k=14):
    """Generate all possible k-mers from a sequence."""
    return [sequence[i:i+k] for i in range(len(sequence) - k + 1)]


def get_jellyfish_db(genome_files, k, species, threads=1):
    """Get or build a Jellyfish k-mer count database for a species.
    Database is cached in the species data directory for reuse across runs.
    """
    jellyfish = 'jellyfish'
    species_dir = os.path.dirname(genome_files[0])
    db_path = os.path.join(species_dir, f'kmer_{k}mer_counts.jf')

    if os.path.exists(db_path):
        print(f"  Using pre-built Jellyfish database: {db_path}")
        return db_path

    print(f"  Building Jellyfish database (one-time, will be cached for future runs)...")
    # shell=True is required here: the command is a genuine shell pipeline that
    # streams the concatenated genomes into Jellyfish via /dev/fd/0. Every
    # interpolated path therefore goes through shlex.quote() rather than the
    # hand-written single quotes used previously, which a path containing a
    # quote character would have escaped straight into arbitrary command
    # execution.
    file_list = ' '.join(shlex.quote(f) for f in genome_files)
    cmd = (
        f"cat {file_list} | {shlex.quote(jellyfish)} count "
        f"-m {int(k)} -s 5G -t {int(threads)} -C -o {shlex.quote(db_path)} /dev/fd/0"
    )
    proc = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        print(f"Warning: Jellyfish count failed: {proc.stderr}")
        return None
    return db_path


def query_jellyfish_db(db_path, kmer_fasta):
    """Query k-mer counts from a Jellyfish database. Returns dict of {original_kmer: count}.
    Jellyfish outputs canonical forms, so we read the input FASTA to map back to original k-mers.
    """
    jellyfish = 'jellyfish'
    original_kmers = []
    with open(kmer_fasta, 'r', encoding='utf-8') as f:
        for line in f:
            if not line.startswith('>'):
                original_kmers.append(line.strip().upper())

    cmd = [jellyfish, 'query', '-s', kmer_fasta, db_path]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    counts = {}
    if proc.returncode == 0:
        lines = [l for l in proc.stdout.strip().split('\n') if l]
        for i, line in enumerate(lines):
            parts = line.split()
            if len(parts) == 2 and i < len(original_kmers):
                counts[original_kmers[i]] = int(parts[1])
    return counts


def _gpu_kmer_enabled(args, k):
    """Whether GPU k-mer counting should be used for this step."""
    mode = getattr(args, 'gpu', 'auto')
    if mode == 'off':
        return False
    try:
        from gpu_kmer import gpu_available, MAX_GPU_K
    except Exception as e:
        if mode == 'on':
            print(f"  Warning: --gpu on but GPU engine unavailable ({e}); using Jellyfish")
        return False
    if k > MAX_GPU_K:
        if mode == 'on':
            print(f"  Warning: k={k} exceeds GPU limit ({MAX_GPU_K}); using Jellyfish for this step")
        return False
    if not gpu_available():
        if mode == 'on':
            print("  Warning: --gpu on but no usable GPU/CuPy detected; using Jellyfish")
        return False
    return True


def genome_kmer_counts(files, k, wanted_kmers, args, kmer_fasta, device=0,
                       threads=1, label='genome'):
    """Canonical genome k-mer counts for `wanted_kmers`.

    Uses the GPU engine when enabled/available (equivalent to `jellyfish -C`
    query, validated for parity); otherwise builds/queries a Jellyfish DB.
    Returns {wanted_kmer: count} or None on failure.
    """
    if _gpu_kmer_enabled(args, k):
        from gpu_kmer import canonical_counts
        workers = threads if threads and threads > 0 else None
        return canonical_counts(files, k, wanted_kmers,
                                device=device, workers=workers)
    db_path = get_jellyfish_db(files, k, label, threads)
    if not db_path:
        return None
    return query_jellyfish_db(db_path, kmer_fasta)


def count_self_genome_kmer_hits(sequences, k, probe_kmers):
    """Canonical occurrences of each probe k-mer within its own-genome sequences.

    Matches Jellyfish `-C` canonical counting (each genome position contributes
    to the canonical form of its k-mer) but only tracks the given probe k-mers,
    so there is no per-position reverse-complement over whole genomes. Returns
    {probe_kmer: count}. Used to subtract a probe's own-genome hits from the
    combined-genome count so only OTHER genomes count as off-target.
    """
    rc_of = {}
    wanted = set()
    for pk in probe_kmers:
        rc = str(Seq(pk).reverse_complement())
        rc_of[pk] = rc
        wanted.add(pk)
        wanted.add(rc)

    literal_counts = {}
    for seq in sequences:
        s = seq.upper()
        for i in range(len(s) - k + 1):
            kmer = s[i:i+k]
            if kmer in wanted:
                literal_counts[kmer] = literal_counts.get(kmer, 0) + 1

    counts = {}
    for pk in probe_kmers:
        rc = rc_of[pk]
        if rc == pk:
            counts[pk] = literal_counts.get(pk, 0)
        else:
            counts[pk] = literal_counts.get(pk, 0) + literal_counts.get(rc, 0)
    return counts


def find_source_genome_sequences(chrom_files, source_transcripts):
    """Find all sequences from the source in the database chunk files.

    Microbiome (MGYG-style, e.g. `MGYG000000001_1`): match every contig whose
    ID starts with the genome prefix (`MGYG000000001_*`).
    Host (ENST/ENSMUST, e.g. `ENST00000275493.7`): exact-match the transcript
    ID, version-tolerant — so all isoforms of the source gene contribute their
    k-mers to the self-exclusion set.
    """
    source_prefixes = set()
    source_ids = set()
    source_ids_versionless = set()
    for tid in source_transcripts:
        parts = tid.rsplit('_', 1)
        if len(parts) == 2 and parts[1].isdigit():
            source_prefixes.add(parts[0] + '_')
        else:
            source_ids.add(tid)
            source_ids_versionless.add(tid.split('.', 1)[0])

    # Fast path: a microbiome genome's contigs (MGYG000000001_* etc.) live in a
    # single file named by the genome id (MGYG000000001.fa), so read only that
    # file instead of scanning the whole database. Host transcript ids (ENST…)
    # are not filename-addressable, so if any are present fall back to a full
    # scan. The prefix/id matching below is unchanged, so the result is identical.
    candidates = None
    if source_prefixes and not source_ids:
        genome_ids = {p[:-1] for p in source_prefixes}
        cand = [f for f in chrom_files
                if os.path.splitext(os.path.basename(f))[0] in genome_ids]
        if cand:
            candidates = cand
    if candidates is None:
        candidates = chrom_files

    source_seqs = []
    for chrom_file in candidates:
        for rec in SeqIO.parse(chrom_file, "fasta"):
            rid = rec.id
            if source_prefixes and any(rid.startswith(p) for p in source_prefixes):
                source_seqs.append(str(rec.seq))
                continue
            if rid in source_ids or rid.split('.', 1)[0] in source_ids_versionless:
                source_seqs.append(str(rec.seq))
    return source_seqs


def _kmer_screen_groups(species, args, registry):
    """[(reference_id, files, is_host_in_microbe_run)] screened by the k-mer check.

    Microbiome runs screen each selected catalogue and, when --align-host is
    also set, the host transcriptome (no self-exclusion there: microbe mode
    treats every host hit as off-target). Host runs screen the host only."""
    groups = []
    if registry.is_microbiome_species(species):
        host_obj, _ = registry.get_microbiome(species)
        if args.align_microbiome:
            for mb_id in _selected_microbiome_ids(args):
                _, mb_obj = registry.get_microbiome(mb_id)
                if mb_obj and os.path.exists(mb_obj.data_dir):
                    files = [os.path.join(mb_obj.data_dir, f) for f in os.listdir(mb_obj.data_dir)
                             if f.endswith('.fa') or f.endswith('.fna')]
                    if files:
                        groups.append((mb_id, files, False))
        if args.align_host and host_obj and host_obj.transcript_chunks_dir:
            host_dir = host_obj.transcript_chunks_dir
            if os.path.exists(host_dir):
                files = [os.path.join(host_dir, f) for f in os.listdir(host_dir) if f.endswith('.fa')]
                if files:
                    groups.append((host_obj.id, files, args.align_microbiome))
    else:
        host_obj = registry.get_host(species)
        chrom_dir = host_obj.transcript_chunks_dir if host_obj else None
        if chrom_dir and os.path.exists(chrom_dir):
            files = [os.path.join(chrom_dir, f) for f in os.listdir(chrom_dir) if f.endswith('.fa')]
            if files:
                groups.append((species, files, False))
    return groups


def _reference_dir(registry, ref_id):
    """Directory holding a reference's FASTA files (and kmer_occupancy.json)."""
    host = registry.get_host(ref_id)
    if host is not None:
        return host.transcript_chunks_dir
    found = registry.get_microbiome(ref_id)
    if found:
        return found[1].data_dir
    return None


def _reference_name(registry, ref_id):
    """Human-readable reference name for reports (falls back to the id)."""
    host = registry.get_host(ref_id)
    if host is not None:
        return f"{host.display_name} Transcriptome"
    found = registry.get_microbiome(ref_id)
    if found:
        return found[1].display_name
    return ref_id


def _parse_kmer_lengths(text):
    """'human=18,gut-microbe=21' -> {'human': 18, 'gut-microbe': 21}."""
    result = {}
    for item in (text or '').split(','):
        item = item.strip()
        if not item:
            continue
        ref_id, sep, value = item.partition('=')
        if not sep or not value.strip().isdigit():
            raise ValueError(f"bad --kmer-lengths entry '{item}' (expected id=k)")
        result[ref_id.strip()] = int(value)
    return result


def _format_rate(rate):
    return "n/a" if rate is None else f"{rate:.1%}"


def resolve_kmer_lengths(args, registry, output_base):
    """Pick the k for each screened reference and record its pass rate.

    Precedence per reference: --kmer-lengths entry, then --kmer-length, then
    the default from its occupancy table for the longest probe, then a
    fallback (k = 18 for host transcriptomes, 21 for microbial catalogues,
    capped at the shortest probe) with a warning if the reference has no
    usable table. A table whose fingerprint no longer matches the reference's
    files is out of date and treated as missing. Sets args.kmer_k ({ref: k})
    and args.kmer_screen_info, writes kmer_screen.json, and returns False
    (after printing why) if a k is invalid for these probes."""
    from kmer_occupancy import (STATUS_STALE, TARGET_PASS_RATE, default_k, fallback_k,
                                load_checked, pass_rate)

    min_len = int(args.probe_length)
    max_len = int(getattr(args, 'probe_length_max', None) or args.probe_length)
    try:
        explicit = _parse_kmer_lengths(args.kmer_lengths)
    except ValueError as exc:
        print(f"Error: {exc}")
        return False

    refs = [label for label, _f, _h in _kmer_screen_groups(args.species, args, registry)]
    unknown = set(explicit) - set(refs)
    if unknown:
        print(f"Warning: --kmer-lengths names reference(s) not screened in this run: "
              f"{', '.join(sorted(unknown))}")

    print(f"\nK-mer screen settings (target: random-probe pass rate >= {TARGET_PASS_RATE:.0%}; "
          f"probe length {min_len}" + (f"-{max_len}" if max_len != min_len else "") + " bp)")
    kmer_k, info = {}, {}
    for ref in refs:
        directory = _reference_dir(registry, ref)
        table, record, status = load_checked(directory) if directory else ({}, None, None)
        record = record or {}
        user_set = ref in explicit or args.kmer_length is not None
        if status == STATUS_STALE:
            record = {}
            if user_set:
                # The fallback path below warns for itself; here k is the user's.
                print(f"  Warning: occupancy table out of date for {ref} (its files changed "
                      f"since the table was built); pass rate unknown. Rebuild with "
                      f"build_kmer_occupancy.py --refs {ref}")
        if ref in explicit:
            k, source = explicit[ref], "set by user"
        elif args.kmer_length is not None:
            k, source = args.kmer_length, "set by user"
        else:
            k = None
            if table:
                k, _rate, met = default_k(table, max_len)
                source = f"default for L={max_len}"
                if k is not None and not met:
                    source += f" (no k reaches {TARGET_PASS_RATE:.0%}; best available)"
                why = "no tabulated k fits this probe length"
            elif status == STATUS_STALE:
                why = "occupancy table out of date"
            else:
                why = "no kmer_occupancy.json for this reference"
            if k is None:
                is_host = registry.get_host(ref) is not None
                fb = fallback_k(is_host)
                kind = "host transcriptome" if is_host else "microbial catalogue"
                source = f"fallback k={fb} for a {kind} ({why})"
                k = fb
                if status == STATUS_STALE:
                    print(f"  Warning: occupancy table out of date for {ref} (its files changed "
                          f"since the table was built); using fallback k={fb} ({kind}). Its pass "
                          f"rate is unknown. Rebuild with build_kmer_occupancy.py --refs {ref}")
                else:
                    print(f"  Warning: {ref}: {why}; using fallback k={fb} ({kind}). Its pass rate "
                          f"is unknown. Build the table with build_kmer_occupancy.py --refs {ref}")
            if k > min_len:
                print(f"  Warning: {ref} k={k} exceeds the shortest probe ({min_len} bp); "
                      f"using k={min_len}")
                source += f", capped at shortest probe ({min_len} bp)"
                k = min_len

        if k < 14:
            print(f"Error: K-mer length {k} for {ref} is too small. Minimum k-mer length is 14.")
            return False
        if k > min_len:
            print(f"Error: K-mer length ({k}) for {ref} exceeds the shortest probe ({min_len} bp). "
                  f"Lower it to at most {min_len} bp and try again.")
            return False

        occ = table.get(k)
        rate_min = pass_rate(table, k, min_len)
        rate_max = pass_rate(table, k, max_len)
        if not table:
            rate_text = ("unknown (occupancy table out of date)" if status == STATUS_STALE
                         else "unknown (no occupancy table)")
        elif occ is None:
            rate_text = "unknown (k not in occupancy table)"
        elif min_len == max_len:
            rate_text = f"{_format_rate(rate_min)} at L={min_len}"
        else:
            rate_text = (f"{_format_rate(rate_max)} at L={max_len} to "
                         f"{_format_rate(rate_min)} at L={min_len}")
        kmer_k[ref] = k
        info[ref] = {
            'name': _reference_name(registry, ref),
            'k': k,
            'source': source,
            'occupancy': occ,
            'pass_rate_min_length': rate_min,
            'pass_rate_max_length': rate_max,
            'pass_rate_text': rate_text,
            'probe_length_min': min_len,
            'probe_length_max': max_len,
            'occupancy_built_at': record.get('built_at'),
        }
        occ_text = f"occupancy {occ:.4g}" if occ is not None else "occupancy not tabulated"
        print(f"  {ref}: k={k} [{source}]; {occ_text}; random-probe pass rate {rate_text}")

    args.kmer_k = kmer_k
    args.kmer_screen_info = info
    with open(os.path.join(output_base, 'kmer_screen.json'), 'w', encoding='utf-8') as fh:
        json.dump({'target_pass_rate': TARGET_PASS_RATE, 'references': info}, fh, indent=2)
    return True


def check_14mer_safety(probes_file, species, output_base, args, source_transcripts=None,
                       genome_self_match=False, precomputed_group_counts=None,
                       source_genome_file=None):
    """Check if k-mers from on-target probes have off-target genome matches.

    Each reference is screened at its own k (`args.kmer_k`, {reference_id: k},
    set by resolve_kmer_lengths). A probe is unsafe if any of its k-mers occurs
    off-target in any reference. When `precomputed_group_counts`
    ({reference_id: {kmer: count}}) is provided — computed during the fused GPU
    alignment scan — the genome files are not scanned again.

    `source_genome_file` (microbiome gene input): the source genome's FASTA.
    Its k-mers are excluded only in the catalogue holding that file, and the
    other catalogues are not searched for it.
    """
    print("\nChecking k-mer safety for on-target probes...")
    probes = list(SeqIO.parse(probes_file, "fasta"))
    if not probes:
        return probes_file

    from organism_registry import load_registry as _load_reg_kmer
    _reg = _load_reg_kmer()
    db_groups = _kmer_screen_groups(species, args, _reg)
    if not db_groups:
        print("Warning: No genome files found for k-mer safety check")
        return probes_file

    threads = args.parallelism or cpu_count()
    unsafe_probes = set()
    probe_match_details = {}   # {probe_id: {reference_id: n_offtarget_kmers}}
    unsafe_by_group = {}
    screened = 0

    for label, files, host_in_microbe_run in db_groups:
        k = args.kmer_k[label]
        probe_to_kmers = {p.id: generate_14mers(str(p.seq), k) for p in probes}
        unique_kmers = set()
        for kmers in probe_to_kmers.values():
            unique_kmers.update(kmers)
        kmer_list = sorted(unique_kmers)

        have_precomputed = (precomputed_group_counts is not None and
                            label in precomputed_group_counts)
        if have_precomputed:
            backend = "fused GPU scan (precomputed)"
        else:
            backend = f"GPU (device {args.gpu_device})" if _gpu_kmer_enabled(args, k) else "Jellyfish"
        print(f"  [{label}] k={k}: {len(unique_kmers):,} unique {k}-mers from {len(probes)} probes "
              f"({len(files)} files) [{backend}]")

        query_start = time.time()
        if have_precomputed:
            counts = precomputed_group_counts[label]
        else:
            temp_kmer_file = os.path.join(output_base, f'temp_kmers_{label}.fa')
            with open(temp_kmer_file, 'w', encoding='utf-8') as f:
                for i, kmer in enumerate(kmer_list):
                    f.write(f">kmer_{i}\n{kmer}\n")
            try:
                counts = genome_kmer_counts(files, k, kmer_list, args, temp_kmer_file,
                                            device=args.gpu_device, threads=threads,
                                            label=label)
            finally:
                os.remove(temp_kmer_file)
        if counts is None:
            print(f"  Error: Failed to count k-mers for {label}, skipping")
            continue
        screened += 1
        print(f"    Queried {len(counts):,} k-mers in {time.time() - query_start:.2f}s")

        # Self-exclusion (never for the host in a microbe run: every host hit
        # is off-target there). Gene input: the source genome/transcripts.
        # Microbiome probe input: each probe's own genome, matched by id.
        source_counts = {}
        per_probe_source = {}
        if not host_in_microbe_run:
            if source_genome_file:
                src_real = os.path.realpath(source_genome_file)
                if any(os.path.realpath(f) == src_real for f in files):
                    source_seqs = [str(r.seq) for r in SeqIO.parse(source_genome_file, "fasta")]
                    source_counts = count_self_genome_kmer_hits(source_seqs, k, unique_kmers)
                    print(f"    Counted source-genome self-matches for {len(source_counts):,} "
                          f"probe k-mers (self-match exclusion)")
                else:
                    print("    Source genome not in this catalogue: every match is off-target")
            elif source_transcripts:
                source_seqs = find_source_genome_sequences(files, source_transcripts)
                if source_seqs:
                    source_counts = count_self_genome_kmer_hits(source_seqs, k, unique_kmers)
                    print(f"    Counted source-genome self-matches for {len(source_counts):,} "
                          f"probe k-mers (self-match exclusion)")
            if genome_self_match:
                from probe_classifier import same_genome
                own_seqs = {p.id: [] for p in probes}
                for chrom_file in files:
                    for rec in SeqIO.parse(chrom_file, "fasta"):
                        for pid in own_seqs:
                            if same_genome(pid, rec.id):
                                own_seqs[pid].append(str(rec.seq))
                                break
                for p in probes:
                    if own_seqs[p.id]:
                        per_probe_source[p.id] = count_self_genome_kmer_hits(
                            own_seqs[p.id], k, probe_to_kmers[p.id])
                print(f"    Per-probe self-genome k-mer exclusion: "
                      f"{len(per_probe_source)}/{len(probes)} probes matched a genome")

        group_unsafe = set()
        self_matches = 0
        other_matches = 0
        for probe_id, kmers in probe_to_kmers.items():
            src = per_probe_source.get(probe_id, source_counts)
            for kmer in kmers:
                genome_count = counts.get(kmer, 0)
                off_target = genome_count - src.get(kmer, 0)
                if off_target > 0:
                    other_matches += 1
                    group_unsafe.add(probe_id)
                    d = probe_match_details.setdefault(probe_id, {})
                    d[label] = d.get(label, 0) + 1
                elif genome_count > 0:
                    self_matches += 1
        unsafe_by_group[label] = len(group_unsafe)
        unsafe_probes |= group_unsafe
        print(f"    Self matches (excluded): {self_matches:,}; off-target matches: {other_matches:,}; "
              f"unsafe probes: {len(group_unsafe)}")

    # Per-probe off-target k-mer counts per reference, kept for the record
    # the optional sample check reads (probe_screen.json).
    args.kmer_probe_details = probe_match_details
    args.kmer_screened_refs = [label for label, _f, _h in db_groups]

    if not screened:
        print("Error: Failed to query any genome database, falling back to no k-mer filter")
        return probes_file

    print("K-mer filtering complete:")
    print(f"  Unsafe probes (off-target k-mer matches): {len(unsafe_probes)}")

    all_probe_ids = {p.id for p in probes}
    safe_probes_ids = all_probe_ids - unsafe_probes
    screen_info = getattr(args, 'kmer_screen_info', {}) or {}

    match_report_file = f'{output_base}/kmer_matches_report.txt'
    with open(match_report_file, 'w', encoding='utf-8') as f:
        f.write("K-mer Match Report\n")
        f.write("=" * 80 + "\n\n")
        f.write("Screen per reference (pass rate = chance a random probe of this length\n"
                "has no k-mer in the reference: (1 - occupancy)^(L - k + 1))\n\n")
        for label, _files, _h in db_groups:
            info = screen_info.get(label, {})
            f.write(f"  {label}: k={args.kmer_k[label]}")
            if info.get('occupancy') is not None:
                f.write(f", occupancy={info['occupancy']:.4g}")
            if info.get('pass_rate_text'):
                f.write(f", pass rate {info['pass_rate_text']}")
            if info.get('source'):
                f.write(f" [{info['source']}]")
            f.write(f"; unsafe probes: {unsafe_by_group.get(label, 0)}\n")
        f.write("\n")
        f.write(f"Total probes checked: {len(probes)}\n")
        f.write(f"Unsafe probes (k-mer matches): {len(unsafe_probes)}\n")
        f.write(f"Safe probes (no matches): {len(safe_probes_ids)}\n\n")

        f.write("=" * 80 + "\n")
        f.write("UNSAFE PROBES\n")
        f.write("=" * 80 + "\n\n")
        for probe_id in sorted(unsafe_probes):
            d = probe_match_details.get(probe_id, {})
            f.write(f"{probe_id}:\n")
            f.write(f"  Total off-target k-mer matches: {sum(d.values())}\n")
            if len(db_groups) > 1:
                for label in sorted(d):
                    f.write(f"    {label} (k={args.kmer_k[label]}): {d[label]}\n")
            f.write("\n")

    safe_probes_file = f'{output_base}/safe_probes.fa'
    safe_probes = [p for p in probes if p.id not in unsafe_probes]
    SeqIO.write(safe_probes, safe_probes_file, "fasta")

    print("Safety check results:")
    print(f"  Total non-aligned probes: {len(probes)}")
    print(f"  Unsafe probes (have k-mer matches): {len(unsafe_probes)}")
    print(f"  Safe probes: {len(safe_probes)}")
    print(f"  Safe probes written to: {safe_probes_file}")
    print(f"  Match details report: {match_report_file}")

    return safe_probes_file


PROBE_SCREEN_FILE = 'probe_screen.json'


def write_probe_screen(output_base, args, scenario, candidate_probes, stages,
                       precomputed_group_counts, host_id, self_info):
    """Record why each candidate probe was kept or rejected, with the settings
    used, for the optional sample check (core/sample_check.py). Writing it
    changes nothing in this run's results.

    `stages` is {probe_id: 'kept' | 'alignment' | 'host_alignment' | 'kmer'}.
    Host k-mer hits (number of the probe's k-mers found in the host at the
    host's k) come from the fused scan, which counts every candidate; without
    it they are known only for probes that reached the k-mer stage."""
    details = getattr(args, 'kmer_probe_details', None) or {}
    screened = set(getattr(args, 'kmer_screened_refs', None) or [])
    host_counts = None
    if host_id and precomputed_group_counts and host_id in precomputed_group_counts:
        host_counts = precomputed_group_counts[host_id]
    host_k = args.kmer_k.get(host_id) if host_id else None

    probes = {}
    for rec in candidate_probes:
        pid = rec.id
        stage = stages.get(pid, 'other')
        entry = {'stage': stage}
        if stage == 'kmer':
            entry['kmer_offtarget'] = details.get(pid, {})
        if host_id:
            if host_counts is not None:
                seq = str(rec.seq).upper()
                entry['host_kmer_hits'] = sum(1 for km in generate_14mers(seq, host_k)
                                              if host_counts.get(km, 0) > 0)
            elif stage in ('kept', 'kmer') and host_id in screened:
                entry['host_kmer_hits'] = details.get(pid, {}).get(host_id, 0)
            else:
                entry['host_kmer_hits'] = None
        probes[pid] = entry

    record = {
        'version': 1,
        'species': args.species,
        'microbiomes': _selected_microbiome_ids(args),
        'host': host_id,
        'scenario': scenario,
        'max_mismatches': args.max_mismatches,
        'max_bulges': args.max_bulges,
        'probe_length_min': int(args.probe_length),
        'probe_length_max': int(getattr(args, 'probe_length_max', None) or args.probe_length),
        'rna_dna_tm': bool(args.rna_dna_tm),
        'kmer_k': dict(args.kmer_k),
        'self': self_info,
        'probes': probes,
    }
    try:
        with open(os.path.join(output_base, PROBE_SCREEN_FILE), 'w', encoding='utf-8') as fh:
            json.dump(record, fh)
    except OSError as exc:
        print(f"Warning: could not write {PROBE_SCREEN_FILE}: {exc}")


WHOLE_CATALOGUE_FASTA = 'safe_probes_whole_catalogue.fa'
WHOLE_CATALOGUE_SCORES = 'safe_probes_whole_catalogue_scores.csv'  # written as .txt


def apply_sample_strains(output_base, args, candidate_probes, safe_records):
    """The user listed the strains in their sample (--sample-strains). Keep the
    whole-catalogue safe set as its own files, run the sample check
    (core/sample_check.py) and make the sample safe set the job's safe set:
    whole-catalogue safe probes without a k_list match to a listed strain,
    plus probes rescued because their only off-target hits are outside the
    list. Returns the new safe records. If the check fails, the safe set stays
    the whole-catalogue set and sample_check.json records the failure."""
    from sample_check import RESULT_FILE, run as run_sample_check, write_result

    with open(args.sample_strains, encoding='utf-8') as fh:
        tokens = [str(t) for t in json.load(fh)]
    print("\n" + "=" * 80)
    print(f"SAMPLE STRAINS: {len(tokens)} listed")
    print("=" * 80)

    whole_fa = os.path.join(output_base, WHOLE_CATALOGUE_FASTA)
    SeqIO.write(safe_records, whole_fa, 'fasta')
    whole_scores = os.path.join(output_base, WHOLE_CATALOGUE_SCORES)
    if safe_records:
        write_probe_metrics_report(whole_fa, whole_scores, rna_dna_hybrid=args.rna_dna_tm)
    else:
        with open(whole_scores.replace('.csv', '.txt'), 'w', encoding='utf-8') as f:
            f.write("No safe probes found\n")

    try:
        result = run_sample_check(output_base, tokens)
    except Exception as exc:  # keep the job's whole-catalogue result
        traceback.print_exc()
        write_result(output_base, {'status': 'failed', 'strains_input': tokens, 'error': str(exc)})
        print(f"WARNING: sample check failed ({exc}); the safe probes are the whole-catalogue set")
        return safe_records
    result['strains_input'] = tokens
    write_result(output_base, result)

    by_id = {r.id: r for r in candidate_probes}
    by_id.update({r.id: r for r in safe_records})
    sample_records = [by_id[p] for p in result['sample_safe_ids'] if p in by_id]
    with open(os.path.join(output_base, 'safe_probes.fa'), 'w', encoding='utf-8') as out:
        SeqIO.write(sample_records, out, 'fasta')

    c = result['counts']
    k = result.get('kmer') or {}
    print(f"Listed genomes used: {len(result['listed'])}; names not screened: {len(result['unresolved'])}")
    if k:
        print(f"k for the listed genomes: {k['k']} (pass rate {k['pass_rate']:.1%} at L={k['probe_length']}; "
              f"cap {k['k_cap']})")
    print(f"Whole-catalogue safe probes: {c['whole_catalogue_safe']:,} -> {WHOLE_CATALOGUE_FASTA}")
    print(f"Flagged (match a listed strain at k={k.get('k')}; left out of the sample set): {c['flagged']:,}")
    print(f"Rescued (off-target only outside the list): {c['rescued']:,}")
    print(f"Safe probes in your sample: {c['sample_safe']:,} -> safe_probes.fa ({RESULT_FILE})")
    return sample_records


def main():
    """Main pipeline logic."""
    parser = argparse.ArgumentParser(description="Probe design")

    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument("--gene-sequence", "-gs", help="Gene sequence in FASTA format (pasted text)")
    input_group.add_argument("--probe-sequence", "-ps", help="Probe sequence in FASTA format (pasted text)")
    input_group.add_argument("--gene-sequence-stdin", action="store_true", help="Read gene sequence from stdin")
    input_group.add_argument("--probe-sequence-stdin", action="store_true", help="Read probe sequence from stdin")

    parser.add_argument("--species", "-s", default="human", help="Species (human or mouse)")
    parser.add_argument("--microbiomes", default="", help="Comma-separated microbiome IDs to align against (defaults to --species)")
    parser.add_argument("--probe-length", type=int, default=36, help="Probe length (auto-detected if probes provided)")
    parser.add_argument("--max-mismatches", type=int, default=2, help="Max mismatches allowed in alignments")
    parser.add_argument("--max-bulges", type=int, default=0,
                        help="Max bulges (indels) allowed in alignments (default: 0, no bulges)")
    parser.add_argument("--parallelism", "-p", type=int, default=None, help="Number of parallel worker threads")
    parser.add_argument("--task-id", help="Task ID for organizing outputs")
    parser.add_argument("--kmer-length", type=int, default=None,
                       help="K-mer length for every reference's safety check (minimum: 14). "
                            "Default: per reference, the smallest k whose random-probe pass "
                            "rate is >= 90%% (from its kmer_occupancy.json); without a usable "
                            "table, 21 for a microbial catalogue or 18 for a host transcriptome.")
    parser.add_argument("--kmer-lengths", default="",
                       help="Per-reference k, e.g. 'human=18,gut-microbe=21'. Overrides "
                            "--kmer-length and the default for the references listed.")
    parser.add_argument("--skip-annotation", action="store_true",
                       help="Skip gene name annotation of SAM files")
    parser.add_argument("--align-microbiome", action="store_true", default=False,
                   help="Align against microbiome genomes")
    parser.add_argument("--align-host", action="store_true", default=False,
                    help="Align against host transcriptome")
    parser.add_argument("--tm-range", type=str, default=None,
                    help="Tm filter range in °C, e.g. 42-47. Gene input defaults "
                         "to 42-47; probe input applies no Tm filter unless this "
                         "is given.")
    parser.add_argument("--rna-dna-tm", action="store_true", default=False,
                    help="Compute Tm with the RNA/DNA hybrid table (R_DNA_NN1) "
                         "instead of DNA/DNA.")
    parser.add_argument("--gc-range", type=str, default=None,
                    help="GC content filter range in percent, e.g. 40-80. Gene "
                         "input defaults to 40-80; probe input applies no GC filter "
                         "unless this is given.")
    parser.add_argument("--host-internal-mode", action="store_true", default=False,
                    help="Host-internal design: keep only probes whose every alignment is to the source transcript (rejects non-aligned and cross-transcript-aligned probes)")
    parser.add_argument("--microbe-mode", action="store_true", default=False,
                    help="Microbial probe design: treat input as microbial regardless of header. Skip source inference for host targets so every host alignment counts as off-target.")
    parser.add_argument("--target-genome", default="",
                    help="Microbiome gene input: the catalogue genome the input gene comes from "
                         "(e.g. MGYG000000196); all its contigs count as self. 'none' = the target "
                         "is not in the catalogue, so every alignment is off-target. Default: infer "
                         "the source from exact probe matches.")
    parser.add_argument("--sample-strains", default="",
                    help="Optional JSON file: a list of the strains present in the sample (genome "
                         "ids or species names). The job screens the whole catalogue as usual, then "
                         "the safe set becomes the probes safe in that sample (see "
                         "core/sample_check.py); the whole-catalogue set is kept as "
                         "safe_probes_whole_catalogue.fa.")
    parser.add_argument("--gpu", choices=["auto", "on", "off"], default="auto",
                    help="GPU-accelerated k-mer counting: auto (use GPU if available), on (require GPU), off (force Jellyfish). Default: auto")
    parser.add_argument("--gpu-device", type=int, default=0,
                    help="CUDA device index for single-GPU k-mer counting (default: 0)")
    parser.add_argument("--gpu-devices", default="all",
                    help="CUDA devices for alignment: 'all' to shard across every GPU "
                         "(default), or a comma-separated list e.g. '0,1' or '0' to pin.")

    args = parser.parse_args()
    if args.probe_length < 14 or args.probe_length > 50:
        print(f"Error: Probe length must be between 14 and 50 bp, got {args.probe_length}.")
        sys.exit(1)
    if args.max_bulges < 0:
        print(f"Error: Max bulges must be >= 0, got {args.max_bulges}.")
        sys.exit(1)
    if args.gene_sequence_stdin:
        args.gene_sequence = sys.stdin.read()
    elif args.probe_sequence_stdin:
        args.probe_sequence = sys.stdin.read()
    print("PROBE DESIGN")
    print("=" * 80)
    print(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")

    annotator = samannotator() if not args.skip_annotation else None
    if annotator:
        print("Gene annotation: Enabled")
    else:
        print("Gene annotation: Skipped")

    input_fasta = None
    skip_probe_generation = False
    scenario = None
    
    if args.gene_sequence:
        scenario = "gene_sequence"
        with tempfile.NamedTemporaryFile(mode='w', suffix='.fa', delete=False) as tmp:
            tmp.write(args.gene_sequence)
            input_fasta = tmp.name
        print(f"Scenario 1: Gene sequence (pasted) -> {input_fasta}")
        
    elif args.probe_sequence:
        scenario = "probe_sequence"
        with tempfile.NamedTemporaryFile(mode='w', suffix='.fa', delete=False) as tmp:
            tmp.write(args.probe_sequence)
            input_fasta = tmp.name
        skip_probe_generation = True
        print(f"Scenario 2: Probe sequence (pasted) -> {input_fasta}")

    print("\nValidating FASTA format...")
    valid, error_msg, sequences = validate_fasta_format(input_fasta)
    if not valid:
        print(f"FASTA validation failed: {error_msg}")
        return False
    print(f"FASTA valid: {len(sequences)} sequence(s) found")

    if not skip_probe_generation and len(sequences) > 1:
        print(f"Error: Only a single FASTA sequence is allowed per job. Found {len(sequences)} sequences.")
        return False

    if skip_probe_generation:
        probe_lengths = [len(seq) for _, seq in sequences]
        min_len, max_len = min(probe_lengths), max(probe_lengths)

        if min_len < 14 or max_len > 50:
            print(f"Error: Probe lengths must be between 14 and 50 bp, got {min_len}-{max_len} bp.")
            return False

        args.probe_length = min_len
        args.probe_length_max = max_len
        if min_len == max_len:
            print(f"Detected probe length: {min_len} bp")
        else:
            print(f"Mixed probe lengths detected: {min_len}-{max_len} bp (aligner identity threshold set from the shortest probe; each probe is still filtered to <= {args.max_mismatches} mismatches)")
        
    from organism_registry import load_registry as _load_reg
    _registry = _load_reg()
    target_genome = None
    if _registry.is_microbiome_species(args.species):
        genome = None
        print(f"Using pre-existing {args.species} data")
        target_genome = _resolve_target_genome(args, _registry, scenario)
        if target_genome is False:
            return False
    else:
        _host = _registry.get_host(args.species)
        if _host is None:
            print(f"Unknown species '{args.species}'. Add it to config/organisms.yml.")
            return False
        print(f"\nValidating genome for {args.species}...")
        species_data_dir = _host.genome_dir
        try:
            success = validate_local_gencode(args.species, base_dir='.')

            if not success:
                print(f"Genome validation failed. Ensure files are in: {species_data_dir}")
                return False

            local_genome_release = get_local_release_number(
                _host.genome_file_regex, species_data_dir
            )
            pat = re.compile(_host.genome_file_regex)
            genome_file = None
            for fn in os.listdir(species_data_dir):
                m = pat.match(fn)
                if m and int(m.group(1)) == local_genome_release:
                    genome_file = os.path.join(species_data_dir, fn)
                    break
            if not genome_file or not os.path.exists(genome_file):
                print(f"Genome file for release {local_genome_release} not found in {species_data_dir}")
                return False

            genome = genome_file
            print(f"Genome ready: {genome}")
        except (FileNotFoundError, PermissionError, OSError) as e:
            print(f"Error processing genome: {e}")
            traceback.print_exc()
            return False

    if annotator:
        print("\n📋 PREPARING GENE ANNOTATION MAPPINGS")
        print("-" * 60)
        annotator._ensure_mappings_loaded(args.species)

    if args.task_id:
        output_base = f'output/alignments/{args.task_id}'
    else:
        output_base = 'output'
    os.makedirs(output_base, exist_ok=True)

    if not resolve_kmer_lengths(args, _registry, output_base):
        return False

    probes_out = f'{output_base}/candidate_probes.fa'
    sam_out = f'{output_base}/probe_alignments.sam'
    filtered_sam = f'{output_base}/filtered_probe_alignments.sam'
    annotated_sam = f'{output_base}/filtered_probe_alignments_annotated.sam'
    align_dir = f'{output_base}/chroms'

    if _registry.is_microbiome_species(args.species):
        _mb_host, _ = _registry.get_microbiome(args.species)
        host_dir = _mb_host.transcript_chunks_dir
        dirs = []
        if args.align_microbiome:
            for _mb_id in _selected_microbiome_ids(args):
                _, _mb = _registry.get_microbiome(_mb_id)
                if _mb and os.path.exists(_mb.data_dir):
                    dirs.append(_mb.data_dir)
        if args.align_host and os.path.exists(host_dir):
            dirs.append(host_dir)

        if not dirs:
            print("Error: At least one alignment target must be selected for microbiome species")
            return False

        chrom_dir = ':'.join(dirs)
    else:
        chrom_dir = _host.transcript_chunks_dir

    os.makedirs(align_dir, exist_ok=True)

    # Groups for the fused single-scan aligner: same (label -> files) partition
    # the k-mer safety check uses as db_groups (+ host), so its per-group counts
    # can be computed during the alignment pass instead of a second scan.
    scan_groups = []
    if _registry.is_microbiome_species(args.species):
        _grp_host, _ = _registry.get_microbiome(args.species)
        if args.align_microbiome:
            for _mb_id in _selected_microbiome_ids(args):
                _, _mb = _registry.get_microbiome(_mb_id)
                if _mb and os.path.exists(_mb.data_dir):
                    _gf = [os.path.join(_mb.data_dir, f) for f in os.listdir(_mb.data_dir)
                           if f.endswith('.fa') or f.endswith('.fna')]
                    if _gf:
                        scan_groups.append((_mb_id, _gf))
        if args.align_host and _grp_host and os.path.exists(_grp_host.transcript_chunks_dir):
            _gf = [os.path.join(_grp_host.transcript_chunks_dir, f)
                   for f in os.listdir(_grp_host.transcript_chunks_dir) if f.endswith('.fa')]
            if _gf:
                scan_groups.append((_grp_host.id, _gf))
    else:
        _gf = [os.path.join(chrom_dir, f) for f in os.listdir(chrom_dir)
               if f.endswith('.fa') or f.endswith('.fna')]
        if _gf:
            scan_groups.append((args.species, _gf))

    # Read reference from the local-NVMe mirror when staged (PROBESET_LOCAL_GENOME_ROOT),
    # avoiding slow cold NFS reads. Falls back to the original path per-file.
    if genome_stage.local_root():
        scan_groups = [(label, genome_stage.map_files(files)) for label, files in scan_groups]
        _staged = sum(1 for _, fs in scan_groups for f in fs if f.startswith(genome_stage.local_root()))
        _total = sum(len(fs) for _, fs in scan_groups)
        print(f"Local genome staging active ({genome_stage.local_root()}): "
              f"{_staged}/{_total} reference files served from local NVMe")

    # Range handling depends on the input mode. Gene input falls back to the
    # design defaults. Probe input applies NO filter unless the user asked for
    # one — probes supplied by the user are taken exactly as given. An
    # explicitly supplied range is always honoured, in either mode.
    if not skip_probe_generation:
        if args.tm_range is None:
            args.tm_range = "42-47"
        if args.gc_range is None:
            args.gc_range = "40-80"
    filter_tm = args.tm_range is not None
    filter_gc = args.gc_range is not None

    if filter_gc:
        gc_parts = args.gc_range.split('-')
        if len(gc_parts) == 1:
            gc_min = gc_max = float(gc_parts[0])
        else:
            gc_min, gc_max = float(gc_parts[0]), float(gc_parts[1])
        gc_min = max(0.0, gc_min)
        gc_max = min(100.0, gc_max)
    else:
        gc_min, gc_max = 0.0, 100.0

    if skip_probe_generation:
        print("\nSkipping probe generation - using provided probes")

        total, passing = count_and_filter_gc(input_fasta, min_gc=gc_min, max_gc=gc_max)

        SeqIO.write(passing, probes_out, "fasta")

        length_desc = f"{min_len}" if min_len == max_len else f"{min_len}-{max_len}"
        print(f"Input probes: {total} (length={length_desc} bp)")
        if filter_gc:
            print(f"GC filter ({gc_min:g}-{gc_max:g}%): kept {len(passing)}/{total} probes")
        else:
            print(f"No GC filter applied - kept {len(passing)}/{total} probes")
            if len(passing) != total:
                print(f"  ({total - len(passing)} excluded: sequence contains N, "
                      f"so its metrics cannot be computed)")

        if len(passing) == 0:
            print("No usable probes in input")
            return False
    else:
        print("\nGenerating probes from input sequence...")
        gen_cmd = [
            sys.executable, os.path.join('core', 'generate_probes.py'),
            '--probe-length', str(args.probe_length),
            '--min-gc', str(gc_min),
            '--max-gc', str(gc_max),
            '--input', input_fasta,
            '--output', probes_out
        ]
        if not run(gen_cmd, 'Generate candidate probes', check_output_file=probes_out):
            return False

    if filter_tm:
        tm_parts = args.tm_range.split('-')
        if len(tm_parts) == 1:
            tm_min = tm_max = float(tm_parts[0])
        else:
            tm_min, tm_max = float(tm_parts[0]), float(tm_parts[1])
        tm_min = max(10.0, tm_min)
        tm_max = min(100.0, tm_max)
    else:
        tm_min = tm_max = None
    metrics = ProbeMetricsCalculator(rna_dna_hybrid=args.rna_dna_tm)
    candidates = list(SeqIO.parse(probes_out, 'fasta'))
    passed = []
    tm_rejected = 0
    homopolymer_rejected = 0
    for record in candidates:
        seq = str(record.seq)
        tm = metrics.calculate_tm(seq)
        if filter_tm and not (tm_min <= tm <= tm_max):
            tm_rejected += 1
            continue
        if metrics.check_homopolymer_runs(seq):
            homopolymer_rejected += 1
            # There is no user-facing setting for homopolymer runs, so a
            # provided probe is never dropped for one — it is only reported.
            if not skip_probe_generation:
                continue
        passed.append(record)
    if filter_tm:
        print(f"\nTm filter ({tm_min}-{tm_max}°C): rejected {tm_rejected}/{len(candidates)} probes")
    else:
        print(f"\nNo Tm filter applied - {len(candidates)} probes measured only")
    if skip_probe_generation:
        print(f"Homopolymer (≥{metrics.max_homopolymer}bp runs): {homopolymer_rejected}/{len(candidates)} probes "
              f"(reported only, not filtered)")
        print(f"Retained {len(passed)}/{len(candidates)} probes")
    else:
        print(f"Homopolymer filter (≥{metrics.max_homopolymer}bp runs): rejected {homopolymer_rejected}/{len(candidates)} probes")
        print(f"Passed both filters: {len(passed)}/{len(candidates)} probes")
    if len(passed) == 0:
        print("No probes passed Tm and homopolymer filters")
        return False
    with open(probes_out, 'w') as f:
        SeqIO.write(passed, f, 'fasta')

    identity_percent = int(((args.probe_length - args.max_mismatches) / args.probe_length) * 100)
    no_gaps = args.max_bulges == 0
    print("\nAlignment parameters:")
    if skip_probe_generation and min_len != max_len:
        print(f"Probe length: {min_len}-{max_len} bp (identity from shortest {min_len} bp)")
    else:
        print(f"Probe length: {args.probe_length} bp")
    print(f"Max mismatches (total budget, substitutions + bulges): {args.max_mismatches}")
    print(f"Max bulges: {args.max_bulges}")
    print(f"Bulges (indels): {'disabled (Hamming distance)' if no_gaps else 'enabled'}")
    print(f"Calculated identity: {identity_percent}%")

    parallelism = args.parallelism
    if parallelism is None or parallelism <= 0:
        parallelism = cpu_count()

    chrom_dirs = chrom_dir.split(':')
    existing_chroms = []
    for dir_path in chrom_dirs:
        if not os.path.exists(dir_path):
            print(f"Warning: Directory not found: {dir_path}")
            continue
        existing_chroms.extend([os.path.join(dir_path, f) for f in os.listdir(dir_path) if f.endswith('.fa') or f.endswith('.fna')])

    if not existing_chroms:
        print(f"No chromosome files found in {chrom_dir}")
        return False

    if genome_stage.local_root():
        existing_chroms = genome_stage.map_files(existing_chroms)

    print(f"\nUsing {len(existing_chroms)} pre-chunked transcript files from {chrom_dir}/")
    chrom_files = sorted(existing_chroms)

    # GPU-only alignment (razers3 removed). The GPU aligner handles both the
    # ungapped (Hamming) and gapped (bulges) cases; there is no CPU fallback, so
    # any failure aborts the pipeline rather than silently changing the method.
    if getattr(args, 'gpu', 'auto') == 'off':
        print("Error: --gpu off, but this pipeline is GPU-only (razers3 removed). "
              "Enable the GPU to run alignment.")
        return False

    from gpu_aligner import (gpu_align_multi, gpu_align_and_count_multi,
                             available_devices,
                             gpu_available as _gpu_aln_available)
    from gpu_kmer import MAX_GPU_K as _MAX_GPU_K
    if not _gpu_aln_available():
        print("Error: no usable GPU/CuPy detected. This pipeline is GPU-only "
              "(razers3 removed) and cannot run alignment without a GPU.")
        return False

    if str(getattr(args, 'gpu_devices', 'all')).lower() == 'all':
        gpu_devices = available_devices() or [args.gpu_device]
    else:
        gpu_devices = [int(x) for x in str(args.gpu_devices).split(',') if x.strip() != '']
    _dev_label = f"device{'s' if len(gpu_devices) > 1 else ''} {','.join(map(str, gpu_devices))}"

    gpu_aligned = False
    precomputed_group_counts = None
    alignment_start = time.time()
    # Each reference group is k-mer counted at its own k in the same scan.
    scan_k = {label: args.kmer_k[label] for label, _ in scan_groups if label in args.kmer_k}
    can_fuse = (scan_groups and len(scan_k) == len(scan_groups)
                and all(k <= _MAX_GPU_K for k in scan_k.values()))
    if can_fuse:
        _k_desc = ', '.join(f"{label} k={k}" for label, k in scan_k.items())
        print(f"\nAligning {len(chrom_files)} files on GPU ({_dev_label}), "
              f"fused with k-mer counting ({_k_desc})...")
        ok, _gc = gpu_align_and_count_multi(
            probes_out, scan_groups, sam_out, args.max_mismatches,
            scan_k, max_bulges=args.max_bulges, devices=gpu_devices,
            workers=parallelism, per_probe_cap=None)
        if ok:
            gpu_aligned = True
            precomputed_group_counts = _gc
        else:
            print("Fused GPU scan declined; trying plain GPU alignment")
    if not gpu_aligned:
        print(f"\nAligning {len(chrom_files)} files on GPU ({_dev_label})...")
        if gpu_align_multi(probes_out, chrom_files, sam_out, args.max_mismatches,
                           max_bulges=args.max_bulges, devices=gpu_devices,
                           workers=parallelism, per_probe_cap=None):
            gpu_aligned = True

    if not gpu_aligned:
        print("Error: GPU aligner could not align with the given parameters "
              f"(probe length {args.probe_length}, max_mismatches {args.max_mismatches}, "
              f"max_bulges {args.max_bulges}). Aborting — no razers3 fallback.")
        return False

    with open(sam_out, 'r', encoding='utf-8') as _sf:
        n_aln = sum(1 for ln in _sf if not ln.startswith('@'))
    _fused = " (fused k-mer counts precomputed)" if precomputed_group_counts is not None else ""
    print(f"GPU alignment complete in {time.time()-alignment_start:.2f}s "
          f"({n_aln:,} alignments){_fused} -> {sam_out}")

    print(f"\nFiltering merged SAM -> keeping alignments with <= {args.max_mismatches} total error(s) (substitutions + bulges), of which <= {args.max_bulges} may be bulge(s)")
    md_pattern = re.compile(r'MD:Z:(\S+)')
    total = 0
    kept = 0
    skipped_no_nm = 0
    aligned_probes = set()
    filter_seen = set()
    non_aligned_probes_fa = f'{output_base}/non_aligned_probes.fa'

    
    strict_host_reject = _registry.is_microbiome_species(args.species) and args.align_host
    
    _all_host_prefixes = tuple(
        p for h in _registry.hosts for p in h.transcript_id_prefixes
    )
    host_aligned_probes = set()

    with open(sam_out, 'r', encoding='utf-8') as inf, \
        open(filtered_sam, 'w', encoding='utf-8') as outf:

        for line in inf:
            if line.startswith('@'):
                continue
            total += 1
            parts = line.split('\t')
            if len(parts) < 11:
                continue

            qname = parts[0]
            aligned_probes.add(qname)
            if strict_host_reject:
                rname = parts[2]
                if _all_host_prefixes and rname.split('.', 1)[0].startswith(_all_host_prefixes):
                    host_aligned_probes.add(qname)

            md_match = md_pattern.search(line)
            if not md_match:
                skipped_no_nm += 1
                continue
            cigar = parts[5]
            subs, bulges = compute_alignment_diffs(cigar, md_match.group(1))

            if (subs + bulges) <= args.max_mismatches and bulges <= args.max_bulges:

                try:
                    flag = int(parts[1])
                except ValueError:
                    flag = 0
                strand = '-' if (flag & 0x10) else '+'
                dedup_key = (qname, parts[2], parts[3], strand)
                if dedup_key in filter_seen:
                    continue
                filter_seen.add(dedup_key)
                outf.write(line)
                kept += 1
    
    if _registry.is_microbiome_species(args.species):
        annotate_microbiome_sam(filtered_sam, _selected_microbiome_ids(args), output_base, args.align_host)

    print("\nExtracting non-aligned probes...")
    non_aligned_count = 0
    candidate_probes = list(SeqIO.parse(probes_out, "fasta"))

    is_microbiome = _registry.is_microbiome_species(args.species)
    if annotator and is_microbiome and args.align_host:
        _h = _registry.host_for_microbiome(args.species)
        host_species = _h.id if _h else None

        temp_sam = filtered_sam.replace('filtered_probe_alignments.sam', 'filtered_probe_alignments_temp.sam')
        annotator.annotate_sam(annotated_sam, temp_sam, host_species)
        shutil.move(temp_sam, annotated_sam)

    elif annotator and not is_microbiome:
        annotator.annotate_sam(filtered_sam, annotated_sam, args.species)

    sam_to_analyze = annotated_sam if os.path.exists(annotated_sam) else filtered_sam

    
    gene_mappings = annotator.mappings if annotator and annotator.mappings else None
    genome_self_match = False
    all_offtarget = False
    # Microbiome gene input: the source genome's FASTA, so the k-mer stage
    # reads only that file and skips catalogues that do not hold it.
    source_genome_file = None
    # Microbiome gene input: which catalogue genome counts as self, and how
    # that was decided (written to source_info.json and shown on the job page).
    source_report = None
    if scenario == "probe_sequence" and not args.host_internal_mode:
        source_transcripts = set()
        source_gene = None
        if is_microbiome:
            genome_self_match = True
            print("\nProbe input (microbiome): self-alignments identified by probe id <-> genome id match; "
                  "cross-genome alignments treated as off-target")
        else:
            print("\nSkipping source inference (probe input mode): all alignments treated as off-target")
    elif args.microbe_mode and not is_microbiome:
        
        print("\nMicrobe mode: skipping source inference; all host alignments treated as off-target")
        source_transcripts = set()
        source_gene = None
    elif not is_microbiome:
        
        header = sequences[0][0] if sequences else ''
        source_info = resolve_source_from_header(header, gene_mappings)
        source_transcripts = source_info['source_transcripts']
        source_gene = source_info['source_gene']
    elif target_genome == 'none':
        source_transcripts, source_gene = set(), None
        all_offtarget = True
        _index = _catalogue_index(args, _registry)
        source_report = {'source_mode': 'none', 'source_warnings': check_target_absent(
            filtered_sam, len(candidate_probes), set(_index.files), genome_of=_index.genome_of)}
        print("\nTarget genome: not in the selected catalogues (set by user). No source genome; "
              "every alignment counts as off-target.")
        for w in source_report['source_warnings']:
            print(f"WARNING: {w}")
    elif target_genome:
        tg_id, tg_path = target_genome
        _index = _catalogue_index(args, _registry)
        source_genome_file = tg_path
        source_transcripts, source_gene = set(_index.contigs(tg_id)), None
        species_name = _index.species([tg_id])[tg_id]
        n_exact = len(exact_matches_by_genome(filtered_sam, _index.genome_of).get(tg_id, ()))
        n_cand = len(candidate_probes)
        warnings = []
        if n_cand and n_exact < n_cand:
            warnings.append(
                f"The chosen genome {tg_id} matches only {n_exact:,} of {n_cand:,} candidate probes "
                f"({n_exact / n_cand:.0%}) exactly; the input gene may come from a different strain "
                f"or genome. Its hits still count as self.")
        source_report = {'source_mode': 'user', 'source_genome': tg_id,
                         'source_species': species_name,
                         'source_catalogue': _index.catalogue[tg_id],
                         'source_contigs': len(source_transcripts),
                         'source_exact_probes': n_exact, 'candidate_probes': n_cand,
                         'source_coverage': round(n_exact / n_cand, 4) if n_cand else 0.0,
                         'source_warnings': warnings}
        print(f"\nTarget genome: {tg_id}{f' ({species_name})' if species_name else ''}, "
              f"{_index.catalogue[tg_id]}, set by user. "
              f"All {len(source_transcripts):,} of its contigs count as self; every other "
              f"alignment counts as off-target. Exact matches for {n_exact:,}/{n_cand:,} candidate probes.")
        for w in warnings:
            print(f"WARNING: {w}")
    else:
        source_info = infer_source_transcripts(filtered_sam, gene_mappings=gene_mappings, is_microbiome=is_microbiome)
        source_transcripts = source_info['source_transcripts']
        source_gene = source_info['source_gene']
        if is_microbiome and scenario == 'gene_sequence' and source_info.get('top_reference'):
            if not source_info['perfect']:
                # The input gene would match its own genome exactly; with no
                # exact match anywhere, the best inexact hit is a relative, not
                # the target. Assign no source.
                source_transcripts, source_gene = set(), None
                all_offtarget = True
                source_report = {
                    'source_mode': 'none_inferred', 'source_warnings': [
                        "No candidate probe matches any genome in the selected catalogues exactly, "
                        "so the target is not in them. No source genome was assigned; every "
                        "alignment counts as off-target."]}
                print("No exact matches: no source genome assigned; every alignment counts as off-target.")
            else:
                _index = _catalogue_index(args, _registry)
                report = assess_inferred_source(
                    filtered_sam, source_info['top_reference'], len(candidate_probes),
                    catalogue_genomes=set(_index.files), genome_of=_index.genome_of)
                src = report['source_genome']
                runner = report['runner_up_genome']
                # Self = the whole source genome, as when the user names it.
                if src in _index.files:
                    source_genome_file = _index.files[src]
                    source_transcripts = set(_index.contigs(src))
                species_map = _index.species([g for g in (src, runner) if g])
                source_report = {
                    'source_mode': 'inferred',
                    'source_genome': src,
                    'source_species': species_map.get(src, ''),
                    'source_catalogue': _index.catalogue.get(src, ''),
                    'source_contigs': len(source_transcripts),
                    'source_exact_probes': report['source_exact_probes'],
                    'candidate_probes': report['candidate_probes'],
                    'source_coverage': report['source_coverage'],
                    'runner_up_genome': runner,
                    'runner_up_species': species_map.get(runner or '', ''),
                    'runner_up_catalogue': _index.catalogue.get(runner or '', ''),
                    'runner_up_exact_probes': report['runner_up_exact_probes'],
                    'source_warnings': report['warnings'],
                }
                print(f"Inferred source genome: {src}"
                      f"{' (' + source_report['source_species'] + ')' if source_report['source_species'] else ''}"
                      f"{', ' + source_report['source_catalogue'] if source_report['source_catalogue'] else ''}; "
                      f"exact matches for {report['source_exact_probes']:,}/{report['candidate_probes']:,} "
                      f"candidate probes ({report['source_coverage']:.0%}). All {len(source_transcripts):,} "
                      f"of its contigs count as self. Not confirmed: if the target "
                      f"is a different genome, re-run with the target genome set.")
                for w in report['warnings']:
                    print(f"WARNING: {w}")

    if args.host_internal_mode:
        safe_ids, _details = filter_probes_by_self_alignment(
            sam_to_analyze, source_transcripts, source_gene,
            gene_mappings=gene_mappings,
        )
        probe_classifications = {pid: {'status': 'safe'} for pid in safe_ids}
        print(f"Host-internal filter: {len(safe_ids)} probes align only to source")

        
        if not source_transcripts and safe_ids:
            inferred_transcripts = set()
            inferred_genes = set()
            for pid in safe_ids:
                d = _details.get(pid) or {}
                inferred_transcripts.update(d.get('aligned_to', []))
                inferred_genes.update(d.get('genes', []))
            source_transcripts = inferred_transcripts
            if not source_gene and len(inferred_genes) == 1:
                source_gene = next(iter(inferred_genes))
            print(f"Host-internal filter: inferred source from safe probes: "
                  f"{source_gene or '(no single gene)'} "
                  f"({len(source_transcripts)} transcript(s))")
    else:
        probe_classifications = classify_probes_from_sam(
            sam_to_analyze, is_microbiome=is_microbiome,
            source_transcripts=source_transcripts, source_gene=source_gene,
            is_probe_input=(scenario == "probe_sequence"),
            genome_self_match=genome_self_match,
            all_offtarget=all_offtarget,
        )


    try:
        import json as _json
        with open(f'{output_base}/source_info.json', 'w', encoding='utf-8') as _sf:
            _json.dump({
                'source_gene': source_gene,
                'source_transcripts': sorted(source_transcripts),
                'is_microbiome': bool(is_microbiome),
                'scenario': scenario,
                'host_internal_mode': bool(args.host_internal_mode),
                'genome_self_match': bool(genome_self_match),
                **(source_report or {}),
            }, _sf)
    except OSError:
        pass

    # Count self-aligning vs off-target probes
    self_aligning_probes = sum(1 for p_id, data in probe_classifications.items() if data['status'] == 'safe')
    off_target_probes = len(aligned_probes) - self_aligning_probes

    # Extract all on-target probes (self-aligned safe + non-aligned) for k-mer check.
    # K-mer check is mandatory for all on-target probes: if any k-mer matches
    # a gene other than the source, the probe is not safe.
    print("\nExtracting probes...")
    self_aligned_safe_count = 0

    host_rejected_count = 0
    # Stage at which each candidate was rejected (for probe_screen.json).
    probe_stages = {}
    with open(non_aligned_probes_fa, 'w', encoding='utf-8') as out:
        for record in candidate_probes:
            probe_id = record.id
            if probe_id in probe_classifications and probe_classifications[probe_id]['status'] != 'safe':
                probe_stages[probe_id] = 'alignment'

            if strict_host_reject and probe_id in host_aligned_probes:
                host_rejected_count += 1
                probe_stages[probe_id] = 'host_alignment'
                continue
            if probe_id not in probe_classifications:
                if args.host_internal_mode:
                    continue
                SeqIO.write(record, out, "fasta")
                non_aligned_count += 1
            elif probe_classifications[probe_id]['status'] == 'safe':
                
                if strict_host_reject and not args.align_microbiome:
                    continue
                SeqIO.write(record, out, "fasta")
                self_aligned_safe_count += 1

    print("\nFiltering summary:")
    print(f"Total alignments scanned: {total:,}")
    print(f"Kept in filtered (edit distance <= {args.max_mismatches}): {kept:,}")
    print(f"Total candidate probes: {len(candidate_probes):,}")
    print(f"Aligned probes found: {len(aligned_probes):,}")
    print(f"  - Self-alignments only (safe): {self_aligning_probes:,}")
    print(f"  - Off-target alignments: {off_target_probes:,}")
    if source_gene:
        print(f"  - Inferred source gene: {source_gene}")
    if source_report:
        _mode = source_report['source_mode']
        _desc = {'user': 'set by user', 'inferred': 'inferred, not confirmed',
                 'none': 'none (target not in catalogue, set by user)',
                 'none_inferred': 'none (no exact match in the catalogue)'}[_mode]
        _g = source_report.get('source_genome')
        print(f"  - Source genome (self): {_g + ', ' if _g else ''}{_desc}")
    print(f"Self-aligned safe probes: {self_aligned_safe_count:,}")
    print(f"Non-aligned probes: {non_aligned_count:,}")
    if strict_host_reject:
        print(f"Rejected for host cross-reactivity: {host_rejected_count:,}")
    print(f"Skipped (no MD tag): {skipped_no_nm:,}")

    total_on_target = self_aligned_safe_count + non_aligned_count
    safe_probes_file = f'{output_base}/safe_probes.fa'
    safe_scores_csv = f'{output_base}/safe_probes_scores.csv'

    if total_on_target > 0:
        _k_desc = ', '.join(f"{ref} k={k}" for ref, k in args.kmer_k.items())
        print(f"\nPerforming k-mer safety check ({_k_desc}) on {total_on_target:,} on-target probes...")
        print(f"  ({self_aligned_safe_count:,} self-aligned + {non_aligned_count:,} non-aligned)")
        kmer_result_file = check_14mer_safety(
            non_aligned_probes_fa, args.species, output_base, args,
            source_transcripts=source_transcripts,
            genome_self_match=genome_self_match,
            precomputed_group_counts=precomputed_group_counts,
            source_genome_file=source_genome_file,
        )
        total_safe_count = len(list(SeqIO.parse(kmer_result_file, 'fasta')))
    else:
        print("\nNo on-target probes to check for k-mer safety")
        total_safe_count = 0
        kmer_result_file = None

    # Copy k-mer safe probes to final safe_probes.fa
    safe_records = list(SeqIO.parse(kmer_result_file, 'fasta')) if total_safe_count > 0 and kmer_result_file else []
    with open(safe_probes_file, 'w', encoding='utf-8') as out:
        for record in safe_records:
            SeqIO.write(record, out, "fasta")

    # Record for the optional sample check (microbiome catalogue runs only).
    if is_microbiome and args.align_microbiome:
        kept_ids = {r.id for r in safe_records}
        kmer_ids = ({r.id for r in SeqIO.parse(non_aligned_probes_fa, 'fasta')}
                    if total_on_target > 0 else set())
        for record in candidate_probes:
            pid = record.id
            if pid in probe_stages:
                continue
            if pid in kept_ids:
                probe_stages[pid] = 'kept'
            elif pid in kmer_ids:
                probe_stages[pid] = 'kmer'
        if genome_self_match:
            self_info = {'mode': 'probe_genome'}
        elif source_genome_file and source_report and source_report.get('source_genome'):
            self_info = {'mode': 'source_genome', 'genome': source_report['source_genome']}
        elif source_transcripts:
            self_info = {'mode': 'contigs', 'contigs': sorted(source_transcripts)}
        else:
            self_info = {'mode': 'none'}
        _screen_host = _registry.get_microbiome(args.species)[0] if args.align_host else None
        write_probe_screen(output_base, args, scenario, candidate_probes, probe_stages,
                           precomputed_group_counts, _screen_host.id if _screen_host else None,
                           self_info)
        if args.sample_strains:
            safe_records = apply_sample_strains(output_base, args, candidate_probes, safe_records)
            total_safe_count = len(safe_records)
    elif args.sample_strains:
        print("Note: --sample-strains ignored (it applies to runs screened against a microbiome catalogue)")

    print(f"\nTotal safe probes: {total_safe_count:,}")

    if total_safe_count > 0:
        print(f"\nMeasuring {total_safe_count} safe probes...")
        write_probe_metrics_report(safe_probes_file, safe_scores_csv,
                                   rna_dna_hybrid=args.rna_dna_tm)
    else:
        print("\nNo safe probes to measure - creating empty metrics file...")
        with open(safe_scores_csv, 'w', encoding='utf-8') as f:
            f.write("No safe probes found\n")
        safe_scores_txt = safe_scores_csv.replace('.csv', '.txt')
        with open(safe_scores_txt, 'w', encoding='utf-8') as f:
            f.write("No safe probes found\n")

    print('\n' + '='*80)
    print('PIPELINE COMPLETED SUCCESSFULLY')
    print('='*80)
    print(f'Filtered SAM: {filtered_sam}')
    if annotator and os.path.exists(annotated_sam):
        size = os.path.getsize(annotated_sam)
        if size > 1024*1024:
            size_str = f"({size/(1024*1024):.1f} MB)"
        else:
            size_str = f"({size/1024:.1f} KB)"
        print(f'Annotated SAM: {annotated_sam} {size_str}')
    print(f'Non-aligned probes FASTA: {non_aligned_probes_fa}')
    if total_safe_count > 0:
        print(f'Safe probes FASTA: {safe_probes_file}')
        print(f'Safe probes scores: {safe_scores_csv}')
    if total_on_target > 0:
        print(f'k-mer match report: {output_base}/kmer_matches_report.txt')
    
    cleanup_dirs = [
        os.path.join(output_base, 'chroms'),
    ]
    
    for cleanup_dir in cleanup_dirs:
        if os.path.exists(cleanup_dir):
            shutil.rmtree(cleanup_dir)

    print('\n' + '='*80)
    print('PIPELINE COMPLETED SUCCESSFULLY')
    print('='*80)
    return True


if __name__ == '__main__':
    os.makedirs('core', exist_ok=True)
    os.makedirs(DEFAULT_DIRS['gene'], exist_ok=True)

    sys.exit(0 if main() else 1)