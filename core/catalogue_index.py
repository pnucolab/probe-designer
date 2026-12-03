"""Genome <-> contig lookup for microbiome catalogues (one FASTA file per genome).

A genome's id is its file name without the extension (MGYG000000196.fa ->
MGYG000000196), and a contig belongs to the genome whose file holds it.

MGnify files name their contigs after the file (MGYG000000196_1, _2, ...), so
the genome follows from the contig name. Custom catalogues may not:
AC_acinetobacter_sp_root1280_gca_001425285.fa holds AC_contig_1, AC_contig_2,
and an NCBI download holds NZ_CP012345.1, NZ_CP012346.1. For those files the
headers are read once to map each contig to its file.
"""

import os

GENOME_EXTS = ('.fa', '.fna')


def contig_prefix(ref_id: str) -> str:
    """'MGYG000000196_12' -> 'MGYG000000196'; ids without a numeric '_N'
    suffix (host transcripts, single-contig genomes) are returned unchanged."""
    head, sep, tail = ref_id.rpartition('_')
    return head if sep and tail.isdigit() else ref_id


def _header_ids(path, first_only=False):
    ids = []
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.startswith('>'):
                ids.append(line[1:].split(None, 1)[0] if len(line) > 1 else '')
                if first_only:
                    break
    return ids


def lineage_label(lineage: str) -> str:
    """GTDB lineage -> species, or '<lowest named rank> sp.' when unnamed."""
    ranks = dict(r.split('__', 1) for r in (lineage or '').split(';') if '__' in r)
    if ranks.get('s'):
        return ranks['s']
    named = next((ranks[r] for r in 'gfocp' if ranks.get(r)), '')
    return f"{named} sp." if named else ''


def metadata_key(genome_id: str) -> str:
    """Fallback key into genomes-all_metadata.tsv for a versioned genome id
    (MGYG000000761.1 -> MGYG000000761), used only when the exact id is not
    in the table."""
    head, sep, tail = genome_id.rpartition('.')
    return head if sep and tail.isdigit() else genome_id


def read_species(data_dir, genome_ids):
    """{genome_id: species} from data_dir/genomes-all_metadata.tsv (column 15,
    GTDB lineage). Genomes not in the table (custom catalogues) are left out."""
    path = os.path.join(data_dir, 'genomes-all_metadata.tsv')
    if not os.path.exists(path):
        return {}
    wanted = set(genome_ids)
    fallback = {}
    for g in genome_ids:
        key = metadata_key(g)
        if key != g:
            fallback.setdefault(key, []).append(g)
    exact, loose = {}, {}
    with open(path, 'r', encoding='utf-8') as f:
        next(f, None)
        for line in f:
            key = line.split('\t', 1)[0]
            if (key in wanted and key not in exact) or (key in fallback and key not in loose):
                parts = line.rstrip('\n').split('\t')
                label = lineage_label(parts[14]) if len(parts) > 14 else ''
                if key in wanted:
                    exact.setdefault(key, label)
                if key in fallback:
                    loose.setdefault(key, label)
    out = dict(exact)
    for key, genomes in fallback.items():
        for g in genomes:
            if g not in out and key in loose:
                out[g] = loose[key]
    return out


class CatalogueIndex:
    """Genome files of the selected catalogues.

    `catalogues` is a list of (catalogue_id, display_name, data_dir). A genome
    id found in more than one catalogue is kept from the first; the others are
    listed in `duplicates`.
    """

    def __init__(self, catalogues):
        self.files = {}         # genome id -> fasta path
        self.catalogue = {}     # genome id -> catalogue display name
        self.catalogue_id = {}  # genome id -> catalogue id
        self.duplicates = []    # (genome id, catalogue id skipped)
        self._data_dirs = {}    # catalogue display name -> data dir
        self._by_contig = {}    # contig id -> genome id, for files not named like their contigs
        for cat_id, name, data_dir in catalogues:
            if not data_dir or not os.path.isdir(data_dir):
                continue
            self._data_dirs[name] = data_dir
            for fn in sorted(os.listdir(data_dir)):
                stem, ext = os.path.splitext(fn)
                if ext not in GENOME_EXTS:
                    continue
                if stem in self.files:
                    self.duplicates.append((stem, cat_id))
                    continue
                path = os.path.join(data_dir, fn)
                self.files[stem] = path
                self.catalogue[stem] = name
                self.catalogue_id[stem] = cat_id
                first = _header_ids(path, first_only=True)
                if first and contig_prefix(first[0]) != stem:
                    for cid in _header_ids(path):
                        self._by_contig.setdefault(cid, stem)

    def genome_of(self, ref_id: str) -> str:
        """Genome holding contig `ref_id`; references outside the catalogues
        (host transcripts) come back as contig_prefix(ref_id)."""
        g = self._by_contig.get(ref_id)
        if g is not None:
            return g
        return contig_prefix(ref_id)

    def contigs(self, genome_id):
        """All contig ids of a genome (read from its file)."""
        path = self.files.get(genome_id)
        return _header_ids(path) if path else []

    def species(self, genome_ids):
        """{genome_id: species label} for the given genomes ('' when unknown)."""
        wanted = [g for g in genome_ids if g in self.files]
        out = {}
        for name, data_dir in self._data_dirs.items():
            mine = [g for g in wanted if self.catalogue[g] == name]
            if mine:
                out.update(read_species(data_dir, mine))
        return {g: out.get(g, '') for g in genome_ids}
