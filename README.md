# Probe Designer Tool

A web-based tool for probe sequence alignment and visualization with JBrowse 2 browser.

## Features

- Submit gene sequences or probe sequences for analysis
- Align against reference genomes (Human GRCh38 or Mouse GRCm39)
- Interactive alignment visualization with JBrowse 2
- Filter alignments by mismatch count
- K-mer off-target screen with a default k for each reference, chosen from that
  reference's k-mer occupancy (adjustable on the form)
- Optional list of the strains in your sample, so probes are judged against
  those strains and the host only
- Real-time job status monitoring
- Download alignment files (BAM, BAI, SAM)

## Tech Stack

**Backend:**
- FastAPI
- Celery (task queue)
- Redis (message broker)

**Frontend:**
- Svelte
- JBrowse 2
- Vite
- TailwindCSS

## Quick Start with Docker

```bash
docker compose up -d
```

Access the application at http://localhost:5873. The API is served through the
same address (`/jobs/...`, `/api/...`); the API container's own port (8002) is
not published to the host.

## Manual Setup

### Backend

```bash
# Create and activate a new conda environment (recommended)
conda create -n probe-designer python=3.11 -y
conda activate probe-designer
# Install dependencies
pip install -r requirements.txt

# Start Celery worker
celery -A backend.celery_worker worker --loglevel=info

# Start FastAPI server
uvicorn backend.main_app:app --host 0.0.0.0 --port 8002 --reload
```

> **Note:** Genome data is not downloaded automatically. You must obtain and
place the reference files yourself before running the tool — see
[Preparing Genome Data](#preparing-genome-data) below.

### Frontend

```bash
cd frontend
conda activate probe-designer
npm install
npm run dev
```

The dev server runs at http://localhost:5173 and forwards API requests to
http://localhost:8002. To use another API address, set `BACKEND_URL`
(e.g. `BACKEND_URL=http://localhost:8000 npm run dev`).

## Preparing Genome Data

All genome data lives under `data/` and is config-driven through
`config/organisms.yml`. Adding or updating an organism requires editing that
file plus placing the matching files on disk — no code changes. Genome files
are **not** downloaded automatically; you obtain and place them yourself.

### 1. The organism registry (`config/organisms.yml`)

Each host entry declares where its files live and how to find them:

| Field | Meaning |
|-------|---------|
| `genome_dir` | Directory holding the genome FASTA + GTF |
| `genome_file_regex` | Python regex matching the genome FASTA; capture group 1 = release number |
| `transcript_chunks_dir` | Directory of split transcript chunks aligned against |
| `microbiomes` | Microbiome catalogs hostable on this organism (each has `id`, `data_dir`, `source_url`) |

### 2. Host genomes

Place files in the host's `genome_dir` (GENCODE hosts under
`data/gencode_data/<id>/`, Ensembl hosts under `data/ensembl_data/<id>/`):

- Genome FASTA named to match `genome_file_regex`
  (e.g. `GRCh38.p14.genome.release_49.fa`)
- Matching annotation GTF (same release number)
- Transcript FASTA (e.g. `..._transcripts.fa`)

Sources: [GENCODE](https://www.gencodegenes.org/) (human, mouse),
[Ensembl](https://www.ensembl.org/) (other organisms).

Split the transcript FASTA into chunks of roughly 7–8 MB each and place them in
the organism's `transcript_chunks_dir`. The pipeline aligns chunks in parallel,
which is what keeps a whole-transcriptome scan tractable; for the human
transcriptome this works out to around 90–100 files.

Only two things are required of the split:

- **Every chunk file ends in `.fa`.** The pipeline collects chunks by listing
  the directory and taking that extension — the filenames themselves are never
  parsed, so any naming scheme works.
- **No FASTA record is split across two chunks.** Break only at record
  boundaries, i.e. immediately before a `>` header line.

Any splitter that respects record boundaries will do (`seqkit split2`, or a
short script that opens the next file once the current one passes the size
target and the next line starts with `>`).

### 3. Microbiome catalogs

Place one FASTA per genome (`.fa`/`.fna`) in the catalog's `data_dir`
(e.g. `data/gut-microbe/`). Catalog sources are linked from each
`source_url` in `organisms.yml` (e.g. EBI MGnify genome catalogues).
An optional `genomes-all_metadata.tsv` adds species annotation.

#### Custom catalog for a known community

A full public catalog holds thousands of genomes and treats every one of them as
potentially present, so probes are rejected for cross-reactivity with organisms
that may not occur in your samples at all. If you know which organisms are in
your system — from 16S or shotgun profiling, or because it is a defined
community — screen against just those genomes instead:

1. Create `data/<your-catalog-id>/` and place one FASTA per reference genome in
   it (same layout as any other catalog).
2. Register it under the relevant host's `microbiomes:` list in
   `config/organisms.yml`:

   ```yaml
   - id: my-community
     display_name: My Sample Community
     data_dir: data/my-community
   ```

3. Build its k-mer occupancy table as in step 4 below
   (`python build_kmer_occupancy.py --refs my-community`).
4. Select it in the web UI, or pass `--microbiomes my-community
   --align-microbiome` on the command line.

Probe yield is typically much higher, because a probe is only rejected for
organisms that are actually there. The trade-off is transferability: probes
validated against a narrow catalog may cross-react in samples whose community
differs, so a catalog-wide screen remains the conservative choice when the
community is unknown or variable between subjects.

To keep a full public catalog as the reference but judge one sample's probes
against the strains it contains, list them on the form instead; no setup is
needed (see [Strains in your sample](#strains-in-your-sample-optional)).

### 4. Build k-mer occupancy tables

The k-mer screen rejects a probe when any of its k-mers occurs in a reference.
The right k depends on the reference: a large catalog contains a large share of
all possible short k-mers, so a small k would reject almost every probe by
chance. Each reference therefore gets its own default k, read from a
`kmer_occupancy.json` table next to its FASTA files.

Occupancy at k is the fraction of all possible canonical k-mers that occur in
the reference. A random probe of length L passes the screen with probability
(1 − occupancy)^(L − k + 1), and the default k is the smallest k (14 or more)
at which this reaches 90% for the job's longest probe. For 36-nt probes and the
references in `organisms.yml`, this gives k = 18 for the human and mouse
transcriptomes, 19 for the human oral and vaginal catalogs, 20 for the human
skin catalog and 21 for the human and mouse gut catalogs. The form pre-fills
these values under **K-mer Screen (advanced)**, and any of them can be changed.

Build the tables once per reference, and again whenever its files change.
Counting is exact and needs a CUDA GPU with CuPy, as in the worker container:

```bash
# Every reference in organisms.yml, k = 14–25
docker compose exec worker python build_kmer_occupancy.py

# Selected references only
docker compose exec worker python build_kmer_occupancy.py --refs human gut-microbe
```

Without Docker, run `python build_kmer_occupancy.py` from the repository root.
`--ram-gb` and `--part-gb` set how much host memory and GPU memory each
counting pass uses.

Each table records the names and sizes of the files it was built from; if they
no longer match, the table counts as out of date. A reference without a usable
table falls back to k = 21 (microbial catalog) or k = 18 (host transcriptome);
the form shows a warning, and the job log gives the build command. Each job
records the k used for every reference, and its expected pass rate, in
`kmer_screen.json`.

#### Jellyfish databases (CPU fallback, optional)

K-mer counting runs on the GPU. [Jellyfish](https://github.com/gmarcais/Jellyfish)
databases are used only when no GPU is available (or with `--gpu off`); a
missing database is then built on first use and cached as
`kmer_<k>mer_counts.jf` next to the reference files. To build them ahead of
time for the built-in references:

```bash
python build_kmer_dbs.py --species gut-microbe --kmer-lengths 21 --threads 40
```

### Expected layout

```
data/
├── gencode_data/
│   ├── human/
│   │   ├── GRCh38.p14.genome.release_49.fa
│   │   ├── gencode.v49.basic.annotation.release_49.gtf
│   │   ├── GRCh38.p14.genome.release_49_transcripts.fa
│   │   └── transcript_chunks/
│   │       ├── ...part000.fa ... part093.fa
│   │       └── kmer_occupancy.json
│   └── mouse/ ...
├── ensembl_data/            # zebrafish, drosophila, ... (same shape)
└── gut-microbe/             # one FASTA per genome
    ├── MGYG000000001.fa
    ├── genomes-all_metadata.tsv
    └── kmer_occupancy.json
```

## Usage

### Web Interface

1. Select input type: Gene Sequence or Probe Sequence
2. Paste your sequence
3. Choose the host and the microbiome catalogs to screen against
4. For a microbial gene, optionally set the **Target Genome**: the catalog
   genome the gene comes from (by default it is inferred from exact probe
   matches)
5. Optionally list the **Strains in My Sample** (see below)
6. Optionally change the k for any reference under **K-mer Screen (advanced)**
7. Submit and monitor job progress
8. View alignments in JBrowse 2
9. Filter by mismatches (0, 1, 2, 3, or All)
10. Search specific probes
11. Download alignment files

### Strains in your sample (optional)

When a microbiome catalog is screened, the form offers **Strains in My Sample
(optional)**. Leave it off and the job is the standard screen: probes must be
specific against every genome in the catalog. Turn it on when you know which
strains a sample contains, for example a defined community:

- Enter genome IDs (e.g. `MGYG000000196`) or species names. Each entry is
  matched to the catalog before you submit. An entry that matches nothing gets
  suggestions (a renamed species, a similar spelling, the same genus); confirm
  one, mark the entry as not in the catalogs, or remove it.
- The job screens the whole catalog as usual. A probe rejected only because of
  genomes that are *not* on your list is then re-checked. Hits to the host
  always count.
- Every probe that is kept or re-checked is then tested against the listed
  genomes at a stricter k, chosen like the default k but from the listed
  genomes' own occupancy (never above the job's k or the shortest probe). A
  match rejects the probe.
- The results page treats the listed strains and the host as the whole
  background: safe probes, risk levels and alignment tables count only hits to
  them. Entries that matched no genome are shown in a red banner, because no
  probe was tested against them.

The result is only valid if the list is complete. The standard
whole-catalog result is kept in the job folder as
`safe_probes_whole_catalogue.fa`.

### API Endpoints

**Submit job:**
```
POST /jobs
Form fields: gene_sequence | probe_sequence  (exactly one),
             species, microbiomes, mode, probe_length, max_mismatches,
             max_bulges, kmer_length, kmer_lengths, tm_range, gc_range,
             rna_dna_tm, align_host, align_microbiome, target_genome,
             sample_strains
```

- `kmer_length`: one k (14 or more) for every reference. `kmer_lengths`: k for
  named references, e.g. `human=18,gut-microbe=21`. References not named use
  their default k.
- `target_genome`: the catalog genome the input gene comes from, `none` if it
  is not in the catalog, or empty to infer it.
- `sample_strains`: JSON list of genome IDs or species names in the sample
  (microbiome runs only).
- `rna_dna_tm`: `true` to compute Tm for an RNA–DNA hybrid instead of DNA–DNA.

**Job status:**
```
GET /jobs/{job_id}
```

**List result files:**
```
GET /jobs/{job_id}/files
```

**Alignments (paginated):**
```
GET /jobs/{job_id}/alignments?page=1&page_size=25&mismatch=0&probe_id=probe_1
GET /jobs/{job_id}/alignments/download          # TSV; add ?risk_report=true
```

**Off-target summary:**
```
GET /jobs/{job_id}/offtarget-summary?top_n=12
```

**Download a result file:**
```
GET /jobs/{job_id}/download/{filename}
```

**Organism registry / host-token check:**
```
GET  /api/organisms
POST /validate-host-token       Form fields: fasta, species
```

**Catalog genomes / strain matching:**
```
GET  /api/catalogues/{mb_id}/genomes    # genome IDs and species of one catalog
POST /api/strains/resolve               # JSON {"microbiomes": [...], "strains": [...]}
```

## Configuration

Environment variables:
- `CELERY_BROKER_URL` (default: redis://localhost:6379/1)
- `CELERY_RESULT_BACKEND` (default: redis://localhost:6379/1)
- `ALLOWED_ORIGINS` (default: http://localhost:4000)

## Project Structure

```
├── backend/
│   ├── main_app.py          # FastAPI application
│   ├── celery_worker.py     # Celery tasks
│   ├── jbrowse_generator.py # JBrowse file generation
│   └── sam_parser.py        # SAM/BAM parsing
├── frontend/
│   └── src/components/
│       ├── UploadForm.svelte
│       ├── StrainPicker.svelte
│       ├── JobStatus.svelte
│       ├── SampleStrainsSummary.svelte
│       └── JBrowseViewer.svelte
├── core/                     # Core utilities
├── docs/                     # Documentation
├── probe_designer.py         # Main pipeline script
├── build_kmer_occupancy.py   # K-mer occupancy tables (default k)
├── docker-compose.yml
└── requirements.txt
```

## Output Files

Each job writes these to `output/alignments/{job_id}/`:

| File | Contents |
| --- | --- |
| `safe_probes.fa` | Final safe probes |
| `safe_probes_scores.txt` | Per-probe metrics table (Tm, GC%, length, complexity, secondary structure) |
| `kmer_screen.json` | k used for each reference, how it was chosen, and the expected pass rate |
| `kmer_matches_report.txt` | K-mer safety check results for non-aligned probes |
| `probe_screen.json` | Why each candidate probe was kept or rejected |
| `sample_check.json` | Strain list only: matched genomes, entries not found, and the k used for the listed genomes |
| `safe_probes_whole_catalogue.fa` / `_scores.txt` | Strain list only: safe probes of the standard whole-catalog screen |
| `candidate_probes.fa` | Probes after GC, Tm and homopolymer filtering |
| `non_aligned_probes.fa` | Probes with no alignment to the reference |
| `probe_alignments.sam` / `.bam` / `.bam.bai` | All alignments |
| `filtered_probe_alignments.sam` / `.bam` / `.bam.bai` | Alignments within the mismatch budget |
| `filtered_probe_alignments_annotated.sam` | Filtered alignments with gene annotations |
| `probes.gff3` | Probe positions for the JBrowse 2 track |
| `reference.fasta` / `.fai` | Reference sequence and index used by JBrowse 2 |

## License

GNU General Public License v3.0
