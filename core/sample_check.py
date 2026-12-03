#!/usr/bin/env python
"""Optional sample check: probes safe in the user's sample.

Runs inside a microbiome job when the user lists, on the form, the strains
present in their sample (probe_designer.py --sample-strains). The job first
screens against the whole catalogue exactly as without a list; that result is
kept as the whole-catalogue safe set. This check then asks, for the list:

Step 1 (candidates). A probe the job rejected for off-target reasons is a
candidate when
  * no alignment within the job's mismatch limit hits a listed genome other
    than self (hits to genomes outside the list are ignored), and
  * it has no host hit: no host alignment and no host k-mer match at the
    host's k. The host is always in the sample.

Step 2 (strict k-mer check). Every candidate, and every probe the job kept,
has its k-mers counted in the listed genomes (self excluded) at k_list, the
k suited to the listed genomes:
  * occupancy is measured from the listed genomes themselves (the gene-input
    source genome left out), and k_list is the smallest k >= 14 whose random-
    probe pass rate (1 - occupancy)^(L - k + 1) reaches 90% at the longest
    probe length L;
  * k_list is never above the job's k for any catalogue the listed genomes
    come from, nor above the shortest probe.
A match at the job's k always contains a match at every smaller k, so step 2
also covers the job's own k-mer check against the listed genomes.
  * A candidate with no match is rescued; otherwise it stays rejected.
  * A kept probe with a match is flagged: it is left out of the sample safe
    set (one rule for every probe) but stays in the whole-catalogue set.

The sample safe set = kept probes that are not flagged + rescued probes.

Reads the job folder (probe_screen.json, filtered_probe_alignments.sam,
candidate_probes.fa, safe_probes.fa as the whole-catalogue set) and returns
the result, which the pipeline writes to sample_check.json. For offline use:

    python core/sample_check.py --job-dir output/alignments/<job id> < strains.json

where strains.json is a JSON list of genome ids or species names.
"""

import argparse
import json
import os
import re
import sys
import time
import traceback
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'core'))

from catalogue_index import CatalogueIndex  # noqa: E402
from kmer_distinct import distinct_counts, possible_canonical, wanted_counts_per_file  # noqa: E402
from kmer_occupancy import MAX_K, MIN_K, TARGET_PASS_RATE  # noqa: E402
from probe_classifier import same_genome  # noqa: E402
from strain_names import StrainMatcher  # noqa: E402

RESULT_FILE = 'sample_check.json'
WHOLE_CATALOGUE_FASTA = 'safe_probes_whole_catalogue.fa'
SCREEN_FILE = 'probe_screen.json'
MAX_LISTED = 2000
_NM = re.compile(r'NM:i:(\d+)')


def _now():
    return datetime.now(timezone.utc).isoformat()


def write_result(job_dir, data):
    tmp = os.path.join(job_dir, RESULT_FILE + '.tmp')
    with open(tmp, 'w', encoding='utf-8') as fh:
        json.dump(data, fh, indent=1)
    os.replace(tmp, os.path.join(job_dir, RESULT_FILE))


def read_fasta(path):
    """[(id, sequence)] in file order."""
    out, pid, seq = [], None, []
    if not os.path.exists(path):
        return out
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                if pid is not None:
                    out.append((pid, ''.join(seq).upper()))
                pid, seq = line[1:].split(None, 1)[0] if len(line) > 1 else '', []
            elif line:
                seq.append(line)
    if pid is not None:
        out.append((pid, ''.join(seq).upper()))
    return out


def kmers_of(seq, k):
    return [seq[i:i + k] for i in range(len(seq) - k + 1)]


def alignment_hits(sam_path, wanted):
    """{probe_id: [(reference, mismatches)]} for the given probes."""
    hits = {}
    with open(sam_path, encoding='utf-8') as fh:
        for line in fh:
            if line.startswith('@'):
                continue
            parts = line.split('\t', 3)
            if len(parts) < 3 or parts[0] not in wanted:
                continue
            m = _NM.search(line)
            hits.setdefault(parts[0], []).append((parts[2], int(m.group(1)) if m else None))
    return hits


def choose_k_list(files, k_cap, length_max):
    """Smallest k in [MIN_K, k_cap] whose pass rate at length_max reaches the
    target, from the distinct k-mers of `files`; k_cap if none does."""
    table = {}

    def rate(k):
        occ = table[k] / possible_canonical(k)
        return (1.0 - occ) ** (length_max - k + 1)

    def reached(k, distinct):
        table[k] = distinct
        return rate(k) >= TARGET_PASS_RATE

    ks = list(range(MIN_K, k_cap + 1))
    counts, bases, backend = distinct_counts(files, ks, stop=reached)
    table.update(counts)
    chosen = next((k for k in ks if k in table and rate(k) >= TARGET_PASS_RATE), None)
    met = chosen is not None
    if chosen is None:
        chosen = k_cap  # no k up to the cap reaches the target; every k was counted
    occ = table[chosen] / possible_canonical(chosen)
    return {
        'k': chosen,
        'occupancy': occ,
        'pass_rate': rate(chosen),
        'target_pass_rate': TARGET_PASS_RATE,
        'reached_target': met,
        'probe_length': length_max,
        'distinct_kmers': table[chosen],
        'bases': bases,
        'backend': backend,
        'table': {str(k): table[k] / possible_canonical(k) for k in sorted(table)},
    }


def run(job_dir, tokens, log=print):
    from organism_registry import load_registry

    screen_path = os.path.join(job_dir, SCREEN_FILE)
    if not os.path.exists(screen_path):
        raise RuntimeError("This job has no probe_screen.json: it was run before the sample "
                           "check existed, or it did not screen a microbiome catalogue. Run "
                           "the job again to use the sample check.")
    with open(screen_path, encoding='utf-8') as fh:
        screen = json.load(fh)

    registry = load_registry()
    cats = []
    for mb_id in screen['microbiomes']:
        found = registry.get_microbiome(mb_id)
        if found:
            cats.append((mb_id, found[1].display_name or mb_id, found[1].data_dir))
    index = CatalogueIndex(cats)
    cat_names = {c[0]: c[1] for c in cats}
    species = index.species(list(index.files))

    def ref_name(ref_id):
        if ref_id in cat_names:
            return cat_names[ref_id]
        host = registry.get_host(ref_id)
        return f"{host.display_name} Transcriptome" if host else ref_id

    def describe(g):
        return {'genome': g, 'species': species.get(g, ''),
                'catalogue': index.catalogue.get(g, '')}

    matcher = StrainMatcher({'id': g, 'species': species.get(g, ''),
                             'catalogue': index.catalogue.get(g, '')} for g in index.files)
    entries = matcher.match_all(tokens)
    resolved = [e for e in entries if e['status'] == 'matched']
    unresolved = [e for e in entries if e['status'] != 'matched']
    listed = list(dict.fromkeys(r['genome'] for r in resolved))
    if not listed:
        raise RuntimeError("None of the strains could be matched to a genome in this job's "
                           "catalogues.")
    if len(listed) > MAX_LISTED:
        raise RuntimeError(f"{len(listed)} genomes listed; the limit is {MAX_LISTED}.")
    listed_set = set(listed)
    log(f"Listed genomes: {len(listed)} resolved, {len(unresolved)} not used")

    # ---- self, as the job defined it -------------------------------------
    self_info = screen.get('self') or {'mode': 'none'}
    mode = self_info.get('mode', 'none')
    source_genome = self_info.get('genome') if mode == 'source_genome' else None
    self_contigs = set(self_info.get('contigs') or []) if mode == 'contigs' else set()
    listed_contigs = {}
    if mode == 'probe_genome':
        listed_contigs = {g: index.contigs(g) for g in listed}

    def is_self_ref(pid, ref):
        if mode == 'probe_genome':
            return same_genome(pid, ref)
        if mode == 'source_genome':
            return index.genome_of(ref) == source_genome
        if mode == 'contigs':
            return ref in self_contigs
        return False

    def self_genomes(pid):
        if mode == 'probe_genome':
            return {g for g, cs in listed_contigs.items() if any(same_genome(pid, c) for c in cs)}
        if mode == 'source_genome' and source_genome:
            return {source_genome}
        return set()

    # ---- probes ------------------------------------------------------------
    candidates = read_fasta(os.path.join(job_dir, 'candidate_probes.fa'))
    seqs = dict(candidates)
    # Whole-catalogue safe set: safe_probes.fa while the job runs; after a job
    # with a list, safe_probes.fa holds the sample set and the whole-catalogue
    # set is kept as WHOLE_CATALOGUE_FASTA.
    kept_path = os.path.join(job_dir, WHOLE_CATALOGUE_FASTA)
    if not os.path.exists(kept_path):
        kept_path = os.path.join(job_dir, 'safe_probes.fa')
    kept_ids = [pid for pid, _s in read_fasta(kept_path)]
    probes_info = screen.get('probes', {})
    offtarget_ids = [pid for pid, _s in candidates
                     if probes_info.get(pid, {}).get('stage') in ('alignment', 'host_alignment', 'kmer')]
    host_id = screen.get('host')
    max_mm = screen.get('max_mismatches')

    sam_path = os.path.join(job_dir, 'filtered_probe_alignments.sam')
    hits = alignment_hits(sam_path, set(offtarget_ids)) if os.path.exists(sam_path) else {}

    # ---- step 1 --------------------------------------------------------------
    step1_pass, rejected, origin, self_refs = [], [], {}, {}
    # Probes the job rejected at the alignment stage that pass it for the list
    # (no alignment to a listed strain other than self, none to the host).
    alignment_pass_for_list = 0
    # Per probe, the alignment targets that are a listed strain, the host or
    # self; every other target is a genome outside the list ("not listed").
    # The results page marks each alignment with this.
    ref_class = {}
    for pid in offtarget_ids:
        info = probes_info.get(pid, {})
        blocks, outside = [], {}
        host_aln = info.get('stage') == 'host_alignment'
        if hits.get(pid):
            ref_class.setdefault(pid, {})
        for ref, nm in hits.get(pid, []):
            g = index.genome_of(ref)
            if g not in index.files:
                host_aln = True
                ref_class.setdefault(pid, {}).setdefault('host', set()).add(ref)
                continue
            if is_self_ref(pid, ref):
                self_refs.setdefault(pid, set()).add(ref)
                ref_class.setdefault(pid, {}).setdefault('self', set()).add(ref)
                continue
            if g in listed_set:
                ref_class.setdefault(pid, {}).setdefault('listed', set()).add(ref)
                blocks.append({'type': 'listed_alignment', 'genome': g, 'mismatches': nm})
            else:
                outside[g] = nm if g not in outside or nm is None else min(outside[g], nm)
        if host_aln:
            blocks.append({'type': 'host_alignment'})
        if (info.get('stage') in ('alignment', 'host_alignment')
                and not any(b['type'] in ('listed_alignment', 'host_alignment') for b in blocks)):
            alignment_pass_for_list += 1
        if host_id and 'host_kmer_hits' in info:
            hk = info['host_kmer_hits']
            if hk is None:
                blocks.append({'type': 'host_kmer_unknown'})
            elif hk > 0:
                blocks.append({'type': 'host_kmer', 'kmers': hk, 'k': screen['kmer_k'].get(host_id)})
        kmer_refs = {ref: n for ref, n in (info.get('kmer_offtarget') or {}).items() if n}
        origin[pid] = {
            'stage': info.get('stage'),
            'outside_alignments': [
                {**describe(g), 'mismatches': nm}
                for g, nm in sorted(outside.items(), key=lambda kv: (kv[1] is None, kv[1], kv[0]))
            ][:10],
            'n_outside_genomes': len(outside),
            'kmer_matches': [
                {'reference': ref, 'name': ref_name(ref), 'kmers': n,
                 'k': screen['kmer_k'].get(ref)}
                for ref, n in sorted(kmer_refs.items()) if ref != host_id
            ],
        }
        if blocks:
            # De-duplicate listed-genome blocks (several contigs of one genome).
            seen, uniq = set(), []
            for b in blocks:
                key = (b['type'], b.get('genome'))
                if key not in seen:
                    seen.add(key)
                    uniq.append({**b, **({'species': species.get(b['genome'], '')} if 'genome' in b else {})})
            rejected.append({'probe_id': pid, 'step': 1, 'reasons': uniq})
        else:
            step1_pass.append(pid)
    log(f"Step 1: {len(offtarget_ids)} rejected by the job for off-target reasons; "
        f"{len(step1_pass)} candidates, {len(rejected)} still rejected")

    # ---- k_list ----------------------------------------------------------------
    occ_genomes = [g for g in listed if g != source_genome]
    warnings = []
    kmer_info = None
    flags = {}
    rescued = []
    if not occ_genomes:
        warnings.append("No listed genome other than the target genome: no microbial off-target "
                        "check was done; only the job's host results apply.")
        rescued = list(step1_pass)
    else:
        job_k = screen.get('kmer_k', {})
        cat_ids = sorted({index.catalogue_id[g] for g in occ_genomes})
        caps = {f"job k for {cat_names.get(c, c)}": job_k[c] for c in cat_ids if c in job_k}
        caps['shortest probe'] = int(screen['probe_length_min'])
        caps['GPU counter limit'] = MAX_K
        k_cap = min(caps.values())
        files = [index.files[g] for g in occ_genomes]
        t0 = time.time()
        kmer_info = choose_k_list(files, k_cap, int(screen['probe_length_max']))
        kmer_info['k_cap'] = k_cap
        kmer_info['k_cap_from'] = [name for name, v in caps.items() if v == k_cap]
        kmer_info['genomes_counted'] = len(occ_genomes)
        kmer_info['job_k'] = {c: job_k.get(c) for c in cat_ids}
        k_list = kmer_info['k']
        log(f"k_list = {k_list} (cap {k_cap}; occupancy {kmer_info['occupancy']:.4g}, pass rate "
            f"{kmer_info['pass_rate']:.1%} at L={kmer_info['probe_length']}; "
            f"{kmer_info['backend']}, {time.time() - t0:.1f}s)")

        # ---- step 2 --------------------------------------------------------
        check_ids = step1_pass + [p for p in kept_ids if p not in step1_pass]
        probe_kmers = {p: kmers_of(seqs.get(p, ''), k_list) for p in check_ids}
        all_kmers = {km for kms in probe_kmers.values() for km in kms}
        scan = [g for g in listed if g != source_genome]
        t0 = time.time()
        per_file = wanted_counts_per_file([index.files[g] for g in scan], k_list, all_kmers)
        per_genome = {g: per_file[index.files[g]] for g in scan}
        log(f"Step 2: counted {len(all_kmers):,} {k_list}-mers of {len(check_ids)} probes in "
            f"{len(scan)} genomes ({time.time() - t0:.1f}s)")
        for p in check_ids:
            own = self_genomes(p)
            matches = []
            for g in scan:
                if g in own:
                    continue
                counts = per_genome[g]
                n = sum(1 for km in probe_kmers[p] if counts.get(km, 0) > 0)
                if n:
                    matches.append({**describe(g), 'kmers': n})
            if matches:
                flags[p] = matches
        for p in step1_pass:
            if p in flags:
                rejected.append({'probe_id': p, 'step': 2, 'reasons': [
                    {'type': 'listed_kmer', 'k': k_list, **m} for m in flags[p]]})
            else:
                rescued.append(p)

    # ---- output ----------------------------------------------------------------
    # Sample safe set: kept probes without a k_list match, then rescued probes.
    # For a rescued probe every alignment is either self (self_refs) or to a
    # genome outside the list, which the browser marks "not in your sample".
    kept_clean = [p for p in kept_ids if p not in flags]
    flagged = [{'probe_id': p, 'listed_kmer_matches': flags[p]} for p in kept_ids if p in flags]
    rescued_out = [{'probe_id': p, 'originally_rejected': origin.get(p),
                    'self_refs': sorted(self_refs.get(p, ()))} for p in rescued]
    rejected.sort(key=lambda r: (r['step'], r['probe_id']))
    return {
        'status': 'done',
        'listed': [{**describe(g), 'self': g == source_genome} for g in listed],
        'resolved': resolved,
        'unresolved': unresolved,
        'self_mode': mode,
        'source_genome': source_genome,
        'max_mismatches': max_mm,
        'job_kmer_k': screen.get('kmer_k', {}),
        'host': host_id,
        'host_name': ref_name(host_id) if host_id else None,
        'kmer': kmer_info,
        'counts': {
            'whole_catalogue_safe': len(kept_ids),
            'flagged': len(flagged),
            'rescued': len(rescued),
            'sample_safe': len(kept_clean) + len(rescued),
            'job_rejected_offtarget': len(offtarget_ids),
            'passed_alignment_extra': alignment_pass_for_list,
            'step1_candidates': len(step1_pass),
            'still_rejected_step1': sum(1 for r in rejected if r['step'] == 1),
            'still_rejected_step2': sum(1 for r in rejected if r['step'] == 2),
        },
        'sample_safe_ids': kept_clean + rescued,
        'alignment_refs': {p: {kind: sorted(refs)[:500] for kind, refs in kinds.items()}
                           for p, kinds in ref_class.items()},
        'rescued': rescued_out,
        'flagged': flagged,
        'still_rejected': rejected,
        'warnings': warnings,
    }


def main():
    parser = argparse.ArgumentParser(description='Sample check on a finished job folder (offline use)')
    parser.add_argument('--job-dir', required=True)
    args = parser.parse_args()
    os.chdir(ROOT)
    job_dir = os.path.abspath(args.job_dir)
    tokens = json.load(sys.stdin)
    if not isinstance(tokens, list):
        print("Error: expected a JSON list of strains on stdin")
        return 1
    tokens = [str(t) for t in tokens]
    started = _now()
    write_result(job_dir, {'status': 'running', 'strains_input': tokens, 'started_at': started})
    try:
        result = run(job_dir, tokens)
    except Exception as exc:
        traceback.print_exc()
        write_result(job_dir, {'status': 'failed', 'strains_input': tokens,
                               'started_at': started, 'finished_at': _now(), 'error': str(exc)})
        return 1
    result.update({'strains_input': tokens, 'started_at': started, 'finished_at': _now()})
    write_result(job_dir, result)
    c = result['counts']
    print(f"Done: {c['rescued']} rescued, {c['flagged']} of {c['whole_catalogue_safe']} "
          f"whole-catalogue safe probes flagged; {c['sample_safe']} safe in the sample")
    return 0


if __name__ == '__main__':
    sys.exit(main())
