<script>
  import { createEventDispatcher, onMount } from 'svelte';
  import Button from './Button.svelte';
  import StrainPicker from './StrainPicker.svelte';
  const dispatch = createEventDispatcher();

  export let mode = 'microbe';
  let inputType = 'gene';

  // Organism registry loaded from /config/organisms (backed by
  // config/organisms.yml). Renders the host dropdown + microbiome
  // catalog list. Falls back to a minimal set if the fetch fails.
  let organisms = { hosts: [] };
  let organismsLoaded = false;
  onMount(async () => {
    try {
      const res = await fetch('/api/organisms');
      if (res.ok) {
        organisms = await res.json();
        const def = organisms.hosts.find(h => h.default) || organisms.hosts[0];
        if (def) species = def.id;
      }
    } catch (err) {
      console.warn('Failed to load organism registry:', err);
    } finally {
      organismsLoaded = true;
    }
  });
  $: currentHost = organisms.hosts.find(h => h.id === species);
  $: hostMicrobiomes = currentHost ? currentHost.microbiomes : [];

  // In microbial mode only hosts that have at least one microbiome catalog
  // are useful — drop the others. In host mode all organisms are eligible.
  $: visibleHosts = mode === 'microbe'
    ? organisms.hosts.filter(h => h.microbiomes && h.microbiomes.length > 0)
    : organisms.hosts.filter(h => h.has_genome !== false);

  // If the user switches to microbial mode while currently on a host that
  // has no microbiomes (e.g. zebrafish), bounce them to the first valid one.
  $: if (mode === 'microbe' && organismsLoaded && visibleHosts.length > 0
        && !visibleHosts.some(h => h.id === species)) {
    species = visibleHosts[0].id;
  }
  const defaultGeneSequence = `>MGYG000000001_1
CATAACATTTCTTTTCTTATAAATAAATTAATGGGTAAAAATGACTCTTTAGCTAAAATA
AAAGAACTAGTATTTGGATAAAATTTACAAATACTAGTCACTATGGGTCTATTTTTTTGC
AAAAAATATTTTACTTTATTTGGAAATTAAATTTAACTAGCACAATAGATTAATATATAT
AATTTTTTTATAACAGAGGAGATAGTAGTCTAGAAATAGCTTCTTTTATTTTGATAGATC
TAGCTCTAGAGTTGTACATTTCAATAGTCATTGATTTAGAGTTAGTAATATCTTTTTCAA
ATATTAGTCTTTGTTTTTTAGAAACATCTTCAGAATAGATAAAAGCATTTACTTCAAAAT
TAAGTTCAAAACTTCTAATATCCATATTGGCAGTTCCTATAGAACAAATAGAATCATCGA
TAACTATAGTTTTCGCATGTAAGAAAGCATCATCGCCATAAGTATAAATTTTAGCACCAA
ATTTTAATAATTCTCCTGCATAAGAACAAGATGCCCAGTATACAAATGGATGGTCTGGCT
TAGATGGTATCATGATTCTTACATCAACACCAGACAAACATGCTATTTTTAATGAATCAA
TTAGAGTTCTATCTAAAATAAGGTACGGGCTTTGTATATATATATATTTTCTAGCTTTTT
GTATCATCTTAATATAGCCATATTTAATTTCATCTAATTCAGTTATATCCGGTCCACTAG
AAACAATTTGAATTCCAACATTGCTAGATGAATCATTGTAGTATATGTTAGATGTTTGGT
AGTCATTAAAGTACTTAGCTAAGTCAAGATTTTCTTTAGTTGTGTATCTCCAATCTAAAA
TAAATCTTGTATTAAGATCAATAACAGACCCACCTGTAAGTCTTAAATGAGTGTCTCGCC
ATTCTCCAAACTTAGGATCCTTTCCTAAATATTCATCACCTACATTATTTCCTCCGACAA
ATGCTACATTACCGTCAATTACAACAATTTTACGGTGATTTCTATAATTTAAATTGAAAT
TGACTATTTTAAGTAGAGAAGGGAAGAATGCTCCAGTTTTTACACCATTCTTTTTTAATT
TTATTAAAGTTTTATCTGAAAGTAGTCTACTACCAACTGAATCATATAAAAGTCTAACTT
CAACTCCACTTTTAGCTTTTTCAATAAGAATATCGATTATTTGATTTCCAATATTATCAT
CTTTGAAAATATAAAATTGTATATTTATATAACTTTTAGCATTTTTTAACTCAAATAAAA
GGGAATCAAAGAAATCTTTAGAACGATCATAAATATTAACACTATTATTATTAGTGTAAT
GAGCACTATTTGAATTAGTAAGAGCATCTATCATATCTATATTATTTTTTAAATTTTCAT
CATGCATAGATGAATACTTTAATATATCTTTTGTTTTAGATATGTTTTCTTTTATAATTT
CATCTTCTTGCTCTTTTATTTTAAACATATTATCTTTTGCTACACCTCGGCCAACTAACA
TATATAATATAAATCCTCCGGCAGGAAGAATAGTCAGAACTGCAGTCCATGCAACTATTG
TTTCTATACTTCTTTTTTCTTTAAATATAAGAATTAGAATAACAATGAAGTTGATTATAT
ATATAGATGTAGCGATAATTTCATAAGCCGAGTACTCTAAAAATGATAACAATGAAGCAC
CTCCTATATTTTGTGATTTATTCTATTATATAAAATAAATCAATAATAAAAAAGGACAAA`;

  const defaultProbeSequence = `>probe_6|start=504|end=539|MGYG000000001_1
GAACAAGATGCCCAGTATACAAATGGATGGTCTGGC
>probe_7|start=505|end=540|MGYG000000001_1
AACAAGATGCCCAGTATACAAATGGATGGTCTGGCT
>probe_8|start=506|end=541|MGYG000000001_1
ACAAGATGCCCAGTATACAAATGGATGGTCTGGCTT
>probe_14|start=512|end=547|MGYG000000001_1
TGCCCAGTATACAAATGGATGGTCTGGCTTAGATGG
>probe_15|start=513|end=548|MGYG000000001_1
GCCCAGTATACAAATGGATGGTCTGGCTTAGATGGT
>probe_25|start=864|end=899|MGYG000000001_1
ACAGACCCACCTGTAAGTCTTAAATGAGTGTCTCGC
>probe_26|start=865|end=900|MGYG000000001_1
CAGACCCACCTGTAAGTCTTAAATGAGTGTCTCGCC
>probe_27|start=866|end=901|MGYG000000001_1
AGACCCACCTGTAAGTCTTAAATGAGTGTCTCGCCA
>probe_28|start=867|end=902|MGYG000000001_1
GACCCACCTGTAAGTCTTAAATGAGTGTCTCGCCAT
>probe_29|start=868|end=903|MGYG000000001_1
ACCCACCTGTAAGTCTTAAATGAGTGTCTCGCCATT
>probe_44|start=888|end=923|MGYG000000001_1
TGAGTGTCTCGCCATTCTCCAAACTTAGGATCCTTT
>probe_46|start=890|end=925|MGYG000000001_1
AGTGTCTCGCCATTCTCCAAACTTAGGATCCTTTCC
>probe_47|start=891|end=926|MGYG000000001_1
GTGTCTCGCCATTCTCCAAACTTAGGATCCTTTCCT
>probe_63|start=1510|end=1545|MGYG000000001_1
TAAATCCTCCGGCAGGAAGAATAGTCAGAACTGCAG
>probe_64|start=1511|end=1546|MGYG000000001_1
AAATCCTCCGGCAGGAAGAATAGTCAGAACTGCAGT
>probe_65|start=1512|end=1547|MGYG000000001_1
AATCCTCCGGCAGGAAGAATAGTCAGAACTGCAGTC
>probe_66|start=1513|end=1548|MGYG000000001_1
ATCCTCCGGCAGGAAGAATAGTCAGAACTGCAGTCC
>probe_67|start=1514|end=1549|MGYG000000001_1
TCCTCCGGCAGGAAGAATAGTCAGAACTGCAGTCCA
>probe_68|start=1515|end=1550|MGYG000000001_1
CCTCCGGCAGGAAGAATAGTCAGAACTGCAGTCCAT
>probe_69|start=1516|end=1551|MGYG000000001_1
CTCCGGCAGGAAGAATAGTCAGAACTGCAGTCCATG
>probe_70|start=1517|end=1552|MGYG000000001_1
TCCGGCAGGAAGAATAGTCAGAACTGCAGTCCATGC
>probe_71|start=1518|end=1553|MGYG000000001_1
CCGGCAGGAAGAATAGTCAGAACTGCAGTCCATGCA
>probe_72|start=1519|end=1554|MGYG000000001_1
CGGCAGGAAGAATAGTCAGAACTGCAGTCCATGCAA
>probe_73|start=1520|end=1555|MGYG000000001_1
GGCAGGAAGAATAGTCAGAACTGCAGTCCATGCAAC
>probe_74|start=1521|end=1556|MGYG000000001_1
GCAGGAAGAATAGTCAGAACTGCAGTCCATGCAACT`;

  let pastedText = '';
  $: placeholderText = inputType === 'gene' ? defaultGeneSequence : defaultProbeSequence;
  // Leaving a range blank applies the default for the current input mode.
  // Gene input falls back to the design range; probe input applies no filter
  // at all, so provided probes are never dropped.
  $: gcPlaceholder = inputType === 'gene'
    ? 'e.g. 40-80 or 50 (default: 40-80)'
    : 'e.g. 40-80 or 50 (optional - no filter by default)';
  $: tmPlaceholder = inputType === 'gene'
    ? 'e.g. 42-47 or 45 (default: 42-47)'
    : 'e.g. 42-47 or 45 (optional - no filter by default)';
  let species = 'human';
  let selectedMicrobiomes = [];
  let alignMicrobiome = false;
  let alignHost = true;
  $: if (mode === 'host') {
    alignHost = true;
    alignMicrobiome = false;
    selectedMicrobiomes = [];
  }
  $: if (mode === 'microbe' && currentHost && currentHost.has_genome === false) {
    alignHost = false;
  }
  let probe_length = '';
  let max_mismatches = '';
  let max_bulges = '';
  let tmRange = '';
  let gcRange = '';
  let rnaDnaTm = false;
  let uploading = false;
  let error = ''; 
  $: hostLabel = currentHost ? `${currentHost.display_name} Transcriptome` : 'Organism Transcriptome';

  // ---- K-mer screen: one k per screened reference -------------------------
  // Same rule as core/kmer_occupancy.py: a random probe of length L passes the
  // screen at k with probability (1 - occupancy_k)^(L - k + 1); the default k
  // is the smallest k <= L reaching 90%. Mixed-length probe sets use the
  // longest probe for the default, capped at the shortest (every probe needs
  // at least one k-mer). The pipeline applies the same rule, so only values
  // the user changes are sent.
  const TARGET_PASS_RATE = 0.9;
  const MIN_K = 14;
  const MAX_K = 32;
  // Same as core/kmer_occupancy.py FALLBACK_K_HOST / FALLBACK_K_MICROBE: the
  // largest measured default of each kind, used when a reference's table is
  // missing or out of date. A small k rejects almost everything by chance
  // against large catalogues.
  const FALLBACK_K_HOST = 18;
  const FALLBACK_K_MICROBE = 21;

  function passRate(occupancy, k, L) {
    const occ = occupancy ? occupancy[String(k)] : undefined;
    const n = L - k + 1;
    if (occ === undefined || occ === null || n < 1) return null;
    return Math.pow(1 - occ, n);
  }

  // status: 'ok' | 'missing' | 'stale' (from /api/organisms); isHost picks the fallback.
  function defaultK(occupancy, Lmax, Lmin, isHost, status) {
    const ks = Object.keys(occupancy || {}).map(Number).sort((a, b) => a - b);
    const fb = isHost ? FALLBACK_K_HOST : FALLBACK_K_MICROBE;
    const fallback = (why) => ({
      k: Math.min(fb, Lmin),
      warn: true,
      note: `⚠️ ${why}; fallback k=${fb}${fb > Lmin ? `, capped at ${Lmin} bp` : ''}`,
    });
    if (status === 'stale') return fallback('occupancy table out of date for this reference');
    if (ks.length === 0) return fallback('no occupancy table for this reference');
    let best = null;
    for (const k of ks) {
      if (k < MIN_K || k > Math.min(Lmax, MAX_K)) continue;
      const r = passRate(occupancy, k, Lmax);
      if (r === null) continue;
      if (r >= TARGET_PASS_RATE) { best = { k, met: true }; break; }
      if (!best || r > best.rate) best = { k, rate: r, met: false };
    }
    if (!best) return fallback('no tabulated k fits this probe length');
    if (best.k > Lmin) return { k: Lmin, note: `capped at shortest probe (${Lmin} bp)` };
    return { k: best.k, note: best.met ? `default for L=${Lmax}` : `best available for L=${Lmax} (below 90%)` };
  }

  function sequenceLengths(text) {
    const lengths = [];
    let cur = null;
    for (const raw of text.split('\n')) {
      const line = raw.trim();
      if (line.startsWith('>')) {
        if (cur !== null && cur > 0) lengths.push(cur);
        cur = 0;
      } else if (cur !== null) {
        cur += line.replace(/\s/g, '').length;
      }
    }
    if (cur !== null && cur > 0) lengths.push(cur);
    return lengths;
  }

  $: probeLengths = inputType === 'gene'
    ? [Number(probe_length) || 36]
    : sequenceLengths(pastedText.trim() ? pastedText : defaultProbeSequence);
  $: Lmax = probeLengths.length ? Math.max(...probeLengths) : 36;
  $: Lmin = probeLengths.length ? Math.min(...probeLengths) : 36;

  $: screenedRefs = (() => {
    const refs = [];
    if (!currentHost) return refs;
    if (currentHost.has_genome && (mode === 'host' || alignHost)) {
      refs.push({ id: currentHost.id, name: hostLabel, occupancy: currentHost.kmer_occupancy || {},
                  isHost: true, status: currentHost.kmer_occupancy_status });
    }
    if (mode !== 'host' && alignMicrobiome) {
      for (const m of hostMicrobiomes) {
        if (selectedMicrobiomes.includes(m.id)) {
          refs.push({ id: m.id, name: m.display_name, occupancy: m.kmer_occupancy || {},
                      isHost: false, status: m.kmer_occupancy_status });
        }
      }
    }
    return refs;
  })();

  // Values the user typed, per reference id ('' or missing = use default).
  let kmerOverrides = {};
  $: kmerRows = screenedRefs.map(r => {
    const def = defaultK(r.occupancy, Lmax, Lmin, r.isHost, r.status);
    const typed = kmerOverrides[r.id];
    const overridden = typed !== undefined && typed !== '' && typed !== null;
    const k = overridden ? Number(typed) : def.k;
    const rMax = Number.isInteger(k) ? passRate(r.occupancy, k, Lmax) : null;
    const rMin = Number.isInteger(k) ? passRate(r.occupancy, k, Lmin) : null;
    let rateText;
    if (Object.keys(r.occupancy || {}).length === 0) {
      rateText = r.status === 'stale'
        ? 'pass rate unknown (occupancy table out of date)'
        : 'pass rate unknown (no occupancy table)';
    }
    else if (rMax === null) rateText = 'pass rate unknown (k not in occupancy table)';
    else if (Lmin === Lmax) rateText = `pass rate ${(rMax * 100).toFixed(1)}% at L=${Lmax}`;
    else rateText = `pass rate ${(rMax * 100).toFixed(1)}% (L=${Lmax}) to ${(rMin * 100).toFixed(1)}% (L=${Lmin})`;
    const low = (rMax !== null && rMax < TARGET_PASS_RATE) || (!overridden && def.warn === true);
    return { ...r, def, k, overridden, rateText, low, rate: rMax };
  });

  // One-line summary shown while the K-mer Screen section is collapsed.
  $: kmerAnyLow = kmerRows.some(r => r.low);
  $: kmerSummary = kmerRows.map(r => {
    const tags = [r.overridden ? 'custom' : (r.def.warn ? 'fallback' : 'default')];
    if (r.low) tags.push(r.rate === null ? 'pass rate unknown' : `pass rate ${(r.rate * 100).toFixed(1)}%`);
    return `${r.name}: k = ${r.k} (${tags.join('; ')})`;
  }).join(' · ');

  function setKmerOverride(id, value) {
    kmerOverrides = { ...kmerOverrides, [id]: value };
  }
  function resetKmer(id) {
    const { [id]: _drop, ...rest } = kmerOverrides;
    kmerOverrides = rest;
  }
  // ---- Target genome (microbial gene input screened against a catalogue) --
  // 'infer': the genome with the most exact probe matches counts as self (default).
  // 'genome': the user names it. 'none': the target is not in the catalogue,
  // so every hit counts as off-target.
  let targetMode = 'infer';
  let targetGenomeText = '';
  let catalogueGenomes = [];
  let genomesFor = '';
  $: showTargetGenome = mode === 'microbe' && inputType === 'gene'
    && alignMicrobiome && selectedMicrobiomes.length > 0;
  // Optional: the strains present in the sample. Off (default) = the whole
  // catalogue is the off-target background, as always. On = the job still
  // screens the whole catalogue, then keeps the probes safe in this sample.
  let useSampleStrains = false;
  let sampleStrains = [];
  let strainsPending = 0;
  let strainsChecking = false;
  $: showSampleStrains = mode !== 'host' && alignMicrobiome && selectedMicrobiomes.length > 0;
  $: genomeKey = (showTargetGenome || (showSampleStrains && useSampleStrains))
    ? selectedMicrobiomes.join(',') : '';
  $: if (genomeKey && genomeKey !== genomesFor) loadCatalogueGenomes(genomeKey);
  async function loadCatalogueGenomes(key) {
    genomesFor = key;
    const ids = key.split(',');
    const lists = await Promise.all(ids.map(id =>
      fetch(`/api/catalogues/${encodeURIComponent(id)}/genomes`)
        .then(r => (r.ok ? r.json() : { genomes: [] }))
        .catch(() => ({ genomes: [] }))));
    if (genomesFor !== key) return;
    // One list across the selected catalogues, each genome tagged with its
    // catalogue. An id in two catalogues is kept once (the first, as the
    // pipeline does).
    const seen = new Set();
    catalogueGenomes = lists.flatMap((l, i) => (l.genomes || []).map(g => ({
      ...g, catalogue: l.name || ids[i],
    }))).filter(g => !seen.has(g.id) && seen.add(g.id));
  }
  $: multiCatalogue = selectedMicrobiomes.length > 1;
  $: catalogueGenomeIds = new Set(catalogueGenomes.map(g => g.id));
  // The text box holds "<genome id> <species>"; the id is the first word.
  $: targetGenomeId = (targetGenomeText.trim().split(/\s+/)[0] || '');
  $: targetGenomeMatch = catalogueGenomes.find(g => g.id === targetGenomeId);

  let effectiveSpecies;
  $: {
    if (selectedMicrobiomes.length && alignMicrobiome) {
      effectiveSpecies = selectedMicrobiomes[0];
    } else {
      effectiveSpecies = species;
    }
  }
  async function submit(e) {
    e.preventDefault();
    error = '';

    console.log('=== FORM SUBMISSION DEBUG ===');
    console.log('Input type:', inputType);
    console.log('Pasted text length:', pastedText.length);
    console.log('Pasted text (first 100 chars):', pastedText.substring(0, 100));

    // Use default value if user didn't provide input
    const sequenceToSubmit = pastedText.trim().length === 0 
      ? (inputType === 'gene' ? defaultGeneSequence : defaultProbeSequence)
      : pastedText;

    console.log('Sequence to submit (first 100 chars):', sequenceToSubmit.substring(0, 100));

    if (probe_length !== '' && probe_length != null) {
      const pl = Number(probe_length);
      if (!Number.isInteger(pl)) {
        error = 'Probe length must be a whole number of base pairs (no negative or fractional values).';
        return;
      }
      if (pl < 20 || pl > 50) {
        error = 'Probe length must be between 20 and 50 bp';
        return;
      }
    }
    for (const row of kmerRows) {
      if (!row.overridden) continue;
      if (!Number.isInteger(row.k) || row.k < MIN_K) {
        error = `K-mer length for ${row.name} must be a whole number of ${MIN_K} or greater.`;
        return;
      }
      if (row.k > Lmin) {
        error = `K-mer length for ${row.name} (${row.k}) exceeds the ${inputType === 'gene' ? 'probe length' : 'shortest probe'} (${Lmin} bp).`;
        return;
      }
    }
    if (max_bulges !== '' && max_bulges != null) {
      const mb = Number(max_bulges);
      if (!Number.isInteger(mb) || mb < 0 || mb > 2) {
        error = 'Max bulges must be a whole number from 0 to 2. Only 0, 1 or 2 is possible.';
        return;
      }
    }
    if (max_mismatches !== '' && max_mismatches != null) {
      const mm = Number(max_mismatches);
      if (!Number.isInteger(mm) || mm < 0) {
        error = 'Max mismatches must be a whole number of 0 or greater (no negative or fractional values).';
        return;
      }
    }
    if (tmRange !== '') {
      const parts = tmRange.split('-').map(s => parseFloat(s.trim()));
      if (parts.some(isNaN) || parts.length < 1 || parts.length > 2) {
        error = 'Enter a single Tm (e.g. 45) or a range (e.g. 42-47)';
        return;
      }
      if (parts.some(v => v < 10 || v > 100)) {
        error = 'Please enter a valid Tm value';
        return;
      }
      if (parts.length === 2 && parts[0] > parts[1]) {
        error = 'Tm minimum cannot be greater than maximum';
        return;
      }
    }
    if (gcRange !== '') {
      const parts = gcRange.split('-').map(s => parseFloat(s.trim()));
      if (parts.some(isNaN) || parts.length < 1 || parts.length > 2) {
        error = 'Enter a single GC% (e.g. 50) or a range (e.g. 40-80)';
        return;
      }
      if (parts.some(v => v < 0 || v > 100)) {
        error = 'GC% must be between 0 and 100';
        return;
      }
      if (parts.length === 2 && parts[0] > parts[1]) {
        error = 'GC minimum cannot be greater than maximum';
        return;
      }
    }
    if (!alignMicrobiome && !alignHost) {
      error = 'Please select at least one target (Host Transcriptome or Additional Microbiome)';
      return;
    }
    if (alignMicrobiome && selectedMicrobiomes.length === 0) {
      if (alignHost) {
        error = 'Please select a microbiome type or uncheck Additional Microbiome';
      } else {
        error = 'Please select a microbiome type, or uncheck Additional Microbiome and select a host transcriptome';
      }
      return;
    }
    if (showTargetGenome && targetMode === 'genome') {
      if (!targetGenomeId) {
        error = 'Choose the target genome from the list, or select another Target Genome option.';
        return;
      }
      if (catalogueGenomes.length > 0 && !catalogueGenomeIds.has(targetGenomeId)) {
        error = `Target genome "${targetGenomeId}" is not in the selected catalogue${multiCatalogue ? 's' : ''}. Pick one from the list.`;
        return;
      }
    }
    if (showSampleStrains && useSampleStrains) {
      if (sampleStrains.length === 0) {
        error = 'List at least one strain in your sample, or untick "List the strains in my sample".';
        return;
      }
      if (strainsChecking) {
        error = 'The listed strains are still being matched to the catalogue. Try again in a moment.';
        return;
      }
      if (strainsPending > 0) {
        error = `Confirm or remove the ${strainsPending} strain name${strainsPending === 1 ? '' : 's'} that did not match a genome.`;
        return;
      }
    }

    if (inputType === 'gene') {
      const effectiveProbeLength = probe_length || 36;
      const lines = sequenceToSubmit.split('\n');
      let currentHeader = '';
      let currentSeq = '';
      const shortSequences = [];
      let headerCount = 0;

      for (const line of lines) {
        const trimmed = line.trim();
        if (trimmed.startsWith('>')) {
          headerCount++;
          if (currentHeader && currentSeq.length > 0 && currentSeq.length < effectiveProbeLength) {
            shortSequences.push({ header: currentHeader, length: currentSeq.length });
          }
          currentHeader = trimmed.substring(1).split(/\s/)[0] || 'unnamed';
          currentSeq = '';
        } else {
          currentSeq += trimmed.replace(/\s/g, '');
        }
      }
      if (currentHeader && currentSeq.length > 0 && currentSeq.length < effectiveProbeLength) {
        shortSequences.push({ header: currentHeader, length: currentSeq.length });
      }

      if (headerCount > 1) {
        error = `Only a single FASTA sequence is allowed per job. Found ${headerCount} sequences. Please submit one sequence at a time.`;
        return;
      }

      if (shortSequences.length > 0) {
        const details = shortSequences.map(s => `"${s.header}" (${s.length} bp)`).join(', ');
        error = `${shortSequences.length === 1 ? 'Sequence' : 'Sequences'} shorter than probe length (${effectiveProbeLength} bp): ${details}. Please remove short sequences or reduce the probe length.`;
        return;
      }
    }

    if (inputType === 'probe') {
      const lines = sequenceToSubmit.split('\n').map(l => l.trim()).filter(l => l.length > 0);
      const headersWithoutSeq = [];
      const seqsWithoutHeader = [];
      let lastWasHeader = false;
      let lastHeader = '';

      for (let i = 0; i < lines.length; i++) {
        const line = lines[i];
        if (line.startsWith('>')) {
          if (lastWasHeader) {
            headersWithoutSeq.push(lastHeader);
          }
          lastHeader = line.split(/\s/)[0].substring(1) || `line ${i + 1}`;
          lastWasHeader = true;
        } else if (/^[ATCGNatcgn]+$/.test(line)) {
          if (!lastWasHeader) {
            seqsWithoutHeader.push(`line ${i + 1}`);
          }
          lastWasHeader = false;
        }
      }
      if (lastWasHeader) {
        headersWithoutSeq.push(lastHeader);
      }

      if (headersWithoutSeq.length > 0) {
        error = `FASTA header without sequence: "${headersWithoutSeq[0]}". Every header must be followed by a nucleotide sequence.`;
        return;
      }
      if (seqsWithoutHeader.length > 0) {
        error = 'Sequence found without a FASTA header. Every sequence must be preceded by a header line (starting with ">").';
        return;
      }
      if (lines.length === 0 || !lines.some(l => l.startsWith('>'))) {
        error = 'Invalid FASTA format: no FASTA headers found. Each probe must have a header line (starting with ">") followed by its sequence.';
        return;
      }
    }

    // Host-token routing applies only when the user explicitly chose host probe
    // design. In microbial mode the input is treated as microbial regardless of
    // header content — any host alignment downstream is counted as cross-
    // reactivity, not as a routing decision here. The "Mode" chip at the top of
    // the form is the user-facing signal.
    if (mode === 'host') {
      try {
        const hostFd = new FormData();
        hostFd.append('fasta', sequenceToSubmit);
        hostFd.append('species', effectiveSpecies);
        const hostResp = await fetch('/validate-host-token', { method: 'POST', body: hostFd });
        if (hostResp.ok) {
          const hostJson = await hostResp.json();
          if (hostJson.is_host && hostJson.should_block) {
            error = hostJson.message;
            return;
          }
        }
      } catch (err) {
        console.warn('Host-token check failed (continuing — backend will re-check):', err);
      }
    }

    const form = new FormData();

    if (inputType === 'gene') {
      form.append('gene_sequence', sequenceToSubmit);
      console.log('Appending gene_sequence');
    } else {
      form.append('probe_sequence', sequenceToSubmit);
      console.log('Appending probe_sequence');
    }
    form.append('species', effectiveSpecies);
    form.append('microbiomes', alignMicrobiome ? selectedMicrobiomes.join(',') : '');
    form.append('mode', mode);
    form.append('align_microbiome', alignMicrobiome ? 'true' : 'false');
    form.append('align_host', alignHost ? 'true' : 'false');
    if (inputType === 'gene') {
      form.append('probe_length', String(probe_length || 36));
    }
    // Only k values the user changed; the pipeline computes the same default
    // for every other reference and reports which applied.
    const kmerLengths = kmerRows
      .filter(r => r.overridden && r.k !== r.def.k)
      .map(r => `${r.id}=${r.k}`)
      .join(',');
    form.append('kmer_lengths', kmerLengths);
    form.append('max_mismatches', String(max_mismatches === '' || max_mismatches == null ? 2 : max_mismatches));
    form.append('max_bulges', String(max_bulges === '' || max_bulges == null ? 0 : max_bulges));
    // Send blank when the user left the field empty; the backend then picks a
    // default that suits the input mode instead of forcing the design range.
    form.append('tm_range', tmRange);
    form.append('gc_range', gcRange);
    form.append('rna_dna_tm', rnaDnaTm ? 'true' : 'false');
    form.append('target_genome', !showTargetGenome ? ''
      : targetMode === 'genome' ? targetGenomeId
      : targetMode === 'none' ? 'none' : '');
    form.append('sample_strains', showSampleStrains && useSampleStrains && sampleStrains.length
      ? JSON.stringify(sampleStrains) : '');

    console.log('Form data being sent:');
    for (let [key, value] of form.entries()) {
      console.log(`  ${key}:`, typeof value === 'string' ? value.substring(0, 50) + '...' : value);
    }

    uploading = true;
    try {
      console.log('Sending POST request to /jobs...');
      const res = await fetch('/jobs', { method: 'POST', body: form });
      console.log('Response status:', res.status);
      
      const contentType = res.headers.get('content-type') || '';
      let data;

      if (contentType.includes('application/json')) {
        data = await res.json();
      } else {
        const text = await res.text();
        console.log('Response text:', text);
        try {
          data = JSON.parse(text);
        } catch {
          data = { detail: text };
        }
      }

      console.log('Response data:', data);

      if (!res.ok) {
        throw new Error(data.detail || `HTTP ${res.status} ${res.statusText}`);
      }

      console.log('✅ Job submitted successfully:', data);
      dispatch('submitted', data);
    } catch (err) {
      console.error('❌ Submission error:', err);
      error = String(err);
    } finally {
      uploading = false;
    }
  }
</script>

<form on:submit|preventDefault={(e) => submit(e).catch(() => {})} class="form-container">
  <div class="form-section">
    <div class="label-text">Input Type</div>
    <div class="radio-group">
      <label class="radio-label">
        <input type="radio" bind:group={inputType} value="gene"> Gene Sequences (FASTA)
      </label>
      <label class="radio-label">
        <input type="radio" bind:group={inputType} value="probe"> Probe Sequences (FASTA)
      </label>
    </div>
  </div>
  {#if inputType === 'gene'}
    <div class="info-notice">
      <ul style="margin:0; padding-left:18px; list-style:disc;">
        {#if mode === 'host'}
          <li>For within-organism probe design, paste the <strong>transcript</strong> FASTA sequence (header should include a recognizable transcript ID or gene symbol — e.g. Ensembl <code>ENST…</code> / <code>ENSMUST…</code> / <code>ENSDART…</code> / <code>FBtr…</code>, NCBI <code>NM_…</code>, or a gene name like <code>EGFR</code>) and select the matching organism.</li>
        {:else}
          <li>For microbe probe design, paste the <strong>microbe gene</strong> FASTA sequence.</li>
        {/if}
        <li>The input should be a <strong>single</strong> FASTA sequence.</li>
      </ul>
    </div>
  {/if}
  <textarea
    bind:value={pastedText}
    placeholder={placeholderText}
    class="textarea-input"
  ></textarea>
    <div class="config-box">
      <h3 class="heading-3" style="margin-bottom: 16px;">Configuration</h3>
  
      <div class="form-grid">
        <div>
          <label for="species" class="label-text">{mode === 'host' ? 'Organism' : 'Host Organism'}</label>
          <select id="species" bind:value={species} on:change={() => { selectedMicrobiomes = []; alignMicrobiome = false; }} class="select-input">
            {#each visibleHosts as h}
              <option value={h.id}>{h.display_name}</option>
            {/each}
          </select>

          {#if mode !== 'host'}
          <div style="margin-top: 12px;">
            <div class="label-text">Select Target Transcriptome</div>
            <div style="border: 1px solid #d1d5db; border-radius: 6px; padding: 12px; margin-top: 4px; display: flex; flex-direction: column; gap: 6px;">

              {#if currentHost?.has_genome}
              <label class="radio-label">
                <input type="checkbox" bind:checked={alignHost}> {hostLabel}
                {#if currentHost?.reference_url}
                  <a href={currentHost.reference_url} target="_blank" rel="noopener" style="margin-left: 4px; font-size: 12px; color: #3b82f6;">(source)</a>
                {/if}
              </label>
              {/if}

              {#if hostMicrobiomes.length > 0}
                <label class="radio-label">
                  <input type="checkbox" bind:checked={alignMicrobiome} on:change={(e) => { if (!e.target.checked) selectedMicrobiomes = []; }}> Additional Microbiome
                </label>
                <div style="margin-left: 24px; display: flex; flex-direction: column; gap: 4px; opacity: {alignMicrobiome ? 1 : 0.5};">
                  {#each hostMicrobiomes as m}
                    <label class="radio-label">
                      <input type="checkbox" bind:group={selectedMicrobiomes} value={m.id} disabled={!alignMicrobiome}> {m.display_name}
                      {#if m.source_url}
                        <a href={m.source_url} target="_blank" rel="noopener" style="margin-left: 4px; font-size: 12px; color: #3b82f6;">(source)</a>
                      {/if}
                    </label>
                  {/each}
                </div>
              {/if}
              {#if !alignHost && !alignMicrobiome}
                <div style="color: #dc2626; font-size: 13px; margin-top: 8px;">
                  ⚠️ Warning: At least one category must be selected.
                </div>
              {/if}
            </div>
          </div>
          {#if showTargetGenome}
          <div style="margin-top: 12px;">
            <div class="label-text">Target Genome <span style="font-weight: 400; color: #6b7280;">(source of the input gene)</span></div>
            <div style="border: 1px solid #d1d5db; border-radius: 6px; padding: 12px; margin-top: 4px; display: flex; flex-direction: column; gap: 6px;">
              <label class="radio-label">
                <input type="radio" bind:group={targetMode} value="infer"> Infer from exact probe matches (default)
              </label>
              <label class="radio-label">
                <input type="radio" bind:group={targetMode} value="genome"> Choose from the {multiCatalogue ? 'selected catalogues' : 'catalogue'}
              </label>
              {#if targetMode === 'genome'}
                <div style="margin-left: 24px;">
                  <input
                    type="text"
                    list="target-genome-list"
                    bind:value={targetGenomeText}
                    placeholder={catalogueGenomes.length ? 'Search by species or genome ID' : 'Loading genome list…'}
                    class="number-input"
                    style="width: 100%;"
                  />
                  <datalist id="target-genome-list">
                    {#each catalogueGenomes as g (g.id)}
                      <option value={multiCatalogue ? `${g.id} ${g.species || 'species not named'} · ${g.catalogue}` : `${g.id} ${g.species}`}></option>
                    {/each}
                  </datalist>
                  {#if targetGenomeMatch}
                    <div style="margin-top: 4px; font-size: 12px; color: #6b7280;">{targetGenomeMatch.id}: {targetGenomeMatch.species || 'species not named'} · {targetGenomeMatch.catalogue}</div>
                  {/if}
                </div>
              {/if}
              <label class="radio-label">
                <input type="radio" bind:group={targetMode} value="none"> {multiCatalogue ? 'Not in the selected catalogues' : 'Not in this catalogue'}
              </label>
              <div style="font-size: 12px; line-height: 1.5; color: #6b7280;">
                {#if targetMode === 'infer'}
                  The genome with the most exact probe matches is treated as the source, and its hits are not counted as off-target.
                  If your organism is not in the {multiCatalogue ? 'selected catalogues' : 'catalogue'}, a close relative can be picked instead; the results page shows which genome was used.
                {:else if targetMode === 'genome'}
                  All contigs of this genome count as the source; hits to every other genome{multiCatalogue ? ', in any selected catalogue,' : ''} count as off-target.
                {:else}
                  No genome counts as the source; every hit in the {multiCatalogue ? 'selected catalogues' : 'catalogue'} counts as off-target.
                {/if}
              </div>
            </div>
          </div>
          {/if}
          {#if showSampleStrains}
          <div style="margin-top: 12px;">
            <div class="label-text">Strains in My Sample <span style="font-weight: 400; color: #6b7280;">(optional)</span></div>
            <div style="border: 1px solid #d1d5db; border-radius: 6px; padding: 12px; margin-top: 4px; display: flex; flex-direction: column; gap: 6px;">
              <label class="radio-label">
                <input type="checkbox" bind:checked={useSampleStrains}> List the strains in my sample (defined community)
              </label>
              <div style="font-size: 12px; line-height: 1.5; color: #6b7280;">
                {#if !useSampleStrains}
                  Default: probes must be specific against every genome in the {multiCatalogue ? 'selected catalogues' : 'catalogue'}.
                {:else}
                  The job still screens the whole {multiCatalogue ? 'set of catalogues' : 'catalogue'}. Probes rejected only because of genomes
                  <em>not</em> in your list are re-checked and can be rescued; host hits always count. Every probe is then checked
                  against your listed genomes at a smaller, stricter k. Valid only if the list is complete.
                {/if}
              </div>
              {#if useSampleStrains}
                <StrainPicker
                  microbiomes={selectedMicrobiomes}
                  genomes={catalogueGenomes}
                  {multiCatalogue}
                  bind:entries={sampleStrains}
                  bind:pendingCount={strainsPending}
                  bind:checking={strainsChecking}
                />
              {/if}
            </div>
          </div>
          {/if}
          {/if}
        </div>
        
        <div style="grid-column: 1 / -1;">
          <div class="label-text" style="color:#111827;">Probe Design</div>
          <div style="padding: 16px; border: 1px solid #e5e7eb; border-radius: 8px; background: white; display: grid; grid-template-columns: repeat({inputType === 'gene' ? 3 : 2}, 1fr); gap: 16px; margin-top: 4px;">
            {#if inputType === 'gene'}
              <div>
                <label for="probe_length" class="radio-label" style="display:block; margin-bottom:4px;">Probe Length (bp)</label>
                <input id="probe_length" type="number" bind:value={probe_length} placeholder="Range: 20-50 bp (default: 36)" min="20" max="50" class="number-input" />
              </div>
            {/if}
            <div>
              <label for="max_mismatches" class="radio-label" style="display:block; margin-bottom:4px;">Max Mismatches</label>
              <input id="max_mismatches" type="number" min="0" step="1" bind:value={max_mismatches} placeholder="Default: 2" class="number-input" />
            </div>
            <div>
              <label for="max_bulges" class="radio-label" style="display:block; margin-bottom:4px;">Max Bulges</label>
              <input id="max_bulges" type="number" min="0" max="2" step="1" bind:value={max_bulges} placeholder="Default: 0 (0–2 allowed)" class="number-input" />
            </div>
          </div>
        </div>
        <div style="grid-column: 1 / -1;">
          <div class="label-text" style="color:#111827;">Thermodynamic Constraints</div>
          <div style="padding: 16px; border: 1px solid #e5e7eb; border-radius: 8px; background: white; display: grid; grid-template-columns: repeat(2, 1fr); gap: 16px; margin-top: 4px;">
            <div>
              <label for="gc_range" class="radio-label" style="display:block; margin-bottom:4px;">GC Range (%)</label>
              <input id="gc_range" type="text" bind:value={gcRange} placeholder={gcPlaceholder} class="number-input" />
            </div>
            <div>
              <label for="tm_range" class="radio-label" style="display:block; margin-bottom:4px;">Tm Range (°C)</label>
              <input id="tm_range" type="text" bind:value={tmRange} placeholder={tmPlaceholder} class="number-input" />
              <label class="radio-label" style="display:block; margin-top:6px;">
                <input type="checkbox" bind:checked={rnaDnaTm}> RNA–DNA hybrid Tm (default: DNA–DNA)
              </label>
            </div>
          </div>
        </div>
        {#if kmerRows.length > 0}
        <details style="grid-column: 1 / -1;">
          <summary style="cursor: pointer; font-size: 14px; color: #111827;">
            <span class="label-text" style="color:#111827; display: inline; margin: 0;">K-mer Screen (advanced)</span>
            <span style="font-size: 12px; margin-left: 8px; color: {kmerAnyLow ? '#b45309' : '#6b7280'};">
              {kmerAnyLow ? '⚠️ ' : ''}{kmerSummary}
            </span>
          </summary>
          <div style="padding: 16px; border: 1px solid #e5e7eb; border-radius: 8px; background: white; margin-top: 4px; display: flex; flex-direction: column; gap: 16px;">
            <div style="display: grid; grid-template-columns: repeat(auto-fill, minmax(240px, 1fr)); gap: 16px;">
            {#each kmerRows as row (row.id)}
              <div>
                <label for={`kmer_${row.id}`} class="radio-label" style="display:block; margin-bottom:4px;">{row.name}</label>
                <input
                  id={`kmer_${row.id}`}
                  type="number" min={MIN_K} max={Lmin} step="1"
                  class="number-input"
                  value={row.k}
                  on:change={(e) => {
                    const v = e.currentTarget.value;
                    if (v === '') { resetKmer(row.id); e.currentTarget.value = String(row.def.k); }
                    else if (Number(v) === row.def.k) resetKmer(row.id);  // typing the default = reset
                    else setKmerOverride(row.id, v);
                  }}
                />
                <div style="margin-top: 4px; font-size: 12px; line-height: 1.5; color: {row.low ? '#b45309' : '#6b7280'};">
                  <div>{row.overridden ? 'custom' : row.def.note}</div>
                  <div>{row.rateText}</div>
                  {#if row.overridden}
                    <button type="button" on:click={() => resetKmer(row.id)} style="border: none; background: none; padding: 0; color: #3b82f6; cursor: pointer; font-size: 12px;">reset to default (k={row.def.k})</button>
                  {/if}
                </div>
              </div>
            {/each}
            </div>
            <div style="font-size: 12px; color: #6b7280;">
              Each box is pre-filled with the smallest k at which a random
              {Lmin === Lmax ? `${Lmax}-nt` : `${Lmin}–${Lmax}-nt`} probe passes the screen at least 90% of the time.
            </div>
          </div>
        </details>
        {/if}
      </div>
    </div>

  <div class="form-actions">
    <Button 
      type="submit" 
      variant="gradient" 
      size="md"
      disabled={uploading}
      fullWidth={false}
    >
      {uploading ? '⏳ Processing...' : 'Submit'}
    </Button>

    {#if error}
      <div class="error-box">
        <strong>❌ Error:</strong> {error}
      </div>
    {/if}
    
    {#if uploading}
      <div class="loading-box">
        ⏳ Submitting job to pipeline...
      </div>
    {/if}
  </div>
</form>

<style>
  .info-notice {
    width: calc(100% - 20px);
    background: #f0f7ff;
    border-left: 4px solid #3b82f6;
    border-radius: 6px;
    padding: 12px 16px;
    font-size: 13px;
    color: #1e3a5f;
    line-height: 1.6;
    box-sizing: border-box;
  }

  input[type="number"] {
    appearance: textfield;
  }
  
  input[type="number"]::-webkit-inner-spin-button,
  input[type="number"]::-webkit-outer-spin-button {
    -webkit-appearance: none;
    margin: 0;
  }
</style>