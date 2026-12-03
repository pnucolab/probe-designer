<script>
  // Strains present in the user's sample, chosen on the form. Every entry is
  // matched to a genome of the selected catalogues (POST /api/strains/resolve,
  // same rules as the pipeline: core/strain_names.py). A name that matches no
  // genome, or several, must be confirmed: pick a suggestion, continue
  // without it ("not in the catalogues"), or remove it. `pendingCount` > 0
  // means the form must not be submitted yet.
  export let microbiomes = [];   // selected catalogue ids
  export let genomes = [];       // [{id, species, catalogue}] of those catalogues
  export let multiCatalogue = false;
  export let entries = [];       // bound: what is sent (genome ids or names)
  export let pendingCount = 0;   // bound: entries still to confirm
  export let checking = false;   // bound: entries not yet matched

  let resolution = {};
  let acknowledged = new Set();
  let aliasOf = {};
  let entryText = '';
  let pasteText = '';
  let showPaste = false;
  let resolvedFor = '';

  $: genomesById = new Map(genomes.map(g => [g.id, g]));
  // Matching depends on the catalogues: start over when they change.
  $: catKey = microbiomes.join(',');
  $: if (catKey !== resolvedFor) { resolvedFor = catKey; resolution = {}; }

  async function resolveEntries(list, key) {
    const todo = list.filter(e => !(e in resolution));
    if (!todo.length || !key) return;
    try {
      const res = await fetch('/api/strains/resolve', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ microbiomes: key.split(','), strains: todo }),
      });
      if (res.ok && key === resolvedFor) {
        const data = await res.json();
        const next = { ...resolution };
        for (const r of data.entries || []) next[r.input] = r;
        resolution = next;
      }
    } catch (e) {
      console.warn('resolve strains:', e);
    }
  }
  $: resolveEntries(entries, resolvedFor);

  $: pending = entries.filter(e => resolution[e] && resolution[e].status !== 'matched' && !acknowledged.has(e));
  $: pendingCount = pending.length;
  $: checking = entries.some(e => !(e in resolution));

  function entryValue(text) {
    const t = text.trim();
    const first = t.split(/\s+/)[0] || '';
    return genomesById.has(first) ? first : t;
  }
  function addEntries(values) {
    const next = [...entries];
    for (const v of values) {
      const x = v.trim();
      if (x && !next.includes(x)) next.push(x);
    }
    entries = next;
  }
  function addEntry() {
    if (!entryText.trim()) return;
    addEntries([entryValue(entryText)]);
    entryText = '';
  }
  function addPasted() {
    addEntries(pasteText.split(/[\n,;\t]+/).map(entryValue));
    pasteText = '';
    showPaste = false;
  }
  function removeEntry(x) {
    entries = entries.filter(e => e !== x);
    if (acknowledged.has(x)) { const s = new Set(acknowledged); s.delete(x); acknowledged = s; }
  }
  function useOption(entry, genomeId) {
    aliasOf = { ...aliasOf, [genomeId]: entry };
    entries = entries.includes(genomeId)
      ? entries.filter(e => e !== entry)
      : entries.map(e => (e === entry ? genomeId : e));
  }
  function acknowledge(entry) { acknowledged = new Set([...acknowledged, entry]); }
  function unacknowledge(entry) { const s = new Set(acknowledged); s.delete(entry); acknowledged = s; }
</script>

<div class="row">
  <input
    type="text"
    list="sample-strain-genomes"
    placeholder={genomes.length ? 'Genome ID or species name' : 'Loading genome list…'}
    bind:value={entryText}
    on:keydown={(e) => { if (e.key === 'Enter') { e.preventDefault(); addEntry(); } }}
    class="number-input"
  />
  <datalist id="sample-strain-genomes">
    {#each genomes as g (g.id)}
      <option value={multiCatalogue ? `${g.id} ${g.species || 'species not named'} · ${g.catalogue}` : `${g.id} ${g.species}`}></option>
    {/each}
  </datalist>
  <button type="button" class="btn" on:click={addEntry} disabled={!entryText.trim()}>Add</button>
  <button type="button" class="btn ghost" on:click={() => (showPaste = !showPaste)}>
    {showPaste ? 'Close list' : 'Paste a list'}
  </button>
</div>
{#if showPaste}
  <div class="paste">
    <textarea rows="5" bind:value={pasteText} placeholder="One genome ID or species name per line"></textarea>
    <button type="button" class="btn" on:click={addPasted} disabled={!pasteText.trim()}>Add all</button>
  </div>
{/if}

{#each pending as e (e)}
  {@const r = resolution[e]}
  <div class="confirm">
    <div class="confirm-head">
      <strong>“{e}”</strong>
      {#if r.status === 'ambiguous'}
        matches {r.n_options} genomes. Choose the one in your sample:
      {:else if r.options && r.options.length}
        is not a genome ID or species name in the selected {multiCatalogue ? 'catalogues' : 'catalogue'}. Closest catalogue names:
      {:else}
        is not a genome ID or species name in the selected {multiCatalogue ? 'catalogues' : 'catalogue'}, and no similar name was found.
      {/if}
    </div>
    {#if r.options && r.options.length}
      <ul class="options">
        {#each r.options as o (o.genome)}
          <li>
            <button type="button" class="btn small" on:click={() => useOption(e, o.genome)}>Use this</button>
            <span class="mono">{o.genome}</span> {o.species}{multiCatalogue && o.catalogue ? ` · ${o.catalogue}` : ''}
            <span class="why">{o.why}</span>
          </li>
        {/each}
      </ul>
      {#if r.n_options > r.options.length}
        <div class="muted">Showing {r.options.length} of {r.n_options}. Type a genome ID or a more specific name to see others.</div>
      {/if}
    {/if}
    <div class="confirm-actions">
      <button type="button" class="btn small" on:click={() => acknowledge(e)}>Not in the catalogues: continue without it</button>
      <button type="button" class="btn small ghost" on:click={() => removeEntry(e)}>Remove</button>
    </div>
  </div>
{/each}

{#if entries.length}
  <div class="chips">
    {#each entries.filter(x => !pending.includes(x)) as e (e)}
      {@const r = resolution[e]}
      {#if !r}
        <span class="chip checking">{e} · checking…</span>
      {:else if r.status === 'matched'}
        <span class="chip" title={`Matched by ${r.matched_by}`}>
          {r.genome}{r.species ? ` · ${r.species}` : ''}{multiCatalogue && r.catalogue ? ` · ${r.catalogue}` : ''}{aliasOf[e] ? ` (for “${aliasOf[e]}”)` : ''}{r.genome !== e && !aliasOf[e] ? ` (for “${e}”)` : ''}
          <button type="button" aria-label={`Remove ${e}`} on:click={() => removeEntry(e)}>×</button>
        </span>
      {:else}
        <span class="chip unscreened" title="Not matched to any genome: probes will not be tested against it">
          {e} · not screened
          <button type="button" class="undo" on:click={() => unacknowledge(e)}>change</button>
          <button type="button" aria-label={`Remove ${e}`} on:click={() => removeEntry(e)}>×</button>
        </span>
      {/if}
    {/each}
    <button type="button" class="link" on:click={() => { entries = []; acknowledged = new Set(); }}>Clear all</button>
  </div>
{/if}
{#if pending.length}
  <div class="attention">Confirm or remove the {pending.length} name{pending.length === 1 ? '' : 's'} above before submitting.</div>
{/if}

<style>
  .row { display: flex; gap: 8px; align-items: center; flex-wrap: wrap; margin: 6px 0; }
  .row input { flex: 1 1 260px; min-width: 0; }
  .paste { display: flex; gap: 8px; align-items: flex-start; flex-wrap: wrap; margin: 4px 0 8px; }
  .paste textarea { flex: 1 1 260px; min-width: 0; padding: 7px 10px; border: 1px solid #d1d5db; border-radius: 6px; font-size: 13px; font-family: monospace; }
  .btn { padding: 6px 12px; border: 1px solid #d1d5db; border-radius: 6px; background: #fff; color: #374151; font-size: 13px; cursor: pointer; }
  .btn:disabled { opacity: 0.5; cursor: not-allowed; }
  .btn.ghost { background: transparent; }
  .btn.small { padding: 3px 9px; font-size: 12px; }
  .link { border: none; background: none; color: #2563eb; cursor: pointer; font-size: 13px; padding: 4px 0; }
  .chips { display: flex; flex-wrap: wrap; gap: 6px; align-items: center; margin: 6px 0; }
  .chip { display: inline-flex; align-items: center; gap: 4px; padding: 3px 4px 3px 9px; background: #eff6ff; border: 1px solid #bfdbfe; border-radius: 12px; font-size: 12px; color: #111; }
  .chip button { border: none; background: none; cursor: pointer; color: #6b7280; font-size: 14px; line-height: 1; padding: 0 4px; }
  .chip.checking { background: #f3f4f6; border-color: #e5e7eb; color: #6b7280; padding-right: 9px; }
  .chip.unscreened { background: #fef2f2; border-color: #fecaca; color: #991b1b; }
  .chip .undo { font-size: 11px; color: #2563eb; text-decoration: underline; }
  .confirm { margin: 8px 0; padding: 10px 12px; border: 1px solid #f59e0b; border-left-width: 4px; border-radius: 6px; background: #fffbeb; font-size: 13px; color: #111; }
  .confirm-head { margin-bottom: 6px; line-height: 1.5; }
  .options { list-style: none; margin: 0 0 6px 0; padding: 0; }
  .options li { display: flex; flex-wrap: wrap; align-items: center; gap: 6px; padding: 3px 0; }
  .why { color: #92400e; font-size: 12px; font-style: italic; }
  .confirm-actions { display: flex; gap: 8px; flex-wrap: wrap; margin-top: 6px; }
  .mono { font-family: monospace; }
  .muted { color: #6b7280; font-size: 12px; }
  .attention { color: #b45309; font-size: 13px; font-weight: 600; margin-top: 4px; }
</style>
