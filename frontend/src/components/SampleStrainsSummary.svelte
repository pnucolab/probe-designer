<script>
  // Strains the user listed on the form (sample_check.json): one line, plus a
  // warning for names that matched no genome and were therefore not screened.
  export let check;   // parsed sample_check.json

  $: done = check && check.status === 'done';
  $: unresolved = done ? (check.unresolved || []) : [];
</script>

{#if check}
  <h4 class="title">Listed Strains</h4>
  {#if check.status === 'failed'}
    <div class="banner" role="alert">
      <div class="banner-title">⚠️ The listed strains could not be checked</div>
      <div>{check.error} The safe probes come from the standard screen, without your list.</div>
    </div>
  {:else if done}
    {#if unresolved.length}
      <div class="banner" role="alert">
        <div class="banner-title">
          ⚠️ {unresolved.length} listed name{unresolved.length === 1 ? ' was' : 's were'} NOT screened
        </div>
        <div>
          {#each unresolved as u, i (u.input)}{i ? ', ' : ''}<strong>“{u.input}”</strong>{/each}:
          no matching genome, so probes were not tested against {unresolved.length === 1 ? 'it' : 'them'}.
          If {unresolved.length === 1 ? 'it is' : 'any is'} in your sample, submit the job again with the matching genome.
        </div>
      </div>
    {/if}
    <div class="line">
      {check.listed.length} strain{check.listed.length === 1 ? '' : 's'} listed. Off-target hits are counted only in {check.listed.length === 1 ? 'this strain' : 'these strains'}{check.host ? ' and the host' : ''}.
    </div>
  {/if}
{/if}

<style>
  .title { margin: 16px 0 8px 0; font-weight: 600; font-size: 14px; }
  .line { padding: 8px 12px; background: white; border: 1px solid #d1d5db; border-radius: 6px; font-size: 13px; color: #111; }
  .banner { margin-bottom: 8px; padding: 10px 12px; border: 2px solid #dc2626; border-radius: 6px; background: #fef2f2; color: #7f1d1d; font-size: 13px; line-height: 1.6; }
  .banner-title { font-size: 14px; font-weight: 700; margin-bottom: 2px; }
</style>
