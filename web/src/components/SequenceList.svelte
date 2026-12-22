<script lang="ts">
  import { formatCount } from '../lib/format';
  import type { Parsed } from '../lib/types';
  import Banner from './Banner.svelte';

  let {
    parsed,
    task,
    pairA = $bindable(0),
    pairB = $bindable(1),
  }: {
    parsed: Parsed;
    task: 'pairwise' | 'msa';
    pairA?: number;
    pairB?: number;
  } = $props();

  const LIMIT = 200;
  let showWarnings = $state(false);
  let total = $derived(parsed.records.reduce((n, r) => n + r.length, 0));
  let files = $derived(new Set(parsed.records.map((r) => r.source_file)).size);
</script>

<section class="seqs" data-testid="sequence-list">
  <div class="head">
    <h2>Sequences</h2>
    <span class="pill">{parsed.records.length} records · {formatCount(total)} residues · {files} file{files === 1 ? '' : 's'}</span>
    <span class="pill accent">{parsed.alphabet.toUpperCase()}</span>
  </div>

  <div class="table-wrap">
    <table>
      <thead>
        <tr>
          {#if task === 'pairwise'}<th title="Sequence A (rows of the DP matrix)">A</th><th title="Sequence B (columns)">B</th>{/if}
          <th>Name</th>
          <th class="num">Length</th>
          <th>Type</th>
          <th>File</th>
        </tr>
      </thead>
      <tbody>
        {#each parsed.records.slice(0, LIMIT) as r, i}
          <tr class={[(task === 'pairwise' && (i === pairA || i === pairB)) && 'sel']}>
            {#if task === 'pairwise'}
              <td><input type="radio" name="pair-a" aria-label="Use {r.id} as sequence A" checked={i === pairA} onchange={() => (pairA = i)} /></td>
              <td><input type="radio" name="pair-b" aria-label="Use {r.id} as sequence B" checked={i === pairB} onchange={() => (pairB = i)} /></td>
            {/if}
            <td class="name" title={r.original_header}>
              <span class="mono">{r.id}</span>
              {#if r.description}<span class="muted desc">{r.description}</span>{/if}
            </td>
            <td class="num mono">{formatCount(r.length)}</td>
            <td><span class="pill">{r.alphabet}</span></td>
            <td class="muted file">{r.source_file}</td>
          </tr>
        {/each}
      </tbody>
    </table>
    {#if parsed.records.length > LIMIT}
      <p class="muted small more">… and {parsed.records.length - LIMIT} more</p>
    {/if}
  </div>

  {#if task === 'pairwise' && pairA === pairB}
    <Banner kind="warn">Pick two different sequences for A and B.</Banner>
  {/if}

  {#if parsed.warnings.length}
    <div class="warnings" data-testid="input-warnings">
      <Banner kind="warn" title="{parsed.warnings.length} input change{parsed.warnings.length === 1 ? '' : 's'} (recorded in the bundle's manifest)">
        <ul>
          {#each parsed.warnings.slice(0, showWarnings ? undefined : 3) as w}
            <li><code>{w.code}</code> {w.message}</li>
          {/each}
        </ul>
        {#if parsed.warnings.length > 3}
          <button class="ghost small" onclick={() => (showWarnings = !showWarnings)}>
            {showWarnings ? 'Show fewer' : `Show all ${parsed.warnings.length}`}
          </button>
        {/if}
      </Banner>
    </div>
  {/if}
</section>

<style>
  .seqs {
    display: flex;
    flex-direction: column;
    gap: 0.6rem;
  }
  .head {
    display: flex;
    align-items: center;
    gap: 0.5rem;
    flex-wrap: wrap;
  }
  .table-wrap {
    max-height: 240px;
    overflow: auto;
    border: 1px solid var(--border);
    border-radius: var(--radius-sm);
  }
  table {
    width: 100%;
    border-collapse: collapse;
    font-size: 0.84rem;
  }
  th {
    position: sticky;
    top: 0;
    background: var(--surface-2);
    text-align: left;
    font-weight: 600;
    color: var(--text-2);
    padding: 0.3rem 0.5rem;
    border-bottom: 1px solid var(--border);
  }
  td {
    padding: 0.25rem 0.5rem;
    border-bottom: 1px solid var(--border);
    vertical-align: middle;
  }
  tr:last-child td {
    border-bottom: 0;
  }
  tr.sel td {
    background: var(--accent-soft);
  }
  .num {
    text-align: right;
  }
  .name {
    max-width: 16rem;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }
  .desc {
    margin-left: 0.4em;
  }
  .file {
    max-width: 8rem;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }
  .more {
    margin: 0.3rem 0.5rem;
  }
  ul {
    margin: 0.3rem 0 0;
    padding-left: 1.1rem;
  }
  li {
    margin: 0.1rem 0;
  }
  .warnings button {
    margin-top: 0.3rem;
    color: inherit;
    padding: 0.1em 0.4em;
  }
</style>
