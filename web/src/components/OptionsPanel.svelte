<script lang="ts">
  import { formatBytes, parseSeed } from '../lib/format';
  import type { LibraryInfo, MatrixChoice, MsaOptionsUI, PairOptionsUI } from '../lib/types';
  import Banner from './Banner.svelte';

  let {
    task = $bindable(),
    canPairwise,
    canMsa,
    alphabet,
    pair = $bindable(),
    msa = $bindable(),
    library,
    refGaps,
    disabled = false,
  }: {
    task: 'pairwise' | 'msa';
    canPairwise: boolean;
    canMsa: boolean;
    alphabet: 'dna' | 'rna' | 'protein';
    pair: PairOptionsUI;
    msa: MsaOptionsUI;
    library: LibraryInfo | null;
    refGaps: { open: number; extend: number } | null;
    disabled?: boolean;
  } = $props();

  const PROTEIN = ['BLOSUM62', 'BLOSUM45', 'BLOSUM50', 'BLOSUM80', 'BLOSUM90', 'PAM30', 'PAM70', 'PAM250'];
  const NUCLEOTIDE = ['EDNAFULL'];
  let matrices = $derived(alphabet === 'protein' ? [...PROTEIN, ...NUCLEOTIDE] : [...NUCLEOTIDE, ...PROTEIN]);
  let defaultMatrix = $derived(alphabet === 'protein' ? 'BLOSUM62' : 'EDNAFULL');

  const quarter = (x: number) => Number.isFinite(x) && Math.abs(x * 4 - Math.round(x * 4)) < 1e-9;
  const gapOk = (x: number) => quarter(x) && x <= 0;

  function matrixValue(m: MatrixChoice | null): string {
    if (m === null) return '';
    return typeof m === 'string' ? m : '__custom__';
  }

  async function loadMatrix(e: Event, target: 'pair' | 'msa') {
    const f = (e.currentTarget as HTMLInputElement).files?.[0];
    if (!f) return;
    const m = { name: f.name, text: await f.text() };
    if (target === 'pair') pair.matrix = m;
    else msa.matrix = m;
  }

  function setMatrix(v: string, target: 'pair' | 'msa') {
    const m = v === '' ? null : v;
    if (v === '__custom__') return;
    if (target === 'pair') pair.matrix = m;
    else msa.matrix = m;
  }
</script>

<section class="opts" data-testid="options">
  <h2>Options</h2>

  <div class="seg" role="radiogroup" aria-label="Task">
    <button class={[(task === 'pairwise') && 'on']}
      role="radio"
      aria-checked={task === 'pairwise'}
      disabled={disabled || !canPairwise}
      onclick={() => (task = 'pairwise')}
      data-testid="task-pairwise">Pairwise</button
    >
    <button class={[(task === 'msa') && 'on']}
      role="radio"
      aria-checked={task === 'msa'}
      disabled={disabled || !canMsa}
      onclick={() => (task = 'msa')}
      data-testid="task-msa">MSA</button
    >
  </div>

  <fieldset {disabled}>
    {#if task === 'pairwise'}
      <div class="grid">
        <label for="opt-mode">Mode</label>
        <select id="opt-mode" bind:value={pair.mode} data-testid="opt-mode">
          <option value="global">Global (Needleman–Wunsch)</option>
          <option value="local">Local (Smith–Waterman)</option>
          <option value="semiglobal">Semi-global (free end gaps)</option>
          <option value="lcs">LCS (longest common subsequence)</option>
        </select>

        {#if pair.mode !== 'lcs'}
          <label for="opt-matrix">Matrix</label>
          <div class="row">
            <select id="opt-matrix" value={matrixValue(pair.matrix)} onchange={(e) => setMatrix(e.currentTarget.value, 'pair')}>
              <option value="">Default ({defaultMatrix})</option>
              {#each matrices as m}<option value={m}>{m}</option>{/each}
              {#if pair.matrix && typeof pair.matrix !== 'string'}<option value="__custom__">{pair.matrix.name} (file)</option>{/if}
            </select>
          </div>

          <label for="opt-open">Gap open</label>
          <div class="row">
            <input class={[(!gapOk(pair.gapOpen)) && 'bad']} id="opt-open" type="number" step="0.25" max="0" bind:value={pair.gapOpen} data-testid="opt-gap-open" />
            <label for="opt-extend" class="inline">extend</label>
            <input class={[(!gapOk(pair.gapExtend)) && 'bad']} id="opt-extend" type="number" step="0.25" max="0" bind:value={pair.gapExtend} data-testid="opt-gap-extend" />
          </div>
        {/if}
      </div>
      {#if !gapOk(pair.gapOpen) || !gapOk(pair.gapExtend)}
        <p class="hint bad-text">Gap penalties must be ≤ 0 and multiples of 0.25.</p>
      {:else}
        <p class="hint muted">The first residue of a gap costs <em>open</em>, each further one <em>extend</em>.</p>
      {/if}
    {:else}
      <div class="grid">
        <label for="opt-mmatrix">Matrix</label>
        <select id="opt-mmatrix" value={matrixValue(msa.matrix)} onchange={(e) => setMatrix(e.currentTarget.value, 'msa')}>
          <option value="">Default ({defaultMatrix})</option>
          {#each matrices as m}<option value={m}>{m}</option>{/each}
          {#if msa.matrix && typeof msa.matrix !== 'string'}<option value="__custom__">{msa.matrix.name} (file)</option>{/if}
        </select>

        <span class="lbl">Gaps</span>
        <div class="stack">
          <label class="check"><input type="checkbox" bind:checked={msa.gapsAuto} data-testid="opt-gaps-auto" /> Choose by grid search</label>
          {#if !msa.gapsAuto}
            <div class="row">
              <input class={[(!gapOk(msa.gapOpen)) && 'bad']} aria-label="Gap open" type="number" step="0.25" max="0" bind:value={msa.gapOpen} />
              <span class="muted small">extend</span>
              <input class={[(!gapOk(msa.gapExtend)) && 'bad']} aria-label="Gap extend" type="number" step="0.25" max="0" bind:value={msa.gapExtend} />
            </div>
          {:else}
            <span class="muted small">
              Every candidate is scored under the reference gaps
              {#if refGaps && msa.refAuto}<span class="mono">{refGaps.open} / {refGaps.extend}</span>{:else if !msa.refAuto}<span class="mono">{msa.refOpen} / {msa.refExtend}</span>{:else}(set below){/if}.
            </span>
          {/if}
        </div>

        <span class="lbl">Builders</span>
        <div class="stack">
          <label class="check"><input type="checkbox" bind:checked={msa.builders.progressive} /> Progressive</label>
          <label class="check"><input type="checkbox" bind:checked={msa.builders.fft} /> FFT-banded</label>
          <label class="check"><input type="checkbox" bind:checked={msa.builders.library} data-testid="opt-library" /> Library (consistency)</label>
        </div>
      </div>
      {#if library && !library.recommended}
        <Banner kind="warn" testid="library-warning" title="Library builder off by default">
          It may need up to <strong>≈{formatBytes(library.estimate)}</strong> for these sequences (the
          measured typical peak with a 2× safety margin), above the {formatBytes(library.maxBytes)} limit this
          page keeps to. Tick <em>Library</em> above to run it anyway.
        </Banner>
      {/if}
      {#if !msa.builders.progressive && !msa.builders.fft && !msa.builders.library}
        <p class="hint bad-text">Pick at least one builder.</p>
      {/if}
    {/if}

    <details class="advanced" data-testid="advanced">
      <summary>Advanced</summary>
      <div class="grid">
        {#if task === 'pairwise'}
          <label for="opt-tile">Tile size</label>
          <input id="opt-tile" type="number" min="1" step="1" bind:value={pair.tile} data-testid="opt-tile" />
          <label for="opt-anchor">Anchoring</label>
          <select id="opt-anchor" bind:value={pair.anchoring}>
            <option value="auto">Auto (very large inputs)</option>
            <option value="off">Off</option>
            <option value="force">Force</option>
          </select>
          {#if pair.mode === 'local'}
            <label for="opt-hits">Local hits</label>
            <input id="opt-hits" type="number" min="1" step="1" bind:value={pair.hits} />
          {/if}
          <label for="opt-kernel">Kernel</label>
          <select id="opt-kernel" bind:value={pair.kernel} data-testid="opt-kernel">
            <option value="auto">Auto (SIMD)</option>
            <option value="scalar">Scalar</option>
          </select>
          <label for="opt-pmatfile">Matrix file</label>
          <input id="opt-pmatfile" type="file" onchange={(e) => loadMatrix(e, 'pair')} />
        {:else}
          <label for="opt-tree">Guide tree</label>
          <select id="opt-tree" bind:value={msa.tree}>
            <option value="upgma">UPGMA</option>
            <option value="nj">Neighbour joining</option>
          </select>
          <span class="lbl">Reference gaps</span>
          <div class="stack">
            <label class="check"><input type="checkbox" bind:checked={msa.refAuto} /> Matrix default {#if refGaps}<span class="mono">({refGaps.open} / {refGaps.extend})</span>{:else}<span class="muted">(none for this matrix)</span>{/if}</label>
            {#if !msa.refAuto}
              <div class="row">
                <input aria-label="Reference gap open" type="number" step="0.25" max="0" bind:value={msa.refOpen} />
                <span class="muted small">extend</span>
                <input aria-label="Reference gap extend" type="number" step="0.25" max="0" bind:value={msa.refExtend} />
              </div>
            {/if}
          </div>
          <label for="opt-rounds">Refinement</label>
          <div class="row">
            <input id="opt-rounds" type="number" min="0" step="1" bind:value={msa.refineRounds} aria-label="Refinement rounds" />
            <span class="muted small">rounds ×</span>
            <input type="number" min="0" step="1" bind:value={msa.refineIters} aria-label="Iterations per round" />
            <span class="muted small">iterations</span>
          </div>
          <label for="opt-seed">Seed</label>
          <input
            id="opt-seed"
            type="text"
            inputmode="numeric"
            spellcheck="false"
            bind:value={msa.seed}
            onblur={() => {
              if (!msa.seed.trim()) msa.seed = '42';
            }}
            aria-invalid={parseSeed(msa.seed) === null}
            data-testid="opt-seed"
          />
          <label for="opt-mtile">Tile size</label>
          <input id="opt-mtile" type="number" min="1" step="1" bind:value={msa.tile} />
          <label for="opt-mkernel">Kernel</label>
          <select id="opt-mkernel" bind:value={msa.kernel}>
            <option value="auto">Auto (SIMD)</option>
            <option value="scalar">Scalar</option>
          </select>
          <label for="opt-mmatfile">Matrix file</label>
          <input id="opt-mmatfile" type="file" onchange={(e) => loadMatrix(e, 'msa')} />
        {/if}
      </div>
    </details>
  </fieldset>
</section>

<style>
  .opts {
    display: flex;
    flex-direction: column;
    gap: 0.7rem;
  }
  fieldset {
    border: 0;
    padding: 0;
    margin: 0;
    display: flex;
    flex-direction: column;
    gap: 0.6rem;
    min-width: 0;
  }
  .seg {
    display: inline-flex;
    border: 1px solid var(--border);
    border-radius: var(--radius-sm);
    overflow: hidden;
    align-self: flex-start;
  }
  .seg button {
    border: 0;
    border-radius: 0;
    padding: 0.35em 1.1em;
  }
  .seg button + button {
    border-left: 1px solid var(--border);
  }
  .seg button.on {
    background: var(--accent);
    color: var(--accent-ink);
    font-weight: 600;
  }
  .grid {
    display: grid;
    grid-template-columns: 7.5rem 1fr;
    gap: 0.5rem 0.7rem;
    align-items: center;
  }
  .grid > select {
    width: 100%;
    max-width: 18rem;
  }
  .lbl {
    color: var(--text-2);
    font-size: 0.86rem;
    align-self: start;
    padding-top: 0.1rem;
  }
  .stack {
    display: flex;
    flex-direction: column;
    gap: 0.3rem;
  }
  .check {
    display: inline-flex;
    gap: 0.4rem;
    align-items: center;
    color: var(--text);
    font-size: 0.88rem;
  }
  .inline {
    margin: 0;
  }
  .hint {
    margin: 0;
    font-size: 0.8rem;
  }
  .bad {
    border-color: var(--err-border);
  }
  .bad-text {
    color: var(--err-text);
  }
  .advanced summary {
    cursor: pointer;
    color: var(--text-2);
    font-size: 0.88rem;
    font-weight: 600;
    padding: 0.2rem 0;
  }
  .advanced[open] summary {
    margin-bottom: 0.5rem;
  }
  input[type='file'] {
    font-size: 0.78rem;
    max-width: 14rem;
  }
</style>
