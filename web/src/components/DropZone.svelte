<script lang="ts">
  import type { DroppedFile } from '../lib/types';
  import prot1 from '../../../tests/data/prot1.fasta?raw';
  import prot2 from '../../../tests/data/prot2.fasta?raw';
  import prot3 from '../../../tests/data/prot3.fasta?raw';
  import prot4 from '../../../tests/data/prot4.fasta?raw';

  let {
    compact = false,
    disabled = false,
    onfiles,
    onbundle,
    onerror,
  }: {
    compact?: boolean;
    disabled?: boolean;
    onfiles: (files: DroppedFile[]) => void;
    onbundle: (file: DroppedFile) => void;
    onerror: (message: string) => void;
  } = $props();

  let over = $state(false);
  let input: HTMLInputElement | undefined = $state();

  export function browse() {
    input?.click();
  }

  async function take(list: FileList | File[] | null) {
    if (!list || disabled) return;
    const files = [...list];
    if (!files.length) return;
    const bundles = files.filter((f) => f.name.toLowerCase().endsWith('.awb'));
    if (bundles.length) {
      if (files.length > 1) onerror('Drop a .awb bundle on its own (not together with FASTA files).');
      else onbundle({ name: bundles[0].name, bytes: new Uint8Array(await bundles[0].arrayBuffer()) });
      return;
    }
    const read = await Promise.all(files.map(async (f) => ({ name: f.name, bytes: new Uint8Array(await f.arrayBuffer()) })));
    onfiles(read);
  }

  const enc = new TextEncoder();
  function example(kind: 'pair' | 'msa') {
    const set: [string, string][] =
      kind === 'pair'
        ? [
            ['prot1.fasta', prot1],
            ['prot2.fasta', prot2],
          ]
        : [
            ['prot1.fasta', prot1],
            ['prot2.fasta', prot2],
            ['prot3.fasta', prot3],
            ['prot4.fasta', prot4],
          ];
    onfiles(set.map(([name, text]) => ({ name, bytes: enc.encode(text) })));
  }
</script>

<div class={['zone', (over) && 'over', (compact) && 'compact', (disabled) && 'disabled']}
  role="button"
  tabindex="0"
  aria-label="Drop FASTA files or a .awb bundle here, or press Enter to choose files"
  data-testid="dropzone"
  ondragenter={(e) => {
    e.preventDefault();
    over = true;
  }}
  ondragover={(e) => {
    e.preventDefault();
    if (e.dataTransfer) e.dataTransfer.dropEffect = 'copy';
    over = true;
  }}
  ondragleave={() => (over = false)}
  ondrop={(e) => {
    e.preventDefault();
    over = false;
    take(e.dataTransfer?.files ?? null);
  }}
  onclick={(e) => {
    if ((e.target as HTMLElement).closest('button')) return;
    browse();
  }}
  onkeydown={(e) => {
    if (e.key === 'Enter' || e.key === ' ') {
      e.preventDefault();
      browse();
    }
  }}
>
  <input
    bind:this={input}
    type="file"
    multiple
    accept=".fasta,.fa,.fna,.faa,.fas,.fsa,.ffn,.frn,.seq,.txt,.gz,.awb"
    data-testid="file-input"
    onchange={(e) => {
      const t = e.currentTarget as HTMLInputElement;
      take(t.files).finally(() => (t.value = ''));
    }}
    hidden
  />
  {#if compact}
    <span class="plus" aria-hidden="true">+</span>
    <span>Drop files here or <u>browse</u> to replace the inputs</span>
  {:else}
    <svg class="glyph" viewBox="0 0 64 40" aria-hidden="true">
      <path d="M4 28c8-20 14-20 22 0s14 20 22 0 8-12 12-8" fill="none" stroke="currentColor" stroke-width="3" stroke-linecap="round" />
      <path d="M4 14c8 20 14 20 22 0s14-20 22 0 8 12 12 8" fill="none" stroke="currentColor" stroke-width="3" stroke-linecap="round" opacity="0.45" />
    </svg>
    <strong>Drop FASTA files here</strong>
    <span class="muted">or <u>choose files</u>: plain or gzipped FASTA, or a <code>.awb</code> result bundle to view it</span>
    <span class="muted small">2 sequences give a pairwise alignment, 3 or more an MSA. Everything stays on this machine.</span>
    <div class="examples">
      <span class="muted small">Try an example:</span>
      <button type="button" onclick={() => example('pair')} data-testid="example-pair">Insulin × somatostatin</button>
      <button type="button" onclick={() => example('msa')} data-testid="example-msa">4 proteins (MSA)</button>
    </div>
  {/if}
</div>

<style>
  .zone {
    display: flex;
    flex-direction: column;
    align-items: center;
    justify-content: center;
    gap: 0.4rem;
    text-align: center;
    padding: 1.6rem 1rem;
    border: 2px dashed var(--border);
    border-radius: var(--radius);
    background: var(--surface);
    cursor: pointer;
    transition: border-color 0.15s, background 0.15s;
  }
  .zone:hover,
  .zone.over {
    border-color: var(--accent);
    background: var(--accent-soft);
  }
  .zone.disabled {
    pointer-events: none;
    opacity: 0.6;
  }
  .compact {
    flex-direction: row;
    padding: 0.55rem 0.8rem;
    font-size: 0.86rem;
    color: var(--text-2);
  }
  .plus {
    font-weight: 700;
    color: var(--accent);
  }
  .glyph {
    width: 56px;
    color: var(--accent);
  }
  .examples {
    margin-top: 0.5rem;
    display: flex;
    flex-wrap: wrap;
    gap: 0.4rem;
    align-items: center;
    justify-content: center;
  }
  .examples button {
    font-size: 0.8rem;
    padding: 0.25em 0.7em;
  }
</style>
