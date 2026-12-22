<script lang="ts">
  import { onDestroy } from 'svelte';
  import type { Orchestrator } from '../lib/client';
  import { download, svgUrl } from '../lib/bundle';

  let { orch, files, version = 0 }: { orch: Orchestrator; files: string[]; version?: number } = $props();

  let plots = $derived(files.filter((f) => f.startsWith('plots/') && f.endsWith('.svg')).sort(order));
  let urls = $state<Record<string, string>>({});
  let errors = $state<Record<string, string>>({});
  let open = $state<string | null>(null);
  let loadedFor = -1;

  function order(a: string, b: string) {
    const rank = (f: string) =>
      ['dp_heatmap', 'identity_heatmap', 'dendrogram', 'conservation', 'gap_grid', 'builder_comparison', 'refine_trace', 'residue_support', 'substitution', 'method_comparison', 'blocks'].findIndex((k) =>
        f.includes(k),
      );
    return rank(a) - rank(b) || a.localeCompare(b);
  }

  function title(f: string) {
    const base = f.slice(6, -4);
    const nice: [RegExp, string][] = [
      [/^dp_heatmap_merge_(.*)$/, 'DP matrix · merge $1'],
      [/^dp_heatmap_(\w+?)_(.*)$/, 'DP matrix · $1'],
      [/^identity_heatmap$/, 'Percent identity'],
      [/^dendrogram$/, 'Guide tree'],
      [/^conservation$/, 'Column conservation'],
      [/^gap_grid$/, 'Gap-penalty grid search'],
      [/^builder_comparison$/, 'MSA builders'],
      [/^refine_trace$/, 'Refinement'],
      [/^residue_support_(.*)$/, 'Residue support'],
      [/^substitution_heatmap_(.*)$/, 'Substitution profile'],
      [/^method_comparison$/, 'Method comparison'],
      [/^blocks_comparison$/, 'Conserved blocks'],
    ];
    for (const [re, t] of nice) if (re.test(base)) return base.replace(re, t);
    return base.replace(/_/g, ' ');
  }

  async function loadAll() {
    for (const u of Object.values(urls)) URL.revokeObjectURL(u);
    urls = {};
    errors = {};
    for (const f of plots) {
      try {
        const bytes = await orch.call<Uint8Array>('bundle_file', { rel: f });
        urls = { ...urls, [f]: svgUrl(bytes) };
      } catch (e) {
        errors = { ...errors, [f]: e instanceof Error ? e.message : String(e) };
      }
    }
  }

  $effect(() => {
    if (version !== loadedFor) {
      loadedFor = version;
      void loadAll();
    }
  });

  onDestroy(() => {
    for (const u of Object.values(urls)) URL.revokeObjectURL(u);
  });

  async function save(f: string) {
    const bytes = await orch.call<Uint8Array>('bundle_file', { rel: f });
    download(f.split('/').pop()!, bytes);
  }
</script>

<div class="gallery" data-testid="plot-gallery">
  {#if !plots.length}
    <p class="muted">No figures in this result.</p>
  {/if}
  {#each plots as f (f)}
    <figure class="card">
      <button class="thumb" onclick={() => (open = f)} aria-label="Enlarge {title(f)}">
        {#if urls[f]}
          <img src={urls[f]} alt={title(f)} loading="lazy" />
        {:else if errors[f]}
          <span class="err small">{errors[f]}</span>
        {:else}
          <span class="muted small">Loading…</span>
        {/if}
      </button>
      <figcaption>
        <span class="t">{title(f)}</span>
        <span class="row">
          <button class="small" onclick={() => save(f)}>SVG</button>
          {#if files.includes(f.replace(/\.svg$/, '.pdf'))}<button class="small" onclick={() => save(f.replace(/\.svg$/, '.pdf'))}>PDF</button>{/if}
          {#if files.includes(f.replace(/\.svg$/, '.png'))}<button class="small" onclick={() => save(f.replace(/\.svg$/, '.png'))}>PNG</button>{/if}
        </span>
      </figcaption>
    </figure>
  {/each}
</div>

{#if open && urls[open]}
  <div class="backdrop" role="presentation" onclick={() => (open = null)}></div>
  <div
    class="lightbox card"
    role="dialog"
    aria-modal="true"
    aria-label={title(open)}
    tabindex="-1"
    onkeydown={(e) => {
      if (e.key === 'Escape') {
        e.stopPropagation();
        open = null;
      }
    }}
  >
    <div class="lb-head">
      <strong>{title(open)}</strong>
      <button class="ghost icon" aria-label="Close" onclick={() => (open = null)}>×</button>
    </div>
    <img src={urls[open]} alt={title(open)} />
  </div>
{/if}

<style>
  .gallery {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(260px, 1fr));
    gap: 0.9rem;
  }
  figure {
    margin: 0;
    display: flex;
    flex-direction: column;
    overflow: hidden;
  }
  .thumb {
    border: 0;
    border-radius: 0;
    padding: 0.5rem;
    background: #ffffff;
    height: 220px;
    display: grid;
    place-items: center;
  }
  .thumb:hover:not(:disabled) {
    background: #ffffff;
    filter: brightness(0.97);
  }
  .thumb img {
    max-width: 100%;
    max-height: 100%;
  }
  figcaption {
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 0.4rem;
    padding: 0.45rem 0.6rem;
    border-top: 1px solid var(--border);
    font-size: 0.84rem;
  }
  .t {
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }
  .small {
    font-size: 0.75rem;
    padding: 0.15em 0.5em;
  }
  .err {
    color: var(--err-text);
  }
  .backdrop {
    position: fixed;
    inset: 0;
    background: rgb(0 0 0 / 0.5);
    z-index: 40;
  }
  .lightbox {
    position: fixed;
    z-index: 41;
    inset: 4vh 4vw;
    display: flex;
    flex-direction: column;
    padding: 0.6rem;
  }
  .lb-head {
    display: flex;
    justify-content: space-between;
    align-items: center;
    padding: 0 0.3rem 0.4rem;
  }
  .lightbox img {
    flex: 1;
    min-height: 0;
    object-fit: contain;
    background: #fff;
    border-radius: var(--radius-sm);
  }
</style>
