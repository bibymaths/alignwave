<script lang="ts">
  import type { BootInfo } from '../lib/types';

  let { open = $bindable(false), info }: { open?: boolean; info: BootInfo | null } = $props();
  let dialog: HTMLDivElement | undefined = $state();

  $effect(() => {
    if (open) dialog?.focus();
  });

  const yn = (b: boolean) => (b ? 'yes' : 'no');
  let envLine = $derived.by(() => {
    const e = info?.environment;
    if (!e) return '';
    return `cross-origin isolated ${yn(e.cross_origin_isolated)} · OPFS ${yn(e.opfs)} · ${e.workers} ${e.workers === 1 ? 'worker' : 'workers'} · SIMD ${yn(e.simd)}`;
  });
</script>

{#if open}
  <div class="backdrop" role="presentation" onclick={() => (open = false)}></div>
  <div
    class="dialog card"
    role="dialog"
    aria-modal="true"
    aria-label="About alignwave"
    tabindex="-1"
    bind:this={dialog}
    data-testid="about"
    onkeydown={(e) => {
      if (e.key === 'Escape') {
        e.stopPropagation();
        open = false;
      }
    }}
  >
    <div class="head">
      <h2>About alignwave</h2>
      <button class="ghost icon" aria-label="Close" onclick={() => (open = false)}>×</button>
    </div>
    <p>Pairwise and multiple sequence alignment in the browser. Sequences never leave this page: the app makes no network requests.</p>
    {#if info}
      <dl>
        <dt>Version</dt>
        <dd class="mono">{info.version}</dd>
        <dt>Kernel</dt>
        <dd class="mono">{info.kernel}</dd>
        <dt>Tiles</dt>
        <dd>{info.storage === 'opfs' ? 'origin private file system' : 'memory'}</dd>
      </dl>
      <p class="env small" data-testid="about-environment"><strong>Environment:</strong> {envLine}</p>
      <p class="muted small">The same is recorded in each bundle's <code>manifest.json</code> (<code>environment</code>).</p>
    {/if}
  </div>
{/if}

<style>
  .backdrop {
    position: fixed;
    inset: 0;
    background: rgb(0 0 0 / 0.35);
    z-index: 50;
  }
  .dialog {
    position: fixed;
    z-index: 51;
    top: 12vh;
    left: 50%;
    transform: translateX(-50%);
    width: min(34rem, 92vw);
    padding: 1rem 1.2rem 1.1rem;
    outline: none;
  }
  .head {
    display: flex;
    align-items: center;
    justify-content: space-between;
  }
  h2 {
    font-size: 1.05rem;
  }
  dl {
    display: grid;
    grid-template-columns: max-content 1fr;
    gap: 0.25rem 1rem;
    margin: 0.6rem 0;
  }
  dt {
    color: var(--text-3);
  }
  dd {
    margin: 0;
  }
  .env {
    margin: 0.4rem 0;
  }
</style>
