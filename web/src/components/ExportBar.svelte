<script lang="ts">
  import { formatBytes } from '../lib/format';

  let {
    prepared,
    preparing,
    deferred = null,
    error,
    imported = false,
    png = $bindable(false),
    noInputs = $bindable(false),
    ondownload,
    onfile,
    onimport,
    onrebuild,
    onbuild,
  }: {
    prepared: { name: string; size: number; files: string[] } | null;
    preparing: boolean;
    /** Estimated tile bytes of a bundle that was not built automatically. */
    deferred?: number | null;
    error: string | null;
    imported?: boolean;
    png?: boolean;
    noInputs?: boolean;
    ondownload: () => void;
    onfile: (rel: string) => void;
    onimport: (file: File) => void;
    onrebuild: () => void;
    onbuild: () => void;
  } = $props();

  let input: HTMLInputElement | undefined = $state();
  let groups = $derived.by(() => {
    const g = new Map<string, string[]>();
    for (const f of prepared?.files ?? []) {
      if (/^dp\/.*\.awdp$/.test(f)) continue; // tiles: many, binary; in the bundle
      const top = f.includes('/') ? f.split('/')[0] : '.';
      if (!g.has(top)) g.set(top, []);
      g.get(top)!.push(f);
    }
    return [...g.entries()];
  });
  let tiles = $derived((prepared?.files ?? []).filter((f) => /^dp\/.*\.awdp$/.test(f)).length);
</script>

<section class="export card" data-testid="export-bar">
  <div class="row main">
    <button class="primary" onclick={ondownload} disabled={!prepared || preparing} data-testid="download-bundle">
      ⤓ Download bundle (.awb)
    </button>
    {#if preparing}
      <span class="muted small"><span class="spinner" aria-hidden="true"></span> Building bundle…</span>
    {:else if deferred !== null && !prepared}
      <span class="muted small" data-testid="bundle-deferred">Bundle not built (≈{formatBytes(deferred)} of DP tiles)</span>
      <button onclick={onbuild} data-testid="build-bundle">Build bundle</button>
    {:else if prepared}
      <span class="muted small mono">{prepared.name} · {formatBytes(prepared.size)}</span>
    {/if}
    <span class="grow"></span>
    {#if !imported}
      <label class="check small"><input type="checkbox" bind:checked={png} onchange={onrebuild} /> PNG plots</label>
      <label class="check small"><input type="checkbox" bind:checked={noInputs} onchange={onrebuild} /> Leave out inputs</label>
    {/if}
    <button onclick={() => input?.click()} data-testid="import-bundle">Import .awb…</button>
    <input
      bind:this={input}
      type="file"
      accept=".awb"
      hidden
      data-testid="import-input"
      onchange={(e) => {
        const t = e.currentTarget as HTMLInputElement;
        const f = t.files?.[0];
        if (f) onimport(f);
        t.value = '';
      }}
    />
  </div>
  {#if error}
    <p class="err small" role="alert">Bundle: {error}</p>
  {/if}
  {#if prepared}
    <details class="files" data-testid="file-list">
      <summary>Individual files ({prepared.files.length - tiles}{tiles ? ` + ${tiles} DP tiles` : ''})</summary>
      <div class="cols">
        {#each groups as [g, fs]}
          <div class="grp">
            <h4>{g === '.' ? 'bundle' : g + '/'}</h4>
            <ul>
              {#each fs as f}
                <li><button class="link" onclick={() => onfile(f)} title="Download {f}">{g === '.' ? f : f.slice(g.length + 1)}</button></li>
              {/each}
            </ul>
          </div>
        {/each}
      </div>
    </details>
  {/if}
</section>

<style>
  .export {
    padding: 0.7rem 0.9rem;
    display: flex;
    flex-direction: column;
    gap: 0.5rem;
  }
  .grow {
    flex: 1;
  }
  .check {
    display: inline-flex;
    gap: 0.3rem;
    align-items: center;
  }
  .err {
    color: var(--err-text);
    margin: 0;
  }
  .spinner {
    display: inline-block;
    width: 0.8rem;
    height: 0.8rem;
    border: 2px solid var(--border);
    border-top-color: var(--accent);
    border-radius: 50%;
    animation: spin 0.8s linear infinite;
    vertical-align: -2px;
  }
  @keyframes spin {
    to {
      transform: rotate(360deg);
    }
  }
  summary {
    cursor: pointer;
    font-size: 0.86rem;
    color: var(--text-2);
  }
  .cols {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(220px, 1fr));
    gap: 0.6rem 1rem;
    margin-top: 0.5rem;
  }
  h4 {
    font-size: 0.8rem;
    color: var(--text-3);
    margin: 0 0 0.2rem;
    font-family: var(--font-mono);
  }
  ul {
    list-style: none;
    margin: 0;
    padding: 0;
  }
  li {
    line-height: 1.3;
  }
  .link {
    border: 0;
    background: none;
    padding: 0.1rem 0;
    color: var(--accent);
    font-family: var(--font-mono);
    font-size: 0.76rem;
    text-align: left;
    white-space: normal;
    word-break: break-all;
  }
  .link:hover:not(:disabled) {
    background: none;
    text-decoration: underline;
  }
</style>
