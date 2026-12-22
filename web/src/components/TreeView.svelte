<script lang="ts">
  import { parseNewick, type TreeNode } from '../lib/newick';
  import { download } from '../lib/bundle';

  let { newick, title = 'Guide tree' }: { newick: string; title?: string } = $props();

  interface Laid {
    x: number;
    y: number;
    node: TreeNode;
    kids: Laid[];
  }

  let parsed = $derived.by(() => {
    try {
      return { tree: parseNewick(newick), error: null as string | null };
    } catch (e) {
      return { tree: null, error: e instanceof Error ? e.message : String(e) };
    }
  });

  const ROW = 26;
  const LEFT = 16;

  let layout = $derived.by(() => {
    const t = parsed.tree;
    if (!t) return null;
    let leaf = 0;
    let maxX = 0;
    let maxName = 0;
    const lay = (n: TreeNode, x: number): Laid => {
      const nx = x + (Number.isFinite(n.length) ? n.length : 0);
      maxX = Math.max(maxX, nx);
      if (!n.children.length) {
        maxName = Math.max(maxName, n.name.length);
        return { x: nx, y: leaf++, node: n, kids: [] };
      }
      const kids = n.children.map((c) => lay(c, nx));
      return { x: nx, y: (kids[0].y + kids[kids.length - 1].y) / 2, node: n, kids };
    };
    const root = lay(t, 0);
    return { root, leaves: leaf, maxX: maxX || 1, labelW: Math.min(360, 20 + maxName * 7.2) };
  });

  let width = $state(640);
  let plotW = $derived(Math.max(160, width - (layout?.labelW ?? 100) - LEFT - 10));
  const sx = (x: number) => LEFT + (x / (layout?.maxX || 1)) * plotW;
  const sy = (y: number) => 14 + y * ROW;

  function segments(l: Laid, px: number | null, out: string[]) {
    const x = sx(l.x);
    const y = sy(l.y);
    if (px !== null) out.push(`M${px},${y}H${x}`);
    if (l.kids.length) {
      out.push(`M${x},${sy(l.kids[0].y)}V${sy(l.kids[l.kids.length - 1].y)}`);
      for (const k of l.kids) segments(k, x, out);
    }
    return out;
  }

  function leafNodes(l: Laid, out: Laid[] = []) {
    if (!l.kids.length) out.push(l);
    for (const k of l.kids) leafNodes(k, out);
    return out;
  }

  let ticks = $derived.by(() => {
    if (!layout) return [];
    const m = layout.maxX;
    const p = Math.pow(10, Math.floor(Math.log10(m)));
    const step = m / p > 5 ? p : m / p > 2 ? p / 2 : p / 5;
    const out: number[] = [];
    for (let v = 0; v <= m + 1e-12; v += step) out.push(v);
    return out;
  });
</script>

<div class="tree card" data-testid="tree-view" bind:clientWidth={width}>
  <div class="head">
    <h3>{title}</h3>
    <div class="row">
      <button class="small" onclick={() => navigator.clipboard?.writeText(newick)}>Copy Newick</button>
      <button class="small" onclick={() => download('guide_tree.nwk', newick + '\n')}>Download .nwk</button>
    </div>
  </div>
  {#if parsed.error}
    <p class="err">Cannot draw this tree: {parsed.error}</p>
  {:else if layout}
    <svg width="100%" height={sy(layout.leaves) + 18} role="img" aria-label="Guide tree with {layout.leaves} leaves">
      <path d={segments(layout.root, null, []).join('')} class="branches" />
      {#each leafNodes(layout.root) as l}
        <circle cx={sx(l.x)} cy={sy(l.y)} r="2.5" class="tip" />
        <text x={sx(l.x) + 8} y={sy(l.y)} dominant-baseline="middle" class="label">{l.node.name}</text>
      {/each}
      <g class="axis" transform="translate(0,{sy(layout.leaves) - 6})">
        <path d="M{LEFT},0H{LEFT + plotW}" />
        {#each ticks as t}
          <path d="M{sx(t)},0v4" />
          <text x={sx(t)} y="15" text-anchor="middle">{+t.toFixed(4)}</text>
        {/each}
      </g>
    </svg>
  {/if}
  <details class="raw">
    <summary>Newick</summary>
    <pre class="mono" data-testid="newick">{newick}</pre>
  </details>
</div>

<style>
  .tree {
    padding: 0.8rem 1rem;
  }
  .head {
    display: flex;
    justify-content: space-between;
    align-items: center;
    margin-bottom: 0.4rem;
    flex-wrap: wrap;
    gap: 0.5rem;
  }
  .small {
    font-size: 0.8rem;
    padding: 0.25em 0.6em;
  }
  svg {
    display: block;
    overflow: visible;
  }
  .branches {
    fill: none;
    stroke: var(--text-2);
    stroke-width: 1.6;
  }
  .tip {
    fill: var(--accent);
  }
  .label {
    fill: var(--text);
    font-family: var(--font-mono);
    font-size: 12px;
  }
  .axis path {
    stroke: var(--text-3);
    fill: none;
  }
  .axis text {
    fill: var(--text-3);
    font-size: 10px;
  }
  .raw summary {
    cursor: pointer;
    color: var(--text-2);
    font-size: 0.85rem;
  }
  pre {
    white-space: pre-wrap;
    word-break: break-all;
    background: var(--surface-2);
    padding: 0.6rem;
    border-radius: var(--radius-sm);
    font-size: 0.78rem;
  }
  .err {
    color: var(--err-text);
  }
</style>
