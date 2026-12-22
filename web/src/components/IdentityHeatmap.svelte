<script lang="ts">
  import { css, viridis } from '../lib/palette';

  let { ids, values, order = null }: { ids: string[]; values: number[][]; order?: string[] | null } = $props();

  let idx = $derived.by(() => {
    if (!order) return ids.map((_, i) => i);
    const pos = new Map(ids.map((id, i) => [id, i]));
    const o = order.map((id) => pos.get(id)).filter((x): x is number => x !== undefined);
    return o.length === ids.length ? o : ids.map((_, i) => i);
  });
  let n = $derived(ids.length);
  let cell = $derived(n <= 8 ? 54 : n <= 16 ? 34 : n <= 40 ? 16 : 8);
  let labelW = $derived(Math.min(240, 14 + 7 * Math.max(...ids.map((s) => s.length))));
  let hover = $state<{ i: number; j: number } | null>(null);
  const ink = (v: number) => (v > 62 ? '#1d2128' : '#ffffff');
</script>

<div class="ih card" data-testid="identity-heatmap">
  <div class="head">
    <h3>Percent identity</h3>
    <span class="muted small">ordered by the guide tree · {hover ? `${ids[idx[hover.i]]} × ${ids[idx[hover.j]]}: ${values[idx[hover.i]][idx[hover.j]].toFixed(1)} %` : 'hover a cell'}</span>
  </div>
  <div class="scroll">
    <svg width={labelW + n * cell + 70} height={labelW + n * cell + 10} role="img" aria-label="Percent identity heatmap of {n} sequences">
      <g transform="translate({labelW},{labelW})">
        {#each idx as a, i}
          {#each idx as b, j}
            <rect
              x={j * cell}
              y={i * cell}
              width={cell - (cell > 10 ? 1 : 0)}
              height={cell - (cell > 10 ? 1 : 0)}
              fill={css(viridis(values[a][b] / 100))}
              role="presentation"
              onmouseenter={() => (hover = { i, j })}
              onmouseleave={() => (hover = null)}
            />
            {#if cell >= 34}
              <text x={j * cell + cell / 2} y={i * cell + cell / 2} fill={ink(values[a][b])} class="val">{values[a][b].toFixed(cell >= 54 ? 1 : 0)}</text>
            {/if}
          {/each}
          <text class={['lab', (hover?.i === i) && 'hl']} x={-8} y={i * cell + cell / 2} text-anchor="end">{ids[a]}</text>
          <text class={['lab', (hover?.j === i) && 'hl']} transform="translate({i * cell + cell / 2},-8) rotate(-55)">{ids[a]}</text>
        {/each}
        <g transform="translate({n * cell + 18},0)">
          {#each Array.from({ length: 20 }, (_, k) => k) as k}
            <rect x="0" y={((19 - k) * n * cell) / 20} width="12" height={(n * cell) / 20 + 0.5} fill={css(viridis(k / 19))} />
          {/each}
          <text x="16" y="8" class="tick">100</text>
          <text x="16" y={n * cell} class="tick">0 %</text>
        </g>
      </g>
    </svg>
  </div>
</div>

<style>
  .ih {
    padding: 0.8rem 1rem;
  }
  .head {
    display: flex;
    justify-content: space-between;
    gap: 0.8rem;
    flex-wrap: wrap;
    align-items: baseline;
    margin-bottom: 0.4rem;
  }
  .scroll {
    overflow: auto;
  }
  .val {
    font-size: 11px;
    text-anchor: middle;
    dominant-baseline: middle;
    pointer-events: none;
    font-family: var(--font-mono);
  }
  .lab {
    font-size: 11px;
    fill: var(--text-2);
    dominant-baseline: middle;
    font-family: var(--font-mono);
  }
  .lab.hl {
    fill: var(--accent);
    font-weight: 700;
  }
  .tick {
    font-size: 10px;
    fill: var(--text-3);
    dominant-baseline: middle;
  }
</style>
