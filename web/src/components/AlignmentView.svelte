<script lang="ts">
  import { residueClass, LEGEND, type Scheme } from '../lib/palette';

  interface Extra {
    label: string;
    text?: string;
    bars?: number[];
  }

  let {
    ids,
    rows,
    scheme,
    extras = [],
    themeKey = 0,
    testid = 'alignment-view',
  }: {
    ids: string[];
    rows: string[];
    scheme: Scheme;
    extras?: Extra[];
    themeKey?: number;
    testid?: string;
  } = $props();

  const CW = 11;
  const RH = 20;
  const RULER = 22;
  const MAX_VISIBLE_ROWS = 18;

  let wrap: HTMLDivElement | undefined = $state();
  let scroller: HTMLDivElement | undefined = $state();
  let canvas: HTMLCanvasElement | undefined = $state();
  let viewW = $state(600);
  let viewH = $state(200);
  let hover = $state<{ col: number; row: number } | null>(null);

  let cols = $derived(rows.reduce((m, r) => Math.max(m, r.length), 0));
  let nrows = $derived(rows.length + extras.length);
  let nameW = $derived(Math.min(220, Math.max(90, 16 + 7.4 * Math.max(...ids.map((s) => s.length), ...extras.map((e) => e.label.length), 6))));
  let height = $derived(RULER + Math.min(nrows, MAX_VISIBLE_ROWS) * RH + 14);

  let colors: Record<string, [string, string]> = {};
  let base = { bg: '#fff', surface: '#f0f0f0', text: '#222', text3: '#777', grid: '#ddd', accent: '#0072b2' };

  function readColors() {
    const cs = getComputedStyle(document.documentElement);
    const v = (n: string) => cs.getPropertyValue(n).trim();
    const classes = ['a', 'c', 'g', 't', 'hyd', 'pos', 'neg', 'pol', 'aro', 'cys', 'gly', 'pro', 'other', 'gap'];
    colors = {};
    for (const k of classes) colors[k] = [v(`--res-${k}`), v(`--res-${k}-ink`)];
    base = {
      bg: v('--canvas-bg'),
      surface: v('--surface-2'),
      text: v('--text'),
      text3: v('--text-3'),
      grid: v('--grid-line'),
      accent: v('--accent'),
    };
  }

  // Residue number before each column, per row, built on first hover.
  let prefix: Int32Array[] | null = null;
  function positions(row: number, col: number): number {
    if (!prefix) {
      prefix = rows.map((r) => {
        const p = new Int32Array(r.length + 1);
        for (let k = 0; k < r.length; k++) p[k + 1] = p[k] + (r[k] === '-' || r[k] === '.' ? 0 : 1);
        return p;
      });
    }
    return prefix[row][Math.min(col + 1, prefix[row].length - 1)];
  }

  let raf = 0;
  function schedule() {
    if (raf) return;
    raf = requestAnimationFrame(() => {
      raf = 0;
      draw();
    });
  }

  function draw() {
    if (!canvas || !scroller) return;
    const dpr = window.devicePixelRatio || 1;
    const w = scroller.clientWidth;
    const h = scroller.clientHeight;
    if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
      canvas.width = Math.round(w * dpr);
      canvas.height = Math.round(h * dpr);
      canvas.style.width = `${w}px`;
      canvas.style.height = `${h}px`;
    }
    const ctx = canvas.getContext('2d')!;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = base.bg;
    ctx.fillRect(0, 0, w, h);
    const sl = scroller.scrollLeft;
    const st = scroller.scrollTop;
    const c0 = Math.max(0, Math.floor(sl / CW));
    const c1 = Math.min(cols, Math.ceil((sl + w - nameW) / CW) + 1);
    const r0 = Math.max(0, Math.floor(st / RH));
    const r1 = Math.min(nrows, Math.ceil((st + h - RULER) / RH) + 1);
    ctx.font = `13px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace`;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';
    for (let r = r0; r < r1; r++) {
      const y = RULER + r * RH - st;
      if (r < rows.length) {
        const s = rows[r];
        for (let c = c0; c < c1 && c < s.length; c++) {
          const ch = s[c];
          const k = residueClass(ch, scheme);
          const [bg, ink] = colors[k] ?? ['transparent', base.text];
          const x = nameW + c * CW - sl;
          if (bg && bg !== 'transparent') {
            ctx.fillStyle = bg;
            ctx.fillRect(x, y + 1, CW, RH - 2);
          }
          ctx.fillStyle = ink || base.text;
          ctx.fillText(ch, x + CW / 2, y + RH / 2 + 0.5);
        }
      } else {
        const e = extras[r - rows.length];
        if (e.text) {
          ctx.fillStyle = base.text3;
          for (let c = c0; c < c1 && c < e.text.length; c++) {
            const x = nameW + c * CW - sl;
            ctx.fillText(e.text[c], x + CW / 2, y + RH / 2 + 0.5);
          }
        } else if (e.bars) {
          ctx.fillStyle = base.accent;
          for (let c = c0; c < c1 && c < e.bars.length; c++) {
            const v = Math.max(0, Math.min(1, e.bars[c]));
            const x = nameW + c * CW - sl;
            const bh = Math.max(1, v * (RH - 4));
            ctx.fillRect(x + 1, y + RH - 2 - bh, CW - 2, bh);
          }
        }
      }
    }
    if (hover) {
      const x = nameW + hover.col * CW - sl;
      ctx.strokeStyle = base.accent;
      ctx.lineWidth = 1.5;
      ctx.strokeRect(x + 0.5, RULER, CW - 1, h - RULER);
    }
    // ruler
    ctx.fillStyle = base.surface;
    ctx.fillRect(0, 0, w, RULER);
    ctx.fillStyle = base.text3;
    ctx.font = `11px system-ui, sans-serif`;
    ctx.textAlign = 'left';
    const step = 10;
    for (let c = Math.floor(c0 / step) * step; c < c1; c += step) {
      if (c === 0) continue;
      const x = nameW + (c - 1) * CW - sl + CW / 2;
      ctx.fillRect(x, RULER - 5, 1, 5);
      ctx.fillText(String(c), x + 2, RULER / 2);
    }
    // names
    ctx.fillStyle = base.surface;
    ctx.fillRect(0, 0, nameW, h);
    ctx.fillStyle = base.grid;
    ctx.fillRect(nameW - 1, 0, 1, h);
    ctx.font = `12px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace`;
    ctx.textBaseline = 'middle';
    for (let r = r0; r < r1; r++) {
      const y = RULER + r * RH - st;
      const label = r < rows.length ? ids[r] : extras[r - rows.length].label;
      ctx.fillStyle = r < rows.length ? base.text : base.text3;
      let t = label;
      const maxW = nameW - 12;
      if (ctx.measureText(t).width > maxW) {
        while (t.length > 1 && ctx.measureText(t + '…').width > maxW) t = t.slice(0, -1);
        t += '…';
      }
      ctx.fillText(t, 6, y + RH / 2);
    }
    ctx.fillStyle = base.surface;
    ctx.fillRect(0, 0, nameW, RULER);
  }

  function onMove(e: MouseEvent) {
    if (!scroller) return;
    const rect = scroller.getBoundingClientRect();
    const x = e.clientX - rect.left;
    const y = e.clientY - rect.top;
    if (x < nameW || y < RULER) {
      hover = null;
    } else {
      const col = Math.floor((x - nameW + scroller.scrollLeft) / CW);
      const row = Math.floor((y - RULER + scroller.scrollTop) / RH);
      hover = col < cols ? { col, row } : null;
    }
    schedule();
  }

  $effect(() => {
    // redraw on data, size or theme changes
    void rows;
    void extras;
    void scheme;
    void themeKey;
    void viewW;
    void viewH;
    prefix = null;
    readColors();
    schedule();
  });

  $effect(() => {
    if (!wrap) return;
    const ro = new ResizeObserver(() => {
      if (!scroller) return;
      viewW = scroller.clientWidth;
      viewH = scroller.clientHeight;
    });
    ro.observe(wrap);
    return () => ro.disconnect();
  });

  let readout = $derived.by(() => {
    if (!hover) return '';
    const parts = [`column ${hover.col + 1}`];
    rows.forEach((r, i) => {
      if (rows.length > 4 && i !== hover!.row) return;
      const ch = r[hover!.col] ?? '';
      const pos = positions(i, hover!.col);
      parts.push(`${ids[i]}: ${ch === '-' ? 'gap' : `${ch}${pos}`}`);
    });
    return parts.join(' · ');
  });

  /** Keyboard scrolling (the browser scrolls a focused box with the arrow
   * keys; these add whole pages horizontally and the ends). */
  function onScrollKey(e: KeyboardEvent) {
    const el = scroller;
    if (!el || e.ctrlKey || e.metaKey || e.altKey) return;
    const page = Math.max(CW, el.clientWidth - nameW - 2 * CW);
    let dx = 0;
    let dy = 0;
    switch (e.key) {
      case 'ArrowRight': dx = e.shiftKey ? page : CW * 4; break;
      case 'ArrowLeft': dx = e.shiftKey ? -page : -CW * 4; break;
      case 'ArrowDown': dy = RH; break;
      case 'ArrowUp': dy = -RH; break;
      case 'PageDown': dx = page; break;
      case 'PageUp': dx = -page; break;
      case 'Home': el.scrollLeft = 0; e.preventDefault(); return;
      case 'End': el.scrollLeft = el.scrollWidth; e.preventDefault(); return;
      default: return;
    }
    e.preventDefault();
    e.stopPropagation();
    el.scrollBy(dx, dy);
  }
</script>

<div class="av" data-testid={testid}>
  <div class="wrap" bind:this={wrap} style:height="{height}px">
    <!-- A scrollable region must be focusable to be scrolled by keyboard (axe: scrollable-region-focusable) -->
    <!-- svelte-ignore a11y_no_noninteractive_tabindex, a11y_no_noninteractive_element_interactions -->
    <div
      class="scroller"
      bind:this={scroller}
      onscroll={schedule}
      onmousemove={onMove}
      onmouseleave={() => {
        hover = null;
        schedule();
      }}
      role="region"
      tabindex="0"
      onkeydown={onScrollKey}
      aria-label="Coloured alignment of {rows.length} sequences, {cols} columns. Arrow keys, Page Up/Down, Home and End scroll it"
      data-testid="alignment-scroller"
    >
      <div class="spacer" style:width="{nameW + cols * CW + 8}px" style:height="{RULER + nrows * RH}px"></div>
    </div>
    <canvas bind:this={canvas} aria-hidden="true"></canvas>
  </div>
  <div class="foot">
    <span class="readout mono small" aria-live="off">{readout || `${cols} columns · hover for positions`}</span>
    <span class="legend">
      {#each LEGEND[scheme] as [k, label]}
        <span class="key"><span class="sw res-{k}"></span>{label}</span>
      {/each}
    </span>
  </div>
</div>

<style>
  .av {
    display: flex;
    flex-direction: column;
    gap: 0.4rem;
  }
  .wrap {
    position: relative;
    border: 1px solid var(--border);
    border-radius: var(--radius-sm);
    overflow: hidden;
    background: var(--canvas-bg);
  }
  .scroller {
    position: absolute;
    inset: 0;
    overflow: auto;
  }
  .scroller:focus-visible {
    outline: 2px solid var(--accent);
    outline-offset: -2px;
  }
  .spacer {
    pointer-events: none;
  }
  canvas {
    position: absolute;
    top: 0;
    left: 0;
    pointer-events: none;
  }
  .foot {
    display: flex;
    justify-content: space-between;
    gap: 0.8rem;
    flex-wrap: wrap;
    align-items: center;
  }
  .readout {
    color: var(--text-2);
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
    max-width: 100%;
  }
  .legend {
    display: flex;
    flex-wrap: wrap;
    gap: 0.25rem 0.7rem;
    font-size: 0.75rem;
    color: var(--text-2);
  }
  .key {
    display: inline-flex;
    align-items: center;
    gap: 0.3rem;
  }
  .sw {
    width: 0.8rem;
    height: 0.8rem;
    border-radius: 2px;
    display: inline-block;
  }
</style>
