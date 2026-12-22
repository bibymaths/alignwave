<script lang="ts">
  import { onMount } from 'svelte';
  import { CancelledError, Orchestrator } from './lib/client';
  import { autoBundleMax, download, shq, viewerBytes } from './lib/bundle';
  import { compactStamp, formatBytes, formatCount, formatMs, formatScore, parseSeed, utcStamp } from './lib/format';
  import { capabilities, maybeLoadCoiShim } from './lib/isolation';
  import { leaves, parseNewick } from './lib/newick';
  import type { Scheme } from './lib/palette';
  import type {
    BootInfo,
    Capabilities,
    DroppedFile,
    ImportedBundle,
    LibraryInfo,
    MsaOptionsUI,
    PairOptionsUI,
    Parsed,
    PlaybackRun,
    RunOutcome,
    SeqRecord,
    Stage,
  } from './lib/types';
  import { compileModule } from './lib/wasm';
  import AboutDialog from './components/AboutDialog.svelte';
  import AlignmentView from './components/AlignmentView.svelte';
  import Banner from './components/Banner.svelte';
  import DpPlayback from './components/DpPlayback.svelte';
  import DropZone from './components/DropZone.svelte';
  import ExportBar from './components/ExportBar.svelte';
  import IdentityHeatmap from './components/IdentityHeatmap.svelte';
  import OptionsPanel from './components/OptionsPanel.svelte';
  import PlotGallery from './components/PlotGallery.svelte';
  import RunPanel from './components/RunPanel.svelte';
  import SequenceList from './components/SequenceList.svelte';
  import ShortcutsOverlay from './components/ShortcutsOverlay.svelte';
  import TreeView from './components/TreeView.svelte';

  // ---------- boot ----------
  let bootState = $state<'loading' | 'ready' | 'error'>('loading');
  let bootError = $state('');
  let caps = $state<Capabilities | null>(null);
  let info = $state<BootInfo | null>(null);
  let orch = $state<Orchestrator | null>(null);
  let workers = $state(0);
  let limited = $derived(!!caps?.limited || info?.storage === 'memory');
  let bannerDismissed = $state(false);

  // ---------- theme ----------
  const THEME_KEY = 'alignwave-theme';
  let themeMode = $state<'light' | 'dark' | null>(readTheme());
  let systemDark = $state(typeof matchMedia === 'function' && matchMedia('(prefers-color-scheme: dark)').matches);
  let theme = $derived(themeMode ?? (systemDark ? 'dark' : 'light'));
  let themeKey = $state(0);
  function readTheme(): 'light' | 'dark' | null {
    try {
      const v = localStorage.getItem(THEME_KEY);
      return v === 'light' || v === 'dark' ? v : null;
    } catch {
      return null;
    }
  }
  function toggleTheme() {
    themeMode = theme === 'dark' ? 'light' : 'dark';
    try {
      localStorage.setItem(THEME_KEY, themeMode);
    } catch {
      /* file:// in some browsers */
    }
  }
  $effect(() => {
    if (themeMode) document.documentElement.dataset.theme = themeMode;
    else delete document.documentElement.dataset.theme;
    void theme;
    requestAnimationFrame(() => themeKey++);
  });

  // ---------- inputs ----------
  let inputs = $state.raw<DroppedFile[]>([]);
  let parsed = $state.raw<Parsed | null>(null);
  let parseError = $state<string | null>(null);
  let dropError = $state<string | null>(null);
  let task = $state<'pairwise' | 'msa'>('pairwise');
  let taskChosen = false;
  let pairA = $state(0);
  let pairB = $state(1);
  let parseSeq = 0;
  let dropzone: DropZone | undefined = $state();

  let pair = $state<PairOptionsUI>({
    mode: 'global',
    matrix: null,
    gapOpen: -5,
    gapExtend: -1,
    tile: 256,
    kernel: 'auto',
    anchoring: 'auto',
    hits: 1,
  });
  let msa = $state<MsaOptionsUI>({
    matrix: null,
    gapsAuto: true,
    gapOpen: -10,
    gapExtend: -0.5,
    refAuto: true,
    refOpen: -10,
    refExtend: -0.5,
    tree: 'upgma',
    builders: { progressive: true, fft: true, library: true },
    refineRounds: 3,
    refineIters: 10,
    seed: '42',
    tile: 64,
    kernel: 'auto',
  });
  let library = $state<LibraryInfo | null>(null);
  let refGaps = $state<{ open: number; extend: number } | null>(null);

  async function setInputs(files: DroppedFile[]) {
    dropError = null;
    inputs = files;
    taskChosen = false;
    imported = null;
    await reparse(true);
  }

  async function reparse(auto: boolean) {
    if (!orch || !inputs.length) {
      parsed = null;
      return;
    }
    const seq = ++parseSeq;
    parseError = null;
    try {
      let kind: 'pairwise' | 'msa' = auto ? 'pairwise' : task;
      let p = await orch.call<Parsed>('parse', { files: $state.snapshot(inputs), kind });
      if (auto && !taskChosen) {
        const want = p.records.length >= 3 ? 'msa' : 'pairwise';
        if (want !== kind) {
          kind = want;
          p = await orch.call<Parsed>('parse', { files: $state.snapshot(inputs), kind });
        }
        task = want;
      }
      if (seq !== parseSeq) return;
      parsed = p;
      // pairwise default as the CLI: the first record of each of two files
      const files = [...new Set(p.records.map((r) => r.source_file))];
      if (files.length >= 2) {
        pairA = p.records.findIndex((r) => r.source_file === files[0]);
        pairB = p.records.findIndex((r) => r.source_file === files[1]);
      } else {
        pairA = 0;
        pairB = Math.min(1, p.records.length - 1);
      }
      library = null;
      if (p.records.length >= 2) {
        const lib = await orch.call<{ recommended: boolean; estimate: number }>('library_check', {
          records: p.records,
          tile: msa.tile,
        });
        library = { ...lib, maxBytes: info?.libraryMaxBytes ?? 2 ** 30 };
        msa.builders.library = lib.recommended;
      }
    } catch (e) {
      if (seq !== parseSeq) return;
      parsed = null;
      parseError = e instanceof Error ? e.message : String(e);
    }
  }

  let lastTask: 'pairwise' | 'msa' = 'pairwise';
  $effect(() => {
    const t = task;
    if (t !== lastTask) {
      lastTask = t;
      taskChosen = true;
      void reparse(false);
    }
  });

  let defaultMatrix = $derived(parsed?.alphabet === 'protein' ? 'BLOSUM62' : 'EDNAFULL');
  $effect(() => {
    const m = msa.matrix ?? defaultMatrix;
    if (!orch) return;
    orch
      .call<{ open: number; extend: number } | null>('reference_gaps', { matrix: $state.snapshot(m) })
      .then((g) => (refGaps = g))
      .catch(() => (refGaps = null));
  });

  // ---------- run ----------
  let runState = $state<'idle' | 'running' | 'cancelling' | 'done' | 'error' | 'cancelled'>('idle');
  let stages = $state<Stage[]>([]);
  let runError = $state<string | null>(null);
  let started = 0;
  let elapsed = $state(0);
  let timer = 0;
  let outcome = $state.raw<RunOutcome | null>(null);
  let imported = $state.raw<ImportedBundle | null>(null);
  let usedFiles: DroppedFile[] = [];
  let usedCommand = $state('');
  /** Where the CLI command differs from what ran (shown beside it, never inside it). */
  let commandNote = $state<string | null>(null);

  const quarter = (x: number) => Number.isFinite(x) && Math.abs(x * 4 - Math.round(x * 4)) < 1e-9 && x <= 0;
  let blocked = $derived.by((): string | null => {
    if (bootState !== 'ready') return 'Starting…';
    if (!inputs.length) return 'Add FASTA files to start';
    if (parseError) return 'Fix the inputs first';
    if (!parsed) return 'Reading inputs…';
    if (task === 'pairwise') {
      if (parsed.records.length < 2) return 'Pairwise needs two sequences';
      if (pairA === pairB) return 'Pick two different sequences';
      if (pair.mode !== 'lcs' && (!quarter(pair.gapOpen) || !quarter(pair.gapExtend))) return 'Check the gap penalties';
      if (!(pair.tile >= 1)) return 'Tile size must be at least 1';
    } else {
      if (parsed.records.length < 2) return 'An MSA needs at least two sequences';
      if (!msa.builders.progressive && !msa.builders.fft && !msa.builders.library) return 'Pick at least one builder';
      if (!msa.gapsAuto && (!quarter(msa.gapOpen) || !quarter(msa.gapExtend))) return 'Check the gap penalties';
      if (msa.seed.trim() && parseSeed(msa.seed) === null) return 'The seed must be a whole number from 0 to 18446744073709551615';
      if (msa.gapsAuto && msa.refAuto && !refGaps) return 'This matrix has no reference gaps: set them under Advanced';
    }
    return null;
  });

  let sizeWarning = $derived.by(() => {
    if (!parsed || !limited) return null;
    if (task === 'pairwise') {
      const a = parsed.records[pairA];
      const b = parsed.records[pairB];
      if (!a || !b) return null;
      const cells = a.length * b.length;
      return cells > 1e8 ? `${formatCount(cells)} DP cells kept in memory in one worker: this may be slow or run out of memory.` : null;
    }
    const total = parsed.records.reduce((n, r) => n + r.length, 0);
    return total > 20_000 ? `${formatCount(total)} residues in one worker, in memory: this may be slow.` : null;
  });

  function onProgress(_job: string, e: { type: string; id: string; label?: string; total?: number | null; n?: number }) {
    if (e.type === 'stage_start') {
      // a stage id that starts again (the MSA's per-merge stage) replaces its earlier run
      stages = [...stages.filter((s) => s.id !== e.id), { id: e.id, label: e.label ?? e.id, total: e.total ?? null, done: 0, ended: false }];
    } else if (e.type === 'advance') {
      const s = [...stages].reverse().find((x) => x.id === e.id && !x.ended);
      if (s) s.done += e.n ?? 1;
    } else if (e.type === 'stage_end') {
      const s = [...stages].reverse().find((x) => x.id === e.id && !x.ended);
      if (s) s.ended = true;
    }
  }

  function cliCommand(a?: SeqRecord, b?: SeqRecord): string {
    const files = usedFiles.map((f) => shq(f.name));
    if (task === 'pairwise') {
      const parts = ['alignwave', 'align', pair.mode, ...files];
      if (pair.matrix) parts.push('--matrix', shq(typeof pair.matrix === 'string' ? pair.matrix : pair.matrix.name));
      if (pair.gapOpen !== -5) parts.push('--gap-open', String(pair.gapOpen));
      if (pair.gapExtend !== -1) parts.push('--gap-extend', String(pair.gapExtend));
      if (pair.mode === 'local' && pair.hits > 1) parts.push('--hits', String(pair.hits));
      if (pair.anchoring !== 'auto') parts.push('--anchor', pair.anchoring);
      if (pair.tile !== 256) parts.push('--tile', String(pair.tile));
      if (pair.kernel !== 'auto') parts.push('--kernel', pair.kernel);
      const firsts = a && b && parsed ? [parsed.records.find((r) => r.source_file === a.source_file), parsed.records.find((r) => r.source_file === b.source_file)] : [];
      commandNote =
        firsts.length && (firsts[0] !== a || firsts[1] !== b)
          ? `The CLI aligns the first record of each file; this run used ${a!.id} and ${b!.id}.`
          : null;
      return parts.join(' ');
    }
    const parts = ['alignwave', 'msa', ...files];
    if (msa.matrix) parts.push('--matrix', shq(typeof msa.matrix === 'string' ? msa.matrix : msa.matrix.name));
    if (!msa.gapsAuto) parts.push('--gap-open', String(msa.gapOpen), '--gap-extend', String(msa.gapExtend));
    else if (!msa.refAuto) parts.push(`--ref-gaps=${msa.refOpen},${msa.refExtend}`);
    if (msa.tree !== 'upgma') parts.push('--tree', msa.tree);
    const bs = (['progressive', 'fft', 'library'] as const).filter((b) => msa.builders[b]);
    // --builder takes one value, or all (the default)
    if (bs.length === 1) parts.push('--builder', bs[0]);
    commandNote =
      bs.length === 2
        ? `The CLI runs one builder or all three (--builder); this run used ${bs.join(' and ')}, so the command shows all.`
        : null;
    if (msa.refineRounds !== 3) parts.push('--refine-rounds', String(msa.refineRounds));
    if (msa.refineIters !== 10) parts.push('--refine-iters', String(msa.refineIters));
    const seed = parseSeed(msa.seed) ?? 42n;
    if (seed !== 42n) parts.push('--seed', seed.toString());
    if (msa.tile !== 64) parts.push('--tile', String(msa.tile));
    if (msa.kernel !== 'auto') parts.push('--kernel', msa.kernel);
    return parts.join(' ');
  }

  async function run() {
    if (!orch || blocked || runState === 'running' || runState === 'cancelling') return;
    runState = 'running';
    runError = null;
    stages = [];
    outcome = null;
    imported = null;
    prepared = null;
    deferredBytes = null;
    importedBlob = null;
    bundleError = null;
    clipText = null;
    started = performance.now();
    elapsed = 0;
    clearInterval(timer);
    timer = window.setInterval(() => (elapsed = performance.now() - started), 250);
    try {
      const p = parsed!;
      if (task === 'pairwise') {
        const a = p.records[pairA];
        const b = p.records[pairB];
        const names = [a.source_file, b.source_file];
        usedFiles = inputs.filter((f) => names.includes(f.name));
        if (!usedFiles.length) usedFiles = [...inputs];
        const warnings =
          usedFiles.length === inputs.length
            ? p.warnings
            : (await orch.call<Parsed>('parse', { files: $state.snapshot(usedFiles), kind: 'pairwise' })).warnings;
        usedCommand = cliCommand(a, b);
        const opts: Record<string, unknown> = {
          mode: pair.mode,
          gap_open: pair.gapOpen,
          gap_extend: pair.gapExtend,
          tile: pair.tile,
          kernel: pair.kernel,
          anchoring: pair.anchoring,
          local_hits: pair.mode === 'local' ? pair.hits : 1,
        };
        if (pair.matrix) opts.matrix = $state.snapshot(pair.matrix);
        outcome = await orch.call<RunOutcome>('run_pairwise', {
          inputs: $state.snapshot(usedFiles),
          input_warnings: $state.snapshot(warnings),
          a: $state.snapshot(a),
          b: $state.snapshot(b),
          opts,
        });
      } else {
        usedFiles = [...inputs];
        usedCommand = cliCommand();
        const opts: Record<string, unknown> = {
          tree: msa.tree,
          builders: (['progressive', 'fft', 'library'] as const).filter((b) => msa.builders[b]),
          refine_rounds: msa.refineRounds,
          refine_iters: msa.refineIters,
          seed: parseSeed(msa.seed) ?? 42n, // BigInt: a u64 for the module, no digit lost
          tile: msa.tile,
          kernel: msa.kernel,
        };
        if (msa.matrix) opts.matrix = $state.snapshot(msa.matrix);
        if (!msa.gapsAuto) {
          opts.gap_open = msa.gapOpen;
          opts.gap_extend = msa.gapExtend;
        } else if (!msa.refAuto) {
          opts.ref_gaps = { open: msa.refOpen, extend: msa.refExtend };
        }
        outcome = await orch.call<RunOutcome>('run_msa', {
          inputs: $state.snapshot(usedFiles),
          input_warnings: $state.snapshot(p.warnings),
          records: $state.snapshot(p.records),
          opts,
        });
      }
      elapsed = performance.now() - started;
      runState = 'done';
      tab = 'alignment';
      playbackStep = 0;
      if (outcome.tile_bytes <= autoBundleMax()) void prepareBundle(false);
      else deferredBytes = outcome.tile_bytes;
    } catch (e) {
      elapsed = performance.now() - started;
      if (e instanceof CancelledError || (e instanceof Error && e.message === 'cancelled')) {
        runState = 'cancelled';
      } else {
        runState = 'error';
        runError = e instanceof Error ? e.message : String(e);
      }
    } finally {
      clearInterval(timer);
    }
  }

  async function cancel() {
    if (!orch || runState !== 'running') return;
    runState = 'cancelling';
    await orch.cancel();
    if (runState === 'cancelling') runState = 'cancelled';
    stages = [];
  }

  // ---------- results ----------
  type Tab = 'alignment' | 'playback' | 'tree' | 'identity' | 'plots' | 'text';
  let tab = $state<Tab>('alignment');
  let playbackStep = $state(0);

  let view = $derived.by(() => {
    if (outcome?.kind === 'pairwise') {
      const r = outcome.result;
      const a = r.aligned_a;
      const b = r.aligned_b;
      let match = '';
      for (let k = 0; k < a.length; k++) match += a[k] === '-' || b[k] === '-' ? ' ' : a[k].toUpperCase() === b[k].toUpperCase() ? '|' : '·';
      const ids = r.run_id.replace(/^pair-\w+-/, '');
      const recA = parsed?.records[pairA];
      const recB = parsed?.records[pairB];
      return {
        ids: [recA?.id ?? 'A', recB?.id ?? 'B'],
        rows: [a, b],
        extras: [{ label: 'match', text: match }],
        newick: null as string | null,
        identity: null as { ids: string[]; values: number[][] } | null,
        runs: outcome.runs,
        title: ids,
      };
    }
    if (outcome?.kind === 'msa') {
      const r = outcome.result;
      return {
        ids: r.msa.ids,
        rows: r.msa.rows,
        extras: [
          { label: 'consensus', text: r.consensus },
          { label: 'conservation', bars: r.conservation.map((c) => c[0]) },
        ],
        newick: r.newick,
        // MsaResult.identity is a fraction; the heatmap (and the bundle TSV) use percent
        identity: { ids: r.msa.ids, values: r.identity.map((row) => row.map((v) => v * 100)) },
        runs: outcome.runs,
        title: `${r.msa.ids.length} sequences`,
      };
    }
    if (imported) {
      const al = imported.alignments[0];
      return {
        ids: al?.ids ?? [],
        rows: al?.rows ?? [],
        extras: [],
        newick: imported.newick,
        identity: imported.identity,
        runs: imported.runs,
        title: (imported.manifest as any)?.command ?? 'imported bundle',
      };
    }
    return null;
  });

  let scheme = $derived.by((): Scheme => {
    const alpha = parsed?.alphabet ?? (view ? guessAlphabet(view.rows) : 'protein');
    return alpha === 'protein' ? 'protein' : 'nucleotide';
  });
  function guessAlphabet(rows: string[]) {
    const s = rows.join('').replace(/[-.]/g, '').slice(0, 5000).toUpperCase();
    const nuc = (s.match(/[ACGTUN]/g) ?? []).length;
    return nuc > 0.9 * s.length ? 'dna' : 'protein';
  }

  let treeOrder = $derived.by(() => {
    if (!view?.newick) return null;
    try {
      return leaves(parseNewick(view.newick));
    } catch {
      return null;
    }
  });

  let tabs = $derived.by(() => {
    const t: [Tab, string][] = [['alignment', 'Alignment']];
    if (view?.runs.length) t.push(['playback', 'DP playback']);
    if (view?.newick) t.push(['tree', 'Tree']);
    if (view?.identity) t.push(['identity', 'Identity']);
    if (prepared) t.push(['plots', 'Plots']);
    if (prepared) t.push(['text', task === 'msa' || imported?.kind === 'msa' ? 'CLUSTAL & text' : 'Text files']);
    return t;
  });

  // ---------- bundle ----------
  let prepared = $state.raw<{ name: string; size: number; files: string[] } | null>(null);
  let preparing = $state(false);
  /** Set when the orchestrator crashed or trapped and was replaced. */
  let crashNote = $state<string | null>(null);
  /** Tile bytes of a run whose bundle was not built automatically. */
  let deferredBytes = $state<number | null>(null);
  /** The imported .awb, kept for "Download bundle" (the orchestrator does not keep its bytes). */
  let importedBlob: Blob | null = null;
  let bundleError = $state<string | null>(null);
  let bundleVersion = $state(0);
  let png = $state(false);
  let noInputs = $state(false);
  let clipText = $state.raw<{ name: string; text: string }[] | null>(null);
  let textChoice = $state(0);

  async function prepareBundle(force: boolean) {
    if (!orch || (!outcome && !imported)) return;
    if (prepared && !force) return;
    preparing = true;
    bundleError = null;
    try {
      const timings = outcome?.timings ?? {};
      prepared = await orch.call('prepare_bundle', {
        viewer: viewerBytes(),
        created_utc: utcStamp(),
        command: usedCommand,
        png,
        no_inputs: noInputs,
        bundle_name: `alignwave-${compactStamp()}`,
        timings_ms: timings,
      });
      deferredBytes = null; // built: the deferred notice goes (it stays when the build fails, for a retry)
      bundleVersion++;
      await loadTexts();
    } catch (e) {
      bundleError = e instanceof Error ? e.message : String(e);
      // nothing built (the automatic build after a run, or a build on
      // request): offer "Build bundle" again, as for a deferred bundle
      if (!prepared && outcome) deferredBytes = outcome.tile_bytes;
    } finally {
      preparing = false;
    }
  }

  async function loadTexts() {
    if (!orch || !prepared) return;
    const dec = new TextDecoder();
    const want = prepared.files.filter((f) => /^alignment\/.*\.(aln|sto|fasta|tsv|json)$/.test(f) || f === 'tree/guide_tree.nwk' || f === 'report/summary.json');
    want.sort((x, y) => rank(x) - rank(y) || x.localeCompare(y));
    const out: { name: string; text: string }[] = [];
    for (const f of want) out.push({ name: f, text: dec.decode(await orch.call<Uint8Array>('bundle_file', { rel: f })) });
    clipText = out;
    textChoice = 0;
  }
  const rank = (f: string) => (f.endsWith('.aln') ? 0 : f.endsWith('.sto') ? 1 : f.endsWith('.fasta') ? 2 : 3);

  async function downloadBundle() {
    if (!orch || !prepared) return;
    try {
      if (imported && importedBlob) return download(prepared.name, importedBlob);
      // The orchestrator hands its copy over once; build again for another.
      let bytes = await orch.call<Uint8Array | null>('bundle_bytes');
      if (!bytes) {
        await prepareBundle(true);
        if (!prepared) return;
        bytes = await orch.call<Uint8Array | null>('bundle_bytes');
      }
      if (bytes) download(prepared.name, bytes);
    } catch (e) {
      bundleError = e instanceof Error ? e.message : String(e);
    }
  }

  async function downloadFile(rel: string) {
    if (!orch) return;
    try {
      download(rel.split('/').pop()!, await orch.call<Uint8Array>('bundle_file', { rel }));
    } catch (e) {
      bundleError = e instanceof Error ? e.message : String(e);
    }
  }

  async function importBundle(f: DroppedFile) {
    if (!orch) return;
    if (runState === 'running') await cancel();
    dropError = null;
    try {
      const blob = new Blob([f.bytes as BlobPart], { type: 'application/zip' });
      const b = await orch.call<ImportedBundle>('open_bundle', { bytes: f.bytes, name: f.name });
      outcome = null;
      imported = b;
      runState = 'idle';
      prepared = { name: f.name, size: f.bytes.length, files: b.files };
      deferredBytes = null;
      importedBlob = blob;
      bundleVersion++;
      tab = 'alignment';
      // a tile worker trapped while playback was set up: say so (the pool
      // was replaced; the alignment and files are there, the playback not)
      if (b.crash) crashNote = `${b.crash} ${f.name} opened without DP playback.`;
      await loadTexts();
    } catch (e) {
      dropError = `Cannot open ${f.name}: ${e instanceof Error ? e.message : String(e)}`;
    }
  }

  // ---------- keyboard ----------
  let helpOpen = $state(false);
  let aboutOpen = $state(false);
  function onKey(e: KeyboardEvent) {
    const t = e.target as HTMLElement | null;
    const typing = !!t && (t.tagName === 'INPUT' || t.tagName === 'SELECT' || t.tagName === 'TEXTAREA' || t.isContentEditable);
    if ((e.ctrlKey || e.metaKey) && e.key === 'Enter') {
      e.preventDefault();
      void run();
      return;
    }
    if (e.key === 'Escape') {
      if (helpOpen) helpOpen = false;
      else if (aboutOpen) aboutOpen = false;
      else if (runState === 'running') void cancel();
      return;
    }
    if (typing || e.ctrlKey || e.metaKey || e.altKey) return;
    if (e.key === '?') {
      e.preventDefault();
      helpOpen = !helpOpen;
    } else if (e.key === 't' || e.key === 'T') {
      toggleTheme();
    } else if (e.key === 'o' || e.key === 'O') {
      dropzone?.browse();
    } else if (/^[1-7]$/.test(e.key)) {
      const k = Number(e.key) - 1;
      if (tabs[k]) tab = tabs[k][0];
    }
  }

  // ---------- startup ----------
  onMount(() => {
    const mq = typeof matchMedia === 'function' ? matchMedia('(prefers-color-scheme: dark)') : null;
    const onMq = () => (systemDark = !!mq?.matches);
    mq?.addEventListener('change', onMq);
    void start();
    return () => mq?.removeEventListener('change', onMq);
  });

  async function start() {
    try {
      const c = await capabilities();
      caps = c;
      if (!c.workers) throw new Error('This browser cannot run Web Workers, which alignwave needs.');
      if (!c.simd) throw new Error('This browser does not support WebAssembly SIMD, which alignwave needs. Use a current Chrome, Firefox or Safari.');
      maybeLoadCoiShim(c);
      const module = await compileModule();
      const o = new Orchestrator(module, c.limited);
      o.onProgress = onProgress;
      o.onStatus = (s) => (workers = s.workers);
      o.onCrash = (m) => {
        crashNote = m;
        // The results lived in the replaced worker (or the ended session):
        // drop them, so nothing on screen offers playback or a download
        // that can no longer be served.
        outcome = null;
        imported = null;
        prepared = null;
        deferredBytes = null;
        importedBlob = null;
        clipText = null;
        bundleError = null;
        if (runState === 'running' || runState === 'cancelling') {
          runError = m;
          runState = 'error';
        }
      };
      info = await o.boot();
      orch = o;
      bootState = 'ready';
      (window as any).__aw = { orch: o, info, caps: c };
      await loadServedBundle();
    } catch (e) {
      bootState = 'error';
      bootError = e instanceof Error ? e.message : String(e);
    }
  }

  /** `alignwave serve BUNDLE` / `alignwave view` serve the bundle next to the page. */
  async function loadServedBundle() {
    const local = location.hostname === '127.0.0.1' || location.hostname === 'localhost';
    if (!local || !location.protocol.startsWith('http')) return;
    try {
      const r = await fetch('bundle.awb', { cache: 'no-store' });
      if (!r.ok) return;
      const bytes = new Uint8Array(await r.arrayBuffer());
      // a zip (PK\x03\x04), and only while the user has not started anything
      const zip = bytes.length > 4 && bytes[0] === 0x50 && bytes[1] === 0x4b && bytes[2] === 3 && bytes[3] === 4;
      if (!zip || inputs.length || runState !== 'idle' || imported) return;
      await importBundle({ name: 'bundle.awb', bytes });
    } catch {
      /* no bundle served */
    }
  }

  let summary = $derived.by(() => {
    if (outcome?.kind === 'pairwise') {
      const r = outcome.result;
      return [
        ['Score', formatScore(r.score), 'score'],
        ['Length', formatCount(r.stats.length), 'length'],
        ['Identity', `${r.stats.identity_pct.toFixed(2)} %`, 'identity'],
        ['Similarity', `${r.stats.similarity_pct.toFixed(2)} %`, 'similarity'],
        ['Gaps', `${formatCount(r.stats.gaps)} in ${formatCount(r.stats.gap_opens)} runs`, 'gaps'],
      ];
    }
    if (outcome?.kind === 'msa') {
      const r = outcome.result;
      const best = r.builder_scores.find(([b]) => b === r.chosen);
      return [
        ['Sequences', String(r.msa.ids.length), 'nseq'],
        ['Columns', formatCount(r.msa.rows[0]?.length ?? 0), 'columns'],
        ['Builder', r.chosen, 'builder'],
        ['SP score', best ? formatScore(r.refine_trace.length ? r.refine_trace[r.refine_trace.length - 1] / 4 : best[1] / 4) : '–', 'sp'],
        ['Gaps', `${r.gaps.open} / ${r.gaps.extend}${r.grid ? ' (grid search)' : ''}`, 'msa-gaps'],
      ];
    }
    if (imported) {
      const s = imported.summary as Record<string, any> | null;
      const out: string[][] = [['Bundle', prepared?.name ?? '', 'bundle']];
      if (s?.kind === 'msa') {
        out.push(['Sequences', String(s.sequences), 'nseq'], ['Columns', formatCount(s.columns), 'columns'], ['Builder', String(s.chosen_builder), 'builder'], ['SP score', formatScore(s.sp_score), 'sp']);
      } else if (imported.stats) {
        const lines = imported.stats.trim().split('\n');
        const head = lines[0].split('\t');
        const row = (lines[1] ?? '').split('\t');
        const get = (k: string) => row[head.indexOf(k)] ?? '';
        out.push(['Score', get('score'), 'score'], ['Length', get('length'), 'length'], ['Identity', `${Number(get('identity_pct')).toFixed(2)} %`, 'identity']);
      }
      return out;
    }
    return [];
  });
</script>

<svelte:window onkeydown={onKey} />

<div class="app">
  <header>
    <div class="brand">
      <svg viewBox="0 0 32 32" width="26" height="26" aria-hidden="true"><rect width="32" height="32" rx="7" fill="var(--accent)" /><path d="M5 21c4-10 7-10 11 0s7 10 11 0" stroke="var(--accent-ink)" stroke-width="3" fill="none" stroke-linecap="round" /></svg>
      <h1>alignwave</h1>
      {#if info}<span class="pill" title="Library version">v{info.version}</span>{/if}
    </div>
    <span class="tagline muted">Pairwise and multiple sequence alignment, in your browser. Nothing is uploaded.</span>
    <div class="actions">
      <button class="ghost icon" onclick={toggleTheme} aria-label="Switch to {theme === 'dark' ? 'light' : 'dark'} theme (T)" title="Theme (T)" data-testid="theme-toggle">
        {theme === 'dark' ? '☀' : '☾'}
      </button>
      <button class="ghost icon" onclick={() => (aboutOpen = true)} aria-label="About alignwave" title="About" data-testid="about-button">ⓘ</button>
      <button class="ghost icon" onclick={() => (helpOpen = true)} aria-label="Keyboard shortcuts (?)" title="Keyboard shortcuts (?)" data-testid="help-button">?</button>
    </div>
  </header>

  {#if crashNote}
    <div class="banner-wrap">
      <Banner kind="error" testid="worker-restarted" ondismiss={() => (crashNote = null)}>
        <strong>The workers were restarted.</strong>
        <span class="small"> {crashNote}</span>
      </Banner>
    </div>
  {/if}

  {#if limited && !bannerDismissed && bootState !== 'loading'}
    <div class="banner-wrap">
      <Banner kind="warn" testid="limited-banner" ondismiss={() => (bannerDismissed = true)}>
        <strong>Limited mode: open with <code>alignwave serve</code> for large runs.</strong>
        <span class="small"> One worker, tiles kept in memory{caps?.reasons.length ? ` (${caps.reasons.join('; ')})` : ''}.</span>
      </Banner>
    </div>
  {/if}

  {#if bootState === 'loading'}
    <div class="center">
      <div class="loading card" data-testid="boot-loading">
        <span class="spinner" aria-hidden="true"></span>
        <div>
          <strong>Starting alignwave…</strong>
          <p class="muted small">Loading the alignment engine into its workers.</p>
        </div>
      </div>
    </div>
  {:else if bootState === 'error'}
    <div class="center">
      <div class="boot-error">
        <Banner kind="error" title="alignwave cannot start here" testid="boot-error">{bootError}</Banner>
      </div>
    </div>
  {:else}
    <main>
      <aside class="side">
        <div class="card pad">
          <DropZone
            bind:this={dropzone}
            compact={inputs.length > 0 || !!imported}
            disabled={runState === 'running' || runState === 'cancelling'}
            onfiles={setInputs}
            onbundle={importBundle}
            onerror={(m) => (dropError = m)}
          />
          {#if dropError}<div class="gap"><Banner kind="error" testid="drop-error" ondismiss={() => (dropError = null)}>{dropError}</Banner></div>{/if}
          {#if parseError}
            <div class="gap"><Banner kind="error" title="Cannot read the inputs" testid="parse-error">{parseError}</Banner></div>
          {/if}
          {#if parsed}
            <div class="gap"><SequenceList {parsed} {task} bind:pairA bind:pairB /></div>
          {/if}
        </div>

        {#if parsed}
          <div class="card pad">
            <OptionsPanel
              bind:task
              canPairwise={parsed.records.length >= 2}
              canMsa={parsed.records.length >= 2}
              alphabet={parsed.alphabet}
              bind:pair
              bind:msa
              {library}
              {refGaps}
              disabled={runState === 'running' || runState === 'cancelling'}
            />
          </div>
        {/if}

        {#if inputs.length}
          <div class="card pad">
            {#if sizeWarning}<div class="gap-b"><Banner kind="warn" testid="size-warning">{sizeWarning}</Banner></div>{/if}
            <RunPanel
              state={runState}
              {stages}
              {elapsed}
              error={runError}
              {blocked}
              runLabel={task === 'pairwise' ? 'Align pair' : 'Run MSA'}
              onrun={run}
              oncancel={cancel}
            />
          </div>
        {/if}
      </aside>

      <section class="results">
        {#if !view}
          <div class="empty card" data-testid="empty-state">
            {#if runState === 'running' || runState === 'cancelling'}
              <span class="spinner big" aria-hidden="true"></span>
              <h2>Aligning…</h2>
              <p class="muted">The DP runs in {workers > 0 ? `${workers} tile workers` : 'a worker'}; this page stays responsive. Press <kbd>Esc</kbd> to cancel.</p>
            {:else}
              <svg viewBox="0 0 120 70" width="120" aria-hidden="true" class="art">
                <g fill="none" stroke-width="3" stroke-linecap="round">
                  <path d="M6 20h108" stroke="var(--border)" />
                  <path d="M6 36h108" stroke="var(--border)" />
                  <path d="M6 52h108" stroke="var(--border)" />
                  <path d="M10 20h16M34 20h22M66 20h30" stroke="var(--accent)" />
                  <path d="M10 36h26M44 36h12M66 36h40" stroke="var(--res-pos)" />
                  <path d="M18 52h38M66 52h18M92 52h14" stroke="var(--res-pol)" />
                </g>
              </svg>
              <h2>No results yet</h2>
              <p class="muted">
                {#if !inputs.length}Drop FASTA files on the left (or try an example), choose options, then run.{:else if runState === 'cancelled'}The run was cancelled. Change the options or run again.{:else if runState === 'error'}The run failed; the message is on the left.{:else}Check the options and press <strong>{task === 'pairwise' ? 'Align pair' : 'Run MSA'}</strong>.{/if}
              </p>
              <p class="muted small">Or drop a <code>.awb</code> bundle written by the CLI to view it.</p>
            {/if}
          </div>
        {:else}
          <div class="summary card" data-testid="summary">
            <div class="sum-head">
              <h2 class="mono title" title={view.title}>{view.title}</h2>
              {#if outcome}
                <span class="pill">{outcome.result.kernel}</span>
                <span class="pill">{formatMs(elapsed)}</span>
              {:else if imported}
                <span class="pill accent">imported</span>
              {/if}
            </div>
            <dl class="stats">
              {#each summary as [k, v, id]}
                <div><dt>{k}</dt><dd data-testid="stat-{id}">{v}</dd></div>
              {/each}
            </dl>
            {#if outcome?.kind === 'pairwise' && outcome.note}<p class="muted small">{outcome.note}</p>{/if}
            {#if outcome?.kind === 'msa'}
              <p class="muted small">
                SP by builder: {outcome.result.builder_scores.map(([b, s]) => `${b} ${formatScore(s / 4)}`).join(' · ')}
                {#if outcome.result.refine_trace.length} · refinement {outcome.result.refine_trace.map((x) => formatScore(x / 4)).join(' → ')}{/if}
              </p>
            {/if}
            {#if outcome && outcome.result.warnings.length}
              <Banner kind="info" title="Notes from the run">
                <ul class="notes">{#each outcome.result.warnings as w}<li><code>{w.code}</code> {w.message}</li>{/each}</ul>
              </Banner>
            {/if}
            {#if usedCommand && outcome}
              <p class="cmd small"><span class="muted">CLI equivalent:</span> <code data-testid="cli-command">{usedCommand}</code></p>
              {#if commandNote}<p class="muted small" data-testid="cli-note">{commandNote}</p>{/if}
            {/if}
          </div>

          <div class="tabs" role="tablist" aria-label="Results">
            {#each tabs as [id, label], k}
              <button class={[(tab === id) && 'on']} role="tab" aria-selected={tab === id} onclick={() => (tab = id)} data-testid="tab-{id}" title="{label} ({k + 1})">
                {label}
              </button>
            {/each}
          </div>

          <div class="panel card pad">
            {#if tab === 'alignment'}
              {#if view.rows.length}
                <AlignmentView ids={view.ids} rows={view.rows} {scheme} extras={view.extras} {themeKey} />
              {:else}
                <p class="muted">This bundle has no alignment.</p>
              {/if}
            {:else if tab === 'playback' && orch && view.runs.length}
              <DpPlayback runs={view.runs as PlaybackRun[]} {orch} active={tab === 'playback' && !helpOpen && !aboutOpen} {themeKey} bind:selected={playbackStep} />
            {:else if tab === 'tree' && view.newick}
              <TreeView newick={view.newick} />
            {:else if tab === 'identity' && view.identity}
              <IdentityHeatmap ids={view.identity.ids} values={view.identity.values} order={treeOrder} />
            {:else if tab === 'plots' && orch && prepared}
              <PlotGallery {orch} files={prepared.files} version={bundleVersion} />
            {:else if tab === 'text'}
              {#if clipText?.length}
                <div class="texts" data-testid="text-files">
                  <div class="row">
                    <select bind:value={textChoice} aria-label="File">
                      {#each clipText as t, k}<option value={k}>{t.name}</option>{/each}
                    </select>
                    <button onclick={() => navigator.clipboard?.writeText(clipText![textChoice].text)}>Copy</button>
                    <button onclick={() => downloadFile(clipText![textChoice].name)}>Download</button>
                  </div>
                  <pre class="mono" data-testid="text-content" data-file={clipText[textChoice]?.name}>{clipText[textChoice]?.text}</pre>
                </div>
              {:else}
                <p class="muted">Building the files…</p>
              {/if}
            {/if}
          </div>

          <ExportBar
            {prepared}
            {preparing}
            deferred={deferredBytes}
            error={bundleError}
            imported={!!imported}
            bind:png
            bind:noInputs
            ondownload={downloadBundle}
            onfile={downloadFile}
            onimport={async (f) => importBundle({ name: f.name, bytes: new Uint8Array(await f.arrayBuffer()) })}
            onrebuild={() => prepared && prepareBundle(true)}
            onbuild={() => prepareBundle(true)}
          />
        {/if}
      </section>
    </main>
  {/if}

  <footer class="muted small">
    <span data-testid="status-workers" data-workers={workers}>
      {#if info}
        Kernel <code>{info.kernel}</code> · {limited ? '1 worker (limited mode)' : `${workers || info.poolSize} tile workers`} · tiles in {info.storage === 'opfs' ? 'OPFS' : 'memory'}
      {:else}
        …
      {/if}
    </span>
    <span>Press <kbd>?</kbd> for keyboard shortcuts</span>
  </footer>
</div>

<ShortcutsOverlay bind:open={helpOpen} />
<AboutDialog bind:open={aboutOpen} {info} />

<style>
  .app {
    min-height: 100vh;
    display: flex;
    flex-direction: column;
  }
  header {
    display: flex;
    align-items: center;
    gap: 1rem;
    padding: 0.7rem 1.2rem;
    border-bottom: 1px solid var(--border);
    background: var(--surface);
    position: sticky;
    top: 0;
    z-index: 10;
  }
  .brand {
    display: flex;
    align-items: center;
    gap: 0.55rem;
  }
  h1 {
    font-size: 1.15rem;
  }
  .tagline {
    font-size: 0.85rem;
    flex: 1;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }
  .actions {
    display: flex;
    gap: 0.2rem;
  }
  .actions button {
    font-size: 1.05rem;
    width: 2.2rem;
    height: 2.2rem;
  }
  .banner-wrap {
    padding: 0.7rem 1.2rem 0;
  }
  main {
    flex: 1;
    display: grid;
    grid-template-columns: minmax(340px, 430px) minmax(0, 1fr);
    gap: 1rem;
    padding: 1rem 1.2rem;
    align-items: start;
  }
  @media (max-width: 960px) {
    main {
      grid-template-columns: 1fr;
    }
  }
  .side {
    display: flex;
    flex-direction: column;
    gap: 1rem;
  }
  .pad {
    padding: 0.9rem 1rem;
  }
  .gap {
    margin-top: 0.7rem;
  }
  .gap-b {
    margin-bottom: 0.7rem;
  }
  .results {
    display: flex;
    flex-direction: column;
    gap: 0.8rem;
    min-width: 0;
  }
  .empty {
    display: flex;
    flex-direction: column;
    align-items: center;
    text-align: center;
    gap: 0.4rem;
    padding: 3.5rem 1.5rem;
  }
  .empty p {
    margin: 0;
    max-width: 34rem;
  }
  .art {
    margin-bottom: 0.4rem;
  }
  .summary {
    padding: 0.85rem 1rem;
    display: flex;
    flex-direction: column;
    gap: 0.5rem;
  }
  .sum-head {
    display: flex;
    align-items: center;
    gap: 0.5rem;
    min-width: 0;
  }
  .title {
    font-size: 0.95rem;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
    min-width: 0;
  }
  .stats {
    display: flex;
    flex-wrap: wrap;
    gap: 0.4rem 1.8rem;
    margin: 0;
  }
  .stats dt {
    font-size: 0.75rem;
    color: var(--text-3);
    text-transform: uppercase;
    letter-spacing: 0.04em;
  }
  .stats dd {
    margin: 0;
    font-size: 1.15rem;
    font-weight: 650;
    font-variant-numeric: tabular-nums;
  }
  .cmd {
    margin: 0;
    overflow-wrap: anywhere;
  }
  .notes {
    margin: 0.2rem 0 0;
    padding-left: 1.1rem;
  }
  .tabs {
    display: flex;
    gap: 0.25rem;
    border-bottom: 1px solid var(--border);
    flex-wrap: wrap;
  }
  .tabs button {
    border: 0;
    border-bottom: 2px solid transparent;
    border-radius: 0;
    background: none;
    padding: 0.45rem 0.85rem;
    color: var(--text-2);
  }
  .tabs button.on {
    color: var(--accent);
    border-bottom-color: var(--accent);
    font-weight: 600;
  }
  .tabs button:hover:not(:disabled) {
    background: var(--surface-2);
  }
  .panel {
    min-width: 0;
  }
  .texts pre {
    margin-top: 0.6rem;
    max-height: 60vh;
    overflow: auto;
    background: var(--surface-2);
    padding: 0.8rem;
    border-radius: var(--radius-sm);
    font-size: 0.8rem;
    line-height: 1.35;
  }
  .center {
    flex: 1;
    display: grid;
    place-items: center;
    padding: 2rem;
  }
  .loading {
    display: flex;
    gap: 1rem;
    align-items: center;
    padding: 1.2rem 1.5rem;
  }
  .loading p {
    margin: 0.2rem 0 0;
  }
  .boot-error {
    max-width: 40rem;
  }
  .spinner {
    width: 1.4rem;
    height: 1.4rem;
    border: 3px solid var(--border);
    border-top-color: var(--accent);
    border-radius: 50%;
    animation: spin 0.8s linear infinite;
    flex: none;
  }
  .spinner.big {
    width: 2.2rem;
    height: 2.2rem;
  }
  @keyframes spin {
    to {
      transform: rotate(360deg);
    }
  }
  footer {
    display: flex;
    justify-content: space-between;
    gap: 1rem;
    flex-wrap: wrap;
    padding: 0.6rem 1.2rem 1rem;
  }
</style>
