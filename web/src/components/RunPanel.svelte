<script lang="ts">
  import { formatMs } from '../lib/format';
  import type { Stage } from '../lib/types';
  import Banner from './Banner.svelte';

  let {
    state,
    stages,
    elapsed,
    error,
    blocked,
    runLabel,
    onrun,
    oncancel,
  }: {
    state: 'idle' | 'running' | 'cancelling' | 'done' | 'error' | 'cancelled';
    stages: Stage[];
    elapsed: number;
    error: string | null;
    blocked: string | null;
    runLabel: string;
    onrun: () => void;
    oncancel: () => void;
  } = $props();

  let busy = $derived(state === 'running' || state === 'cancelling');
  let current = $derived([...stages].reverse().find((s) => !s.ended) ?? stages[stages.length - 1]);
</script>

<section class="run" data-testid="run-panel">
  <div class="row">
    {#if busy}
      <button class="danger" onclick={oncancel} disabled={state === 'cancelling'} data-testid="cancel-button">
        {state === 'cancelling' ? 'Cancelling…' : 'Cancel'}
      </button>
    {:else}
      <button class="primary run-btn" onclick={onrun} disabled={!!blocked} data-testid="run-button" title={blocked ?? 'Ctrl+Enter'}>
        ▶ {runLabel}
      </button>
    {/if}
    <span class="status" data-testid="run-status" data-state={state} aria-live="polite">
      {#if state === 'running'}
        <span class="spinner" aria-hidden="true"></span> Running · {formatMs(elapsed)}
      {:else if state === 'cancelling'}
        Stopping workers…
      {:else if state === 'done'}
        <span class="ok">✓</span> Done in {formatMs(elapsed)}
      {:else if state === 'cancelled'}
        Cancelled. Ready.
      {:else if state === 'error'}
        Failed
      {:else if blocked}
        <span class="muted">{blocked}</span>
      {:else}
        <span class="muted">Ready · <kbd>Ctrl</kbd> <kbd>Enter</kbd></span>
      {/if}
    </span>
  </div>

  {#if busy && stages.length}
    <div class="stages" data-testid="progress">
      {#each stages.slice(-4) as s (s.id + s.label)}
        <div class={['stage', (s.ended) && 'ended', (s === current) && 'current']}>
          <div class="label">
            <span>{s.label}</span>
            {#if s.total}<span class="muted mono">{Math.min(s.done, s.total)}/{s.total}</span>{/if}
          </div>
          <div class={['bar', (!s.total && !s.ended) && 'indet']}>
            <div class="fill" style:width={s.ended ? '100%' : s.total ? `${Math.min(100, (100 * s.done) / s.total)}%` : '35%'}></div>
          </div>
        </div>
      {/each}
    </div>
  {/if}

  {#if state === 'error' && error}
    <Banner kind="error" title="The run failed" testid="run-error">{error}</Banner>
  {/if}
</section>

<style>
  .run {
    display: flex;
    flex-direction: column;
    gap: 0.6rem;
  }
  .run-btn {
    min-width: 8rem;
  }
  .status {
    font-size: 0.86rem;
    display: inline-flex;
    gap: 0.4rem;
    align-items: center;
  }
  .ok {
    color: var(--ok);
    font-weight: 700;
  }
  .spinner {
    width: 0.9rem;
    height: 0.9rem;
    border: 2px solid var(--border);
    border-top-color: var(--accent);
    border-radius: 50%;
    animation: spin 0.8s linear infinite;
  }
  @keyframes spin {
    to {
      transform: rotate(360deg);
    }
  }
  .stages {
    display: flex;
    flex-direction: column;
    gap: 0.45rem;
  }
  .stage .label {
    display: flex;
    justify-content: space-between;
    gap: 0.5rem;
    font-size: 0.8rem;
    color: var(--text-2);
  }
  .stage.ended .label {
    color: var(--text-3);
  }
  .stage .label span:first-child {
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }
  .bar {
    height: 6px;
    border-radius: 3px;
    background: var(--surface-3);
    overflow: hidden;
    margin-top: 0.15rem;
  }
  .fill {
    height: 100%;
    background: var(--accent);
    transition: width 0.15s;
  }
  .ended .fill {
    background: var(--text-3);
  }
  .indet .fill {
    animation: slide 1.2s ease-in-out infinite;
  }
  @keyframes slide {
    from {
      transform: translateX(-100%);
    }
    to {
      transform: translateX(300%);
    }
  }
</style>
