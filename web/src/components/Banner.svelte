<script lang="ts">
  import type { Snippet } from 'svelte';

  let {
    kind = 'info',
    title = '',
    testid = undefined,
    ondismiss = undefined,
    children,
  }: {
    kind?: 'info' | 'warn' | 'error';
    title?: string;
    testid?: string;
    ondismiss?: () => void;
    children?: Snippet;
  } = $props();
</script>

<div class="banner {kind}" role={kind === 'error' ? 'alert' : 'status'} data-testid={testid}>
  <span class="icon" aria-hidden="true">{kind === 'error' ? '!' : kind === 'warn' ? '!' : 'i'}</span>
  <div class="body">
    {#if title}<strong>{title}</strong>{/if}
    {#if children}<div class="text">{@render children()}</div>{/if}
  </div>
  {#if ondismiss}
    <button class="ghost icon close" aria-label="Dismiss" onclick={ondismiss}>×</button>
  {/if}
</div>

<style>
  .banner {
    display: flex;
    gap: 0.7rem;
    align-items: flex-start;
    padding: 0.65rem 0.85rem;
    border-radius: var(--radius-sm);
    border: 1px solid;
    border-left-width: 4px;
    font-size: 0.88rem;
  }
  .info {
    background: var(--info-bg);
    border-color: var(--info-border);
    color: var(--info-text);
  }
  .warn {
    background: var(--warn-bg);
    border-color: var(--warn-border);
    color: var(--warn-text);
  }
  .error {
    background: var(--err-bg);
    border-color: var(--err-border);
    color: var(--err-text);
  }
  .icon {
    flex: none;
    display: inline-grid;
    place-items: center;
    width: 1.35rem;
    height: 1.35rem;
    border-radius: 50%;
    font-weight: 700;
    font-size: 0.8rem;
    border: 1.5px solid currentColor;
  }
  .body {
    flex: 1;
    min-width: 0;
  }
  .text {
    overflow-wrap: anywhere;
  }
  strong + .text {
    margin-top: 0.15rem;
  }
  .close {
    color: inherit;
    font-size: 1.1rem;
    line-height: 1;
  }
</style>
