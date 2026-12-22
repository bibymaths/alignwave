<script lang="ts">
  let { open = $bindable(false) }: { open?: boolean } = $props();
  let dialog: HTMLDivElement | undefined = $state();

  $effect(() => {
    if (open) dialog?.focus();
  });

  const groups: [string, [string[], string][]][] = [
    [
      'Anywhere',
      [
        [['?'], 'Show or hide this help'],
        [['Ctrl', 'Enter'], 'Run'],
        [['Esc'], 'Cancel the run, close dialogs'],
        [['T'], 'Switch light / dark theme'],
        [['O'], 'Open FASTA or .awb files'],
      ],
    ],
    [
      'Results',
      [
        [['1', '–', '7'], 'Switch result tab'],
      ],
    ],
    [
      'DP playback',
      [
        [['Space'], 'Play / pause'],
        [['←', '→'], 'Step back / forward'],
        [['Shift', '←', '→'], 'Step 10'],
        [['Home', 'End'], 'First / last step'],
        [['−', '+'], 'Slower / faster'],
        [['Z', 'X'], 'Zoom in / out'],
        [['F'], 'Fit the matrix'],
        [['C'], 'Zoom to cell level at the current cell'],
        [['[', ']'], 'Previous / next merge step (MSA)'],
      ],
    ],
  ];
</script>

{#if open}
  <div class="backdrop" role="presentation" onclick={() => (open = false)}></div>
  <div
    class="dialog card"
    role="dialog"
    aria-modal="true"
    aria-label="Keyboard shortcuts"
    tabindex="-1"
    bind:this={dialog}
    data-testid="shortcuts"
    onkeydown={(e) => {
      if (e.key === 'Escape') {
        e.stopPropagation();
        open = false;
      }
    }}
  >
    <div class="head">
      <h2>Keyboard shortcuts</h2>
      <button class="ghost icon" aria-label="Close" onclick={() => (open = false)}>×</button>
    </div>
    <div class="groups">
      {#each groups as [g, items]}
        <section>
          <h3>{g}</h3>
          <dl>
            {#each items as [keys, what]}
              <dt>
                {#each keys as k, i}{#if k === '–'}<span class="muted"> – </span>{:else}<kbd>{k}</kbd>{/if}{#if i < keys.length - 1 && keys[i + 1] !== '–' && k !== '–'}&thinsp;{/if}{/each}
              </dt>
              <dd>{what}</dd>
            {/each}
          </dl>
        </section>
      {/each}
    </div>
    <p class="muted small">Shortcuts are off while you type in a field.</p>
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
    top: 8vh;
    left: 50%;
    transform: translateX(-50%);
    width: min(720px, 94vw);
    max-height: 84vh;
    overflow: auto;
    padding: 1.1rem 1.3rem;
  }
  .head {
    display: flex;
    justify-content: space-between;
    align-items: center;
    margin-bottom: 0.6rem;
  }
  .groups {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(280px, 1fr));
    gap: 1rem 1.6rem;
  }
  h3 {
    color: var(--text-2);
    margin-bottom: 0.4rem;
  }
  dl {
    display: grid;
    grid-template-columns: max-content 1fr;
    gap: 0.35rem 0.8rem;
    margin: 0;
    font-size: 0.88rem;
  }
  dt {
    white-space: nowrap;
  }
  dd {
    margin: 0;
    color: var(--text-2);
  }
</style>
