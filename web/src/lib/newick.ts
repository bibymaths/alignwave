// A small Newick reader for the tree view: names (plain or 'quoted', with
// '' for a quote), branch lengths, nested groups.

export interface TreeNode {
  name: string;
  length: number;
  children: TreeNode[];
}

export function parseNewick(text: string): TreeNode {
  let k = 0;
  const s = text.trim();
  const ws = () => {
    while (k < s.length && /\s/.test(s[k])) k++;
  };
  const name = (): string => {
    ws();
    if (s[k] === "'") {
      k++;
      let out = '';
      while (k < s.length) {
        if (s[k] === "'") {
          if (s[k + 1] === "'") {
            out += "'";
            k += 2;
            continue;
          }
          k++;
          break;
        }
        out += s[k++];
      }
      return out;
    }
    let out = '';
    while (k < s.length && !/[(),:;\s]/.test(s[k])) out += s[k++];
    return out;
  };
  const node = (): TreeNode => {
    ws();
    const n: TreeNode = { name: '', length: 0, children: [] };
    if (s[k] === '(') {
      k++;
      for (;;) {
        n.children.push(node());
        ws();
        if (s[k] === ',') {
          k++;
          continue;
        }
        if (s[k] === ')') {
          k++;
          break;
        }
        throw new Error(`Newick: unexpected '${s[k] ?? 'end'}' at ${k}`);
      }
    }
    n.name = name();
    ws();
    if (s[k] === ':') {
      k++;
      ws();
      const m = /^[-+0-9.eE]+/.exec(s.slice(k));
      if (m) {
        n.length = Number(m[0]);
        k += m[0].length;
      }
    }
    return n;
  };
  const root = node();
  ws();
  if (s[k] === ';') k++;
  return root;
}

export function leaves(n: TreeNode): string[] {
  return n.children.length ? n.children.flatMap(leaves) : [n.name];
}
