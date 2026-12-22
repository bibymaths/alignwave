//! Guide trees: UPGMA and neighbour joining.

use super::NEED_TWO;
use crate::{AwError, Result};

/// Tree construction method.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TreeMethod {
    /// Unweighted pair group method with arithmetic mean (ultrametric).
    Upgma,
    /// Saitou–Nei neighbour joining, rooted on the last join.
    Nj,
}

/// One node of a [`Tree`]: a leaf (`leaf = Some(taxon)`) or an internal
/// node (`children = Some((left, right))`, node indices).
#[derive(Debug, Clone, PartialEq)]
pub struct TreeNode {
    pub children: Option<(usize, usize)>,
    pub leaf: Option<usize>,
    /// Length of the edge to the parent (0 for the root).
    pub branch_len: f64,
}

/// A rooted binary tree over `n` taxa with `2n − 1` nodes: nodes `0..n` are
/// the leaves (node `k` is taxon `k`), nodes `n..2n−1` the internal nodes in
/// merge order, so children always come before parents and the last node
/// is the root.
#[derive(Debug, Clone, PartialEq)]
pub struct Tree {
    pub nodes: Vec<TreeNode>,
}

impl Tree {
    /// Index of the root node (the last one).
    pub fn root(&self) -> usize {
        self.nodes.len() - 1
    }

    /// Internal nodes with children before parents, in merge order (the
    /// order [`build_tree`] created them, i.e. ascending node index). This is
    /// a valid order for progressive alignment but not necessarily a DFS
    /// post-order of the tree.
    pub fn merge_order(&self) -> Vec<usize> {
        (0..self.nodes.len())
            .filter(|&k| self.nodes[k].children.is_some())
            .collect()
    }

    /// Newick text: leaves named `ids[taxon]`, every non-root node followed by
    /// `:<branch_len>` formatted `{:.6}`, ending in `;`. An id containing
    /// whitespace or one of `()[]':;,` is single-quoted, with `'` doubled.
    /// Panics if `ids` has fewer entries than there are taxa.
    pub fn to_newick(&self, ids: &[String]) -> String {
        let mut out = String::new();
        // Iterative DFS (a caterpillar tree is as deep as it has taxa).
        enum Step {
            Enter(usize),
            Comma,
            Close(usize),
        }
        let root = self.root();
        let mut stack = vec![Step::Enter(root)];
        while let Some(s) = stack.pop() {
            match s {
                Step::Enter(k) => match (self.nodes[k].children, self.nodes[k].leaf) {
                    (Some((l, r)), _) => {
                        out.push('(');
                        stack.push(Step::Close(k));
                        stack.push(Step::Enter(r));
                        stack.push(Step::Comma);
                        stack.push(Step::Enter(l));
                    }
                    (None, Some(t)) => {
                        push_label(&mut out, &ids[t]);
                        self.push_len(&mut out, k, root);
                    }
                    (None, None) => {}
                },
                Step::Comma => out.push(','),
                Step::Close(k) => {
                    out.push(')');
                    self.push_len(&mut out, k, root);
                }
            }
        }
        out.push(';');
        out
    }

    fn push_len(&self, out: &mut String, k: usize, root: usize) {
        if k != root {
            out.push_str(&format!(":{:.6}", self.nodes[k].branch_len));
        }
    }
}

fn push_label(out: &mut String, id: &str) {
    let special = |c: char| c.is_whitespace() || "()[]':;,".contains(c);
    if id.chars().any(special) {
        out.push('\'');
        out.push_str(&id.replace('\'', "''"));
        out.push('\'');
    } else {
        out.push_str(id);
    }
}

/// Build a guide tree from the distance matrix `d` (square, finite).
///
/// Returns a `Result` (the brief's signature returns `Tree`):
/// `InvalidInput("msa needs at least 2 sequences")` with fewer than 2 taxa;
/// [`AwError::InvalidInput`] for a non-square matrix or a non-finite or
/// negative entry (any entry, both triangles are checked).
/// Only the upper triangle `d[i][j]`, `i < j`, is read.
///
/// - [`TreeMethod::Upgma`]: repeatedly merges the closest pair of clusters
///   at height `d / 2`; the new cluster's distance to `k` is the
///   size-weighted mean of its two parts' distances. Branch length = parent
///   height − child height. Follows upstream SequenceMSAligner's
///   `buildUPGMATree` (`src/main.cpp` at c56be4d, lines 2423–2485): merge
///   at `d / 2` (line 2452) and the size-weighted update with the sizes
///   before the merge (lines 2458–2473). Two deliberate differences:
///   upstream labels both children with `d / 2`, which is the height, not
///   the edge length, once a child is itself a cluster; and upstream's heap
///   breaks distance ties arbitrarily, while this picks the lowest pair.
/// - [`TreeMethod::Nj`]: Saitou & Nei (1987). With `r` active nodes it joins
///   the pair minimising `Q(i, j) = (r − 2) d(i, j) − R_i − R_j`; the
///   branch lengths are `d(i, j) / 2 + (R_i − R_j) / (2 (r − 2))` and the
///   rest of `d(i, j)`; the new node's distance to `k` is
///   `(d(i, k) + d(j, k) − d(i, j)) / 2`. The last two nodes are joined at
///   the root, each with half their distance. Negative branch lengths
///   (non-additive input) are clamped to 0; the distances passed on to
///   later joins use the unclamped values.
///
/// Ties: UPGMA merges the lowest `(i, j)` node-index pair among the closest
/// ones; NJ takes the lowest pair by `Q`, then the lowest `(i, j)`
/// node-index pair. Both are deterministic. Internal node `n + k` is the
/// `k`-th merge. Its children `(left, right)` are ordered by their smallest
/// taxon, so the textbook UPGMA example prints as `(((0,1),2),3);`.
pub fn build_tree(d: &[Vec<f64>], method: TreeMethod) -> Result<Tree> {
    let n = d.len();
    if n < 2 {
        return Err(AwError::InvalidInput(NEED_TWO.into()));
    }
    for (i, row) in d.iter().enumerate() {
        if row.len() != n {
            return Err(AwError::InvalidInput(format!(
                "distance matrix row {i} has {} entries, expected {n}",
                row.len()
            )));
        }
        if let Some(j) = row.iter().position(|x| !x.is_finite()) {
            return Err(AwError::InvalidInput(format!(
                "distance matrix entry ({i}, {j}) is not finite"
            )));
        }
        if let Some(j) = row.iter().position(|&x| x < 0.0) {
            return Err(AwError::InvalidInput(format!(
                "distance matrix entry ({i}, {j}) is negative"
            )));
        }
    }
    Ok(match method {
        TreeMethod::Upgma => upgma(d),
        TreeMethod::Nj => nj(d),
    })
}

/// Working state shared by both methods: `n` slots, each holding one active
/// node; slot distances in `dist` (upper triangle by slot, both halves kept).
struct Work {
    nodes: Vec<TreeNode>,
    /// Node held by each slot; `None` once merged away.
    slot_node: Vec<Option<usize>>,
    dist: Vec<Vec<f64>>,
}

impl Work {
    fn new(d: &[Vec<f64>]) -> Work {
        let n = d.len();
        let mut dist = vec![vec![0.0; n]; n];
        for i in 0..n {
            for j in i + 1..n {
                dist[i][j] = d[i][j];
                dist[j][i] = d[i][j];
            }
        }
        Work {
            nodes: (0..n)
                .map(|k| TreeNode {
                    children: None,
                    leaf: Some(k),
                    branch_len: 0.0,
                })
                .collect(),
            slot_node: (0..n).map(Some).collect(),
            dist,
        }
    }

    fn active(&self) -> Vec<usize> {
        (0..self.slot_node.len())
            .filter(|&s| self.slot_node[s].is_some())
            .collect()
    }

    fn node(&self, s: usize) -> usize {
        self.slot_node[s].expect("active slot")
    }

    /// Node-index pair of slots `p`, `q`, ordered.
    fn key(&self, p: usize, q: usize) -> (usize, usize) {
        let (a, b) = (self.node(p), self.node(q));
        (a.min(b), a.max(b))
    }

    /// Join slots `p < q` into a new node with the given child branch
    /// lengths; the new node takes slot `p`, slot `q` is retired. Returns the
    /// new node. A slot always holds the cluster whose smallest taxon is the
    /// slot index, so `(node(p), node(q))` is ordered by smallest taxon.
    fn join(&mut self, p: usize, q: usize, len_p: f64, len_q: f64) -> usize {
        debug_assert!(p < q);
        let (np, nq) = (self.node(p), self.node(q));
        self.nodes[np].branch_len = len_p;
        self.nodes[nq].branch_len = len_q;
        let k = self.nodes.len();
        self.nodes.push(TreeNode {
            children: Some((np, nq)),
            leaf: None,
            branch_len: 0.0,
        });
        self.slot_node[p] = Some(k);
        self.slot_node[q] = None;
        k
    }
}

/// Lowest pair of active slots by `(score, node-index pair)`.
fn argmin(w: &Work, act: &[usize], score: impl Fn(usize, usize) -> f64) -> (usize, usize) {
    let mut best: Option<(f64, (usize, usize), usize, usize)> = None;
    for (x, &p) in act.iter().enumerate() {
        for &q in &act[x + 1..] {
            let s = score(p, q);
            let key = w.key(p, q);
            let better = match best {
                None => true,
                Some((bs, bk, _, _)) => s < bs || (s == bs && key < bk),
            };
            if better {
                best = Some((s, key, p, q));
            }
        }
    }
    let (_, _, p, q) = best.expect("at least two active slots");
    (p, q)
}

fn upgma(d: &[Vec<f64>]) -> Tree {
    let n = d.len();
    let mut w = Work::new(d);
    let mut size = vec![1usize; n];
    let mut height = vec![0.0f64; 2 * n - 1];
    for _ in 1..n {
        let act = w.active();
        let (p, q) = argmin(&w, &act, |p, q| w.dist[p][q]);
        let h = w.dist[p][q] / 2.0;
        let (np, nq) = (w.node(p), w.node(q));
        let k = w.join(p, q, h - height[np], h - height[nq]);
        height[k] = h;
        let (sp, sq) = (size[p] as f64, size[q] as f64);
        for &s in &act {
            if s != p && s != q {
                let x = (sp * w.dist[p][s] + sq * w.dist[q][s]) / (sp + sq);
                w.dist[p][s] = x;
                w.dist[s][p] = x;
            }
        }
        size[p] += size[q];
    }
    Tree { nodes: w.nodes }
}

fn nj(d: &[Vec<f64>]) -> Tree {
    let n = d.len();
    let mut w = Work::new(d);
    for _ in 1..n - 1 {
        let act = w.active();
        let r = act.len() as f64;
        let row_sum = |p: usize| -> f64 { act.iter().map(|&s| w.dist[p][s]).sum() };
        let rs: Vec<f64> = (0..w.slot_node.len())
            .map(|p| {
                if w.slot_node[p].is_some() {
                    row_sum(p)
                } else {
                    0.0
                }
            })
            .collect();
        let (p, q) = argmin(&w, &act, |p, q| (r - 2.0) * w.dist[p][q] - rs[p] - rs[q]);
        let dpq = w.dist[p][q];
        let lp = dpq / 2.0 + (rs[p] - rs[q]) / (2.0 * (r - 2.0));
        let lq = dpq - lp;
        w.join(p, q, lp.max(0.0), lq.max(0.0));
        for &s in &act {
            if s != p && s != q {
                let x = (w.dist[p][s] + w.dist[q][s] - dpq) / 2.0;
                w.dist[p][s] = x;
                w.dist[s][p] = x;
            }
        }
    }
    let act = w.active();
    let (p, q) = (act[0], act[1]);
    let half = (w.dist[p][q] / 2.0).max(0.0);
    w.join(p, q, half, half);
    Tree { nodes: w.nodes }
}
