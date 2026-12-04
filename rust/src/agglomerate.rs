//! Randomised agglomeration of Voronoi cells along the Delaunay graph.

use crate::graph::Graph;
use crate::rng::Rng;
use std::str::FromStr;

/// When a bin is large enough.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Criterion {
    /// Every channel holds at least `threshold` contacts.
    Count,
    /// The standard error of the log2 value is at most `threshold`.
    Se,
}

/// Which adjacent bin an insufficient bin is fused with.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Policy {
    /// Uniformly random.
    Random,
    /// Random, with probability proportional to inverse squared centroid distance.
    Distance,
    /// The closest centroid.
    Nearest,
    /// The neighbour holding the fewest contacts.
    Weakest,
}

impl FromStr for Criterion {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "count" => Ok(Criterion::Count),
            "se" => Ok(Criterion::Se),
            _ => Err(format!("unknown criterion '{s}' (expected count or se)")),
        }
    }
}

impl FromStr for Policy {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "random" => Ok(Policy::Random),
            "distance" => Ok(Policy::Distance),
            "nearest" => Ok(Policy::Nearest),
            "weakest" => Ok(Policy::Weakest),
            _ => Err(format!(
                "unknown policy '{s}' (expected random, distance, nearest or weakest)"
            )),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub threshold: f64,
    pub criterion: Criterion,
    pub policy: Policy,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            threshold: 20.0,
            criterion: Criterion::Count,
            policy: Policy::Random,
        }
    }
}

/// One partition of the points into bins.
pub struct Bins {
    /// Bin of every point, numbered from 0 in order of first appearance.
    pub label: Vec<u32>,
    pub n_bins: usize,
    /// Per-channel totals: `sums[k][bin]`.
    pub sums: Vec<Vec<f64>>,
    /// Number of points per bin.
    pub size: Vec<u32>,
    pub passes: u32,
}

const NONE: u32 = u32::MAX;

/// Integer state of one point, kept together so that a visit touches one cache line.
#[derive(Clone, Copy)]
struct Node {
    /// Union-find parent; a root is its own parent and stands for a bin.
    parent: u32,
    /// Points in the bin (roots only).
    size: u32,
    /// Ends of the bin's linked list of members that may still touch another bin (roots only).
    head: u32,
    tail: u32,
    /// Next member in that list.
    next: u32,
    /// Stamp of the last neighbour scan that met this bin.
    seen: u32,
}

/// Count-weighted centroid and total of a bin; only tracked for policies that use them.
#[derive(Clone, Copy)]
struct Centre {
    total: f64,
    x: f64,
    y: f64,
}

struct State<'a> {
    graph: &'a Graph,
    k: usize,
    nodes: Vec<Node>,
    /// Bin-major totals: `sums[bin * k + channel]`.
    sums: Vec<f64>,
    centres: Vec<Centre>,
    stamp: u32,
    cand: Vec<u32>,
    weight: Vec<f64>,
}

impl State<'_> {
    #[inline]
    fn find(&mut self, mut i: u32) -> u32 {
        let mut r = i;
        while self.nodes[r as usize].parent != r {
            r = self.nodes[r as usize].parent;
        }
        while self.nodes[i as usize].parent != r {
            i = std::mem::replace(&mut self.nodes[i as usize].parent, r);
        }
        r
    }

    #[inline]
    fn channels(&self, b: u32) -> &[f64] {
        &self.sums[b as usize * self.k..(b as usize + 1) * self.k]
    }

    #[inline]
    fn deficient(&self, b: u32, o: &Options, se_limit: f64) -> bool {
        match o.criterion {
            Criterion::Count => self.channels(b).iter().any(|&v| v < o.threshold),
            Criterion::Se => self.channels(b).iter().map(|v| 1.0 / v).sum::<f64>() > se_limit,
        }
    }

    /// Collect the distinct bins adjacent to bin `k` into `cand`, pruning interior members.
    fn neighbours(&mut self, k: u32) {
        self.stamp += 1;
        self.cand.clear();
        let (mut prev, mut p) = (NONE, self.nodes[k as usize].head);
        while p != NONE {
            let after = self.nodes[p as usize].next;
            let mut boundary = false;
            for e in self.graph.offsets[p as usize]..self.graph.offsets[p as usize + 1] {
                let r = self.find(self.graph.targets[e as usize]);
                if r == k {
                    continue;
                }
                boundary = true;
                let seen = &mut self.nodes[r as usize].seen;
                if *seen != self.stamp {
                    *seen = self.stamp;
                    self.cand.push(r);
                }
            }
            if boundary {
                prev = p;
            } else {
                if prev == NONE {
                    self.nodes[k as usize].head = after;
                } else {
                    self.nodes[prev as usize].next = after;
                }
                if after == NONE {
                    self.nodes[k as usize].tail = prev;
                }
            }
            p = after;
        }
    }

    #[inline]
    fn dist2(&self, a: u32, b: u32) -> f64 {
        let (a, b) = (self.centres[a as usize], self.centres[b as usize]);
        (a.x - b.x).powi(2) + (a.y - b.y).powi(2)
    }

    fn choose(&mut self, k: u32, policy: Policy, rng: &mut Rng) -> u32 {
        let m = self.cand.len();
        let argmin = |key: &dyn Fn(u32) -> f64| {
            let mut best = 0;
            for i in 1..m {
                if key(self.cand[i]) < key(self.cand[best]) {
                    best = i;
                }
            }
            best
        };
        let i = match policy {
            Policy::Random => rng.below(m),
            Policy::Nearest => argmin(&|c| self.dist2(k, c)),
            Policy::Weakest => argmin(&|c| self.centres[c as usize].total),
            Policy::Distance => {
                self.weight.clear();
                for i in 0..m {
                    self.weight
                        .push(1.0 / (self.dist2(k, self.cand[i]) + f64::EPSILON));
                }
                let mut u = rng.uniform() * self.weight.iter().sum::<f64>();
                let mut i = 0;
                while i < m - 1 {
                    u -= self.weight[i];
                    if u < 0.0 {
                        break;
                    }
                    i += 1;
                }
                i
            }
        };
        self.cand[i]
    }

    /// Fuse two root bins; returns the surviving root.
    fn union(&mut self, mut a: u32, mut b: u32) -> u32 {
        if self.nodes[a as usize].size < self.nodes[b as usize].size {
            std::mem::swap(&mut a, &mut b);
        }
        let (ai, bi) = (a as usize, b as usize);
        if !self.centres.is_empty() {
            let (ca, cb) = (self.centres[ai], self.centres[bi]);
            let total = ca.total + cb.total;
            let mix = |p: f64, q: f64| {
                if total > 0.0 {
                    (p * ca.total + q * cb.total) / total
                } else {
                    p
                }
            };
            self.centres[ai] = Centre {
                total,
                x: mix(ca.x, cb.x),
                y: mix(ca.y, cb.y),
            };
        }
        for c in 0..self.k {
            self.sums[ai * self.k + c] += self.sums[bi * self.k + c];
        }
        let absorbed = self.nodes[bi];
        self.nodes[bi].parent = a;
        let tail = self.nodes[ai].tail;
        let root = &mut self.nodes[ai];
        root.size += absorbed.size;
        let had_list = root.head != NONE;
        if !had_list {
            root.head = absorbed.head;
        }
        if absorbed.head != NONE {
            root.tail = absorbed.tail;
        }
        if had_list {
            self.nodes[tail as usize].next = absorbed.head;
        }
        a
    }
}

/// Partition the points into bins that all satisfy the criterion (or into a single bin if none can).
///
/// Every point starts as its own bin. Insufficient bins are visited in random order and fused with
/// one adjacent bin until none is left. Bins are tracked in a union-find forest; each keeps a linked
/// list of its boundary members, so listing its neighbours costs its perimeter rather than its area.
pub fn agglomerate(
    graph: &Graph,
    row: &[u32],
    col: &[u32],
    counts: &[Vec<f64>],
    options: &Options,
    seed: u32,
) -> Bins {
    let n = row.len();
    let k = counts.len();
    let mut rng = Rng::new(seed);
    let mut sums = vec![0.0; n * k];
    for (c, channel) in counts.iter().enumerate() {
        for (i, &v) in channel.iter().enumerate() {
            sums[i * k + c] = v;
        }
    }
    let centres = if options.policy == Policy::Random {
        Vec::new()
    } else {
        (0..n)
            .map(|i| Centre {
                total: sums[i * k..(i + 1) * k].iter().sum(),
                x: f64::from(col[i]),
                y: f64::from(row[i]),
            })
            .collect()
    };
    let mut s = State {
        graph,
        k,
        nodes: (0..n as u32)
            .map(|i| Node {
                parent: i,
                size: 1,
                head: i,
                tail: i,
                next: NONE,
                seen: 0,
            })
            .collect(),
        sums,
        centres,
        stamp: 0,
        cand: Vec::with_capacity(16),
        weight: Vec::with_capacity(16),
    };
    let se_limit = (options.threshold * std::f64::consts::LN_2).powi(2);
    let mut work: Vec<u32> = (0..n as u32)
        .filter(|&i| s.deficient(i, options, se_limit))
        .collect();
    let mut queue: Vec<u32> = Vec::new();
    let mut queued = vec![0u32; n];
    let mut passes = 0;
    let mut n_bins = n;
    while !work.is_empty() {
        passes += 1;
        rng.shuffle(&mut work);
        queue.clear();
        for &b in &work {
            if s.nodes[b as usize].parent != b || !s.deficient(b, options, se_limit) {
                continue;
            }
            s.neighbours(b);
            if s.cand.is_empty() {
                continue;
            }
            let partner = s.choose(b, options.policy, &mut rng);
            let r = s.union(b, partner);
            n_bins -= 1;
            if queued[r as usize] != passes && s.deficient(r, options, se_limit) {
                queued[r as usize] = passes;
                queue.push(r);
            }
        }
        std::mem::swap(&mut work, &mut queue);
    }

    let mut label = vec![0u32; n];
    let mut id = vec![NONE; n];
    let mut out = Bins {
        label: Vec::new(),
        n_bins,
        sums: vec![Vec::with_capacity(n_bins); k],
        size: Vec::with_capacity(n_bins),
        passes,
    };
    for (i, l) in label.iter_mut().enumerate() {
        let r = s.find(i as u32);
        if id[r as usize] == NONE {
            id[r as usize] = out.size.len() as u32;
            for (channel, &v) in out.sums.iter_mut().zip(s.channels(r)) {
                channel.push(v);
            }
            out.size.push(s.nodes[r as usize].size);
        }
        *l = id[r as usize];
    }
    out.label = label;
    out
}
