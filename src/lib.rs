#![doc = include_str!("../README.md")]
#![forbid(unsafe_code)]
#![allow(clippy::doc_markdown)]
#![allow(clippy::large_stack_arrays)]
#![allow(clippy::large_const_arrays)]
#![allow(clippy::module_name_repetitions)]

use num_rational::Ratio;
use num_traits::{One, Zero};
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::fmt;

/// Exact rational number type (no floating point).
pub type Rational = Ratio<i64>;

// ─────────────────────────────────────────────────────────────────────────────
// Atlas Graph: 96-vertex graph of Resonance Classes
// ─────────────────────────────────────────────────────────────────────────────

/// Number of vertices in the Atlas (96 = 2⁵ × 3)
const ATLAS_VERTEX_COUNT: usize = 96;

/// Number of edges in the Atlas (256)
const ATLAS_EDGE_COUNT: usize = 256;

/// Canonical label for an Atlas vertex.
///
/// Each vertex is a 6-tuple `(e1, e2, e3, d45, e6, e7)` where:
/// - `e1, e2, e3, e6, e7 ∈ {0, 1}` (binary coordinates)
/// - `d45 ∈ {-1, 0, +1}` (canonicalized difference `e4 - e5`)
///
/// This gives `2⁵ × 3 = 96` vertices.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Label {
    /// e1 coordinate (0 or 1)
    pub e1: u8,
    /// e2 coordinate (0 or 1)
    pub e2: u8,
    /// e3 coordinate (0 or 1)
    pub e3: u8,
    /// d45 = e4 - e5, canonicalized to {-1, 0, +1}
    pub d45: i8,
    /// e6 coordinate (0 or 1)
    pub e6: u8,
    /// e7 coordinate (0 or 1) — flipped by mirror τ
    pub e7: u8,
}

impl Label {
    /// Create a new label with validated coordinates.
    ///
    /// # Panics
    ///
    /// Panics if binary coordinates are not in {0, 1} or d45 is not in {-1, 0, 1}.
    #[must_use]
    pub const fn new(e1: u8, e2: u8, e3: u8, d45: i8, e6: u8, e7: u8) -> Self {
        assert!(
            e1 <= 1 && e2 <= 1 && e3 <= 1 && e6 <= 1 && e7 <= 1,
            "Binary coordinates must be 0 or 1"
        );
        assert!(d45 >= -1 && d45 <= 1, "d45 must be in {{-1, 0, 1}}");
        Self { e1, e2, e3, d45, e6, e7 }
    }

    /// Apply mirror transformation τ (flip e7).
    #[must_use]
    pub const fn mirror(&self) -> Self {
        Self {
            e1: self.e1,
            e2: self.e2,
            e3: self.e3,
            d45: self.d45,
            e6: self.e6,
            e7: 1 - self.e7,
        }
    }
}

/// The Atlas of Resonance Classes: a 96-vertex, 256-edge graph.
///
/// Constructed from first principles by enumerating all canonical labels
/// and connecting vertices that differ by a single coordinate flip
/// (Hamming distance 1, excluding the e7 mirror coordinate).
///
/// # Structure
///
/// - **96 vertices**: labeled by `(e1, e2, e3, d45, e6, e7)`
/// - **256 edges**: Hamming-1 flips of `{e1, e2, e3, e4, e5, e6}` (not e7)
/// - **Two hemispheres**: split by `e7 ∈ {0, 1}`, no cross-edges
/// - **Mirror symmetry**: τ flips e7, giving H₀ ≅ H₁
#[derive(Debug, Clone)]
pub struct Atlas {
    labels: Vec<Label>,
    #[allow(dead_code)]
    label_index: HashMap<Label, usize>,
    adjacency: Vec<HashSet<usize>>,
}

impl Atlas {
    /// Construct the Atlas graph from first principles.
    ///
    /// Generates all 96 canonical labels and builds the adjacency structure.
    /// Verifies invariants (vertex count, edge count, regularity) on construction.
    ///
    /// # Panics
    ///
    /// Panics if any structural invariant fails.
    #[must_use]
    pub fn new() -> Self {
        let labels = Self::generate_labels();
        let label_index: HashMap<Label, usize> =
            labels.iter().enumerate().map(|(i, &lab)| (lab, i)).collect();
        let adjacency = Self::build_adjacency(&labels, &label_index);

        let atlas = Self { labels, label_index, adjacency };
        atlas.verify_invariants();
        atlas
    }

    /// Number of vertices (always 96).
    #[must_use]
    pub fn num_vertices(&self) -> usize {
        self.labels.len()
    }

    /// Number of edges (always 256).
    #[must_use]
    pub fn num_edges(&self) -> usize {
        let sum: usize = self.adjacency.iter().map(HashSet::len).sum();
        sum / 2
    }

    /// Degree of a vertex.
    #[must_use]
    pub fn degree(&self, vertex: usize) -> usize {
        self.adjacency[vertex].len()
    }

    /// Neighbors of a vertex.
    #[must_use]
    pub fn neighbors(&self, vertex: usize) -> &HashSet<usize> {
        &self.adjacency[vertex]
    }

    /// Label of a vertex.
    #[must_use]
    pub fn label(&self, vertex: usize) -> Label {
        self.labels[vertex]
    }

    // ─── Private construction ───────────────────────────────────────

    fn generate_labels() -> Vec<Label> {
        let mut labels = Vec::with_capacity(ATLAS_VERTEX_COUNT);
        for e1 in 0..=1u8 {
            for e2 in 0..=1u8 {
                for e3 in 0..=1u8 {
                    for e6 in 0..=1u8 {
                        for e7 in 0..=1u8 {
                            for d45 in -1..=1i8 {
                                labels.push(Label::new(e1, e2, e3, d45, e6, e7));
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(labels.len(), ATLAS_VERTEX_COUNT);
        labels
    }

    fn build_adjacency(
        labels: &[Label],
        label_index: &HashMap<Label, usize>,
    ) -> Vec<HashSet<usize>> {
        let mut adjacency = vec![HashSet::new(); labels.len()];
        for (i, label) in labels.iter().enumerate() {
            for neighbor_label in Self::compute_neighbors(*label) {
                if let Some(&j) = label_index.get(&neighbor_label) {
                    if i != j {
                        adjacency[i].insert(j);
                    }
                }
            }
        }
        adjacency
    }

    fn compute_neighbors(label: Label) -> Vec<Label> {
        let Label { e1, e2, e3, d45, e6, e7 } = label;
        vec![
            Label::new(1 - e1, e2, e3, d45, e6, e7),
            Label::new(e1, 1 - e2, e3, d45, e6, e7),
            Label::new(e1, e2, 1 - e3, d45, e6, e7),
            Label::new(e1, e2, e3, d45, 1 - e6, e7),
            Label::new(e1, e2, e3, Self::flip_d45_by_e4(d45), e6, e7),
            Label::new(e1, e2, e3, Self::flip_d45_by_e5(d45), e6, e7),
        ]
    }

    /// d45 after flipping e4: -1→0, 0→+1, +1→0
    fn flip_d45_by_e4(d: i8) -> i8 {
        match d {
            -1 | 1 => 0,
            0 => 1,
            _ => panic!("d45 must be in {{-1, 0, 1}}"),
        }
    }

    /// d45 after flipping e5: -1→0, 0→-1, +1→0
    fn flip_d45_by_e5(d: i8) -> i8 {
        match d {
            -1 | 1 => 0,
            0 => -1,
            _ => panic!("d45 must be in {{-1, 0, 1}}"),
        }
    }

    fn verify_invariants(&self) {
        assert_eq!(self.labels.len(), ATLAS_VERTEX_COUNT, "Atlas must have 96 vertices");
        assert_eq!(self.num_edges(), ATLAS_EDGE_COUNT, "Atlas must have 256 edges");
    }
}

impl Default for Atlas {
    fn default() -> Self {
        Self::new()
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Constants
// ─────────────────────────────────────────────────────────────────────────────

/// Number of vertices per hemisphere (48 = 96/2)
const HEMISPHERE_VERTICES: usize = 48;

/// Number of vertices per Q₄ hypercube block (16 = 2⁴)
const Q4_VERTICES: usize = 16;

/// Degree of each vertex in a Q₄ hypercube
const Q4_DEGREE: usize = 4;

/// Number of edges in a Q₄ hypercube (32 = 16×4/2)
const Q4_EDGES: usize = 32;

/// Q₄ Laplacian eigenvalues with multiplicities: `(eigenvalue, C(4,k))`
///
/// For the 4-dimensional hypercube, `L = 4I - A` has eigenvalues
/// `2k` for `k = 0,1,2,3,4` with multiplicities `C(4,k) = 1,4,6,4,1`.
const Q4_SPECTRUM: [(i64, usize); 5] = [
    (0, 1),  // C(4,0) = 1
    (2, 4),  // C(4,1) = 4
    (4, 6),  // C(4,2) = 6
    (6, 4),  // C(4,3) = 4
    (8, 1),  // C(4,4) = 1
];

// ─────────────────────────────────────────────────────────────────────────────
// Dense Rational Matrix (internal utility)
// ─────────────────────────────────────────────────────────────────────────────

#[derive(Clone)]
struct DenseRatMatrix {
    n: usize,
    data: Vec<Rational>,
}

impl DenseRatMatrix {
    fn new(n: usize) -> Self {
        Self { n, data: vec![Rational::zero(); n * n] }
    }

    fn get(&self, i: usize, j: usize) -> Rational {
        self.data[i * self.n + j]
    }

    fn set(&mut self, i: usize, j: usize, val: Rational) {
        self.data[i * self.n + j] = val;
    }

    fn trace(&self) -> Rational {
        (0..self.n).map(|i| self.get(i, i)).fold(Rational::zero(), |a, b| a + b)
    }

    fn is_symmetric(&self) -> bool {
        for i in 0..self.n {
            for j in (i + 1)..self.n {
                if self.get(i, j) != self.get(j, i) {
                    return false;
                }
            }
        }
        true
    }

    fn row_sum(&self, i: usize) -> Rational {
        (0..self.n).map(|j| self.get(i, j)).fold(Rational::zero(), |a, b| a + b)
    }

    fn frobenius_squared(&self) -> Rational {
        self.data.iter().fold(Rational::zero(), |a, &v| a + v * v)
    }

    fn has_nonneg_diagonal(&self) -> bool {
        (0..self.n).all(|i| self.get(i, i) >= Rational::zero())
    }

    fn has_nonpos_off_diagonal(&self) -> bool {
        for i in 0..self.n {
            for j in 0..self.n {
                if i != j && self.get(i, j) > Rational::zero() {
                    return false;
                }
            }
        }
        true
    }

    fn from_atlas_subgraph(atlas: &Atlas, vertices: &[usize]) -> Self {
        let n = vertices.len();
        let mut mat = Self::new(n);
        let index_map: HashMap<usize, usize> = vertices
            .iter()
            .enumerate()
            .map(|(local, &atlas_idx)| (atlas_idx, local))
            .collect();

        for (i, &v) in vertices.iter().enumerate() {
            let mut degree = 0i64;
            for &neighbor in atlas.neighbors(v) {
                if let Some(&j) = index_map.get(&neighbor) {
                    mat.set(i, j, -Rational::one());
                    degree += 1;
                }
            }
            mat.set(i, i, Rational::from_integer(degree));
        }
        mat
    }
}

impl fmt::Debug for DenseRatMatrix {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "DenseRatMatrix({}×{})", self.n, self.n)
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// 3×3 Matrix Operations
// ─────────────────────────────────────────────────────────────────────────────

/// Compute determinant of a 3×3 rational matrix (exact).
fn det_3x3(m: &[[Rational; 3]; 3]) -> Rational {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// Construct the 3×3 block tridiagonal matrix M_ν.
///
/// ```text
/// M_ν = [ ν+1,  -1,   0  ]
///       [ -1,   ν+2,  -1 ]
///       [  0,   -1,  ν+1 ]
/// ```
fn block_tridiagonal_matrix(nu: i64) -> [[Rational; 3]; 3] {
    let n = Rational::from_integer(nu);
    let one = Rational::one();
    let two = Rational::new(2, 1);
    let neg = -one;
    let zero = Rational::zero();
    [
        [n + one, neg, zero],
        [neg, n + two, neg],
        [zero, neg, n + one],
    ]
}

/// Verify eigenvalues of M_ν by checking `det(M_ν - λI) = 0`.
///
/// Returns `{ν, ν+1, ν+3}` after verification.
fn verify_block_eigenvalues(nu: i64) -> [Rational; 3] {
    let m = block_tridiagonal_matrix(nu);
    let nu_r = Rational::from_integer(nu);
    let eigenvalues = [
        nu_r,
        nu_r + Rational::one(),
        nu_r + Rational::new(3, 1),
    ];
    for &lambda in &eigenvalues {
        let shifted = [
            [m[0][0] - lambda, m[0][1], m[0][2]],
            [m[1][0], m[1][1] - lambda, m[1][2]],
            [m[2][0], m[2][1], m[2][2] - lambda],
        ];
        let det = det_3x3(&shifted);
        assert!(det.is_zero(), "det(M_{nu} - {lambda}·I) must be 0, got {det}");
    }
    eigenvalues
}

// ─────────────────────────────────────────────────────────────────────────────
// Hemisphere and Block Decomposition
// ─────────────────────────────────────────────────────────────────────────────

fn decompose_hemispheres(atlas: &Atlas) -> [Vec<usize>; 2] {
    let mut h0 = Vec::with_capacity(HEMISPHERE_VERTICES);
    let mut h1 = Vec::with_capacity(HEMISPHERE_VERTICES);
    for v in 0..atlas.num_vertices() {
        if atlas.label(v).e7 == 0 { h0.push(v); } else { h1.push(v); }
    }
    assert_eq!(h0.len(), HEMISPHERE_VERTICES);
    assert_eq!(h1.len(), HEMISPHERE_VERTICES);
    [h0, h1]
}

fn verify_no_cross_hemisphere_edges(atlas: &Atlas, hemispheres: &[Vec<usize>; 2]) {
    let h0_set: HashSet<usize> = hemispheres[0].iter().copied().collect();
    for &v in &hemispheres[0] {
        for &n in atlas.neighbors(v) {
            assert!(h0_set.contains(&n), "Cross-hemisphere edge: {v} ~ {n}");
        }
    }
}

fn decompose_blocks(atlas: &Atlas, hemisphere: &[usize]) -> [Vec<usize>; 3] {
    let mut b_neg = Vec::with_capacity(Q4_VERTICES);
    let mut b_zero = Vec::with_capacity(Q4_VERTICES);
    let mut b_pos = Vec::with_capacity(Q4_VERTICES);
    for &v in hemisphere {
        match atlas.label(v).d45 {
            -1 => b_neg.push(v),
            0 => b_zero.push(v),
            1 => b_pos.push(v),
            d => panic!("Invalid d45 value: {d}"),
        }
    }
    assert_eq!(b_neg.len(), Q4_VERTICES);
    assert_eq!(b_zero.len(), Q4_VERTICES);
    assert_eq!(b_pos.len(), Q4_VERTICES);
    [b_neg, b_zero, b_pos]
}

fn verify_q4_block(atlas: &Atlas, block: &[usize]) {
    assert_eq!(block.len(), Q4_VERTICES);
    let block_set: HashSet<usize> = block.iter().copied().collect();

    for &v in block {
        let within_degree = atlas.neighbors(v).iter().filter(|n| block_set.contains(n)).count();
        assert_eq!(within_degree, Q4_DEGREE, "Q4 vertex {v} degree {within_degree} != {Q4_DEGREE}");
    }

    // Connected via BFS
    let mut visited = HashSet::new();
    let mut queue = VecDeque::new();
    visited.insert(block[0]);
    queue.push_back(block[0]);
    while let Some(v) = queue.pop_front() {
        for &n in atlas.neighbors(v) {
            if block_set.contains(&n) && visited.insert(n) {
                queue.push_back(n);
            }
        }
    }
    assert_eq!(visited.len(), Q4_VERTICES, "Q4 block not connected");

    // Bipartite via parity
    for &v in block {
        let vl = atlas.label(v);
        let v_parity = (vl.e1 + vl.e2 + vl.e3 + vl.e6) % 2;
        for &n in atlas.neighbors(v) {
            if block_set.contains(&n) {
                let nl = atlas.label(n);
                let n_parity = (nl.e1 + nl.e2 + nl.e3 + nl.e6) % 2;
                assert_ne!(v_parity, n_parity, "Q4 bipartite violation: {v} ~ {n}");
            }
        }
    }
}

fn verify_inter_block_structure(atlas: &Atlas, blocks: &[Vec<usize>; 3]) {
    let block_sets: [HashSet<usize>; 3] = [
        blocks[0].iter().copied().collect(),
        blocks[1].iter().copied().collect(),
        blocks[2].iter().copied().collect(),
    ];
    verify_identity_matching(atlas, &blocks[0], &block_sets[1]);
    verify_identity_matching(atlas, &blocks[2], &block_sets[1]);

    // No skip edges (d45=-1 ↔ d45=+1)
    for &v in &blocks[0] {
        for &n in atlas.neighbors(v) {
            assert!(!block_sets[2].contains(&n), "Skip edge: {v} ~ {n}");
        }
    }
}

fn verify_identity_matching(atlas: &Atlas, source: &[usize], target: &HashSet<usize>) {
    for &v in source {
        let inter: Vec<usize> = atlas.neighbors(v).iter().filter(|n| target.contains(n)).copied().collect();
        assert_eq!(inter.len(), 1, "Vertex {v}: {} inter-block neighbors", inter.len());
        let vl = atlas.label(v);
        let nl = atlas.label(inter[0]);
        assert_eq!(vl.e1, nl.e1);
        assert_eq!(vl.e2, nl.e2);
        assert_eq!(vl.e3, nl.e3);
        assert_eq!(vl.e6, nl.e6);
    }
}

#[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
fn verify_q4_spectrum(atlas: &Atlas, block: &[usize]) {
    let block_set: HashSet<usize> = block.iter().copied().collect();
    let mut degree_sum: usize = 0;
    let mut degree_sq_sum: usize = 0;
    for &v in block {
        let deg = atlas.neighbors(v).iter().filter(|n| block_set.contains(n)).count();
        degree_sum += deg;
        degree_sq_sum += deg * deg;
    }
    let edge_count = degree_sum / 2;
    assert_eq!(degree_sum, Q4_VERTICES * Q4_DEGREE);
    assert_eq!(edge_count, Q4_EDGES);
    let trace = degree_sum;
    let expected_trace: usize = Q4_SPECTRUM.iter().map(|&(ev, mult)| ev as usize * mult).sum();
    assert_eq!(trace, expected_trace);
    let trace_sq = degree_sq_sum + 2 * edge_count;
    let expected_trace_sq: usize = Q4_SPECTRUM.iter().map(|&(ev, mult)| (ev as usize) * (ev as usize) * mult).sum();
    assert_eq!(trace_sq, expected_trace_sq);
}

fn compute_hemisphere_spectrum() -> Vec<(Rational, usize)> {
    let mut spectrum_map: BTreeMap<Rational, usize> = BTreeMap::new();
    for &(nu, q4_mult) in &Q4_SPECTRUM {
        let block_eigs = verify_block_eigenvalues(nu);
        for &eig in &block_eigs {
            *spectrum_map.entry(eig).or_insert(0) += q4_mult;
        }
    }
    spectrum_map.into_iter().collect()
}

// ─────────────────────────────────────────────────────────────────────────────
// SpectralAnalysis: Main Public Interface
// ─────────────────────────────────────────────────────────────────────────────

/// Spectral analysis of the Atlas graph Laplacian.
///
/// Computes the complete spectrum through a block tridiagonal decomposition,
/// proving that the **spectral gap is exactly λ₁ = 1**.
///
/// # Construction
///
/// 1. Decompose the Atlas into two hemispheres (by e₇)
/// 2. Decompose each hemisphere into three Q₄ hypercube blocks (by d₄₅)
/// 3. Verify block tridiagonal structure and identity matchings
/// 4. Compute eigenvalues of 3×3 block matrices M_ν
/// 5. Assemble the complete spectrum
/// 6. Cross-check against trace identities and explicit Laplacian
///
/// # Example
///
/// ```
/// use resonance_spectral_gap::{Atlas, SpectralAnalysis, Rational};
///
/// let atlas = Atlas::new();
/// let spectral = SpectralAnalysis::from_atlas(&atlas);
///
/// // Main result: spectral gap is exactly 1
/// assert_eq!(spectral.spectral_gap(), Rational::from_integer(1));
///
/// // 11 distinct eigenvalues, 48 counting multiplicity
/// let total: usize = spectral.hemisphere_spectrum().iter().map(|(_, m)| m).sum();
/// assert_eq!(total, 48);
/// ```
#[derive(Debug, Clone)]
pub struct SpectralAnalysis {
    hemisphere_spectrum: Vec<(Rational, usize)>,
    full_spectrum: Vec<(Rational, usize)>,
    spectral_gap: Rational,
    hemisphere_trace: Rational,
    hemisphere_trace_squared: Rational,
    max_eigenvalue: Rational,
    #[allow(dead_code)]
    hemisphere_laplacian: DenseRatMatrix,
}

impl SpectralAnalysis {
    /// Construct spectral analysis from an Atlas graph.
    ///
    /// Performs the full block tridiagonal decomposition, verifying all
    /// structural assumptions and computing the complete spectrum with
    /// trace cross-checks.
    ///
    /// # Panics
    ///
    /// Panics if any structural verification fails.
    #[must_use]
    pub fn from_atlas(atlas: &Atlas) -> Self {
        assert_eq!(atlas.num_vertices(), 96);
        assert_eq!(atlas.num_edges(), 256);

        let hemispheres = decompose_hemispheres(atlas);
        verify_no_cross_hemisphere_edges(atlas, &hemispheres);

        let blocks = decompose_blocks(atlas, &hemispheres[0]);
        for block in &blocks {
            verify_q4_block(atlas, block);
            verify_q4_spectrum(atlas, block);
        }
        verify_inter_block_structure(atlas, &blocks);

        let hemisphere_spectrum = compute_hemisphere_spectrum();
        let total_mult: usize = hemisphere_spectrum.iter().map(|(_, m)| *m).sum();
        assert_eq!(total_mult, HEMISPHERE_VERTICES);

        let spectral_gap = Self::find_spectral_gap(&hemisphere_spectrum);
        let hemisphere_trace = Self::compute_trace(&hemisphere_spectrum);
        let hemisphere_trace_squared = Self::compute_trace_squared(&hemisphere_spectrum);
        let max_eigenvalue = Self::find_max_eigenvalue(&hemisphere_spectrum);

        let hemisphere_laplacian = DenseRatMatrix::from_atlas_subgraph(atlas, &hemispheres[0]);

        // Cross-check trace against explicit Laplacian
        assert_eq!(hemisphere_laplacian.trace(), hemisphere_trace);
        assert_eq!(hemisphere_laplacian.frobenius_squared(), hemisphere_trace_squared);
        assert!(hemisphere_laplacian.is_symmetric());
        for i in 0..HEMISPHERE_VERTICES {
            assert!(hemisphere_laplacian.row_sum(i).is_zero());
        }
        assert!(hemisphere_laplacian.has_nonneg_diagonal());
        assert!(hemisphere_laplacian.has_nonpos_off_diagonal());

        let full_spectrum: Vec<(Rational, usize)> =
            hemisphere_spectrum.iter().map(|&(ev, mult)| (ev, mult * 2)).collect();

        Self {
            hemisphere_spectrum,
            full_spectrum,
            spectral_gap,
            hemisphere_trace,
            hemisphere_trace_squared,
            max_eigenvalue,
            hemisphere_laplacian,
        }
    }

    /// The spectral gap: smallest nonzero eigenvalue.
    ///
    /// **Theorem**: λ₁ = 1, arising from the M₀ block (ν = 0, eigenvalues {0, 1, 3}).
    #[must_use]
    pub const fn spectral_gap(&self) -> Rational {
        self.spectral_gap
    }

    /// Complete hemisphere spectrum as `(eigenvalue, multiplicity)` pairs.
    ///
    /// Sorted by eigenvalue. Total multiplicity = 48.
    ///
    /// | λ  | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 11 |
    /// |----|---|---|---|---|---|---|---|---|---|---|----|
    /// | mult | 1 | 1 | 4 | 5 | 6 | 10| 4 | 10| 1 | 5 | 1  |
    #[must_use]
    pub fn hemisphere_spectrum(&self) -> &[(Rational, usize)] {
        &self.hemisphere_spectrum
    }

    /// Complete full Atlas spectrum (double the hemisphere multiplicities).
    ///
    /// Total multiplicity = 96 (two disconnected hemispheres).
    #[must_use]
    pub fn full_spectrum(&self) -> &[(Rational, usize)] {
        &self.full_spectrum
    }

    /// Hemisphere Laplacian trace: `tr(L_H) = 2|E_H| = 256`.
    #[must_use]
    pub const fn hemisphere_trace(&self) -> Rational {
        self.hemisphere_trace
    }

    /// Hemisphere `tr(L_H²) = 1632`.
    #[must_use]
    pub const fn hemisphere_trace_squared(&self) -> Rational {
        self.hemisphere_trace_squared
    }

    /// Maximum eigenvalue (11, from M₈ block).
    #[must_use]
    pub const fn max_eigenvalue(&self) -> Rational {
        self.max_eigenvalue
    }

    /// Number of distinct eigenvalues (11).
    #[must_use]
    pub fn num_distinct_eigenvalues(&self) -> usize {
        self.hemisphere_spectrum.len()
    }

    /// Gershgorin upper bound: `2 × max_degree = 12`.
    #[must_use]
    pub fn gershgorin_upper_bound(&self) -> Rational {
        Rational::from_integer(12)
    }

    /// Whether all eigenvalues are integers.
    #[must_use]
    pub fn all_eigenvalues_integer(&self) -> bool {
        self.hemisphere_spectrum.iter().all(|(ev, _)| *ev.denom() == 1)
    }

    /// Get the 3×3 block tridiagonal matrix M_ν for a Q₄ eigenvalue.
    ///
    /// # Panics
    ///
    /// Panics if ν is not in {0, 2, 4, 6, 8}.
    #[must_use]
    pub fn block_matrix(&self, nu: i64) -> [[Rational; 3]; 3] {
        assert!(Q4_SPECTRUM.iter().any(|&(ev, _)| ev == nu), "ν = {nu} is not a Q4 eigenvalue");
        block_tridiagonal_matrix(nu)
    }

    fn find_spectral_gap(spectrum: &[(Rational, usize)]) -> Rational {
        spectrum.iter().find(|(ev, _)| !ev.is_zero()).map(|(ev, _)| *ev).expect("no nonzero eigenvalue")
    }

    #[allow(clippy::cast_possible_wrap)]
    fn compute_trace(spectrum: &[(Rational, usize)]) -> Rational {
        spectrum.iter().fold(Rational::zero(), |acc, &(ev, mult)| acc + ev * Rational::from_integer(mult as i64))
    }

    #[allow(clippy::cast_possible_wrap)]
    fn compute_trace_squared(spectrum: &[(Rational, usize)]) -> Rational {
        spectrum.iter().fold(Rational::zero(), |acc, &(ev, mult)| acc + ev * ev * Rational::from_integer(mult as i64))
    }

    fn find_max_eigenvalue(spectrum: &[(Rational, usize)]) -> Rational {
        spectrum.last().map_or_else(Rational::zero, |&(ev, _)| ev)
    }
}

impl fmt::Display for SpectralAnalysis {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "Atlas Spectral Analysis")?;
        writeln!(f, "======================")?;
        writeln!(f)?;
        writeln!(f, "Spectral gap: λ₁ = {}", self.spectral_gap)?;
        writeln!(f, "Max eigenvalue: λ_max = {}", self.max_eigenvalue)?;
        writeln!(f, "Distinct eigenvalues: {}", self.num_distinct_eigenvalues())?;
        writeln!(f)?;
        writeln!(f, "Hemisphere spectrum (48 eigenvalues):")?;
        for &(ev, mult) in &self.hemisphere_spectrum {
            writeln!(f, "  λ = {ev:>3}  multiplicity = {mult}")?;
        }
        writeln!(f)?;
        writeln!(f, "Trace:  {}", self.hemisphere_trace)?;
        writeln!(f, "Trace²: {}", self.hemisphere_trace_squared)?;
        writeln!(f, "Gershgorin bound: [0, {}]", self.gershgorin_upper_bound())?;
        Ok(())
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Unit Tests
// ─────────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_atlas_construction() {
        let atlas = Atlas::new();
        assert_eq!(atlas.num_vertices(), 96);
        assert_eq!(atlas.num_edges(), 256);
    }

    #[test]
    fn test_hemisphere_decomposition() {
        let atlas = Atlas::new();
        let hemispheres = decompose_hemispheres(&atlas);
        assert_eq!(hemispheres[0].len(), 48);
        assert_eq!(hemispheres[1].len(), 48);
        verify_no_cross_hemisphere_edges(&atlas, &hemispheres);
    }

    #[test]
    fn test_q4_blocks() {
        let atlas = Atlas::new();
        let hemispheres = decompose_hemispheres(&atlas);
        let blocks = decompose_blocks(&atlas, &hemispheres[0]);
        for block in &blocks {
            assert_eq!(block.len(), 16);
            verify_q4_block(&atlas, block);
            verify_q4_spectrum(&atlas, block);
        }
        verify_inter_block_structure(&atlas, &blocks);
    }

    #[test]
    fn test_block_eigenvalues() {
        for &(nu, _) in &Q4_SPECTRUM {
            let eigs = verify_block_eigenvalues(nu);
            let nu_r = Rational::from_integer(nu);
            assert_eq!(eigs[0], nu_r);
            assert_eq!(eigs[1], nu_r + Rational::one());
            assert_eq!(eigs[2], nu_r + Rational::new(3, 1));
        }
    }

    #[test]
    fn test_hemisphere_spectrum() {
        let spectrum = compute_hemisphere_spectrum();
        let expected: Vec<(Rational, usize)> = vec![
            (Rational::zero(), 1),
            (Rational::from_integer(1), 1),
            (Rational::from_integer(2), 4),
            (Rational::from_integer(3), 5),
            (Rational::from_integer(4), 6),
            (Rational::from_integer(5), 10),
            (Rational::from_integer(6), 4),
            (Rational::from_integer(7), 10),
            (Rational::from_integer(8), 1),
            (Rational::from_integer(9), 5),
            (Rational::from_integer(11), 1),
        ];
        assert_eq!(spectrum, expected);
    }

    #[test]
    fn test_spectral_gap_is_one() {
        let atlas = Atlas::new();
        let spectral = SpectralAnalysis::from_atlas(&atlas);
        assert_eq!(spectral.spectral_gap(), Rational::from_integer(1));
        assert_eq!(*spectral.spectral_gap().numer(), 1);
        assert_eq!(*spectral.spectral_gap().denom(), 1);
    }

    #[test]
    fn test_traces() {
        let atlas = Atlas::new();
        let spectral = SpectralAnalysis::from_atlas(&atlas);
        assert_eq!(spectral.hemisphere_trace(), Rational::from_integer(256));
        assert_eq!(spectral.hemisphere_trace_squared(), Rational::from_integer(1632));
    }

    #[test]
    fn test_max_eigenvalue() {
        let atlas = Atlas::new();
        let spectral = SpectralAnalysis::from_atlas(&atlas);
        assert_eq!(spectral.max_eigenvalue(), Rational::from_integer(11));
    }

    #[test]
    fn test_all_eigenvalues_integer() {
        let atlas = Atlas::new();
        let spectral = SpectralAnalysis::from_atlas(&atlas);
        assert!(spectral.all_eigenvalues_integer());
    }

    #[test]
    fn test_full_spectrum() {
        let atlas = Atlas::new();
        let spectral = SpectralAnalysis::from_atlas(&atlas);
        let total: usize = spectral.full_spectrum().iter().map(|(_, m)| m).sum();
        assert_eq!(total, 96);
    }

    #[test]
    fn test_gershgorin() {
        let atlas = Atlas::new();
        let spectral = SpectralAnalysis::from_atlas(&atlas);
        let bound = spectral.gershgorin_upper_bound();
        for &(ev, _) in spectral.hemisphere_spectrum() {
            assert!(ev >= Rational::zero());
            assert!(ev <= bound);
        }
    }

    #[test]
    fn test_display() {
        let atlas = Atlas::new();
        let spectral = SpectralAnalysis::from_atlas(&atlas);
        let output = format!("{spectral}");
        assert!(output.contains("Spectral gap"));
        assert!(output.contains("λ₁ = 1"));
    }
}
