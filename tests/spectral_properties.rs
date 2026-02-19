//! Integration tests: computational certificates for the Atlas spectral gap.

use resonance_spectral_gap::{Atlas, Rational, SpectralAnalysis};
use num_traits::Zero;

#[test]
fn spectral_gap_is_exactly_one() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    let gap = spectral.spectral_gap();
    assert_eq!(gap, Rational::from_integer(1));
    assert_eq!(*gap.numer(), 1);
    assert_eq!(*gap.denom(), 1);
}

#[test]
fn spectral_gap_positive() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    assert!(spectral.spectral_gap() > Rational::zero());
}

#[test]
fn hemisphere_48_eigenvalues() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    let total: usize = spectral.hemisphere_spectrum().iter().map(|(_, m)| m).sum();
    assert_eq!(total, 48);
    assert_eq!(spectral.num_distinct_eigenvalues(), 11);
}

#[test]
fn full_atlas_96_eigenvalues() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    let total: usize = spectral.full_spectrum().iter().map(|(_, m)| m).sum();
    assert_eq!(total, 96);
}

#[test]
fn specific_multiplicities() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    let hemi = spectral.hemisphere_spectrum();
    let expected = [
        (0, 1), (1, 1), (2, 4), (3, 5), (4, 6),
        (5, 10), (6, 4), (7, 10), (8, 1), (9, 5), (11, 1),
    ];
    for (ev_int, mult) in expected {
        let ev = Rational::from_integer(ev_int);
        let found = hemi.iter().find(|&&(e, _)| e == ev);
        assert_eq!(found, Some(&(ev, mult)), "λ={ev_int}");
    }
}

#[test]
fn eigenvalue_10_missing() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    let ten = Rational::from_integer(10);
    assert!(!spectral.hemisphere_spectrum().iter().any(|&(ev, _)| ev == ten));
}

#[test]
fn trace_256() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    assert_eq!(spectral.hemisphere_trace(), Rational::from_integer(256));
}

#[test]
fn trace_squared_1632() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    assert_eq!(spectral.hemisphere_trace_squared(), Rational::from_integer(1632));
}

#[test]
fn gershgorin_bound_holds() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    let bound = spectral.gershgorin_upper_bound();
    assert_eq!(bound, Rational::from_integer(12));
    for &(ev, _) in spectral.hemisphere_spectrum() {
        assert!(ev >= Rational::zero());
        assert!(ev <= bound);
    }
}

#[test]
fn max_eigenvalue_11() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    assert_eq!(spectral.max_eigenvalue(), Rational::from_integer(11));
}

#[test]
fn all_eigenvalues_integer() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    assert!(spectral.all_eigenvalues_integer());
}

#[test]
fn all_eigenvalues_nonnegative() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    for &(ev, _) in spectral.hemisphere_spectrum() {
        assert!(ev >= Rational::zero());
    }
}

#[test]
fn zero_multiplicity_hemisphere_1() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    let zero_entry = spectral.hemisphere_spectrum().iter().find(|&&(ev, _)| ev.is_zero());
    assert_eq!(zero_entry, Some(&(Rational::zero(), 1)));
}

#[test]
fn zero_multiplicity_full_2() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    let zero_entry = spectral.full_spectrum().iter().find(|&&(ev, _)| ev.is_zero());
    assert_eq!(zero_entry, Some(&(Rational::zero(), 2)));
}

#[test]
fn block_m0_eigenvalues() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    let m = spectral.block_matrix(0);

    // Verify det(M₀ - λI) = 0 for λ ∈ {0, 1, 3}
    for lambda_int in [0, 1, 3] {
        let lambda = Rational::from_integer(lambda_int);
        let shifted = [
            [m[0][0] - lambda, m[0][1], m[0][2]],
            [m[1][0], m[1][1] - lambda, m[1][2]],
            [m[2][0], m[2][1], m[2][2] - lambda],
        ];
        let det = shifted[0][0] * (shifted[1][1] * shifted[2][2] - shifted[1][2] * shifted[2][1])
            - shifted[0][1] * (shifted[1][0] * shifted[2][2] - shifted[1][2] * shifted[2][0])
            + shifted[0][2] * (shifted[1][0] * shifted[2][1] - shifted[1][1] * shifted[2][0]);
        assert!(det.is_zero(), "det(M₀ - {lambda}·I) = {det}");
    }
}

#[test]
fn block_trace_det_consistency() {
    let spectral = SpectralAnalysis::from_atlas(&Atlas::new());
    for nu in [0, 2, 4, 6, 8] {
        let m = spectral.block_matrix(nu);
        let trace = m[0][0] + m[1][1] + m[2][2];
        assert_eq!(trace, Rational::from_integer(3 * nu + 4));

        let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
        assert_eq!(det, Rational::from_integer(nu * (nu + 1) * (nu + 3)));
    }
}

#[test]
fn deterministic() {
    let atlas = Atlas::new();
    let s1 = SpectralAnalysis::from_atlas(&atlas);
    let s2 = SpectralAnalysis::from_atlas(&atlas);
    assert_eq!(s1.spectral_gap(), s2.spectral_gap());
    assert_eq!(s1.hemisphere_spectrum(), s2.hemisphere_spectrum());
}
