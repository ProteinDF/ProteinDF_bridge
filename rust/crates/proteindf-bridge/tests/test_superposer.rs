// SPDX-FileCopyrightText: The ProteinDF development team
// SPDX-License-Identifier: GPL-3.0-or-later

use proteindf_bridge::atom::Atom;
use proteindf_bridge::atom_group::AtomGroup;
use proteindf_bridge::format::Pdb;
use proteindf_bridge::matrix::Matrix;
use proteindf_bridge::position::Position;
use proteindf_bridge::superposer::Superposer;
use std::path::PathBuf;

fn make_atom(name: &str, xyz: Position) -> Atom {
    let mut a = Atom::new_with_pos("C", xyz).unwrap();
    a.name = name.to_string();
    a
}

fn create_test_atom_groups() -> (AtomGroup, AtomGroup) {
    let mut ag1 = AtomGroup::new();
    ag1.name = "mol1".to_string();
    ag1.set_atom("A1", make_atom("A1", Position::new(1.0, 1.0, 1.0)));
    ag1.set_atom("A2", make_atom("A2", Position::new(1.0, -1.0, -1.0)));
    ag1.set_atom("A3", make_atom("A3", Position::new(-1.0, 1.0, -1.0)));
    ag1.set_atom("A4", make_atom("A4", Position::new(-1.0, -1.0, 1.0)));

    // Translated: (x+1.0, y+2.0, z+3.0)
    let mut ag2 = AtomGroup::new();
    ag2.name = "mol2".to_string();
    ag2.set_atom("A1", make_atom("A1", Position::new(2.0, 3.0, 4.0)));
    ag2.set_atom("A2", make_atom("A2", Position::new(2.0, 1.0, 2.0)));
    ag2.set_atom("A3", make_atom("A3", Position::new(0.0, 3.0, 2.0)));
    ag2.set_atom("A4", make_atom("A4", Position::new(0.0, 1.0, 4.0)));

    (ag1, ag2)
}

#[test]
fn test_superposer_rmsd_and_centers() {
    let (ag1, ag2) = create_test_atom_groups();
    let sp = Superposer::new(&ag1, &ag2).unwrap();

    assert_eq!(sp.num_of_positions(), 4);
    assert!((sp.rmsd() - 0.0).abs() < 1e-5);

    let c1 = sp.center1();
    assert!((c1.x - 0.0).abs() < 1e-6);
    assert!((c1.y - 0.0).abs() < 1e-6);
    assert!((c1.z - 0.0).abs() < 1e-6);

    let c2 = sp.center2();
    assert!((c2.x - 1.0).abs() < 1e-6);
    assert!((c2.y - 2.0).abs() < 1e-6);
    assert!((c2.z - 3.0).abs() < 1e-6);

    // Rotation matrix should be Identity (within numerical precision)
    let rot = sp.rotation_mat();
    for r in 0..3 {
        for c in 0..3 {
            let expected = if r == c { 1.0 } else { 0.0 };
            assert!(
                (rot.get(r, c).unwrap() - expected).abs() < 1e-6,
                "rot({}, {}) = {}, expected {}",
                r,
                c,
                rot.get(r, c).unwrap(),
                expected
            );
        }
    }
}

#[test]
fn test_superposer_superimpose() {
    let (ag1, ag2) = create_test_atom_groups();
    let sp = Superposer::new(&ag1, &ag2).unwrap();

    let superimposed = sp.superimpose(&ag1).unwrap();
    assert_eq!(superimposed.get_number_of_atoms(), 4);

    for key in &["A1", "A2", "A3", "A4"] {
        let p1 = superimposed.get_atom(key).unwrap().xyz;
        let p2 = ag2.get_atom(key).unwrap().xyz;
        let dist = p1.distance_from(&p2);
        assert!(dist < 1e-4, "dist for {} was {}", key, dist);
    }
}

#[test]
fn test_superposer_rotation() {
    let (ag1, _) = create_test_atom_groups();

    // Rotate ag1 90 degrees around Z: (x, y, z) -> (-y, x, z) + (5.0, 2.0, -3.0)
    let mut ag2 = AtomGroup::new();
    ag2.name = "mol2".to_string();
    ag2.set_atom(
        "A1",
        make_atom("A1", Position::new(-1.0 + 5.0, 1.0 + 2.0, 1.0 - 3.0)),
    );
    ag2.set_atom(
        "A2",
        make_atom("A2", Position::new(1.0 + 5.0, 1.0 + 2.0, -1.0 - 3.0)),
    );
    ag2.set_atom(
        "A3",
        make_atom("A3", Position::new(-1.0 + 5.0, -1.0 + 2.0, -1.0 - 3.0)),
    );
    ag2.set_atom(
        "A4",
        make_atom("A4", Position::new(1.0 + 5.0, -1.0 + 2.0, 1.0 - 3.0)),
    );

    let sp = Superposer::new(&ag1, &ag2).unwrap();
    assert!(sp.rmsd() < 1e-10);

    // Rotation matrix should be:
    // [ 0 -1  0]
    // [ 1  0  0]
    // [ 0  0  1]
    let rot = sp.rotation_mat();
    let expected = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    for (r, row) in expected.iter().enumerate() {
        for (c, &exp_val) in row.iter().enumerate() {
            assert!(
                (rot.get(r, c).unwrap() - exp_val).abs() < 1e-6,
                "rot({}, {}) = {}, expected {}",
                r,
                c,
                rot.get(r, c).unwrap(),
                exp_val
            );
        }
    }

    let superimposed = sp.superimpose(&ag1).unwrap();
    for key in &["A1", "A2", "A3", "A4"] {
        let p1 = superimposed.get_atom(key).unwrap().xyz;
        let p2 = ag2.get_atom(key).unwrap().xyz;
        assert!(p1.distance_from(&p2) < 1e-4);
    }
}

#[test]
fn test_superposer_with_real_pdb_1hls() {
    let pdb_path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/1hls.pdb");
    let pdb = Pdb::from_file(&pdb_path, None).unwrap();
    let ag1 = pdb.get_atomgroup(None, None).unwrap();

    // 1. Translation test: shift by (10.0, -5.0, 3.0)
    let mut ag2 = ag1.clone();
    ag2.shift_by(Position::new(10.0, -5.0, 3.0));

    let sp = Superposer::new(&ag1, &ag2).unwrap();
    assert_eq!(sp.num_of_positions(), 782);
    assert!(sp.rmsd() < 1e-10);

    let rot = sp.rotation_mat();
    for r in 0..3 {
        for c in 0..3 {
            let expected = if r == c { 1.0 } else { 0.0 };
            assert!((rot.get(r, c).unwrap() - expected).abs() < 1e-6);
        }
    }

    // 2. Rotation test: rotate by 90 degrees around Z and shift
    let mut rot_z = Matrix::new(3, 3);
    rot_z.set(0, 1, -1.0);
    rot_z.set(1, 0, 1.0);
    rot_z.set(2, 2, 1.0);

    let mut ag3 = ag1.clone();
    ag3.rotate(&rot_z).unwrap();
    ag3.shift_by(Position::new(5.0, -3.0, 2.0));

    let sp_rot = Superposer::new(&ag1, &ag3).unwrap();
    assert_eq!(sp_rot.num_of_positions(), 782);
    assert!(sp_rot.rmsd() < 1e-10);

    let rot3 = sp_rot.rotation_mat();
    let expected = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    for (r, row) in expected.iter().enumerate() {
        for (c, &exp_val) in row.iter().enumerate() {
            assert!((rot3.get(r, c).unwrap() - exp_val).abs() < 1e-6);
        }
    }
}

#[test]
fn test_superposer_no_common_atoms_error() {
    let mut ag1 = AtomGroup::new();
    ag1.set_atom("A1", make_atom("A1", Position::new(1.0, 1.0, 1.0)));

    let mut ag2 = AtomGroup::new();
    ag2.set_atom("B1", make_atom("B1", Position::new(2.0, 2.0, 2.0)));

    let result = Superposer::new(&ag1, &ag2);
    assert!(result.is_err());
}

#[test]
fn test_superposer_collinear_tolerance_constant() {
    assert_eq!(Superposer::COLLINEARITY_TOLERANCE_ANGSTROM, 1e-4);

    // 3 points exactly collinear
    let mut ag1 = AtomGroup::new();
    ag1.set_atom("A1", make_atom("A1", Position::new(0.0, 0.0, 0.0)));
    ag1.set_atom("A2", make_atom("A2", Position::new(1.0, 0.0, 0.0)));
    ag1.set_atom("A3", make_atom("A3", Position::new(2.0, 0.0, 0.0)));

    let mut ag2 = AtomGroup::new();
    ag2.set_atom("A1", make_atom("A1", Position::new(0.0, 1.0, 0.0)));
    ag2.set_atom("A2", make_atom("A2", Position::new(1.0, 1.0, 0.0)));
    ag2.set_atom("A3", make_atom("A3", Position::new(2.0, 1.0, 0.0)));

    let res = Superposer::new(&ag1, &ag2);
    assert!(res.is_err());
    let err_msg = res.err().unwrap().to_string();
    assert!(err_msg.contains("collinear or degenerate"));
}

/// Rotates `p` by `angle` radians around the (unit) `axis` (Rodrigues' formula).
fn rotate_about_axis(p: [f64; 3], axis: [f64; 3], angle: f64) -> [f64; 3] {
    let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let k = [axis[0] / n, axis[1] / n, axis[2] / n];
    let (s, c) = angle.sin_cos();
    let dot = k[0] * p[0] + k[1] * p[1] + k[2] * p[2];
    let cross = [
        k[1] * p[2] - k[2] * p[1],
        k[2] * p[0] - k[0] * p[2],
        k[0] * p[1] - k[1] * p[0],
    ];
    [
        p[0] * c + cross[0] * s + k[0] * dot * (1.0 - c),
        p[1] * c + cross[1] * s + k[1] * dot * (1.0 - c),
        p[2] * c + cross[2] * s + k[2] * dot * (1.0 - c),
    ]
}

/// Three points are always coplanar, so the covariance matrix has rank 2. The fit must still be
/// a proper rigid rotation: a point *outside* the plane has to keep its distance to the fitted
/// points (this used to come out wrong because the null direction was normalized from noise).
#[test]
fn test_superposer_three_coplanar_points_is_proper_rotation() {
    let triangle = [[0.0, 0.0, 0.0], [1.52, 0.0, 0.0], [2.2, 1.33, 0.0]];
    // A point above the plane (like a hydrogen on a tetrahedral carbon).
    let probe = [0.6, 0.9, 0.95];

    let cases = [
        ([1.0, 2.0, 3.0], 1.1),
        ([0.0, 0.0, 1.0], 2.6),
        ([1.0, 0.0, 0.0], -0.7),
        ([-2.0, 1.0, 0.5], 3.0),
        ([0.3, -1.0, 2.0], 0.05),
    ];
    let shift = [5.0, -3.0, 7.5];

    for (axis, angle) in cases {
        let mut ag1 = AtomGroup::new();
        let mut ag2 = AtomGroup::new();
        for (i, p) in triangle.iter().enumerate() {
            let name = format!("P{i}");
            ag1.set_atom(&name, make_atom(&name, Position::new(p[0], p[1], p[2])));
            let q = rotate_about_axis(*p, axis, angle);
            ag2.set_atom(
                &name,
                make_atom(
                    &name,
                    Position::new(q[0] + shift[0], q[1] + shift[1], q[2] + shift[2]),
                ),
            );
        }

        let sp = Superposer::new(&ag1, &ag2).unwrap();
        assert!(
            sp.rmsd() < 1e-8,
            "axis {axis:?} angle {angle}: rmsd {}",
            sp.rmsd()
        );

        // The rotation matrix must be orthogonal with determinant +1.
        let rot = sp.rotation_mat();
        let m = |r: usize, c: usize| rot.get(r, c).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                let dot: f64 = (0..3).map(|k| m(i, k) * m(j, k)).sum();
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (dot - expected).abs() < 1e-8,
                    "axis {axis:?} angle {angle}: R*R^T[{i}][{j}] = {dot}"
                );
            }
        }
        let det = m(0, 0) * (m(1, 1) * m(2, 2) - m(1, 2) * m(2, 1))
            - m(0, 1) * (m(1, 0) * m(2, 2) - m(1, 2) * m(2, 0))
            + m(0, 2) * (m(1, 0) * m(2, 1) - m(1, 1) * m(2, 0));
        assert!(
            (det - 1.0).abs() < 1e-8,
            "axis {axis:?} angle {angle}: det {det}"
        );

        // The out-of-plane probe must land exactly where the true rotation puts it.
        let q = rotate_about_axis(probe, axis, angle);
        let expected = Position::new(q[0] + shift[0], q[1] + shift[1], q[2] + shift[2]);
        let got = sp
            .transform_position(&Position::new(probe[0], probe[1], probe[2]))
            .unwrap();
        assert!(
            got.distance_from(&expected) < 1e-6,
            "axis {axis:?} angle {angle}: probe moved to {got:?}, expected {expected:?}"
        );
    }
}

/// Four or more points that lie exactly in one plane (a hydroxyphenyl-like ring, as in Tyr)
/// also give a rank-2 covariance. The fit must stay a proper rotation and move an
/// out-of-plane point to the right place.
#[test]
fn test_superposer_many_coplanar_points_is_proper_rotation() {
    let ring = [
        [1.40, 0.00, 0.0],
        [0.70, 1.21, 0.0],
        [-0.70, 1.21, 0.0],
        [-1.40, 0.00, 0.0],
        [-0.70, -1.21, 0.0],
        [0.70, -1.21, 0.0],
        [2.76, 0.00, 0.0], // the hydroxyl O, still in the ring plane
    ];
    let probe = [2.9, 0.3, 0.9];
    let shift = [-4.0, 2.5, 6.0];

    for (axis, angle) in [
        ([1.0, 2.0, 3.0], 1.1),
        ([0.0, 1.0, 0.0], 2.9),
        ([1.0, 1.0, 0.0], -0.4),
    ] {
        let mut ag1 = AtomGroup::new();
        let mut ag2 = AtomGroup::new();
        for (i, p) in ring.iter().enumerate() {
            let name = format!("R{i}");
            ag1.set_atom(&name, make_atom(&name, Position::new(p[0], p[1], p[2])));
            let q = rotate_about_axis(*p, axis, angle);
            ag2.set_atom(
                &name,
                make_atom(
                    &name,
                    Position::new(q[0] + shift[0], q[1] + shift[1], q[2] + shift[2]),
                ),
            );
        }

        let sp = Superposer::new(&ag1, &ag2).unwrap();
        assert!(sp.rmsd() < 1e-8, "axis {axis:?}: rmsd {}", sp.rmsd());

        let rot = sp.rotation_mat();
        let m = |r: usize, c: usize| rot.get(r, c).unwrap();
        let det = m(0, 0) * (m(1, 1) * m(2, 2) - m(1, 2) * m(2, 1))
            - m(0, 1) * (m(1, 0) * m(2, 2) - m(1, 2) * m(2, 0))
            + m(0, 2) * (m(1, 0) * m(2, 1) - m(1, 1) * m(2, 0));
        assert!((det - 1.0).abs() < 1e-8, "axis {axis:?}: det {det}");

        let q = rotate_about_axis(probe, axis, angle);
        let expected = Position::new(q[0] + shift[0], q[1] + shift[1], q[2] + shift[2]);
        let got = sp
            .transform_position(&Position::new(probe[0], probe[1], probe[2]))
            .unwrap();
        assert!(
            got.distance_from(&expected) < 1e-6,
            "axis {axis:?}: probe moved to {got:?}, expected {expected:?}"
        );
    }
}
