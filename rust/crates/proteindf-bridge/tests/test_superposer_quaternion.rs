// SPDX-FileCopyrightText: The ProteinDF development team
// SPDX-License-Identifier: GPL-3.0-or-later

use proteindf_bridge::atom::Atom;
use proteindf_bridge::atom_group::AtomGroup;
use proteindf_bridge::format::Pdb;
use proteindf_bridge::position::Position;
use proteindf_bridge::superposer::Superposer;
use proteindf_bridge::{SuperposerQuaternion, Superposer_quaternion};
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
fn test_quaternion_rmsd_and_calc() {
    let (ag1, ag2) = create_test_atom_groups();
    let sq = SuperposerQuaternion::new(&ag1, &ag2).unwrap();

    let rmsd = sq.rmsd();
    assert!((rmsd - 0.0).abs() < 1e-5);
    assert!((sq.calc() - rmsd).abs() < 1e-12);
}

#[test]
fn test_quaternion_rotation_mat() {
    let (ag1, ag2) = create_test_atom_groups();
    // Test alias Superposer_quaternion
    let sq = Superposer_quaternion::new(&ag1, &ag2).unwrap();

    let rot_mat = sq.rotation_mat();
    assert_eq!(rot_mat.rows(), 3);
    assert_eq!(rot_mat.cols(), 3);

    for r in 0..3 {
        for c in 0..3 {
            let expected = if r == c { 1.0 } else { 0.0 };
            assert!(
                (rot_mat.get(r, c).unwrap() - expected).abs() < 1e-6,
                "rot({}, {}) = {}, expected {}",
                r,
                c,
                rot_mat.get(r, c).unwrap(),
                expected
            );
        }
    }
}

#[test]
fn test_quaternion_superimpose() {
    let (ag1, ag2) = create_test_atom_groups();
    let sq = SuperposerQuaternion::new(&ag1, &ag2).unwrap();

    let superimposed = sq.superimpose(&ag1).unwrap();
    assert_eq!(superimposed.get_number_of_atoms(), 4);

    for key in &["A1", "A2", "A3", "A4"] {
        let p1 = superimposed.get_atom(key).unwrap().xyz;
        let p2 = ag2.get_atom(key).unwrap().xyz;
        let dist = p1.distance_from(&p2);
        assert!(dist < 1e-4, "dist for {} was {}", key, dist);
    }
}

#[test]
fn test_quaternion_with_rotation_and_agreement_with_kabsch() {
    // Non-symmetric positions with 90-degree rotation around X + translation
    let mut ag1 = AtomGroup::new();
    ag1.set_atom("A1", make_atom("A1", Position::new(1.2, 2.3, 3.4)));
    ag1.set_atom("A2", make_atom("A2", Position::new(4.5, 1.1, 0.2)));
    ag1.set_atom("A3", make_atom("A3", Position::new(0.1, 5.6, 2.7)));
    ag1.set_atom("A4", make_atom("A4", Position::new(3.3, 0.4, 6.1)));

    // Rotate 90 deg around X: (x, y, z) -> (x, -z, y) + (2.0, 3.0, 4.0)
    let mut ag2 = AtomGroup::new();
    ag2.set_atom(
        "A1",
        make_atom("A1", Position::new(1.2 + 2.0, -3.4 + 3.0, 2.3 + 4.0)),
    );
    ag2.set_atom(
        "A2",
        make_atom("A2", Position::new(4.5 + 2.0, -0.2 + 3.0, 1.1 + 4.0)),
    );
    ag2.set_atom(
        "A3",
        make_atom("A3", Position::new(0.1 + 2.0, -2.7 + 3.0, 5.6 + 4.0)),
    );
    ag2.set_atom(
        "A4",
        make_atom("A4", Position::new(3.3 + 2.0, -6.1 + 3.0, 0.4 + 4.0)),
    );

    let sq = SuperposerQuaternion::new(&ag1, &ag2).unwrap();
    let sp = Superposer::new(&ag1, &ag2).unwrap();

    // Both methods should achieve RMSD near 0.0
    assert!(sq.rmsd() < 1e-10, "sq.rmsd was {}", sq.rmsd());
    assert!(sp.rmsd() < 1e-10, "sp.rmsd was {}", sp.rmsd());
    assert!(
        (sq.rmsd() - sp.rmsd()).abs() < 1e-10,
        "RMSD difference between quaternion and Kabsch: {}",
        (sq.rmsd() - sp.rmsd()).abs()
    );

    // Rotation matrices should agree
    let rot_q = sq.rotation_mat();
    let rot_k = sp.rotation_mat();
    for r in 0..3 {
        for c in 0..3 {
            assert!(
                (rot_q.get(r, c).unwrap() - rot_k.get(r, c).unwrap()).abs() < 1e-6,
                "Rotation matrix mismatch at ({}, {}): quaternion={}, kabsch={}",
                r,
                c,
                rot_q.get(r, c).unwrap(),
                rot_k.get(r, c).unwrap()
            );
        }
    }
}

#[test]
fn test_quaternion_with_real_pdb_1hls() {
    let pdb_path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/1hls.pdb");
    let pdb = Pdb::from_file(&pdb_path, None).unwrap();
    let ag1 = pdb.get_atomgroup(None, None).unwrap();

    let mut ag2 = ag1.clone();
    ag2.shift_by(Position::new(10.0, -5.0, 3.0));

    let sq = SuperposerQuaternion::new(&ag1, &ag2).unwrap();
    assert_eq!(sq.num_of_positions(), 782);
    assert!(sq.rmsd() < 1e-10);

    let rot = sq.rotation_mat();
    for r in 0..3 {
        for c in 0..3 {
            let expected = if r == c { 1.0 } else { 0.0 };
            assert!((rot.get(r, c).unwrap() - expected).abs() < 1e-6);
        }
    }
}

#[test]
fn test_quaternion_no_common_atoms_error() {
    let mut ag1 = AtomGroup::new();
    ag1.set_atom("A1", make_atom("A1", Position::new(1.0, 1.0, 1.0)));

    let mut ag2 = AtomGroup::new();
    ag2.set_atom("B1", make_atom("B1", Position::new(2.0, 2.0, 2.0)));

    let result = SuperposerQuaternion::new(&ag1, &ag2);
    assert!(result.is_err());
}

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

/// Coplanar point sets are fine for the quaternion method: the rotation is determined and the
/// fit keeps an out-of-plane point in the right place.
#[test]
fn test_quaternion_coplanar_points_superpose() {
    let sets: [(&str, Vec<[f64; 3]>); 2] = [
        (
            "coplanar 3",
            vec![[0.0, 0.0, 0.0], [1.52, 0.0, 0.0], [2.2, 1.33, 0.0]],
        ),
        (
            "coplanar 6",
            vec![
                [0.0, 0.0, 0.0],
                [1.5, 0.0, 0.0],
                [0.4, 1.3, 0.0],
                [2.2, 2.1, 0.0],
                [-1.0, 1.7, 0.0],
                [3.0, -1.0, 0.0],
            ],
        ),
    ];
    let probe = [0.6, 0.9, 0.95];
    let (axis, angle) = ([1.0, 2.0, 3.0], 1.1);
    let shift = [5.0, -3.0, 2.0];
    let place = |p: [f64; 3]| {
        let q = rotate_about_axis(p, axis, angle);
        Position::new(q[0] + shift[0], q[1] + shift[1], q[2] + shift[2])
    };

    for (label, pts) in sets {
        let mut ag1 = AtomGroup::new();
        let mut ag2 = AtomGroup::new();
        for (i, p) in pts.iter().enumerate() {
            let name = format!("P{i}");
            ag1.set_atom(&name, make_atom(&name, Position::new(p[0], p[1], p[2])));
            ag2.set_atom(&name, make_atom(&name, place(*p)));
        }
        let sq = SuperposerQuaternion::new(&ag1, &ag2).unwrap();
        assert!(sq.rmsd() < 1e-8, "{label}: rmsd {}", sq.rmsd());

        let mut probe_group = AtomGroup::new();
        probe_group.set_atom(
            "X",
            make_atom("X", Position::new(probe[0], probe[1], probe[2])),
        );
        let moved_probe = sq.superimpose(&probe_group).unwrap();
        let d = moved_probe
            .get_atom("X")
            .unwrap()
            .xyz
            .distance_from(&place(probe));
        assert!(d < 1e-6, "{label}: probe is {d} A off");
    }
}

/// A collinear (or too small) point set leaves the rotation about the line undetermined, so
/// the fit is rejected instead of silently returning one arbitrary rotation.
#[test]
fn test_quaternion_rejects_collinear_and_too_few_points() {
    let line = [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [3.0, 0.0, 0.0]];
    let cases: [(&str, &[[f64; 3]]); 3] = [
        ("collinear 3", &line),
        ("two points", &line[..2]),
        ("one point", &line[..1]),
    ];
    for (label, pts) in cases {
        let mut ag1 = AtomGroup::new();
        let mut ag2 = AtomGroup::new();
        for (i, p) in pts.iter().enumerate() {
            let name = format!("P{i}");
            ag1.set_atom(&name, make_atom(&name, Position::new(p[0], p[1], p[2])));
            ag2.set_atom(
                &name,
                make_atom(&name, Position::new(p[0] + 1.0, p[1] - 2.0, p[2] + 0.5)),
            );
        }
        let err = SuperposerQuaternion::new(&ag1, &ag2)
            .err()
            .unwrap_or_else(|| panic!("{label}: expected an error"));
        assert!(
            err.to_string().contains("collinear or degenerate"),
            "{label}: {err}"
        );
    }
}
