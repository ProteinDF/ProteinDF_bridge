// SPDX-FileCopyrightText: The ProteinDF development team
// SPDX-License-Identifier: GPL-3.0-or-later

//! Geometry checks for hydrogens added by `AtomGroup::add_missing_hydrogens`.
//!
//! Every added hydrogen must sit at a chemically sensible distance from its parent heavy atom.
//! The parent is taken to be the nearest heavy atom in the same residue.

use std::path::PathBuf;

use proteindf_bridge::atom_group::AtomGroup;
use proteindf_bridge::ccd_templates::CcdTemplateDb;
use proteindf_bridge::format::Pdb;

fn test_data_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

fn is_hydrogen(a: &proteindf_bridge::atom::Atom) -> bool {
    a.atomic_number() == 1
}

fn strip_all_hydrogens(group: &mut AtomGroup) {
    let h_keys: Vec<String> = group
        .atoms()
        .filter(|(_, a)| is_hydrogen(a))
        .map(|(k, _)| k.clone())
        .collect();
    for k in h_keys {
        group.remove_atom(&k);
    }
    for (_, sub) in group.groups_mut() {
        strip_all_hydrogens(sub);
    }
}

/// Allowed (min, max) bond length in angstrom for a hydrogen bonded to the given element.
fn allowed_range(parent_atomic_number: usize) -> (f64, f64) {
    match parent_atomic_number {
        6 => (0.95, 1.30),  // C-H (CCD ideal ~1.09, plus fit residual)
        7 => (0.90, 1.10),  // N-H (CCD ideal 0.97-1.01)
        8 => (0.85, 1.05),  // O-H (ideal ~0.96)
        16 => (1.20, 1.45), // S-H (ideal ~1.34)
        _ => (0.80, 1.60),
    }
}

/// Checks every hydrogen of every leaf group (residue). Returns (hydrogen count, violations).
fn check_residues(group: &AtomGroup, path: &str, violations: &mut Vec<String>) -> usize {
    let mut checked = 0;
    if group.atoms().next().is_some() {
        let heavy: Vec<_> = group.atoms().filter(|(_, a)| !is_hydrogen(a)).collect();
        for (name, h) in group.atoms().filter(|(_, a)| is_hydrogen(a)) {
            let Some((parent_name, parent)) = heavy
                .iter()
                .min_by(|(_, a), (_, b)| {
                    a.xyz
                        .distance_from(&h.xyz)
                        .total_cmp(&b.xyz.distance_from(&h.xyz))
                })
                .map(|(n, a)| (n, a))
            else {
                continue;
            };
            let d = parent.xyz.distance_from(&h.xyz);
            let (lo, hi) = allowed_range(parent.atomic_number());
            checked += 1;
            if !(lo..=hi).contains(&d) {
                violations.push(format!(
                    "{path}/{name}: nearest heavy atom {parent_name} at {d:.3} A (allowed {lo}-{hi})"
                ));
            }
        }
    }
    for (key, sub) in group.groups() {
        checked += check_residues(sub, &format!("{path}/{key}"), violations);
    }
    checked
}

fn hydrogenate_and_check(pdb_name: &str) -> (usize, Vec<String>) {
    let pdb = Pdb::from_file(test_data_dir().join(pdb_name), None).expect("read PDB");
    let mut structure = pdb.get_atomgroup(None, None).expect("convert to AtomGroup");
    strip_all_hydrogens(&mut structure);

    let report = structure
        .add_missing_hydrogens(CcdTemplateDb::global())
        .expect("hydrogenation must succeed");
    assert!(report.total_added_hydrogens > 0);

    let mut violations = Vec::new();
    let checked = check_residues(&structure, "", &mut violations);
    (checked, violations)
}

fn assert_all_in_range(pdb_name: &str) {
    let (checked, violations) = hydrogenate_and_check(pdb_name);
    assert!(checked > 0, "no hydrogens were added to {pdb_name}");
    assert!(
        violations.is_empty(),
        "{pdb_name}: {} of {checked} added hydrogens are outside the allowed bond length range, e.g.\n{}",
        violations.len(),
        violations
            .iter()
            .take(10)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

#[test]
fn test_added_hydrogen_bond_lengths_1hls() {
    assert_all_in_range("1hls.pdb");
}

#[test]
fn test_added_hydrogen_bond_lengths_2fb4() {
    assert_all_in_range("2FB4.pdb");
}

#[test]
fn test_added_hydrogen_bond_lengths_2mgo() {
    assert_all_in_range("2MGO.pdb");
}
