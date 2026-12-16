// SPDX-FileCopyrightText: The ProteinDF development team
// SPDX-License-Identifier: GPL-3.0-or-later

//! Amber-compatible hydrogenation: disulfide `SG` without `HG`, and a selectable protonation
//! of the chain termini (`"charged"` = `NH3+`/`COO-`, `"neutral"` = `NH2`/`COOH`).
//!
//! Uses oxytocin (2MGO: 9 residues, `SSBOND` between Cys1 and Cys6, C-terminal GLY with `OXT`).

use std::path::PathBuf;

use proteindf_bridge::atom_group::AtomGroup;
use proteindf_bridge::ccd_templates::CcdTemplateDb;
use proteindf_bridge::error::BridgeError;
use proteindf_bridge::format::Pdb;
use proteindf_bridge::position::Position;

fn test_data_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

fn strip_all_hydrogens(group: &mut AtomGroup) {
    let h_keys: Vec<String> = group
        .atoms()
        .filter(|(_, a)| a.atomic_number() == 1)
        .map(|(k, _)| k.clone())
        .collect();
    for k in h_keys {
        group.remove_atom(&k);
    }
    for (_, sub) in group.groups_mut() {
        strip_all_hydrogens(sub);
    }
}

/// Loads model 1 of 2MGO without hydrogens, as a standalone structure.
fn load_oxytocin() -> AtomGroup {
    let pdb = Pdb::from_file(test_data_dir().join("2MGO.pdb"), None).expect("read 2MGO.pdb");
    let structure = pdb.get_atomgroup(None, None).expect("convert to AtomGroup");
    let mut model = structure
        .get_group("model_1")
        .expect("model_1 must exist")
        .clone();
    strip_all_hydrogens(&mut model);
    model
}

fn residue<'a>(model: &'a AtomGroup, key: &str) -> &'a AtomGroup {
    model
        .get_group("A")
        .expect("chain A")
        .get_group(key)
        .unwrap_or_else(|| panic!("residue {key} must exist"))
}

fn residue_mut<'a>(model: &'a mut AtomGroup, key: &str) -> &'a mut AtomGroup {
    model
        .get_group_mut("A")
        .expect("chain A")
        .get_group_mut(key)
        .unwrap_or_else(|| panic!("residue {key} must exist"))
}

// 1. Default (charged): disulfide SG has no HG, the C-terminus has no HXT, the N-terminus is NH3+.
#[test]
fn test_default_is_amber_compatible() {
    let db = CcdTemplateDb::global();
    let mut model = load_oxytocin();
    model.add_missing_hydrogens(db).expect("hydrogenate");

    // Cys1 and Cys6 are bonded through their SG atoms (SSBOND, 2.04 A).
    for key in ["1", "6"] {
        let cys = residue(&model, key);
        assert_eq!(cys.name, "CYS");
        assert!(cys.has_atom("SG"));
        assert!(
            !cys.has_atom("HG"),
            "disulfide Cys{key} must not carry an HG"
        );
        assert!(
            cys.has_atom("HA"),
            "the other hydrogens must still be added"
        );
        assert!(cys.has_atom("HB2") && cys.has_atom("HB3"));
    }

    // C-terminal glycine: carboxylate, no HXT.
    let gly = residue(&model, "9");
    assert!(gly.has_atom("OXT"));
    assert!(!gly.has_atom("HXT"), "charged C-terminus must not have HXT");

    // N-terminal Cys1: NH3+.
    let nterm = residue(&model, "1");
    for h in ["H1", "H2", "H3"] {
        assert!(nterm.has_atom(h), "charged N-terminus must have {h}");
    }

    // Internal residues keep their backbone amide hydrogen.
    assert!(residue(&model, "4").has_atom("H"));
}

// 2. Neutral: NH2 and COOH.
#[test]
fn test_neutral_termini() {
    let db = CcdTemplateDb::global();
    let mut model = load_oxytocin();
    model
        .add_missing_hydrogens_with_options(db, "auto", "neutral")
        .expect("hydrogenate");

    let gly = residue(&model, "9");
    assert!(gly.has_atom("HXT"), "neutral C-terminus must have HXT");

    let nterm = residue(&model, "1");
    assert!(nterm.has_atom("H1") && nterm.has_atom("H2"));
    assert!(
        !nterm.has_atom("H3"),
        "neutral N-terminus is NH2: no H3 expected"
    );

    // The disulfide rule does not depend on the termini mode.
    assert!(!residue(&model, "1").has_atom("HG"));
    assert!(!residue(&model, "6").has_atom("HG"));
}

// 3. Explicit "charged" equals the default.
#[test]
fn test_explicit_charged_matches_default() {
    let db = CcdTemplateDb::global();
    let mut a = load_oxytocin();
    let mut b = load_oxytocin();
    let ra = a.add_missing_hydrogens(db).expect("default");
    let rb = b
        .add_missing_hydrogens_with_options(db, "auto", "charged")
        .expect("charged");
    assert_eq!(ra.total_added_hydrogens, rb.total_added_hydrogens);
    assert_eq!(ra.hydrogenated_residues, rb.hydrogenated_residues);
}

// 4. A cysteine that is NOT in a disulfide bond still gets its HG.
#[test]
fn test_free_cysteine_keeps_hg() {
    let db = CcdTemplateDb::global();
    let mut model = load_oxytocin();

    // Pull the SG of Cys6 away from Cys1 so that neither is disulfide bonded any more.
    let sg = residue_mut(&mut model, "6")
        .get_atom_mut("SG")
        .expect("SG of Cys6");
    sg.xyz += Position::new(6.0, 0.0, 0.0);

    model.add_missing_hydrogens(db).expect("hydrogenate");
    assert!(
        residue(&model, "1").has_atom("HG"),
        "free Cys1 must carry an HG"
    );
    assert!(
        residue(&model, "6").has_atom("HG"),
        "free Cys6 must carry an HG"
    );
}

// 5. Unsupported values are rejected.
#[test]
fn test_invalid_termini_is_rejected() {
    let db = CcdTemplateDb::global();
    let mut model = load_oxytocin();
    let err = model
        .add_missing_hydrogens_with_options(db, "auto", "zwitterion")
        .expect_err("unknown termini must fail");
    assert!(matches!(err, BridgeError::ValueError { .. }), "{err:?}");
}
