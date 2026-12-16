#!/usr/bin/env python
# -*- coding: utf-8 -*-

# SPDX-FileCopyrightText: The ProteinDF development team
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Test suite for PR#46:
Validation of PyO3 bindings for Hydrogenation:
1. AtomGroup.add_missing_hydrogens(db=None) on 1hls.pdb and mmCIF roundtrip
2. OverallHydrogenationReport and per-residue HydrogenationReport inspection
3. Resilience to crystal waters (skipped_residues)
4. Detection of missing sidechain templates on modified residues (step_errors)
5. Non-destructive behavior on subtree copies (in-place modification guarantee)
"""

import os
import tempfile
import unittest

import proteindf_bridge.rs as rs_br

DATA_DIR = os.path.abspath(
    os.path.join(
        os.path.dirname(__file__),
        "..",
        "rust",
        "crates",
        "proteindf-bridge",
        "tests",
        "data",
    )
)


def count_all_hydrogens(group: rs_br.AtomGroup) -> int:
    """Recursively counts all hydrogen atoms in an AtomGroup."""
    direct = sum(
        1
        for _key, atom in group.atoms()
        if atom.atomic_number == 1 or atom.symbol == "H"
    )
    sub = sum(count_all_hydrogens(subgroup) for _key, subgroup in group.groups())
    return direct + sub


class TestRsHydrogenation(unittest.TestCase):
    """Tests for Phase 10 / PR#46: Hydrogenation bindings and reports."""

    def setUp(self):
        self.tmp_files = []

    def tearDown(self):
        for f in self.tmp_files:
            if os.path.exists(f):
                try:
                    os.remove(f)
                except OSError:
                    pass

    def _get_tmp_path(self, suffix=".cif"):
        fd, path = tempfile.mkstemp(suffix=suffix)
        os.close(fd)
        self.tmp_files.append(path)
        return path

    def _load_1hls(self) -> rs_br.AtomGroup:
        pdb_path = os.path.join(DATA_DIR, "1hls.pdb")
        pdb = rs_br.Pdb()
        pdb.load(pdb_path)
        return pdb.get_atomgroup()

    def test_hydrogenation_pipeline_roundtrip_1hls(self):
        """
        PR#46 Criterion 1:
        1hls.pdb load -> setup() -> add_missing_hydrogens() -> SimpleMmcif.save_structure() -> reload
        roundtrip verification against Rust baseline criteria.

        Referenced Rust tests:
          test_mmcif_writer.rs::test_hydrogenation_pipeline_roundtrip (lines 275-309)
          test_orchestrator.rs::test_hydrogenate_partial_existing_hydrogens (lines 122-143)
          test_orchestrator.rs::test_hydrogenate_1hls_full_structure (lines 45-119)

        Baseline criteria verified from Rust tests:
          1. 1hls.pdb natively has 379 hydrogens (lacking e.g. GLU A4 HE2 and some terminal hydrogens).
          2. add_missing_hydrogens() adds exactly 4 missing hydrogens (383 - 379 = 4): the default has charged
             termini (no HXT) and no HG on the disulfide-bonded Cys, 8 fewer than the former default.
          3. Total added = 4, total removed = 0; 4 residues modified (e.g. GLU A4 receives HE2).
          4. Final total hydrogen count across all 51 residues = 383.
          5. Saving to mmCIF and reloading retains exact hydrogen count (test_mmcif_writer.rs) matching the 383 hydrogens baseline (test_orchestrator.rs) and all atoms.
        """
        structure = self._load_1hls()

        # Baseline: 1hls.pdb has 379 native hydrogens
        init_h = count_all_hydrogens(structure)
        self.assertEqual(
            init_h,
            379,
            "1hls.pdb must have exactly 379 native hydrogens (test_orchestrator.rs line 132)",
        )

        # Bond setup
        structure.setup()

        # Hydrogenation with default built-in DB
        report = structure.add_missing_hydrogens()

        # Verify report values against test_orchestrator.rs lines 136-143
        self.assertEqual(report.total_added_hydrogens, 4)
        self.assertEqual(report.total_removed_hydrogens, 0)
        self.assertEqual(
            report.hydrogenated_residues,
            4,
            "4 residues were missing hydrogens in 1hls.pdb natively",
        )
        self.assertEqual(len(report.skipped_residues), 0)
        self.assertEqual(len(report.step_errors), 0)

        # Final structure hydrogen count = 383
        final_h = count_all_hydrogens(structure)
        self.assertEqual(
            final_h,
            383,
            "1hls must have 383 total hydrogens after hydrogenation (test_orchestrator.rs line 142)",
        )

        # Verify residue addition: GLU A4 received HE2
        self.assertIn("/model_1/A/4/", report.residue_reports)
        res_a4_rep = report.residue_reports["/model_1/A/4/"]
        self.assertEqual(res_a4_rep.added_hydrogens, 1)
        self.assertEqual(res_a4_rep.added_atom_names, ["HE2"])

        # Save to mmCIF and reload (test_mmcif_writer.rs lines 294-309)
        tmp_cif = self._get_tmp_path(".cif")
        rs_br.SimpleMmcif.save_structure(structure, tmp_cif)

        reloaded_cif = rs_br.SimpleMmcif(tmp_cif)
        reloaded_struct = reloaded_cif.get_structure_atomgroup()

        reloaded_h = count_all_hydrogens(reloaded_struct)
        # 383 total hydrogens baseline from test_orchestrator.rs line 142;
        # roundtrip equality between saved and reloaded structure verified per test_mmcif_writer.rs line 306
        self.assertEqual(
            reloaded_h,
            final_h,
            "Reloaded mmCIF structure must preserve all hydrogens (test_mmcif_writer.rs line 306)",
        )
        self.assertEqual(
            reloaded_h,
            383,
            "Total hydrogens must match 383 baseline from test_orchestrator.rs line 142",
        )
        self.assertEqual(
            reloaded_struct.get_number_of_all_atoms(),
            structure.get_number_of_all_atoms(),
            "Reloaded mmCIF structure must have identical total atom count",
        )

    def test_hydrogenate_water_hoh_resilient_skipped_residues(self):
        """
        PR#46 Criterion 2:
        Resilience against components with insufficient heavy atoms (such as HOH water).
        Water must be safely skipped and recorded in skipped_residues, without aborting
        the hydrogenation of neighboring amino acids.

        Referenced Rust test:
          test_orchestrator.rs::test_hydrogenate_water_hoh_resilient (lines 150-208)

        Baseline criteria verified from Rust test:
          1. ALA residue (path /model_1/A/1/) is hydrogenated (hydrogenated_residues == 1).
          2. HOH water (path /model_1/A/2/) is recorded in skipped_residues (len == 1).
          3. Skipped reason explains heavy atom deficiency ("common heavy atoms" or "Sidechain/general hydrogenation").
          4. HOH is NOT in residue_reports (no double-counting).
        """
        chain = rs_br.AtomGroup(name="A")
        chain.path = "/model_1/A/"

        # Residue 1: ALA (N, CA, C, O, CB)
        res_ala = rs_br.AtomGroup(name="ALA")
        res_ala.path = "/model_1/A/1/"

        n = rs_br.Atom("N")
        n.name = "N"
        n.xyz = [0.0, 0.0, 0.0]
        res_ala["N"] = n

        ca = rs_br.Atom("C")
        ca.name = "CA"
        ca.xyz = [1.46, 0.0, 0.0]
        res_ala["CA"] = ca

        c = rs_br.Atom("C")
        c.name = "C"
        c.xyz = [2.0, 1.4, 0.0]
        res_ala["C"] = c

        o = rs_br.Atom("O")
        o.name = "O"
        o.xyz = [3.2, 1.5, 0.0]
        res_ala["O"] = o

        cb = rs_br.Atom("C")
        cb.name = "CB"
        cb.xyz = [2.0, -0.7, 1.2]
        res_ala["CB"] = cb

        chain["1"] = res_ala

        # Residue 2: HOH (single 'O' heavy atom)
        res_hoh = rs_br.AtomGroup(name="HOH")
        res_hoh.path = "/model_1/A/2/"
        hoh_o = rs_br.Atom("O")
        hoh_o.name = "O"
        hoh_o.xyz = [10.0, 10.0, 10.0]
        res_hoh["O"] = hoh_o

        chain["2"] = res_hoh

        report = chain.add_missing_hydrogens()

        # ALA must be hydrogenated
        res1 = chain.get_group("1")
        self.assertIsNotNone(res1)
        self.assertTrue(res1.has_atom("H1"))
        self.assertTrue(res1.has_atom("HA"))
        self.assertEqual(report.hydrogenated_residues, 1)
        self.assertIn("/model_1/A/1/", report.residue_reports)

        # HOH must be recorded in skipped_residues (not in residue_reports)
        self.assertEqual(len(report.skipped_residues), 1)
        skipped_path, reason = report.skipped_residues[0]
        self.assertEqual(skipped_path, "/model_1/A/2/")
        self.assertTrue(
            "common heavy atoms" in reason or "Sidechain/general hydrogenation" in reason,
            f"Reason should explain heavy atom deficiency: {reason}",
        )
        self.assertNotIn("/model_1/A/2/", report.residue_reports)

    def test_hydrogenate_unknown_residue_step_errors(self):
        """
        PR#46 Criterion 2:
        Detection of missing sidechain templates on partially modified residues (step_errors).
        When an unknown residue UNK with backbone N/CA/C has backbone hydrogens added,
        it must be recorded in residue_reports, NOT in skipped_residues, and its missing
        sidechain template must be explicitly recorded in step_errors.

        Referenced Rust test:
          test_orchestrator.rs::test_partially_modified_unknown_residue_recorded_in_reports_only (lines 325-406)

        Baseline criteria verified from Rust test:
          1. UNK residue receives backbone H (is modified).
          2. UNK (/model_1/A/2/) appears in residue_reports.
          3. UNK does NOT appear in skipped_residues.
          4. UNK appears in step_errors with message containing "No CCD template found for residue 'UNK'".
        """
        chain = rs_br.AtomGroup(name="A")
        chain.path = "/model_1/A/"

        # Residue 1: ALA
        res_ala = rs_br.AtomGroup(name="ALA")
        res_ala.path = "/model_1/A/1/"

        n = rs_br.Atom("N")
        n.name = "N"
        n.xyz = [0.0, 0.0, 0.0]
        res_ala["N"] = n

        ca = rs_br.Atom("C")
        ca.name = "CA"
        ca.xyz = [1.46, 0.0, 0.0]
        res_ala["CA"] = ca

        c = rs_br.Atom("C")
        c.name = "C"
        c.xyz = [2.0, 1.4, 0.0]
        res_ala["C"] = c

        o = rs_br.Atom("O")
        o.name = "O"
        o.xyz = [3.2, 1.5, 0.0]
        res_ala["O"] = o

        cb = rs_br.Atom("C")
        cb.name = "CB"
        cb.xyz = [2.0, -0.7, 1.2]
        res_ala["CB"] = cb

        chain["1"] = res_ala

        # Residue 2: UNK (has N, CA, C so backbone H is added, but no CCD template for sidechain)
        res_unk = rs_br.AtomGroup(name="UNK")
        res_unk.path = "/model_1/A/2/"

        unk_n = rs_br.Atom("N")
        unk_n.name = "N"
        unk_n.xyz = [1.3, 2.5, 0.0]
        res_unk["N"] = unk_n

        unk_ca = rs_br.Atom("C")
        unk_ca.name = "CA"
        unk_ca.xyz = [1.8, 3.8, 0.0]
        res_unk["CA"] = unk_ca

        unk_c = rs_br.Atom("C")
        unk_c.name = "C"
        unk_c.xyz = [3.3, 3.9, 0.0]
        res_unk["C"] = unk_c

        chain["2"] = res_unk

        report = chain.add_missing_hydrogens()

        # UNK must have backbone H added
        res_unk_after = chain.get_group("2")
        self.assertIsNotNone(res_unk_after)
        self.assertTrue(res_unk_after.has_atom("H"))

        # UNK must be in residue_reports, NOT in skipped_residues
        self.assertIn("/model_1/A/2/", report.residue_reports)
        self.assertFalse(
            any(p == "/model_1/A/2/" for p, _ in report.skipped_residues),
            "Modified UNK residue must NEVER appear in skipped_residues",
        )

        # UNK missing template must be in step_errors
        unk_errors = [err for p, err in report.step_errors if p == "/model_1/A/2/"]
        self.assertEqual(
            len(unk_errors),
            1,
            f"Missing CCD template on modified UNK must be recorded in step_errors: {report.step_errors}",
        )
        self.assertIn("No CCD template found for residue 'UNK'", unk_errors[0])

    def test_hydrogenation_reports_immutability_and_protection(self):
        """
        PR#46 Review Revision 1, Item 2:
        External mutation protection for report collections:
        Mutating skipped_residues, step_errors, or residue_reports externally
        must not modify the report's internal state.
        Also verifies read-only properties, shared per-residue objects, and repr().
        """
        chain = rs_br.AtomGroup(name="A")
        chain.path = "/model_1/A/"

        res_ala = rs_br.AtomGroup(name="ALA")
        res_ala.path = "/model_1/A/1/"

        n = rs_br.Atom("N")
        n.name = "N"
        n.xyz = [0.0, 0.0, 0.0]
        res_ala["N"] = n

        ca = rs_br.Atom("C")
        ca.name = "CA"
        ca.xyz = [1.46, 0.0, 0.0]
        res_ala["CA"] = ca

        c = rs_br.Atom("C")
        c.name = "C"
        c.xyz = [2.0, 1.4, 0.0]
        res_ala["C"] = c

        o = rs_br.Atom("O")
        o.name = "O"
        o.xyz = [3.2, 1.5, 0.0]
        res_ala["O"] = o

        cb = rs_br.Atom("C")
        cb.name = "CB"
        cb.xyz = [2.0, -0.7, 1.2]
        res_ala["CB"] = cb

        chain["1"] = res_ala

        res_hoh = rs_br.AtomGroup(name="HOH")
        res_hoh.path = "/model_1/A/2/"
        hoh_o = rs_br.Atom("O")
        hoh_o.name = "O"
        hoh_o.xyz = [10.0, 10.0, 10.0]
        res_hoh["O"] = hoh_o

        chain["2"] = res_hoh

        report = chain.add_missing_hydrogens()

        # 1. Protection against external mutation of skipped_residues
        skipped = report.skipped_residues
        self.assertEqual(len(skipped), 1)
        skipped.append(("/fake/path/", "fake reason"))
        self.assertEqual(len(skipped), 2)
        # Internal state must remain untouched on subsequent access
        self.assertEqual(
            len(report.skipped_residues),
            1,
            "Mutating returned skipped_residues list must not affect the report",
        )

        # 2. Protection against external mutation of step_errors
        init_err_len = len(report.step_errors)
        errors = report.step_errors
        errors.append(("/fake/path/", "fake error"))
        self.assertEqual(len(errors), init_err_len + 1)
        self.assertEqual(
            len(report.step_errors),
            init_err_len,
            "Mutating returned step_errors list must not affect the report",
        )

        # 3. Protection against external mutation of residue_reports
        reports_dict = report.residue_reports
        self.assertIn("/model_1/A/1/", reports_dict)
        reports_dict["/fake/path/"] = "fake"
        reports_dict.clear()
        self.assertEqual(len(reports_dict), 0)
        # Internal state must remain untouched on subsequent access
        fresh_dict = report.residue_reports
        self.assertIn(
            "/model_1/A/1/",
            fresh_dict,
            "Clearing returned residue_reports dict must not affect the report",
        )

        # 4. Shared instance for individual per-residue HydrogenationReport objects
        rep1 = report.residue_reports["/model_1/A/1/"]
        rep2 = report.residue_reports["/model_1/A/1/"]
        self.assertIs(
            rep1,
            rep2,
            "Per-residue HydrogenationReport instances must be shared across dictionary accesses",
        )

        # 5. Overall and per-residue repr
        rep_str = repr(report)
        self.assertIn("OverallHydrogenationReport(", rep_str)
        self.assertIn("added=", rep_str)
        self.assertIn("skipped=1", rep_str)

        self.assertGreater(rep1.added_hydrogens, 0)
        self.assertIn("H1", rep1.added_atom_names)
        self.assertEqual(rep1.removed_hydrogens, 0)
        self.assertEqual(rep1.removed_atom_names, [])
        self.assertIn("HydrogenationReport(added=", repr(rep1))

    def test_residue_reports_deterministic_ordering(self):
        """
        PR#46 Review Revision 1, Item 1:
        Determinism of residue_reports dictionary key order across accesses and runs.
        Keys must be sorted deterministically in natural residue path order (sort_nicely).
        """
        # Run 1 on 1hls
        structure1 = self._load_1hls()
        structure1.setup()
        report1 = structure1.add_missing_hydrogens()

        keys1_a = list(report1.residue_reports.keys())
        keys1_b = list(report1.residue_reports.keys())

        # 1. Repeated accesses on the same report object must yield identical ordering
        self.assertEqual(
            keys1_a,
            keys1_b,
            "Repeated accesses to report.residue_reports must yield identical key order",
        )

        # Run 2 on fresh 1hls load
        structure2 = self._load_1hls()
        structure2.setup()
        report2 = structure2.add_missing_hydrogens()

        keys2 = list(report2.residue_reports.keys())

        # 2. Separate runs must yield identical ordering
        self.assertEqual(
            keys1_a,
            keys2,
            "Two distinct hydrogenation runs must produce identical residue_reports key order",
        )

        # 3. Keys must follow natural path order (e.g. /model_1/A/1/ before /model_1/A/2/ before /model_1/A/10/)
        # Check chain A sequence order
        chain_a_keys = [k for k in keys1_a if "/model_1/A/" in k]
        self.assertGreater(len(chain_a_keys), 1)
        # Extract residue numbers as integers
        res_nums = [int(k.split("/")[3]) for k in chain_a_keys]
        self.assertEqual(
            res_nums,
            sorted(res_nums),
            f"Residue keys must be sorted naturally by sequence number: {res_nums}",
        )

    def test_subtree_copy_independence(self):
        """
        RUST_PORT_SPEC.md §4.3 Common Design Policy 2:
        Subtree copies returned by get_group() are independent; calling add_missing_hydrogens()
        on a subtree copy must not modify the parent tree.
        """
        structure = self._load_1hls()
        structure.setup()

        init_h = count_all_hydrogens(structure)
        self.assertEqual(init_h, 379)

        # Obtain subtree copy via rs_br.AtomGroup(...)
        model_group = structure.get_group("model_1")
        if model_group is None:
            model_group = structure.get_group("1")
        self.assertIsNotNone(model_group)
        model_copy = rs_br.AtomGroup(model_group)

        # Hydrogenate the subtree copy
        sub_rep = model_copy.add_missing_hydrogens()
        self.assertEqual(sub_rep.total_added_hydrogens, 4)

        # Subtree copy now has 383 hydrogens
        self.assertEqual(count_all_hydrogens(model_copy), 383)

        # Original parent tree must remain unchanged at 379 hydrogens
        self.assertEqual(
            count_all_hydrogens(structure),
            379,
            "Modifying a subtree copy must not alter the original parent AtomGroup",
        )

    def test_add_missing_hydrogens_with_explicit_db(self):
        """
        Test calling add_missing_hydrogens with an explicit CcdTemplateDb instance.
        """
        structure = self._load_1hls()
        structure.setup()

        db = rs_br.CcdTemplateDb.builtin()
        report = structure.add_missing_hydrogens(db=db)
        self.assertEqual(report.total_added_hydrogens, 4)
        self.assertEqual(count_all_hydrogens(structure), 383)

    def test_add_missing_hydrogens_his_mode(self):
        """
        Test histidine protonation handling in add_missing_hydrogens:
        1. Default mode ('auto') results in 383 hydrogens for 1hls.
        2. Explicit 'hip' mode results in 386 hydrogens for 1hls.
        3. Explicit 'auto' mode results in 383 hydrogens for 1hls.
        4. Invalid mode (e.g. 'none') raises ValueError.
        """
        # 1. Default mode: 383 hydrogens
        structure_default = self._load_1hls()
        structure_default.setup()
        report_default = structure_default.add_missing_hydrogens()
        self.assertEqual(report_default.total_added_hydrogens, 4)
        self.assertEqual(count_all_hydrogens(structure_default), 383)

        # 2. Explicit 'hip' mode: 386 hydrogens
        structure_hip = self._load_1hls()
        structure_hip.setup()
        report_hip = structure_hip.add_missing_hydrogens(his="hip")
        self.assertEqual(report_hip.total_added_hydrogens, 7)
        self.assertEqual(count_all_hydrogens(structure_hip), 386)

        # 3. Explicit 'auto' mode: 383 hydrogens
        structure_auto = self._load_1hls()
        structure_auto.setup()
        report_auto = structure_auto.add_missing_hydrogens(his="auto")
        self.assertEqual(report_auto.total_added_hydrogens, 4)
        self.assertEqual(count_all_hydrogens(structure_auto), 383)

        # 4. Invalid mode raises ValueError
        structure_invalid = self._load_1hls()
        structure_invalid.setup()
        with self.assertRaises(ValueError):
            structure_invalid.add_missing_hydrogens(his="none")

    def _load_oxytocin_model(self) -> rs_br.AtomGroup:
        """2MGO (oxytocin, Cys1-Cys6 disulfide) model 1 with every hydrogen removed."""
        pdb = rs_br.Pdb()
        pdb.load(os.path.join(DATA_DIR, "2MGO.pdb"))
        model = pdb.get_atomgroup().get_group("model_1")

        def strip(group):
            for key in [k for k, a in group.atoms() if a.atomic_number == 1]:
                group.remove_atom(key)
            for _key, sub in group.groups():
                strip(sub)

        strip(model)
        return model

    def _residue_hydrogens(self, model: rs_br.AtomGroup, key: str) -> set:
        res = model.get_group("A").get_group(key)
        return {a.name for _k, a in res.atoms() if a.atomic_number == 1}

    def test_add_missing_hydrogens_termini_and_disulfide(self):
        """AmberTools-compatible output: no HG on a disulfide SG, charged termini by default."""
        # Default (charged): NH3+ / COO-, and no HG on Cys1/Cys6 (SSBOND, SG-SG 2.04 A).
        model = self._load_oxytocin_model()
        model.add_missing_hydrogens()
        self.assertNotIn("HG", self._residue_hydrogens(model, "1"))
        self.assertNotIn("HG", self._residue_hydrogens(model, "6"))
        self.assertTrue({"H1", "H2", "H3"} <= self._residue_hydrogens(model, "1"))
        self.assertNotIn("HXT", self._residue_hydrogens(model, "9"))

        # Neutral: NH2 / COOH
        model = self._load_oxytocin_model()
        model.add_missing_hydrogens(termini="neutral")
        nterm = self._residue_hydrogens(model, "1")
        self.assertTrue({"H1", "H2"} <= nterm)
        self.assertNotIn("H3", nterm)
        self.assertIn("HXT", self._residue_hydrogens(model, "9"))
        self.assertNotIn("HG", self._residue_hydrogens(model, "6"))

        # Unsupported value
        model = self._load_oxytocin_model()
        with self.assertRaises(ValueError):
            model.add_missing_hydrogens(termini="zwitterion")


if __name__ == "__main__":
    unittest.main()
