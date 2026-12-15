# eukcode-scan: tests for addendum A10 (KACI triage tranche 1: selection, flagging, grading).
# Copyright 2026 MV2 of Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Code written by AI agents working in MV2's name.
import json
import os
import unittest

from eukcode.a10 import (flag_genome, genus_of, grade_known, grade_tranche, select_targets,
                         species_key, trim_report)
from eukcode.kaci_io import AAS, CODONS, STANDARD, codon_index, infer_code

HERE = os.path.dirname(os.path.abspath(__file__))


def load_spec():
    with open(os.path.join(HERE, "a10_targets.json"), encoding="utf-8") as fh:
        return json.load(fh)


def entry(aa=None, n=10):
    if aa is None:
        d = {a: 1.0 / 21 for a in AAS}
    else:
        d = {a: 0.0 for a in AAS}
        d[aa] = 1.0
    d["n_"] = n
    return d


def kaci_result(changes=None):
    """A synthetic KACI result: the standard code, plus the given codon -> amino acid calls."""
    res = {}
    for i, codon in enumerate(CODONS):
        aa = STANDARD[i]
        res[codon] = entry(None, 0) if aa == "*" else entry(aa, 10)
    for codon, aa in (changes or {}).items():
        res[codon] = entry(aa, 25)
    return res


def row(acc, organism, group, length, n50=1000, reference=False, atypical=False):
    return {"accession": acc, "organism": organism, "tax_id": 1, "group": group, "taxon": group,
            "length": length, "contig_n50": n50, "level": "Contig", "reference": reference,
            "atypical": atypical}


class TestSpec(unittest.TestCase):
    def test_spec(self):
        spec = load_spec()
        self.assertEqual([g["id"] for g in spec["groups"]],
                         ["orphans", "metamonada", "rhizaria", "amoebozoa", "haptista",
                          "cryptophyceae", "discoba"])
        self.assertEqual(spec["min_bp"], 5000000)
        self.assertEqual(spec["max_bp"], 400000000)
        self.assertEqual(spec["max_per_genus"], 2)
        self.assertIn("{taxon}", spec["report_url"])
        self.assertIn("filters.assembly_source=genbank", spec["report_url"])
        known = spec["known_variant_genera"]
        self.assertEqual(known["Blastocrithidia"]["changes"], {"TAA": "E", "TAG": "E", "TGA": "W"})
        for genus, item in known.items():
            self.assertNotIn(genus, spec["standard_control_genera"])
            for codon, aa in item["changes"].items():
                self.assertEqual(STANDARD[codon_index(codon)], "*")
                self.assertIn(aa, AAS[:20])
        taxa = [t for g in spec["groups"] for t in g["taxa"]]
        self.assertEqual(len(taxa), len(set(taxa)))
        self.assertNotIn("Ciliophora", taxa)


class TestNames(unittest.TestCase):
    def test_species_key(self):
        self.assertEqual(species_key("Leishmania major strain Friedlin"), "leishmania major")
        self.assertEqual(species_key("Giardia duodenalis"), "giardia duodenalis")
        self.assertEqual(species_key("Malawimonas sp."), "malawimonas sp.")
        self.assertEqual(species_key("Naegleria sp. NL10"), "naegleria sp. nl10")
        self.assertEqual(species_key("Naegleria"), "naegleria")
        self.assertEqual(species_key(""), "")
        self.assertEqual(genus_of("Blastocrithidia nonstop"), "Blastocrithidia")
        self.assertEqual(genus_of(""), "")


class TestTrim(unittest.TestCase):
    def test_trim_report(self):
        report = {
            "accession": "GCA_000002725.2",
            "organism": {"tax_id": 347515, "organism_name": "Leishmania major strain Friedlin"},
            "assembly_info": {"assembly_level": "Complete Genome", "refseq_category": "reference genome"},
            "assembly_stats": {"total_sequence_length": "32855089", "contig_n50": 1091540},
        }
        r = trim_report(report, "discoba", "Discoba")
        self.assertEqual(r["accession"], "GCA_000002725.2")
        self.assertEqual(r["length"], 32855089)
        self.assertEqual(r["contig_n50"], 1091540)
        self.assertTrue(r["reference"])
        self.assertFalse(r["atypical"])
        self.assertEqual(r["group"], "discoba")
        report["assembly_info"]["atypical"] = {"is_atypical": True, "warnings": ["contaminated"]}
        self.assertTrue(trim_report(report, "discoba", "Discoba")["atypical"])
        empty = trim_report({}, "orphans", "CRuMs")
        self.assertEqual(empty["accession"], "")
        self.assertEqual(empty["length"], 0)
        self.assertFalse(empty["reference"])


class TestSelect(unittest.TestCase):
    def setUp(self):
        self.spec = load_spec()

    def test_exclusions_and_species(self):
        rows = [
            row("GCA_1.1", "Amoeba alpha", "amoebozoa", 30_000_000, n50=500),
            row("GCA_2.1", "Amoeba alpha strain X", "amoebozoa", 31_000_000, n50=900),
            row("GCA_3.1", "Amoeba alpha", "amoebozoa", 29_000_000, n50=100, reference=True),
            row("GCA_4.1", "Tiny thing", "amoebozoa", 4_999_999),
            row("GCA_5.1", "Huge thing", "amoebozoa", 400_000_001),
            row("GCA_6.1", "Odd thing", "amoebozoa", 20_000_000, atypical=True),
            row("GCA_7.1", "Edge small", "amoebozoa", 5_000_000),
            row("GCA_8.1", "Edge large", "amoebozoa", 400_000_000),
            row("GCA_1.1", "Amoeba alpha", "rhizaria", 30_000_000, n50=500),
        ]
        targets, excluded = select_targets(rows, self.spec)
        self.assertEqual([t["accession"] for t in targets], ["GCA_7.1", "GCA_3.1", "GCA_8.1"])
        self.assertEqual([t["order"] for t in targets], [1, 2, 3])
        self.assertTrue(all(t["role"] == "screen" for t in targets))
        reasons = {e["accession"]: e["reason"] for e in excluded}
        self.assertEqual(reasons, {"GCA_4.1": "too_small", "GCA_5.1": "too_large", "GCA_6.1": "atypical",
                                   "GCA_1.1": "other_assembly_of_species",
                                   "GCA_2.1": "other_assembly_of_species"})

    def test_species_tiebreak_without_reference(self):
        rows = [row("GCA_20.1", "Rhiz one", "rhizaria", 10_000_000, n50=700),
                row("GCA_10.1", "Rhiz one", "rhizaria", 12_000_000, n50=700),
                row("GCA_30.1", "Rhiz one", "rhizaria", 11_000_000, n50=600)]
        targets, _ = select_targets(rows, self.spec)
        self.assertEqual([t["accession"] for t in targets], ["GCA_10.1"])

    def test_genus_cap_and_known_exempt(self):
        rows = [row(f"GCA_10{i}.1", f"Leishmania sp{i}x", "discoba", 30_000_000 + i, n50=100 * i)
                for i in range(1, 5)]
        rows += [row(f"GCA_20{i}.1", f"Blastocrithidia b{i}", "discoba", 25_000_000 + i, n50=10 * i)
                 for i in range(1, 5)]
        targets, excluded = select_targets(rows, self.spec)
        leish = [t["accession"] for t in targets if t["organism"].startswith("Leishmania")]
        self.assertEqual(sorted(leish), ["GCA_103.1", "GCA_104.1"])
        blasto = [t for t in targets if t["organism"].startswith("Blastocrithidia")]
        self.assertEqual(len(blasto), 4)
        self.assertTrue(all(t["role"] == "known_variant" for t in blasto))
        self.assertEqual(sorted(e["accession"] for e in excluded if e["reason"] == "genus_cap"),
                         ["GCA_101.1", "GCA_102.1"])
        roles = {t["accession"]: t["role"] for t in targets}
        self.assertEqual(roles["GCA_104.1"], "standard_control")

    def test_order_anchors_then_round_robin(self):
        rows = [
            row("GCA_A1.1", "Metam one", "metamonada", 50_000_000),
            row("GCA_A2.1", "Metam two", "metamonada", 20_000_000),
            row("GCA_B1.1", "Rhiz one", "rhizaria", 90_000_000),
            row("GCA_C1.1", "Discoa one", "discoba", 10_000_000),
            row("GCA_C2.1", "Discob two", "discoba", 15_000_000),
            row("GCA_C3.1", "Discoc three", "discoba", 12_000_000),
            row("GCA_O1.1", "Orphan one", "orphans", 70_000_000),
            row("GCA_K1.1", "Spironucleus salmonicida", "metamonada", 14_000_000),
            row("GCA_S1.1", "Giardia duodenalis", "metamonada", 12_000_000),
            row("GCA_K2.1", "Blastocrithidia nonstop", "discoba", 24_000_000),
        ]
        targets, excluded = select_targets(rows, self.spec)
        self.assertEqual(excluded, [])
        self.assertEqual([t["accession"] for t in targets],
                         ["GCA_S1.1", "GCA_K1.1", "GCA_K2.1",          # anchors, ascending length
                          "GCA_O1.1", "GCA_A2.1", "GCA_B1.1", "GCA_C1.1",  # round 1 in group order
                          "GCA_A1.1", "GCA_C3.1",                      # round 2
                          "GCA_C2.1"])                                 # round 3
        self.assertEqual([t["role"] for t in targets[:3]],
                         ["standard_control", "known_variant", "known_variant"])
        self.assertEqual([t["order"] for t in targets], list(range(1, 11)))

    def test_empty(self):
        self.assertEqual(select_targets([], self.spec), ([], []))


class TestFlag(unittest.TestCase):
    def test_standard_not_flagged(self):
        res = kaci_result()
        f = flag_genome(infer_code(res), res)
        self.assertFalse(f["flagged"])
        self.assertEqual(f["changes"], {})
        self.assertEqual(f["n_sense_called"], 61)
        self.assertEqual(f["n_sense_uncalled"], 0)

    def test_stop_and_sense_changes(self):
        res = kaci_result({"TGA": "W", "CTG": "S"})
        f = flag_genome(infer_code(res), res)
        self.assertTrue(f["flagged"])
        self.assertEqual(f["changes"], {"TGA": "W", "CTG": "S"})
        self.assertEqual(f["detail"]["TGA"], {"called": "W", "standard": "*", "n": 25, "p": 1.0})
        self.assertEqual(f["detail"]["CTG"]["standard"], "L")

    def test_artefact_and_low_n_do_not_flag(self):
        res = kaci_result({"AGA": "K"})
        res["TAA"] = entry("Q", 3)  # n_ <= 3: uncalled
        f = flag_genome(infer_code(res), res)
        self.assertFalse(f["flagged"])
        self.assertEqual(f["artefacts"], [["AGA", "R", "K"]])

    def test_without_raw_result(self):
        res = kaci_result({"TAG": "L"})
        f = flag_genome(infer_code(res))
        self.assertEqual(f["changes"], {"TAG": "L"})
        self.assertEqual(f["detail"]["TAG"]["n"], 0)
        self.assertIsNone(f["detail"]["TAG"]["p"])


class TestGrade(unittest.TestCase):
    def setUp(self):
        self.spec = load_spec()
        self.blasto = self.spec["known_variant_genera"]["Blastocrithidia"]["changes"]

    def test_grade_known(self):
        g = grade_known({"TGA": "W"}, self.blasto)
        self.assertTrue(g["pass"])
        self.assertEqual(g["matched"], ["TGA"])
        self.assertEqual(g["missed"], ["TAA", "TAG"])
        self.assertFalse(grade_known({}, self.blasto)["pass"])
        bad = grade_known({"TGA": "W", "TAA": "Q"}, self.blasto)
        self.assertFalse(bad["pass"])
        self.assertEqual(bad["contradicting"], [["TAA", "Q"]])
        self.assertFalse(grade_known({"TGA": "W", "CTG": "S"}, self.blasto)["pass"])
        self.assertFalse(grade_known({"TGA": "C"}, self.blasto)["pass"])
        self.assertTrue(grade_known({"TAA": "E", "TAG": "E", "TGA": "W"}, self.blasto)["pass"])

    def _row(self, acc, organism, role, changes, group="discoba", n=25):
        return {"accession": acc, "organism": organism, "group": group, "role": role,
                "changes": changes,
                "detail": {c: {"called": a, "standard": "*", "n": n, "p": 1.0} for c, a in changes.items()}}

    def test_grade_tranche(self):
        rows = [
            self._row("GCA_K1.1", "Blastocrithidia nonstop", "known_variant", {"TGA": "W", "TAG": "E"}),
            self._row("GCA_K2.1", "Spironucleus salmonicida", "known_variant", {"TAA": "Q", "TAG": "Q"}, "metamonada"),
            self._row("GCA_S1.1", "Giardia duodenalis", "standard_control", {}, "metamonada"),
            self._row("GCA_S2.1", "Leishmania major", "standard_control", {}),
            self._row("GCA_X1.1", "Novum primum", "screen", {"TAG": "L"}, "rhizaria", n=8),
            self._row("GCA_X2.1", "Novum secundum", "screen", {"TAG": "L"}, "rhizaria", n=40),
            self._row("GCA_X3.1", "Aliud solum", "screen", {"TGA": "W"}, "amoebozoa", n=90),
            self._row("GCA_X4.1", "Plain one", "screen", {}, "amoebozoa"),
        ]
        g = grade_tranche(rows, self.spec)
        self.assertEqual(g["P25"]["verdict"], "pass")
        self.assertEqual(g["P25"]["n"], 2)
        self.assertEqual(g["P26"]["verdict"], "pass")
        self.assertEqual(g["P26"]["n_flagged"], 0)
        self.assertEqual(g["n_screen_processed"], 4)
        self.assertEqual([c["accession"] for c in g["candidates"]], ["GCA_X2.1", "GCA_X1.1", "GCA_X3.1"])
        self.assertEqual(g["candidates"][0]["replicated_in_genus"], ["TAG"])
        self.assertEqual(g["candidates"][2]["replicated_in_genus"], [])
        self.assertEqual(g["candidates"][2]["stop_changes"], ["TGA"])
        self.assertEqual(g["candidates"][2]["max_n"], 90)

    def test_grade_tranche_failures_and_empty(self):
        rows = [
            self._row("GCA_K1.1", "Blastocrithidia nonstop", "known_variant", {}),
            self._row("GCA_S1.1", "Giardia duodenalis", "standard_control", {"TGA": "W"}, "metamonada"),
        ]
        g = grade_tranche(rows, self.spec)
        self.assertEqual(g["P25"]["verdict"], "fail")
        self.assertEqual(g["P26"]["verdict"], "fail")
        self.assertEqual(g["P26"]["n_flagged"], 1)
        self.assertEqual(g["candidates"], [])
        empty = grade_tranche([], self.spec)
        self.assertEqual(empty["P25"]["verdict"], "not graded")
        self.assertEqual(empty["P26"]["verdict"], "not graded")
        self.assertEqual(empty["n_screen_processed"], 0)


if __name__ == "__main__":
    unittest.main()
