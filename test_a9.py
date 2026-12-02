# Copyright 2026 MV2 of Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Tests for addendum A9 (catalogue update, P22/P24 grading). Code written by AI agents working in MV2's name.
import json
import os
import unittest

from eukcode import a9, codes, known

HERE = os.path.dirname(os.path.abspath(__file__))

BCTE = ("cellular organisms; Eukaryota; Sar; Alveolata; Ciliophora; Intramacronucleata; Litostomatea; "
        "Trichostomatia; Vestibuliferida; Balantidiidae; Balantidium")
USET = ("cellular organisms; Eukaryota; Sar; Alveolata; Ciliophora; Intramacronucleata; Spirotrichea; "
        "Hypotrichia; Euplotida; Uronychiidae; Uronychia")
DINO = "cellular organisms; Eukaryota; Sar; Alveolata; Dinophyceae; Suessiales; Symbiodiniaceae"


def codetta_like(table_id=1, changes=None):
    """A Codetta-style inferred code: stops uncalled ('?'), plus the given calls."""
    code = ["?" if ch == "*" else ch for ch in codes.table(table_id)]
    for codon, aa in (changes or {}).items():
        code[codes.CODON_INDEX[codon]] = aa
    return "".join(code)


def load_cfg():
    with open(os.path.join(HERE, "controls_a9.json"), encoding="utf-8") as fh:
        return json.load(fh)


class TestCatalogueA9(unittest.TestCase):
    def test_pre_a9_catalogue_is_the_registered_one(self):
        old = known.pre_a9_catalogue()
        self.assertEqual(len(old), 19)
        self.assertEqual(old[0]["id"], "ciliate-UAR-Q")
        self.assertEqual(old[-1]["id"], "yeast-CUG-A")
        added = [e["id"] for e in known.CATALOGUE if e.get("added") == "A9"]
        self.assertEqual(added, ["balantidium-UGA-L", "licnophora-UAA-E-UAG-Q", "spirotrich-UGA-R"])

    def test_balantidium_before_and_after(self):
        now = known.classify_change("TGA", "L", BCTE, "Balantidium ctenopharyngodoni")
        self.assertEqual(now["class"], "known_taxon")
        self.assertEqual(now["entries"], ["balantidium-UGA-L"])
        before = known.classify_change("TGA", "L", BCTE, "Balantidium ctenopharyngodoni",
                                       catalogue=known.pre_a9_catalogue())
        self.assertEqual(before["class"], "unreported_type")
        other = known.classify_change("TGA", "L", BCTE.replace("Balantidium", "Balantidium"),
                                      "Balantidium polyvacuolum")
        self.assertEqual(other["class"], "known_in_clade")
        self.assertEqual(known.classify_change("TGA", "L", DINO, "Symbiodinium sp.")["class"],
                         "known_elsewhere")

    def test_spirotrich_uga_arg(self):
        self.assertEqual(known.classify_change("TGA", "R", USET, "Uronychia setigera")["class"], "known_taxon")
        self.assertEqual(known.classify_change("TGA", "R", USET, "Uronychia setigera",
                                               catalogue=known.pre_a9_catalogue())["class"], "unreported_type")

    def test_default_behaviour_unchanged_for_old_cases(self):
        self.assertEqual(known.classify_change("CGG", "W", DINO, "x")["class"], "unreported_type")
        self.assertEqual(known.classify_change("TAG", "Q", DINO, "x")["class"], "known_elsewhere")


class TestControlsFile(unittest.TestCase):
    def test_controls(self):
        cfg = load_cfg()
        roles = [c["a9"] for c in cfg["controls"]]
        self.assertEqual(roles.count("P22"), 1)
        self.assertEqual(roles.count("P24"), 2)
        self.assertEqual(cfg["census_groups"], [])
        for c in cfg["controls"]:
            self.assertTrue(c["accession"].startswith("GCA_"))
            self.assertIn(c["table"], codes.known_tables())
            self.assertEqual(c["cap_mb"], 8)
            self.assertIn("Ciliophora", c["lineage"])
        bcte = [c for c in cfg["controls"] if c["a9"] == "P22"][0]
        self.assertEqual(bcte["accession"], "GCA_036325645.1")
        self.assertEqual(bcte["diagnostic"], {"TGA": "L"})


class TestGrading(unittest.TestCase):
    def res(self, inferred):
        return {"input": {"assembly": {"accession": "GCA_x"}, "sample_bp": 8000000},
                "codetta": {"inferred": inferred, "minutes": 10.0}}

    def test_p22_holds(self):
        cfg = load_cfg()
        results = {"bcte": self.res(codetta_like(1, {"TGA": "L"}))}
        g = a9.grade_all(cfg, results)
        self.assertTrue(g["P22"]["holds"])
        self.assertEqual(g["P22"]["tga_call"], "L")
        cls = g["P22"]["classes"]
        self.assertEqual(len(cls), 1)
        self.assertEqual(cls[0]["class_now"], "known_taxon")
        self.assertEqual(cls[0]["class_before_a9"], "unreported_type")
        self.assertIsNone(g["P24"]["holds"])  # no P24 control ran

    def test_p22_fails(self):
        cfg = load_cfg()
        g = a9.grade_all(cfg, {"bcte": self.res(codetta_like(1, {"TGA": "L", "TAA": "Q"}))})
        self.assertFalse(g["P22"]["holds"])
        g = a9.grade_all(cfg, {"bcte": self.res(codetta_like(1))})
        self.assertFalse(g["P22"]["holds"])
        self.assertEqual(g["P22"]["tga_call"], "?")

    def test_not_graded(self):
        cfg = load_cfg()
        g = a9.grade_all(cfg, {"bcte": {"error": "input: download failed"}})
        self.assertIsNone(g["P22"]["holds"])
        self.assertEqual(g["controls"]["bcte"]["status"], "error")
        self.assertEqual(g["controls"]["ecau"]["status"], "not_run")

    def test_p24(self):
        cfg = load_cfg()
        g = a9.grade_all(cfg, {"ecau": self.res(codetta_like(1)), "ipro": {"skipped": "time budget"}})
        self.assertTrue(g["P24"]["holds"])
        self.assertEqual(g["P24"]["finished"], 1)
        self.assertEqual(g["P24"]["not_finished"], ["ipro"])
        g = a9.grade_all(cfg, {"ecau": self.res(codetta_like(1)), "ipro": self.res(codetta_like(1, {"TAA": "Q"}))})
        self.assertFalse(g["P24"]["holds"])
        self.assertIn("ipro", g["P24"]["disagreements"])

    def test_exploratory_is_reported_not_graded(self):
        cfg = load_cfg()
        g = a9.grade_all(cfg, {"uset": self.res(codetta_like(6, {"TGA": "R"}))})
        e = g["exploratory"]["uset"]
        self.assertEqual(e["status"], "finished")
        self.assertEqual(e["stops"], {"TAA": "Q", "TAG": "Q", "TGA": "R"})
        self.assertEqual([(c["codon"], c["class_now"]) for c in e["classes"]], [("TGA", "known_taxon")])
        self.assertNotIn("holds", e)
        self.assertEqual(g["exploratory"]["cqua"]["status"], "not_run")


if __name__ == "__main__":
    unittest.main()
