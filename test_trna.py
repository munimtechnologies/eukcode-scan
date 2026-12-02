# Tests for eukcode.trna (A7 tRNA test). Hand-made tRNAscan-SE 2.0 output; no tools, no network.
# Copyright 2026 MV2 of Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Code written by AI agents working in MV2's name.
import unittest

from eukcode import trna

HEAD_DETAIL = [
    "\t".join(["Sequence", "", "tRNA", "Bounds", "tRNA", "Anti", "Intron Bounds", "Inf", "HMM",
               "2'Str", "Isotype", "Isotype", "      "]),
    "\t".join(["Name    ", "tRNA #", "Begin", "End", "Type", "Codon", "Begin", "End", "Score",
               "Score", "Score", "CM", "Score", "Note"]),
    "\t".join(["--------", "------", "-----", "------", "----", "-----", "-----", "----", "------",
               "-----", "-----", "-------", "-------", "------"]),
]

# A header with NO Isotype CM / Isotype Score columns, as the A7 run's tRNAscan-SE build wrote:
# the best-scoring isotype model lands in the Note column instead (addendum A7.8).
HEAD_NOISO = [
    "\t".join(["Sequence", "", "tRNA", "Bounds", "tRNA", "Anti", "Intron Bounds", "Inf", ""]),
    "\t".join(["Name    ", "tRNA #", "Begin", "End", "Type", "Codon", "Begin", "End", "Score", "Note"]),
    "\t".join(["--------", "------", "-----", "------", "----", "-----", "-----", "----", "------", "------"]),
]

R_C1 = ["c1      ", "1", "100", "182", "Leu", "CAG", "0", "0", "78.2", "47.50", "30.70", "Leu", "124.9", ""]
R_C2 = ["c2      ", "1", "500", "418", "Leu", "CAG", "0", "0", "60.1", "40.00", "20.10", "Ser", "95.0", "IPD"]
R_C3T = ["c3      ", "2", "10", "90", "Leu", "TAG", "0", "0", "70.0", "45.0", "25.0", "Leu", "110.0", ""]
R_C3P = ["c3      ", "3", "200", "280", "Leu", "CAG", "0", "0", "30.0", "20.0", "10.0", "Leu", "60.0", "pseudo"]
R_C4 = ["c4      ", "1", "5", "80", "Ala", "TGC", "0", "0", "67.1", "46.20", "20.90", "Ala", "77.1", ""]

# Real A7-run shape: 10 fields, blank Isotype CM, isotype in the Note (observed values).
N_SER = ["c5", "6", "66464", "66383", "Leu", "CAG", "0", "0", "68.9", "Ser 96.7 IPD:-14.00"]
N_LEU = ["c24700", "1", "170", "92", "Leu", "CAG", "0", "0", "69.5", "Leu 99.2"]
N_HIS = ["c632", "2", "44971", "44900", "Leu", "CAG", "0", "0", "44.3", "His 45.5 IPD:-55.90"]


def table(*rows):
    return "\n".join(HEAD_DETAIL + ["\t".join(r) for r in rows]) + "\n"


def table_noiso(*rows):
    return "\n".join(HEAD_NOISO + ["\t".join(r) for r in rows]) + "\n"


def summary_of(*rows, contigs=None):
    return trna.summarize(trna.parse_table(table(*rows)), contigs=contigs)


class ParseTableTests(unittest.TestCase):
    def test_detail_rows(self):
        rows = trna.parse_table(table(R_C1, R_C2, R_C3T, R_C3P, R_C4))
        self.assertEqual(len(rows), 5)
        self.assertEqual(rows[0]["id"], "c1.trna1")
        self.assertEqual(rows[0]["isotype_cm"], "Leu")
        self.assertAlmostEqual(rows[0]["isotype_score"], 124.9)
        self.assertEqual(rows[1]["strand"], "-")
        self.assertEqual(rows[1]["note"], "IPD")
        self.assertEqual(rows[2]["anticodon"], "TAG")
        self.assertEqual(rows[3]["note"], "pseudo")

    def test_no_detail(self):
        text = "\n".join([
            "\t".join(["Sequence", "", "tRNA", "Bounds", "tRNA", "Anti", "Intron Bounds", "Inf", ""]),
            "\t".join(["Name", "tRNA #", "Begin", "End", "Type", "Codon", "Begin", "End", "Score", "Note"]),
            "\t".join(["--------", "------", "-----", "------", "----", "-----", "-----", "----", "------", "------"]),
            "\t".join(["c1", "1", "100", "182", "Leu", "CAG", "0", "0", "78.2", ""]),
        ])
        rows = trna.parse_table(text)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["isotype_cm"], "")
        self.assertEqual(trna.body_class(rows[0]), "no-isotype")

    def test_brief_without_header(self):
        rows = trna.parse_table("\t".join(R_C2) + "\n")
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["isotype_cm"], "Ser")
        self.assertEqual(trna.body_class(rows[0]), "Ser-type")


class NoteIsotypeTests(unittest.TestCase):
    """Addendum A7.8: the isotype is read from the Note when the column is blank."""

    def test_isotype_from_note(self):
        self.assertEqual(trna.isotype_from_note("Ser 96.7 IPD:-14.00"), "Ser")
        self.assertEqual(trna.isotype_from_note("Leu 99.2"), "Leu")
        self.assertEqual(trna.isotype_from_note("His 45.5 IPD:-55.90"), "His")
        self.assertEqual(trna.isotype_from_note("IPD"), "")
        self.assertEqual(trna.isotype_from_note("pseudo"), "")
        self.assertEqual(trna.isotype_from_note(""), "")
        self.assertEqual(trna.isotype_from_note("Leu notanumber"), "")

    def test_note_fallback_classes(self):
        rows = trna.parse_table(table_noiso(N_SER, N_LEU, N_HIS))
        self.assertEqual([r["isotype_cm"] for r in rows], ["", "", ""])
        self.assertEqual([r["note"] for r in rows],
                         ["Ser 96.7 IPD:-14.00", "Leu 99.2", "His 45.5 IPD:-55.90"])
        self.assertEqual(trna.body_class(rows[0]), "Ser-type")
        self.assertEqual(trna.body_class(rows[1]), "Leu-type")
        self.assertEqual(trna.body_class(rows[2]), "other:His")

    def test_column_only_reproduces_the_bug(self):
        # The original A7 grading read the blank column and missed the Note; kept callable.
        row = trna.parse_table(table_noiso(N_SER))[0]
        self.assertEqual(trna.body_class_column_only(row), "no-isotype")
        self.assertEqual(trna.body_class(row), "Ser-type")

    def test_column_takes_precedence_over_note(self):
        row = {"isotype_cm": "Leu", "note": "Ser 96.7 IPD:-14.00"}
        self.assertEqual(trna.isotype_of(row), "Leu")
        self.assertEqual(trna.body_class(row), "Leu-type")

    def test_positive_control_passes_from_note(self):
        s = trna.summarize(trna.parse_table(table_noiso(N_SER)))
        self.assertEqual((s["cag"], s["cag_ser"], s["cag_leu"]), (1, 1, 0))
        self.assertEqual(trna.grade_positive(s), "pass")


class StructAndContigTests(unittest.TestCase):
    def test_parse_struct(self):
        text = "\n".join([
            "c1.trna1 (100-182)\tLength: 83 bp",
            "Type: Leu\tAnticodon: CAG at 35-37 (134-136)\tScore: 78.2",
            "HMM Sc=47.50\tSec struct Sc=30.70",
            "         *    |    *    |",
            "Seq: GTCAGGATGGCCGAGCGG",
            "Str: >>>>>>>..>>>>.....",
            "",
            "c2.trna1 (500-418)\tLength: 83 bp",
            "Seq: AAAACCA",
            "Str: .......",
        ])
        s = trna.parse_struct(text)
        self.assertEqual(sorted(s), ["c1.trna1", "c2.trna1"])
        self.assertEqual(s["c1.trna1"]["seq"], "GTCAGGATGGCCGAGCGG")
        self.assertEqual(s["c1.trna1"]["length"], 83)
        self.assertEqual(s["c2.trna1"]["str"], ".......")

    def test_contig_stats(self):
        seq = "CCCCAAAACCCC" + "AT" * 100 + "GGGG"
        st = trna.contig_stats(seq)
        self.assertEqual(st["length"], 216)
        self.assertTrue(st["tel5"])
        self.assertFalse(st["tel3"])
        self.assertAlmostEqual(st["gc"], 0.0556)


class SummaryAndGradeTests(unittest.TestCase):
    def test_summary_counts(self):
        s = summary_of(R_C1, R_C2, R_C3T, R_C3P, R_C4)
        self.assertEqual(s["trnas"], 4)
        self.assertEqual(s["pseudo"], 1)
        self.assertEqual(s["ipd"], 1)
        self.assertEqual(s["isotype_counts"], {"Ala": 1, "Leu": 3})
        self.assertEqual((s["cag"], s["cag_leu"], s["cag_ser"], s["cag_other"]), (2, 1, 1, 0))
        self.assertEqual((s["tag"], s["tag_leu"], s["tag_ser"]), (1, 1, 0))
        self.assertEqual(len(s["decoders"]), 4)
        self.assertEqual(s["cag_ser_telomere"], 0)
        self.assertEqual(trna.euplotes_outcome(s), "unattributed-ser-type")
        self.assertEqual(trna.grade_positive(s), "pass")
        self.assertEqual(trna.grade_negative(s), "fail")

    def test_candidate_needs_telomere(self):
        contigs = {"c2": {"original": "X", "length": 1000, "gc": 0.3, "tel5": True, "tel3": False}}
        s = summary_of(R_C1, R_C2, contigs=contigs)
        self.assertEqual(s["cag_ser_telomere"], 1)
        self.assertEqual(trna.euplotes_outcome(s), "candidate")

    def test_outcome_classes(self):
        self.assertEqual(trna.euplotes_outcome(summary_of(R_C1)), "cug-leu-supported")
        self.assertEqual(trna.grade_negative(summary_of(R_C1)), "pass")
        self.assertEqual(trna.euplotes_outcome(summary_of(R_C3T)), "no-cag-trna-leu-u34")
        self.assertEqual(trna.grade_negative(summary_of(R_C3T)), "uninformative")
        self.assertEqual(trna.euplotes_outcome(summary_of(R_C4)), "no-cug-decoder-found")
        self.assertEqual(trna.grade_positive(summary_of(R_C1)), "fail")
        self.assertEqual(trna.euplotes_outcome(None), "not run")

    def test_grade_a7_not_supported_and_contaminant(self):
        ser, leu = summary_of(R_C2), summary_of(R_C1)
        g = trna.grade_a7({
            "calb": {"role": "positive", "summary": ser},
            "dhan": {"role": "positive", "summary": ser},
            "tthe": {"role": "negative", "summary": leu},
            "efoc": {"role": "main", "summary": leu},
            "hbjk": {"role": "transcriptome", "summary": ser},
        })
        self.assertEqual(g["P12"], "pass")
        self.assertEqual(g["P13"], "pass")
        self.assertEqual(g["P14"], {"efoc": "cug-leu-supported"})
        self.assertEqual(g["transcriptomes"], {"hbjk": "unattributed-ser-type"})
        self.assertEqual(len(g["notes"]), 2)
        self.assertIn("not supported at the tRNA level", g["notes"][0])
        self.assertIn("contaminant", g["notes"][1])

    def test_grade_a7_control_fails(self):
        leu = summary_of(R_C1)
        g = trna.grade_a7({
            "calb": {"role": "positive", "summary": leu},
            "tthe": {"role": "negative", "summary": None},
            "efoc": {"role": "main", "summary": leu},
        })
        self.assertEqual(g["P12"], "fail")
        self.assertEqual(g["P13"], "not run")
        self.assertTrue(g["notes"][0].startswith("P12 did not pass"))


def _dec(anticodon, note, telomere=False, pseudo=False):
    # A decoder as written into trna_results.json by the first A7 run: body was "no-isotype"
    # then (the column-only bug); the isotype is recoverable from the note (A7.8).
    return {"anticodon": anticodon, "note": note, "isotype_cm": "", "isotype_score": None,
            "pseudo": pseudo, "telomere": telomere, "body": "no-isotype"}


def _stored(*decoders):
    return {"cag": 0, "cag_leu": 0, "cag_ser": 0, "cag_ser_telomere": 0, "cag_other": 0,
            "tag": 0, "tag_leu": 0, "tag_ser": 0, "decoders": list(decoders)}


class RegradeFromDecodersTests(unittest.TestCase):
    """A7.8: re-grade the already-written trna_results.json without re-running the tool."""

    def test_summary_from_decoders_recovers_ser(self):
        s = trna.summary_from_decoders(_stored(_dec("CAG", "Ser 96.7 IPD:-14.00")))
        self.assertEqual((s["cag"], s["cag_ser"], s["cag_leu"]), (1, 1, 0))
        self.assertEqual(s["decoders"][0]["body"], "Ser-type")

    def test_summary_from_decoders_telomere(self):
        s = trna.summary_from_decoders(_stored(_dec("CAG", "Ser 96.7", telomere=True)))
        self.assertEqual(s["cag_ser_telomere"], 1)
        self.assertEqual(trna.euplotes_outcome(s), "candidate")

    def test_summary_from_decoders_none(self):
        self.assertIsNone(trna.summary_from_decoders(None))

    def test_corrected_grade_matches_the_run(self):
        # Exactly the CUG-reading tRNAs that the eukcode-trna-v1 run wrote (notes verbatim).
        sfd = trna.summary_from_decoders
        results = {
            "calb": {"role": "positive", "summary": sfd(_stored(_dec("CAG", "Ser 96.7 IPD:-14.00")))},
            "dhan": {"role": "positive", "summary": sfd(_stored(_dec("CAG", "Ser 94.8 IPD:-9.70")))},
            "tthe": {"role": "negative", "summary": sfd(_stored(
                _dec("CAG", "His 45.5 IPD:-55.90"), _dec("CAG", "Leu 98.3"),
                _dec("TAG", "Leu 96.9"), _dec("TAG", "Leu 96.9"), _dec("TAG", "Leu 96.9")))},
            "efoc": {"role": "main", "summary": sfd(_stored(
                _dec("CAG", "Leu 99.2", telomere=True), _dec("TAG", "Arg 51.5 IPD:-3.30"),
                _dec("TAG", "Leu 98.6", telomere=True)))},
            "ewoo": {"role": "euplotes", "summary": sfd(_stored(
                _dec("TAG", "Leu 100.0", telomere=True), _dec("CAG", "Leu 96.0", telomere=True)))},
            "eaed": {"role": "euplotes", "summary": sfd(_stored(_dec("TAG", "Leu 97.4", telomere=True)))},
            "gklj": {"role": "transcriptome", "summary": sfd(_stored())},
            "hbjk": {"role": "transcriptome", "summary": sfd(_stored())},
        }
        g = trna.grade_a7(results)
        self.assertEqual(g["P12"], "pass")
        self.assertEqual(g["P12_detail"], {"calb": "pass", "dhan": "pass"})
        self.assertEqual(g["P13"], "fail")
        self.assertEqual(g["P13_detail"], {"tthe": "fail"})
        self.assertEqual(g["P14"], {"efoc": "cug-leu-supported"})
        self.assertEqual(g["P15"], {"ewoo": "cug-leu-supported", "eaed": "no-cag-trna-leu-u34"})
        self.assertEqual(g["transcriptomes"],
                         {"gklj": "no-cug-decoder-found", "hbjk": "no-cug-decoder-found"})
        self.assertEqual(len(g["notes"]), 2)
        self.assertTrue(g["notes"][0].startswith("P13 failed"))
        self.assertIn("not supported at the tRNA level", g["notes"][1])


if __name__ == "__main__":
    unittest.main()
