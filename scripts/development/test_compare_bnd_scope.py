"""Exercise phase and SNV evaluation columns without a model or patient records."""
import sqlite3
import unittest
from collections import Counter

import compare_wgs_reports as compare


def scope(*roles):
    return compare.bnd_only_inputs({"input_records": [{"input_role": role} for role in roles]})


class TestBndReportScope(unittest.TestCase):
    def test_declared_roles(self):
        self.assertTrue(scope("somatic_sv_vcf"))
        self.assertTrue(scope("somatic_sv_vcf", "somatic_sv_vcf", "germline_vcf"))
        self.assertFalse(scope("germline_vcf"))
        for role in ("somatic_vcf", "somatic_maf", "canonical_events", "transcript_scan"):
            self.assertFalse(scope("somatic_sv_vcf", role))

    def test_phase_omission_requires_bnd_context(self):
        with sqlite3.connect(":memory:") as db:
            db.execute("CREATE TABLE item(side, family, key, digest, extra)")
            db.execute("CREATE TABLE expected_edge(side, candidate, origin)")
            for table in ("pmhc_candidates", "origins"):
                fields = " ".join(compare.SPECS[table]).split()
                row = {f: "x" for f in fields if f not in compare.CORE_PHASE[table]}
                row.update(origin_type="fusion", n_origins="1", origin_ids='["o"]', hla_class="I")
                with self.assertRaisesRegex(ValueError, "Missing key or required column"):
                    compare.accept_row(db, 0, table, row, Counter())
                compare.accept_row(db, 1, table, row, Counter(), bnd_only=True)
                if table == "origins":
                    row["origin_type"] = "other"
                    with self.assertRaisesRegex(ValueError, "non-fusion"):
                        compare.accept_row(db, 1, table, row, Counter(), bnd_only=True)
                else:
                    row["peptide_phase_status"] = "value"
                    with self.assertRaisesRegex(ValueError, "Missing key or required column"):
                        compare.accept_row(db, 1, table, row, Counter(), bnd_only=True)

    def test_missing_phase_does_not_relax_origin_binding(self):
        with sqlite3.connect(":memory:") as db:
            db.execute("CREATE TABLE item(side, family, key, digest, extra)")
            for family, key, extra in (
                ("pmhc_candidates", "c", ["sample", "ACDEFGHIK", "HLA-A*02:01"]),
                ("origins", "wrong", ["sample", "QPGKPGKPA"]),
            ):
                db.execute("INSERT INTO item VALUES(?,?,?,?,?)",
                           (0, family, compare.token([key]), None, compare.token(extra)))
            row = {"candidate_id": "c", "origin_id": "wrong", "sample_id": "sample"}
            with self.assertRaisesRegex(ValueError, "Candidate and Origin do not belong together"):
                compare.accept_row(db, 0, "candidate_origin_links", row, Counter(), bnd_only=True)


class TestSnvPairReportScope(unittest.TestCase):
    def test_all_held_pairs_have_no_evaluation_columns(self):
        with sqlite3.connect(":memory:") as db:
            db.execute("CREATE TABLE item(side, family, key, digest, extra)")
            for table, key, extra in (
                ("pmhc_candidates", ["c"], ["s", "ACDEFGHIK", "HLA-A*02:01"]),
                ("origins", ["o"], ["s", "ACDEFGHIK"]),
                ("candidate_origin_links", ["c", "o"], []),
            ):
                db.execute("INSERT INTO item VALUES(?,?,?,?,?)",
                           (0, table, compare.token(key), None, compare.token(extra)))
            fields = " ".join(compare.SPECS["snv_prediction_pairs"]).split()
            held = {field: "" for field in fields if field not in compare.PAIR_SCORES | compare.PAIR_EVALUATION}
            held.update(candidate_id="c", origin_id="o", sample_id="s", mhc_key="HLA-A*02:01",
                        mutant_sequence="ACDEFGHIK", status="NOT_EVALUABLE",
                        reason="PEPTIDE_PHASE_UNRESOLVED")
            summary = Counter()
            compare.accept_row(db, 0, "snv_prediction_pairs", held, summary)
            self.assertEqual(summary["snv_pairs:NOT_EVALUABLE"], 1)
            with self.assertRaisesRegex(ValueError, "Held SNV pair"):
                compare.accept_row(db, 0, "snv_prediction_pairs", dict(held, mutant_BA_nM="0"), summary)
            with self.assertRaisesRegex(ValueError, "Missing key or required column"):
                compare.accept_row(db, 0, "snv_prediction_pairs", dict(held, status="SUCCESS"), summary)
            with self.assertRaisesRegex(ValueError, "Held SNV pair"):
                compare.accept_row(db, 0, "snv_prediction_pairs", dict(held, reason=""), summary)


if __name__ == "__main__":
    unittest.main()
