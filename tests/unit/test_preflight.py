import unittest

from gwflow_hmftools_cobalt.preflight import check_header


class HeaderTests(unittest.TestCase):
    def test_multiple_read_groups(self):
        check_header("tumor.bam", "@HD\tVN:1.6\n@RG\tID:1\tSM:Case\n@RG\tSM:Case\tID:2", "Case")

    def test_missing_groups(self):
        with self.assertRaisesRegex(ValueError, "tumor.bam.*missing @RG"):
            check_header("tumor.bam", "@SQ\tSN:chr21\tLN:1200000", "Case")

    def test_each_group_must_match_exactly(self):
        for tags in ("", "\tSM:case", "\tSM:Control", "\tSM:Case\tSM:Other"):
            header = f"@RG\tID:1\tSM:Case\n@RG\tID:2{tags}"
            with self.subTest(tags=tags), self.assertRaisesRegex(ValueError, "normal.bam.*SM.*Case"):
                check_header("normal.bam", header, "Case")
