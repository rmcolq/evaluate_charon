"""Tests of bin/fetch.py, the download behind the pipeline's download processes (modules/fetch.nf), on file:// URLs
(no network).

    python -m unittest discover -s tests
"""
import hashlib
import os
import sys
import tempfile
import unittest

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin")
sys.path.insert(0, BIN)
import fetch  # noqa: E402


def write(path, data):
    with open(path, "wb") as f:
        f.write(data)
    return path


class TestFetch(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        self.data = b"ACGT" * 1000
        self.digest = hashlib.md5(self.data).hexdigest()
        self.src = write(os.path.join(self.d, "asm.fa.gz"), self.data)
        self.url = "file://" + self.src

    def tearDown(self):
        self.tmp.cleanup()

    def test_urls(self):
        self.assertEqual(fetch.https_url("s3://human-pangenomics/working/HPRC/x.fa.gz"),
                         "https://human-pangenomics.s3.amazonaws.com/working/HPRC/x.fa.gz")
        self.assertEqual(fetch.https_url("https://a/b"), "https://a/b")
        self.assertEqual(fetch.basename("https://zenodo.org/records/1/files/x.fa.gz?download=1"), "x.fa.gz")

    def test_expected_md5(self):
        self.assertIsNone(fetch.expected_md5("", "asm.fa.gz"))
        self.assertEqual(fetch.expected_md5(self.digest.upper(), "asm.fa.gz"), self.digest)
        sums = write(os.path.join(self.d, "md5sum.txt"),
                     f"{'0' * 32}  other.vcf.gz\n{self.digest}  asm.fa.gz\n".encode())
        self.assertEqual(fetch.expected_md5("file://" + sums, "asm.fa.gz"), self.digest)   # the matching line
        one = write(os.path.join(self.d, "asm.fa.gz.md5"), f"{self.digest}  elsewhere/asm.fa.gz\n".encode())
        self.assertEqual(fetch.expected_md5("file://" + one, "asm.fa.gz"), self.digest)
        bad = write(os.path.join(self.d, "bad.md5"), b"not a checksum\n")
        with self.assertRaises(SystemExit):
            fetch.expected_md5("file://" + bad, "asm.fa.gz")

    def test_download_checked(self):
        out = os.path.join(self.d, "out", "asm.fa.gz")
        os.makedirs(os.path.dirname(out))
        fetch.main(["--url", self.url, "--md5", self.digest, "--out", out])
        with open(out, "rb") as f:
            self.assertEqual(f.read(), self.data)
        self.assertFalse(os.path.exists(out + ".part"))

    def test_md5_mismatch_stores_nothing(self):
        out = os.path.join(self.d, "copy.fa.gz")
        with self.assertRaises(SystemExit) as e:
            fetch.main(["--url", self.url, "--md5", "0" * 32, "--out", out])
        self.assertIn("md5 mismatch", str(e.exception))
        self.assertFalse(os.path.exists(out))
        self.assertFalse(os.path.exists(out + ".part"))

    def test_missing_source_fails(self):
        out = os.path.join(self.d, "missing.fa.gz")
        with self.assertRaises(Exception):
            fetch.download("file://" + os.path.join(self.d, "nope.fa.gz"), out + ".part", attempts=1, pause=0)
        self.assertFalse(os.path.exists(out))


if __name__ == "__main__":
    unittest.main()
