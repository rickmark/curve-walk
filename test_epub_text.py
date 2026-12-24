import unittest
import zipfile
from pathlib import Path
from tempfile import TemporaryDirectory

from epub_text import ASCII_SUBSTITUTIONS, extract, normalise, spine_documents, to_ascii

CONTAINER_XML = """<?xml version="1.0"?>
<container version="1.0" xmlns="urn:oasis:names:tc:opendocument:xmlns:container">
  <rootfiles><rootfile full-path="OEBPS/content.opf"
    media-type="application/oebps-package+xml"/></rootfiles>
</container>
"""

CONTENT_OPF = """<?xml version="1.0"?>
<package xmlns="http://www.idpf.org/2007/opf" version="3.0" unique-identifier="id">
  <manifest>
    <item id="one" href="one.xhtml" media-type="application/xhtml+xml"/>
    <item id="two" href="two.xhtml" media-type="application/xhtml+xml"/>
    <item id="art" href="cover.jpg" media-type="image/jpeg"/>
  </manifest>
  <spine><itemref idref="one"/><itemref idref="two"/></spine>
</package>
"""

ONE = """<html><head><title>Dropped</title><style>p { color: red }</style></head>
<body><h1>A Heading</h1><p>First \u201cparagraph\u201d &amp; more.</p>
<script>var dropped = 1;</script></body></html>
"""

TWO = """<html><body><p>Second\u2014paragraph.</p><p>Third.</p></body></html>"""


def build_epub(path, one=ONE, two=TWO):
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("mimetype", "application/epub+zip")
        archive.writestr("META-INF/container.xml", CONTAINER_XML)
        archive.writestr("OEBPS/content.opf", CONTENT_OPF)
        archive.writestr("OEBPS/one.xhtml", one)
        archive.writestr("OEBPS/two.xhtml", two)
        archive.writestr("OEBPS/cover.jpg", b"\xff\xd8\xff\xe0 not an image really")
    return path


class AsciiTests(unittest.TestCase):
    def test_substitutions_are_applied(self):
        self.assertEqual(to_ascii("\u201cquoted\u201d \u2014 and\u2026"), '"quoted" -- and...')

    def test_accents_are_decomposed_not_dropped(self):
        self.assertEqual(to_ascii("caf\u00e9 na\u00efve"), "cafe naive")

    def test_untranslatable_characters_raise(self):
        with self.assertRaises(ValueError) as caught:
            to_ascii("a \u4e2d b")
        self.assertIn("U+4E2D", str(caught.exception))

    def test_every_substitution_lands_in_ascii(self):
        for source in ASCII_SUBSTITUTIONS:
            with self.subTest(source=source):
                to_ascii(source)


class NormaliseTests(unittest.TestCase):
    def test_whitespace_rules(self):
        self.assertEqual(normalise("a  \t b"), "a b\n")
        self.assertEqual(normalise("a \n\n\n\n b"), "a\n\nb\n")
        self.assertEqual(normalise("\n\n a \n\n"), "a\n")

    def test_line_endings_are_lf(self):
        self.assertEqual(normalise("a\r\nb\rc"), "a\nb\nc\n")


class ExtractTests(unittest.TestCase):
    def test_spine_order_and_content(self):
        with TemporaryDirectory() as folder:
            path = build_epub(Path(folder) / "book.epub")
            with zipfile.ZipFile(path) as archive:
                self.assertEqual(
                    spine_documents(archive), ["OEBPS/one.xhtml", "OEBPS/two.xhtml"]
                )
            octets = extract(path)
        text = octets.decode("ascii")
        self.assertEqual(
            text,
            'A Heading\n\nFirst "paragraph" & more.\n\nSecond--paragraph.\n\nThird.\n',
        )

    def test_head_script_and_style_are_dropped(self):
        with TemporaryDirectory() as folder:
            text = extract(build_epub(Path(folder) / "book.epub")).decode("ascii")
        for unwanted in ("Dropped", "color: red", "var dropped"):
            self.assertNotIn(unwanted, text)

    def test_extraction_is_byte_identical_across_runs(self):
        with TemporaryDirectory() as folder:
            path = build_epub(Path(folder) / "book.epub")
            self.assertEqual(extract(path), extract(path))

    def test_missing_spine_item_raises(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "broken.epub"
            with zipfile.ZipFile(path, "w") as archive:
                archive.writestr("META-INF/container.xml", CONTAINER_XML)
                archive.writestr(
                    "OEBPS/content.opf",
                    CONTENT_OPF.replace('<item id="one" href="one.xhtml"', '<item id="x" href="x.xhtml"'),
                )
            with self.assertRaises(ValueError):
                extract(path)


if __name__ == "__main__":
    unittest.main()
