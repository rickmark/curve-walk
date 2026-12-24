"""Extract a deterministic plain-text octet stream from an EPUB container.

A derivation that pins its input by digest has to pin the *exact* octets it
reduces. When the published artifact is an EPUB, the extraction from container
to text is itself a step with choices in it, so it belongs in the specification
rather than in a reader's text editor. This module is that step, written out.

The rules, fixed in advance:

    1. Read the spine order from the OPF named by META-INF/container.xml;
       no other file in the container contributes, images and CSS included.
    2. Parse each spine document; discard head, script, style and title.
    3. Emit text nodes verbatim with entities resolved; start a new line at
       every block-level boundary (p, div, br, li, tr, h1-h6, blockquote, pre).
    4. Collapse runs of spaces and tabs to one space, strip trailing spaces,
       collapse three or more blank lines to two, end with exactly one newline.
    5. Map to ASCII: apply the explicit substitution table below, then NFKD, then
       drop combining marks. Any character still outside ASCII is an error, never
       a silent omission.
    6. Encode as ASCII with LF line endings and no byte-order mark.

Nothing is case-folded and no hyphenation is rewritten: those would be further
choices. Rule 5 is a choice too, which is why it is written down here rather
than left to whatever a text editor happens to do.

Variable-time research code; see generate.py for what consumes the output.
"""
import argparse
import hashlib
import re
import unicodedata
import zipfile
from html.parser import HTMLParser
from pathlib import Path
from xml.etree import ElementTree

CONTAINER = "META-INF/container.xml"
SKIP_ELEMENTS = {"head", "script", "style", "title"}
# Rule 5's substitution table, applied before NFKD. Keys are the characters a
# Project Gutenberg EPUB actually carries that NFKD alone would not flatten.
ASCII_SUBSTITUTIONS = {
    "\u00a0": " ", "\u2018": "'", "\u2019": "'", "\u201a": "'", "\u201b": "'",
    "\u201c": '"', "\u201d": '"', "\u201e": '"', "\u2032": "'", "\u2033": '"',
    "\u2010": "-", "\u2011": "-", "\u2012": "-", "\u2013": "-", "\u2014": "--",
    "\u2015": "--", "\u2026": "...", "\u2022": "*", "\u00b7": "*",
    "\u00ab": '"', "\u00bb": '"', "\u2039": "'", "\u203a": "'",
    "\u2009": " ", "\u200a": " ", "\u2002": " ", "\u2003": " ", "\u202f": " ",
    "\u200b": "", "\u200c": "", "\u200d": "", "\ufeff": "", "\u00ad": "",
    "\u00e6": "ae", "\u00c6": "AE", "\u0153": "oe", "\u0152": "OE",
    "\u00df": "ss", "\u00f8": "o", "\u00d8": "O", "\u00b0": " degrees",
    "\u00a3": "GBP", "\u20ac": "EUR", "\u00bd": "1/2", "\u00bc": "1/4",
    "\u00be": "3/4", "\u2044": "/", "\u2212": "-", "\u00d7": "x",
}

BLOCK_ELEMENTS = {
    "blockquote", "br", "div", "h1", "h2", "h3", "h4", "h5", "h6",
    "hr", "li", "p", "pre", "section", "table", "td", "th", "tr",
}


class _TextExtractor(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts = []
        self._skipping = 0

    def handle_starttag(self, tag, attrs):
        if tag in SKIP_ELEMENTS:
            self._skipping += 1
        elif tag in BLOCK_ELEMENTS:
            self.parts.append("\n")

    def handle_endtag(self, tag):
        if tag in SKIP_ELEMENTS:
            self._skipping = max(0, self._skipping - 1)
        elif tag in BLOCK_ELEMENTS:
            self.parts.append("\n")

    def handle_data(self, data):
        if not self._skipping:
            self.parts.append(data)

    def text(self):
        return "".join(self.parts)


def spine_documents(archive):
    """Return the spine's document names, in order, from the container's OPF."""
    container = ElementTree.fromstring(archive.read(CONTAINER))
    rootfiles = [
        element.get("full-path")
        for element in container.iter()
        if element.tag.endswith("rootfile") and element.get("full-path")
    ]
    if not rootfiles:
        raise ValueError("container.xml names no rootfile")
    opf_path = rootfiles[0]
    opf = ElementTree.fromstring(archive.read(opf_path))
    manifest = {}
    order = []
    for element in opf.iter():
        tag = element.tag.rsplit("}", 1)[-1]
        if tag == "item" and element.get("id") and element.get("href"):
            manifest[element.get("id")] = element.get("href")
        elif tag == "itemref" and element.get("idref"):
            order.append(element.get("idref"))
    base = opf_path.rsplit("/", 1)[0] + "/" if "/" in opf_path else ""
    names = []
    for idref in order:
        href = manifest.get(idref)
        if href is None:
            raise ValueError("spine references a missing manifest item: " + idref)
        names.append(base + href.split("#", 1)[0])
    return names


def to_ascii(text):
    """Apply rule 5: substitution table, then NFKD, then drop combining marks."""
    for source, target in ASCII_SUBSTITUTIONS.items():
        text = text.replace(source, target)
    text = unicodedata.normalize("NFKD", text)
    text = "".join(ch for ch in text if not unicodedata.combining(ch))
    remaining = sorted({ch for ch in text if ord(ch) > 127})
    if remaining:
        raise ValueError(
            "characters outside ASCII remain: "
            + ", ".join("U+%04X" % ord(ch) for ch in remaining)
        )
    return text


def normalise(text):
    """Apply rule 4: horizontal whitespace, trailing spaces, blank lines."""
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    text = re.sub(r"[ \t\u00a0]+", " ", text)
    text = re.sub(r" *\n *", "\n", text)
    text = re.sub(r"\n{3,}", "\n\n", text)
    return text.strip("\n") + "\n"


def extract(path):
    """Return the extracted octets for an EPUB file at path."""
    with zipfile.ZipFile(path) as archive:
        pieces = []
        for name in spine_documents(archive):
            parser = _TextExtractor()
            parser.feed(archive.read(name).decode("utf-8"))
            parser.close()
            pieces.append(parser.text())
    return normalise(to_ascii("\n".join(pieces))).encode("ascii")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="EPUB file")
    parser.add_argument("--out", type=Path, help="write the extracted octets here")
    args = parser.parse_args()
    try:
        octets = extract(args.source)
        if args.out:
            args.out.write_bytes(octets)
        print(
            args.source.name,
            len(octets),
            "octets",
            len(octets) * 8,
            "bits",
            "sha256",
            hashlib.sha256(octets).hexdigest(),
        )
    except (OSError, ValueError, zipfile.BadZipFile, UnicodeDecodeError) as error:
        parser.error(str(error))
