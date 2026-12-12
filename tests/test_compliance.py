"""Repository compliance gate: synthetic data, no banned claims, stdlib only."""

import ast
import re
import sys
import unittest
from pathlib import Path

from support import EXAMPLES, ROOT

TEXT_SUFFIXES = {".py", ".md", ".toml", ".yml", ".yaml", ".cff", ".txt", ".R", ".csv"}

BANNED_PATTERNS = [
    r"impact\s+factor",
    r"\bJCR\b",
    r"journal\s+citation\s+reports",
    r"中科院",
    r"SCI\s*分区",
    r"\bquartile\b",
    r"\bQ[1-4]\b",
    r"sci[- ]?hub",
    r"paywall",
    r"libgen",
    r"\bZotero\b",
    r"salary",
    r"hospital\s+ranking",
    r"\bdiagnos(e|is|tic)\s+(and|or)\s+treat",
    r"prescrib(e|ing)",
    r"dose\s+recommendation",
]

STDLIB = set(sys.stdlib_module_names) if hasattr(sys, "stdlib_module_names") else set()


SELF = Path(__file__).resolve()


def _text_files():
    for path in ROOT.rglob("*"):
        if not path.is_file() or path.resolve() == SELF:
            continue
        if ".git" in path.parts or "build" in path.parts or "dist" in path.parts:
            continue
        if path.suffix in TEXT_SUFFIXES:
            yield path


class ComplianceTests(unittest.TestCase):
    def test_no_banned_claims(self):
        hits = []
        for path in _text_files():
            text = path.read_text(encoding="utf-8", errors="ignore")
            for pattern in BANNED_PATTERNS:
                for match in re.finditer(pattern, text, flags=re.IGNORECASE):
                    hits.append(f"{path.relative_to(ROOT)}: {match.group(0)}")
        self.assertEqual(hits, [])

    def test_no_phi_like_identifiers(self):
        allowed = re.compile(r"^(SYN-[A-Za-z]*\d+|SYN-[A-Za-z]+\d+)$")
        for path in EXAMPLES.glob("*.csv"):
            lines = path.read_text().splitlines()
            header = lines[0].split(",")
            id_columns = [i for i, name in enumerate(header)
                          if name in {"cluster", "subject", "participant"}]
            for line in lines[1:]:
                cells = line.split(",")
                for idx in id_columns:
                    if idx < len(cells) and cells[idx]:
                        self.assertRegex(cells[idx], allowed, f"{path.name}: {cells[idx]}")

    def test_examples_marked_synthetic(self):
        readme = (EXAMPLES / "README.md").read_text()
        self.assertIn("synthetic_demo_only", readme)

    def test_no_third_party_imports(self):
        allowed = STDLIB | {"clinical_lmm_cli"}
        offenders = []
        for path in (ROOT / "src").rglob("*.py"):
            tree = ast.parse(path.read_text())
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for alias in node.names:
                        root = alias.name.split(".")[0]
                        if root not in allowed:
                            offenders.append(f"{path.name}: {root}")
                elif isinstance(node, ast.ImportFrom):
                    if node.level:
                        continue
                    root = (node.module or "").split(".")[0]
                    if root and root not in allowed:
                        offenders.append(f"{path.name}: {root}")
        self.assertEqual(offenders, [])

    def test_pyproject_zero_dependencies(self):
        text = (ROOT / "pyproject.toml").read_text()
        self.assertIn("dependencies = []", text)
        self.assertIn('build-backend = "setuptools.build_meta"', text)
        self.assertIn('clinical-lmm = "clinical_lmm_cli.cli:main"', text)

    def test_license_mit(self):
        text = (ROOT / "LICENSE").read_text()
        self.assertIn("MIT License", text)
        self.assertIn("Permission is hereby granted", text)

    def test_ci_matrix(self):
        text = (ROOT / ".github/workflows/ci.yml").read_text()
        for version in ('"3.10"', '"3.11"', '"3.12"'):
            self.assertIn(version, text)
        self.assertIn("unittest discover", text)
        self.assertIn("build --wheel", text)

    def test_jikeyan_urls_are_allowlisted(self):
        allowed = {
            "https://jikeyan.cn/en/tools/",
            "https://jikeyan.cn/en/",
            "https://jikeyan.cn/download/",
            "https://global.jikeyan.cn/en/mesh/",
        }
        text = (ROOT / "README.md").read_text()
        found = set(re.findall(r"https://[a-z.]*jikeyan\.cn[^\s)\]\"'<>]*", text))
        self.assertEqual(found - allowed, set())

    def test_no_tomllib_use(self):
        offenders = []
        for path in (ROOT / "tests").rglob("*.py"):
            if re.search(r"^\s*(import|from)\s+tomllib", path.read_text(), re.M):
                offenders.append(path.name)
        self.assertEqual(offenders, [])

    def test_readme_states_no_clinical_advice(self):
        text = (ROOT / "README.md").read_text().lower()
        self.assertRegex(text, r"not\s+a\s+medical\s+device")
        self.assertIn("synthetic", text)

    def test_example_ids_prefixed(self):
        for path in EXAMPLES.glob("*.csv"):
            first = path.read_text().splitlines()[1]
            self.assertTrue("SYN-" in first, path.name)

    def test_no_network_calls(self):
        banned = ("urllib.request", "http.client", "socket", "requests", "subprocess")
        offenders = []
        for path in (ROOT / "src").rglob("*.py"):
            text = path.read_text()
            for token in banned:
                if token in text:
                    offenders.append(f"{path.name}: {token}")
        self.assertEqual(offenders, [])


if __name__ == "__main__":
    unittest.main()
