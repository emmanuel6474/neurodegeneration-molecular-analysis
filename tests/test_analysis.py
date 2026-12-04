import hashlib
import importlib.metadata
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

from analysis.paths import ROOT
from analysis.verification import catalytic_checks, statistical_checks, network_checks, load_profiles
from analysis.profile_keys import profile_id, APP_SWEDISH


class AnalysisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.directory.cleanup)
        cls.results = Path(cls.directory.name)
        with zipfile.ZipFile(ROOT / 'reference/results.zip') as archive:
            archive.extractall(cls.results)

    def test_engine_version(self):
        self.assertEqual(importlib.metadata.version('makise-bio'), '0.1.0')

    def test_imex_snapshot(self):
        with zipfile.ZipFile(ROOT / 'data/imex.zip') as archive:
            for line in (ROOT / 'data/SHA256SUMS').read_text().splitlines():
                digest, name = line.split()
                with archive.open(name) as f:
                    self.assertEqual(hashlib.file_digest(f, 'sha256').hexdigest(), digest)

    def test_profile_identity(self):
        profiles = load_profiles(self.results / "association/imex_results/profiles.jsonl")
        manifest = json.loads((ROOT / "analysis/evidence_selection.json").read_text())
        for group in ("configuration_profiles", "convergence_profiles"):
            for key in manifest[group]:
                row = profiles[profile_id(profiles, *key)]
                self.assertEqual((row["protein"], row["variant"], row["study"]), tuple(key))
        row = profiles[profile_id(profiles, *APP_SWEDISH)]
        self.assertEqual(profile_id({100: row}, *APP_SWEDISH), 100)

    def test_catalytic_mass_balance(self):
        result = catalytic_checks(self.results)
        self.assertEqual(result['catalytic_branches'], 21)
        self.assertEqual(result['mass_balance_cases'], 6)
        self.assertEqual(result['planning_scenarios'], 4)

    def test_convergence_statistics(self):
        self.assertEqual(statistical_checks(self.results)['comparisons'], 4913)

    def test_association_propagation(self):
        self.assertEqual(network_checks(self.results)['propagation_vectors'], 414)


if __name__ == '__main__':
    unittest.main()
