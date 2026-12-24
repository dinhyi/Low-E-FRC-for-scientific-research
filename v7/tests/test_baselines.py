import hashlib
import unittest

from v7.baselines import (
    DEFAULT,
    NAMES,
    get_metadata,
    list_baselines,
    load_baseline,
    resolve_name,
    table_path,
)
from v7.legacy import ROOT


class BaselineRegistryTests(unittest.TestCase):
    def test_catalog_and_aliases(self):
        self.assertEqual(list_baselines(), ('V7-CW', 'V7-SW', 'V7-FW'))
        self.assertEqual(NAMES, ('V7-CW', 'V7-SW', 'V7-FW'))
        self.assertEqual(DEFAULT, 'V7-SW')
        for alias, expected in (
            ('V7-CW', 'V7-CW'),
            ('v7-cw', 'V7-CW'),
            ('P18', 'V7-CW'),
            ('P18_fixed_shaped_b70', 'V7-CW'),
            ('V7_P18_SOL70', 'V7-CW'),
            ('V7-SW', 'V7-SW'),
            ('P15', 'V7-SW'),
            ('V7-FW', 'V7-FW'),
            ('F18', 'V7-FW'),
        ):
            self.assertEqual(resolve_name(alias), expected)
        for bad in ('', '   ', 'P16', 'F20', 'V7-XX', None):
            with self.assertRaises(KeyError):
                resolve_name(bad)

    def test_tables_match_exp23_provenance_and_roundtrip(self):
        for name in list_baselines():
            meta = get_metadata(name)
            path = table_path(name, verify=True)
            src = ROOT / meta['provenance']['exp23_source']
            self.assertTrue(src.is_file(), f'missing Exp 23 provenance source: {src}')
            with src.open('rb') as f:
                src_sha = hashlib.file_digest(f, 'sha256').hexdigest()
            self.assertEqual(src_sha, meta['sha256'])
            self.assertEqual(path.stat().st_size, meta['bytes'])

        # Full SOLTube reconstruction check on the default baseline (fast, in-memory)
        meta_sw = get_metadata('V7-SW')
        eq = load_baseline('V7-SW', verify=True)
        self.assertAlmostEqual(eq.rw, meta_sw['parameters']['rw_m'], places=12)
        self.assertAlmostEqual(eq.E, 1.5, places=12)
        self.assertAlmostEqual(eq.law.b, 0.70, places=12)
        self.assertEqual(eq.N, 320)
        self.assertTrue(eq.converged)
