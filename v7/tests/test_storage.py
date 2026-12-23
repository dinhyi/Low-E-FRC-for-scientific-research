import os
import unittest
from unittest.mock import patch

from v7.cases import EXP, load, matrix
from v7.legacy import ROOT, source
from v7.storage import writable, budget, guard_3d, peak_rss, check_rss


class Limits(unittest.TestCase):
    def test_writes(self):
        for root in [ROOT/f'v{i}' for i in range(1, 6)] + [
                next((ROOT/'experiments').glob(f'{i:02d}_*')) for i in range(1,23)]:
            with self.assertRaises(PermissionError):
                writable(root/'bad.csv')
        with self.assertRaises(PermissionError):
            writable(EXP/'results'/'..'/'cases.toml')
        self.assertEqual(writable(EXP/'results'/'test.csv'), EXP/'results'/'test.csv')

    def test_budget(self):
        cfg, limits = load()
        self.assertEqual(len(list(matrix(cfg))), 45)
        for key in ('experiment_bytes', 'test_bytes', 'table_bytes'):
            cap = limits['storage'][key]
            budget(0, cap-1, cap)
            with self.assertRaises(ValueError):
                budget(1, cap-1, cap)
        self.assertGreater(peak_rss(), 0)
        check_rss(limits['storage']['test_rss_mib'])
        with patch('v7.storage.peak_rss', return_value=513*2**20):
            with self.assertRaises(MemoryError):
                check_rss(512)
        with patch.dict(os.environ, {'SLURM_JOB_ID': ''}):
            for opt in (False, True):
                with self.assertRaises(PermissionError):
                    guard_3d((128, 128, 160), allow_large=opt)
        with patch.dict(os.environ, {'SLURM_JOB_ID': '123'}):
            with self.assertRaises(PermissionError):
                guard_3d((160,160,240))
            self.assertEqual(guard_3d((128,128,160), allow_large=True), 128*128*160*8)
        self.assertEqual(guard_3d((8,10,12)), 7680)
        with self.assertRaises(KeyError):
            source('compare18')
