"""Small-array and Rich help checks; run in the installed UNRAVEL environment."""
import unittest
import numpy as np
import pandas as pd
from unravel.cluster_stats.recursively_mirror_rev_cluster_indices import bilateral_index
from unravel.cluster_stats.sunburst import calculate_regional_volumes
from unravel.cluster_stats.table import collapse_hierarchy
from unravel.core.help_formatter import format_argparse_help


class AnatomyTests(unittest.TestCase):
    def test_bilateral_ids(self):
        img = np.array([0, 0, 7, 9], dtype=np.uint8)
        np.testing.assert_array_equal(bilateral_index(img, img[::-1]), [9, 7, 7, 9])
        with self.assertRaises(ValueError):
            bilateral_index(img, img)

    def test_atlas_volume(self):
        img = np.array([[[2, 2, 7, 7]]])
        atlas = np.array([[[40000, 40000, 123, 0]]])
        before = img.copy()
        values = calculate_regional_volumes(img, atlas, (10, 20, 30))
        self.assertEqual(set(values), {123, 40000})
        self.assertAlmostEqual(values[123], 6e-6)
        self.assertAlmostEqual(values[40000], 12e-6)
        np.testing.assert_array_equal(img, before)
        self.assertEqual(calculate_regional_volumes(np.zeros_like(img), atlas, 30), {})
        self.assertEqual(calculate_regional_volumes(np.ones_like(img), np.ones_like(atlas), 30), {1: 4 * 30**3 / 1e9})

    def test_collapse(self):
        volume = 'Volume_(mm^3)'
        frame = pd.DataFrame({'Depth_0': ['A', 'A', 'B', 'B'],
                              'Depth_1': ['P', 'P', 'P', 'P'],
                              'Depth_2': ['x', 'y', 'z', 'w'], volume: [1., 2., 3., 4.]})
        result = collapse_hierarchy(frame)
        self.assertEqual(len(result), 2)
        self.assertEqual(result.set_index('Depth_0')[volume].to_dict(), {'A': 3., 'B': 7.})
        self.assertEqual(result[volume].sum(), frame[volume].sum())
        pd.testing.assert_frame_equal(collapse_hierarchy(result), result)

    def test_unknown_help_group(self):
        self.assertIn('Default: 1', format_argparse_help('Key options:\n  -x, --example    Default: 1').plain)


if __name__ == '__main__':
    unittest.main()
