"""Small-array checks; run inside the UNRAVEL environment."""
import unittest
import numpy as np
import pandas as pd
from unravel.cluster_stats.quantification import accumulate, metric_rows
from unravel.cluster_stats.cstats import pool_sample_metric
from unravel.cluster_stats.descriptive import summarize_values
from unravel.cluster_stats.mean_intensity import build_label_index, calculate_mean_intensity


class QuantificationTests(unittest.TestCase):
    def test_block_metrics(self):
        rng = np.random.default_rng(12)
        labels = np.asfortranarray(rng.choice([0, 2, 7, 9], size=(13, 12, 11)))
        seg = rng.integers(0, 2, size=labels.shape)
        image = rng.normal(size=labels.shape)
        image[1, 2, 3] = np.nan
        ids = np.array([2, 7, 11])
        means = ['mean_in_cluster', 'mean_in_seg_in_cluster']
        for jobs, block in [(1, 0), (1, 17), (4, 17), (4, 250000)]:
            counts = accumulate(labels, ids, seg, image, means, jobs, block)
            for cid in ids:
                roi = labels == cid
                positive = roi & (seg > 0)
                self.assertEqual(counts['voxels'][cid], roi.sum())
                self.assertEqual(counts['seg_voxels'][cid], positive.sum())
                for metric, mask in zip(means, [roi, positive]):
                    good = mask & np.isfinite(image)
                    self.assertEqual(counts[metric + '_n'][cid], good.sum())
                    np.testing.assert_allclose(counts[metric + '_sum'][cid], image[good].sum(), atol=1e-10)
            for metric in ['label_density', *means]:
                df = metric_rows('sample01', ids, counts, metric, 1e-5, 'rb20')
                self.assertTrue(df.loc[df.cluster_ID == 11, 'value'].isna().all())

    def test_pooling(self):
        frame = pd.DataFrame(dict(condition=['a','a'], sample=['s','s'], side=['LH','RH'],
                                  cluster_ID=[2,2], support=[0,3], cluster_volume=[1,2], value=[np.nan,5]))
        got = pool_sample_metric(frame, 'mean_in_seg_in_cluster', 'weighted_mean_by_support')
        self.assertEqual(got.value.iloc[0], 5)
        frame['support'] = [.2, .8]
        got = pool_sample_metric(frame, 'label_density', 'recompute_from_support_and_volume')
        self.assertAlmostEqual(got.value.iloc[0], 100 / 3)

    def test_descriptive(self):
        frame = pd.DataFrame(dict(metric='mean_z', cluster_ID=2, condition=['a','a','b','b'], value=[1.,3.,5.,7.]))
        summary, effects = summarize_values(frame, ['a','b'])
        self.assertEqual(summary.n.tolist(), [2,2])
        self.assertEqual(effects.mean_difference.iloc[0], -4)
        self.assertNotIn('p_value', effects.columns)
        self.assertTrue(np.isfinite(effects.hedges_g.iloc[0]))

    def test_atlas_mean(self):
        labels = np.array([0,2,2,7,7,7]).reshape(3,2,1)
        image = np.array([100,0,np.nan,1,2,3]).reshape(labels.shape)
        rows = calculate_mean_intensity(image, *build_label_index(labels))
        self.assertEqual(rows[0]['n_voxels'], 1)
        self.assertEqual(rows[0]['mean_intensity'], 0)
        self.assertEqual(rows[1]['mean_intensity'], 2)


if __name__ == '__main__':
    unittest.main()
