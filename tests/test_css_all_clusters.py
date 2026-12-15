"""Tests for cstats_summary --all-clusters. Run within your UNRAVEL dev environment."""
import numpy as np
import pandas as pd
import pytest

from unravel.cluster_stats.descriptive import exploratory_cluster_tests


def measurements(groups=("Control", "Drug")):
    rows = []
    for metric in ("label_density", "mean_in_cluster_rb20"):
        for cluster_id in (1, 2, 3):
            for group in groups:
                for i in range(4):
                    effect = (10.0 if group == "Drug" and cluster_id == 1 else 0)
                    value = i * .1 + effect
                    if cluster_id == 3 and group == "Drug" and i > 0:
                        value = np.nan
                    rows.append(dict(metric=metric, cluster_ID=cluster_id,
                                     sample=f"{group}_{i}", condition=group,
                                     value=value, status="ok" if np.isfinite(value) else "missing"))
    return pd.DataFrame(rows)


def test_two_group_ttest_preserves_all_clusters():
    result = exploratory_cluster_tests(measurements(), ["Control", "Drug"], test="auto")
    assert len(result) == 6
    assert set(result.cluster_ID) == {1, 2, 3}
    assert set(result.test) == {"ttest"}
    assert set(result.loc[result.cluster_ID == 3, "status"]) == {"insufficient_data"}
    assert result.loc[result.cluster_ID == 3, "p-fdr"].isna().all()
    assert result.loc[result.cluster_ID == 1, "reject_fdr"].all()
    assert not result.loc[result.cluster_ID == 2, "reject_fdr"].any()
    assert result.groupby('metric').size().eq(3).all()


def test_three_group_tukey_and_dunnett():
    df = measurements(groups=("Control", "Drug", "Other"))
    for test, expected in (("auto", "tukey"), ("dunnett", "dunnett")):
        result = exploratory_cluster_tests(df, ["Control", "Drug", "Other"], test=test)
        assert set(result.test) == {expected}
        assert set(result.cluster_ID) == {1, 2, 3}
        assert len(result) == (18 if expected == "tukey" else 12)
        assert result.loc[result.cluster_ID == 3, "p-fdr"].isna().all()


def test_alternative_validation():
    with pytest.raises(ValueError):
        exploratory_cluster_tests(measurements(), ["Control", "Drug"], test="ttest", alternative="greater")
