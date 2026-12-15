import numpy as np
from src.physics.diagnostics.statistics import edge_radial_mean, pearson_correlation_coefficient

def test_edge_radial_mean():
    # 10 values. The outer 20% is 2 values, but min_points is 3,
    # so the last 3 are used.
    values = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]
    
    result = edge_radial_mean(values, fraction=0.2, min_points=3)
    
    # Mean of [8.0, 9.0, 10.0] = 9.0
    assert np.isclose(result, 9.0)

def test_edge_radial_mean_with_nans():
    values = [1.0, 2.0, 3.0, np.nan, 8.0, 9.0, 10.0, np.nan]
    result = edge_radial_mean(values, fraction=0.5, min_points=2)
    # Finite values: [1, 2, 3, 8, 9, 10]. Last 3 (50% of 6): [8, 9, 10]
    assert np.isclose(result, 9.0)

def test_pearson_correlation_coefficient():
    a = np.array([1.0, 2.0, 3.0, 4.0])
    b = np.array([2.0, 4.0, 6.0, 8.0]) # Perfect correlation (1.0)
    
    result = pearson_correlation_coefficient(a, b)
    assert np.isclose(result, 1.0)

def test_pearson_invalid_data():
    a = np.array([1.0, 1.0, 1.0, 1.0]) # Zero standard deviation
    b = np.array([2.0, 4.0, 6.0, 8.0])
    assert pearson_correlation_coefficient(a, b) is None