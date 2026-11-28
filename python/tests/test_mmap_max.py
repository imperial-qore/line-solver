"""Regression tests for the marked fork-join synchronization process."""
import numpy as np
import pytest

from line_solver.api.mam.mmap_ops import mmap_isfeasible, mmap_lambda, mmap_max


def test_mmap_max_poisson_join_generator_and_throughput():
    a = [np.array([[-2.]]), np.array([[2.]]), np.array([[2.]])]
    b = [np.array([[-3.]]), np.array([[3.]]), np.array([[3.]])]
    result = mmap_max(a, b, 1)
    np.testing.assert_array_equal(result[0], [[-5, 2, 3], [0, -3, 0], [0, 0, -2]])
    np.testing.assert_array_equal(result[1], [[0, 0, 0], [3, 0, 0], [2, 0, 0]])
    assert mmap_isfeasible(result)
    assert mmap_lambda(result)[0] == pytest.approx(30 / 19)


@pytest.mark.parametrize('capacity', [1, 2])
def test_mmap_max_multiphase_and_marks_are_feasible(capacity):
    a0 = np.array([[-5., 1.], [2., -6.]])
    b0 = np.array([[-4., 1.], [1., -3.]])
    a_marks = [np.diag([1., 3.]), np.diag([3., 1.])]
    b_marks = [np.diag([1., .5]), np.diag([2., 1.5])]
    a = [a0, sum(a_marks), *a_marks]
    b = [b0, sum(b_marks), *b_marks]
    result = mmap_max(a, b, capacity)
    assert result[0].shape == (4 * (1 + 2 * capacity),) * 2
    np.testing.assert_allclose(result[0][:4, :4], np.kron(a0, np.eye(2)) + np.kron(np.eye(2), b0))
    np.testing.assert_allclose(result[1], result[2] + result[3])
    np.testing.assert_allclose((result[0] + result[1]).sum(axis=1), 0, atol=1e-12)
    assert mmap_isfeasible(result)
