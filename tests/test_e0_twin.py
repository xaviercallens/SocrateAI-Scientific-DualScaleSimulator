"""Tests for the E0 digital twin (experiments/e0_twin/e0_twin.py). Each identity is paired with a control that must break it."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "e0_twin"))
import e0_twin as E  # noqa: E402

J = E.J


@pytest.mark.parametrize("ratio", E.RATIOS)
@pytest.mark.parametrize("phi", [0.0, math.pi / 21, 0.37, 1.0])
def test_ring_duality_exact(ratio, phi):
    r = E.ring_identity(ratio * J, phi)
    assert r["spectral_mismatch"] < 1e-10
    assert r["unitary_mismatch"] < 1e-10
    assert r["ipr_mismatch"] is not None and r["ipr_mismatch"] < 1e-10


def test_control_twist_phi_plus_pi_is_wrong():
    # the twist is N*phi + pi; the naive phi + pi breaks the identity at a generic phase
    assert E.ring_identity(1.5 * J, 0.37, theta_dual=0.37 + math.pi)["spectral_mismatch"] > 1e-4


def test_control_zero_twist_breaks():
    assert E.ring_identity(1.5 * J, 0.37, theta_dual=0.0)["spectral_mismatch"] > 1e-4


def test_control_wrong_dual_coupling_breaks():
    assert E.ring_identity(1.5 * J, 0.37, lam_dual=1.1 * 4 * J * J / (1.5 * J))["spectral_mismatch"] > 1e-2


def test_control_wrong_permutation_breaks_the_unitary_map():
    assert E.ring_identity(1.5 * J, 0.37, perm=2)["unitary_mismatch"] > 1e-2


def test_permutation_8_is_a_reflection_of_13():
    # 8 = -13 (mod 21): not a control, the same map up to m -> -m
    assert E.ring_identity(1.5 * J, 0.37, perm=8)["unitary_mismatch"] < 1e-10


def test_arm_V_variance_is_half_lambda_squared():
    assert E.variance_check() < 1e-12


@pytest.mark.parametrize("dist", ["uniform", "gaussian"])
def test_arm_P_variance_matches_in_expectation(dist):
    eps = np.concatenate([E.potential("P", 2.0, seed=s, dist=dist) - E.V0 for s in range(400)])
    assert abs(np.var(eps) - 2.0 ** 2 / 2) < 0.05 * 2.0


def test_proposed_ring_phases_are_one_configuration():
    spec = [np.linalg.eigvalsh(E.dynamical_matrix(E.potential("V", 3.0, p), "ring")) for p in E.PHASES]
    assert max(np.max(np.abs(a - spec[0])) for a in spec) < 1e-10
    # control: a phase that is not a multiple of 2 pi / 21 gives a different spectrum
    other = np.linalg.eigvalsh(E.dynamical_matrix(E.potential("V", 3.0, 0.37), "ring"))
    assert np.max(np.abs(other - spec[0])) > 1e-3


def test_reflection_symmetry_detector():
    assert E.reflection_symmetric(0.0) and E.reflection_symmetric(math.pi / 21)
    assert not E.reflection_symmetric(0.37)


@pytest.mark.parametrize("bc", ["open_free", "open_wall"])
def test_arm0_basis_diagonalises_the_uniform_chain(bc):
    D = E.dynamical_matrix(E.potential("0", 0.0), bc)
    B = E.arm0_basis(bc)
    M = B.conj().T @ D @ B
    assert np.max(np.abs(M - np.diag(np.diag(M)))) < 1e-10
    # control: the other boundary's basis does not
    other = "open_wall" if bc == "open_free" else "open_free"
    B2 = E.arm0_basis(other)
    M2 = B2.conj().T @ D @ B2
    assert np.max(np.abs(M2 - np.diag(np.diag(M2)))) > 1e-3


def test_free_ends_carry_one_spring():
    D = E.dynamical_matrix(E.potential("0", 0.0), "open_free")
    assert abs(D[0, 0].real - (E.V0 + J)) < 1e-12 and abs(D[5, 5].real - (E.V0 + 2 * J)) < 1e-12


def test_frequencies_positive_for_registered_values():
    for bc in E.BCS:
        for r in E.RATIOS:
            assert E.configuration("V", r * J, bc)["omega2_min"] > 0
