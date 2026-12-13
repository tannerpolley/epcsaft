"""JAX transformations against the same-Engine action contract (#476 A3)."""

from collections.abc import Callable, Iterator
from typing import Any

import numpy as np
import pytest

from epcsaft import Mixture, Parameters, PropertyObservable as O, ad, equilibrium as eq
from epcsaft.ad.jax import bind
from tests.native_inputs import A_RECORD, dimer_problem, twin_ethane
from tests.packets import parameters_json

jax = pytest.importorskip("jax")
jnp = jax.numpy
DIRECTIONS = ((1, 20, 0.02), (-2, 10, 0.01), (0.5, -50, 0.03))


@pytest.fixture(autouse=True)
def x64() -> Iterator[None]:
    with jax.enable_x64():
        yield


@pytest.fixture
def binary() -> ad.ActionMap:
    model = Mixture(Parameters.from_json(
        parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"),
    ))
    return ad.density(model, 295, 5000, x=(0.4, 0.6), observables=(O.ResidualEnthalpy, O.ResidualEntropy))


def same(actual: Any, expected: Any) -> None:
    assert actual.dtype == np.float64
    assert np.isfinite(actual).all() and np.isfinite(expected).all()
    np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=0)  # Same-Engine rule.


def directional(f: Callable[[Any], Any], v: Any) -> Callable[[Any], Any]:
    return lambda q: jax.jvp(f, (q,), (v,))[1]


@pytest.mark.parametrize("jit", [False, True])
def test_transforms(binary: ad.ActionMap, jit: bool) -> None:
    f = bind(binary)
    if jit:
        f = jax.jit(f)
    q = jnp.array(binary.point)
    u, v, w = jnp.array(DIRECTIONS)
    weights = jnp.array([0.25, -2])
    np.testing.assert_array_equal(f(q), binary.value(q))
    moved = q + u
    np.testing.assert_array_equal(f(moved), binary.value(moved))
    value, pullback = jax.vjp(f, q)
    same(value, binary.value(q))
    same(pullback(weights)[0], binary.vjp(q, weights))
    same(jax.jacfwd(f)(q), binary.jacobian(q))
    first = directional(f, u)
    second = directional(first, v)
    third = directional(second, w)
    same(first(q), binary.mixed(q, u))
    same(second(q), binary.mixed(q, u, v))
    same(third(q), binary.mixed(q, u, v, w))
    with pytest.raises(ValueError, match="at most three"):
        directional(third, u)(q)


def test_varying_both_directions(binary: ad.ActionMap) -> None:
    f = bind(binary)
    q = jnp.array(binary.point)
    u, v, w = jnp.array(DIRECTIONS)
    du, dv = jnp.array([[0.1, 5, -0.01], [1, 0, 0.02]])

    def mixed(point: Any, a: Any, b: Any) -> Any:
        return directional(directional(f, a), b)(point)

    _, result = jax.jvp(jax.jit(mixed), (q, u, v), (w, du, dv))
    expected = np.sum([binary.mixed(q, u, v, w), binary.mixed(q, du, v), binary.mixed(q, u, dv)], axis=0)
    same(result, expected)


def test_reacting_cp_refuses_second_order() -> None:
    model = twin_ethane(A_RECORD, [])
    state = eq.solve_equilibrium(model, dimer_problem(260, None))
    obs = eq.SolvedStateObservable(eq.SolvedStateObservableKind.EquilibriumIsobaricHeatCapacity)
    mapping = ad.solved(model, state, observables=[obs])
    q = jnp.array(mapping.point)
    d = jnp.array([0., 0., 1., 0.])
    first = directional(bind(mapping), d)
    same(first(q), mapping.jvp(q, d))
    with pytest.raises(RuntimeError, match="first actions only"):
        jax.jit(directional(first, d))(q).block_until_ready()


def test_refuse_wrong_precision_and_shape(binary: ad.ActionMap) -> None:
    f = bind(binary)
    with jax.enable_x64(False), pytest.raises(TypeError, match="x64"):
        f(np.array(binary.point))
    with pytest.raises(TypeError, match="float64"):
        f(jnp.array(binary.point, dtype=np.float32))
    with pytest.raises(ValueError, match="shape"):
        f(np.zeros((3, 1)))
