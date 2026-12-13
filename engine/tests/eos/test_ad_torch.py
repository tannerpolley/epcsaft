"""Exercise PyTorch's autograd graph against real Engine action maps."""

from functools import partial

import pytest

from epcsaft import Mixture, Parameters, PropertyActionBatch, PropertyObservable as O, ad, equilibrium as eq
from tests.native_inputs import A_RECORD, dimer_problem, twin_ethane
from tests.packets import parameters_json

torch = pytest.importorskip("torch")
from epcsaft.ad.torch import value  # noqa: E402


@pytest.fixture
def binary() -> ad.ActionMap:
    model = Mixture(Parameters.from_json(
        parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"),
    ))
    return ad.density(model, 295, 5000, x=(0.4, 0.6), observables=(O.ResidualEnthalpy, O.ResidualEntropy))


def test_saved_point_and_repeated_reverse(binary: ad.ActionMap) -> None:
    point = torch.tensor((298.0, 4800.0, 0.45), dtype=torch.float64, requires_grad=True)
    output = value(binary, point)
    assert output.dtype == torch.float64 and output.device.type == "cpu"
    assert tuple(output.tolist()) == binary.value(point.tolist())
    for weights in ((0.25, -2.0), (0.0, 1.0), (0.25, -2.0)):
        gradient, = torch.autograd.grad(output, point, point.new_tensor(weights), retain_graph=True)
        assert tuple(gradient.tolist()) == binary.vjp(point.tolist(), weights)
    with torch.no_grad():
        point[0] += 1
    with pytest.raises(RuntimeError, match="modified by an inplace operation"):
        torch.autograd.grad(output.sum(), point)


def test_gradcheck_and_double_backward(binary: ad.ActionMap) -> None:
    point = torch.tensor(binary.point, dtype=torch.float64, requires_grad=True)

    evaluate = partial(value, binary)
    weights = point.new_tensor((0.25, -2.0), requires_grad=True)
    # PyTorch's standard float64 central-difference checks, including varying output weights.
    assert torch.autograd.gradcheck(evaluate, (point,))
    assert torch.autograd.gradgradcheck(evaluate, (point,), grad_outputs=(weights,))


def test_mixed_action_and_weight_derivative(binary: ad.ActionMap) -> None:
    point = torch.tensor(binary.point, dtype=torch.float64, requires_grad=True)
    weights = point.new_tensor((0.25, -2.0), requires_grad=True)
    gradient, = torch.autograd.grad(value(binary, point), point, weights, create_graph=True)
    direction = (1.0, 20.0, 0.02)
    hessian_v, jvp = torch.autograd.grad(gradient, (point, weights), point.new_tensor(direction), retain_graph=True)
    assert tuple(jvp.tolist()) == binary.jvp(binary.point, direction)
    # Same-Engine comparison from CODING_STANDARDS, using direct mixed directions.
    probe = (-2.0, 15.0, -0.01)
    expected = weights @ point.new_tensor(binary.mixed(binary.point, direction, probe))
    torch.testing.assert_close(hessian_v @ point.new_tensor(probe), expected, rtol=1e-10, atol=0)
    with pytest.raises(NotImplementedError, match="at most double backward"):
        torch.autograd.grad(gradient.sum(), point, create_graph=True)


def test_singular_insertion_preserves_native_rows() -> None:
    salt = Mixture(Parameters.from_json(
        parameters_json("figiel-2025-reference-electrolytes", 3),
        components=("water", "lithium-cation", "chloride-anion"),
    ))
    mapping = ad.pressure(salt, 298.15, 1e5, phase="liquid", x=(1, 0, 0),
                          observables=(O.ResidualEnthalpy, O.LogFugacityCoefficient))
    point = torch.tensor(mapping.point, dtype=torch.float64, requires_grad=True)
    output = value(mapping, point)
    with pytest.raises(ad.ActionUnavailable, match="IonicInsertion") as caught:
        torch.autograd.grad(output.sum(), point)
    assert isinstance(caught.value.native, PropertyActionBatch)
    assert caught.value.native.results[2].action is None
    assert tuple(row.value for row in caught.value.native.results) == tuple(output.tolist())


def test_first_order_only_equilibrium_keeps_native_refusal() -> None:
    model = twin_ethane(A_RECORD, [])
    result = eq.solve_equilibrium(model, dimer_problem(260, None))
    obs = eq.SolvedStateObservable(eq.SolvedStateObservableKind.EquilibriumIsobaricHeatCapacity)
    mapping = ad.solved(model, result, observables=[obs])
    point = torch.tensor(mapping.point, dtype=torch.float64, requires_grad=True)
    gradient, = torch.autograd.grad(value(mapping, point).sum(), point, create_graph=True)
    assert tuple(gradient.tolist()) == mapping.vjp(mapping.point, (1.0,))
    with pytest.raises(ValueError, match="first actions only"):
        gradient[2].backward()


def test_reject_unsupported_tensor(binary: ad.ActionMap) -> None:
    with pytest.raises(TypeError, match="CPU float64"):
        value(binary, torch.tensor(binary.point, dtype=torch.float32))
    with pytest.raises(TypeError, match="CPU float64"):
        value(binary, torch.empty(3, device="meta", dtype=torch.float64))
    with pytest.raises(ValueError, match="dense vector"):
        value(binary, torch.empty((1, 3), dtype=torch.float64))
