"""First-order CasADi expressions for native Engine action maps."""

from importlib import import_module
from typing import Any

from .actions import ActionMap


def callback(mapping: ActionMap, *, name: str | None = None) -> Any:
    """Create a CasADi Callback from an independent point to ordered observables.

    Keep the returned object alive while using any graph built from it. It owns
    its Jacobian callback. Only first derivatives are available, so select
    limited-memory Hessians for Ipopt. Native refusals propagate through CasADi.
    """
    try:
        ca = import_module("casadi")
    except ModuleNotFoundError as error:
        if error.name != "casadi":
            raise
        raise ImportError("Install epcsaft[casadi] to use the CasADi callback") from error

    n, m = len(mapping.inputs), len(mapping.outputs)

    class EngineCallback(ca.Callback):  # type: ignore[misc, name-defined]
        def __init__(self, label: str, actions: ActionMap, *, derivative: bool) -> None:
            super().__init__()
            self._actions = actions
            self._derivative = derivative
            self._jacobian: EngineCallback | None = None
            self.construct(label, {"enable_fd": False})

        def get_n_in(self) -> int:
            # CasADi passes both the point and the primal output to a Jacobian.
            return 2 if self._derivative else 1

        def get_n_out(self) -> int:
            return 1

        def get_sparsity_in(self, i: int) -> Any:
            return ca.Sparsity.dense(n if i == 0 else m, 1)

        def get_sparsity_out(self, i: int) -> Any:
            return ca.Sparsity.dense(m, n if self._derivative else 1)

        def eval(self, args: list[Any]) -> list[Any]:
            evaluate = self._actions.jacobian if self._derivative else self._actions.value
            return [ca.DM(evaluate(args[0].nonzeros()))]

        def has_jacobian(self) -> bool:
            return not self._derivative

        def get_jacobian(self, name: str, inames: list[str], onames: list[str], opts: dict[str, Any]) -> Any:
            if self._jacobian is None:
                self._jacobian = EngineCallback(name, self._actions, derivative=True)
            return self._jacobian

    return EngineCallback("epcsaft" if name is None else name, mapping, derivative=False)
