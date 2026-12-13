"""Float64 JAX client for fixed-branch Engine actions."""

from collections.abc import Callable
from importlib import import_module
from itertools import product
from typing import Any, cast

from .actions import ActionMap


def bind(mapping: ActionMap) -> Callable[[Any], Any]:
    """Return a function of one float64 vector in mapping.inputs order.

    Enable JAX x64 before creating the input. The output follows mapping.outputs.
    Differentiation requires all native columns at the requested order, up to
    three on smooth branches. The host returns dense derivative tensors.
    Refusals report the first 1024 UTF-8 bytes of the Engine diagnostic.
    """
    jax = import_module("jax")
    import numpy as np

    n = len(mapping.inputs)
    message = jax.ShapeDtypeStruct((1024,), np.uint8)

    def check_status(data: Any) -> None:
        text = np.asarray(data).tobytes().rstrip(b"\0")
        if text:
            raise RuntimeError(text.decode(errors="replace"))

    def at_order(order: int) -> Callable[[Any], Any]:
        shape = (len(mapping.outputs),) + (n,) * order
        basis = np.eye(n).tolist() if order >= 2 else []

        def native(q: Any) -> Any:
            if order == 0:
                return np.asarray(mapping.value(q), dtype=np.float64)
            # Keep every tangent out of the callback. Only unit directions
            # are fixed here, leaving all contractions differentiable in JAX.
            columns = [mapping.jacobian(q, *fixed) for fixed in product(basis, repeat=order - 1)]
            return np.stack(columns, axis=1).reshape(shape)

        # Exceptions are effects, so transport refusals as data through the
        # pure callback and raise only on the failure branch of an IO callback.
        def checked(q: Any) -> tuple[Any, Any]:
            diagnostic = np.zeros(message.shape, dtype=message.dtype)
            try:
                return native(np.asarray(q)), diagnostic
            except (ValueError, RuntimeError) as exc:
                encoded = f"{type(exc).__name__}: {exc}".encode()[:diagnostic.size]
                diagnostic[:len(encoded)] = np.frombuffer(encoded, dtype=np.uint8)
                return np.full(shape, np.nan), diagnostic

        def read(q: Any) -> Any:
            if not jax.config.x64_enabled or q.dtype != np.float64:
                raise TypeError("enable JAX x64 and supply a float64 point")
            if q.shape != (n,):
                raise ValueError(f"expected a point of shape ({n},)")
            spec = jax.ShapeDtypeStruct(shape, np.float64)
            result, error = jax.pure_callback(checked, (spec, message), q, vmap_method="sequential")
            jax.experimental.io_callback(check_status, None, error)
            return result

        evaluate = jax.custom_jvp(read)

        def jvp(primals: tuple[Any], tangents: tuple[Any]) -> tuple[Any, Any]:
            if order == 3:
                raise ValueError("Engine actions support at most three derivatives")
            (q,), (direction,) = primals, tangents
            return evaluate(q), at_order(order + 1)(q) @ direction

        evaluate.defjvp(jvp)
        return cast(Callable[[Any], Any], evaluate)

    return at_order(0)
