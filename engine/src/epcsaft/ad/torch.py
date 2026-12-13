"""PyTorch reverse-mode derivatives of fixed-branch Engine action maps."""

from typing import Any, cast

import torch  # type: ignore[import-not-found, unused-ignore]

from .actions import ActionMap


def value(mapping: ActionMap, point: torch.Tensor) -> torch.Tensor:
    """Evaluate one CPU float64 vector in mapping.inputs order.

    The result is a vector in mapping.outputs order. Backward and double
    backward require native first and mixed second actions, respectively.
    """
    if point.device.type != "cpu" or point.dtype != torch.float64:
        raise TypeError("expected a CPU float64 tensor")
    if point.layout != torch.strided or point.ndim != 1:
        raise ValueError("expected a dense vector of independent coordinates")
    return cast(torch.Tensor, _Value.apply(mapping, point))


class _Value(torch.autograd.Function):  # type: ignore[misc, unused-ignore]
    @staticmethod
    def forward(ctx: Any, mapping: ActionMap, point: torch.Tensor) -> torch.Tensor:
        ctx.mapping = mapping
        ctx.save_for_backward(point)
        return point.new_tensor(mapping.value(point.tolist()))

    @staticmethod
    def backward(ctx: Any, weights: torch.Tensor) -> tuple[None, torch.Tensor]:
        point, = ctx.saved_tensors
        return None, _VJP.apply(ctx.mapping, point, weights)


class _VJP(torch.autograd.Function):  # type: ignore[misc, unused-ignore]
    @staticmethod
    def forward(ctx: Any, mapping: ActionMap, point: torch.Tensor, weights: torch.Tensor) -> torch.Tensor:
        ctx.mapping = mapping
        ctx.save_for_backward(point, weights)
        return point.new_tensor(mapping.vjp(point.tolist(), weights.tolist()))

    @staticmethod
    def backward(ctx: Any, direction: torch.Tensor) -> tuple[None, torch.Tensor, torch.Tensor | None]:
        if torch.is_grad_enabled():
            raise NotImplementedError("PyTorch supports at most double backward for Engine actions")
        point, weights = ctx.saved_tensors
        mapping: ActionMap = ctx.mapping
        q, v = point.tolist(), direction.tolist()
        # D(Jᵀw)ᵀv has a mixed-action contraction for q and a JVP for w.
        mixed = direction.new_tensor(mapping.jacobian(q, v))
        grad_weights = weights.new_tensor(mapping.jvp(q, v)) if ctx.needs_input_grad[2] else None
        return None, weights @ mixed, grad_weights
