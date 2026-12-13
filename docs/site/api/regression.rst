epcsaft.regression
==================

.. autoapimodule:: epcsaft.regression

.. autoapifunction:: epcsaft.regression.measured_input

.. autoapifunction:: epcsaft.regression.measurement_group

.. autoapifunction:: epcsaft.regression.active_parameter

Use ``permittivity_term_coefficient`` for either a polynomial term's
``coefficient.identity`` or the correlation's
``reciprocal_temperature_coefficient.identity``. Supply the coordinate
scale and bounds in :math:`\mathrm{K}^{-p}` for polynomial power :math:`p`
or in kelvin for the reciprocal term. Only terms used by the selected
bulk permittivity rule can be active.

.. autoapifunction:: epcsaft.regression.coordinate

.. autoapifunction:: epcsaft.regression.reaction_coordinate

.. autoapifunction:: epcsaft.regression.reaction_log_shift

.. autoapifunction:: epcsaft.regression.reaction_enthalpy_shift

.. autoapifunction:: epcsaft.regression.density

.. autoapifunction:: epcsaft.regression.isobaric_heat_capacity

.. autoapifunction:: epcsaft.regression.isochoric_heat_capacity

.. autoapifunction:: epcsaft.regression.speed_of_sound

.. autoapifunction:: epcsaft.regression.isothermal_compressibility

.. autoapifunction:: epcsaft.regression.thermal_expansivity

.. autoapifunction:: epcsaft.regression.joule_thomson

.. autoapifunction:: epcsaft.regression.second_virial

.. autoapifunction:: epcsaft.regression.third_virial

.. autoapifunction:: epcsaft.regression.excess_enthalpy

.. autoapifunction:: epcsaft.regression.excess_volume

.. autoapifunction:: epcsaft.regression.infinite_dilution_activity_coefficient

.. autoapifunction:: epcsaft.regression.henry_constant

.. autoapifunction:: epcsaft.regression.observation

.. autoapifunction:: epcsaft.regression.log_linear

.. autoapifunction:: epcsaft.regression.cell_potential

.. autoapifunction:: epcsaft.regression.addition_enthalpy

.. autoapifunction:: epcsaft.regression.predict

.. autoapifunction:: epcsaft.regression.differentiate

.. autoapifunction:: epcsaft.regression.fit

.. autoapifunction:: epcsaft.regression.global_fit

.. autoapiclass:: epcsaft.regression.GlobalFitControls

.. autoapiclass:: epcsaft.regression.DifferentialEvolution

.. autoapiclass:: epcsaft.regression.GlobalFitResult

.. autoapiclass:: epcsaft.regression.GlobalSample

.. autoapiclass:: epcsaft.regression.GlobalPolish

.. autoapiclass:: epcsaft.regression.GlobalMinimum

.. autoapifunction:: epcsaft.regression.pareto

.. autoapiclass:: epcsaft.regression.EpsilonConstraint

.. autoapiclass:: epcsaft.regression.AugmentedChebyshev

.. autoapiclass:: epcsaft.regression.ParetoResult

.. autoapiclass:: epcsaft.regression.ParetoPoint

.. autoapifunction:: epcsaft.regression.profile_likelihood

.. autoapiclass:: epcsaft.regression.ProfileResult

.. autoapiclass:: epcsaft.regression.ProfilePoint

.. autoapiclass:: epcsaft.regression.ProfileInterval

.. autoapiclass:: epcsaft.regression.ProfileLimit

.. autoapifunction:: epcsaft.regression.log_target_evaluator

.. py:class:: LogTargetEvaluator
   :module: epcsaft.regression

   Create an evaluator with :py:func:`epcsaft.regression.log_target_evaluator`.

.. autoapimethod:: epcsaft.regression.LogTargetEvaluator.__call__

.. autoapiclass:: epcsaft.regression.LogTargetResult

.. autoapifunction:: epcsaft.regression.score_design

.. autoapiclass:: epcsaft.regression.DesignCandidate

.. autoapiclass:: epcsaft.regression.DesignResult

.. autoapiclass:: epcsaft.regression.DesignScore

.. autoapiclass:: epcsaft.regression.DesignStep

.. autoapifunction:: epcsaft.regression.fitted_parameters

.. autoapifunction:: epcsaft.regression.electrolyte

.. autoapifunction:: epcsaft.regression.mixture_osmotic_coefficient

.. autoapifunction:: epcsaft.regression.hydration_hold

.. autoapifunction:: epcsaft.regression.evaluate_coordinates

.. autoapifunction:: epcsaft.regression.evaluate_checks

.. autoapifunction:: epcsaft.regression.saturation_pressure_observation

Re-exported names
-----------------

* ``epcsaft.regression.MinimaxRequest`` → :py:obj:`epcsaft._core.MinimaxRequest`
* ``epcsaft.regression.MinimaxResult`` → :py:obj:`epcsaft._core.MinimaxResult`
* ``epcsaft.regression.MinimaxRow`` → :py:obj:`epcsaft._core.MinimaxRow`
* ``epcsaft.regression.ObservationEvaluation`` → :py:obj:`epcsaft._core.ObservationEvaluation`
* ``epcsaft.regression.HydrationHold`` → :py:obj:`epcsaft._core.HydrationHold`
* ``epcsaft.regression.HoldResult`` → :py:obj:`epcsaft._core.HoldResult`
* ``epcsaft.regression.EvaluatedCoordinates`` → :py:obj:`epcsaft._core.EvaluatedCoordinates`
* ``epcsaft.regression.CheckMetric`` → :py:obj:`epcsaft._core.CheckMetric`
* ``epcsaft.regression.CheckGroup`` → :py:obj:`epcsaft._core.CheckGroup`
* ``epcsaft.regression.CheckResult`` → :py:obj:`epcsaft._core.CheckResult`
* ``epcsaft.regression.CoordinateTarget`` → :py:obj:`epcsaft._core.CoordinateTarget`
* ``epcsaft.regression.Coordinate`` → :py:obj:`epcsaft._core.Coordinate`
* ``epcsaft.regression.CoordinateSet`` → :py:obj:`epcsaft._core.CoordinateSet`
* ``epcsaft.regression.FitControls`` → :py:obj:`epcsaft._core.FitControls`
* ``epcsaft.regression.FitLoss`` → :py:obj:`epcsaft._core.FitLoss`
* ``epcsaft.regression.LossKind`` → :py:obj:`epcsaft._core.LossKind`
* ``epcsaft.regression.GlobalSampler`` → :py:obj:`epcsaft._core.GlobalSampler`
* ``epcsaft.regression.GaussianPrior`` → :py:obj:`epcsaft._core.GaussianPrior`
* ``epcsaft.regression.FitCovariance`` → :py:obj:`epcsaft._core.FitCovariance`
* ``epcsaft.regression.PredictionUncertainty`` → :py:obj:`epcsaft._core.PredictionUncertainty`
* ``epcsaft.regression.FitResult`` → :py:obj:`epcsaft._core.FitResult`
* ``epcsaft.regression.Observation`` → :py:obj:`epcsaft._core.Observation`
* ``epcsaft.regression.ReactionLogPolynomial`` → :py:obj:`epcsaft._core.ReactionLogPolynomial`
* ``epcsaft.regression.ObservationKind`` → :py:obj:`epcsaft._core.ObservationKind`
* ``epcsaft.regression.ObservationStatus`` → :py:obj:`epcsaft._core.ObservationStatus`
* ``epcsaft.regression.Prediction`` → :py:obj:`epcsaft._core.Prediction`
* ``epcsaft.regression.PredictionGradient`` → :py:obj:`epcsaft._core.PredictionGradient`
* ``epcsaft.regression.ResidualForm`` → :py:obj:`epcsaft._core.ResidualForm`
* ``epcsaft.regression.TrialFailure`` → :py:obj:`epcsaft._core.TrialFailure`
* ``epcsaft.regression.reaction_log10_reciprocal`` → :py:obj:`epcsaft._core.reaction_log10_reciprocal`
* ``epcsaft.regression.MeasuredInputKind`` → :py:obj:`epcsaft._core.MeasuredInputKind`
* ``epcsaft.regression.MeasuredInput`` → :py:obj:`epcsaft._core.MeasuredInput`
* ``epcsaft.regression.MeasurementGroup`` → :py:obj:`epcsaft._core.MeasurementGroup`
* ``epcsaft.regression.MeasurementUncertainty`` → :py:obj:`epcsaft._core.MeasurementUncertainty`
* ``epcsaft.regression.InputReconciliation`` → :py:obj:`epcsaft._core.InputReconciliation`
