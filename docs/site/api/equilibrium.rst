epcsaft.equilibrium.problem
===========================

.. autoapimodule:: epcsaft.equilibrium.problem

.. autoapimodule:: epcsaft.equilibrium

.. py:currentmodule:: epcsaft.equilibrium.problem

.. autoapiclass:: epcsaft.equilibrium.problem.Free
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.Pinned
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.Phase
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.Discover
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.Feed
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.MoleFractions
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.Amounts
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.MassFractions
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.Molalities
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.NeutralReference
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.Reaction
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.PhaseSnapshot
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapifunction:: epcsaft.equilibrium.problem.phase_transfer_driving_force

.. autoapifunction:: epcsaft.equilibrium.problem.reaction_affinity

.. autoapiclass:: epcsaft.equilibrium.problem.Solid
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft.equilibrium.problem.Problem
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapifunction:: epcsaft.equilibrium.problem.problem_from_mapping

.. autoapifunction:: epcsaft.equilibrium.problem.solve_equilibrium

.. autoapifunction:: epcsaft.equilibrium.derivative

.. autoapifunction:: epcsaft.equilibrium.boundary_actions

.. autoapiclass:: epcsaft.equilibrium.problem.BoundaryControls
   :members:
   :special-members: __init__

.. autoapifunction:: epcsaft.equilibrium.problem.compile_problem

.. autoapifunction:: epcsaft.equilibrium.problem.trace_characteristic

.. autoapifunction:: epcsaft.equilibrium.problem.continue_equilibrium

.. autoapifunction:: epcsaft.equilibrium.problem.asl_record

.. autoapifunction:: epcsaft.equilibrium.problem.bubble_point

.. autoapifunction:: epcsaft.equilibrium.problem.dew_point

.. autoapifunction:: epcsaft.equilibrium.problem.solve_equilibrium_starts

.. autoapifunction:: epcsaft.equilibrium.problem.flash

.. autoapifunction:: epcsaft.equilibrium.problem.tp_flash

.. autoapifunction:: epcsaft.equilibrium.problem.critical_point

.. autoapifunction:: epcsaft.equilibrium.problem.property_diagram

Property diagrams reject ``arc.monitor`` and ``arc.event_policy``. Only mixtures
accept explicit ``arc.temperature_bounds`` and ``arc.pressure_bounds``.

``PropertyCurve.domain_violations`` indexes path states or batch points from
zero within each curve, including failed batch positions. Path rows follow
accepted states, critical points, auxiliary states and rejected states in
that order. Derived pure
``Lever`` and ``Quality`` lines report ``None`` because the dome already accounts
for those nodes. ``diagram.domain_violations`` indexes the concatenated rows
of the dome and non-derived lines in request order.

.. autoapifunction:: epcsaft.equilibrium.problem.property_point

.. autoapiclass:: epcsaft._core.PropertyQuantity
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.LineStatus
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.Homogeneous
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.Saturation
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.Lever
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.Quality
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.PropertyDiagramOptions
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.PropertyPhase
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.PropertyPoint
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.PropertyCurve
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.PropertyDiagram
   :members:
   :undoc-members:

.. autoapifunction:: epcsaft.equilibrium.problem.cloud_shadow_curve

Cloud seeds use K, Pa, mole fractions and mol/m³. The section bounds
and ``xi`` are dimensionless polymer mass fractions. Polymer weights
follow positive polymer support in model order. Both ``mn`` and ``mw``
use kg/mol. Dispersity, natural log mole fractions and the lean chemical
residual are dimensionless. Phase, species and arm indices start at zero.
``from_arm`` identifies the incoming arm and ``to`` the optional outgoing arm.

.. autoapiclass:: epcsaft._core.CloudSeed
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.CloudOptions
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.PolymerPhase
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.CloudPoint
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.LeanBound
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.CloudArm
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.CriticalPassage
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.CloudCurve
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.PhaseSeed
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft._core.DiagramSeed
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft._core.CriticalSeed
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft._core.LineOptions
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft._core.DiagramOptions
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft._core.MonitorOptions
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapiclass:: epcsaft._core.AdjacentTemperature
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __enter__, __exit__

.. autoapifunction:: epcsaft.equilibrium.problem.binary_phase_diagram

.. autoapifunction:: epcsaft.equilibrium.problem.ternary_phase_diagram

Use ``Solid.from_fusion`` to declare a pure liquid reference and a valid
temperature interval. Pass the resulting solid and fluid model to
``triple_point`` with optional ``EquilibriumWorkLimits``. Both lines accept
a ``TriplePoint`` or a temperature and pressure pair in K and Pa.
``LineOptions.target`` selects a stopping temperature or pressure. The
default pressure search spans 1e-6 to 1e8 Pa before applying solid bounds.

Read ``states`` and the corresponding prefix of ``points`` together.
``SolidTransition`` reports fluid minus solid enthalpy (J/mol), entropy
(J/(mol K)), volume (m³/mol) and the Clapeyron slope (Pa/K). Inspect
``end`` for a continuation stop or a reference-loss bracket in K and
``work`` for total driver counts.

.. autoapifunction:: epcsaft.equilibrium.problem.triple_point

.. autoapifunction:: epcsaft.equilibrium.problem.melting_line

.. autoapifunction:: epcsaft.equilibrium.problem.sublimation_line

.. autoapiclass:: epcsaft._core.TriplePoint
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.PureSolidPath
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.SolidTransition
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.PhaseClosure
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.LocusPoint
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.LocusStability
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.ClosureStatus
   :members:
   :undoc-members:

.. autoapiclass:: epcsaft._core.ReferenceUnavailable
   :members:
   :undoc-members:

.. autoapifunction:: epcsaft.equilibrium.problem.critical_line

.. autoapifunction:: epcsaft.equilibrium.problem.three_phase_line

.. autoapifunction:: epcsaft.equilibrium.problem.azeotrope_line

.. autoapifunction:: epcsaft.equilibrium.problem.critical_endpoint

.. autoapifunction:: epcsaft.equilibrium.problem.global_phase_diagram

.. autoapiclass:: epcsaft._core.EventPolicy
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.EventStatus
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.Transition
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.SpecialPoint
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.EndpointSide
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.PhaseDiagramType
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.SegmentResult
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.PhaseDiagramResult
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.GlobalDiagramResult
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.CriticalEndpointResult
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.Connectivity
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.Classification
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.PathEvent
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.PathWork
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.PathRecord
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.ArcTangent
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.TurningPoint
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.ArcAttempt
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.MonitorEvidence
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.ContactBracket
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.DiagramBranch
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.DiagramPoint
   :members:
   :undoc-members:
   :show-inheritance:

.. autoapiclass:: epcsaft._core.DiagramSearch
   :members:
   :undoc-members:
   :show-inheritance:

Re-exported names
-----------------

* ``epcsaft.equilibrium.Amounts`` → :py:obj:`epcsaft.equilibrium.problem.Amounts`
* ``epcsaft.equilibrium.Continuation`` → :py:obj:`epcsaft._core.ContinuationOptions`
* ``epcsaft.equilibrium.Discover`` → :py:obj:`epcsaft.equilibrium.problem.Discover`
* ``epcsaft.equilibrium.Feed`` → :py:obj:`epcsaft.equilibrium.problem.Feed`
* ``epcsaft.equilibrium.Free`` → :py:obj:`epcsaft.equilibrium.problem.Free`
* ``epcsaft.equilibrium.MassFractions`` → :py:obj:`epcsaft.equilibrium.problem.MassFractions`
* ``epcsaft.equilibrium.Molalities`` → :py:obj:`epcsaft.equilibrium.problem.Molalities`
* ``epcsaft.equilibrium.MoleFractions`` → :py:obj:`epcsaft.equilibrium.problem.MoleFractions`
* ``epcsaft.equilibrium.NeutralReference`` → :py:obj:`epcsaft.equilibrium.problem.NeutralReference`
* ``epcsaft.equilibrium.Pinned`` → :py:obj:`epcsaft.equilibrium.problem.Pinned`
* ``epcsaft.equilibrium.Phase`` → :py:obj:`epcsaft.equilibrium.problem.Phase`
* ``epcsaft.equilibrium.PhaseSnapshot`` → :py:obj:`epcsaft.equilibrium.problem.PhaseSnapshot`
* ``epcsaft.equilibrium.Problem`` → :py:obj:`epcsaft.equilibrium.problem.Problem`
* ``epcsaft.equilibrium.Reaction`` → :py:obj:`epcsaft.equilibrium.problem.Reaction`
* ``epcsaft.equilibrium.Solid`` → :py:obj:`epcsaft.equilibrium.problem.Solid`
* ``epcsaft.equilibrium.bubble_point`` → :py:obj:`epcsaft.equilibrium.problem.bubble_point`
* ``epcsaft.equilibrium.compile_problem`` → :py:obj:`epcsaft.equilibrium.problem.compile_problem`
* ``epcsaft.equilibrium.continue_equilibrium`` → :py:obj:`epcsaft.equilibrium.problem.continue_equilibrium`
* ``epcsaft.equilibrium.dew_point`` → :py:obj:`epcsaft.equilibrium.problem.dew_point`
* ``epcsaft.equilibrium.phase_transfer_driving_force`` → :py:obj:`epcsaft.equilibrium.problem.phase_transfer_driving_force`
* ``epcsaft.equilibrium.reaction_affinity`` → :py:obj:`epcsaft.equilibrium.problem.reaction_affinity`
* ``epcsaft.equilibrium.problem_from_mapping`` → :py:obj:`epcsaft.equilibrium.problem.problem_from_mapping`
* ``epcsaft.equilibrium.solve_equilibrium`` → :py:obj:`epcsaft.equilibrium.problem.solve_equilibrium`
* ``epcsaft.equilibrium.solve_equilibrium_starts`` → :py:obj:`epcsaft.equilibrium.problem.solve_equilibrium_starts`
* ``epcsaft.equilibrium.solved_state_actions`` → :py:obj:`epcsaft._core.solved_state_actions`
* ``epcsaft.equilibrium.DrivingForce`` → :py:obj:`epcsaft._core.DrivingForce`
* ``epcsaft.equilibrium.DrivingForceStatus`` → :py:obj:`epcsaft._core.DrivingForceStatus`
* ``epcsaft.equilibrium.EquilibriumStart`` → :py:obj:`epcsaft._core.EquilibriumStart`
* ``epcsaft.equilibrium.EquilibriumWorkLimits`` → :py:obj:`epcsaft._core.EquilibriumWorkLimits`
* ``epcsaft.equilibrium.EquilibriumStartsResult`` → :py:obj:`epcsaft._core.EquilibriumStartsResult`
* ``epcsaft.equilibrium.inventory_bounds`` → :py:obj:`epcsaft._core.inventory_bounds`
* ``epcsaft.equilibrium.InventoryBound`` → :py:obj:`epcsaft._core.InventoryBound`
* ``epcsaft.equilibrium.EquilibriumResult`` → :py:obj:`epcsaft._core.EquilibriumResult`
* ``epcsaft.equilibrium.TopologyEvent`` → :py:obj:`epcsaft._core.TopologyEvent`
* ``epcsaft.equilibrium.ContinuationResult`` → :py:obj:`epcsaft._core.ContinuationResult`
* ``epcsaft.equilibrium.ContinuationStop`` → :py:obj:`epcsaft._core.ContinuationStop`
* ``epcsaft.equilibrium.CriticalDeclaration`` → :py:obj:`epcsaft._core.CriticalDeclaration`
* ``epcsaft.equilibrium.EnvelopeCondition`` → :py:obj:`epcsaft._core.EnvelopeCondition`
* ``epcsaft.equilibrium.EnvelopeCoordinate`` → :py:obj:`epcsaft._core.EnvelopeCoordinate`
* ``epcsaft.equilibrium.ReactionLogPolynomial`` → :py:obj:`epcsaft._core.ReactionLogPolynomial`
* ``epcsaft.equilibrium.ReactionReference`` → :py:obj:`epcsaft._core.ReactionReference`
* ``epcsaft.equilibrium.ReferenceSourceBasis`` → :py:obj:`epcsaft._core.ReferenceSourceBasis`
* ``epcsaft.equilibrium.SpeciesReference`` → :py:obj:`epcsaft._core.SpeciesReference`
* ``epcsaft.equilibrium.NeutralReferenceStatus`` → :py:obj:`epcsaft._core.NeutralReferenceStatus`
* ``epcsaft.equilibrium.SolvedStateActionBatch`` → :py:obj:`epcsaft._core.SolvedStateActionBatch`
* ``epcsaft.equilibrium.SolvedStateActionDiagnostics`` → :py:obj:`epcsaft._core.SolvedStateActionDiagnostics`
* ``epcsaft.equilibrium.SolvedStateActionDirection`` → :py:obj:`epcsaft._core.SolvedStateActionDirection`
* ``epcsaft.equilibrium.SolvedStateActionRequest`` → :py:obj:`epcsaft._core.SolvedStateActionRequest`
* ``epcsaft.equilibrium.SolvedStateActionResult`` → :py:obj:`epcsaft._core.SolvedStateActionResult`
* ``epcsaft.equilibrium.SolvedStateActionStatus`` → :py:obj:`epcsaft._core.SolvedStateActionStatus`
* ``epcsaft.equilibrium.SolvedStateObservable`` → :py:obj:`epcsaft._core.SolvedStateObservable`
* ``epcsaft.equilibrium.SolvedStateObservableKind`` → :py:obj:`epcsaft._core.SolvedStateObservableKind`
* ``epcsaft.equilibrium.EOS_STANDARD_STATE_ID`` → :py:obj:`epcsaft._core.EOS_STANDARD_STATE_ID`
* ``epcsaft.equilibrium.solved_state_first_actions`` → :py:obj:`epcsaft._core.solved_state_first_actions`
* ``epcsaft.equilibrium.derivative`` → :py:obj:`epcsaft.equilibrium.derivative`
* ``epcsaft.equilibrium.asl_record`` → :py:obj:`epcsaft.equilibrium.problem.asl_record`
* ``epcsaft.equilibrium.cooling_onset`` → :py:obj:`epcsaft._core.cooling_onset`
* ``epcsaft.equilibrium.stability_test`` → :py:obj:`epcsaft._core.stability_test`
* ``epcsaft.equilibrium.StabilityOptions`` → :py:obj:`epcsaft._core.StabilityOptions`
* ``epcsaft.equilibrium.PhaseSeed`` → :py:obj:`epcsaft._core.PhaseSeed`
* ``epcsaft.equilibrium.DiagramSeed`` → :py:obj:`epcsaft._core.DiagramSeed`
* ``epcsaft.equilibrium.CriticalSeed`` → :py:obj:`epcsaft._core.CriticalSeed`
* ``epcsaft.equilibrium.LineOptions`` → :py:obj:`epcsaft._core.LineOptions`
* ``epcsaft.equilibrium.PropertyQuantity`` → :py:obj:`epcsaft._core.PropertyQuantity`
* ``epcsaft.equilibrium.LineStatus`` → :py:obj:`epcsaft._core.LineStatus`
* ``epcsaft.equilibrium.Homogeneous`` → :py:obj:`epcsaft._core.Homogeneous`
* ``epcsaft.equilibrium.Saturation`` → :py:obj:`epcsaft._core.Saturation`
* ``epcsaft.equilibrium.Lever`` → :py:obj:`epcsaft._core.Lever`
* ``epcsaft.equilibrium.Quality`` → :py:obj:`epcsaft._core.Quality`
* ``epcsaft.equilibrium.CloudSeed`` → :py:obj:`epcsaft._core.CloudSeed`
* ``epcsaft.equilibrium.CloudOptions`` → :py:obj:`epcsaft._core.CloudOptions`
* ``epcsaft.equilibrium.PolymerPhase`` → :py:obj:`epcsaft._core.PolymerPhase`
* ``epcsaft.equilibrium.CloudPoint`` → :py:obj:`epcsaft._core.CloudPoint`
* ``epcsaft.equilibrium.LeanBound`` → :py:obj:`epcsaft._core.LeanBound`
* ``epcsaft.equilibrium.CloudArm`` → :py:obj:`epcsaft._core.CloudArm`
* ``epcsaft.equilibrium.CriticalPassage`` → :py:obj:`epcsaft._core.CriticalPassage`
* ``epcsaft.equilibrium.CloudCurve`` → :py:obj:`epcsaft._core.CloudCurve`

* ``epcsaft.equilibrium.PropertyDiagramOptions`` → :py:obj:`epcsaft._core.PropertyDiagramOptions`
* ``epcsaft.equilibrium.PropertyPhase`` → :py:obj:`epcsaft._core.PropertyPhase`
* ``epcsaft.equilibrium.PropertyPoint`` → :py:obj:`epcsaft._core.PropertyPoint`
* ``epcsaft.equilibrium.PropertyCurve`` → :py:obj:`epcsaft._core.PropertyCurve`
* ``epcsaft.equilibrium.PropertyDiagram`` → :py:obj:`epcsaft._core.PropertyDiagram`
* ``epcsaft.equilibrium.WorkLimit`` → :py:obj:`epcsaft._core.WorkLimit`
* ``epcsaft.equilibrium.DiagramOptions`` → :py:obj:`epcsaft._core.DiagramOptions`
* ``epcsaft.equilibrium.MonitorOptions`` → :py:obj:`epcsaft._core.MonitorOptions`
* ``epcsaft.equilibrium.AdjacentTemperature`` → :py:obj:`epcsaft._core.AdjacentTemperature`
* ``epcsaft.equilibrium.binary_phase_diagram`` → :py:obj:`epcsaft.equilibrium.problem.binary_phase_diagram`
* ``epcsaft.equilibrium.ternary_phase_diagram`` → :py:obj:`epcsaft.equilibrium.problem.ternary_phase_diagram`
* ``epcsaft.equilibrium.triple_point`` → :py:obj:`epcsaft.equilibrium.problem.triple_point`
* ``epcsaft.equilibrium.melting_line`` → :py:obj:`epcsaft.equilibrium.problem.melting_line`
* ``epcsaft.equilibrium.sublimation_line`` → :py:obj:`epcsaft.equilibrium.problem.sublimation_line`
* ``epcsaft.equilibrium.TriplePoint`` → :py:obj:`epcsaft._core.TriplePoint`
* ``epcsaft.equilibrium.PureSolidPath`` → :py:obj:`epcsaft._core.PureSolidPath`
* ``epcsaft.equilibrium.SolidTransition`` → :py:obj:`epcsaft._core.SolidTransition`
* ``epcsaft.equilibrium.PhaseClosure`` → :py:obj:`epcsaft._core.PhaseClosure`
* ``epcsaft.equilibrium.LocusPoint`` → :py:obj:`epcsaft._core.LocusPoint`
* ``epcsaft.equilibrium.LocusStability`` → :py:obj:`epcsaft._core.LocusStability`
* ``epcsaft.equilibrium.ClosureStatus`` → :py:obj:`epcsaft._core.ClosureStatus`
* ``epcsaft.equilibrium.ReferenceUnavailable`` → :py:obj:`epcsaft._core.ReferenceUnavailable`
* ``epcsaft.equilibrium.critical_line`` → :py:obj:`epcsaft.equilibrium.problem.critical_line`
* ``epcsaft.equilibrium.three_phase_line`` → :py:obj:`epcsaft.equilibrium.problem.three_phase_line`
* ``epcsaft.equilibrium.azeotrope_line`` → :py:obj:`epcsaft.equilibrium.problem.azeotrope_line`
* ``epcsaft.equilibrium.critical_endpoint`` → :py:obj:`epcsaft.equilibrium.problem.critical_endpoint`
* ``epcsaft.equilibrium.global_phase_diagram`` → :py:obj:`epcsaft.equilibrium.problem.global_phase_diagram`
* ``epcsaft.equilibrium.PhaseKind`` → :py:obj:`epcsaft._core.PhaseKind`
* ``epcsaft.equilibrium.EventPolicy`` → :py:obj:`epcsaft._core.EventPolicy`
* ``epcsaft.equilibrium.EventStatus`` → :py:obj:`epcsaft._core.EventStatus`
* ``epcsaft.equilibrium.Transition`` → :py:obj:`epcsaft._core.Transition`
* ``epcsaft.equilibrium.SpecialPoint`` → :py:obj:`epcsaft._core.SpecialPoint`
* ``epcsaft.equilibrium.EndpointSide`` → :py:obj:`epcsaft._core.EndpointSide`
* ``epcsaft.equilibrium.PhaseDiagramType`` → :py:obj:`epcsaft._core.PhaseDiagramType`
* ``epcsaft.equilibrium.SegmentResult`` → :py:obj:`epcsaft._core.SegmentResult`
* ``epcsaft.equilibrium.PhaseDiagramResult`` → :py:obj:`epcsaft._core.PhaseDiagramResult`
* ``epcsaft.equilibrium.GlobalDiagramResult`` → :py:obj:`epcsaft._core.GlobalDiagramResult`
* ``epcsaft.equilibrium.CriticalEndpointResult`` → :py:obj:`epcsaft._core.CriticalEndpointResult`
* ``epcsaft.equilibrium.Connectivity`` → :py:obj:`epcsaft._core.Connectivity`
* ``epcsaft.equilibrium.Classification`` → :py:obj:`epcsaft._core.Classification`
* ``epcsaft.equilibrium.PathEvent`` → :py:obj:`epcsaft._core.PathEvent`
* ``epcsaft.equilibrium.PathWork`` → :py:obj:`epcsaft._core.PathWork`
* ``epcsaft.equilibrium.PathRecord`` → :py:obj:`epcsaft._core.PathRecord`
* ``epcsaft.equilibrium.ArcTangent`` → :py:obj:`epcsaft._core.ArcTangent`
* ``epcsaft.equilibrium.TurningPoint`` → :py:obj:`epcsaft._core.TurningPoint`
* ``epcsaft.equilibrium.ArcAttempt`` → :py:obj:`epcsaft._core.ArcAttempt`
* ``epcsaft.equilibrium.MonitorEvidence`` → :py:obj:`epcsaft._core.MonitorEvidence`
* ``epcsaft.equilibrium.ContactBracket`` → :py:obj:`epcsaft._core.ContactBracket`
* ``epcsaft.equilibrium.DiagramBranch`` → :py:obj:`epcsaft._core.DiagramBranch`
* ``epcsaft.equilibrium.DiagramPoint`` → :py:obj:`epcsaft._core.DiagramPoint`
* ``epcsaft.equilibrium.DiagramSearch`` → :py:obj:`epcsaft._core.DiagramSearch`
