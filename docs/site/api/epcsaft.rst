epcsaft
========

.. autoapimodule:: epcsaft

.. autoapifunction:: epcsaft.provenance

.. autoapifunction:: epcsaft.trace

The :doc:`CAPE-OPEN Thermo 1.1 interfaces <capeopen>` are available in
``epcsaft.capeopen``.

Re-exported names
-----------------

* ``epcsaft.ActiveParameter`` → :py:obj:`epcsaft._core.ActiveParameter`
* ``epcsaft.DenseDensityActions`` → :py:obj:`epcsaft._core.DenseDensityActions`
* ``epcsaft.DensePressureActions`` → :py:obj:`epcsaft._core.DensePressureActions`
* ``epcsaft.ThermodynamicFactor`` → :py:obj:`epcsaft._state_inputs.ThermodynamicFactor`
* ``epcsaft.DensityActionDirection`` → :py:obj:`epcsaft._core.DensityActionDirection`
* ``epcsaft.DensityBranch`` → :py:obj:`epcsaft._core.DensityBranch`
* ``epcsaft.DensityDiagnostics`` → :py:obj:`epcsaft._core.DensityDiagnostics`
* ``epcsaft.DerivativeOrder`` → :py:obj:`epcsaft._core.DerivativeOrder`
* ``epcsaft.EosError`` → :py:obj:`epcsaft._core.EosError`
* ``epcsaft.DensityStructureError`` → :py:obj:`epcsaft._core.DensityStructureError`
* ``epcsaft.DomainWarning`` → :py:obj:`epcsaft.parameters.DomainWarning`
* ``epcsaft.GAS_CONSTANT_J_PER_MOL_K`` → :py:obj:`epcsaft._core.GAS_CONSTANT_J_PER_MOL_K`
* ``epcsaft.IdealCorrelation`` → :py:obj:`epcsaft._core.IdealCorrelation`
* ``epcsaft.IdealDIPPR107`` → :py:obj:`epcsaft._core.IdealDIPPR107`
* ``epcsaft.IdealInterval`` → :py:obj:`epcsaft._core.IdealInterval`
* ``epcsaft.IdealNASA7`` → :py:obj:`epcsaft._core.IdealNASA7`
* ``epcsaft.IdealNASA9`` → :py:obj:`epcsaft._core.IdealNASA9`
* ``epcsaft.IdealPolynomial`` → :py:obj:`epcsaft._core.IdealPolynomial`
* ``epcsaft.IdealShomate`` → :py:obj:`epcsaft._core.IdealShomate`
* ``epcsaft.Mixture`` → :py:obj:`epcsaft.eos.Mixture`
* ``epcsaft.OutsideDomain`` → :py:obj:`epcsaft._core.OutsideDomain`
* ``epcsaft.ParameterActionDirection`` → :py:obj:`epcsaft._core.ParameterActionDirection`
* ``epcsaft.ParameterFamily`` → :py:obj:`epcsaft._core.ParameterFamily`
* ``epcsaft.PressureActionDirection`` → :py:obj:`epcsaft._core.PressureActionDirection`
* ``epcsaft.PropertyActionBatch`` → :py:obj:`epcsaft._core.PropertyActionBatch`
* ``epcsaft.PropertyActionDiagnostics`` → :py:obj:`epcsaft._core.PropertyActionDiagnostics`
* ``epcsaft.PropertyActionResult`` → :py:obj:`epcsaft._core.PropertyActionResult`
* ``epcsaft.PropertyActionStatus`` → :py:obj:`epcsaft._core.PropertyActionStatus`
* ``epcsaft.PropertyObservable`` → :py:obj:`epcsaft._core.PropertyObservable`
* ``epcsaft.Pure`` → :py:obj:`epcsaft.eos.Pure`
* ``epcsaft.State`` → :py:obj:`epcsaft._core.State`
* ``epcsaft.StateBatch`` → :py:obj:`epcsaft._core.StateBatch`
* ``epcsaft.StatePoint`` → :py:obj:`epcsaft.state_point.StatePoint`
* ``epcsaft.StatePointError`` → :py:obj:`epcsaft.state_point.StatePointError`
* ``epcsaft.StateStatus`` → :py:obj:`epcsaft._core.StateStatus`
* ``epcsaft.LogFugacityTerms`` → :py:obj:`epcsaft._core.LogFugacityTerms`
* ``epcsaft.VirialCoefficientActions`` → :py:obj:`epcsaft._core.VirialCoefficientActions`
* ``epcsaft.VirialCoefficients`` → :py:obj:`epcsaft._core.VirialCoefficients`
* ``epcsaft.ThermochemistryPacket`` → :py:obj:`epcsaft.eos.ThermochemistryPacket`
* ``epcsaft.ThermochemistryRecord`` → :py:obj:`epcsaft._core.ThermochemistryRecord`
* ``epcsaft.ThermochemistryStatus`` → :py:obj:`epcsaft._core.ThermochemistryStatus`
* ``epcsaft.ReactionThermochemistry`` → :py:obj:`epcsaft._core.ReactionThermochemistry`
* ``epcsaft.reaction_thermochemistry_density`` → :py:obj:`epcsaft._core.reaction_thermochemistry_density`
* ``epcsaft.ParameterError`` → :py:obj:`epcsaft._core.ParameterError`
* ``epcsaft.Parameters`` → :py:obj:`epcsaft.parameters.Parameters`
* ``epcsaft.Activity`` → :py:obj:`epcsaft._core.ElectrolyteActivity`
* ``epcsaft.Reference`` → :py:obj:`epcsaft.reference.Reference`
* ``epcsaft.OsmoticPressureStatus`` → :py:obj:`epcsaft._core.OsmoticPressureStatus`
* ``epcsaft.SechenovStatus`` → :py:obj:`epcsaft._core.SechenovStatus`
* ``epcsaft.SolventActivity`` → :py:obj:`epcsaft._core.SolventActivity`
* ``epcsaft.Stop`` → :py:obj:`epcsaft._core.Stop`
* ``epcsaft.WorkLimit`` → :py:obj:`epcsaft._core.WorkLimit`
* ``epcsaft.Convergence`` → :py:obj:`epcsaft._core.Convergence`
* ``epcsaft.ConvergenceError`` → :py:obj:`epcsaft._core.ConvergenceError`
* ``epcsaft.tolerances`` → :py:obj:`epcsaft._core.tolerances`
* ``epcsaft.DeclarationError`` → :py:obj:`epcsaft._core.DeclarationError`
* ``epcsaft.find_packets`` → :py:obj:`epcsaft.packet_lookup.find_packets`

Packet discovery
----------------

.. autoapifunction:: epcsaft.packet_lookup.find_packets

.. autoapifunction:: epcsaft.installed_packet_root

.. autoapiclass:: epcsaft.packet_lookup.PacketMatches
   :members:

.. autoapiclass:: epcsaft.packet_lookup.PacketMatch
   :members:
