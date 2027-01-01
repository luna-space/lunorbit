# `lunorbit.transfer`

[Low-thrust transfers](../guide/transfers.md) in the guide shows these at work. For a transfer from a case file with its
report, see [luneor](https://github.com/luna-space/luneor), the tool made on this module.

<!-- api: lunorbit.transfer -->

## The averaged design

<!-- api: lunorbit.transfer: collocated_transfer TransferSetup TransferTarget PathConstraint CollocatedTransfer
TransferSensitivity edelbaum -->

## The averaged dynamics

<!-- api: lunorbit.transfer: AveragedModel AveragedDrag AveragedBodies averaged_rates averaged_elements averaged_state
averaged_start j2_rates low_precision_bodies -->

## The law and its flight

<!-- api: lunorbit.transfer: DesignLaw design_law law_states law_end fly_transfer FlownTransfer fly_samples FlownSamples
thrust_profile coasting_state CoastingState coasting_mean node_miss overshoot Overshoot mesh_cone -->

## Solved in the full dynamics

<!-- api: lunorbit.transfer: full_shooting FullShootingTransfer hybrid_transfer HybridTransfer HybridStep
collocated_phases PhasedSetup PhaseSetup PhasedTransfer -->

## The attitude

<!-- api: lunorbit.transfer: attitude_transfer AttitudeLimits AttitudeTransfer joint_transfer JointTransfer
attitudes_along attitude_over_revolution AttitudeRevolution -->

## Axes

<!-- api: lunorbit.transfer: equator_axes moon_equator_axes -->
