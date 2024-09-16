# Biped
An Optimal Control (OC) setup based on CasADi. It can control an arbitrary system of rigid bodies connected by joints. It allows for user-defined cost functions and controls.

## System specification
The system of rigid bodies must be specified in `body.json`. The system is specified in terms of **segments**, **joints** and **nodes**. Segments specify the properties of the rigid bodies, such as mass or inertia. Nodes are points moving rigdly with respect to one of the segments. Joints restrict the relative movement between segments. See below for the formatting of these abstractions.

At its base level, `body.json` must contain the following entries
 - "segments": Segments (rigid bodies) of the system.
 - "joints": Joints connecting the segments of the system.
 - "grf_nodes": Nodes that are allowed to interact with the ground
 - "periodic_nodes": Nodes that are required to be in the same state at the beginning and end of the simulation, if this applies.
 - "residuals": Nodes at which residual forces are applied. If residuals are allowed in the OC problem, a 6 degree of freedom generalized force is applied at the node.
 - "split_grf": Boolean. If true, the ground reaction forces are split between left and right sides of the body; otherwise all ground reaction forces are summed into a single vector. TODO describe how they are split left from right

### Segments
TODO
### Joints
TODO
### Nodes and node lists
TODO