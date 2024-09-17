# Biped
An Optimal Control (OC) setup based on CasADi. It can control an arbitrary system of rigid bodies connected by joints. It allows for user-defined cost functions and controls.

## System specification
The system of rigid bodies must be specified in `body.json`. The system is specified in terms of **segments**, **joints** and **nodes**. Segments specify the properties of the rigid bodies, such as mass or inertia. Nodes are points moving rigdly with respect to one of the segments. Joints restrict the relative movement between segments.

At its base level, `body.json` must contain the following entries
 - "segments": Segments (rigid bodies) of the system.
 - "joints": Joints connecting the segments of the system.
 - "grf_nodes": Nodes that are allowed to interact with the ground
 - "periodic_nodes": Nodes that are required to be in the same state at the beginning and end of the simulation, if this applies.
 - "residuals": Nodes at which residual forces are applied. If residuals are allowed in the OC problem, a 6 degree of freedom generalized force is applied at the node.
 - "split_grf": Boolean. If true, the ground reaction forces are split between left and right sides of the body; otherwise all ground reaction forces are summed into a single vector. TODO describe how they are split left from right

The values of the base-level entries are a lists containing definitions for all the elements of the associated key in the system. This means that the key "segments" has an associated value of a list of segment definitions.

The format for the different elements of the system can be found in the following subsections. We will often mention that an element is an "N-vector", by which we mean that the element is a json list containing N numerical elements.

### Segments
Each segment must be specified implemneting the following structure:
`segment_name`: {
    "mass": `mass`,
    "Jii": `inertia_vector`,
    "x0": {
        "r": `initial_translational_coordinates`,
        "p": `initial_quaternions`,
        "rdot": `initial_translational_velocities`,
        "w": `initial_rotational_velocities`
    },
    "nodes": {
        `node_name_1`: `node_position_1`,
        `node_name_2`: `node_position_2`,
        ...
        `node_name_N`: `node_position_N`
    }
}


As an example, a segment describing a thigh could be:
"rthigh": {
    "mass": 7.3944,
    "Jii": [ 1.224355e-01, 1.837601e-02, 1.224355e-01 ],
    "x0": {
        "r": [ 0.0, 0.73245, 0.16712 ],
        "p": [ 1.0, 0.0, 0.0, 0.0 ],
        "rdot": [ 0.0, 0.0, 0.0 ],
        "w": [ 0.0, 0.0, 0.0 ]
    },
    "nodes": {
        "rknee": [ 0, -0.21435, 0 ],
        "rhip": [ 0, 0.21435, 0 ],
        "inferior": [ 0, -0.15, 0 ],
        "superior": [ 0, 0.15, 0 ]
    }
}


### Joints
TODO
### Nodes and node lists
TODO