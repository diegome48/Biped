# Biped
An Optimal Control (OC) setup based on CasADi. It can control an arbitrary system of rigid bodies connected by joints. It allows for user-defined cost functions and controls.

## System specification
The system of rigid bodies must be specified in `body.json`. The system is specified in terms of **segments**, **joints** and **nodes**. Segments specify the properties of the rigid bodies, such as mass or inertia. Nodes are points moving rigdly with respect to one of the segments. Joints restrict the relative movement between segments.

At its base level, `body.json` must contain the following entries
 - `"segments"`: Segments (rigid bodies) of the system.
 - `"joints"`: Joints connecting the segments of the system.
 - `"grf_nodes"`: Nodes that are meant to interact with the ground, specified individually.
 - `"grf_arrays"`: Nodes that are meant to interact with the ground, specified in rectangular arrays. 
 - `"periodic_nodes"`: Nodes that are required to be in the same state at the beginning and end of the simulation, if this applies.
 - `"residuals"`: Nodes at which residual forces are applied. If residuals are allowed in the OC problem, a 6 degree of freedom generalized force is applied at the node.

Each of these entries are contain key-value pairs containing name and definitions, respectively, for all the elements of the associated key in the system. For example, the value assigned to the key "segments" is a series of segment names (as keys) and segment definitions (as values).

The format for the different objects of the system (segments, joints, nodes) can be found in the following subsections. Aditionally, it will often be mentioned that an element is an "N-vector", meaning that the element is a json array containing N numerical elements.

### Segments
Each segment must be specified implemneting the following structure:
```
<segment_name>: {
    "mass": <mass>,
    "Jii": <inertia_vector>,
    "x0": {
        "r": <initial_translational_coordinates>,
        "p": <initial_quaternions>,
        "rdot": <initial_translational_velocities>,
        "w": <initial_rotational_velocities>
    },
    "nodes": {
        <node_name_1>: <node_position_1>,
        <node_name_2>: <node_position_2>,
        ...
        <node_name_N>: <node_position_N>,
    }
}
```
where the elements between less/more than (<>) must be provided by the user, and expect the following data:
 - `<segment_name>` (string): name of the segment, must be unique.
 - `<mass>` (numeric): mass of the segment
 - `<inertia_vector>` (3-vector): Vector containing the diagonal elements of the rotational inertia matrix for this segment. The inertia matrix should be specified along its principal axes (so the diagonal elements are the only nonzero)
 - `<initial_translational_coordinates>` (3-vector): The translational (cartesian) coordinates of the segment at time 0.
 - `<initial_quaternions>` (4-vector): The quaternions defining the orientation of the segment at time 0.
 - `<initial_translational_derivatives>` (3-vector): The time-derivative of the translational coordinates of the segment at time 0.
 - `<initial_rotational_velocities>` (3-vector): Rotation velocity vector of the segment at time 0.
 - `<node_name_X>` (string): The name of the node. There cannot be repeated node names in a segment, but two nodes can have the same name if they are located in different segments (see the subsection about node input).
 - `<node_position_X>` (3-vector): The relative position of the node with respect to the segment's center of mass, expressed in the local coordinates of the segment (see subsection about node input).


The information related to the initial state `x0` is used directly for problems that require it -- mainly Forward Dynamics -- and used to form an initial guess otherwise.

As an example, a segment describing a thigh could be:
```
"thigh": {
    "mass": 7.4,
    "Jii": [ 0.1, 0.02, 0.1 ],
    "x0": {
        "r": [ 0.0, 0.73245, 0.16712 ],
        "p": [ 1.0, 0.0, 0.0, 0.0 ],
        "rdot": [ 0.0, 0.0, 0.0 ],
        "w": [ 0.0, 0.0, 0.0 ]
    },
    "nodes": {
        "knee": [ 0, -0.2, 0 ],
        "hip": [ 0, 0.2, 0 ],
    }
}
```
This _thigh_ would weight 7.4 kg, have a inertia matrix with rows [0.1, 0, 0], [0, 0.02, 0] and [0, 0, 0.01] ($kg\cdot m^2$, expressed in principal axes) and a node at the knee and hip, placed 20cm vertically upwards and vertically downwards, respectively (vertically with respect to the local coordinates of the thigh).

### Joints
Joints constrain the degrees of freedom of the system by forbidding specific relative motions between a parent and a child segments. The internal joint formulation varies slightly depending on which segment is parent and which child. However, since this software builds the dynamic equations using Newton-Euler formulation, the distinction is not as important as if they were being built in a Lagrangian formulation, where chain directionality has great importance. 

Currently, only spherical, universal and revolute joints are implemented. Any of these joints force two points from different segments to occupy the same space. This is specified by defining nodes in the joined segments.

Spherical joints do not constrain relative rotations, so no extra information is needed to specify them.

Revolute joints need to specify the (single) axis of rotation of the joint, which rotates rigidly with the parent segment. This is done by providing a 3-vector representing the rotation axis in the local coordinates of the parent segment.

Universal joints allow rotations with respect to two axis. They are specified providing two vectors, one in each of the involved segments. The joint behavior is imposed by forcing these two vectors to be perpendicular at all points. The rotational dynamics of the universal joint are enforced by ensuring that these two vectors are always perpendicular.

The format of a joint definition is the following:
```
<joint_name>: {
    "j_type": <joint_type>,
    "seg_i": <parent_segment>,
    "seg_j": <child_segment>,
    "vecs": {
        "ni": <ni>,
        "nj": <nj>
    }
}
```
where the elements in the diamond brackets (<>) must be provided by the user, and expect the following data:
 - `joint_name` (string): The name of the joint, must be unique. This also needs to be the name of the pair of nodes that the joint connects, which must be defined in the parent and child segments (see example below).
 - `joint_type` (string): The type of the joint, must be either "spherical", "revolute" or "universal". Other values will produce errors when reading the json file.
 - `parent_segment` (string): The name of the parent segment, as defined in the semgents section.
 - `child_segment` (string): The name of the child segment, as defined in the semgents section.
 - `ni` (3-vec): If defining a revolute joint, the rotation axis of the joint expressed in the local coordinates of the parent segment. If defining a universal joint, a vector moving rigidly with the parent segment, such that `ni` and `nj` are perpendicular. If defining a spherical joint, this is ignored.
 - `nj` (3-vec): If defining a universal joint, a vector moving rigidly with the child segment, such that `ni` and `nj` are perpendicular. If defining a spherical or revolute joint, this is ignored.

The following example could be used to represent an ankle, a universal joint between the shank and the foot.

```
"ankle": {
    "j_type": "universal",
    "seg_i": "foot",
    "seg_j": "shank",
    "vecs": {
        "ni": [ 0, 0, 1 ],
        "nj": [ 1, 0, 0 ]
    }
}
```

Note that this joint specification assumes the existance of the segments "foot" and "shank", each of them contaning a node called "ankle":
```
"segments": {
    ...
    "foot": {
        ...
        "nodes": {
            ...
            "ankle": ...,
            ...
        }
    },
    "shank": {
        ...
        "nodes": {
            ...
            "ankle": ...,
            ...
        }
    },
    ...
}
```

### Nodes
Nodes are defined inside the segment they are attached to. A node can be defined individaully by creating an entry in the `"nodes"` dictionary, located inside every segment entry. A single node entry is composed by a string `<node_name>` -- representing the name of the node -- and a 3-vector `<node_position>` -- representing the position of the node in the segment. A node representing the center of mass of the segment (at position [0, 0, 0]) is added automatically by the program.

The name of the node `<node_name>` must be unique inside each segment: other segments are allowed to contain nodes with the same `<node_name>`, but two entries with the same name inside the same segment will cause an error. The `<node_name>` "com" is not allowed, since it is the name of the node representing the center of mass of the segment, added by default by the program.

The position of the node with respect to the segment, `<node_position>`, represent the displacement from the node to the segment's center of mass and must be expressed in the local coordinates of the segment. There aren't any uniqueness requirements on `<node_position>`, but it is unlikely that you will need two different nodes placed on the same spot of the same segment. Note that segments represent rigid bodies in this software. Therefore, the location of a node with respect to its segment, when expressed in local coordinates (i.e., `<node_position>`) is constant at all times.

Nodes meant to perceive ground reaction forces are often specified in sets forming rectangular arrays. Such nodes can be specified simultaneously as a node array in the `"node_arrays"` section of the json file. See the subsection for the definition syntax.

#### Nodes specifying joints
To specify a joint, one has to provide the center of rotation in both of the segments involved. These locations are specified as regular nodes inside the segments. However, both nodes must have the same name, and this name must be the name of the joint.

An example is provided at the end of the joint subsection. There, a joint called `"ankle"` is defined, constraining the segments `"foot"` and "shank". In order for the input to be correct, an `"ankle"` node must be defined in the `"nodes"` of both `"foot"` and `"ankle"`.

#### Node arrays outside of segments
Arrays of nodes are required as input outside of a segment or a joint -- `"grf_nodes"`, `"periodic_nodes"`, `"residuals"` -- which identify nodes as being susceptible of being affected by specific forces or constraints. These nodes need to be previously defined within their respective segments; these lists are comoposed of references to those nodes. Each element of the array of nodes is a two-element array: the first element containing the name of the segment and the second containing the name of the node inside that segment:
```
<node_list>: [
    ...
    [<segment_name>, <node_name>]
    ...
]
```
where `<node_list>` could represent either `"grf_nodes"`, `"periodic_nodes"` or `"residuals"`, and any number of unique segment-node combinations is allowed. Note that, for every entry, this expects a segment named `<segment_name>` to contain an associated node named `<node_name>` -- with the exception of the node name `"com"`, which is added by default to every existing segment (the segment still has to exist). An example of a list of ground-reaction-force nodes could be the following:

```
"grf_nodes": [
    ["foot", "heel"],
    ["foot", "toes"]
]
```
which would mean that the nodes `"heel"` and `"toes"`, defined in the segment `"foot"`, would be influenced by the ground forces.

#### GRF nodes (`"grf_nodes"`)
Nodes defining the GRF interaction points -- specified in the `"grf_nodes"` list -- need special nomenclature when tracking real life GRF data. Experimental GRF data typically comes from two or more force plates, allowing us to distinguish between forces applied to the right and left foot. The names of the GRF nodes must reflect this in their names: if the node belongs to the left side, the node name must begin with "l", and if it belongs to the right side it must begin with "r". If a node in `"grf_nodes"` does not follow this notation, an error will be thrown.

#### Array of GRF nodes (`"grf_arrays"`)
A rectangular array of GRF nodes can be specified in a single entry, instead of defining a node entry for every element of the array. Nodes in the array are distributed forming a rectangular grid specified by the user. All nodes defined in this manner are attached solidly to a segment. The `"grf_arrays"` field is specified at the root of the json and its syntax is the following:
```
"grf_arrays": [
    <segment_name>: {
      "o": <o>,
      "x": <x>,
      "y": <y>,
      "nx": <nx>,
      "ny": <ny>
    },
    ...
]
```
where `<segment_name>` is the name of the segment containing the array, `<o>` is the _origin_ of the rectangle (its inferior-left corner), `<x>` and `<y>` are 3D vectors representing the width and height axes of the rectangle, respectively. `<x>` can be seen as the vector that connects the inferior-left corner with the inferior-right corner, and `<y>` as connecting the inferior-left corner with the superior-left corner. The number of grid edges along `<x>` and `<y>` is given by `<nx>` and `<ny>` respectively. All vectors are given in local coordinates of the segment indicated by `<segment_name>`.

The total number of nodes created is the product of `<nx>` and `<ny>`. The names associated with them are `"grfarray<n>-<N>"`, with `<n>` being an index unique to the specific node, n = 0, 1, ..., N-1, with N=nx*ny.

For a rectangular grid, `<x>` and `<y>` should be perpendicular. However, this is not checked at any point, meaning that it is posible to define a parallelogram grid with parallelogram cells.

The following is an example of an array definition:

```
"grf_arrays": [
    "rfoot": {
      "o": [ -0.1, 0, -0.05 ],
      "x": [ 0.2, 0, 0 ],
      "y": [ 0, 0, 0.1 ],
      "nx": 2,
      "ny": 3
    }
]
```
In this definition, a single array is specified, all its nodes attached to the segment named "rfoot". The array lays in the plane perpendicular to `[0, 1, 0]` (in local coordinates of "rfoot"). Its width (aligned with the `[1, 0, 0]` vector) is of 0.2 and its height (aligned wiht the `[0, 0, 1]` vector) is of 0.1. Its origin `<o>` is offset by half the width and half the height, so the center of the rectangle lays at the center of mass of "rfoot", `[0, 0, 0]`.