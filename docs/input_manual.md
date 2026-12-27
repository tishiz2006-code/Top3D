# Top3D input manual

Version: Top3D-ML03 v10-P

## Contents

1. Files and command line
2. Format of an input file
3. `[Title]`, `[Mesh]`, `[Restart]`
4. Blocks of processes
   - 4.1 `[Substrate]`
   - 4.2 `[Depo]`
   - 4.3 `[Epi]`
   - 4.4 `[Etch]`
   - 4.5 `[CMP]`
   - 4.6 `[Coat]`
   - 4.7 `[Expose]`
   - 4.8 `[Develop]`
   - 4.9 `[Remove]`
   - 4.10 `[Pattern]`
   - 4.11 `[Anneal]`, `[Implant]`
5. `[output]`
6. Keywords common to several blocks
   - 6.1 `qeps`
   - 6.2 `MP-method`
   - 6.3 `dt`
   - 6.4 `fluct`
   - 6.5 `field-interval`
7. Mask file
8. Material table
9. Tolerance file
10. Output files
11. Errors

---

## 1. Files and command line

    Top3D <input file> <material table> <output directory> <mask directory> <tolerance file>

| Argument | Contents |
|----------|----------|
| input file | the blocks described in this manual |
| material table | names and classes of the materials (Section 8) |
| output directory | all output files are written here; a restart reads the saved state from here |
| mask directory | the mask files and the files of `fluct` named in the input file are read from here |
| tolerance file | `EPS-Parameters.txt` (Section 9); if the file is not found, the default values are used |

`bash tools/run.sh <input file> [output directory]` calls the program with the
folder of the input file as the mask directory and with the two files of
`config/`.

## 2. Format of an input file

### 2.1 Blocks, keywords and comments

An input file is a sequence of blocks.  A block starts with a line that
holds its name in square brackets, and the lines that follow, up to the
next block, give one keyword and its values each.

    [Depo]
    * gate spacer
      material  SiN
      rate      1.0
      time      10.0

- The text after `*` on a line is a comment.
- Blank lines are ignored.  Keywords and values are separated by blanks or
  tabs; the indentation has no meaning.
- Block names and keywords are case-sensitive, except `MP-method`.
- An unknown block name and an unknown keyword are errors.
- A keyword cannot be written twice in a block, except `fluct`.

### 2.2 Units

Lengths (coordinates of the mesh, thicknesses, heights, coordinates of the
masks) are in one unit of length, which is nm in the input files of the
paper.  A rate is a length per unit time and a time is in the same unit of
time; only the product of a rate and a time has a meaning.  With the rate
1.0, the time is the thickness that is deposited or etched.

### 2.3 Layers

Every process that makes a film makes a new layer and gives it the next
layer number (LN): the substrate is LN = 1, and `[Depo]`, `[Epi]`,
`[Coat]` and `[Pattern]` add LN = 2, 3, ... in the order of the blocks.
The number of a removed layer is not used again.  A layer has one
material; several layers can have the same material.

A block names a film to be made by its material (`material`), and a film
to be etched or removed by its layer number (`layers`, `layer`) or by its
material (`materials`, `material`).

### 2.4 Order of the blocks

`[Title]` and `[Mesh]` are written once.  `[Substrate]` is written once
and is the first process.  The other process blocks and `[output]` are
computed in the order in which they are written.  An input file that
starts from a saved state has `[Restart]` in place of `[Mesh]` and
`[Substrate]` (Section 3.3).

### 2.5 Region and boundaries

The region is the box given by `[Mesh]`.  The four side faces of the
region are mirror boundaries.  The material is stacked in the +z
direction; the top of the region must be higher than the highest surface
that appears in the computation.

## 3. `[Title]`, `[Mesh]`, `[Restart]`

### 3.1 `[Title]`

The first line of the block that is not a comment is the title.  It is
written to the listing file.

### 3.2 `[Mesh]`

The node coordinates of the three axes.  A line with `X`, `Y` or `Z`
alone starts the axis; the values that follow, on one or more lines, give
the first coordinate and then one or more intervals.

    [Mesh]
    X
      0.0
      50 25.0          * 50 equal parts from 0.0 to 25.0
    Y
      0.0
      40 20.0
    Z
      0.0
      40 20.0          * 40 equal parts up to 20.0
      30 50.0          * and 30 equal parts from 20.0 to 50.0

| Form of an interval | Meaning |
|---------------------|---------|
| `N t1` | divides the interval up to `t1` into `N` equal parts (`N` a positive integer) |
| `w N t1` | divides the interval up to `t1` into `|N|` parts with graded spacing; the spacing at the end is `|w|`.  `w > 0`: at the start of the interval; `w < 0`: at its end; `N < 0`: at both ends, coarser in the middle |

The coordinates must increase.  Each of the three axes must be given.

### 3.3 `[Restart]`

    [Restart]
    file trGAA-A0

Reads a state saved by `[output]` with `export` and continues from it.
The value of `file` is the name of the preceding input file without
`.txt`; the program reads `<name>_step<N>.exp` (with its two companion
files `.exp.td6rec` and `.exp.td6nbf`) from the output directory, where N
is the largest step number found.  A full file name can also be given.

After `[Restart]` only `[Title]`, process blocks other than
`[Substrate]`, and `[output]` are allowed; `[Mesh]` is not written (the
mesh is read from the saved state).  The layer numbers and the step
numbers continue from the saved state.

## 4. Blocks of processes

In the tables, "req." marks a keyword that must be written.

### 4.1 `[Substrate]`

Makes the first layer (LN = 1) from the bottom of the region up to the
given thickness.

| Keyword | | Value | Meaning |
|---------|---|-------|---------|
| `thickness` | req. | real > 0 | thickness of the substrate |
| `material` | req. | material name | material of the substrate |

### 4.2 `[Depo]`

Deposits a film on the whole exposed surface.  The film grows in the
direction of the normal of the surface with the given rate (isotropic
growth); a new layer is made.

| Keyword | | Value | Meaning |
|---------|---|-------|---------|
| `material` | req. | material name | material of the new layer |
| `rate` | req. | real > 0 | growth rate |
| `time` | req. | real > 0 | process time; the thickness is `rate` x `time` |
| `same` | | (no value) | the film is added to the layer of the preceding `[Depo]` or `[Epi]`, and no new layer is made (Section 4.2.1) |
| `ztop` | | real | upper limit: no material is made above this height |
| `qeps` | | real > 0 | Section 6.1 |
| `MP-method` | | (no value) | Section 6.2 |
| `dt` | | real | Section 6.3 |
| `mask` | | file name | deposition with a mask file (Section 4.2.3) |
| `growth` | | three reals >= 0 | ratio of the growth rate in the x, y and z directions (Section 4.2.2).  Default `1 1 1` |
| `shape` | | `ellipsoid` or `octahedron` | shape grown from a point when `growth` is given (Section 4.2.2).  Default `ellipsoid` |
| `fluct` | | `file NAME rrms V` | Section 6.4 |
| `field-interval` | | real > 0 | Section 6.5 |

A deposition with `ztop` is computed by the MP method.

#### 4.2.1 `same`

    [Depo]
      material  SiO2
      rate      1.0
      time      15.0
    [Depo]
      same
      time      1.0

With `same`, the conditions of the preceding `[Depo]` or `[Epi]` are taken
over and only the keywords that are written replace them.  The film is
added to the layer of the preceding block.  Only `[output]` may stand
between the two blocks, and `material` cannot be written together with
`same`.  `same` cannot be used in the first block after `[Restart]`.

#### 4.2.2 `growth` and `shape`

`growth gx gy gz` gives a growth whose rate depends on the direction: the
shape grown from a point in the time t has its tips on the axes at
`rate` x t x (gx, gy, gz).  With `shape ellipsoid` the tips are joined by
an ellipsoid, and with `shape octahedron` by planes.  A growth in which
slow crystal faces cut off fast ones is not represented.

#### 4.2.3 Deposition with a mask file

With `mask`, no field is computed: the new layer fills the box of the
thickness `rate` x `time` above the surface, inside the polygons of the
mask file.

### 4.3 `[Epi]`

Selective growth.  The keywords are those of `[Depo]`, and `seed` must be
written.

| Keyword | | Value | Meaning |
|---------|---|-------|---------|
| `seed` | req. | material names (up to 8) | the film grows only from the exposed surfaces of these materials |

    [Epi]
      material  SiP
      seed      Si Si_sub
      rate      1.0
      time      20.0

The program finds the interfaces between a seed material and vacant, and
starts the new layer there.  Nothing grows from the surfaces of the other
materials, but the growing film may cover them.

### 4.4 `[Etch]`

Removes material from the layers named in the block.  The surface moves
with the rate given for each layer; a layer that is not named is not
etched and acts as a mask or as a stop layer.

| Keyword | | Value | Meaning |
|---------|---|-------|---------|
| `layers` | one of the two | `LN[%rate] ...` | the layers to be etched, by layer number; a rate can be given for each layer after `%` (default 1.0) |
| `materials` | one of the two | `name[%rate] ...` | the layers to be etched, by material name: every layer of a named material that exists at that time; a rate can be given after `%` (default 1.0) |
| `time` | req. | real > 0 | process time |
| `eta` | | real, 0 to 1 | 0: isotropic etching; 1: directional etching; between 0 and 1: mixed etching.  Default 0 |
| `qeps` | | real > 0 | Section 6.1 |
| `MP-method` | | (no value) | Section 6.2 |
| `dt` | | real | Section 6.3 |
| `mask` | | file name | etching with a mask file (Section 4.4.3) |
| `fluct` | | `LN file NAME rrms V` | Section 6.4 |
| `field-interval` | | real > 0 | Section 6.5 |
| `chk-time` | | integer >= 0 | directional etching: interval, in steps, at which the points that wait under a layer that is not etched are examined again.  Default 10 |

`layers` and `materials` cannot be written in the same block.

#### 4.4.1 Rates and selectivity

The rate of a layer is the value after `%`.

    [Etch]
      layers 2%1.0 4%1.0 6%1.0 8%1.0 1%0.05 3%0.05 5%0.05 7%0.05
      time   6.0
      eta    0

Here the layers 2, 4, 6 and 8 (SiGe) are etched with the rate 1.0 and the
layers 1, 3, 5 and 7 (Si) with the rate 0.05: the selectivity is 20.

    [Etch]
      materials SiN
      time   13.0
      eta    1

Here all layers of SiN are etched from above; a resist on SiN is not named
and is the mask.

#### 4.4.2 Isotropic, directional and mixed etching

`eta` is the fraction of the directional component of the rate.

- `eta 0`: isotropic etching.  The surface moves in the direction of its
  normal with the rate of the layer.
- `eta 1`: directional etching.  The surface moves downward (-z) with the
  rate of the layer; a part of the surface that is covered from above by a
  layer that is not etched does not move.
- `0 < eta < 1`: mixed etching, with a directional component (fraction
  eta) and an isotropic component (fraction 1 - eta).

The direction of the directional component is -z and cannot be changed.

#### 4.4.3 Etching with a mask file

    [Etch]
      layers 3
      time   5.0
      mask   mask_a.txt

With `mask`, no field is computed: the layers named in `layers` are
removed in the box below the polygons of the mask file, down to the depth
reached in `time` with the rates of the layers.

### 4.5 `[CMP]`

Planarization: removes everything above a height, in the whole region
and for all layers.

| Keyword | | Value | Meaning |
|---------|---|-------|---------|
| `ztop` | one of the two | real | everything above this height is removed |
| `thickness` | one of the two | real > 0 | the height is the highest point of the surface minus this value |

If both are written, `ztop` is used.

### 4.6 `[Coat]`

Coats the surface with a new layer whose top is flat.

| Keyword | | Value | Meaning |
|---------|---|-------|---------|
| `thickness` | req. | real > 0 | thickness measured from the highest point of the surface; all vacant space below that height is filled |
| `resist` or `material` | req. | material name | material of the new layer |

### 4.7 `[Expose]`

Gives the development rate to the resist (the top layer) from a mask.

| Keyword | | Value | Meaning |
|---------|---|-------|---------|
| `mask` | req. | file name | mask file (Section 7) |
| `tone` | req. | `posi` or `nega` | `posi`: the resist inside the polygons dissolves; `nega`: the resist outside the polygons dissolves |
| `rate` | req. (see below) | real > 0 | development rate on the side that dissolves |
| `rate_min` | | real > 0 | development rate on the other side; it must be smaller than `rate`.  Default 0.001 |
| `wavelength`, `NA`, `dose` | | reals > 0 | reserved for an optical computation, which is not included: the three are written together in place of `rate`, and the rate is then 1.0 |

### 4.8 `[Develop]`

Dissolves the resist with the development rate given by `[Expose]`.  It
is computed by the MP method.

| Keyword | | Value | Meaning |
|---------|---|-------|---------|
| `time` | req. | real > 0 | development time |
| `dt` | | real, 0 < dt <= time | Section 6.3 |
| `qeps` | | real > 0 | Section 6.1 |
| `aleps` | | real | the value of `ALEPS` of the tolerance file for this process |

### 4.9 `[Remove]`

Removes a layer completely.

| Keyword | | Value | Meaning |
|---------|---|-------|---------|
| `layer` | one of the two | integer > 0 | layer number to be removed |
| `material` | one of the two | material name | material to be removed (all its layers) |
| `mask` | | file name | only the part inside the polygons of the mask file is removed |

### 4.10 `[Pattern]`

Makes a patterned layer in one block; it is used for simple test shapes
in place of `[Coat]`, `[Expose]` and `[Develop]`.

| Keyword | | Value | Meaning |
|---------|---|-------|---------|
| `thickness` | req. | real > 0 | thickness of the layer |
| `material` | req. | material name | material of the layer |
| `mask` | req. | file name | mask file |
| `tone` | req. | `posi` or `nega` | `nega`: the layer is left inside the polygons; `posi`: the layer is left outside the polygons (the polygons are the openings) |

The side walls of the layer are vertical.

### 4.11 `[Anneal]`, `[Implant]`

These block names are accepted and skipped.  Nothing is computed.

## 5. `[output]`

Writes output for the state at that point of the input file.  The block
holds flags, one or more on a line.

| Flag | Meaning |
|------|---------|
| `tetra` | divides the cells into tetrahedra and writes the interface-conforming tetrahedral mesh |
| `vtu` | writes the mesh in the VTU format (XML, binary) |
| `vtk` | writes the mesh in the legacy VTK format (ASCII); this is the format used when neither `vtu` nor `vtk` is written |
| `export` | saves the state for a later `[Restart]` |
| `measure` | writes the height of the top of each layer to the listing file |
| `mesh` | writes the information of the mesh |
| `input` | copies the input file to the listing file |
| `inhibitor` | writes the distribution of the development rate of the resist |
| `depofield` | writes the field of the preceding deposition |

`[output]` does not count as a process: the step number in the file names
is that of the preceding process.

## 6. Keywords common to several blocks

### 6.1 `qeps`

`qeps` is the tolerance Q-epsilon of the MP method, relative to the length
of the cell edge.  A moving point that comes closer to a node than
Q-epsilon times the length of the cell edge is treated as having reached
the node.  A smaller value gives a more accurate film thickness and more
time steps.  The default is `QEPS` of the tolerance file (0.05).  The
direct method does not use `qeps`.

### 6.2 `MP-method`

The surface is advanced by one of two methods.

- Direct method: the arrival time of the surface is computed once as a
  field, and the new surface is the set of points whose arrival time is
  the process time.  No time step is used.
- MP method: the points on the cell edges (moving points) are advanced
  with time steps.

`[Depo]`, `[Epi]` and `[Etch]` with `eta` < 1 are computed by the direct
method unless the flag `MP-method` is written in the block.  The following
are always computed by the MP method: `[Etch]` with `eta 1`, `[Develop]`,
and `[Depo]` and `[Epi]` with `ztop`.

    [Depo]
      material  HfO2
      rate      1.0
      time      2.0
      qeps      0.01
      MP-method

### 6.3 `dt`

Upper limit of the time step of the MP method.  The time step is also
limited by the mesh spacing and the rate (`TSEPS` of the tolerance file).
Default: `time`/10.  The direct method does not use `dt`.

### 6.4 `fluct`

Multiplies the rate by a random field that depends on x and y.

    [Etch]
      layers 4%1.0 3%0.05
      time   6.0
      eta    0
      fluct  4  file fields/u_seed1.txt  rrms 0.02

    [Depo]
      ...
      fluct  file fields/u_seed1.txt  rrms 0.02

In `[Etch]` the first value is the layer number, which must be one of
`layers`; the line can be repeated for several layers.  The rate R of the
layer becomes R x max(0, 1 + rrms x u(x, y)), where u is the field of the
file, which is expected to have the mean 0 and the variance 1.

Format of the file of the field (read from the mask directory):

    grid   nx ny
    origin x0 y0
    pitch  dx dy
    data
    (ny lines of nx values; one line for each y)

A line beginning with `#` is a comment.

### 6.5 `field-interval`

MP method: the field that gives the direction of the motion is computed
again each time this amount of process time has passed.  By default it is
computed only once, at the start of the process.

## 7. Mask file

    [Title]
    fin cut window Y 70..76
    [Polygon]
      vertex   0.0   70.0
      vertex  50.0   70.0
      vertex  50.0   76.0
      vertex   0.0   76.0

A mask file has one `[Title]` block (the first line is the title) and one
or more `[Polygon]` blocks.  A polygon is given by its vertices (x, y), at
least three, in order; it must not intersect itself.  The text after `*`
is a comment.  A polygon may extend outside the region.

## 8. Material table

    * <ID> <name> <class>
    0   vacant          vacant
    1   Photoresist     resist
    10  Si              semiconductor
    20  SiO2            dielectric

Each line gives the number, the name and the class of a material
(`vacant`, `resist`, `semiconductor`, `dielectric` or `conductor`).  The
names are those used in the input files.  The number 0 is reserved for
vacant.  Two names are two materials even if they stand for the same
substance (for example `SiN` and `SiN_liner`); this is used to etch one of
them and not the other with `materials`.

## 9. Tolerance file

`EPS-Parameters.txt` holds one constant on a line, `<NAME> <value>`.  A
constant that is not given takes the default value built into the program,
which can differ from the value of the file of `config/` (for `VLAMDA` it
is 0.1).

| Name | Value in `config/` | Meaning |
|------|---------|---------|
| `REPS` | 1.0e-3 | minimum offset of a point Q from a node (relative to the length of the cell edge) |
| `QEPS` | 0.05 | Q-epsilon (Section 6.1); range from `REPS` to 0.1 |
| `TEPS` | 1.0e-9 | tolerance for two values of t to be the same point |
| `VEPS` | 1.0e-9 | volume below which a tetrahedron is treated as degenerate |
| `LEPS` | 1.0e-8 | tolerance for two points to be the same point (physical distance) |
| `PHI_EPS` | 0.3 | lower bound of cos(phi) (limits the rate at singular points) |
| `SEPS` | 0.1 | normalized penetration depth for inheriting the normal across a node |
| `TSEPS` | 0.3 | coefficient of the time step (dt <= TSEPS x e_min / rate) |
| `ALEPS` | 0.8 | coefficient of the upper bound of the rate of the field |
| `VLAMDA` | 0.2 | threshold for suppressing perforations and seeds in a thin region of vacancy (distance) |
| `CEPS` | 1.0e-4 | threshold for merging Segs of zero length in the division into tetrahedra |

The computations of the paper use the file of `config/` without change.

## 10. Output files

For an input file `<name>.txt`, in the output directory:

| File | Written by | Contents |
|------|------------|----------|
| `<name>.lis` | always | listing: version, input, conditions and method (direct or MP) of each process, the top z of the layers that changed in each process, the names of the files written, warnings, CPU time |
| `<name>_step<N>_output.vtu` (or `.vtk`) | `[output]` | the mesh after process N; with `tetra`, the tetrahedral mesh with the layer and the material of each tetrahedron |
| `<name>_step<N>_output_legend.txt`, `_legend.json` | `[output]` | list of the layers and the materials |
| `<name>_step<N>_output_paraview.py` | `[output]` | script that colours the materials in ParaView |
| `<name>_step<N>.exp`, `.exp.td6rec`, `.exp.td6nbf` | `[output]` with `export` | state for `[Restart]` |

## 11. Errors

When the input has an error, the program writes a message with the name
of the block and stops before any process is computed.  The main
messages:

| Message | Cause |
|---------|-------|
| `unknown block [...]` | a block name that the program does not have |
| `[...] unknown key ...` | a keyword that the block does not have |
| `content before first [Block] header` | a line that is not a comment before the first block |
| `[Mesh] missing axis sub-header` | one of `X`, `Y`, `Z` is not given |
| `axis ...: breakpoints not increasing` | the coordinates of an axis do not increase |
| `[Depo] rate must be > 0`, `[Depo] time must be > 0` | |
| `[...] same requires the previous block to be [Depo]/[Epi]` | `same` after another kind of block |
| `[Epi] requires seed <material...>` | `seed` is not written |
| `[Etch] requires layers or materials` | neither is written |
| `[Etch] specify layers or materials, not both` | both are written |
| `[Etch] eta must be in [0,1]` | |
| `[...] MP-method is a bare flag` | a value is written after `MP-method` |
| `[CMP] requires ztop or thickness` | neither is written |
| `[Expose] requires rate or (wavelength NA dose)` | |
| `[...] is not allowed after [Restart]` | `[Mesh]` or `[Substrate]` in a restart input |
