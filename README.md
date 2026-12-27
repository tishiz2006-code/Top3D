# Top3D

Top3D is a three-dimensional topography simulator for semiconductor
processes.  The shape is represented by points on the edges of the
tetrahedral cells of a fixed orthogonal grid; each cell edge carries at
most three line segments (Segs), one for each layer.  Deposition, epitaxy
and etching are computed by solving the Eikonal equation with a rate given
for each layer, and an interface-conforming tetrahedral mesh is written
directly.

This repository contains the program and the input files of the paper

> T. Ishizuka, "A Topography Model with Line Segments on a Tetrahedral Mesh
> Applied to a GAA Transistor," submitted to IEEE Transactions on
> Computer-Aided Design of Integrated Circuits and Systems.

Keywords: topography simulation, process simulation, gate-all-around (GAA)
nanosheet, interface tracking, tetrahedral mesh, Eikonal equation, TCAD.

Version: Top3D-ML03 v10-P <20261227-00>

## Contents

| Folder    | Contents |
|-----------|----------|
| `src/`    | Fortran source (free form) |
| `build/`  | build script |
| `config/` | material table and tolerances |
| `cases/`  | input files of the computations of the paper (see `cases/README.md`) |
| `docs/`   | input manual (`docs/input_manual.md`) |
| `tools/`  | run scripts |

## Requirements

- gfortran (GNU Fortran).  The computations of the paper were made with
  GNU Fortran 16.2.0 on macOS (Apple M5 Max), with optimization `-O2`.
  The program is also built with GNU Fortran 13.3 on Linux.
- ParaView, to view the output (`.vtu`).

No other library is required.

## Build

    cd build
    bash build.sh

The executable is `build/Top3D`.

## Run

    bash tools/run.sh <input file> [output directory]

for example

    bash tools/run.sh cases/trench/tr50.txt results/trench

The script calls the program with five arguments:

    build/Top3D <input file> <material table> <output directory> <mask directory> <tolerance file>

The masks named in the input file are read from the mask directory (the
script gives the folder of the input file).  The material table and the
tolerance file are `config/inp_material_table.txt` and
`config/EPS-Parameters.txt`.

The full GAA flow (16 input files, 66 processes) is run by

    bash tools/gaa_chain.sh [output directory]

## Input

An input file is a sequence of blocks, each headed by a name in square
brackets (`[Mesh]`, `[Substrate]`, `[Depo]`, `[Epi]`, `[Etch]`, `[CMP]`,
...), in the order in which they are computed.  All blocks and keywords are
described in `docs/input_manual.md`.

Lengths are in the unit of the mesh coordinates (nm in the input files of
the paper).  A rate is a length per unit time, and a time is in the same
unit of time; only the product of the rate and the time has a meaning.

## Output

For an input file `<name>.txt` the program writes, in the output directory:

| File | Contents |
|------|----------|
| `<name>.lis` | listing: the input, the conditions and the method (direct or MP) of each process, the top z of the layers that changed in each process, the names of the files written, warnings and the CPU time |
| `<name>_step<N>_output.vtu` | tetrahedral mesh after process N (`[output]` with `vtu` and `tetra`); the material of each tetrahedron is given as cell data |
| `<name>_step<N>_output_legend.txt`, `.json`, `_paraview.py` | list of the layers and materials, and a script that colours them in ParaView |
| `<name>_step<N>.exp`, `.exp.td6rec`, `.exp.td6nbf` | state for restart (`[output]` with `export`) |

## Licence

Copyright (C) 2026 Tatsumi Ishizuka

This program is free software: you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by the Free
Software Foundation, version 3.  This program is distributed in the hope
that it will be useful, but WITHOUT ANY WARRANTY; without even the implied
warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
file `LICENSE` for the full text.

## Contact

Tatsumi Ishizuka, University of Niigata Prefecture
(tishiz2@unii.ac.jp; tishiz2006@gmail.com)
