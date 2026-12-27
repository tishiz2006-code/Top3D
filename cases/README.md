# Input files of the computations of the paper

Each folder holds the input files and the masks of one group of
computations.  The comments in the files (lines after `*`) describe the
shape and the processes.  The material table and the tolerances are common
to all computations (`config/`).

| Folder | Section of the paper | Computation |
|--------|----------------------|-------------|
| `accuracy/` | III-A, Table S4 | isotropic etching (T1) and mixed etching with eta = 0.5 (T7) below an opening, mesh spacing 0.25, 0.125 and 0.0625; the files with `mx`, `my`, `mxy` and `m` have the opening on the other side |
| `hole_deposition/` | III-A, Table S3 | deposition above a square hole |
| `qeps/` | III-B, Table S5 | directional etching by the MP method, qeps from 0.05 to 0.001: flat surface (`qA_*`) and curved surface (`qB_*`) |
| `mp_direct/` | III-C | deposition (`D`), isotropic etching (`I`), mixed etching (`M`) and directional etching (`E`) by the direct method and by the MP method |
| `gaa_mp_mixed/` | III-C | the GAA flow with four processes computed by the MP method |
| `gate_mp/` | III-C | the four gate depositions by the MP method |
| `scaling/` | III-C, Table S6 | computational time and memory for mesh spacing 0.5, 0.25 and 0.125 |
| `trench/` | III-D | deposition in a trench (comparison with ViennaPS) |
| `sige/` | III-D | selective etching of a Si/SiGe stack (comparison with ViennaPS) |
| `gaa/` | IV, Table VII | the full flow of a GAA nanosheet transistor: 16 input files, 66 processes |

## Notes

**Direct method and MP method.**  A deposition, an epitaxy, an isotropic
etching or a mixed etching is computed by the direct method unless the
keyword `MP-method` is written in the block.  Directional etching (eta = 1),
development and a deposition with `ztop` are always computed by the MP
method.  In `mp_direct/`, `D_0.01.txt`,
`I_0.01.txt` and `M_0.01.txt` are the inputs of the direct method (qeps is
not used by the direct method), and `D_mp_*.txt`, `I_mp_*.txt` and
`M_mp_*.txt` are the same inputs with the line `MP-method`.

**GAA flow (`gaa/`).**  The 16 files are run in the order A0, B0, C0, E0,
G0, J0, K0, L0, M0, N0, P0, Q0, R0, S0, T0, U0 with the same output
directory; each file restarts from the last state of the preceding one
(`bash tools/gaa_chain.sh`).

**`gaa_mp_mixed/`.**  Only the four files that differ from `gaa/` are given
(K0, L0, T0, U0).  Run A0 to J0 of `gaa/`, and then K0 to U0 with these
four files in place of the files of the same name.

**`gate_mp/`.**  `X-T0a.txt` restarts from the last state of
`trGAA-S0.txt` of `gaa/`.  Run `X-T0a`, `X-T0b`, and then `X-U0` or
`X-U0q`, in the output directory that holds the state of S0.
