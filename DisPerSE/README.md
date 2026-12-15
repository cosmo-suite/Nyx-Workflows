# Installing and running DisPerSE on NERSC Perlmutter

[**DisPerSE** (Discrete Persistent Structures Extractor)](https://github.com/thierry-sousbie/DisPerSE) is a scientific toolkit designed to analyze the topological structure of multidimensional datasets using Discrete Morse Theory and Persistence Diagrams.

Verified on 2026-12-14 with DisPerSE commit `cb8cb78` (mse version 0.9.25),
`PrgEnv-gnu/8.7.0`, `gcc-native/14`, system `cmake`, and
`conda/Miniforge3-26.9.4-1`.

There is no `sudo apt` on Perlmutter and no modules for GSL, CFITSIO, Boost or
CGAL, so the dependencies come from conda-forge.

## 1. Create a conda environment with the dependencies

Everything goes on scratch; nothing is installed in `$HOME`.

```bash
module load conda
DISPERSE_ROOT=$PSCRATCH/path/to/DisPerSE     # any directory on scratch; set this in every new shell
export CONDA_PKGS_DIRS=$DISPERSE_ROOT/conda_pkgs     # package cache on scratch
mamba create -y -p $DISPERSE_ROOT/conda_env -c conda-forge \
  cgal-cpp boost-cpp gmp mpfr gsl cfitsio pkg-config
conda activate $DISPERSE_ROOT/conda_env
```

- Use `-p <path>`, not `-n disperse`: with `-n`, mamba tries to write into the
  read-only NERSC base install and fails with `Permission denied`.
- Set `CONDA_PKGS_DIRS` first: without it, mamba puts a ~480 MB package cache
  in `$HOME/.mamba/pkgs`. The env itself is ~440 MB.
- The only thing written to home is one line in `~/.conda/environments.txt`.
- `conda_pkgs/` is only a download cache and can be deleted after the env is
  created.
- The binaries link against `conda_env/lib` at runtime, so do not delete
  `conda_env/`. Scratch is purged periodically; if the env disappears, repeat
  steps 1 and 3.

## 2. Clone

```bash
cd $DISPERSE_ROOT
git clone --recursive https://github.com/thierry-sousbie/DisPerSE
```

## 3. Configure, compile and install

```bash
cd DisPerSE
mkdir -p build && cd build
cmake .. \
  -DCMAKE_PREFIX_PATH=$CONDA_PREFIX \
  -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ \
  -DCMAKE_INSTALL_RPATH=$CONDA_PREFIX/lib
make -j16 install
```

- `make install` is required: plain `make` leaves the executables under
  `build/`; `install` copies them to `DisPerSE/bin/`.
- `-DCMAKE_INSTALL_RPATH` is required: without it the installed binaries fail
  with `libgsl.so.28: cannot open shared object file`. With it, the binaries
  run in any shell or batch job without activating the conda env or setting
  `LD_LIBRARY_PATH`.
- The CMake report should say CGAL, CFITSIO and GSL were found. SDL, MathGL and
  Qt are not found, so `pdview` and jpeg input are not built; this is expected.

## 4. Result

Executables in
`$DISPERSE_ROOT/DisPerSE/bin`:

`mse`, `skelconv`, `netconv`, `fieldconv`, `delaunay_2D`, `delaunay_3D`

| Executable | Description |
| :--- | :--- |
| **`mse`** | Extracts the Morse-Smale complex (critical points, filaments, walls) |
| **`skelconv`** | Converts skeleton (`.NDskl`) files into other data formats (e.g., VTK) |
| **`netconv`** | Converts Delaunay/Voronoi networks into internal formats |
| **`fieldconv`** | Converts regular grids and density fields |
| **`delaunay_2D`** | Computes 2D Delaunay tessellations from point samples |
| **`delaunay_3D`** | Computes 3D Delaunay tessellations from point samples |

Check:

```bash
$DISPERSE_ROOT/DisPerSE/bin/mse | head -1                  # prints "mse version 0.9.25"
ldd $DISPERSE_ROOT/DisPerSE/bin/mse | grep "not found"     # prints nothing
```

## 🚀 Usage Examples

Both examples are in `$DISPERSE_ROOT/examples`. Each directory has a
`run_disperse.sh` that runs all of the steps below in one go:

```bash
cd $DISPERSE_ROOT/examples/Serial        # or examples/PseudoParallel
sh run_disperse.sh
```

1. The `Serial` directory has an example that creates a density field and writes a `.ndfield` file that DisPerSE can read. Do
```bash
cd $DISPERSE_ROOT/examples/Serial
make -j8
./out
```
Expected result: `random_density.ndfield` (128³ doubles, about 16 MB) and
`random_density.vtk` (the same field, for viewing in ParaView).

The `PseudoParallel` directory builds and runs the same way, but writes the
field block by block (2 x 2 x 2 = 8 blocks, the layout a future MPI writer
would use). Expected result: `random_density_blocked.ndfield`.

2. Extracting Topological Features (`mse`)
Run `mse` on a density field to extract persistence structures (such as cosmic skeletons):

```bash
../../DisPerSE/bin/mse random_density.ndfield -nsig 7 -periodicity 111 -nthreads 32 -upSkl
```
* **`-nsig 7`**: Filters out noise below a $7\sigma$ persistence threshold.
* **`-periodicity 111`**: Enforces periodic boundary conditions across all 3 dimensions.
* **`-nthreads 32`**: Parallelizes execution across 32 threads (use a compute node; on a login node use a small value such as 4).
* **`-upSkl`**: Generates the ascending persistence skeleton (`.NDskl`).

Expected result: `random_density.ndfield.MSC` (the Morse-Smale complex, about
2 MB) and `random_density.ndfield_s7.up.NDskl` (the skeleton, about 97 kB). The
skeleton file name includes the threshold (`_s7` for `-nsig 7`). The run ends
with `*********** ALL DONE ************` and takes about 1 minute on 4 threads.

3. Converting Output Skeletons (`skelconv`)
Convert the resulting skeleton file into standard VTK format for visualization in **ParaView**:

```bash
../../DisPerSE/bin/skelconv random_density.ndfield_s7.up.NDskl -to vtk
```

Expected result: `random_density.ndfield_s7.up.NDskl.vtk` (about 86 kB).

For `PseudoParallel`, the commands are the same with
`random_density_blocked.ndfield` as input, and the outputs are
`random_density_blocked.ndfield.MSC`,
`random_density_blocked.ndfield_s7.up.NDskl` and
`random_density_blocked.ndfield_s7.up.NDskl.vtk`. The blocked skeleton is
byte-for-byte identical to the `Serial` one, which confirms the block writer
produces the same field:

```bash
cmp Serial/random_density.ndfield_s7.up.NDskl \
    PseudoParallel/random_density_blocked.ndfield_s7.up.NDskl     # prints nothing
```
