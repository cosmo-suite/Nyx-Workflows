# Installing DisPerSE on NERSC Perlmutter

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

## 5. Test run (Serial example)

```bash
DISPERSE_BIN=$DISPERSE_ROOT/DisPerSE/bin
cd $DISPERSE_ROOT/examples/Serial
make -j8
./out                                                   # writes random_density.ndfield
$DISPERSE_BIN/mse random_density.ndfield -nsig 3 -periodicity 111 -nthreads 4 -upSkl
$DISPERSE_BIN/skelconv random_density.ndfield_s3.up.NDskl -to vtk
```

This produced `random_density.ndfield_s3.up.NDskl` (8 nodes, 26 arcs) and
`random_density.ndfield_s3.up.NDskl.vtk`; `mse` took about 1 minute on 4
threads on a login node.

Notes:

- The skeleton file name includes the threshold (`_s3` for `-nsig 3`).
- The `run_disperse.sh` scripts call `./mse` and `./skelconv`, so either
  symlink the binaries into the example directory, add `$DISPERSE_BIN` to
  `PATH` and drop the `./`, or edit the scripts to use the full path.
- Use larger `-nthreads` values only on a compute node (`salloc`/`sbatch`).
