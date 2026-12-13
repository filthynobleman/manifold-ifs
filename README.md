# Manifold IFS
This repository contains a sample implementation of the paper *Distance-based iterated function systems on surfaces*, published in the proceedings of the *SIGGRAPH Posters 2026*.
- DOI: https://doi.org/10.1145/3799825.3818722
- PDF: TBR


## Requirements
The building process is completely handled with [CMake](https://cmake.org/) (version 3.16 or newer).

Building requires a working C++ compiler, compliant with the standard C++17.

While [OpenMP](https://www.openmp.org/) is not a strict requirement, installing it is highly suggested for performance.
On macOS, install it with `brew install libomp`: it is picked up automatically.

This implementation relies on the following libraries, which are included as submodules for convenience:
- [Eigen](https://nanobind.readthedocs.io/en/latest/eigen.html)
- [libigl](https://libigl.github.io/)
- [JSON for Modern C++](https://json.nlohmann.me/)
- [single-file public domain libraries for C/C++ (a.k.a. *stb*)](https://github.com/nothings/stb)

The interactive viewer uses [Polyscope](https://polyscope.run/), which CMake downloads at configure time (set `IFS_BUILD_GUI=OFF` to skip it).
On Linux, the viewer needs the X11 and OpenGL development packages (e.g., `sudo apt install xorg-dev libgl1-mesa-dev` on Debian/Ubuntu).

GPU acceleration uses [OpenCL](https://www.khronos.org/opencl/): CMake downloads the OpenCL headers and ICD loader at configure time (set `IFS_USE_OPENCL=OFF` to skip them). Running on a GPU only needs the OpenCL driver of the graphics card, which GPU drivers usually install; without it, everything runs on the CPU. See [GPU acceleration](#gpu-acceleration).

The code is built and tested with MSVC (Windows), GCC and Clang (Linux), and AppleClang (macOS); see `.github/workflows/build.yml`.


## Building
Clone with the submodules (or fetch them afterwards).
```sh
git submodule update --init --recursive
```

Create a build directory and move inside.
```sh
mkdir build
cd build
```

Configure the source file and build with CMake. Using release mode is **strongly** encouraged: single-configuration generators (Makefiles, Ninja) default to `Release` when no build type is given.
```sh
cmake ..
cmake --build . --config release
```

To speedup the building process, parallel compilation is also possible
```sh
cmake --build . --config release --parallel
```

The following CMake options are available.
- `IFS_USE_OPENMP` (default `ON`): parallelize with OpenMP, when available.
- `IFS_ENABLE_LTO` (default `ON`): link-time optimization, when supported.
- `IFS_NATIVE_ARCH` (default `OFF`): optimize for the CPU of the build machine (the binaries are not portable).
- `IFS_BUILD_TESTS` (default `ON`): build the test suite, which can be run with `ctest -C release` from the build directory.
- `IFS_BUILD_GUI` (default `ON`): build the interactive viewer `IFS3DGUI`. Polyscope is fetched from GitHub; to build offline, point `FETCHCONTENT_SOURCE_DIR_POLYSCOPE` to a local clone (with its submodules). On machines without X11 headers, `-DPOLYSCOPE_BACKEND_OPENGL3_GLFW=OFF` builds a viewer that can only run headless (`--backend openGL_mock`).
- `IFS_USE_OPENCL` (default `ON`): support GPU acceleration with OpenCL. The binaries still run on machines without OpenCL.
- `IFS_OPENCL_USE_SYSTEM` (default `OFF`): use an installed OpenCL SDK (`find_package(OpenCL)`) instead of fetching the headers and loader.


## Usage
The building process will produce an executable for planar fractals and a second executable for surface-generated fractals.

Sample meshes are provided in `<project_root_dir>/samples/meshes`.

### Euclidean IFS (2D)
The executable `IFS2D[.exe]` takes in input a JSON file with the following attributes.
- `displacements` is a list of 2-valued lists containing the coordinates of the attraction points. This is a mandatory field, unless `directions` is specified.
- `directions` is a list of angles (in degrees) to identify the attraction points in polar coordinates. This is a mandatory field, unless `displacements` is specified.
- `velocities` is a list of magnitudes to identify the attraction points in polar coordinates. If provided as single scalar, all attraction points are defined at the same distance. If not provided, `1` is used as default.
- `attraction_factor` is a scalar value determining how much each attraction point should attract the particles.
- `simulation_type` determines the type of rulefor the chaos game.
  * `regular` is a standard chaos game and perfectly simulates the base IFS.
  * `no_duplicate` avoids choosing the same attractor twice in a row.
- `output` is the path to the output image file. If not given, the same name of the input JSON is used and placed in the current working directory.
- `resolution` is the image resolution. It is specified as a single scalar and the output image is always square. If not provided, `1024` is used.
- `particles` is the number of particles to simulate. If not provided, `10000` is used.
- `iterations` is the number of iterations of chaos game. If not provided, `100` is used.
- `backend` is where the particles are simulated: `auto` (default), `cpu` or `opencl` (see [GPU acceleration](#gpu-acceleration)).

Sample configuration files are provided in `<project_root_dir>/samples/2d`.

### Surface IFS (3D)
The executable `IFS3D[.exe]` takes in input a JSON file with the following attributes.
- `input_mesh` is a path to a mesh file in OBJ format. A UV parametrization is needed to bake textures; without it, only `output_points` can be written.
- `source_tri` is the 0-based index of the source triangle used as geodesic center of the fractal shape.
- `num_attractors` specifies the number of attraction points, which are chosen equally spaced around the source triangle. If not specified, `3` is used.
- `pattern_scale` specifies the geodesic distance of the attraction points from the source triangle. If not specified, `1` is used.
- `start_angle` is the angle, in degrees, of the first attraction point around the source triangle, measured from the triangle's first edge. If not specified, `0` is used.
- `attractors` is a list of 0-based triangle indices where the attraction points are placed manually. When given, `num_attractors`, `pattern_scale` and `start_angle` are ignored, and `source_tri` is optional: it is only the triangle where particles start (by default, the first attractor). The order of the list matters for `avoid_neighbor` and `avoid_opposite`.
- `attraction_factor` is a scalar value determining how much each attraction point should attract the particles. If not specified, `1/3` is used.
- `simulation_type` determines the type of rulefor the chaos game.
  * `regular` is a standard chaos game and perfectly simulates the base IFS.
  * `no_duplicate` avoids choosing the same attractor twice in a row.
  * `avoid_neighbor` and `avoid_opposite` restrict the choice based on the previous attractors and their position in the list.
- `geodesic_method` determines how geodesic distances and exponential maps are computed. If not specified, `exact` is used.
  * `exact` uses exact polyhedral geodesics. It is the most accurate, but also the slowest option, with a cost growing superlinearly with the mesh size.
  * `heat` uses the [heat method](https://doi.org/10.1145/2516971.2516977). The linear systems are factorized once and shared among all the attractors, so each additional map costs two sparse back-substitutions.
  * `fmm` uses the fast marching method. It requires no precomputation and runs in O(n log n).
- `heat_time_scale` scales the diffusion time of the heat method (`t = heat_time_scale * h^2`, with `h` the mean edge length). Larger values give smoother, but less accurate, distances. If not specified, `1` is used.
- `accumulate_from` is the iteration from which particles are splatted into the texture at every step, instead of only at the end. Since the chaos game converges in a few tens of iterations, this gives a dense texture with orders of magnitude fewer particles. If not specified, only the final positions are used.
- `seed` initializes the random states of the particles. If not specified, `0` is used.
- `backend` is where the particles are simulated and splatted into the textures: `auto` (default: an OpenCL GPU if available, else the CPU), `cpu` or `opencl` (an error if no OpenCL device is usable). See [GPU acceleration](#gpu-acceleration).
- `output_file` is the path to the output image texture file. It can be a list, in which case multiple values for `output_resolution` should be specified. Requires a mesh with UVs.
- `output_resolution` is the resolution of the output texture. It can be a list, allowing to save the texture at multiple resolutions. If not specified, `4096` is used.
- `output_points` is the path of a point cloud with the final particle positions. The format follows the extension: `.ply` (binary, with the triangle index and barycentric coordinates of each particle as extra properties), `.obj` or `.xyz`. At least one of `output_file` and `output_points` must be given.
- `num_parts` is the number of particles to simulate. 
- `num_iters` is the number of iterations of chaos game.

Paths to input meshes are resolved relative to the current working directory first, and then relative to the folder containing the configuration file and its parent folders.

Sample configuration files are provided in `<project_root_dir>/samples/3d`.

### GPU acceleration
> [!NOTE] 
> The GPU acceleration with OpenCL was implemented with the assistance of an AI coding agent.

The chaos game moves every particle independently, so the simulation (2D and 3D) and the texture splatting can run on a GPU with OpenCL. The geodesic maps are still computed on the CPU, as they are not embarrassingly parallel (but they are cached by the viewer).
- Both backends make the same random choices and use double precision: results agree with the CPU up to floating point rounding (on our tests, identical particles and textures). Devices without double precision support (`cl_khr_fp64`) are not used.
- `IFS3D --devices` lists the OpenCL devices and the one that is selected. By default, a GPU is preferred (discrete over integrated). Set the environment variable `IFS_OPENCL_DEVICE` to the index or to part of the name of a device to choose another one (this also lets `auto` use a CPU OpenCL device).
- `IFS3D` reports which backend was used. With `auto`, if no OpenCL GPU is usable, the simulation silently runs on the CPU.
- The speedup grows with the number of particles: with 1M particles and a 4096x4096 accumulated texture on `pocket.obj`, an integrated AMD Radeon 680M runs 4.4x faster than the 8-core CPU it is part of (4.7 s instead of 20.4 s); discrete GPUs gain more.

### Interactive viewer
> [!NOTE] 
> The interactive viewer application was implemented with the assistance of an AI coding agent.

The executable `IFS3DGUI[.exe]` shows the mesh and gives access to every parameter of the 3D configuration files.
```sh
IFS3DGUI [config.json | mesh.obj]
```
- **Files**: load a mesh or a configuration, and save the current parameters as a configuration that `IFS3D` can run.
- **Attractors**, *around source*: shift + click on the mesh sets the source triangle; the number of attractors, the pattern scale and the start angle update the attractors live (only the source map is needed, and it is cached). The source distance and log map can be inspected as quantities of the mesh. *Convert to manual attractors* copies the current placement to the manual mode.
- **Attractors**, *manual*: shift + click on the mesh adds an attractor; attractors can be reordered, removed or typed in. Optionally, a start triangle for the particles can be set.
- **Parameters**: attraction factor, simulation type, geodesic method (and heat time scale), particles, iterations, accumulation, seed.
- **Simulation**: the *GPU acceleration* checkbox runs the particles and the texture splatting on the OpenCL device shown next to it (it is disabled when no OpenCL GPU is usable, and it is saved as `backend` in configurations). Geodesic maps are computed in the background and cached per triangle, so re-running with the same attractors is immediate. The simulation advances a few iterations per frame (it can be paused or stepped); a subset of the particles and the accumulated texture are shown on the mesh.
- **Output**: texture files and resolutions, and the point cloud path; *Export textures* writes the textures of the last run, *Export particles* writes the particle positions (also while a run is paused). On meshes without UVs, everything related to textures is disabled.

`IFS3DGUI config.json --snapshot <prefix>` runs a scripted session and saves screenshots (used for testing; add `--backend openGL_mock` to run without a display).

#### Performance tips
- Particles move along straight lines of the attractors' exponential maps, so the cost of each iteration is proportional to the number of triangles each particle crosses. Finer meshes are slower to simulate.
- With `exact` geodesics, the precomputation dominates on large meshes: `heat` and `fmm` are orders of magnitude faster.
- Rather than simulating millions of particles, simulate a few thousands and set `accumulate_from` to a few tens of iterations.
- At the end of each run, the number of particle movements that could not be completed (e.g., because a boundary edge was hit) is reported. Such movements never crash the simulation: the particle stops at the last valid position.