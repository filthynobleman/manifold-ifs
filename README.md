# Manifold IFS
This repository contains a sample implementation of the paper *Distance-based iterated function systems on surfaces*, published in the proceedings of the *SIGGRAPH Posters 2026*.
- DOI: https://doi.org/10.1145/3799825.3818722
- PDF: TBR


## Requirements
The building process is completely handled with [CMake](https://cmake.org/). It has been tested with version 3.23, but some older version could work as well.

Building requires a working C++ compiler, compliant with the standard C++17.

While [OpenMP](https://www.openmp.org/) is not a strict requirement, installing it is highly suggested for performance.

This implementation relies on the following libraries, which are included as submodules for convenience:
- [Eigen](https://nanobind.readthedocs.io/en/latest/eigen.html)
- [libigl](https://libigl.github.io/)
- [JSON for Modern C++](https://json.nlohmann.me/)
- [single-file public domain libraries for C/C++ (a.k.a. *stb*)](https://github.com/nothings/stb)

> :warning: This repository should seamlessly work both on every OS, but it has been extensively tested only on Windows.


## Building
Create a build directory and move inside.
```sh
mkdir build
cd build
```

Configure the source file and build with CMake. Using release mode is **strongly** encouraged.
```sh
cmake ..
cmake --build . --config release
```

To speedup the building process, parallel compilation is also possible
```sh
cmake --build . --config release --parallel
```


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

Sample configuration files are provided in `<project_root_dir>/samples/2d`.

### Surface IFS (3D)
The executable `IFS3D[.exe]` takes in input a JSON file with the following attributes.
- `input_mesh` is a path to a UV parametrized mesh file in OBJ format.
- `source_tri` is the 0-based index of the source triangle used as geodesic center of the fractal shape.
- `num_attractors` specifies the number of attraction points, which are chosen equally spaced around the source triangle. If not specified, `3` is used.
- `pattern_scale` specifies the geodesic distance of the attraction points from the source triangle. If not specified, `1` is used.
- `attraction_factor` is a scalar value determining how much each attraction point should attract the particles. If not specified, `1/3` is used.
- `simulation_type` determines the type of rulefor the chaos game.
  * `regular` is a standard chaos game and perfectly simulates the base IFS.
  * `no_duplicate` avoids choosing the same attractor twice in a row.
- `output_file` is the path to the output image texture file. It can be a list, in which case multiple values for `output_resolution` should be specified.
- `output_resolution` is the resolution of the output texture. It can be a list, allowing to save the texture at multiple resolutions. If not specified, `4096` is used.
- `num_parts` is the number of particles to simulate. 
- `num_iters` is the number of iterations of chaos game.

Sample configuration files are provided in `<project_root_dir>/samples/3d`.