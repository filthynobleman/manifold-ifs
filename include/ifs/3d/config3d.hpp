/**
 * @file        config3d.hpp
 *
 * @brief       Parameters of a 3D IFS run, as read from (and written to) JSON files.
 *
 * @details     Shared by the command line application and the GUI, so that a
 *              configuration saved by the GUI can be run by IFS3D and vice versa.
 *
 *              Attractors are either placed automatically around "source_tri"
 *              ("num_attractors", "pattern_scale", "start_angle"), or given
 *              explicitly as a list of triangles in "attractors" (manual mode).
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#pragma once

#include <ifs/3d/geodesics.hpp>
#include <ifs/gpu/opencl.hpp>
#include <ifs/utils/utils.hpp>

#include <string>
#include <vector>


namespace ifs
{

// Parses "regular", "no_duplicate", "avoid_neighbor", "avoid_opposite" (case insensitive).
// Throws std::invalid_argument on unknown names.
ifs::SimulationType ParseSimulationType(const std::string& Name);
std::string ToString(ifs::SimulationType Type);

struct Config3D
{
    // Mesh path as written in the file, and resolved against the working directory,
    // then against the folder of the configuration file and up to two of its parents.
    std::string InputMesh;
    std::string InputMeshResolved;

    int NumParticles = 100000;
    int NumIterations = 100;

    // Automatic placement
    int SourceTri = 0;
    int NumAttractors = 3;
    double PatternScale = 1.0;
    double StartAngle = 0.0;    // degrees

    // Manual placement (used when not empty); SourceTri, if valid, is then only the
    // triangle where the particles start (default: the first attractor).
    std::vector<int> Attractors;

    double AttractionFactor = 1.0 / 3.0;
    ifs::SimulationType SimType = ifs::SimulationType::REGULAR;
    ifs::GeodesicMethod Method = ifs::GeodesicMethod::EXACT;
    double HeatTimeScale = 1.0;

    // Iteration from which particles are splatted at every step (-1: final positions only)
    int AccumulateFrom = -1;
    int Seed = 0;

    // Where the particles are simulated and splatted
    ifs::Backend Backend = ifs::Backend::AUTO;

    std::vector<std::string> OutputFiles;
    std::vector<size_t> OutputResolutions;
    // Optional point cloud with the final particle positions (.ply, .obj or .xyz)
    std::string OutputPoints;

    bool ManualAttractors() const { return !Attractors.empty(); }
    // Iteration after which the particles are splatted at every step
    int AccumulationStart() const;

    /**
     * Reads a configuration. With Strict, the fields required by the command line
     * application must be present; otherwise missing fields keep their defaults.
     * Throws std::runtime_error with a descriptive message on failure.
     */
    static Config3D Load(const std::string& Path, bool Strict = true);
    static Config3D FromJSONString(const std::string& Text, const std::string& ConfigDir, bool Strict = true);

    std::string ToJSONString() const;
    // Throws std::runtime_error on failure
    void Save(const std::string& Path) const;

    // Throws std::runtime_error describing the first invalid parameter
    void Validate() const;
};

} // namespace ifs
