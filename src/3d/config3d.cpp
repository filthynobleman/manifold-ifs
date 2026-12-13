/**
 * @file        config3d.cpp
 *
 * @brief       Parameters of a 3D IFS run, as read from (and written to) JSON files.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#include <ifs/3d/config3d.hpp>
#include <ifs/3d/pointcloud.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace fs = std::filesystem;


ifs::SimulationType ifs::ParseSimulationType(const std::string& Name)
{
    std::string s = Name;
    std::transform(s.begin(), s.end(), s.begin(), [] (unsigned char c) { return (char)std::tolower(c); });
    if (s == "regular")
        return ifs::SimulationType::REGULAR;
    if (s == "no_duplicate")
        return ifs::SimulationType::NO_DUPLICATE;
    if (s == "avoid_neighbor")
        return ifs::SimulationType::AVOID_NEIGHBOR;
    if (s == "avoid_opposite")
        return ifs::SimulationType::AVOID_OPPOSITE;
    throw std::invalid_argument("Invalid simulation type '" + Name +
                                "' (expected regular, no_duplicate, avoid_neighbor or avoid_opposite).");
}

std::string ifs::ToString(ifs::SimulationType Type)
{
    switch (Type)
    {
    case ifs::SimulationType::REGULAR:        return "regular";
    case ifs::SimulationType::NO_DUPLICATE:   return "no_duplicate";
    case ifs::SimulationType::AVOID_NEIGHBOR: return "avoid_neighbor";
    case ifs::SimulationType::AVOID_OPPOSITE: return "avoid_opposite";
    }
    return "regular";
}


int ifs::Config3D::AccumulationStart() const
{
    if (AccumulateFrom < 0)
        return NumIterations;
    return std::max(0, std::min(NumIterations, AccumulateFrom));
}


namespace
{

std::string ResolveInput(const std::string& Path, const fs::path& ConfigDir)
{
    if (Path.empty())
        return Path;
    fs::path p = fs::u8path(Path);
    std::error_code ec;
    if (p.is_absolute() || fs::exists(p, ec))
        return p.u8string();
    // Then relative to the folder of the configuration and its parents (the sample
    // files use paths relative to a build folder next to "samples")
    fs::path Dir = ConfigDir;
    for (int Level = 0; Level < 3 && !Dir.empty(); ++Level)
    {
        fs::path q = (Dir / p).lexically_normal();
        if (fs::exists(q, ec))
            return q.u8string();
        if (Dir == Dir.parent_path())
            break;
        Dir = Dir.parent_path();
    }
    return p.u8string();
}

template <typename T>
void Get(const nlohmann::json& j, const char* Key, T& Value, bool Required)
{
    if (!j.contains(Key))
    {
        if (Required)
            throw std::runtime_error(std::string("Missing required field \"") + Key + "\".");
        return;
    }
    try
    {
        Value = j.at(Key).get<T>();
    }
    catch (const std::exception& e)
    {
        throw std::runtime_error(std::string("Invalid value for \"") + Key + "\": " + e.what());
    }
}

} // anonymous namespace


ifs::Config3D ifs::Config3D::FromJSONString(const std::string& Text, const std::string& ConfigDir, bool Strict)
{
    nlohmann::json j;
    try
    {
        j = nlohmann::json::parse(Text);
    }
    catch (const std::exception& e)
    {
        throw std::runtime_error(std::string("Cannot parse JSON: ") + e.what());
    }
    if (!j.is_object())
        throw std::runtime_error("The configuration must be a JSON object.");

    Config3D C;
    Get(j, "input_mesh", C.InputMesh, Strict);
    C.InputMeshResolved = ResolveInput(C.InputMesh, fs::u8path(ConfigDir));
    Get(j, "num_parts", C.NumParticles, Strict);
    Get(j, "num_iters", C.NumIterations, Strict);

    Get(j, "attractors", C.Attractors, false);
    Get(j, "source_tri", C.SourceTri, Strict && C.Attractors.empty());
    if (!j.contains("source_tri") && !C.Attractors.empty())
        C.SourceTri = -1;
    Get(j, "num_attractors", C.NumAttractors, false);
    Get(j, "pattern_scale", C.PatternScale, false);
    Get(j, "start_angle", C.StartAngle, false);
    Get(j, "attraction_factor", C.AttractionFactor, false);

    std::string Name;
    if (j.contains("simulation_type"))
    {
        Get(j, "simulation_type", Name, true);
        try { C.SimType = ParseSimulationType(Name); }
        catch (const std::exception& e) { throw std::runtime_error(e.what()); }
    }
    if (j.contains("geodesic_method"))
    {
        Get(j, "geodesic_method", Name, true);
        try { C.Method = ParseGeodesicMethod(Name); }
        catch (const std::exception& e) { throw std::runtime_error(e.what()); }
    }
    Get(j, "heat_time_scale", C.HeatTimeScale, false);
    Get(j, "accumulate_from", C.AccumulateFrom, false);
    Get(j, "seed", C.Seed, false);
    if (j.contains("backend"))
    {
        Get(j, "backend", Name, true);
        try { C.Backend = ParseBackend(Name); }
        catch (const std::exception& e) { throw std::runtime_error(e.what()); }
    }

    if (j.contains("output_file"))
    {
        if (j["output_file"].is_array())
            Get(j, "output_file", C.OutputFiles, true);
        else
            C.OutputFiles.push_back(j["output_file"].get<std::string>());
    }
    C.OutputResolutions = { 4096 };
    if (j.contains("output_resolution"))
    {
        if (j["output_resolution"].is_array())
            Get(j, "output_resolution", C.OutputResolutions, true);
        else
            C.OutputResolutions = { j["output_resolution"].get<size_t>() };
    }
    if (C.OutputFiles.empty() && !j.contains("output_resolution"))
        C.OutputResolutions.clear();
    Get(j, "output_points", C.OutputPoints, false);
    if (Strict && C.OutputFiles.empty() && C.OutputPoints.empty())
        throw std::runtime_error("Missing required field \"output_file\" (or \"output_points\").");

    if (C.OutputFiles.size() != C.OutputResolutions.size())
        throw std::runtime_error("The number of output files does not match the number of output resolutions.");
    if (Strict)
        C.Validate();
    return C;
}


ifs::Config3D ifs::Config3D::Load(const std::string& Path, bool Strict)
{
    std::ifstream Stream(fs::u8path(Path));
    if (!Stream.is_open())
        throw std::runtime_error("Cannot open configuration file " + Path + '.');
    std::stringstream ss;
    ss << Stream.rdbuf();
    fs::path Dir = fs::absolute(fs::u8path(Path)).parent_path();
    return FromJSONString(ss.str(), Dir.u8string(), Strict);
}


void ifs::Config3D::Validate() const
{
    if (InputMesh.empty())
        throw std::runtime_error("No input mesh.");
    if (NumParticles < 1)
        throw std::runtime_error("The number of particles must be positive.");
    if (NumIterations < 1)
        throw std::runtime_error("The number of iterations must be positive.");
    if (ManualAttractors())
    {
        for (int t : Attractors)
            if (t < 0)
                throw std::runtime_error("Attractor triangles must be non-negative.");
    }
    else
    {
        if (SourceTri < 0)
            throw std::runtime_error("The source triangle must be non-negative.");
        if (NumAttractors < 1)
            throw std::runtime_error("At least one attractor is required.");
        if (!(PatternScale > 0))
            throw std::runtime_error("The pattern scale must be positive.");
    }
    if (!(HeatTimeScale > 0))
        throw std::runtime_error("The heat time scale must be positive.");
    if (OutputFiles.size() != OutputResolutions.size())
        throw std::runtime_error("The number of output files does not match the number of output resolutions.");
    for (size_t r : OutputResolutions)
        if (r < 1 || r > 65536)
            throw std::runtime_error("Output resolutions must be in [1, 65536].");
    if (!OutputPoints.empty() && !ifs::IsPointCloudFormat(OutputPoints))
        throw std::runtime_error("Unsupported point cloud format for " + OutputPoints + " (use .ply, .obj or .xyz).");
}


std::string ifs::Config3D::ToJSONString() const
{
    // Ordered as in the sample files
    nlohmann::ordered_json j;
    j["input_mesh"] = InputMesh;
    j["num_parts"] = NumParticles;
    j["num_iters"] = NumIterations;
    if (ManualAttractors())
    {
        j["attractors"] = Attractors;
        if (SourceTri >= 0)
            j["source_tri"] = SourceTri;
    }
    else
    {
        j["source_tri"] = SourceTri;
        j["num_attractors"] = NumAttractors;
        j["pattern_scale"] = PatternScale;
        j["start_angle"] = StartAngle;
    }
    j["attraction_factor"] = AttractionFactor;
    j["simulation_type"] = ToString(SimType);
    j["geodesic_method"] = ToString(Method);
    if (Method == ifs::GeodesicMethod::HEAT)
        j["heat_time_scale"] = HeatTimeScale;
    if (AccumulateFrom >= 0)
        j["accumulate_from"] = AccumulateFrom;
    j["seed"] = Seed;
    j["backend"] = ToString(Backend);
    if (!OutputFiles.empty())
    {
        j["output_file"] = OutputFiles;
        j["output_resolution"] = OutputResolutions;
    }
    if (!OutputPoints.empty())
        j["output_points"] = OutputPoints;
    return j.dump(4);
}


void ifs::Config3D::Save(const std::string& Path) const
{
    std::ofstream Stream(fs::u8path(Path));
    if (!Stream.is_open())
        throw std::runtime_error("Cannot write " + Path + '.');
    Stream << ToJSONString() << '\n';
    if (!Stream)
        throw std::runtime_error("Cannot write " + Path + '.');
}
