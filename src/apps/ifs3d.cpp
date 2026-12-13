/**
 * @file        ifs3d.cpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-02-03
 */
#include <ifs/3d/particle.hpp>
#include <ifs/3d/simulation3d.hpp>
#include <ifs/3d/geodesics.hpp>
#include <ifs/utils/utils.hpp>
#include <ifs/utils/io.hpp>
#include <ifs/utils/baker.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace fs = std::filesystem;


namespace
{

// Input paths are looked up relative to the working directory first (as before),
// then relative to the folder containing the configuration file.
std::string ResolveInput(const std::string& Path, const fs::path& ConfigDir)
{
    fs::path p(Path);
    if (p.is_absolute() || fs::exists(p))
        return p.string();
    fs::path q = ConfigDir / p;
    if (fs::exists(q))
        return q.string();
    return p.string();
}

class Timer
{
    std::chrono::steady_clock::time_point m_Start = std::chrono::steady_clock::now();
public:
    double Seconds() const
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - m_Start).count();
    }
};

} // anonymous namespace


int main(int argc, const char* const argv[])
{
    if (argc < 2)
    {
        std::cerr << "Usage: " << argv[0] << " <config.json>" << std::endl;
        return EXIT_FAILURE;
    }

    std::ifstream Stream(argv[1]);
    if (!Stream.is_open())
    {
        std::cerr << "Cannot open configuration file " << argv[1] << '.' << std::endl;
        return EXIT_FAILURE;
    }
    nlohmann::json j;
    try
    {
        j = nlohmann::json::parse(Stream);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Cannot parse " << argv[1] << ": " << e.what() << std::endl;
        return EXIT_FAILURE;
    }
    Stream.close();
    const fs::path ConfigDir = fs::absolute(fs::path(argv[1])).parent_path();

    if (!j.contains("input_mesh"))
    {
        std::cerr << "JSON file does not specify the input mesh." << std::endl;
        return EXIT_FAILURE;
    }
    std::string MeshFile = ResolveInput(j["input_mesh"].get<std::string>(), ConfigDir);
    if (!j.contains("source_tri"))
    {
        std::cerr << "JSON file does not specify a source triangle." << std::endl;
        return EXIT_FAILURE;
    }

    if (!j.contains("num_parts"))
    {
        std::cerr << "JSON file does not specify the number of particles." << std::endl;
        return EXIT_FAILURE;
    }
    int NParts = j["num_parts"];
    if (!j.contains("num_iters"))
    {
        std::cerr << "JSON file does not specify the number of iterations." << std::endl;
        return EXIT_FAILURE;
    }
    int NIters = j["num_iters"];

    int SrcTri = j["source_tri"];
    int NVerts = 3;
    if (j.contains("num_attractors"))
        NVerts = j["num_attractors"];
    double Scale = 1;
    if (j.contains("pattern_scale"))
        Scale = j["pattern_scale"];
    double AttrFac = 1.0 / 3.0;
    if (j.contains("attraction_factor"))
        AttrFac = j["attraction_factor"];
    ifs::SimulationType SimType = ifs::SimulationType::REGULAR;
    if (j.contains("simulation_type"))
    {
        std::string SimTypeStr = j["simulation_type"];
        std::transform(SimTypeStr.begin(),
                       SimTypeStr.end(),
                       SimTypeStr.begin(),
                       [] (unsigned char c) { return (char)std::tolower(c); });
        if (SimTypeStr == "regular")
            SimType = ifs::SimulationType::REGULAR;
        else if (SimTypeStr == "no_duplicate")
            SimType = ifs::SimulationType::NO_DUPLICATE;
        else if (SimTypeStr == "avoid_neighbor")
            SimType = ifs::SimulationType::AVOID_NEIGHBOR;
        else if (SimTypeStr == "avoid_opposite")
            SimType = ifs::SimulationType::AVOID_OPPOSITE;
        else
        {
            std::cerr << "JSON file specifies an invalid simulation type." << std::endl;
            return EXIT_FAILURE;
        }
    }

    // Geodesic method
    ifs::GeodesicMethod Method = ifs::GeodesicMethod::EXACT;
    if (j.contains("geodesic_method"))
    {
        try
        {
            Method = ifs::ParseGeodesicMethod(j["geodesic_method"].get<std::string>());
        }
        catch (const std::exception& e)
        {
            std::cerr << e.what() << std::endl;
            return EXIT_FAILURE;
        }
    }
    double HeatTimeScale = 1.0;
    if (j.contains("heat_time_scale"))
        HeatTimeScale = j["heat_time_scale"];

    // Iteration from which particles are splatted into the textures at every step.
    // By default only the final positions are baked (original behavior).
    int AccumFrom = NIters;
    if (j.contains("accumulate_from"))
        AccumFrom = std::max(0, std::min(NIters, j["accumulate_from"].get<int>()));
    int Seed = 0;
    if (j.contains("seed"))
        Seed = j["seed"];

    if (!j.contains("output_file"))
    {
        std::cerr << "JSON file does not specify the output filename." << std::endl;
        return EXIT_FAILURE;
    }
    std::vector<std::string> OutFile;
    if (!j["output_file"].is_array())
        OutFile.emplace_back(j["output_file"]);
    else
        OutFile = j["output_file"].get<std::vector<std::string>>();
    std::vector<size_t> OutRes = { 4096 };
    if (j.contains("output_resolution"))
    {
        if (!j["output_resolution"].is_array())
            OutRes[0] = j["output_resolution"];
        else
        {
            OutRes.clear();
            for (size_t i = 0; i < j["output_resolution"].size(); ++i)
                OutRes.emplace_back(j["output_resolution"][i]);
        }
    }
    if (OutFile.size() != OutRes.size())
    {
        std::cerr << "The number of output files does not match the number of output resolutions." << std::endl;
        return EXIT_FAILURE;
    }

    try
    {
        Timer T;
        ifs::Mesh M(MeshFile);
        std::cout << "Loaded " << MeshFile << " (" << M.NumVertices() << " vertices, "
                  << M.NumTriangles() << " triangles) in " << T.Seconds() << " s." << std::endl;
        if (M.NumNonManifoldEdges() > 0)
            std::cout << "  Warning: " << M.NumNonManifoldEdges()
                      << " non-manifold edges are treated as boundaries." << std::endl;

        T = Timer();
        ifs::IFS3D Sys(M, SrcTri, NVerts, Scale, AttrFac, Method, HeatTimeScale);
        std::cout << "Computed " << Sys.NumAttractors() << " attractor maps (" << ifs::ToString(Method)
                  << " geodesics) in " << T.Seconds() << " s." << std::endl;

        ifs::Simulation3D Sim(Sys, NParts, SimType, Seed);
        ifs::TextureAccumulator Acc(M, OutRes);

        T = Timer();
        int Report = std::max(1, NIters / 10);
        for (int k = 0; k < NIters; ++k)
        {
            Sim.ApplyStep();
            if (k + 1 > AccumFrom && k + 1 < NIters)
                Acc.Splat(Sim);
            if ((k + 1) % Report == 0 || k + 1 == NIters)
                std::cout << "  Iteration " << (k + 1) << '/' << NIters
                          << " (" << T.Seconds() << " s)" << std::endl;
        }
        Acc.Splat(Sim);
        std::cout << "Simulated " << NParts << " particles for " << NIters << " iterations in "
                  << T.Seconds() << " s." << std::endl;

        const auto& Stats = Sim.GetMoveStats();
        if (Sim.NumIrregularMoves() > 0)
        {
            std::cout << "  Moves ended early:";
            for (int s = 1; s < (int)Stats.size(); ++s)
                if (Stats[s] > 0)
                    std::cout << ' ' << ifs::ToString((ifs::MoveStatus)s) << '=' << Stats[s];
            std::cout << " (out of " << (long long)NParts * NIters << ")" << std::endl;
        }

        for (size_t i = 0; i < OutFile.size(); ++i)
        {
            if (!Acc.GetImage(i).Export(OutFile[i]))
                std::cerr << "Cannot write " << OutFile[i] << '.' << std::endl;
            else
                std::cout << "Texture exported to " << OutFile[i] << '.' << std::endl;
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << std::endl;
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
