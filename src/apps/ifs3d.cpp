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
#include <ifs/utils/utils.hpp>
#include <ifs/utils/io.hpp>
#include <ifs/utils/baker.hpp>

#include <nlohmann/json.hpp>

#include <iostream>
#include <fstream>

int main(int argc, const char* const argv[])
{
    if (argc < 2)
    {
        std::cerr << "No configuration file given." << std::endl;
        return EXIT_FAILURE;
    }

    std::ifstream Stream(argv[1]);
    nlohmann::json j = nlohmann::json::parse(Stream);
    Stream.close();

    if (!j.contains("input_mesh"))
    {
        std::cerr << "JSON file does not specify the input mesh." << std::endl;
        return EXIT_FAILURE;
    }
    std::string MeshFile = j["input_mesh"];
    if (!j.contains("source_tri"))
    {
        std::cerr << "JSON file does not specify a source traingle." << std::endl;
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
                       [] (char c) { return (char)std::tolower((int)c); });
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

    if (!j.contains("output_file"))
    {
        std::cerr << "JSON file does not specify the output filename." << std::endl;
        return EXIT_FAILURE;
    }
    std::vector<std::string> OutFile;
    if (!j["output_file"].is_array())
        OutFile.emplace_back(j["output_file"]);
    else
        OutFile = j["output_file"];
    std::vector<size_t> OutRes = { 4096 };
    if (j.contains("output_resolution"))
    {
        if (!j["output_resolution"].is_array())
            OutRes[0] = j["output_resolution"];
        else
        {
            OutRes.clear();
            for (int i = 0; i < j["output_resolution"].size(); ++i)
                OutRes.emplace_back(j["output_resolution"][i]);
        }
    }
    if (OutFile.size() != OutRes.size())
    {
        std::cerr << "The number of output files does not match the number of output resolutions." << std::endl;
        return EXIT_FAILURE;
    }
    double Decay = 1e-2;
    if (j.contains("decay"))
        Decay = j["decay"];

    // ifs::Mesh M("../samples/meshes/pocket.obj");
    // ifs::IFS3D Sys(M, 11231, 3, ?, 1/3);

    // ifs::Mesh M("../samples/meshes/icosphere.obj");
    // ifs::IFS3D Sys(M, 4877, 3, *, 1/3);

    // ifs::Mesh M("../samples/meshes/icosphere.obj");
    // ifs::IFS3D Sys(M, 3862, 5, *, 1/3);

    // ifs::Mesh M("../samples/meshes/cats.obj");
    // ifs::IFS3D Sys(M, 4622, 5, 3);
    // int n = 3;

    // ifs::Mesh M("../samples/meshes/goyle.obj");
    // ifs::IFS3D Sys(M, 622, 3, 1);

    ifs::Mesh M(MeshFile);
    ifs::IFS3D Sys(M, SrcTri, NVerts, Scale, AttrFac);

    ifs::Simulation3D Sim(Sys, NParts, SimType);
    try
    {
        Sim.ApplySteps(NIters);
    }
    catch(std::exception& e)
    {
        std::cerr << e.what() << std::endl;
    }


    for (int i = 0; i < OutFile.size(); ++i)
        ifs::BakeSimulationTexture(M, Sim, Decay * Scale, OutRes[i]).Export(OutFile[i]);



    return EXIT_SUCCESS;
}