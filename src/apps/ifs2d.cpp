/**
 * @file        ifs2d.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#include <ifs/2d/ifs2d.hpp>
#include <ifs/2d/simulation2d.hpp>
#include <ifs/utils/utils.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cctype>
#include <iostream>
#include <fstream>
#include <sstream>
#include <chrono>
#include <filesystem>
#include <memory>


struct {
    std::string OutFile = "";
    int ImgSize = 1024;
    int NumParticles = 10000;
    int NumIterations = 100;
    ifs::SimulationType SimType;
    ifs::Backend Backend = ifs::Backend::AUTO;
} JSONArgs;


void ParseArgs(const std::string& Filename,
               Eigen::MatrixXd& Displacers,
               double& Attraction)
{
    std::ifstream Stream(Filename);
    nlohmann::json j = nlohmann::json::parse(Stream);

    if (!j.contains("attraction_factor"))
    {
        std::stringstream ss;
        ss << Filename << " does not specify property \"attraction_factor\"";
        throw std::runtime_error(ss.str());
    }
    Attraction = j["attraction_factor"];

    if (!j.contains("displacements"))
    {
        if (!j.contains("directions"))
        {
            std::stringstream ss;
            ss << Filename << " does not specify at least one between ";
            ss << "\"displacements\" and \"directions\"";
            throw std::runtime_error(ss.str());
        }
        Displacers.resize(j["directions"].size(), 2);
        for (int i = 0; i < j["directions"].size(); ++i)
        {
            Displacers(i, 0) = std::cos(j["directions"][i].get<double>() * ifs::PI / 180.0);
            Displacers(i, 1) = std::sin(j["directions"][i].get<double>() * ifs::PI / 180.0);
        }

        if (!j.contains("velocities"))
        {
            std::cerr << "WARNING: " << Filename << " defines \"directions\", ";
            std::cerr << "but not \"velocities\". Implicitly assuming uniform velocity of 1.";
            std::cerr << std::endl;
        }
        else
        {
            if (j["velocities"].size() == 1)
                Displacers = Displacers.array() * j["velocities"];
            else if (j["velocities"].size() == Displacers.rows())
            {
                for (int i = 0; i < Displacers.rows(); ++i)
                    Displacers.row(i) *= j["velocities"][i].get<double>();
            }
            else
            {
                std::stringstream ss;
                ss << Filename << " specifies a list of \"velocities\" that does not ";
                ss << "match the list of \"directions\".";
                throw std::runtime_error(ss.str());
            }
        }
    }
    else
    {
        Displacers.resize(j["displacements"].size(), 2);
        for (int i = 0; i < Displacers.rows(); ++i)
        {
            if (j["displacements"][i].size() != 2)
            {
                std::stringstream ss;
                ss << Filename << " specifies a vector in \"displacements\" whose size is not 2.";
                throw std::runtime_error(ss.str());
            }
            Displacers(i, 0) = j["displacements"][i][0].get<double>();
            Displacers(i, 1) = j["displacements"][i][1].get<double>();
        }
    }

    JSONArgs.SimType = ifs::SimulationType::REGULAR;
    if (j.contains("simulation_type"))
    {
        std::string SimTypeStr = j["simulation_type"];
        std::transform(SimTypeStr.begin(), 
                       SimTypeStr.end(), 
                       SimTypeStr.begin(), 
                       [] (unsigned char c) { return (char)std::tolower(c); });
        if (SimTypeStr == "regular")
            JSONArgs.SimType = ifs::SimulationType::REGULAR;
        else if (SimTypeStr == "no_duplicate")
            JSONArgs.SimType = ifs::SimulationType::NO_DUPLICATE;
        else if (SimTypeStr == "avoid_opposite")
            JSONArgs.SimType = ifs::SimulationType::AVOID_OPPOSITE;
        else
        {
            std::stringstream ss;
            ss << "JSON file specifies an invalid simulation type.";
            throw std::runtime_error(ss.str());
        }
    }

    if (j.contains("output"))
        JSONArgs.OutFile = j["output"];
    else
    {
        std::filesystem::path FPath(Filename);
        JSONArgs.OutFile = FPath.filename().replace_extension(".png").string();
    }
    if (j.contains("resolution"))
        JSONArgs.ImgSize = j["resolution"];
    if (j.contains("particles"))
        JSONArgs.NumParticles = j["particles"];
    if (j.contains("iterations"))
        JSONArgs.NumIterations = j["iterations"];
    if (j.contains("backend"))
        JSONArgs.Backend = ifs::ParseBackend(j["backend"].get<std::string>());
}

std::chrono::system_clock::time_point AppStart;

void StartTimer()
{
    AppStart = std::chrono::system_clock::now();
}

double StopTimer()
{
    auto AppEnd = std::chrono::system_clock::now();
    auto ETA = AppEnd - AppStart;
    size_t ETAms = std::chrono::duration_cast<std::chrono::milliseconds>(ETA).count();
    return 1.0e-3 * ETAms;
}


int main(int argc, const char* const argv[])
{
    if (argc < 2)
    {
        std::cerr << "No input JSON file given." << std::endl;
        return EXIT_FAILURE;
    }


    // Parse input JSON
    Eigen::MatrixXd Displacers;
    double Attraction;
    try
    {
        ParseArgs(argv[1], Displacers, Attraction);
    }
    catch (std::exception& e)
    {
        std::cerr << e.what() << std::endl;
        return EXIT_FAILURE;
    }
    std::cout << "Parsed input JSON file." << std::endl;

    // Create IFS
    ifs::IFS2D System(Displacers, Attraction);
    std::cout << "System initialized." << std::endl;

    // Create simulation
    std::unique_ptr<ifs::Simulation2D> SimPtr;
    try
    {
        SimPtr = std::make_unique<ifs::Simulation2D>(System, JSONArgs.NumParticles, JSONArgs.SimType, 0, JSONArgs.Backend);
    }
    catch (const std::exception& e)
    {
        std::cerr << e.what() << std::endl;
        return EXIT_FAILURE;
    }
    ifs::Simulation2D& Sim = *SimPtr;
    std::cout << "Simulation initialized (" << (Sim.GetBackend() == ifs::Backend::OPENCL
                                                  ? "OpenCL: " + ifs::gpu::DeviceDescription()
                                                  : std::string("CPU")) << ")." << std::endl;

    // Simulate
    StartTimer();
    Sim.ApplySteps(JSONArgs.NumIterations);
    double ETA = StopTimer();

    std::cout << "Simulation done." << std::endl;
    std::cout << "  Num. particles:  " << JSONArgs.NumParticles << std::endl;
    std::cout << "  Num. iterations: " << JSONArgs.NumIterations << std::endl;
    std::cout << "  Elapsed time:    " << ETA << " seconds" << std::endl;

    // Export
    Sim.AsImage(JSONArgs.ImgSize).Export(JSONArgs.OutFile);
    std::cout << "Image exported to " << JSONArgs.OutFile << '.' << std::endl;

    return EXIT_SUCCESS;
}