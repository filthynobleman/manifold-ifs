/**
 * @file        sierpinski.cpp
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

#include <iostream>
#include <chrono>


struct {
    std::string OutFile = "./sierpinski.png";
    int ImgSize = 1024;
    int NumParticles = 10000;
    int NumIterations = 100;
} CLIArgs;


void ParseArgs(int argc, const char* const argv[])
{
    for (int i = 1; i < argc; ++i)
    {
        std::string Argvi = argv[i];
        if (Argvi == "-o")
        {
            CLIArgs.OutFile = argv[++i];
            continue;
        }
        if (Argvi == "-s")
        {
            CLIArgs.ImgSize = std::stoi(argv[++i]);
            continue;
        }
        if (Argvi == "-p")
        {
            CLIArgs.NumParticles = std::stoi(argv[++i]);
            continue;
        }
        if (Argvi == "-i")
        {
            CLIArgs.NumIterations = std::stoi(argv[++i]);
            continue;
        }
    }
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
    // Command line arguments
    ParseArgs(argc, argv);

    
    // Compute displacers
    Eigen::MatrixXd Displacers;
    Displacers.setZero(3, 2);
    for (int i = 0; i < 3; ++i)
    {
        double t = i * 2.0 * ifs::PI / 3.0;
        Displacers(i, 0) = std::sin(t);
        Displacers(i, 1) = std::cos(t);
    }
    std::cout << "Displacers created." << std::endl;

    // Create IFS
    ifs::IFS2D System(Displacers, 0.5);
    std::cout << "System initialized." << std::endl;

    // Create simulation
    ifs::Simulation2D Sim(System, CLIArgs.NumParticles, ifs::SimulationType::REGULAR);
    std::cout << "Simulation initialized." << std::endl;

    // Simulate
    StartTimer();
    Sim.ApplySteps(CLIArgs.NumIterations);
    double ETA = StopTimer();
    std::cout << "Simulation done." << std::endl;
    std::cout << "  Num. particles:  " << CLIArgs.NumParticles << std::endl;
    std::cout << "  Num. iterations: " << CLIArgs.NumIterations << std::endl;
    std::cout << "  Elapsed time:    " << ETA << " seconds" << std::endl;

    // Export
    Sim.AsImage(CLIArgs.ImgSize).Export(CLIArgs.OutFile);
    std::cout << "Image exported to " << CLIArgs.OutFile << '.' << std::endl;

    return EXIT_SUCCESS;
}