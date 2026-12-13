/**
 * @file        ifs3d.cpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-02-03
 */
#include <ifs/3d/config3d.hpp>
#include <ifs/3d/pointcloud.hpp>
#include <ifs/3d/particle.hpp>
#include <ifs/3d/simulation3d.hpp>
#include <ifs/3d/geodesics.hpp>
#include <ifs/utils/utils.hpp>
#include <ifs/utils/io.hpp>
#include <ifs/utils/baker.hpp>

#include <algorithm>
#include <chrono>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>


namespace
{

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
        std::cerr << "Usage: " << argv[0] << " <config.json>\n"
                  << "       " << argv[0] << " --devices    (lists the OpenCL devices)" << std::endl;
        return EXIT_FAILURE;
    }
    if (std::string(argv[1]) == "--devices")
    {
        if (!ifs::gpu::Compiled())
        {
            std::cout << "Built without OpenCL support." << std::endl;
            return EXIT_SUCCESS;
        }
        std::vector<std::string> Devs = ifs::gpu::ListDevices();
        if (Devs.empty())
            std::cout << "No OpenCL device found." << std::endl;
        for (const auto& d : Devs)
            std::cout << d << std::endl;
        std::cout << "Selected: " << ifs::gpu::DeviceDescription() << std::endl;
        return EXIT_SUCCESS;
    }

    ifs::Config3D Cfg;
    try
    {
        Cfg = ifs::Config3D::Load(argv[1]);
    }
    catch (const std::exception& e)
    {
        std::cerr << argv[1] << ": " << e.what() << std::endl;
        return EXIT_FAILURE;
    }

    try
    {
        Timer T;
        ifs::Mesh M(Cfg.InputMeshResolved);
        std::cout << "Loaded " << Cfg.InputMeshResolved << " (" << M.NumVertices() << " vertices, "
                  << M.NumTriangles() << " triangles) in " << T.Seconds() << " s." << std::endl;
        if (M.NumNonManifoldEdges() > 0)
            std::cout << "  Warning: " << M.NumNonManifoldEdges()
                      << " non-manifold edges are treated as boundaries." << std::endl;
        // Textures need a UV map; without one, only the point cloud (if any) is written
        const bool Bake = M.HasUV() && !Cfg.OutputFiles.empty();
        if (!M.HasUV() && !Cfg.OutputFiles.empty())
        {
            if (Cfg.OutputPoints.empty())
                throw std::runtime_error("The mesh has no UV map: textures cannot be baked. "
                                         "Set \"output_points\" to export the particles as a point cloud instead.");
            std::cout << "  Warning: the mesh has no UV map, textures will not be baked." << std::endl;
        }

        T = Timer();
        std::unique_ptr<ifs::IFS3D> Sys;
        if (Cfg.ManualAttractors())
            Sys = std::make_unique<ifs::IFS3D>(M, Cfg.Attractors, Cfg.AttractionFactor, Cfg.Method,
                                               Cfg.HeatTimeScale, Cfg.SourceTri);
        else
            Sys = std::make_unique<ifs::IFS3D>(M, Cfg.SourceTri, Cfg.NumAttractors, Cfg.PatternScale,
                                               Cfg.AttractionFactor, Cfg.Method, Cfg.HeatTimeScale,
                                               Cfg.StartAngle * ifs::PI / 180.0);
        std::cout << "Computed " << Sys->NumAttractors() << " attractor maps (" << ifs::ToString(Cfg.Method)
                  << " geodesics) in " << T.Seconds() << " s." << std::endl;

        const int NParts = Cfg.NumParticles;
        const int NIters = Cfg.NumIterations;
        const int AccumFrom = Cfg.AccumulationStart();
        ifs::Simulation3D Sim(*Sys, NParts, Cfg.SimType, Cfg.Seed, Cfg.Backend);
        if (Sim.GetBackend() == ifs::Backend::OPENCL)
            std::cout << "Simulating on OpenCL device: " << ifs::gpu::DeviceDescription() << std::endl;
        else
        {
            std::cout << "Simulating on the CPU";
            if (Cfg.Backend == ifs::Backend::AUTO && ifs::gpu::Compiled())
                std::cout << " (no usable OpenCL GPU; run with --devices for details)";
            std::cout << "." << std::endl;
        }
        std::unique_ptr<ifs::TextureAccumulator> Acc;
        if (Bake)
            Acc = std::make_unique<ifs::TextureAccumulator>(M, Cfg.OutputResolutions);

        T = Timer();
        int Report = std::max(1, NIters / 10);
        for (int k = 0; k < NIters; ++k)
        {
            Sim.ApplyStep();
            if (Acc && k + 1 > AccumFrom && k + 1 < NIters)
                Acc->Splat(Sim);
            if ((k + 1) % Report == 0 || k + 1 == NIters)
                std::cout << "  Iteration " << (k + 1) << '/' << NIters
                          << " (" << T.Seconds() << " s)" << std::endl;
        }
        if (Acc)
            Acc->Splat(Sim);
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

        for (size_t i = 0; Acc && i < Cfg.OutputFiles.size(); ++i)
        {
            if (!Acc->GetImage(i).Export(Cfg.OutputFiles[i]))
                std::cerr << "Cannot write " << Cfg.OutputFiles[i] << '.' << std::endl;
            else
                std::cout << "Texture exported to " << Cfg.OutputFiles[i] << '.' << std::endl;
        }
        if (!Cfg.OutputPoints.empty())
        {
            ifs::ExportPointCloud(Cfg.OutputPoints, Sim);
            std::cout << "Particles exported to " << Cfg.OutputPoints << '.' << std::endl;
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << std::endl;
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
