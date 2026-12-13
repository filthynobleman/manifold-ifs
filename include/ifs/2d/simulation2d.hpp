/**
 * @file        simulation2d.hpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#pragma once

#include <ifs/2d/ifs2d.hpp>
#include <ifs/utils/image.hpp>
#include <ifs/utils/utils.hpp>
#include <ifs/gpu/opencl.hpp>

#include <memory>

namespace ifs
{

namespace gpu { class Sim2DDevice; }
    
class Simulation2D
{
private:
    const ifs::IFS2D& m_Sys;
    // Host copy; with the OpenCL backend the device holds the current state
    mutable Eigen::MatrixXd m_Pos;
    mutable Eigen::Vector<unsigned int, Eigen::Dynamic> m_States;
    ifs::Backend m_Backend;
    std::unique_ptr<ifs::gpu::Sim2DDevice> m_Device;
    mutable bool m_HostValid = true;
    void SyncHost() const;
    ifs::SimulationType m_SimType;

public:
    Simulation2D(const ifs::IFS2D& System,
                 int NumParticles,
                 ifs::SimulationType SimType,
                 int Seed = 0,
                 ifs::Backend Backend = ifs::Backend::CPU);
    Simulation2D(const ifs::Simulation2D& Sim);
    Simulation2D(ifs::Simulation2D&& Sim);
    ~Simulation2D();

    // Backend actually used (CPU or OPENCL)
    ifs::Backend GetBackend() const { return m_Backend; }

    const Eigen::MatrixXd& GetPositions() const;

    void ApplyStep();
    void ApplySteps(int NumSteps);

    ifs::Image AsImage(int Size) const;
};

} // namespace ifs
