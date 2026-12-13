/**
 * @file        simulation3d.hpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-02-04
 */
#pragma once

#include <ifs/3d/ifs3d.hpp>
#include <ifs/3d/particle.hpp>
#include <ifs/gpu/opencl.hpp>
#include <ifs/utils/utils.hpp>

#include <array>
#include <memory>
#include <vector>


namespace ifs
{

namespace gpu { class Sim3DDevice; }

class Simulation3D
{
public:
    // Number of movements ended with each ifs::MoveStatus (indexed by its value)
    using MoveStats = std::array<long long, 5>;

private:
    const ifs::IFS3D& m_Sys;
    // Host copy of the particles and random states. With the OpenCL backend, the
    // device holds the current state and the host copy is refreshed on demand.
    mutable std::vector<ifs::Particle> m_Parts;
    mutable std::vector<Eigen::Vector<unsigned int, Eigen::Dynamic>> m_States;
    ifs::SimulationType m_SimType;
    // Number of steps applied so far (rules depending on history need it)
    long long m_Step;
    MoveStats m_Stats;

    ifs::Backend m_Backend;
    std::unique_ptr<ifs::gpu::Sim3DDevice> m_Device;
    mutable bool m_HostValid = true;

    void ApplyStepsCPU(int NSteps);
    void ApplyStepsGPU(int NSteps);

public:
    /**
     * @param Backend   Where the particles are simulated: CPU (default), OPENCL, or
     *                  AUTO (an OpenCL GPU if available). Both backends follow the same
     *                  random choices and agree up to floating point rounding.
     */
    Simulation3D(const ifs::IFS3D& Sys,
                 int NumParticles,
                 ifs::SimulationType SimType,
                 int Seed = 0,
                 ifs::Backend Backend = ifs::Backend::CPU);
    // Copies run on the CPU
    Simulation3D(const ifs::Simulation3D& Sim);
    Simulation3D(ifs::Simulation3D&& Sim) noexcept;
    ~Simulation3D();

    // Backend actually used (CPU or OPENCL)
    ifs::Backend GetBackend() const { return m_Backend; }

    int NumParticles() const { return (int)m_Parts.size(); }
    // Refreshes the host copy of the particles if the device has newer data.
    // Not thread safe: call it before reading particles from multiple threads.
    void SyncHost() const;
    const ifs::Particle& GetParticle(int i) const
    {
        if (!m_HostValid)
            SyncHost();
        return m_Parts[i];
    }
    const ifs::IFS3D& GetSystem() const { return m_Sys; }
    long long NumStepsApplied() const { return m_Step; }

    Eigen::MatrixXd GetPositions() const;
    Eigen::MatrixXd GetBaryCoords() const;
    Eigen::VectorXi GetTriangles() const;

    void ApplyStep();
    void ApplySteps(int NSteps);

    // Statistics of the movements performed so far
    const MoveStats& GetMoveStats() const { return m_Stats; }
    long long NumIrregularMoves() const;

    // Device data (nullptr on the CPU backend); used by the texture accumulator
    ifs::gpu::Sim3DDevice* Device() const { return m_Device.get(); }
};

} // namespace ifs
