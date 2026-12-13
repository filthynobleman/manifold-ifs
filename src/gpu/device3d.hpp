/**
 * @file        device3d.hpp
 *
 * @brief       Device-side data of the 3D simulation and of the texture accumulator.
 *              Internal: only compiled with OpenCL support.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#pragma once

#include "cl_internal.hpp"

#include <ifs/3d/ifs3d.hpp>
#include <ifs/3d/particle.hpp>

#include <array>
#include <vector>


namespace ifs
{
namespace gpu
{

// Mesh, attractor maps and particles of a Simulation3D
class Sim3DDevice
{
public:
    detail::Context& C;
    const int NParts;
    const int NAttr;
    const int NV;
    const int NF;

    // Particles
    detail::Buffer Tri, Pos, States0, States1, Irregular;
    // Mesh
    detail::Buffer T, TT, EC, ES, EL, BG, J;
    // Attractor maps, one after another
    detail::Buffer D, UV, U2B, VA;

    detail::Kernel StepKernel;
    detail::Kernel PosKernel;

    Sim3DDevice(detail::Context& Ctx, const ifs::IFS3D& Sys, int NumParticles);

    void Upload(const std::vector<ifs::Particle>& Parts,
                const std::vector<unsigned int>& S0,
                const std::vector<unsigned int>& S1);
    void Download(std::vector<ifs::Particle>& Parts,
                  std::vector<unsigned int>& S0,
                  std::vector<unsigned int>& S1) const;

    // One iteration of the chaos game; returns the number of moves ended with each
    // status other than OK (ifs::MoveStatus 1..4)
    std::array<unsigned int, 4> Step(long long k, int SimType, double Contraction);

    // #particles x 3 positions in space
    Eigen::MatrixXd Positions();
};

// UV data and textures of a TextureAccumulator
class TexDevice
{
public:
    detail::Context& C;
    detail::Buffer TUV;
    std::vector<detail::Buffer> PixUV;
    std::vector<detail::Buffer> Buf;
    detail::Kernel SplatKernel;

    TexDevice(detail::Context& Ctx,
              const Eigen::MatrixXi& UVTris,
              const std::vector<Eigen::MatrixXd>& PixelUV,
              const std::vector<size_t>& Sizes);

    void Upload(const std::vector<std::vector<unsigned char>>& Host);
    void Download(std::vector<std::vector<unsigned char>>& Host) const;
    void Splat(const Sim3DDevice& Sim, const std::vector<size_t>& Sizes);
};

} // namespace gpu
} // namespace ifs
