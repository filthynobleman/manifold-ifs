/**
 * @file        device2d.hpp
 *
 * @brief       Device-side data of the 2D simulation. Internal: only compiled with OpenCL.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#pragma once

#include "cl_internal.hpp"

#include <ifs/2d/ifs2d.hpp>


namespace ifs
{
namespace gpu
{

class Sim2DDevice
{
public:
    detail::Context& C;
    const int NParts;
    const int NDisp;
    const double Attraction;
    detail::Buffer Pos, States, Disp;
    detail::Kernel StepKernel;

    Sim2DDevice(detail::Context& Ctx, const ifs::IFS2D& Sys, int NumParticles);
    void Upload(const Eigen::MatrixXd& P, const Eigen::Vector<unsigned int, Eigen::Dynamic>& S);
    void Download(Eigen::MatrixXd& P, Eigen::Vector<unsigned int, Eigen::Dynamic>& S) const;
    void Steps(int NumSteps, int SimType);
};

} // namespace gpu
} // namespace ifs
