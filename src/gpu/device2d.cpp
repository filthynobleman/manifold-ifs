/**
 * @file        device2d.cpp
 *
 * @brief       Device-side data of the 2D simulation.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#include "device2d.hpp"

#include <vector>


ifs::gpu::Sim2DDevice::Sim2DDevice(detail::Context& Ctx, const ifs::IFS2D& Sys, int NumParticles)
    : C(Ctx), NParts(NumParticles), NDisp(Sys.NumDisplacers()), Attraction(Sys.GetAttraction())
{
    std::vector<double> d(2 * (size_t)NDisp);
    for (int a = 0; a < NDisp; ++a)
    {
        d[2 * (size_t)a] = Sys.GetDisplacer(a)[0];
        d[2 * (size_t)a + 1] = Sys.GetDisplacer(a)[1];
    }
    Disp = detail::Buffer(C, d.size() * sizeof(double), d.data(), CL_MEM_READ_ONLY);
    Pos = detail::Buffer(C, 2 * (size_t)NParts * sizeof(double));
    States = detail::Buffer(C, (size_t)NParts * sizeof(cl_uint));
    StepKernel = detail::Kernel(C, "Sim2DSteps");
}

void ifs::gpu::Sim2DDevice::Upload(const Eigen::MatrixXd& P, const Eigen::Vector<unsigned int, Eigen::Dynamic>& S)
{
    std::vector<double> p(2 * (size_t)NParts);
    for (int i = 0; i < NParts; ++i)
    {
        p[2 * (size_t)i] = P(i, 0);
        p[2 * (size_t)i + 1] = P(i, 1);
    }
    Pos.Write(C, p.data(), p.size() * sizeof(double));
    States.Write(C, S.data(), (size_t)NParts * sizeof(cl_uint));
}

void ifs::gpu::Sim2DDevice::Download(Eigen::MatrixXd& P, Eigen::Vector<unsigned int, Eigen::Dynamic>& S) const
{
    std::vector<double> p(2 * (size_t)NParts);
    Pos.Read(C, p.data(), p.size() * sizeof(double));
    S.resize(NParts);
    States.Read(C, S.data(), (size_t)NParts * sizeof(cl_uint));
    P.resize(NParts, 2);
    for (int i = 0; i < NParts; ++i)
    {
        P(i, 0) = p[2 * (size_t)i];
        P(i, 1) = p[2 * (size_t)i + 1];
    }
}

void ifs::gpu::Sim2DDevice::Steps(int NumSteps, int SimType)
{
    const cl_int np = NParts, nd = NDisp, st = SimType, ns = NumSteps;
    StepKernel.Args(Pos, States, Disp, np, nd, st, Attraction, ns);
    StepKernel.Run(C, (size_t)NParts);
    clFinish(C.Queue);
}
