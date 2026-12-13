/**
 * @file        device3d.cpp
 *
 * @brief       Device-side data of the 3D simulation and of the texture accumulator.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#include "device3d.hpp"

#include <stdexcept>


namespace
{

using ifs::gpu::detail::Buffer;
using ifs::gpu::detail::Context;

template <typename T>
Buffer Make(Context& C, const std::vector<T>& v, cl_mem_flags Flags = CL_MEM_READ_ONLY)
{
    return Buffer(C, v.size() * sizeof(T), v.data(), Flags);
}

// Row-major copy of a dense integer matrix
std::vector<cl_int> Flatten(const Eigen::MatrixXi& A)
{
    std::vector<cl_int> v((size_t)A.rows() * A.cols());
    for (Eigen::Index i = 0; i < A.rows(); ++i)
        for (Eigen::Index j = 0; j < A.cols(); ++j)
            v[(size_t)i * A.cols() + j] = (cl_int)A(i, j);
    return v;
}

std::vector<double> Flatten(const Eigen::MatrixXd& A)
{
    std::vector<double> v((size_t)A.rows() * A.cols());
    for (Eigen::Index i = 0; i < A.rows(); ++i)
        for (Eigen::Index j = 0; j < A.cols(); ++j)
            v[(size_t)i * A.cols() + j] = A(i, j);
    return v;
}

} // anonymous namespace


ifs::gpu::Sim3DDevice::Sim3DDevice(detail::Context& Ctx, const ifs::IFS3D& Sys, int NumParticles)
    : C(Ctx),
      NParts(NumParticles),
      NAttr(Sys.NumAttractors()),
      NV(Sys.GetMesh().NumVertices()),
      NF(Sys.GetMesh().NumTriangles())
{
    const ifs::Mesh& M = Sys.GetMesh();

    // Mesh
    T = Make(C, Flatten(M.Triangles()));
    TT = Make(C, Flatten(M.TriTriAdj()));
    EC = Make(C, Flatten(M.EdgeCross()));
    std::vector<cl_char> Same((size_t)NF * 3);
    for (int t = 0; t < NF; ++t)
        for (int j = 0; j < 3; ++j)
            Same[3 * (size_t)t + j] = M.EdgeSameDirection(t, j) ? 1 : 0;
    ES = Make(C, Same);
    EL = Make(C, Flatten(M.EdgeLengths()));
    std::vector<double> Grad((size_t)NF * 9), Jac((size_t)NF * 9);
    for (int t = 0; t < NF; ++t)
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
            {
                Grad[9 * (size_t)t + 3 * r + c] = M.BaryGradient(t)(r, c);
                Jac[9 * (size_t)t + 3 * r + c] = M.Jacobian(t)(r, c);
            }
    BG = Make(C, Grad);
    J = Make(C, Jac);

    // Attractor maps
    std::vector<double> Dist((size_t)NAttr * NV), Coords((size_t)NAttr * NV * 2), Map((size_t)NAttr * NF * 6);
    std::vector<cl_char> Valid((size_t)NAttr * NF);
    for (int a = 0; a < NAttr; ++a)
    {
        const ifs::ExpMapUV& A = Sys.GetAttractor(a);
        for (int v = 0; v < NV; ++v)
        {
            Dist[(size_t)a * NV + v] = A.GetDistance(v);
            Coords[((size_t)a * NV + v) * 2] = A.GetUV()(v, 0);
            Coords[((size_t)a * NV + v) * 2 + 1] = A.GetUV()(v, 1);
        }
        for (int t = 0; t < NF; ++t)
        {
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 2; ++c)
                    Map[((size_t)a * NF + t) * 6 + 2 * r + c] = A.UVToBary(t)(r, c);
            Valid[(size_t)a * NF + t] = A.IsValid(t) ? 1 : 0;
        }
    }
    D = Make(C, Dist);
    UV = Make(C, Coords);
    U2B = Make(C, Map);
    VA = Make(C, Valid);

    // Particles
    Tri = Buffer(C, (size_t)NParts * sizeof(cl_int));
    Pos = Buffer(C, (size_t)NParts * 3 * sizeof(double));
    States0 = Buffer(C, (size_t)NParts * sizeof(cl_uint));
    States1 = Buffer(C, (size_t)NParts * sizeof(cl_uint));
    Irregular = Buffer(C, 4 * sizeof(cl_uint));

    StepKernel = detail::Kernel(C, "Sim3DStep");
    PosKernel = detail::Kernel(C, "Positions3D");
}


void ifs::gpu::Sim3DDevice::Upload(const std::vector<ifs::Particle>& Parts,
                                   const std::vector<unsigned int>& S0,
                                   const std::vector<unsigned int>& S1)
{
    std::vector<cl_int> t(NParts);
    std::vector<double> p((size_t)NParts * 3);
    for (int i = 0; i < NParts; ++i)
    {
        t[i] = Parts[i].GetTriangle();
        for (int j = 0; j < 3; ++j)
            p[3 * (size_t)i + j] = Parts[i].Position()[j];
    }
    Tri.Write(C, t.data(), t.size() * sizeof(cl_int));
    Pos.Write(C, p.data(), p.size() * sizeof(double));
    States0.Write(C, S0.data(), S0.size() * sizeof(cl_uint));
    States1.Write(C, S1.data(), S1.size() * sizeof(cl_uint));
}


void ifs::gpu::Sim3DDevice::Download(std::vector<ifs::Particle>& Parts,
                                     std::vector<unsigned int>& S0,
                                     std::vector<unsigned int>& S1) const
{
    std::vector<cl_int> t(NParts);
    std::vector<double> p((size_t)NParts * 3);
    Tri.Read(C, t.data(), t.size() * sizeof(cl_int));
    Pos.Read(C, p.data(), p.size() * sizeof(double));
    S0.resize(NParts);
    S1.resize(NParts);
    States0.Read(C, S0.data(), S0.size() * sizeof(cl_uint));
    States1.Read(C, S1.data(), S1.size() * sizeof(cl_uint));
    for (int i = 0; i < NParts; ++i)
        Parts[i] = ifs::Particle::Raw(t[i], Eigen::Vector3d(p[3 * (size_t)i], p[3 * (size_t)i + 1], p[3 * (size_t)i + 2]));
}


std::array<unsigned int, 4> ifs::gpu::Sim3DDevice::Step(long long k, int SimType, double Contraction)
{
    const cl_uint Zero[4] = { 0, 0, 0, 0 };
    Irregular.Write(C, Zero, sizeof(Zero));
    const cl_int np = NParts, na = NAttr, st = SimType, nv = NV, nf = NF;
    const cl_long kk = (cl_long)k;
    StepKernel.Args(Tri, Pos, States0, States1, Irregular, np, na, st, kk, Contraction,
                    T, TT, EC, ES, EL, BG, nv, nf, D, UV, U2B, VA);
    StepKernel.Run(C, (size_t)NParts);
    std::array<unsigned int, 4> Res{};
    cl_uint Counts[4];
    Irregular.Read(C, Counts, sizeof(Counts));
    for (int s = 0; s < 4; ++s)
        Res[s] = Counts[s];
    return Res;
}


Eigen::MatrixXd ifs::gpu::Sim3DDevice::Positions()
{
    Buffer Out(C, (size_t)NParts * 3 * sizeof(double), nullptr, CL_MEM_WRITE_ONLY);
    const cl_int np = NParts;
    PosKernel.Args(Tri, Pos, J, Out, np);
    PosKernel.Run(C, (size_t)NParts);
    std::vector<double> p((size_t)NParts * 3);
    Out.Read(C, p.data(), p.size() * sizeof(double));
    Eigen::MatrixXd P(NParts, 3);
    for (int i = 0; i < NParts; ++i)
        for (int j = 0; j < 3; ++j)
            P(i, j) = p[3 * (size_t)i + j];
    return P;
}


ifs::gpu::TexDevice::TexDevice(detail::Context& Ctx,
                               const Eigen::MatrixXi& UVTris,
                               const std::vector<Eigen::MatrixXd>& PixelUV,
                               const std::vector<size_t>& Sizes)
    : C(Ctx)
{
    TUV = Make(C, Flatten(UVTris));
    for (size_t r = 0; r < Sizes.size(); ++r)
    {
        PixUV.push_back(Make(C, Flatten(PixelUV[r])));
        Buf.emplace_back(C, Sizes[r] * Sizes[r]);
    }
    SplatKernel = detail::Kernel(C, "Splat");
}

void ifs::gpu::TexDevice::Upload(const std::vector<std::vector<unsigned char>>& Host)
{
    for (size_t r = 0; r < Buf.size(); ++r)
        Buf[r].Write(C, Host[r].data(), Host[r].size());
}

void ifs::gpu::TexDevice::Download(std::vector<std::vector<unsigned char>>& Host) const
{
    for (size_t r = 0; r < Buf.size(); ++r)
        Buf[r].Read(C, Host[r].data(), Host[r].size());
}

void ifs::gpu::TexDevice::Splat(const Sim3DDevice& Sim, const std::vector<size_t>& Sizes)
{
    if (&Sim.C != &C)
        throw std::runtime_error("The simulation and the texture use different OpenCL contexts.");
    const cl_int np = Sim.NParts;
    for (size_t r = 0; r < Buf.size(); ++r)
    {
        const cl_int Size = (cl_int)Sizes[r];
        SplatKernel.Args(Sim.Tri, Sim.Pos, TUV, PixUV[r], Buf[r], Size, np);
        SplatKernel.Run(C, (size_t)Sim.NParts);
    }
}
