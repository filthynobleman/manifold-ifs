/**
 * @file        baker.cpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-03-25
 */
#include <ifs/utils/baker.hpp>

#ifdef IFS_HAS_OPENCL
#include "../gpu/device3d.hpp"
#else
namespace ifs { namespace gpu { class TexDevice {}; } }
#endif

#include <algorithm>
#include <cmath>
#include <stdexcept>


ifs::TextureAccumulator::TextureAccumulator(const ifs::Mesh &M,
                                            const std::vector<size_t> &TexSizes)
    : m_Mesh(M), m_Sizes(TexSizes)
{
    if (!M.HasUV())
        throw std::runtime_error("The mesh has no UV parametrization: cannot bake textures.");
    m_Buffers.resize(m_Sizes.size());
    m_PixUV.resize(m_Sizes.size());
    for (size_t i = 0; i < m_Sizes.size(); ++i)
    {
        m_Buffers[i].assign(m_Sizes[i] * m_Sizes[i], 0);
        double S = (double)m_Sizes[i] - 1.0;
        m_PixUV[i] = (S * M.UVCoords()).unaryExpr([](double d) { return std::round(d); });
    }
}

ifs::TextureAccumulator::TextureAccumulator(const TextureAccumulator& A)
    : m_Mesh(A.m_Mesh), m_Sizes(A.m_Sizes), m_PixUV(A.m_PixUV)
{
    A.SyncHost();
    m_Buffers = A.m_Buffers;
}

ifs::TextureAccumulator::TextureAccumulator(TextureAccumulator&& A) noexcept = default;

ifs::TextureAccumulator::~TextureAccumulator() = default;

void ifs::TextureAccumulator::SyncHost() const
{
    if (m_HostValid)
        return;
#ifdef IFS_HAS_OPENCL
    m_Device->Download(m_Buffers);
#endif
    m_HostValid = true;
}

void ifs::TextureAccumulator::Clear()
{
    for (auto& B : m_Buffers)
        std::fill(B.begin(), B.end(), (unsigned char)0);
    m_HostValid = true;
#ifdef IFS_HAS_OPENCL
    if (m_Device)
    {
        for (auto& B : m_Device->Buf)
            B.Fill(m_Device->C, 0);
        m_DeviceValid = true;
    }
#endif
}

void ifs::TextureAccumulator::Splat(const ifs::Simulation3D &Sim)
{
#ifdef IFS_HAS_OPENCL
    if (Sim.Device() != nullptr)
    {
        if (!m_Device)
            m_Device = std::make_unique<ifs::gpu::TexDevice>(Sim.Device()->C, m_Mesh.UVTris(), m_PixUV, m_Sizes);
        if (!m_DeviceValid)
            m_Device->Upload(m_Buffers);   // the host copy is current here
        m_Device->Splat(*Sim.Device(), m_Sizes);
        m_DeviceValid = true;
        m_HostValid = false;
        return;
    }
#endif
    SyncHost();
    Sim.SyncHost();
    m_DeviceValid = false;

    const Eigen::MatrixXi& TUV = m_Mesh.UVTris();
    const int N = Sim.NumParticles();
    for (size_t r = 0; r < m_Sizes.size(); ++r)
    {
        const int Size = (int)m_Sizes[r];
        const Eigen::MatrixXd& UV = m_PixUV[r];
        unsigned char* Buf = m_Buffers[r].data();
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N; ++i)
        {
            const ifs::Particle& P = Sim.GetParticle(i);
            const int t = P.GetTriangle();
            const Eigen::Vector3d& L = P.Position();
            Eigen::Vector2d uv = L[0] * UV.row(TUV(t, 0)).transpose() +
                                 L[1] * UV.row(TUV(t, 1)).transpose() +
                                 L[2] * UV.row(TUV(t, 2)).transpose();
            // Same truncation as before, but never outside the texture
            int x = std::min(Size - 1, std::max(0, (int)uv.x()));
            int y = std::min(Size - 1, std::max(0, (int)uv.y()));
            size_t Idx = (size_t)y * (size_t)Size + (size_t)x;
            #pragma omp atomic
            Buf[Idx] |= (unsigned char)255;
        }
    }
}

ifs::Image ifs::TextureAccumulator::GetImage(size_t i) const
{
    SyncHost();
    const int Size = (int)m_Sizes[i];
    ifs::Image Img(Size, Size, 1);
    const std::vector<unsigned char>& Buf = m_Buffers[i];
    for (int y = 0; y < Size; ++y)
        for (int x = 0; x < Size; ++x)
            if (Buf[(size_t)y * Size + x])
                Img.SetPixel(x, y, Buf[(size_t)y * Size + x]);
    return Img;
}


ifs::Image ifs::BakeSimulationTexture(const ifs::Mesh &M,
                                      const ifs::Simulation3D &Sim,
                                      size_t TexSize)
{
    ifs::TextureAccumulator Acc(M, { TexSize });
    Acc.Splat(Sim);
    return Acc.GetImage(0);
}
