/**
 * @file        baker.hpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-03-25
 */
#pragma once


#include <ifs/utils/utils.hpp>
#include <ifs/utils/image.hpp>
#include <ifs/3d/mesh.hpp>
#include <ifs/3d/simulation3d.hpp>

#include <memory>
#include <vector>



namespace ifs
{

namespace gpu { class TexDevice; }

/**
 * Accumulates particle positions into one or more square textures. Splatting the
 * particles at every iteration (after a burn-in) gives the same density as many more
 * particles splatted only once, at a fraction of the cost.
 */
class TextureAccumulator
{
private:
    const ifs::Mesh& m_Mesh;
    std::vector<size_t> m_Sizes;
    // Host copy of the textures; when splatting simulations that run on an OpenCL
    // device, the textures are accumulated on the device and copied back on demand
    mutable std::vector<std::vector<unsigned char>> m_Buffers;
    std::unique_ptr<ifs::gpu::TexDevice> m_Device;
    mutable bool m_HostValid = true;
    bool m_DeviceValid = false;
    void SyncHost() const;
    // Per resolution: UV coordinates in pixel units (rounded, as in the original baker)
    std::vector<Eigen::MatrixXd> m_PixUV;

public:
    TextureAccumulator(const ifs::Mesh& M,
                       const std::vector<size_t>& TexSizes);
    // Copies keep their textures on the host
    TextureAccumulator(const TextureAccumulator& A);
    TextureAccumulator(TextureAccumulator&& A) noexcept;
    ~TextureAccumulator();

    size_t NumTextures() const { return m_Sizes.size(); }
    size_t GetSize(size_t i) const { return m_Sizes[i]; }
    // Row-major Size x Size mask (0 or 255); row y holds the pixels with v = y / Size
    const std::vector<unsigned char>& GetBuffer(size_t i) const { SyncHost(); return m_Buffers[i]; }
    // Clears all the textures
    void Clear();

    // Marks the pixels currently covered by the particles of the simulation (on the
    // simulation's OpenCL device, if it runs on one)
    void Splat(const ifs::Simulation3D& Sim);

    ifs::Image GetImage(size_t i) const;
};


ifs::Image BakeSimulationTexture(const ifs::Mesh& M,
                                 const ifs::Simulation3D& Sim,
                                 size_t TexSize);

} // namespace ifs
