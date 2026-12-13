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

#include <vector>



namespace ifs
{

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
    std::vector<std::vector<unsigned char>> m_Buffers;
    // Per resolution: UV coordinates in pixel units (rounded, as in the original baker)
    std::vector<Eigen::MatrixXd> m_PixUV;

public:
    TextureAccumulator(const ifs::Mesh& M,
                       const std::vector<size_t>& TexSizes);

    size_t NumTextures() const { return m_Sizes.size(); }
    size_t GetSize(size_t i) const { return m_Sizes[i]; }
    // Row-major Size x Size mask (0 or 255); row y holds the pixels with v = y / Size
    const std::vector<unsigned char>& GetBuffer(size_t i) const { return m_Buffers[i]; }
    // Clears all the textures
    void Clear();

    // Marks the pixels currently covered by the particles of the simulation
    void Splat(const ifs::Simulation3D& Sim);

    ifs::Image GetImage(size_t i) const;
};


ifs::Image BakeSimulationTexture(const ifs::Mesh& M,
                                 const ifs::Simulation3D& Sim,
                                 size_t TexSize);

} // namespace ifs
