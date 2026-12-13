/**
 * @file        ifs3d.hpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-02-04
 */
#pragma once

#include <ifs/3d/mesh.hpp>
#include <ifs/3d/expuv.hpp>
#include <ifs/3d/geodesics.hpp>

#include <vector>


namespace ifs
{

class IFS3D
{
private:
    const ifs::Mesh& m_Mesh;

    int m_Source;
    std::vector<ifs::ExpMapUV> m_Attractors;
    double m_Attract;

public:
    /**
     * @param M             Surface mesh.
     * @param Source        Triangle at the center of the pattern.
     * @param NumAttractors Number of attractors, equally spaced around the source.
     * @param Scale         Geodesic distance of the attractors from the source.
     * @param AttrFac       Attraction factor.
     * @param Method        Algorithm for the geodesic distances and log maps.
     * @param HeatTimeScale Diffusion time scale for the heat method (ignored otherwise).
     */
    IFS3D(const ifs::Mesh& M,
          int Source,
          int NumAttractors,
          double Scale,
          double AttrFac,
          ifs::GeodesicMethod Method = ifs::GeodesicMethod::EXACT,
          double HeatTimeScale = 1.0);
    IFS3D(const ifs::IFS3D& S) = default;
    IFS3D(ifs::IFS3D&& S) = default;
    ~IFS3D() = default;

    const ifs::Mesh& GetMesh() const { return m_Mesh; }
    int GetSource() const { return m_Source; }

    int NumAttractors() const { return (int)m_Attractors.size(); }
    const ifs::ExpMapUV& GetAttractor(int i) const { return m_Attractors[i]; }

    double GetAttraction() const { return m_Attract; }
};

} // namespace ifs
