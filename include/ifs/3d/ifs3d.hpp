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
#include <ifs/3d/particle.hpp>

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
     * @param StartAngle    Angle (radians) of the first attractor, measured in the source
     *                      triangle's tangent frame from its first edge (see TriangleFrame).
     */
    IFS3D(const ifs::Mesh& M,
          int Source,
          int NumAttractors,
          double Scale,
          double AttrFac,
          ifs::GeodesicMethod Method = ifs::GeodesicMethod::EXACT,
          double HeatTimeScale = 1.0,
          double StartAngle = 0.0);

    /**
     * Attractors placed manually at the barycenters of the given triangles.
     *
     * @param Start Triangle where the particles start (default: the first attractor).
     */
    IFS3D(const ifs::Mesh& M,
          const std::vector<int>& AttractorTris,
          double AttrFac,
          ifs::GeodesicMethod Method = ifs::GeodesicMethod::EXACT,
          double HeatTimeScale = 1.0,
          int Start = -1);

    /**
     * Attractors from precomputed maps (e.g. cached by an interactive application).
     *
     * @param Start Triangle where the particles start (default: the first attractor).
     */
    IFS3D(const ifs::Mesh& M,
          std::vector<ifs::ExpMapUV> Maps,
          double AttrFac,
          int Start = -1);

    IFS3D(const ifs::IFS3D& S) = default;
    IFS3D(ifs::IFS3D&& S) = default;
    ~IFS3D() = default;

    const ifs::Mesh& GetMesh() const { return m_Mesh; }
    int GetSource() const { return m_Source; }
    int NumAttractors() const { return (int)m_Attractors.size(); }
    const ifs::ExpMapUV& GetAttractor(int i) const { return m_Attractors[i]; }
    double GetAttraction() const { return m_Attract; }

    /**
     * Places NumAttractors points around the center of SrcMap, at geodesic distance
     * Scale, by walking straight lines in the map's log coordinates. The i-th line
     * leaves the center with angle StartAngle + 2 pi i / NumAttractors.
     *
     * @param Status    Optional: how each walk ended (anything but OK means that the
     *                  attractor is closer than Scale, e.g. stopped at a boundary).
     * @return          The final position of each walk.
     */
    static std::vector<ifs::Particle> PlaceAttractors(const ifs::ExpMapUV& SrcMap,
                                                      int NumAttractors,
                                                      double Scale,
                                                      double StartAngle = 0.0,
                                                      std::vector<ifs::MoveStatus>* Status = nullptr);

    // Computes the maps centered at the given triangles, in parallel.
    static std::vector<ifs::ExpMapUV> ComputeMaps(const ifs::GeodesicSolver& Solver,
                                                  const std::vector<int>& Tris);
};

} // namespace ifs
