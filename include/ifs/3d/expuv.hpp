/**
 * @file        expuv.hpp
 *
 * @brief       Discrete logarithmic map (exponential map parametrization) around a triangle.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-02-18
 */
#pragma once

#include <ifs/3d/mesh.hpp>
#include <ifs/3d/geodesics.hpp>

#include <vector>


namespace ifs
{

class ExpMapUV
{
private:
    const ifs::Mesh* m_Mesh;
    int m_Source;

    Eigen::VectorXd m_Dists;
    Eigen::MatrixXd m_UV;
    Eigen::MatrixXd m_Grads;

    // Per triangle: maps a UV displacement to the barycentric displacement (3x2).
    std::vector<Eigen::Matrix<double, 3, 2>> m_UV2Bary;
    // Per triangle: whether the UV triangle is a faithful (non-flipped,
    // non-degenerate) image of the 3D one. Invalid triangles appear around the
    // cut locus and next to the source, where the log map is not injective.
    std::vector<char> m_Valid;
    int m_NumInvalid;

    void Init();

public:
    // Computes the map with exact geodesics (as in the original implementation)
    ExpMapUV(const ifs::Mesh& M,
             int SourceTri);
    // Computes the map with the given solver
    ExpMapUV(const ifs::GeodesicSolver& Solver,
             int SourceTri);
    // Builds the map from precomputed distances and unit directions (#V x 2, source frame)
    ExpMapUV(const ifs::Mesh& M,
             int SourceTri,
             Eigen::VectorXd Dists,
             Eigen::MatrixXd Dirs);
    ExpMapUV(const ifs::ExpMapUV& Map) = default;
    ExpMapUV(ifs::ExpMapUV&& Map) = default;
    ifs::ExpMapUV& operator=(const ifs::ExpMapUV& Map) = default;
    ifs::ExpMapUV& operator=(ifs::ExpMapUV&& Map) = default;
    ~ExpMapUV() = default;

    const ifs::Mesh& GetMesh() const { return *m_Mesh; }
    int GetSource() const { return m_Source; }

    const Eigen::VectorXd& GetDistance() const { return m_Dists; }
    double GetDistance(int v) const { return m_Dists[v]; }
    double GetDistance(int t, const Eigen::Vector3d& lambda) const
    {
        return lambda[0] * m_Dists[m_Mesh->Triangles(t, 0)] +
               lambda[1] * m_Dists[m_Mesh->Triangles(t, 1)] +
               lambda[2] * m_Dists[m_Mesh->Triangles(t, 2)];
    }

    const Eigen::MatrixXd& GetUV() const { return m_UV; }
    Eigen::Vector2d GetUV(int v) const { return m_UV.row(v).transpose(); }
    Eigen::Vector2d GetUV(int t, const Eigen::Vector3d& lambda) const
    {
        return lambda[0] * GetUV(m_Mesh->Triangles(t, 0)) +
               lambda[1] * GetUV(m_Mesh->Triangles(t, 1)) +
               lambda[2] * GetUV(m_Mesh->Triangles(t, 2));
    }

    const Eigen::MatrixXd& GetGrad() const { return m_Grads; }
    Eigen::Vector2d GetGrad(int v) const { return m_Grads.row(v).transpose(); }
    Eigen::Vector2d GetGrad(int t, const Eigen::Vector3d& lambda) const
    {
        return lambda[0] * GetGrad(m_Mesh->Triangles(t, 0)) +
               lambda[1] * GetGrad(m_Mesh->Triangles(t, 1)) +
               lambda[2] * GetGrad(m_Mesh->Triangles(t, 2));
    }

    // Gradient of the piecewise-linear distance field on triangle t, in 3D
    Eigen::Vector3d GetGrad3D(int t) const
    {
        Eigen::Vector3d d{ m_Dists[m_Mesh->Triangles(t, 0)],
                           m_Dists[m_Mesh->Triangles(t, 1)],
                           m_Dists[m_Mesh->Triangles(t, 2)] };
        return m_Mesh->BaryGradient(t).transpose() * d;
    }

    const Eigen::Matrix<double, 3, 2>& UVToBary(int t) const { return m_UV2Bary[t]; }
    bool IsValid(int t) const { return m_Valid[t] != 0; }
    int NumInvalidTriangles() const { return m_NumInvalid; }
};

} // namespace ifs
