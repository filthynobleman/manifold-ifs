/**
 * @file        expuv.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-18
 */
#include <ifs/3d/expuv.hpp>

#include <ifs/utils/exact_geodesic.h>

ifs::ExpMapUV::ExpMapUV(const ifs::Mesh &M, int SourceTri)
    : m_Mesh(M), m_Source(SourceTri)
{
    // Compute geodesic distances
    Eigen::VectorXi VS(0);
    Eigen::VectorXi FS(1);
    FS[0] = SourceTri;
    Eigen::VectorXi VT = Eigen::VectorXi::LinSpaced(M.NumVertices(), 0, M.NumVertices() - 1);
    Eigen::VectorXi FT(0);
    Eigen::MatrixXd G3D;
    igl::exact_geodesic(M.Vertices(), M.Triangles(), VS, FS, VT, FT, m_Dists, G3D);

    // Pick an orthogonal basis for the triangle
    Eigen::Matrix3d J;
    J.row(0) = M.Vertex(M.Triangles(SourceTri, 1)) - M.Vertex(M.Triangles(SourceTri, 0));
    J.row(0) = J.row(0).stableNormalized();
    J.row(1) = M.Vertex(M.Triangles(SourceTri, 2)) - M.Vertex(M.Triangles(SourceTri, 0));
    J.row(1) = (J.row(1) - J.row(1).dot(J.row(0)) * J.row(0)).stableNormalized();
    J.row(2) = M.Normal(SourceTri);

    // Gradient to 2D
    G3D = (G3D * J.inverse()).eval();
    m_Grads = G3D.block(0, 0, M.NumVertices(), 2);
    m_Grads.rowwise().normalize();

    // UV coordinates from polar
    m_UV.resize(M.NumVertices(), 2);
    #pragma omp parallel for
    for (int v = 0; v < M.NumVertices(); ++v)
    {
        double theta = std::atan2(m_Grads(v, 1), m_Grads(v, 0));
        m_UV(v, 0) = std::cos(theta);
        m_UV(v, 1) = std::sin(theta);
        m_UV.row(v) *= m_Dists[v];
    }
}

ifs::ExpMapUV::ExpMapUV(const ifs::ExpMapUV &Map)
    : m_Mesh(Map.m_Mesh)
{
    m_Source = Map.m_Source;
    m_Dists = Map.m_Dists;
    m_UV = Map.m_UV;
    m_Grads = Map.m_Grads;
}

ifs::ExpMapUV::ExpMapUV(ifs::ExpMapUV &&Map)
    : m_Mesh(Map.m_Mesh)
{
    m_Source = std::move(Map.m_Source);
    m_Dists = std::move(Map.m_Dists);
    m_UV = std::move(Map.m_UV);
    m_Grads = std::move(Map.m_Grads);
}

ifs::ExpMapUV::~ExpMapUV() { }

const ifs::Mesh &ifs::ExpMapUV::GetMesh() const { return m_Mesh; }
int ifs::ExpMapUV::GetSource() const { return m_Source; }

const Eigen::VectorXd &ifs::ExpMapUV::GetDistance() const { return m_Dists; }
double ifs::ExpMapUV::GetDistance(int v) const { return m_Dists[v]; }
double ifs::ExpMapUV::GetDistance(int t, const Eigen::Vector3d &lambda) const
{
    double d = 0.0;
    for (int j = 0; j < 3; ++j)
        d += lambda[j] * GetDistance(GetMesh().Triangles(t, j));
    return d;
}

const Eigen::MatrixXd &ifs::ExpMapUV::GetUV() const { return m_UV; }
Eigen::Vector2d ifs::ExpMapUV::GetUV(int v) const { return GetUV().row(v); }
Eigen::Vector2d ifs::ExpMapUV::GetUV(int t, const Eigen::Vector3d &lambda) const
{
    Eigen::Vector2d uv;
    uv.setZero();
    for (int j = 0; j < 3; ++j)
        uv += lambda[j] * GetUV(GetMesh().Triangles(t, j));
    return uv;
}

const Eigen::MatrixXd &ifs::ExpMapUV::GetGrad() const { return m_Grads; }
Eigen::Vector2d ifs::ExpMapUV::GetGrad(int v) const { return GetGrad().row(v); }
Eigen::Vector2d ifs::ExpMapUV::GetGrad(int t, const Eigen::Vector3d &lambda) const
{
    Eigen::Vector2d g;
    g.setZero();
    for (int j = 0; j < 3; ++j)
        g += lambda[j] * GetGrad(GetMesh().Triangles(t, j));
    return g;
}