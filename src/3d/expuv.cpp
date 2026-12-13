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

#include <cmath>
#include <utility>


ifs::ExpMapUV::ExpMapUV(const ifs::Mesh &M, int SourceTri)
    : ExpMapUV(ifs::GeodesicSolver(M, ifs::GeodesicMethod::EXACT), SourceTri)
{ }

ifs::ExpMapUV::ExpMapUV(const ifs::GeodesicSolver &Solver, int SourceTri)
    : m_Mesh(&Solver.GetMesh()), m_Source(SourceTri)
{
    Solver.Solve(SourceTri, m_Dists, m_Grads);
    Init();
}

ifs::ExpMapUV::ExpMapUV(const ifs::Mesh &M,
                        int SourceTri,
                        Eigen::VectorXd Dists,
                        Eigen::MatrixXd Dirs)
    : m_Mesh(&M), m_Source(SourceTri), m_Dists(std::move(Dists)), m_Grads(std::move(Dirs))
{
    Init();
}


void ifs::ExpMapUV::Init()
{
    const ifs::Mesh& M = *m_Mesh;

    // UV coordinates from polar: distance times the (unit) initial direction
    m_UV.resize(M.NumVertices(), 2);
    for (int v = 0; v < M.NumVertices(); ++v)
    {
        Eigen::Vector2d g = m_Grads.row(v).transpose();
        double n = g.norm();
        if (n > 0.0)
            g /= n;
        m_Grads.row(v) = g.transpose();
        m_UV.row(v) = (m_Dists[v] * g).transpose();
    }

    // Per-face conversion from UV displacements to barycentric displacements.
    // [ uv_0 uv_1 uv_2 ; 1 1 1 ] * dlambda = [ duv ; 0 ]
    const int NF = M.NumTriangles();
    m_UV2Bary.resize(NF);
    m_Valid.assign(NF, 0);
    std::vector<double> SignedRatio(NF, 0.0);
    #pragma omp parallel for
    for (int t = 0; t < NF; ++t)
    {
        Eigen::Vector2d a = GetUV(M.Triangles(t, 0));
        Eigen::Vector2d b = GetUV(M.Triangles(t, 1));
        Eigen::Vector2d c = GetUV(M.Triangles(t, 2));
        double A2 = (b - a).x() * (c - a).y() - (b - a).y() * (c - a).x();
        double Ratio = A2 / std::max(1e-300, 2.0 * M.Area(t));
        SignedRatio[t] = std::isfinite(Ratio) ? Ratio : 0.0;

        // Closed form inverse of the 3x3 system: gradients of the barycentric
        // coordinates in the UV plane, i.e., rot90(opposite edge) / (2A)
        Eigen::Matrix<double, 3, 2> B;
        B.setZero();
        if (std::abs(A2) > 0.0 && std::isfinite(A2))
        {
            const Eigen::Vector2d P[3] = { a, b, c };
            for (int k = 0; k < 3; ++k)
            {
                Eigen::Vector2d e = P[(k + 2) % 3] - P[(k + 1) % 3];
                B(k, 0) = -e.y() / A2;
                B(k, 1) =  e.x() / A2;
            }
        }
        m_UV2Bary[t] = B;
    }

    // The log map preserves orientation, so the majority sign (by area) tells
    // which orientation is the right one, regardless of the mesh convention.
    double Pos = 0.0, Neg = 0.0;
    for (int t = 0; t < NF; ++t)
    {
        if (SignedRatio[t] > 0.0)
            Pos += M.Area(t);
        else
            Neg += M.Area(t);
    }
    double Sign = Pos >= Neg ? 1.0 : -1.0;

    // Valid triangles keep their orientation and are not crushed or blown up
    // by the map. Thresholds are loose: they only target actual fold-overs.
    m_NumInvalid = 0;
    for (int t = 0; t < NF; ++t)
    {
        double r = Sign * SignedRatio[t];
        bool Ok = r > 1e-3 && r < 1e3;
        m_Valid[t] = Ok ? 1 : 0;
        if (!Ok)
            ++m_NumInvalid;
    }
}
