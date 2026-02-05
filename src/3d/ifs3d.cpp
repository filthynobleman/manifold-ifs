/**
 * @file        ifs3d.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-04
 */
#include <ifs/3d/ifs3d.hpp>

#include <ifs/utils/utils.hpp>
#include <ifs/utils/exact_geodesic.h>

// #include <igl/exact_geodesic.h>
#include <igl/grad.h>
#include <igl/doublearea.h>


ifs::IFS3D::IFS3D(const ifs::Mesh &M, 
                  int Source)
    : m_Mesh(M), m_Source(Source)
{
    // Compute geodesics from source triangle to all vertices
    Eigen::VectorXi VS(0);
    Eigen::VectorXi TS(1);
    TS[0] = m_Source;
    Eigen::VectorXi VT = Eigen::VectorXi::LinSpaced(M.NumVertices(), 0, M.NumVertices() - 1);
    Eigen::VectorXi TT(0);
    // Use modified IGL's geodesics to also get back the gradient
    std::cout << "?" << std::endl;
    igl::exact_geodesic(M.Vertices(), M.Triangles(), VS, TS, VT, TT, m_Dists, m_Grads);
    std::cout << "?" << std::endl;

    // // Compute gradient of geodesic distance
    // Eigen::SparseMatrix<double> G;
    // igl::grad(M.Vertices(), M.Triangles(), G);
    // m_Grads = (G * m_Dists).eval().reshaped(M.NumTriangles(), 3);
    // Eigen::MatrixXd TriGrads = (G * m_Dists).eval().reshaped(M.NumTriangles(), 3);
    // m_Grads.setZero(m_Mesh.NumVertices(), 3);
    // Eigen::VectorXd Areas;
    // Areas.setZero(m_Mesh.NumVertices());
    // Eigen::VectorXd TriArea;
    // igl::doublearea(m_Mesh.Vertices(), m_Mesh.Triangles(), TriArea);
    // for (int i = 0; i < m_Mesh.NumTriangles(); ++i)
    // {
    //     for (int j = 0; j < 3; ++j)
    //     {
    //         int v = m_Mesh.Triangles(i, j);
    //         m_Grads.row(v) += TriArea[i] * TriGrads.row(i);
    //         Areas[v] += TriArea[i];
    //     }
    // }
    // m_Grads = m_Grads.cwiseQuotient(Areas.replicate(1, 3)).eval();
}

ifs::IFS3D::IFS3D(const ifs::IFS3D &S)
    : m_Mesh(S.m_Mesh)
{
    m_Source = S.m_Source;
    m_Dists = S.m_Dists;
    m_Grads = S.m_Grads;
    m_Dirs = S.m_Dirs;
    m_Vels = S.m_Vels;
    m_Attract = S.m_Attract;
}

ifs::IFS3D::IFS3D(ifs::IFS3D &&S)
    : m_Mesh(S.m_Mesh)
{
    m_Source = std::move(S.m_Source);
    m_Dists = std::move(S.m_Dists);
    m_Grads = std::move(S.m_Grads);
    m_Dirs = std::move(S.m_Dirs);
    m_Vels = std::move(S.m_Vels);
    m_Attract = std::move(S.m_Attract);
}

ifs::IFS3D::~IFS3D() { }

const ifs::Mesh &ifs::IFS3D::GetMesh() const { return m_Mesh; }
int ifs::IFS3D::GetSource() const { return m_Source; }
const Eigen::VectorXd &ifs::IFS3D::GetDistances() const { return m_Dists; }
double ifs::IFS3D::GetDistance(int i) const { return m_Dists[i]; }
const Eigen::MatrixXd &ifs::IFS3D::GetGradients() const { return m_Grads; }
Eigen::Vector3d ifs::IFS3D::GetGradient(int i) const { return m_Grads.row(i); }

int ifs::IFS3D::NumDisplacers() const { return m_Dirs.rows(); }
Eigen::Vector3d ifs::IFS3D::GetDisplacer(int i) const { return GetVelocity(i) * GetDirection(i); }
Eigen::Vector3d ifs::IFS3D::GetDirection(int i) const { return m_Dirs.row(i); }
double ifs::IFS3D::GetVelocity(int i) const { return m_Vels[i]; }
double ifs::IFS3D::GetAttraction() const { return m_Attract; }

void ifs::IFS3D::SetDisplacers(int n)
{
    // Compute the n roots of unity
    m_Dirs.resize(n, 3);
    for (int i = 0; i < n; ++i)
    {
        double t = 2.0 * i * M_PI / n;
        m_Dirs(i, 0) = std::cos(t);
        m_Dirs(i, 1) = std::sin(t);
        m_Dirs(i, 2) = 0;
    }

    // Use temporary default values
    m_Vels.setOnes(n);
    m_Attract = 1.0 / 3.0;
}