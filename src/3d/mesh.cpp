/**
 * @file        mesh.cpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-02-03
 */
#include <ifs/3d/mesh.hpp>

#include <igl/readOBJ.h>
#include <igl/per_face_normals.h>
#include <igl/doublearea.h>
#include <igl/edge_lengths.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <tuple>
#include <utility>

ifs::Mesh::Mesh(const std::string &Filename)
{
    Eigen::MatrixXd _N;
    Eigen::MatrixXi _TN;
    if (!igl::readOBJ(Filename, m_V, m_UV, _N, m_T, m_TUV, _TN))
        throw std::runtime_error("Cannot read mesh file " + Filename + ".");
    if (m_T.rows() == 0 || m_T.cols() != 3)
        throw std::runtime_error("Mesh file " + Filename + " does not contain a triangle mesh.");
    Init();
}

ifs::Mesh::Mesh(const Eigen::MatrixXd &V, const Eigen::MatrixXi &T)
    : m_V(V), m_T(T)
{
    Init();
}


Eigen::Matrix3d ifs::Mesh::LocalReferenceFrame(int i) const
{
    Eigen::Matrix3d LRF;
    // X axis is edge e01
    // Z axis is the normal
    // Y axis obtained through dot product
    LRF.col(0) = (Vertex(m_T(i, 1)) - Vertex(m_T(i, 0))).normalized();
    LRF.col(2) = Normal(i);
    LRF.col(1) = LRF.col(2).cross(LRF.col(0));
    return LRF;
}



void ifs::Mesh::Init()
{
    // Compute normals
    igl::per_face_normals(m_V, m_T, m_N);
    // Compute areas and edge lengths
    igl::doublearea(m_V, m_T, m_Areas);
    m_Areas *= 0.5;
    igl::edge_lengths(m_V, m_T, m_Edges);

    // Compute unique edges
    // Each entry: (sorted vertex pair), (triangle, local edge index = opposite vertex)
    std::vector<std::pair<std::pair<int, int>, std::pair<int, int>>> Edges;
    Edges.reserve(3 * NumTriangles());
    for (int i = 0; i < NumTriangles(); ++i)
    {
        for (int j0 = 0; j0 < 3; ++j0)
        {
            int j1 = (j0 + 1) % 3;
            int j2 = (j1 + 1) % 3;
            // Unique representation of edge with smaller vertex index first
            std::pair<int, int> e{ m_T(i, j0), m_T(i, j1) };
            if (e.first > e.second)
                std::swap(e.first, e.second);
            // Which is the triangle and which is the edge index inside the triangle
            std::pair<int, int> tdata{ i, j2 };
            Edges.emplace_back(e, tdata);
        }
    }
    // Sort edges to aggregate uniques
    std::sort(Edges.begin(), Edges.end());

    // Compute adjacency
    m_T2T.setConstant(NumTriangles(), 3, -1);
    m_ECross.setConstant(NumTriangles(), 3, -1);
    m_ESameDir.setConstant(NumTriangles(), 3, false);
    m_NumNonManifoldEdges = 0;
    size_t i = 0;
    while (i < Edges.size())
    {
        // Find the run of entries sharing the same edge
        size_t j = i + 1;
        while (j < Edges.size() && Edges[j].first == Edges[i].first)
            ++j;
        size_t Count = j - i;

        if (Count == 2)
        {
            int t1, e1, t2, e2;
            std::tie(t1, e1) = Edges[i].second;
            std::tie(t2, e2) = Edges[i + 1].second;
            // Interior edge, first triangle will point on second...
            m_T2T(t1, e1) = t2;
            m_ECross(t1, e1) = e2;
            // ... and second triangle will point on first
            m_T2T(t2, e2) = t1;
            m_ECross(t2, e2) = e1;
            // Coherent orientation means that the shared edge is traversed in
            // opposite directions by the two triangles
            bool SameDir = m_T(t1, (e1 + 1) % 3) == m_T(t2, (e2 + 1) % 3);
            m_ESameDir(t1, e1) = SameDir;
            m_ESameDir(t2, e2) = SameDir;
        }
        else if (Count > 2)
        {
            // Non-manifold edge: treat it as a boundary for every incident triangle.
            // Particles reaching it will stop instead of jumping onto a random sheet.
            ++m_NumNonManifoldEdges;
        }
        // Count == 1 is a boundary edge, already initialized to -1

        i = j;
    }

    // Vertex-triangle adjacency
    m_VTOffsets.assign(NumVertices() + 1, 0);
    for (int t = 0; t < NumTriangles(); ++t)
        for (int k = 0; k < 3; ++k)
            m_VTOffsets[m_T(t, k) + 1]++;
    for (int v = 0; v < NumVertices(); ++v)
        m_VTOffsets[v + 1] += m_VTOffsets[v];
    m_VTList.resize(m_VTOffsets.back());
    {
        std::vector<int> Fill(m_VTOffsets.begin(), m_VTOffsets.end() - 1);
        for (int t = 0; t < NumTriangles(); ++t)
            for (int k = 0; k < 3; ++k)
                m_VTList[Fill[m_T(t, k)]++] = t;
    }

    // Compute barycentric conversion matrices
    m_J.resize(NumTriangles());
    m_BG.resize(NumTriangles());
    // This can be done in parallel, since Jacobian vectors are preallocated
    #pragma omp parallel for
    for (int i = 0; i < NumTriangles(); ++i)
    {
        // Get 3D positions of triangle
        Eigen::Matrix3d V3D;
        for (int j = 0; j < 3; ++j)
            V3D.col(j) = Vertex(Triangles(i, j));

        // From barycentric to 3D
        // J * I = V3D -> J = V3D
        m_J[i] = V3D;

        // Gradient of barycentric coordinate k is n x e_k / (2A), where e_k is the
        // edge opposite to vertex k, oriented as (k+1) -> (k+2).
        // Degenerate triangles get a zero matrix, so particles cannot move through them
        // along 3D directions.
        m_BG[i].setZero();
        double A2 = 2.0 * m_Areas[i];
        if (A2 > 0.0 && std::isfinite(A2))
        {
            Eigen::Vector3d n = Normal(i);
            for (int k = 0; k < 3; ++k)
            {
                Eigen::Vector3d ek = V3D.col((k + 2) % 3) - V3D.col((k + 1) % 3);
                m_BG[i].row(k) = n.cross(ek).transpose() / A2;
            }
        }
    }
}
