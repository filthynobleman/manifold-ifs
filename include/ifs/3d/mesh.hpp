/**
 * @file        mesh.hpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-02-03
 */
#pragma once

#include <Eigen/Dense>

#include <string>
#include <vector>


namespace ifs
{

class Mesh
{
private:
    // Vertices in 3D
    Eigen::MatrixXd m_V;

    // Triangles
    Eigen::MatrixXi m_T;

    // Normals
    Eigen::MatrixXd m_N;

    // UV vertices
    Eigen::MatrixXd m_UV;

    // UV triangles
    Eigen::MatrixXi m_TUV;

    // Baryc -> 3D
    std::vector<Eigen::Matrix3d> m_J;

    // Gradients of the barycentric coordinates (one per row).
    // Maps a 3D tangent vector to the corresponding barycentric velocity.
    std::vector<Eigen::Matrix3d> m_BG;

    // Triangle-triangle adjacency map
    Eigen::MatrixXi m_T2T;

    // From which edge the adjacent triangle is entered
    Eigen::MatrixXi m_ECross;

    // Whether crossing the edge keeps the vertex order (only happens
    // when the two triangles have inconsistent orientations)
    Eigen::Matrix<bool, Eigen::Dynamic, 3> m_ESameDir;

    // Triangle areas
    Eigen::VectorXd m_Areas;

    // Edge lengths
    Eigen::MatrixXd m_Edges;

    // Vertex-triangle adjacency (CSR layout)
    std::vector<int> m_VTOffsets;
    std::vector<int> m_VTList;

    // Number of non-manifold edges found while building the adjacency
    int m_NumNonManifoldEdges;

    void Init();

public:
    Mesh(const std::string& Filename);
    Mesh(const Eigen::MatrixXd& V, const Eigen::MatrixXi& T);
    Mesh(const ifs::Mesh& M) = default;
    Mesh(ifs::Mesh&& M) = default;
    ifs::Mesh& operator=(const ifs::Mesh& M) = default;
    ifs::Mesh& operator=(ifs::Mesh&& M) = default;
    ~Mesh() = default;

    int NumVertices() const { return (int)m_V.rows(); }
    int NumTriangles() const { return (int)m_T.rows(); }

    const Eigen::MatrixXd& Vertices() const { return m_V; }
    Eigen::Vector3d Vertex(int i) const { return m_V.row(i).transpose(); }
    const Eigen::MatrixXi& Triangles() const { return m_T; }
    int Triangles(int i, int j) const { return m_T(i, j); }
    Eigen::Vector3i Triangle(int i) const { return m_T.row(i).transpose(); }
    const Eigen::MatrixXd& Normals() const { return m_N; }
    Eigen::Vector3d Normal(int i) const { return m_N.row(i).transpose(); }
    const Eigen::MatrixXd& UVCoords() const { return m_UV; }
    Eigen::Vector2d UVCoord(int i) const { return m_UV.row(i).transpose(); }
    const Eigen::MatrixXi& UVTris() const { return m_TUV; }
    int UVTris(int i, int j) const { return m_TUV(i, j); }
    Eigen::Vector3i UVTri(int i) const { return m_TUV.row(i).transpose(); }
    bool HasUV() const { return m_UV.rows() > 0 && m_TUV.rows() == m_T.rows(); }

    const Eigen::VectorXd& Areas() const { return m_Areas; }
    double Area(int i) const { return m_Areas[i]; }
    const Eigen::MatrixXd& EdgeLengths() const { return m_Edges; }
    double EdgeLength(int i, int j) const { return m_Edges(i, j); }
    double MeanEdgeLength() const { return m_Edges.mean(); }

    const Eigen::Matrix3d& Jacobian(int i) const { return m_J[i]; }
    const Eigen::Matrix3d& BaryGradient(int i) const { return m_BG[i]; }

    const Eigen::MatrixXi& TriTriAdj() const { return m_T2T; }
    int TriTriAdj(int i, int j) const { return m_T2T(i, j); }

    const Eigen::MatrixXi& EdgeCross() const { return m_ECross; }
    int EdgeCross(int i, int j) const { return m_ECross(i, j); }
    bool EdgeSameDirection(int i, int j) const { return m_ESameDir(i, j); }

    // Triangles incident to vertex v are VTList()[VTOffsets()[v] .. VTOffsets()[v+1])
    const std::vector<int>& VTOffsets() const { return m_VTOffsets; }
    const std::vector<int>& VTList() const { return m_VTList; }

    int NumNonManifoldEdges() const { return m_NumNonManifoldEdges; }

    Eigen::Matrix3d LocalReferenceFrame(int i) const;
};

} // namespace ifs
