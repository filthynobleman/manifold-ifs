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

    // Inverse 3D -> Baryc
    std::vector<Eigen::Matrix3d> m_iJ;

    // Triangle-triangle adjacency map
    Eigen::MatrixXi m_T2T;

    // From which edge the adjacent triangle is entered
    Eigen::MatrixXi m_ECross;

    // Triangle areas
    Eigen::VectorXd m_Areas;

    // Edge lengths
    Eigen::MatrixXd m_Edges;

    void Init();

public:
    Mesh(const std::string& Filename);
    Mesh(const ifs::Mesh& M);
    Mesh(ifs::Mesh&& M);
    ifs::Mesh& operator=(const ifs::Mesh& M);
    ifs::Mesh& operator=(ifs::Mesh&& M);
    ~Mesh();

    int NumVertices() const;
    int NumTriangles() const;

    const Eigen::MatrixXd& Vertices() const;
    Eigen::Vector3d Vertex(int i) const;
    const Eigen::MatrixXi& Triangles() const;
    int Triangles(int i, int j) const;
    Eigen::Vector3i Triangle(int i) const;
    const Eigen::MatrixXd& Normals() const;
    Eigen::Vector3d Normal(int i) const;
    const Eigen::MatrixXd& UVCoords() const;
    Eigen::Vector2d UVCoord(int i) const;
    const Eigen::MatrixXi& UVTris() const;
    int UVTris(int i, int j) const;
    Eigen::Vector3i UVTri(int i) const;

    const Eigen::VectorXd& Areas() const;
    double Area(int i) const;
    const Eigen::MatrixXd& EdgeLengths() const;
    double EdgeLength(int i, int j) const;

    const Eigen::Matrix3d& Jacobian(int i) const;
    const Eigen::Matrix3d& InvJacobian(int i) const;

    const Eigen::MatrixXi& TriTriAdj() const;
    int TriTriAdj(int i, int j) const;

    const Eigen::MatrixXi& EdgeCross() const;
    int EdgeCross(int i, int j) const;


    Eigen::Matrix3d LocalReferenceFrame(int i) const;
};

} // namespace ifs
