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

    // Jacobian 2D -> 3D
    std::vector<Eigen::Matrix3d> m_J;

    // Inverse Jacobian 3D -> 2D
    std::vector<Eigen::Matrix3d> m_iJ;

    // Triangle-triangle adjacency map
    Eigen::MatrixXi m_T2T;

    // From which edge the adjacent triangle is entered
    Eigen::MatrixXi m_ECross;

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

    const Eigen::Matrix3d& Jacobian(int i) const;
    const Eigen::Matrix3d& InvJacobian(int i) const;

    const Eigen::MatrixXi& TriTriAdj() const;
    int TriTriAdj(int i, int j) const;

    const Eigen::MatrixXi& EdgeCross() const;
    int EdgeCross(int i, int j) const;
};

} // namespace ifs
