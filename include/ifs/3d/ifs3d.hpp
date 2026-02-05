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




namespace ifs
{
    
class IFS3D
{
private:
    const ifs::Mesh& m_Mesh;

    int m_Source;

    Eigen::VectorXd m_Dists;
    Eigen::MatrixXd m_Grads;

    Eigen::MatrixXd m_Dirs;
    Eigen::VectorXd m_Vels;

    double m_Attract;

public:
    IFS3D(const ifs::Mesh& M,
          int Source);
    IFS3D(const ifs::IFS3D& S);
    IFS3D(ifs::IFS3D&& S);
    ~IFS3D();

    const ifs::Mesh& GetMesh() const;
    int GetSource() const;

    const Eigen::VectorXd& GetDistances() const;
    double GetDistance(int i) const;
    const Eigen::MatrixXd& GetGradients() const;
    Eigen::Vector3d GetGradient(int i) const;

    int NumDisplacers() const;
    Eigen::Vector3d GetDisplacer(int i) const;
    Eigen::Vector3d GetDirection(int i) const;
    double GetVelocity(int i) const;
    double GetAttraction() const;

    void SetDisplacers(int n);
};

} // namespace ifs
