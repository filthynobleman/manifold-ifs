/**
 * @file        expuv.hpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-18
 */
#pragma once

#include <ifs/3d/mesh.hpp>


namespace ifs
{
    
class ExpMapUV
{
private:
    const ifs::Mesh& m_Mesh;
    int m_Source;

    Eigen::VectorXd m_Dists;
    Eigen::MatrixXd m_UV;
    Eigen::MatrixXd m_Grads;

public:
    ExpMapUV(const ifs::Mesh& M,
             int SourceTri);
    ExpMapUV(const ifs::ExpMapUV& Map);
    ExpMapUV(ifs::ExpMapUV&& Map);
    ~ExpMapUV();

    const ifs::Mesh& GetMesh() const;
    int GetSource() const;

    const Eigen::VectorXd& GetDistance() const;
    double GetDistance(int v) const;
    double GetDistance(int t, const Eigen::Vector3d& lambda) const;

    const Eigen::MatrixXd& GetUV() const;
    Eigen::Vector2d GetUV(int v) const;
    Eigen::Vector2d GetUV(int t, const Eigen::Vector3d& lambda) const;

    const Eigen::MatrixXd& GetGrad() const;
    Eigen::Vector2d GetGrad(int v) const;
    Eigen::Vector2d GetGrad(int t, const Eigen::Vector3d& lambda) const;
};

} // namespace ifs
