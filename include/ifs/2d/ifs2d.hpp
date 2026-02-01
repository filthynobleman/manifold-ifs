/**
 * @file        ifs2d.hpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#pragma once

#include <Eigen/Dense>

namespace ifs
{

class IFS2D
{
private:
    Eigen::MatrixXd m_Dirs;
    Eigen::VectorXd m_Vels;
    double m_Attract;
    
public:
    IFS2D(const Eigen::MatrixXd& Directions,
          const Eigen::VectorXd& Velocities,
          double AttractionFactor);
    IFS2D(const Eigen::MatrixXd& Displacements,
          double AttractionFactor);
    IFS2D(const ifs::IFS2D& O);
    IFS2D(ifs::IFS2D&& O);
    ifs::IFS2D& operator=(const ifs::IFS2D& O);
    ifs::IFS2D& operator=(ifs::IFS2D&& O);
    ~IFS2D();

    int NumDisplacers() const;
    Eigen::Vector2d GetDisplacer(int i) const;
    Eigen::Vector2d GetDirection(int i) const;
    double GetVelocity(int i) const;
    double GetAttraction() const;
};
    
} // namespace ifs
