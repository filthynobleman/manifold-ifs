/**
 * @file        ifs2d.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#include <ifs/2d/ifs2d.hpp>

ifs::IFS2D::IFS2D(const Eigen::MatrixXd &Directions, 
                  const Eigen::VectorXd &Velocities, 
                  double AttractionFactor)
    : m_Dirs(Directions), m_Vels(Velocities), m_Attract(AttractionFactor) { }

ifs::IFS2D::IFS2D(const Eigen::MatrixXd &Displacements, 
                  double AttractionFactor)
    : m_Attract(AttractionFactor)
{
    m_Vels = Displacements.rowwise().norm();
    m_Dirs = Displacements.rowwise().normalized();
}

ifs::IFS2D::IFS2D(const ifs::IFS2D &O)
{
    m_Dirs = O.m_Dirs;
    m_Vels = O.m_Vels;
    m_Attract = O.m_Attract;
}

ifs::IFS2D::IFS2D(ifs::IFS2D &&O)
{
    m_Dirs = std::move(O.m_Dirs);
    m_Vels = std::move(O.m_Vels);
    m_Attract = O.m_Attract;
}

ifs::IFS2D& ifs::IFS2D::operator=(const ifs::IFS2D &O)
{
    m_Dirs = O.m_Dirs;
    m_Vels = O.m_Vels;
    m_Attract = O.m_Attract;
    return *this;
}

ifs::IFS2D& ifs::IFS2D::operator=(ifs::IFS2D &&O)
{
    m_Dirs = std::move(O.m_Dirs);
    m_Vels = std::move(O.m_Vels);
    m_Attract = O.m_Attract;
    return *this;
}

ifs::IFS2D::~IFS2D() { }

int ifs::IFS2D::NumDisplacers() const { return m_Dirs.rows(); }
Eigen::Vector2d ifs::IFS2D::GetDirection(int i) const { return m_Dirs.row(i); }
double ifs::IFS2D::GetVelocity(int i) const { return m_Vels[i]; }
double ifs::IFS2D::GetAttraction() const { return m_Attract; }
Eigen::Vector2d ifs::IFS2D::GetDisplacer(int i) const
{
    return GetVelocity(i) * GetDirection(i);
}